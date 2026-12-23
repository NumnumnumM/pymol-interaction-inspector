"""A ligand chemical drawing with source-linked residue interactions.

The chemical graph is a detached analysis snapshot. No PyMOL commands or chemical
perception run while painting, filtering, selecting, or exporting the diagram.
"""

from collections import defaultdict
from copy import deepcopy
import inspect
import json
from html import escape
from importlib import import_module
import math
from pathlib import Path
from time import monotonic

from .qt_compat import QtCore, QtGui, QtWidgets, event_posf, event_global_pos

from .bridge import COLORS
from .evidence import _NAMES
from .ligand_layout import (layout_molecule, ligand_candidates, prepare_chemical_structure,
                            single_region_candidate)
from .peptide_model import peptide_candidates, build_peptide_model
from .peptide_layout import layout_peptide
from .peptide_drawing import render_peptide_scene, apply_focus, layer_includes, ribbon_colors
from .small_molecule import build_small_molecule_model, layout_small_molecule
from .diagram_regions import annotate_region_model, annotate_region_plan
from .theme import _legible
from .controls import TargetComboBox, DiagramBackButton, ActionButton, line_icon
from .diagram_window import DiagramWindow, DiagramProgress, EditDragViewMixin
from .diagram_edit import (DiagramEditor, FragmentDragPreview, bind_occurrences,
                          visible_plan, layout_snapshot)
from .diagram_job import LayoutJob, report_layout_stage
from .diagram_edit_controls import DiagramEditControls
from .diagram_items import (
    _ELEMENT_COLORS,
    _AtomItem,
    _BondItem,
    _ContactItem,
    _DiagramView,
    _ResidueItem,
    _charge,
    _short,
    _tooltip,
)


_QT = QtCore.Qt
_STRIP_DISCLAIMER = ("序列主脊为示意排布，真实折叠见图中 3D Cα 原始投影；化学图保留输入键级与电荷，"
                    "省略氢及立体构型。水桥显示两段水距离。")


def _call_layout(function, model, **kwargs):
    """Call a layout engine with only the keyword arguments it declares.

    Engines evolve independently (width/style/editorial/detail_level); the view
    passes the full intent and each engine takes what it understands.
    """
    try:
        parameters = inspect.signature(function).parameters
    except (TypeError, ValueError):
        return function(model, **kwargs)
    if any(p.kind is inspect.Parameter.VAR_KEYWORD for p in parameters.values()):
        return function(model, **kwargs)
    return function(model, **{k: v for k, v in kwargs.items() if k in parameters})
_DISCLAIMER = "二维化学拓扑示意；省略氢及立体构型，化学键及键级来自源结构。"
_PEPTIDE_DISCLAIMER = "轮廓为真实 Cα 二维投影；化学图保留输入键级与电荷，省略氢及立体构型。水桥显示两段水距离。"


class LigandDiagram(QtWidgets.QWidget):
    """Chemical ligand depiction, compatible with InteractionMap navigation."""

    picked = QtCore.Signal(object, object, bool, bool)
    overview_requested = QtCore.Signal()
    layout_finished = QtCore.Signal()
    drag_finished = QtCore.Signal()
    export_requested = QtCore.Signal()
    progress_changed = QtCore.Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiLigandDiagram")
        self.theme = self.result = None
        self.visible_indices = []
        self._structure = None
        self._structure_error = None
        self._candidates = []
        self._ligand_key = None
        self._layout_cache = {}
        self._peptide_models = {}
        self._peptide_layouts = {}
        self._peptide_mode = False
        self._small_molecule_mode = False
        self._peptide_detail_index = None
        self._peptide_last_activated = None
        self._peptide_overview_camera = None
        self._peptide_plan = None
        self._small_molecule_plan = None
        self._expanded_dialog = None
        self.number_items = {}
        self._manual_zoom = False
        self._async_layout = False
        self._stable_layout = False
        self._compact_receptors = True
        self._consolidate_receptors = True
        self._show_index = False
        self._diagram_style = "editorial"
        self._detail_level = "auto"
        self._layer = "all"
        self._editing_enabled = False
        self._editors = {}
        self._saved_editor_states = {}
        self._editor = None
        self._editor_context = None
        self._selected_fragment = None
        self._selected_fragments = set()
        self._fragment_drag = None
        self._drag_rebuild_pending = False
        self._rendered_result = None
        self._rendered_candidate = None
        self._rendered_indices = ()
        self._pending_restore_camera = None
        self._layout_job_key = None
        self._layout_deferred = False
        self._layout_pending = False
        self._progress_started = None
        self._progress_stage = ''
        self._progress_status = 'idle'
        self._progress_elapsed = 0.
        self._progress_key = None
        self._progress_timer = QtCore.QTimer(self)
        self._progress_timer.setInterval(500)
        self._progress_timer.timeout.connect(self.progress_changed.emit)
        self._layout_job = LayoutJob(self,defer_start=True)
        self._arrange_job = LayoutJob(self)
        self._arrange_job_key = None
        self._arrange_job.finished.connect(self._arrange_ready)
        self._arrange_job.failed.connect(self._arrange_failed)
        self._layout_job.finished.connect(self._layout_ready)
        self._layout_job.failed.connect(self._layout_failed)
        self._layout_job.busy_changed.connect(self._layout_busy_changed)
        self._layout_job.progress.connect(self._layout_progress)
        self._selected_pair = self._selected_index = None
        self._selected_members, self._as_pair = [], False
        self.pair_indices, self.pair_edges, self.node_items, self.atom_items = {}, {}, {}, {}
        self._fit_timer = QtCore.QTimer(self)
        self._fit_timer.setSingleShot(True)
        self._fit_timer.timeout.connect(self._fit_scene)
        self._drop_timer=QtCore.QTimer(self)
        self._drop_timer.setSingleShot(True)
        self._drop_timer.timeout.connect(self._refresh_after_drop)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        toolbar = QtWidgets.QHBoxLayout()
        toolbar.setSpacing(4)
        self.ligand_selector = TargetComboBox()
        self.ligand_selector.setMinimumWidth(0)
        self.ligand_selector.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.ligand_selector.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.ligand_selector.setMinimumContentsLength(4)
        self.ligand_selector.setAccessibleName("二维图配体残基")
        self.ligand_selector.currentIndexChanged.connect(self._change_ligand)
        toolbar.addWidget(self.ligand_selector, 1)
        self.layout_button = ActionButton("布局")
        self.layout_button.setMinimumWidth(56)
        self.layout_button.setAccessibleName("二维图编辑与布局选项")
        self.layout_menu = QtWidgets.QMenu(self.layout_button)
        self.layout_button.setMenu(self.layout_menu)
        self.style_group = QtWidgets.QActionGroup(self.layout_menu)
        self.style_group.setExclusive(True)
        self.style_editorial_action = self.layout_menu.addAction("界面条带（自动）")
        self.style_editorial_action.setCheckable(True)
        self.style_editorial_action.setChecked(True)
        self.style_editorial_action.setToolTip("自动选择最清晰的出版精简布局：序列主脊 + 类型化残基标签，疏水接触以停靠徽标呈现。")
        self.style_editorial_action.triggered.connect(lambda _c=False: self.set_diagram_style("editorial"))
        self.style_group.addAction(self.style_editorial_action)
        self.style_classic_action = self.layout_menu.addAction("经典完整结构（双环 / 全原子）")
        self.style_classic_action.setCheckable(True)
        self.style_classic_action.setToolTip("保留传统全原子残基结构与多肽双环排布。")
        self.style_classic_action.triggered.connect(lambda _c=False: self.set_diagram_style("classic"))
        self.style_group.addAction(self.style_classic_action)
        # Loops / bipartite are normally auto-selected; keep them reachable but out of the way.
        self.advanced_menu = self.layout_menu.addMenu("高级布局引擎")
        self.style_loops_action = self.advanced_menu.addAction("结合环分段丝带（长肽 / 抗体）")
        self.style_loops_action.setCheckable(True)
        self.style_loops_action.setToolTip("裁剪无接触骨架，仅按局部结合环段展示真实侧链与 PoseView 受体。")
        self.style_loops_action.triggered.connect(lambda _c=False: self.set_diagram_style("editorial_loops"))
        self.style_group.addAction(self.style_loops_action)
        self.style_bipartite_action = self.advanced_menu.addAction("界面双列轨道（高密度抗体 / PPI）")
        self.style_bipartite_action.setCheckable(True)
        self.style_bipartite_action.setToolTip("左右双列分别展示表位侧链与零交叉排序受体端基，适合超高密度蛋白界面。")
        self.style_bipartite_action.triggered.connect(lambda _c=False: self.set_diagram_style("editorial_bipartite"))
        self.style_group.addAction(self.style_bipartite_action)
        self.layout_menu.addSeparator()
        self.edit_action = self.layout_menu.addAction("编辑残基位置")
        self.edit_action.setCheckable(True)
        self.edit_action.toggled.connect(self.set_editing)
        self.stable_action = self.layout_menu.addAction("筛选时固定排布")
        self.stable_action.setCheckable(True)
        self.stable_action.toggled.connect(self.set_stable_layout)
        self.compact_action = self.layout_menu.addAction("按当前筛选紧凑重排", self.compact_layout)
        self.layout_menu.addSeparator()
        self.compact_receptors_action = self.layout_menu.addAction("精简残基主链")
        self.compact_receptors_action.setCheckable(True)
        self.compact_receptors_action.setChecked(self._compact_receptors)
        self.compact_receptors_action.setToolTip("仅侧链接触时隐藏未参与接触的主链 N/C/O，缩小残基占地。")
        self.compact_receptors_action.toggled.connect(self.set_compact_receptors)
        self.consolidate_receptors_action = self.layout_menu.addAction("合并共享受体残基")
        self.consolidate_receptors_action.setCheckable(True)
        self.consolidate_receptors_action.setChecked(self._consolidate_receptors)
        self.consolidate_receptors_action.setToolTip("多肽模式下将相邻位点共享的同一受体残基合并为一个节点。")
        self.consolidate_receptors_action.toggled.connect(self.set_consolidate_receptors)
        self.show_index_action = self.layout_menu.addAction("底部索引")
        self.show_index_action.setCheckable(True)
        self.show_index_action.setChecked(self._show_index)
        self.show_index_action.setToolTip("在画布底部展开或收起多行接触索引表。")
        self.show_index_action.toggled.connect(self.set_show_index)
        self.layout_menu.addSeparator()
        self.lock_action = self.layout_menu.addAction("锁定 / 解锁选中残基", self.toggle_fragment_lock)
        self.arrange_action = self.layout_menu.addAction("局部整理选中残基", self.arrange_selected_fragments)
        self.clear_fragments_action = self.layout_menu.addAction("取消残基选择", self.clear_fragment_selection)
        self.undo_action = self.layout_menu.addAction("撤销移动", self.undo_layout)
        self.redo_action = self.layout_menu.addAction("重做移动", self.redo_layout)
        self.reset_action = self.layout_menu.addAction("恢复自动排布", self.reset_layout)
        self.layout_menu.addSeparator()
        self.cancel_layout_action = self.layout_menu.addAction("取消后台排布", self.cancel_layout)
        self.layout_menu.addSeparator()
        self.export_action = self.layout_menu.addAction("二维出图预览…", self.export_requested.emit)
        self.layout_menu.aboutToShow.connect(self._sync_layout_actions)
        self.undo_shortcut=QtWidgets.QShortcut(QtGui.QKeySequence.Undo,self)
        self.undo_shortcut.setContext(_QT.WidgetWithChildrenShortcut)
        self.undo_shortcut.activated.connect(self.undo_layout)
        self.redo_shortcut=QtWidgets.QShortcut(QtGui.QKeySequence.Redo,self)
        self.redo_shortcut.setContext(_QT.WidgetWithChildrenShortcut)
        self.redo_shortcut.activated.connect(self.redo_layout)
        self.edit_controls = DiagramEditControls(self, self, compact_toolbar=True)
        toolbar.addWidget(self.edit_controls.mode_switch)
        toolbar.addWidget(self.layout_button)
        self.expand_button = QtWidgets.QPushButton("独立窗口")
        self.expand_button.setObjectName("iiOpenDiagramWindow")
        self.expand_button.setIconSize(QtCore.QSize(13, 13))
        self.expand_button.setToolTip("在可最大化的独立窗口查看；也可双击图中空白处。")
        self.expand_button.setAccessibleName("打开配体图独立窗口")
        self.expand_button.clicked.connect(self.enlarge_diagram)
        toolbar.addWidget(self.expand_button)
        layout.addLayout(toolbar)
        layout.addWidget(self.edit_controls)
        # Interaction-layer pills (render-only, never re-layout) + detail-level switch.
        self.view_controls = QtWidgets.QWidget()
        self.view_controls.setMinimumWidth(0)
        self.view_controls.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        view_bar = QtWidgets.QHBoxLayout(self.view_controls)
        view_bar.setContentsMargins(0, 0, 0, 0)
        view_bar.setSpacing(3)
        self._layer_group = QtWidgets.QButtonGroup(self)
        self._layer_group.setExclusive(True)
        self._layer_buttons = {}
        for key, label, tip in (
            ("all", "全部", "显示全部相互作用。"),
            ("polar", "极性", "突出氢键、水桥、卤键与金属配位；其余接触淡化但保留。"),
            ("hydrophobic", "疏水", "突出疏水接触；其余接触淡化但保留。"),
            ("ionic_pi", "盐桥/π", "突出盐桥、π–π 堆积与阳离子–π；其余接触淡化但保留。"),
        ):
            pill = QtWidgets.QPushButton(label)
            pill.setObjectName("iiLayerPill")
            pill.setCheckable(True)
            pill.setMinimumWidth(0)
            pill.setCursor(_QT.PointingHandCursor)
            pill.setToolTip(tip)
            pill.clicked.connect(lambda _c=False, k=key: self.set_layer(k))
            self._layer_group.addButton(pill)
            self._layer_buttons[key] = pill
            view_bar.addWidget(pill)
        self._layer_buttons["all"].setChecked(True)
        view_bar.addStretch(1)
        self.detail_label = QtWidgets.QLabel("细节层级")
        self.detail_label.setMinimumWidth(0)
        view_bar.addWidget(self.detail_label)
        self.detail_combo = TargetComboBox()
        self.detail_combo.setMinimumWidth(0)
        self.detail_combo.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.detail_combo.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.detail_combo.setMinimumContentsLength(4)
        for text, key in (("自动", "auto"), ("总览 (L0)", "overview"),
                          ("官能团 (L1)", "functional"), ("全化学 (L2)", "chemical")):
            self.detail_combo.addItem(text, key)
        self.detail_combo.setToolTip("自动：按拥挤程度选择；总览：类型化残基标签；官能团：接触端官能团；全化学：完整侧链结构。")
        self.detail_combo.currentIndexChanged.connect(lambda _i: self.set_detail_level(self.detail_combo.currentData()))
        view_bar.addWidget(self.detail_combo, 1)
        layout.addWidget(self.view_controls)
        self.view_controls.hide()
        self.status_row = QtWidgets.QWidget()
        self.status_row.setMinimumHeight(26)
        status_bar = QtWidgets.QHBoxLayout(self.status_row)
        status_bar.setContentsMargins(0, 0, 0, 0)
        status_bar.setSpacing(6)
        self.peptide_controls = QtWidgets.QWidget(self.status_row)
        peptide_bar = QtWidgets.QHBoxLayout(self.peptide_controls)
        peptide_bar.setContentsMargins(0, 0, 0, 0)
        peptide_bar.setSpacing(6)
        self.overview_button = DiagramBackButton()
        peptide_bar.addWidget(self.overview_button)
        self.navigation_label = QtWidgets.QLabel("全部接触")
        self.navigation_label.setObjectName("iiDiagramViewLabel")
        peptide_bar.addWidget(self.navigation_label)
        self.overview_button.clicked.connect(lambda: self.show_peptide_overview(emit=True))
        self.back_shortcut = QtWidgets.QShortcut(QtGui.QKeySequence("Alt+Left"), self)
        self.back_shortcut.setContext(_QT.WidgetWithChildrenShortcut)
        self.back_shortcut.activated.connect(self.overview_button.click)
        self.back_shortcut.setEnabled(False)
        self.overview_button.hide()
        self.overview_button.setEnabled(False)
        status_bar.addWidget(self.peptide_controls)
        self.peptide_controls.hide()
        self.count_label = QtWidgets.QLabel("尚无配体结构")
        self.count_label.setWordWrap(True)
        status_bar.addWidget(self.count_label, 1)
        layout.addWidget(self.status_row)
        self.progress_widget = DiagramProgress(self,self)
        layout.addWidget(self.progress_widget)
        self.scene = QtWidgets.QGraphicsScene(self)
        self.view = _DiagramView(self)
        self.view.setMinimumHeight(112)
        self.view.setScene(self.scene)
        self.view.installEventFilter(self)
        self.view.viewport().installEventFilter(self)
        self.zoom_overlay = QtWidgets.QFrame(self.view.viewport())
        self.zoom_overlay.setObjectName("iiZoomOverlay")
        zoom_row = QtWidgets.QHBoxLayout(self.zoom_overlay)
        zoom_row.setContentsMargins(4, 2, 4, 2)
        zoom_row.setSpacing(2)
        self.zoom_out = QtWidgets.QPushButton("−", self.zoom_overlay)
        self.zoom_in = QtWidgets.QPushButton("+", self.zoom_overlay)
        self.zoom_readout = QtWidgets.QLabel("100%", self.zoom_overlay)
        self.zoom_readout.setObjectName("iiZoomReadout")
        self.zoom_readout.setAlignment(_QT.AlignCenter)
        self.zoom_readout.setMinimumWidth(34)
        self.fit_button = QtWidgets.QPushButton("适应", self.zoom_overlay)
        self.fit_button.setObjectName("iiZoomFit")
        self.fit_button.setAccessibleName("配体图适应画布")
        self.fit_button.clicked.connect(self.fit_width)
        for button, factor in ((self.zoom_out, 1/1.2), (self.zoom_in, 1.2)):
            button.setObjectName("iiZoomStep")
            button.setFixedSize(22, 22)
            button.clicked.connect(lambda _checked=False, f=factor: self.zoom(f))
        zoom_row.addWidget(self.zoom_out)
        zoom_row.addWidget(self.zoom_readout)
        zoom_row.addWidget(self.zoom_in)
        zoom_row.addWidget(self.fit_button)
        self.zoom_overlay.adjustSize()
        self.zoom_overlay.raise_()
        layout.addWidget(self.view, 1)
        self.legend = QtWidgets.QLabel()
        self.legend.setWordWrap(True)
        layout.addWidget(self.legend)
        self.hint = QtWidgets.QLabel("点击残基或相互作用线联动三维；Ctrl＋滚轮缩放。")
        self.hint.setWordWrap(True)
        layout.addWidget(self.hint)
        self.disclaimer = QtWidgets.QLabel(_DISCLAIMER)
        self.disclaimer.setObjectName("iiDiagramDisclaimer")
        self.disclaimer.setWordWrap(True)
        layout.addWidget(self.disclaimer)
        self.setMinimumWidth(0)
        from .i18n import install_live_i18n
        install_live_i18n(self, self._on_language_changed)

    def _on_language_changed(self):
        if self.isVisible() and self.result is not None and not self._layout_deferred:
            self._rebuild()

    def layout_progress_state(self):
        elapsed = (monotonic()-self._progress_started if self._progress_started is not None
                   else self._progress_elapsed)
        return dict(active=self._progress_started is not None,stage=self._progress_stage,
                    elapsed=max(0.,elapsed),status=self._progress_status)

    def _begin_layout_progress(self,key):
        if self._peptide_plan is None:
            # Initial/failed empty-state text is not evidence about this new
            # job. Keep the loading canvas neutral while the stage bar runs.
            self._clear_drawing()
            self.scene.setSceneRect(0,0,1000,600)
        self._progress_key = key
        self._progress_started = monotonic()
        self._progress_stage = '准备生成任务'
        self._progress_status = 'running'
        self._progress_elapsed = 0.
        self.export_action.setEnabled(False)
        self._progress_timer.start()
        self.progress_changed.emit()

    def _set_layout_stage(self,stage):
        if self._progress_started is not None:
            self._progress_stage = str(stage)
            self.progress_changed.emit()

    def _end_layout_progress(self,status='idle'):
        if self._progress_started is None and self._progress_status == status:
            return
        if self._progress_started is not None:
            self._progress_elapsed = max(0.,monotonic()-self._progress_started)
        self._progress_started = None
        self._progress_key = None
        self._progress_status = status
        self._progress_timer.stop()
        self.progress_changed.emit()

    def _layout_progress(self,key,stage):
        if key == self._layout_job_key and key == self._progress_key:
            self._set_layout_stage(stage)

    def kind_color(self, kind):
        color = QtGui.QColor.fromRgbF(*COLORS.get(kind, (.5, .5, .5)))
        return QtGui.QColor(_legible(color.name(), (self.theme.values["base"],))) if self.theme else color

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet("""
          QWidget#iiLigandDiagram {background:%(base)s; color:%(text)s; font-family:"Segoe UI Variable Text","Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
          QWidget#iiLigandDiagram QLabel {background:transparent; color:%(muted)s; font-size:12px;}
          QWidget#iiLigandDiagram QLabel#iiDiagramViewLabel {color:%(text)s; font-size:12px; font-weight:600;}
          QWidget#iiLigandDiagram QLabel#iiDiagramDisclaimer {color:%(muted)s; font-size:11px;}
          QWidget#iiLigandDiagram QPushButton {background:%(surface)s; color:%(text)s; border:1px solid %(border)s;
            border-radius:6px; font-size:12px; padding:0 8px; min-height:24px; max-height:24px;}
          QWidget#iiLigandDiagram QPushButton:hover {background:%(hover)s; border-color:%(accent)s;}
          QWidget#iiLigandDiagram QPushButton:disabled {color:%(disabled_ink)s; background:%(base)s; border-color:%(divider)s;}
          QWidget#iiLigandDiagram QPushButton#iiOpenDiagramWindow {background:%(accent_bg)s;color:%(accent)s;
            border:1px solid %(accent_border)s;border-radius:6px;padding:0 9px;min-height:24px;max-height:24px;font-weight:600;}
          QWidget#iiLigandDiagram QPushButton#iiOpenDiagramWindow:hover {background:%(selected)s;color:%(select_ink)s;border-color:%(accent)s;}
          QWidget#iiLigandDiagram QPushButton#iiLayerPill {border-radius:11px; padding:0 7px; min-height:22px; max-height:22px; font-size:11px;}
          QWidget#iiLigandDiagram QPushButton#iiLayerPill:checked {background:%(selected)s; color:%(select_ink)s; border-color:%(accent)s; font-weight:600;}
          QWidget#iiLigandDiagram QComboBox {font-size:12px; padding:0 8px; min-height:24px; max-height:24px; border-radius:6px;}
          QWidget#iiLigandDiagram QComboBox[selectorChrome="true"] {padding:0 26px 0 8px;}
          QWidget#iiLigandDiagram QComboBox[selectorChrome="true"]::drop-down {width:24px; border:0; background:transparent;}
          QWidget#iiLigandDiagram QComboBox[selectorChrome="true"]::down-arrow {image:none; width:0; height:0;}
          QWidget#iiLigandDiagram QGraphicsView {background:%(canvas)s; border:1px solid %(divider)s; border-radius:8px;}
          QFrame#iiZoomOverlay {background:%(surface)s; border:1px solid %(border)s; border-radius:6px;}
          QWidget#iiLigandDiagram QPushButton#iiZoomStep {
            background:transparent; color:%(text)s; border:0; border-radius:4px;
            padding:0px; min-height:0px; max-height:16777215; font-size:13px; font-weight:600;
          }
          QWidget#iiLigandDiagram QPushButton#iiZoomFit {
            background:transparent; color:%(text)s; border:0; border-left:1px solid %(divider)s;
            border-radius:0px; padding:0px 7px; min-height:22px; max-height:22px; font-size:12px;
          }
          QWidget#iiLigandDiagram QPushButton#iiZoomStep:hover,
          QWidget#iiLigandDiagram QPushButton#iiZoomFit:hover {background:%(hover)s; border-color:transparent;}
          QLabel#iiZoomReadout {color:%(muted)s; font-size:11px; padding:0 3px;}
        """ % theme.values)
        self.expand_button.setIcon(line_icon("popout", theme.values["accent"], 13))
        self.overview_button.apply_theme(theme)
        self.progress_widget.apply_theme(theme)
        self.layout_menu.setPalette(theme.palette(self.layout_menu.palette()))
        self.layout_menu.setAttribute(_QT.WA_TranslucentBackground,False)
        self.layout_menu.setAutoFillBackground(True)
        self.layout_menu.setStyleSheet("QMenu {background:%(surface)s;color:%(text)s;border:1px solid %(border)s;border-radius:0;padding:6px 4px;} QMenu::item {padding:6px 20px;border-radius:4px;} QMenu::item:selected {background:%(selected)s;color:%(select_ink)s;} QMenu::separator {height:1px;background:%(border)s;margin:4px 8px;}" % theme.values)
        self.scene.setBackgroundBrush(QtGui.QColor(theme.values["canvas"]))
        if self._expanded_dialog is not None:
            self._expanded_dialog.apply_theme()
        self._rebuild()
        self._position_zoom_overlay()

    def set_rows(self, result, visible_indices, *, defer=False):
        self._layout_deferred = bool(defer and result is not None)
        indices = list(dict.fromkeys(visible_indices))
        if result is self.result and indices == self.visible_indices:
            if self._layout_deferred and self._layout_job_key is not None:
                self._defer_layout()
            elif not self._layout_deferred and self._layout_pending:
                self.ensure_layout()
            return
        self.cancel_local_arrangement()
        same_run = result is self.result
        self.result, self.visible_indices = result, indices
        if not same_run:
            self._layout_job.cancel()
            self._layout_job_key = None
            self._editors.clear()
            self._saved_editor_states.clear()
            self._editor = None
            self._selected_fragment = None
            self._selected_fragments.clear()
            self._structure = result.get("chemical_structure") if result else None
            self._structure_error = None
            if self._structure:
                # Match the analysis conformer and occupancy policy exactly;
                # drawing raw alt A/B context would create a false molecule.
                try:
                    self._structure = prepare_chemical_structure(self._structure, result.get("parameters"))
                except (ValueError, TypeError, KeyError) as error:
                    self._structure = None
                    self._structure_error = str(error)
            self._candidates = ligand_candidates(self._structure)
            if result and result.get("selection_resolution", {}).get("active"):
                region = single_region_candidate(self._structure)
                if region:
                    self._candidates.insert(0, region)
            self._candidates.extend(peptide_candidates(self._structure, include_atoms=False) if self._structure else [])
            self._layout_cache.clear()
            self._peptide_models.clear()
            self._peptide_layouts.clear()
            self._peptide_detail_index = self._peptide_last_activated = None
            self._peptide_overview_camera = None
            self._selected_pair = self._selected_index = None
            self._selected_members = []
            self._manual_zoom = False
            self._pending_restore_camera = None
            previous = self._ligand_key
            self.ligand_selector.blockSignals(True)
            self.ligand_selector.clear()
            for candidate in self._candidates:
                self.ligand_selector.addItem(candidate.get("label") or _short(candidate["key"]), candidate["key"])
                self.ligand_selector.setItemData(self.ligand_selector.count()-1, candidate["key"], _QT.ToolTipRole)
            selected = next((n for n, c in enumerate(self._candidates) if c["key"] == previous), 0)
            if result and result.get("selection_resolution", {}).get("active"):
                # A previous receptor contour can have the same chain key in
                # a new regional run. Start from its newly chosen B region;
                # explicit workspace restoration applies saved view state later.
                selected = next((n for n, c in enumerate(self._candidates) if c.get("side") == "B"), selected)
            self.ligand_selector.setCurrentIndex(selected if self._candidates else -1)
            self._ligand_key = self._candidates[selected]["key"] if self._candidates else None
            self.ligand_selector.blockSignals(False)
        if self._peptide_detail_index not in self.visible_indices:
            self._peptide_detail_index = self._peptide_last_activated = None
        if result is None:
            self._layout_pending = False
            self._rendered_result = None
            self._pending_restore_camera = None
            self._clear_drawing()
        self._rebuild()

    def _defer_layout(self):
        """Keep detached source state, without starting an invisible drawing."""
        self.cancel_fragment_preview()
        self.cancel_local_arrangement()
        self._layout_job.cancel()
        self._layout_job_key = None
        self._fit_timer.stop(); self._drop_timer.stop()
        self._layout_pending = True
        # A previous scene may remain for camera continuity, but cannot
        # represent this pending source/filter/candidate in any export.
        self._rendered_result = None
        candidate = next((c for c in self._candidates if c['key'] == self._ligand_key), None)
        self._peptide_mode = bool(candidate and candidate.get('residue_keys'))
        self._small_molecule_mode = bool(candidate and not self._peptide_mode)
        self._set_scene_interactive(False)
        self.count_label.setText('切换到配体图时生成 · 已保留当前结果与筛选')
        self.hint.setText('二维结构图按需排布，不影响接触表格、三维显示或分析结果。')
        for button in (self.fit_button, self.zoom_in, self.zoom_out):
            button.setEnabled(False)
        self.expand_button.setEnabled(bool(candidate))
        self._sync_navigation()
        self._sync_layout_actions()

    def ensure_layout(self):
        """Activate the most recent deferred source once, when it is needed."""
        self._layout_deferred = False
        if self._layout_pending:
            self._layout_pending = False
            self._rebuild()
        return self.has_diagram()

    def showEvent(self, event):
        super().showEvent(event)
        self.ensure_layout()

    def _change_ligand(self, index):
        key = self.ligand_selector.itemData(index) if index >= 0 else None
        if key == self._ligand_key:
            return
        self.cancel_local_arrangement()
        self._ligand_key = key
        self._selected_fragments.clear();self._selected_fragment=None
        self._manual_zoom = False
        self._selected_pair = self._selected_index = None
        self._selected_members = []
        self._peptide_detail_index = self._peptide_last_activated = None
        self._peptide_overview_camera = None
        self._pending_restore_camera = None
        self._rebuild()

    def _clear_drawing(self):
        self.cancel_fragment_preview()
        self.scene.clear()
        self.pair_indices, self.pair_edges, self.node_items, self.atom_items = {}, {}, {}, {}
        self.number_items = {}
        self.fragment_groups = {}
        self._focus_registry = None
        self._peptide_plan = self._small_molecule_plan = None

    def _empty(self, message, *, keep_window=False):
        self._clear_drawing()
        self._sync_navigation()
        self.count_label.setText("尚无配体结构")
        self.legend.clear()
        self.hint.clear()
        if self._expanded_dialog is not None and not keep_window:
            self._expanded_dialog.close()
        font = QtGui.QFont(self.font())
        font.setPixelSize(13)
        text = self.scene.addText(message, font)
        text.setDefaultTextColor(QtGui.QColor(self.theme.values["muted"]))
        text.setTextWidth(270)
        text.setPos(10, 20)
        self.scene.setSceneRect(0, 0, 295, max(150, text.boundingRect().height()+45))
        self._sync_edit_canvas()
        for button in (self.fit_button, self.zoom_in, self.zoom_out, self.expand_button):
            button.setEnabled(False)
        self._fit_timer.start(0)

    def _rebuild(self):
        if self._layout_deferred and self.result is not None:
            self._defer_layout()
            return
        self._layout_pending = False
        if self.has_active_drag():
            drag=self._fragment_drag
            if (self.result is drag['result'] and self._ligand_key==drag.get('candidate')
                    and tuple(self.visible_indices)==drag.get('indices')
                    and self._editing_enabled and self._peptide_detail_index is None
                    and self._stable_layout==drag.get('stable')):
                self._drag_rebuild_pending=True
                return
        self.cancel_fragment_preview()
        self._drop_timer.stop()
        center = self.view.mapToScene(self.view.viewport().rect().center())
        if self._expanded_dialog is not None:
            self._expanded_dialog.before_scene_change()
        self._peptide_mode = False
        self._small_molecule_mode = False
        if not self.theme:
            return
        if not self._structure:
            self._empty(("化学结构快照无法读取：\n" + self._structure_error) if self._structure_error else
                        "本次结果没有完整化学结构快照。\n重新分析后可显示配体的二维化学图。")
            return
        candidate = next((c for c in self._candidates if c["key"] == self._ligand_key), None)
        self._peptide_mode = bool(candidate and candidate.get("residue_keys"))
        self._small_molecule_mode = bool(candidate and not self._peptide_mode)
        self.peptide_controls.setVisible(self._uses_structure_diagram())
        self.disclaimer.setText(_PEPTIDE_DISCLAIMER if self._peptide_mode else _DISCLAIMER)
        self.ligand_selector.setEnabled(bool(self._candidates))
        if candidate is None:
            self._empty("目标中没有可绘制的小分子或多肽链。\n请检查目标选区与结构快照。")
            return
        self._build_peptide(candidate, center)

    def _uses_structure_diagram(self):
        return self._peptide_mode or self._small_molecule_mode

    def _sync_navigation(self):
        available = self._uses_structure_diagram() and self.has_diagram()
        detail = available and self._peptide_detail_index is not None
        self.peptide_controls.setVisible(available)
        self.overview_button.setVisible(detail)
        self.overview_button.setEnabled(detail)
        self.back_shortcut.setEnabled(detail)
        self.navigation_label.setText("单条详情" if detail else "全部接触")
        self._sync_view_controls(available, detail)

    def _sync_view_controls(self, available=None, detail=None):
        if available is None:
            available = self._uses_structure_diagram() and self.has_diagram()
        if detail is None:
            detail = bool(available and self._peptide_detail_index is not None)
        self.view_controls.setVisible(bool(available and not detail))
        for key, button in self._layer_buttons.items():
            button.blockSignals(True)
            button.setChecked(key == self._layer)
            button.blockSignals(False)
        index = self.detail_combo.findData(self._detail_level)
        self.detail_combo.blockSignals(True)
        self.detail_combo.setCurrentIndex(max(0, index))
        self.detail_combo.blockSignals(False)
        self.detail_combo.setEnabled(self._diagram_style != "classic")

    def set_detail_level(self, level="auto"):
        value = str(level or "auto").lower()
        if value not in ("auto", "overview", "functional", "chemical"):
            value = "auto"
        index = self.detail_combo.findData(value)
        self.detail_combo.blockSignals(True)
        self.detail_combo.setCurrentIndex(max(0, index))
        self.detail_combo.blockSignals(False)
        if value == self._detail_level:
            return
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        self._detail_level = value
        self._editors.clear()
        self._editor = None
        if self.result is not None:
            self._rebuild()

    def set_layer(self, layer="all"):
        """Dim (never drop) contacts outside the chosen interaction layer."""
        value = str(layer or "all").lower()
        if value not in self._layer_buttons:
            value = "all"
        for key, button in self._layer_buttons.items():
            button.blockSignals(True)
            button.setChecked(key == value)
            button.blockSignals(False)
        if value == self._layer:
            return
        self._layer = value
        if self.result is not None and self._peptide_plan is not None:
            self._rebuild()

    def focus_contacts(self, indices=None):
        """Live-only hover focus: dim everything not connected to these source indices."""
        apply_focus(self, indices)

    def activate_peptide_fragment(self, occurrence):
        """Click a residue pill/chip to highlight its contacts and sync the 3D viewport."""
        reg = getattr(self, "_focus_registry", None)
        indices = sorted(reg["occ_contacts"].get(str(occurrence), ())) if reg else []
        if not indices:
            return False
        first = indices[0]
        row = self.result["interactions"][first] if self.result and first < len(self.result.get("interactions", ())) else None
        self._selected_pair = (row["a_residue"], row["b_residue"]) if row else None
        self._selected_index = None
        self._as_pair = True
        self._selected_members = list(indices)
        self._update_highlights()
        self.picked.emit(list(indices), None, True, True)
        return True

    @staticmethod
    def _candidate_contains(candidate, residue):
        return residue in candidate.get("residue_keys", (candidate["key"],))

    def _set_scene_interactive(self,enabled):
        self.view.setInteractive(bool(enabled))
        if self._expanded_dialog is not None:
            self._expanded_dialog.diagram_view.setInteractive(bool(enabled))

    def set_async_layout(self, enabled=True):
        """Enable nonblocking GUI use; synchronous mode remains for scripting."""
        self._async_layout = bool(enabled)

    def _layout_indices(self):
        if self._stable_layout and self._peptide_detail_index is None:
            return tuple(range(len(self.result.get("interactions", ()))))
        return tuple(self.visible_indices)

    def _build_peptide(self, candidate, center):
        if self._peptide_detail_index not in self.visible_indices:
            self._peptide_detail_index = self._peptide_last_activated = None
        if self._selected_index not in self.visible_indices and not self._as_pair:
            self._selected_pair = self._selected_index = None
            self._selected_members = []
        indices = self._layout_indices()
        cache_key = (candidate["key"], indices)
        view_flags = (self._compact_receptors, self._show_index, self._consolidate_receptors,
                      self._diagram_style, self._detail_level)
        plan_key = cache_key + (self._peptide_detail_index,) + view_flags
        job_key = (id(self.result), plan_key)
        if plan_key in self._peptide_layouts:
            self._layout_job.cancel()
            self._layout_job_key = None
            self._finish_plan(self._peptide_models[cache_key],self._peptide_layouts[plan_key],cache_key,center)
            return
        asynchronous = self._async_layout and self._peptide_detail_index is None
        if asynchronous and job_key == self._layout_job_key:
            return
        if asynchronous:
            self._begin_layout_progress(job_key)
        try:
            structure,rows,candidate_copy,roles = layout_snapshot(self._structure,self.result.get("interactions",[]),
                candidate,self.result.get("chemical_structure") or self._structure)
        except Exception as error:
            self.count_label.setText('配体图生成失败')
            self.hint.setText('生成失败 · '+str(error))
            self._end_layout_progress('failed')
            raise
        peptide,detail = self._peptide_mode,self._peptide_detail_index
        compact_receptors,show_index,consolidate_receptors,diagram_style,detail_level = view_flags
        context = json.dumps([cache_key[0],list(cache_key[1])],ensure_ascii=False,separators=(",",":"))
        editor_state = deepcopy(self._saved_editor_states.get(context))
        prepare_editor = detail is None and context not in self._editors
        visible_indices,stable = tuple(self.visible_indices),self._stable_layout
        def compute():
            report_layout_stage('准备化学结构')
            build = build_peptide_model if peptide else build_small_molecule_model
            model = annotate_region_model(build(structure,rows,candidate_copy,visible_indices=indices),roles)
            report_layout_stage('优化残基与连线布局')
            if peptide:
                raw_plan = _call_layout(
                    layout_peptide, model, width=1000, detail_index=detail,
                    compact_receptors=compact_receptors,
                    consolidate_receptors=consolidate_receptors,
                    show_index=show_index,
                    style=diagram_style, detail_level=detail_level,
                )
            else:
                raw_plan = _call_layout(
                    layout_small_molecule, model, width=1000, detail_index=detail,
                    compact_receptors=compact_receptors,
                    show_index=show_index,
                    style=diagram_style, editorial=(diagram_style != "classic"),
                    detail_level=detail_level,
                )
            plan = bind_occurrences(annotate_region_plan(raw_plan,model))
            report_layout_stage('准备图形')
            prepared = None
            if prepare_editor:
                warning = ''
                try:
                    editor = DiagramEditor(plan,editor_state)
                except ValueError:
                    editor = DiagramEditor(plan)
                    warning = "已保存的排布不再适合当前结构，已恢复自动排布。"
                prepared = dict(context=context,state=editor_state,editor=editor,
                    indices=visible_indices,stable=stable,warning=warning,
                    display=visible_plan(editor.plan,visible_indices,stable))
            return model,plan,prepared
        if asynchronous:
            if job_key != self._layout_job_key:
                self._layout_job_key=job_key
                self._layout_job.request(job_key,compute)
            self._set_scene_interactive(False)
            self.count_label.setText("正在更新配体图 · 保留上一张图" if self._peptide_plan else "正在生成配体图")
            self.hint.setText("排布完成后自动更新；可在“布局”菜单取消。")
            self._sync_layout_actions()
            self.progress_changed.emit()
            return
        self._layout_job.cancel()
        self._layout_job_key=None
        try:
            model,plan,prepared=compute()
            self._peptide_models[cache_key],self._peptide_layouts[plan_key]=model,plan
            self._finish_plan(model,plan,cache_key,center,prepared)
        except (ValueError,TypeError,KeyError) as error:
            self._empty("化学结构图无法生成：\n"+str(error))

    def _layout_ready(self,key,value):
        if key != self._layout_job_key or key[0] != id(self.result):
            return
        self._layout_job_key=None
        model,plan=value[:2]
        prepared=value[2] if len(value)>2 else None
        plan_key=key[1]; cache_key=plan_key[:2]
        current_flags=(self._compact_receptors,self._show_index,self._consolidate_receptors,
                       self._diagram_style,self._detail_level)
        if (plan_key[0] != self._ligand_key or plan_key[2] != self._peptide_detail_index
                or plan_key[3:] != current_flags):
            self._end_layout_progress()
            return
        self._peptide_models[cache_key],self._peptide_layouts[plan_key]=model,plan
        center=self.view.mapToScene(self.view.viewport().rect().center())
        self._set_layout_stage('绘制配体图')
        try:
            self._finish_plan(model,plan,cache_key,center,prepared)
        except Exception as error:
            self._end_layout_progress('failed')
            self._empty("化学结构图无法绘制：\n"+str(error),keep_window=True)
            self.count_label.setText('配体图生成失败')
            self.hint.setText('生成失败 · '+str(error))
            self._layout_pending = bool(self.result and self._candidates)
            self._end_layout_progress('failed')
            self._sync_layout_actions()
            self._sync_expanded_context()

    def _layout_failed(self,key,error):
        if key != self._layout_job_key:
            return
        self._layout_job_key=None
        if self._rendered_result is self.result:
            self._set_scene_interactive(True)
            self.hint.setText("排布未完成，保留上一张图："+error)
        else:
            self._empty("化学结构图无法生成：\n"+error,keep_window=True)
            self.hint.setText('生成失败 · '+error)
        self.count_label.setText('配体图生成失败 · 可重新排布')
        self._layout_pending = bool(self.result and self._candidates)
        self._end_layout_progress('failed')
        self._sync_layout_actions()
        self._sync_expanded_context()

    def _layout_busy_changed(self,busy):
        self.cancel_layout_action.setEnabled(bool(busy))
        if not busy and self._progress_started is not None:
            self._end_layout_progress()

    def cancel_layout(self):
        self.cancel_local_arrangement()
        self._layout_job.cancel()
        self._layout_job_key=None
        self._set_scene_interactive(self._rendered_result is self.result)
        self._layout_pending = bool(self.result and self._candidates)
        self.count_label.setText('已取消排布 · 保留上一张图' if self._peptide_plan else '已取消生成配体图')
        self.hint.setText('可切换回“配体图”重试，或在“布局”菜单选择重新排布；分析数据已保留。')
        self._end_layout_progress('cancelled')
        self._sync_layout_actions()
        self._sync_expanded_context()

    def _finish_plan(self,model,base,cache_key,center,prepared=None):
        self._layout_pending = False
        detail=self._peptide_detail_index is not None
        restore_warning=''
        if len(self._peptide_layouts)>24:
            keep=cache_key+(self._peptide_detail_index,self._compact_receptors,self._show_index,self._consolidate_receptors,self._diagram_style,self._detail_level)
            self._peptide_layouts={keep:base}
            self._peptide_models={cache_key:model}
        self._editor=None
        if not detail:
            context=json.dumps([cache_key[0],list(cache_key[1])],ensure_ascii=False,separators=(",",":"))
            if context not in self._editors:
                try:
                    same_state = bool(prepared is not None and prepared['context']==context
                                      and prepared['state']==self._saved_editor_states.get(context))
                except (ValueError,TypeError):
                    same_state = False
                if same_state:
                    self._editors[context]=prepared['editor']
                    restore_warning=prepared['warning']
                else:
                    try:
                        self._editors[context]=DiagramEditor(base,self._saved_editor_states.get(context))
                    except ValueError:
                        self._editors[context]=DiagramEditor(base)
                        restore_warning="已保存的排布不再适合当前结构，已恢复自动排布。"
            self._editor,self._editor_context=self._editors[context],context
            if len(self._editors)>12:
                old=next(key for key in self._editors if key!=context)
                self._saved_editor_states[old]=self._editors.pop(old).snapshot()
            if (prepared is not None and self._editor is prepared['editor']
                    and prepared['indices']==tuple(self.visible_indices) and prepared['stable']==self._stable_layout):
                plan=prepared['display']
            else:
                plan=visible_plan(self._editor.plan,self.visible_indices,self._stable_layout)
        else:
            plan=deepcopy(base)
        self._clear_drawing()
        self._peptide_plan=plan
        plan['render_state']=dict(
            layer='all' if detail else self._layer,
            detail_level=str(plan.get('resolved_detail_level') or plan.get('detail_level') or self._detail_level))
        self._small_molecule_plan=plan if self._small_molecule_mode else None
        self._rendered_result,self._rendered_candidate=self.result,self._ligand_key
        self._rendered_indices=tuple(self.visible_indices)
        self._set_scene_interactive(True)
        rendered=render_peptide_scene(self,plan)
        for name in ("pair_indices","pair_edges","node_items","atom_items","number_items","fragment_groups"):
            setattr(self,name,rendered.get(name,{}))
        indices={row["index"] for row in model.get("rows",())}
        detail = self._peptide_detail_index is not None
        self._sync_navigation()
        count = len(plan.get("contacts", ()))
        caption = "单条接触" if detail else "固定排布" if self._stable_layout else "紧凑总览"
        snapshot = "旧快照 · " if self.result.get("source_validation", {}).get("status") == "changed" else ""
        self.count_label.setText(snapshot + "{} · {} / {} 条 · {} 处残基结构".format(
            caption, count, len(indices), len(plan.get("fragments", ()))))
        warnings = model.get("warnings", ())
        if detail:
            current_row = next(row for row in model["rows"] if row["index"] == self._peptide_detail_index)
            warnings = current_row.get("source_warnings", ())
        warning_text = [str(w.get("message") or w.get("code") or w) if isinstance(w, dict) else str(w) for w in warnings]
        self._peptide_warning = "；".join(dict.fromkeys(warning_text))
        self.hint.setText(restore_warning or self._peptide_warning or (
            "点击左上方“返回全部接触”或按 Alt＋← 返回总览；Ctrl＋滚轮缩放。" if detail else
            "点击距离标注、索引或虚线查看单条接触；~ 表示肽链截断；Ctrl＋滚轮缩放。"))
        rows_all = model.get("rows", ())
        kinds = [(kind, sum(1 for row in rows_all if row["type"] == kind)) for kind in COLORS]
        kinds = [(kind, cnt) for kind, cnt in kinds if cnt > 0]
        has_hyd_arc = any(c.get("hydrophobic_arc") or c.get("hydrophobic_connected") for c in plan.get("contacts", ()))
        dark_bg = self.theme and self.theme.values.get("base", "#333333").lower() in ("#1e1e1e", "#202020", "#222222", "#333333")
        hyd_col = "#4ade80" if dark_bg else "#15803d"
        type_legend = "　".join("<span style='color:{}'>{}{} {} ({})</span>".format(
            hyd_col if (kind == "hydrophobic" and has_hyd_arc) else self.kind_color(kind).name(),
            "⌒" if (kind == "hydrophobic" and has_hyd_arc) else "┄",
            "▸" if kind in ("hbond", "halogen_bond") else "",
            escape(_NAMES.get(kind, kind)), cnt) for kind, cnt in kinds)
        ribbon_hex = ribbon_colors(bool(dark_bg))[1]
        if plan.get("spine"):
            spine_hex = "#94a3b8" if dark_bg else "#64748b"
            ribbon_chip = "<span style='color:{}'>━</span> 多肽序列主脊 (N→C)".format(spine_hex)
            type_legend = (type_legend + "　" + ribbon_chip) if type_legend else ribbon_chip
            self.disclaimer.setText(_STRIP_DISCLAIMER)
        elif plan.get("ribbon_style") == "gradient_3d" and plan.get("trace"):
            ribbon_chip = "<span style='color:{}'>━</span> 多肽真形主链 (N→C)".format(ribbon_hex)
            type_legend = (type_legend + "　" + ribbon_chip) if type_legend else ribbon_chip
        region_legend = self.region_legend_html()
        self.legend.setText((region_legend + "<br>" if region_legend else "") + type_legend
                            + ("<br>虚线：符合判据　点线：候选　箭头：供体 → 受体" if kinds else ""))
        self.legend.setToolTip("A/B 表示分析目标身份，链名保留原结构标识。标题颜色区分区域，虚线颜色表示相互作用类型。"
                               if region_legend else "")
        for button in (self.fit_button, self.zoom_in, self.zoom_out, self.expand_button):
            button.setEnabled(bool(self.atom_items))
        self._sync_edit_canvas()
        if self._editing_enabled and not detail:
            self.hint.setText('编辑布局 · 在边框内拖动残基，重叠仅提示；Esc 取消，布局菜单可撤销。'+
                              (' '+self._peptide_warning if self._peptide_warning else ''))
        if self._manual_zoom:
            self.view.centerOn(center)
        else:
            self._fit_timer.start(0)
        self._sync_expanded_context()
        self._update_highlights()
        self._sync_layout_actions()
        if self._pending_restore_camera:
            state=self._pending_restore_camera
            self._pending_restore_camera=None
            self._restore_camera(state)
        self._end_layout_progress('complete')
        self.layout_finished.emit()

    def _sync_layout_actions(self):
        available=self._editor is not None and self._peptide_detail_index is None and self.has_diagram()
        in_overview=self._uses_structure_diagram() and self._peptide_detail_index is None
        self.style_editorial_action.setEnabled(in_overview)
        self.style_loops_action.setVisible(self._peptide_mode)
        self.style_loops_action.setEnabled(in_overview and self._peptide_mode)
        self.style_bipartite_action.setVisible(self._peptide_mode)
        self.style_bipartite_action.setEnabled(in_overview and self._peptide_mode)
        self.style_classic_action.setEnabled(in_overview)
        self.advanced_menu.menuAction().setVisible(self._peptide_mode)
        self.advanced_menu.menuAction().setEnabled(in_overview and self._peptide_mode)
        self.edit_action.setEnabled(available)
        self.compact_receptors_action.setEnabled(in_overview)
        self.consolidate_receptors_action.setVisible(self._peptide_mode)
        self.consolidate_receptors_action.setEnabled(in_overview and self._peptide_mode)
        self.show_index_action.setEnabled(in_overview)
        valid={key for key,group in self.fragment_groups.items() if getattr(group,'_base_opacity',group.opacity())>.4}
        self._selected_fragments.intersection_update(valid)
        if self._selected_fragment not in valid:self._selected_fragment=None
        self.lock_action.setEnabled(available and bool(self._selected_fragments))
        self.arrange_action.setEnabled(available and self._editing_enabled and self._arrange_job_key is None and bool(self._selected_fragments-self._editor.locked))
        self.clear_fragments_action.setEnabled(bool(self._selected_fragments))
        selected=next((n for n in (self._peptide_plan or {}).get('fragments',())
                       if n.get('occurrence',n['key'])==self._selected_fragment),None)
        if selected and self._editor:
            verb='解锁' if self._selected_fragment in self._editor.locked else '锁定'
            self.lock_action.setText(verb+' '+selected['title']['text'])
        else:
            self.lock_action.setText('锁定 / 解锁选中残基')
        self.undo_action.setEnabled(available and bool(self._editor.undo_stack))
        self.redo_action.setEnabled(available and bool(self._editor.redo_stack))
        self.reset_action.setEnabled(available)
        self.export_action.setEnabled(self.has_diagram() and self._layout_job_key is None)
        for group in self.fragment_groups.values():
            group.setSelected(self._editing_enabled and group.occurrence in self._selected_fragments)
            group.update()
        if hasattr(self,'edit_controls'):self.edit_controls.sync()
        if self._expanded_dialog is not None and hasattr(self._expanded_dialog,'edit_controls'):
            self._expanded_dialog.edit_controls.sync()

    def _sync_edit_canvas(self):
        bounds=self.scene.sceneRect()
        editing=self._editing_enabled and self.has_diagram() and self._peptide_detail_index is None
        margin=max(26.,min(bounds.width(),bounds.height())*.035) if editing else 0.
        display=bounds.adjusted(-margin,-margin,margin,margin)
        views=[self.view]
        if self._expanded_dialog is not None:views.append(self._expanded_dialog.diagram_view)
        for view in views:
            if editing:
                if view.sceneRect()!=display:view.setSceneRect(display)
                view._edit_canvas_active=True
            elif getattr(view,'_edit_canvas_active',False):
                # A null rect restores QGraphicsView's normal automatic
                # scene tracking. Never replace an untouched non-edit view's
                # automatic rect: that can schedule a new fit/scrollbar pass
                # while only the other, independent view is being zoomed.
                view.setSceneRect(QtCore.QRectF());view._edit_canvas_active=False
            view.viewport().update()

    def set_editing(self,enabled):
        initial_fit=self._fit_timer.isActive() and not self._manual_zoom
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        self._editing_enabled=bool(enabled)
        if not initial_fit:
            self._manual_zoom=True
            if self._expanded_dialog is not None:self._expanded_dialog.diagram_view.mode='manual'
        self.edit_action.blockSignals(True); self.edit_action.setChecked(bool(enabled)); self.edit_action.blockSignals(False)
        if self.result is not None:
            if initial_fit:self._rebuild()
            else:self._refresh_after_drop()
        self._sync_layout_actions()

    def clear_fragment_selection(self):
        self.cancel_local_arrangement()
        self._selected_fragments.clear();self._selected_fragment=None
        self.scene.clearSelection();self._sync_layout_actions()

    def select_fragment(self,key,additive=False):
        self.cancel_local_arrangement()
        key=str(key)
        if not additive:self._selected_fragments={key}
        elif key in self._selected_fragments:self._selected_fragments.remove(key)
        else:self._selected_fragments.add(key)
        self._selected_fragment=key if key in self._selected_fragments else next(iter(sorted(self._selected_fragments)),None)
        self._sync_layout_actions()

    def arrange_selected_fragments(self):
        self.cancel_fragment_preview()
        if not self.edit_drag_available() or self._editor is None:return False
        keys=set(self._selected_fragments)
        if not keys:
            self.hint.setText('请先点击选择残基；Ctrl＋点击可多选。');return False
        if not keys-self._editor.locked:
            self.hint.setText('所选残基均已锁定，请先解锁再整理。');return False
        if self._async_layout:
            editor=self._editor
            base,state=deepcopy((editor.base,editor.snapshot()))
            token=self._arrange_context()
            self._arrange_job_key=token
            def compute():
                detached=DiagramEditor(base,state)
                report=detached.arrange(keys)
                return detached.snapshot(),report
            self._arrange_job.request(token,compute)
            self.hint.setText('正在后台整理所选残基；其它位置保持不动，可继续浏览或取消。')
            self._sync_layout_actions()
            return True
        report=self._editor.arrange(keys)
        changed=bool(report['deltas'] or report['straight'])
        if changed:self._refresh_after_drop()
        self.hint.setText('已局部整理 {} 个残基，保留其它位置；可一步撤销。'.format(len(keys-self._editor.locked))
                          if changed else '当前局部布局已是本次搜索中更优的位置，未修改。')
        self._sync_layout_actions()
        return changed

    def _arrange_context(self):
        return (id(self.result),id(self._editor),self._ligand_key,tuple(self.visible_indices),
                self._peptide_detail_index,self._editing_enabled,tuple(sorted(self._selected_fragments)),
                json.dumps(self._editor.snapshot(),sort_keys=True) if self._editor is not None else '')

    def cancel_local_arrangement(self):
        if self._arrange_job_key is not None:
            self._arrange_job.cancel();self._arrange_job_key=None

    def _arrange_ready(self,key,value):
        if key!=self._arrange_job_key:return
        self._arrange_job_key=None
        if self.has_active_drag() or key!=self._arrange_context():
            self._sync_layout_actions();return
        state,report=value;changed=bool(report['deltas'] or report['straight'])
        if changed:
            editor=self._editor;previous=editor.snapshot()
            editor.restore(state);editor.undo_stack=(editor.undo_stack+[previous])[-40:];editor.redo_stack=[]
            self._refresh_after_drop()
        self.hint.setText('已局部整理所选残基，保留其它位置；可一步撤销。' if changed else
                          '当前局部布局已是本次搜索中更优的位置，未修改。')
        self._sync_layout_actions()

    def _arrange_failed(self,key,error):
        if key!=self._arrange_job_key:return
        self._arrange_job_key=None;self.hint.setText('局部整理未完成，原布局已保留：'+error)
        self._sync_layout_actions()

    def set_stable_layout(self,enabled=True):
        self.cancel_local_arrangement()
        self._stable_layout=bool(enabled)
        self.stable_action.blockSignals(True); self.stable_action.setChecked(bool(enabled)); self.stable_action.blockSignals(False)
        if self.result is not None:
            self._rebuild()

    def compact_layout(self):
        self.set_stable_layout(False)

    def set_diagram_style(self, style="editorial"):
        raw = str(style).lower()
        value = raw if raw in ("editorial", "editorial_loops", "editorial_bipartite", "classic") else "editorial"
        for action, target in (
            (self.style_editorial_action, "editorial"),
            (self.style_loops_action, "editorial_loops"),
            (self.style_bipartite_action, "editorial_bipartite"),
            (self.style_classic_action, "classic"),
        ):
            action.blockSignals(True)
            action.setChecked(value == target)
            action.blockSignals(False)
        if value == self._diagram_style:
            return
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        self._diagram_style = value
        self._editors.clear()
        self._editor = None
        if self.result is not None:
            self._rebuild()

    def set_compact_receptors(self, enabled=True):
        value = bool(enabled)
        self.compact_receptors_action.blockSignals(True)
        self.compact_receptors_action.setChecked(value)
        self.compact_receptors_action.blockSignals(False)
        if value == self._compact_receptors:
            return
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        self._compact_receptors = value
        self._editors.clear()
        self._editor = None
        if self.result is not None:
            self._rebuild()

    def set_consolidate_receptors(self, enabled=True):
        value = bool(enabled)
        self.consolidate_receptors_action.blockSignals(True)
        self.consolidate_receptors_action.setChecked(value)
        self.consolidate_receptors_action.blockSignals(False)
        if value == self._consolidate_receptors:
            return
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        self._consolidate_receptors = value
        self._editors.clear()
        self._editor = None
        if self.result is not None:
            self._rebuild()

    def set_show_index(self, enabled=True):
        value = bool(enabled)
        self.show_index_action.blockSignals(True)
        self.show_index_action.setChecked(value)
        self.show_index_action.blockSignals(False)
        if value == self._show_index:
            return
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        self._show_index = value
        self._editors.clear()
        self._editor = None
        if self.result is not None:
            self._rebuild()

    def has_active_drag(self):
        return self._fragment_drag is not None

    def edit_drag_available(self):
        return self._editing_enabled and self._peptide_detail_index is None and self.has_diagram()

    def _pick_drag_fragment(self,view,position):
        """Nearest visible ink within eight viewport DIP, at every zoom."""
        point=QtCore.QPointF(position);candidates=[]
        def distance(a,b):
            vx,vy=b.x()-a.x(),b.y()-a.y()
            t=max(0.,min(1.,((point.x()-a.x())*vx+(point.y()-a.y())*vy)/(vx*vx+vy*vy or 1.)))
            return math.hypot(point.x()-a.x()-t*vx,point.y()-a.y()-t*vy)
        for order,group in enumerate(self.fragment_groups.values()):
            if not group.isVisible() or not group.isEnabled() or group.opacity()<.05:continue
            path=group.deviceTransform(view.viewportTransform()).map(group.shape())
            if not path.boundingRect().adjusted(-8,-8,8,8).contains(point):continue
            if path.contains(point):nearest=0.
            else:
                nearest=min((distance(a,b) for polygon in path.toSubpathPolygons()
                             for a,b in zip(polygon,polygon[1:])),default=float('inf'))
            if nearest<=8.:
                candidates.append((nearest,-group.zValue(),order,group))
        return min(candidates,key=lambda x:x[:3])[-1] if candidates else None

    def drag_mouse_press(self,view,event):
        if event.button()!=_QT.LeftButton or not self.edit_drag_available():return False
        if not view.viewport().rect().contains(event.pos()):return False
        if self.has_active_drag():self.finish_fragment_drag(self._fragment_drag['group'])
        group=self._pick_drag_fragment(view,event_posf(event))
        if group is None:return False
        self.select_fragment(group.occurrence,bool(event.modifiers()&_QT.ControlModifier))
        if event.modifiers()&_QT.ControlModifier:
            self.hint.setText('已选择 {} 个残基；点击局部整理，或继续 Ctrl＋点击多选。'.format(len(self._selected_fragments)))
            return True
        self.scene.clearSelection()
        for item in self.fragment_groups.values():
            item.setZValue(6 if item is group else 4);item.update()
        group.setSelected(True);self._sync_layout_actions()
        if group.locked:
            self.hint.setText('这个残基已锁定；在布局菜单中解锁后可移动。')
            return True
        if not self.begin_fragment_drag(group):return True
        drag=self._fragment_drag
        drag.update(controller=True,view=view,anchor=QtCore.QPointF(event_posf(event)),
                    inverse=view.transform().inverted()[0])
        group._dragging=True
        view.setFocus(_QT.MouseFocusReason)
        self._manual_zoom=True
        if self._expanded_dialog is not None:self._expanded_dialog.diagram_view.mode='manual'
        self._fit_timer.stop();self._drop_timer.stop()
        QtWidgets.QApplication.instance().installEventFilter(self)
        view.viewport().grabMouse()
        return True

    def _drag_pointer(self,view,point):
        drag=self._fragment_drag
        if drag is None or not drag.get('controller') or drag.get('view') is not view:return False
        delta=QtCore.QPointF(point)-drag['anchor']
        inverse=drag['inverse'];delta=inverse.map(delta)-inverse.map(QtCore.QPointF())
        self.preview_fragment_move(drag['group'],delta.x(),delta.y())
        return True

    def drag_mouse_move(self,view,event):
        return self._drag_pointer(view,event_posf(event))

    def drag_mouse_release(self,view,event):
        if event.button()!=_QT.LeftButton or not self._drag_pointer(view,event_posf(event)):return False
        self.finish_fragment_drag(self._fragment_drag['group'])
        return True

    def _release_drag_input(self,drag):
        if drag.get('controller'):
            QtWidgets.QApplication.instance().removeEventFilter(self)
            view=drag.get('view')
            if view is not None and QtWidgets.QWidget.mouseGrabber() is view.viewport():
                view.viewport().releaseMouse()

    def _refresh_after_drop(self):
        if self.has_active_drag():
            self._drag_rebuild_pending=True
            return
        self._drag_rebuild_pending=False
        views=[self.view]
        if self._expanded_dialog is not None:views.append(self._expanded_dialog.diagram_view)
        cameras=[(view,QtGui.QTransform(view.transform()),view.mapToScene(view.viewport().rect().center())) for view in views]
        if self.result is not None:self._rebuild()
        self._fit_timer.stop()
        for view,transform,center in cameras:
            view.setTransform(transform);view.centerOn(center)

    @staticmethod
    def _native_drag_bounds(group,preview):
        """Use real glyph/port extents only when consistent with the model.

        Some font engines return missing-glyph rectangles far from the text.
        Such renderer metadata is not a chemical boundary and must not stop
        otherwise valid movements. No platform/sentinel coordinate is special.
        """
        pure=QtCore.QRectF(*preview.bounds[0])
        for bounds in preview.bounds[1:]:pure=pure.united(QtCore.QRectF(*bounds))
        native=group.mapToScene(group.shape()).boundingRect()
        values=(native.left(),native.top(),native.right(),native.bottom())
        reference=(pure.left(),pure.top(),pure.right(),pure.bottom())
        tolerance=max(24.,max(pure.width(),pure.height())*.2)
        if (all(math.isfinite(v) for v in values) and not native.isEmpty()
                and all(abs(a-b)<=tolerance for a,b in zip(values,reference))):return native
        return None

    def begin_fragment_drag(self,group):
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        if (not self._editing_enabled or self._editor is not group.editor or not self.has_diagram()
                or self._peptide_detail_index is not None or group.occurrence in self._editor.locked):
            return False
        preview = FragmentDragPreview(self._peptide_plan,group.occurrence)
        edges = {edge.index:edge for values in self.pair_edges.values() for edge in values}
        self._fragment_drag = dict(group=group,preview=preview,result=self.result,editor=self._editor,
                                   edges=edges,hint=self.hint.text(),valid=True,finishing=False,
                                   start_pos=QtCore.QPointF(group.pos()),candidate=self._ligand_key,
                                   indices=tuple(self.visible_indices),stable=self._stable_layout,
                                   ink_bounds=self._native_drag_bounds(group,preview))
        self.hint.setText("正在拖动 · 连线实时跟随，重叠仅提示；边框内松手保留，Esc 取消。")
        return True

    def preview_fragment_move(self,group,dx,dy):
        drag = self._fragment_drag
        if drag is None or drag['group'] is not group:
            return
        requested=(dx,dy)
        # Model geometry is authoritative. Plausible native text/charge/port
        # extents can tighten it slightly; anomalous font bounds cannot.
        bounds=drag['ink_bounds'];paper=self.scene.sceneRect()
        if bounds is not None:
            dx=max(min(0.,paper.left()-bounds.left()),min(dx,max(0.,paper.right()-bounds.right())))
            dy=max(min(0.,paper.top()-bounds.top()),min(dy,max(0.,paper.bottom()-bounds.bottom())))
        value = drag['preview'].geometry(dx,dy)
        value['clamped']=value['clamped'] or any(abs(a-b)>1e-6 for a,b in zip(requested,value['delta']))
        group.setPos(drag['start_pos']+QtCore.QPointF(*value['delta']))
        for contact in value['contacts']:
            edge = drag['edges'].get(contact['index'])
            if edge is not None:
                edge.set_geometry(contact)
        group._invalid_preview = False
        overlap=bool(value.get('overlap',{}).get('count'))
        group._overlap_preview=overlap
        group.update()
        drag['geometry']=value
        notices=[]
        if value['clamped']:notices.append('已到画布边界')
        if overlap:notices.append('存在交叠，重叠仅提示')
        self.hint.setText(' · '.join(notices+['连线实时跟随；松手保留，Esc 取消']))

    def cancel_fragment_preview(self):
        drag, self._fragment_drag = self._fragment_drag, None
        if drag is None:
            return False
        group = drag['group']
        group._dragging = group._invalid_preview = group._overlap_preview = False
        group.setPos(drag['start_pos'])
        group.update()
        for contact, *_rest in drag['preview'].contacts:
            edge = drag['edges'].get(contact['index'])
            if edge is not None:
                edge.set_geometry(contact)
        if group.scene() and group.scene().mouseGrabberItem() is group:
            group.ungrabMouse()
        self._release_drag_input(drag)
        self.hint.setText(drag['hint'])
        self.drag_finished.emit()
        return True

    def finish_fragment_drag(self,group):
        drag = self._fragment_drag
        if drag is None or drag['group'] is not group:
            return
        if drag['finishing']:return
        drag['finishing']=True
        delta=group.pos()-drag['start_pos'];dx,dy=delta.x(),delta.y()
        if abs(dx)+abs(dy)<.5:
            self.cancel_fragment_preview()
            return
        if self.result is not drag['result'] or self._editor is not drag['editor']:
            self.cancel_fragment_preview();return
        try:
            self._editor.move(group.occurrence,dx,dy)
        except (ValueError,TypeError) as error:
            self.cancel_fragment_preview();self.hint.setText(str(error));return
        # Commit before returning from release. Keep the translated live group
        # until an idle redraw so a rapid next press cannot cancel this edit.
        self._peptide_plan=visible_plan(self._editor.plan,self.visible_indices,self._stable_layout)
        if self._small_molecule_mode:self._small_molecule_plan=self._peptide_plan
        for contact in self._peptide_plan.get('contacts',()):
            edge=drag['edges'].get(contact['index'])
            if edge is not None:edge.set_geometry(contact)
        self._fragment_drag=None
        group._dragging=group._invalid_preview=group._overlap_preview=False;group.update()
        self._release_drag_input(drag)
        self._sync_layout_actions()
        self.hint.setText('已保留此位置；可继续调整或撤销。')
        self._drop_timer.start(0)
        self.drag_finished.emit()

    def eventFilter(self,watched,event):
        if watched in (self.view, self.view.viewport()) and event.type() in (QtCore.QEvent.Resize, QtCore.QEvent.Show):
            self._position_zoom_overlay()
        if self._fragment_drag is not None:
            drag=self._fragment_drag;view=drag.get('view')
            relevant=(self,view,view.viewport() if view else None,view.window() if view else None)
            if event.type() in (QtCore.QEvent.Hide,QtCore.QEvent.Close) and watched in relevant:
                self.cancel_fragment_preview()
            elif event.type() == QtCore.QEvent.KeyPress and event.key() == _QT.Key_Escape:
                self.cancel_fragment_preview()
                event.accept()
                return True
            elif drag.get('controller') and event.type()==QtCore.QEvent.UngrabMouse and watched is view.viewport():
                self.finish_fragment_drag(drag['group'])
            elif drag.get('controller') and watched is not view.viewport() and event.type() in (
                    QtCore.QEvent.MouseMove,QtCore.QEvent.MouseButtonRelease):
                if hasattr(event,'globalPosition') or hasattr(event,'globalPos'):
                    self._drag_pointer(view,view.viewport().mapFromGlobal(event_global_pos(event)))
                    if event.type()==QtCore.QEvent.MouseButtonRelease and event.button()==_QT.LeftButton:
                        self.finish_fragment_drag(drag['group'])
                    return True
        return super().eventFilter(watched,event)

    def hideEvent(self,event):
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        super().hideEvent(event)

    def move_fragment(self,key,dx,dy):
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        if self._editor is None or self._peptide_detail_index is not None or not self.has_diagram():
            return False
        try:
            self._editor.move(str(key),dx,dy)
        except (ValueError,TypeError) as error:
            self.hint.setText(str(error))
            self._rebuild()
            self.hint.setText(str(error))
            return False
        self._selected_fragment=str(key)
        self._selected_fragments={str(key)}
        self._rebuild()
        self.hint.setText("已移动整个残基图并重连端点；原始三维坐标未改变。")
        return True

    def toggle_fragment_lock(self):
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        if not self._selected_fragments and self._selected_fragment:
            self._selected_fragments={self._selected_fragment}
        if self._editor is not None and self._selected_fragments and self.has_diagram():
            self._editor.toggle_locks(self._selected_fragments)
            self._refresh_after_drop()

    def undo_layout(self):
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        if self._editor is not None and self.has_diagram():
            self._editor.undo(); self._rebuild()

    def redo_layout(self):
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        if self._editor is not None and self.has_diagram():
            self._editor.redo(); self._rebuild()

    def reset_layout(self):
        self.cancel_local_arrangement()
        self.cancel_fragment_preview()
        if self._editor is not None and self.has_diagram():
            self._editor.reset(); self._rebuild()

    def region_legend_html(self):
        plan = self._peptide_plan or {}
        if not self.theme or not plan.get("diagram_regions"):
            return ""
        labels = plan.get("region_labels", {"A": "受体区域 A", "B": "选取区域 B"})
        prefix = "区域：" if plan.get("same_chain_regions") else "目标："
        return prefix + "　".join("<span style='color:{}'>■ {}</span>".format(
            self.theme.values["side_" + side.lower()], escape(labels[side])) for side in ("A", "B"))

    def activate_peptide_contact(self, index):
        if not self._uses_structure_diagram() or self.result is None or index not in self.visible_indices or self._rendered_result is not self.result:
            return False
        if self._peptide_last_activated == index and self._peptide_detail_index == index:
            self.show_peptide_overview(emit=True)
            return True
        row = self.result["interactions"][index]
        if self._peptide_detail_index is None:
            self._peptide_overview_camera = self.view_state()
        self._selected_pair = (row["a_residue"], row["b_residue"])
        self._selected_index, self._selected_members, self._as_pair = index, [index], False
        self._peptide_detail_index = self._peptide_last_activated = index
        self._manual_zoom = False
        self._rebuild()
        self.picked.emit([index], index, False, True)
        return True

    def show_peptide_overview(self, emit=False):
        if not self._uses_structure_diagram():
            return
        camera = self._peptide_overview_camera
        self._peptide_detail_index = self._peptide_last_activated = None
        self._selected_pair = self._selected_index = None
        self._selected_members, self._as_pair = [], False
        self._manual_zoom = False
        if self._layout_deferred:
            self._pending_restore_camera = deepcopy(camera) if camera and camera.get('manual') else None
            self._manual_zoom = bool(self._pending_restore_camera)
        self._rebuild()
        if camera and camera.get("manual") and not self._layout_deferred:
            self._restore_camera(camera)
        if emit:
            self.overview_requested.emit()

    def show_peptide_detail(self):
        if self._peptide_detail_index is None and self._selected_index is not None:
            self.activate_peptide_contact(self._selected_index)

    def view_state(self):
        center = self.view.mapToScene(self.view.viewport().rect().center())
        camera = self._pending_restore_camera if self._pending_restore_camera and not self.has_diagram() else {}
        return dict(candidate=self._ligand_key, detail=self._peptide_detail_index,
                    manual=camera.get('manual',self._manual_zoom), scale=camera.get('scale',self.view.transform().m11()),
                    center=deepcopy(camera.get('center',[center.x(), center.y()])),stable_layout=self._stable_layout,
                    compact_receptors=self._compact_receptors,
                    consolidate_receptors=self._consolidate_receptors,
                    show_index=self._show_index,
                    diagram_style=self._diagram_style,
                    detail_level=self._detail_level,
                    layer=self._layer,
                    layout_editor={**deepcopy(self._saved_editor_states),**{key:editor.snapshot() for key,editor in self._editors.items()}})

    def _restore_camera(self, state):
        if state.get("manual"):
            if self.layout() is not None:
                self.layout().activate()
            scale = max(.2, min(4., float(state.get("scale", 1))))
            self._manual_zoom = True
            self._fit_timer.stop()
            self.view.resetTransform()
            self.view.scale(scale, scale)
            center = state.get("center", (0, 0))
            self.view.centerOn(float(center[0]), float(center[1]))

    def restore_view_state(self, state):
        if not state or not isinstance(state, dict):
            return
        self.cancel_fragment_preview()
        self._stable_layout=bool(state.get("stable_layout",self._stable_layout))
        self.stable_action.blockSignals(True); self.stable_action.setChecked(self._stable_layout); self.stable_action.blockSignals(False)
        self._compact_receptors=bool(state.get("compact_receptors",self._compact_receptors))
        self._consolidate_receptors=bool(state.get("consolidate_receptors",self._consolidate_receptors))
        self._show_index=bool(state.get("show_index",self._show_index))
        raw_style = str(state.get("diagram_style", self._diagram_style)).lower()
        self._diagram_style = (
            raw_style if raw_style in ("editorial", "editorial_loops", "editorial_bipartite", "classic")
            else "editorial"
        )
        for action, flag in (
            (self.style_editorial_action, self._diagram_style == "editorial"),
            (self.style_loops_action, self._diagram_style == "editorial_loops"),
            (self.style_bipartite_action, self._diagram_style == "editorial_bipartite"),
            (self.style_classic_action, self._diagram_style == "classic"),
            (self.compact_receptors_action, self._compact_receptors),
            (self.consolidate_receptors_action, self._consolidate_receptors),
            (self.show_index_action, self._show_index),
        ):
            action.blockSignals(True); action.setChecked(flag); action.blockSignals(False)
        self._saved_editor_states=deepcopy(state.get("layout_editor") or {})
        raw_detail = str(state.get("detail_level", self._detail_level)).lower()
        self._detail_level = raw_detail if raw_detail in ("auto", "overview", "functional", "chemical") else "auto"
        raw_layer = str(state.get("layer", self._layer)).lower()
        self._layer = raw_layer if raw_layer in self._layer_buttons else "all"
        self._sync_view_controls()
        self._editors.clear()
        self._pending_restore_camera=deepcopy(state)
        candidate = next((c for c in self._candidates if c["key"] == state.get("candidate")), None)
        if self._layout_deferred:
            if candidate is not None:
                self.ligand_selector.blockSignals(True)
                self.ligand_selector.setCurrentIndex(self.ligand_selector.findData(candidate['key']))
                self._ligand_key = candidate['key']
                self.ligand_selector.blockSignals(False)
            index=state.get('detail')
            self._peptide_detail_index=index if isinstance(index,int) and index in self.visible_indices else None
            if self._peptide_detail_index is not None:
                row=self.result['interactions'][index]
                self._selected_pair=(row['a_residue'],row['b_residue'])
                self._selected_index,self._selected_members,self._as_pair=index,[index],False
            else:
                self._selected_pair=self._selected_index=None
                self._selected_members,self._as_pair=[],False
            self._manual_zoom=bool(state.get('manual'))
            self._defer_layout()
            return
        if candidate is not None:
            self.ligand_selector.setCurrentIndex(self.ligand_selector.findData(candidate["key"]))
        index = state.get("detail")
        if isinstance(index, int) and index in self.visible_indices:
            self.select_source(index, as_pair=False)
        elif self._uses_structure_diagram():
            self.show_peptide_overview()
        self._restore_camera(state)

    def enlarge_diagram(self):
        self.ensure_layout()
        if not self.theme or not (self.has_diagram() or self.layout_progress_state()['active']):
            return
        if self._expanded_dialog is None:
            self._expanded_dialog = DiagramWindow(self)
            self._expanded_dialog.installEventFilter(self)
            self._expanded_dialog.diagram_view.installEventFilter(self)
        dialog = self._expanded_dialog
        dialog.apply_theme()
        if dialog.isMinimized():
            dialog.showNormal()
        dialog.show()
        self._sync_expanded_context()
        dialog.raise_()
        dialog.activateWindow()

    def _sync_expanded_context(self):
        if self._expanded_dialog is not None:
            self._sync_edit_canvas()
            token = (id(self.result), self._ligand_key, tuple(self.visible_indices),
                     self._peptide_detail_index if self._uses_structure_diagram() else None,
                     self._compact_receptors, self._show_index, self._consolidate_receptors,
                     self._diagram_style, self._detail_level)
            self._expanded_dialog.sync_context(token)

    def _build_contacts(self, points, rows, channels, anchors, others):
        if not points:
            return
        left, right = min(p.x() for p in points.values()), max(p.x() for p in points.values())
        low, high = min(p.y() for p in points.values()), max(p.y() for p in points.values())
        pair_anchors = {}
        for pair in self.pair_indices:
            items = [point for channel, locations in anchors.items() if channel[0] == pair for point in locations]
            pair_anchors[pair] = QtCore.QPointF(sum(p.x() for p in items)/len(items), sum(p.y() for p in items)/len(items)) if items else QtCore.QPointF()
        # Balance two flanking columns. Assignment follows attachment positions,
        # while each column is sorted vertically to reduce interaction crossings.
        ordered = sorted(self.pair_indices, key=lambda p: (pair_anchors[p].x(), others[p], p))
        split = (len(ordered)+1)//2
        columns = (ordered[:split], ordered[split:])
        for side, pairs in enumerate(columns):
            pairs.sort(key=lambda p: (pair_anchors[p].y(), others[p], p))
            span = max(high-low, (len(pairs)-1)*56)
            for number, pair in enumerate(pairs):
                y = (low+high)/2 - span/2 + (span*number/max(1, len(pairs)-1) if len(pairs)>1 else span/2)
                x = left-158 if side == 0 else right+46
                members = self.pair_indices[pair]
                kinds = list(dict.fromkeys(rows[i]["type"] for i in members))
                detail = (_NAMES.get(kinds[0], kinds[0]) if len(kinds) == 1 else "{} 类接触".format(len(kinds)))
                detail += "·{:.1f}Å".format(min(rows[i]["distance"] for i in members))
                item = _ResidueItem(self, pair, _short(others[pair]), detail)
                item.setPos(x, y-22)
                item.setToolTip(_tooltip([others[pair], "{} 条记录；点击联动整个残基对。".format(len(members)),
                                          "再次点击返回原视图。"] + ["{} · {:.2f} Å · {}".format(_NAMES.get(rows[i]["type"], rows[i]["type"]), rows[i]["distance"], "候选" if rows[i]["status"] == "candidate" else "符合判据") for i in members]))
                self.scene.addItem(item)
                self.node_items[pair] = item
                groups = [channel for channel in channels if channel[0] == pair]
                groups.sort(key=lambda c: (list(COLORS).index(c[1]) if c[1] in COLORS else 99, c[2]))
                self.pair_edges[pair] = []
                for channel_number, channel in enumerate(groups):
                    members = channels[channel]
                    locations = anchors[channel]
                    start = QtCore.QPointF(sum(p.x() for p in locations)/len(locations), sum(p.y() for p in locations)/len(locations)) if locations else QtCore.QPointF()
                    end = QtCore.QPointF(x+112 if side == 0 else x, y+(channel_number-(len(groups)-1)/2)*9)
                    path = QtGui.QPainterPath(start)
                    path.lineTo(end)
                    edge = _ContactItem(self, pair, channel[1], channel[2], members, path)
                    edge.setToolTip(_tooltip([others[pair], _NAMES.get(channel[1], channel[1]) + (" · 候选" if channel[2] == "candidate" else " · 符合判据"),
                                              "{} 条记录；点击定位，再次点击返回。".format(len(members))] + ["{:.2f} Å".format(rows[i]["distance"]) for i in members]))
                    self.scene.addItem(edge)
                    self.pair_edges[pair].append(edge)

    def _update_highlights(self):
        for edges in self.pair_edges.values():
            for edge in edges:
                edge.refresh()
        for node in self.node_items.values():
            node.update()

    def activate_pair(self, pair, toggle=True):
        if pair not in self.pair_indices:
            return False
        self._selected_pair, self._selected_index, self._as_pair = pair, None, True
        self._selected_members = list(self.pair_indices[pair])
        self._update_highlights()
        self.picked.emit(list(self._selected_members), None, True, toggle)
        return True

    def activate_edge(self, edge):
        if edge not in self.pair_edges.get(edge.pair, []):
            return False
        self._selected_pair, self._as_pair = edge.pair, False
        self._selected_members = list(edge.indices)
        if self._selected_index not in edge.indices:
            self._selected_index = min(edge.indices, key=lambda i: (self.result["interactions"][i]["distance"], i))
        self._update_highlights()
        self.picked.emit(list(edge.indices), self._selected_index, False, True)
        return True

    def select_source(self, index, as_pair=False):
        if self.result is None or index not in self.visible_indices:
            return False
        row = self.result["interactions"][index]
        keys = (row["a_residue"], row["b_residue"])
        selected = next((c for c in self._candidates if c["key"] == self._ligand_key), None)
        if selected is None or not any(self._candidate_contains(selected, key) for key in keys):
            candidate = next((c for c in self._candidates if any(self._candidate_contains(c, key) for key in keys)), None)
            if candidate is None:
                return False
            combo_index = self.ligand_selector.findData(candidate["key"])
            self.ligand_selector.setCurrentIndex(combo_index)
        pair = (row["a_residue"], row["b_residue"])
        if self._uses_structure_diagram():
            self._selected_pair, self._selected_index, self._as_pair = pair, None if as_pair else index, as_pair
            desired = None if as_pair else index
            self._selected_members = [i for i in self.visible_indices if
                (self.result["interactions"][i]["a_residue"], self.result["interactions"][i]["b_residue"]) == pair] if as_pair else [index]
            if self._peptide_detail_index != desired:
                if self._peptide_detail_index is None:
                    self._peptide_overview_camera = self.view_state()
                self._peptide_detail_index = desired
                self._peptide_last_activated = None
                self._manual_zoom = False
                if self._layout_deferred:
                    self._pending_restore_camera = None
                self._rebuild()
            else:
                self._update_highlights()
            return True
        if pair not in self.pair_indices:
            return False
        self._selected_pair, self._selected_index, self._as_pair = pair, None if as_pair else index, as_pair
        self._selected_members = list(self.pair_indices[pair]) if as_pair else [index]
        self._update_highlights()
        return True

    def current_target(self):
        if self._selected_pair not in self.pair_indices:
            return [], None, False
        return (list(self.pair_indices[self._selected_pair]), None, True) if self._as_pair else (list(self._selected_members), self._selected_index, False)

    def has_diagram(self):
        if self._layout_pending:
            return False
        if self._structure is None and self._rendered_result is None and self.result is not None and 'chemical_structure' not in self.result:
            return bool(self.atom_items)
        return bool(self.atom_items and self._rendered_result is self.result
                    and self._rendered_candidate == self._ligand_key and self._layout_job_key is None
                    and self._rendered_indices == tuple(self.visible_indices))

    def export_stem(self, stale=False):
        from .export_names import suggested_export_stem, suggested_scene_export_stem
        if self._uses_structure_diagram() and self._peptide_detail_index is not None:
            stem = suggested_scene_export_stem(self.result, [self._peptide_detail_index], detail=True)
            return stem + ("_stale" if stale else "") + "_chemical"
        return suggested_export_stem(self.result, stale=stale) + ("_peptide_overview" if self._peptide_mode else "_ligand")

    def step_selection(self, direction):
        pairs = sorted(self.pair_indices)
        if not pairs:
            return
        position = pairs.index(self._selected_pair) if self._selected_pair in pairs else (-1 if direction > 0 else 0)
        self.activate_pair(pairs[(position+direction) % len(pairs)], toggle=False)

    def pair_point(self, pair):
        edges = self.pair_edges.get(pair, [])
        return edges[0].path().pointAtPercent(.7) if edges else QtCore.QPointF()

    def contact_point(self, source_index):
        for edges in self.pair_edges.values():
            for edge in edges:
                if source_index in edge.indices:
                    for fraction in (.7, .85, .5, .95):
                        point = edge.path().pointAtPercent(fraction)
                        if self.scene.itemAt(point, self.view.transform()) is edge:
                            return point
                    return edge.path().pointAtPercent(.7)
        return QtCore.QPointF()

    def _position_zoom_overlay(self):
        if not hasattr(self, "zoom_overlay"):
            return
        viewport = self.view.viewport()
        self.zoom_overlay.adjustSize()
        size = self.zoom_overlay.sizeHint()
        x = max(6, viewport.width() - size.width() - 8)
        y = max(6, viewport.height() - size.height() - 8)
        self.zoom_overlay.setGeometry(x, y, size.width(), size.height())
        self.zoom_overlay.raise_()

    def _sync_zoom_readout(self):
        if hasattr(self, "zoom_readout"):
            pct = max(1, round((self.view.transform().m11() or 1.0) * 100))
            self.zoom_readout.setText("{}%".format(pct))
            self._position_zoom_overlay()

    def fit_width(self):
        self._manual_zoom = False
        self._fit_scene()

    def _fit_scene(self):
        if self.has_active_drag():return
        if not self._manual_zoom and self.scene.items():
            self.view.resetTransform()
            self.view.fitInView(self.view.sceneRect(), _QT.KeepAspectRatio)
            if self.view.transform().m11() > 1.2:
                self.view.resetTransform()
                self.view.scale(1.2, 1.2)
        self._sync_zoom_readout()

    def zoom(self, factor):
        current = self.view.transform().m11()
        target = max(.2, min(4., current*factor))
        self._manual_zoom = True
        self.view.scale(target/current, target/current)
        self._sync_zoom_readout()

    def render_figure(self,painter,target=None,source=None):
        """Paint canonical figure order without changing the live selection."""
        layers=[(group,group.zValue()) for group in self.fragment_groups.values()]
        selected=(self._selected_pair,self._selected_index,self._as_pair)
        hovered=[(edge,edge.hovered) for edges in self.pair_edges.values() for edge in edges]
        try:
            self._selected_pair=self._selected_index=None;self._as_pair=False
            for edge,_hovered in hovered:edge.hovered=False
            self._update_highlights()
            for group,_z in layers:group.setZValue(4)
            self.scene.render(painter,target or QtCore.QRectF(),source or QtCore.QRectF())
        finally:
            for group,z in layers:group.setZValue(z)
            self._selected_pair,self._selected_index,self._as_pair=selected
            for edge,hover in hovered:edge.hovered=hover
            self._update_highlights()

    def export_image(self, path, options=None):
        if options is not None:
            from .diagram_export import capture_diagram, DiagramRenderer
            renderer = DiagramRenderer(capture_diagram(self), options)
            try:
                return renderer.export(path)
            finally:
                renderer.owner.deleteLater()
        self.cancel_fragment_preview()
        if (not self.atom_items or self.theme is None or self._rendered_result is not self.result
                or self._rendered_candidate != self._ligand_key or self._layout_job_key is not None
                or self._rendered_indices != tuple(self.visible_indices)):
            raise ValueError("当前结构图尚未生成；请等待后台排布完成后导出。")
        bounds = self.scene.sceneRect()
        width = max(420., bounds.width())
        export_font = QtGui.QFont(self.font())
        export_font.setPixelSize(11)
        metric = QtGui.QFontMetrics(export_font)
        kinds = [kind for kind in COLORS if any(edge.kind == kind for edges in self.pair_edges.values() for edge in edges)]
        legend_entries, legend_x, legend_y = [], 16., 0.
        for kind in kinds:
            entry_width = metric.horizontalAdvance(_NAMES[kind])+35
            if legend_x+entry_width > width-16:
                legend_x, legend_y = 16., legend_y+21
            legend_entries.append((kind, legend_x, legend_y))
            legend_x += entry_width
        warning = getattr(self, "_peptide_warning", "") if self._uses_structure_diagram() else (self.hint.text() if self.hint.text() != "点击残基或相互作用线联动三维；Ctrl＋滚轮缩放。" else "")
        disclaimer = _PEPTIDE_DISCLAIMER if self._peptide_mode else _DISCLAIMER
        candidate = next((c for c in self._candidates if c["key"] == self._ligand_key), {})
        caption = candidate.get("label") or _short(self._ligand_key)
        title = ("多肽化学相互作用图 · " if self._peptide_mode else "配体二维化学相互作用图 · ") + caption
        regional = bool((self._peptide_plan or {}).get("diagram_regions"))
        region_labels = (self._peptide_plan or {}).get("region_labels", {"A": "受体区域 A", "B": "选取区域 B"})
        region_height = 24. if regional else 0.
        description = disclaimer + (" A/B 为分析目标身份，链名保留原结构标识。" if regional else "")
        warning_height = metric.boundingRect(QtCore.QRect(0, 0, round(width-32), 1000), _QT.TextWordWrap, warning).height()+7 if warning else 0
        header = 98.+region_height+warning_height
        height = bounds.height()+header+38+legend_y
        suffix = Path(str(path)).suffix.lower()
        if suffix == ".svg":
            try:
                QtSvg = import_module(QtCore.__name__.split(".")[0] + ".QtSvg")
            except ImportError:
                raise ValueError("当前 PyMOL 没有 Qt SVG 组件；请选择 PNG 格式。")
            device = QtSvg.QSvgGenerator()
            svg_buffer = QtCore.QBuffer()
            svg_buffer.open(QtCore.QIODevice.WriteOnly)
            device.setOutputDevice(svg_buffer)
            device.setSize(QtCore.QSize(math.ceil(width), math.ceil(height)))
            device.setViewBox(QtCore.QRect(0, 0, math.ceil(width), math.ceil(height)))
            device.setTitle("")
            device.setDescription("")
            scale = 1
        elif suffix == ".png":
            scale = 2
            if width*height*scale*scale > 32000000 or max(width, height)*scale > 16000:
                raise ValueError("配体图超过图片上限；请缩小筛选范围后导出。")
            device = QtGui.QImage(math.ceil(width*scale), math.ceil(height*scale), QtGui.QImage.Format_ARGB32_Premultiplied)
            if device.isNull():
                raise ValueError("无法创建配体图图片；请缩小筛选范围。")
            device.fill(QtGui.QColor(self.theme.values["base"]))
            device.setText("Description", description)
            if self._uses_structure_diagram():
                device.setText("Contact source indices", ",".join(str(c["index"]) for c in (self._peptide_plan or {}).get("contacts", ())))
                device.setText("Diagram scope", "single contact" if self._peptide_detail_index is not None else "all visible contacts")
            device.setText("Ligand", str(self._ligand_key))
            device.setText("Selection A", str(self.result.get("selection_a", "")))
            device.setText("Selection B", str(self.result.get("selection_b", "")))
            if regional:
                device.setText("Region A", region_labels["A"])
                device.setText("Region B", region_labels["B"])
            device.setText("Source status", str(self.result.get("source_validation", {}).get("status", "unknown")))
        else:
            raise ValueError("配体图支持 PNG 或 SVG 格式。")
        painter = QtGui.QPainter(device)
        if not painter.isActive():
            raise ValueError("无法写入配体图；请检查文件路径。")
        selected = (self._selected_pair, self._selected_index, self._as_pair)
        hover = [(edge, edge.hovered) for edges in self.pair_edges.values() for edge in edges]
        try:
            self._selected_pair = self._selected_index = None
            for edge, _ in hover:
                edge.hovered = False
            self._update_highlights()
            painter.scale(scale, scale)
            painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
            painter.fillRect(QtCore.QRectF(0, 0, width, height), QtGui.QColor(self.theme.values["base"]))
            font = QtGui.QFont(self.font())
            font.setPixelSize(15)
            font.setWeight(QtGui.QFont.DemiBold)
            painter.setFont(font)
            painter.setPen(QtGui.QColor(self.theme.values["text"]))
            from .i18n import tr
            snapshot = tr("旧快照 · ") if self.result.get("source_validation", {}).get("status") == "changed" else ""
            painter.drawText(QtCore.QRectF(16, 10, width-32, 25), _QT.AlignLeft | _QT.AlignVCenter, snapshot+tr(title))
            font.setPixelSize(11)
            font.setWeight(QtGui.QFont.Normal)
            painter.setFont(font)
            painter.setPen(QtGui.QColor(self.theme.values["muted"]))
            painter.drawText(QtCore.QRectF(16, 37, width-32, 20), _QT.AlignLeft | _QT.AlignVCenter, tr(disclaimer))
            painter.drawText(QtCore.QRectF(16, 60, width-32, 28), _QT.AlignLeft | _QT.AlignVCenter | _QT.TextWordWrap, tr(self.count_label.text())+"　"+tr("长虚线：符合判据")+"　"+tr("点线：候选"))
            if regional:
                region_x = 16.
                for side in ("A", "B"):
                    color = QtGui.QColor(self.theme.values["side_" + side.lower()])
                    painter.fillRect(QtCore.QRectF(region_x, 94, 7, 7), color)
                    rlabel = tr(region_labels[side])
                    label_width = metric.horizontalAdvance(rlabel) + 4
                    painter.setPen(color)
                    painter.drawText(QtCore.QRectF(region_x+13, 88, label_width, 20),
                                     _QT.AlignLeft | _QT.AlignVCenter, rlabel)
                    region_x += label_width+35
                painter.setPen(QtGui.QColor(self.theme.values["muted"]))
            if warning:
                painter.drawText(QtCore.QRectF(16, 88+region_height, width-32, warning_height), _QT.AlignLeft | _QT.AlignTop | _QT.TextWordWrap, tr(warning))
            self.render_figure(painter, QtCore.QRectF((width-bounds.width())/2, header, bounds.width(), bounds.height()), bounds)
            for kind, x, y in legend_entries:
                painter.setPen(QtGui.QPen(self.kind_color(kind), 1.8))
                painter.drawLine(QtCore.QPointF(x, height-19-legend_y+y), QtCore.QPointF(x+14, height-19-legend_y+y))
                painter.setPen(QtGui.QColor(self.theme.values["muted"]))
                caption = tr(_NAMES[kind])
                painter.drawText(QtCore.QRectF(x+19, height-29-legend_y+y, 100, 20), _QT.AlignLeft | _QT.AlignVCenter, caption)
        finally:
            painter.end()
            self._selected_pair, self._selected_index, self._as_pair = selected
            for edge, hovered in hover:
                edge.hovered = hovered
            self._update_highlights()
        if suffix == ".svg":
            from .i18n import tr
            from .svg_xml import apply_svg_metadata
            svg_bytes = apply_svg_metadata(svg_buffer.data(), title=tr(title), description=tr(description))
            svg_buffer.close()
            data = QtCore.QByteArray(svg_bytes)
        else:
            buffer = QtCore.QBuffer()
            buffer.open(QtCore.QIODevice.WriteOnly)
            if not device.save(buffer, "PNG"):
                buffer.close()
                return False
            data = buffer.data()
            buffer.close()
        # Replacing a previous export is atomic even if the destination fails.
        target = QtCore.QSaveFile(str(path))
        if not target.open(QtCore.QIODevice.WriteOnly):
            raise ValueError("无法写入配体图：" + target.errorString())
        if target.write(data) != data.size():
            target.cancelWriting()
            raise ValueError("配体图写入不完整：" + target.errorString())
        if not target.commit():
            raise ValueError("无法保存配体图：" + target.errorString())
        return True
