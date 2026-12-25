"""Compact Qt inspector for PyMOL's molecular viewport."""

from collections import defaultdict
from html import escape
from string import Template
from time import monotonic
import weakref

from pymol import cmd
from .qt_compat import QtCore, QtGui, QtWidgets, exec_dialog

from . import bridge
from .i18n import (available_languages, get_language, install_live_i18n,
                   is_default_language, is_live_retranslating, retranslate_widget_tree,
                   set_language, tr, trf)
from .compact_cards import CompactCards
from .evidence import EvidencePanel, EvidenceSummary, format_contact_citation
from .stage_controls import PocketSurfaceController, WhiteStageController
from .pair_tree import PairTree
from .interaction_map import InteractionMap
from .ligand_diagram import LigandDiagram
from .analysis_job import AnalysisJob
from .navigation import FilterSummary, ViewNavigation
from .structure_guard import _pause_undo, check_signature
from .selection_filter import read_selection, matching_indices
from .targets import TargetSelectionComboBox, choice_models, target_options
from .diagnostics import AtomFilterDialog
from .dialog_kit import make_menu, prepare_menu
from .controls import ActionButton, StyledCheckBox, TargetComboBox, line_icon
from .report import export_result  # Re-exported for ExportMixin compatibility.
from .workspace_ui import WorkspaceMixin
from .workspaces import SourceVisibility, workspace_identity, workspace_title
from .theme import CONTROL_HEIGHT, DOCK_STYLE, PANEL_STYLE, PluginTheme, host_background
from .about import AboutDialog
from .project_ui import ProjectMixin
from .advanced_tools import AnalysisToolsMixin
from .export_ui import ExportMixin
from .focus_ui import FocusMixin
from .settings_ui import SettingsMixin
from .ui_widgets import (
    KINDS,
    VirtualContactsTable,
    _ElidedBannerButton,
    _ResultCaption,
    _RowNavigation,
    _StatusLabel,
    _fill,
    _matches_residue,
    _readings,
    _short_residue,
    _table,
)


_SHELL_EXTRA_QSS = Template("""
QCheckBox#iiAutoExclude {color:$muted; font-size:${font_small}px; spacing:6px;}
QWidget#iiViewNavigation {background:transparent;}
QFrame#iiSegTrack {background:$canvas; border:1px solid $divider; border-radius:7px;}
QPushButton#iiViewChoice {
    background:transparent; color:$muted; font-size:${font_small}px;
    border:0; border-radius:5px; min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
}
QPushButton#iiViewChoice:hover:!checked {color:$text; background:$hover;}
QPushButton#iiViewChoice:checked {
    background:$raised; color:$text; font-weight:600; border:1px solid $border;
}
QPushButton#iiViewChoice:disabled {color:$disabled_ink; background:transparent; border:0;}
QToolButton#iiViewButton {
    background:$surface; color:$text; font-size:${font_small}px;
    border:1px solid $border; border-radius:6px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 20px 0 8px;
}
QToolButton#iiViewButton:hover {color:$text; background:$hover; border-color:$border_strong;}
QToolButton#iiViewButton:disabled {color:$disabled_ink; background:$base; border-color:$divider;}
QWidget#iiFilterSummary {background:transparent;}
QLabel#iiFilterSummaryText {background:transparent; color:$muted; font-size:${font_small}px;}
QPushButton#iiFilterReset {
    background:transparent; color:$accent; border:0; border-radius:5px;
    padding:2px 8px; font-size:${font_small}px; font-weight:600;
}
QPushButton#iiFilterReset:hover {background:$hover; color:$text;}
QPushButton#iiFilterReset:disabled {color:$disabled_ink;}
QTreeWidget#iiPairTree {
    background:$canvas; color:$text; border:1px solid $divider; border-radius:8px;
    font-size:${font_body}px; font-weight:400;
}
QTreeWidget#iiPairTree::item {padding:5px 4px; border:0;}
QTreeWidget#iiPairTree::item:hover {background:$hover;}
QTreeWidget#iiPairTree::item:selected, QTreeWidget#iiPairTree::item:selected:!active,
QTreeWidget#iiPairTree::branch:selected {background:$selected; color:$select_ink;}
QWidget#evidenceSummary {background:transparent; border:0;}
QWidget#evidenceSummary QLabel {
    background:transparent; border:0; color:$text; font-size:${font_body}px; font-weight:400;
}
QWidget#evidenceSummary QLabel#summaryValue {font-size:${font_metric}px; font-weight:600;}
QWidget#evidenceSummary QLabel#summaryCaption {font-size:${font_small}px; color:$muted;}
QWidget#evidenceSummary QLabel#summaryEndpoint {font-size:${font_body}px; font-weight:500;}
QFrame#evidenceSideA {
    background:$base; border:1px solid $divider; border-left:3px solid $side_a; border-radius:6px;
}
QFrame#evidenceSideB {
    background:$base; border:1px solid $divider; border-left:3px solid $side_b; border-radius:6px;
}
QFrame#evidenceSideA QLabel#evidenceCaption {color:$side_a;}
QFrame#evidenceSideB QLabel#evidenceCaption {color:$side_b;}
QWidget#evidenceSaltGrid {border:0; background:transparent;}
QWidget#evidenceSaltGrid QLabel#saltDistance {font-size:${font_metric}px; font-weight:600; color:$text;}
QWidget#evidenceSaltGrid QLabel#saltResidue {font-size:${font_body}px; font-weight:600; color:$text;}
QWidget#evidenceSaltGrid QLabel#saltMuted {font-size:${font_small}px; color:$muted;}
QWidget#iiWarningsPage {background:transparent;}
""")


def _set_tr_prop(obj, key, zh_text, setter):
    rendered = tr(zh_text)
    obj.setProperty("_ii_src_" + key, zh_text)
    obj.setProperty("_ii_last_" + key, rendered)
    setter(rendered)


def _contact_tooltip(row, title, a, b):
    measurement, rule = _readings(row)
    return "{}\n{} ↔ {}\n{} Å  ·  {}".format(title, a, b, measurement, rule)


class _WarningsPage(QtWidgets.QWidget):
    """Warnings tab embedding the interactive clash table above structured diagnostics."""

    def __init__(self, on_clash_clicked, parent=None):
        super().__init__(parent)
        self.setObjectName("iiWarningsPage")
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        self.clash_panel = QtWidgets.QFrame(self)
        self.clash_panel.setObjectName("iiContextCard")
        clash_layout = QtWidgets.QVBoxLayout(self.clash_panel)
        clash_layout.setContentsMargins(8, 6, 8, 6)
        clash_layout.setSpacing(4)
        self.clash_title = QtWidgets.QLabel("空间冲突 / 异常近距（< 1.5 Å · 单击在三维中定位）", self.clash_panel)
        self.clash_title.setObjectName("iiStepTitle")
        clash_layout.addWidget(self.clash_title)
        self.clash_table = _table(("A 原子", "B 原子", "距离 / Å"))
        self.clash_table.setMaximumHeight(130)
        self.clash_table.cellClicked.connect(on_clash_clicked)
        self.clash_table.cellDoubleClicked.connect(on_clash_clicked)
        clash_layout.addWidget(self.clash_table)
        self.clash_panel.hide()
        layout.addWidget(self.clash_panel)
        self.browser = QtWidgets.QTextBrowser(self)
        self.browser.setObjectName("iiWarnings")
        self.browser.setReadOnly(True)
        self.browser.setOpenLinks(False)
        self.browser.setFrameShape(QtWidgets.QFrame.NoFrame)
        layout.addWidget(self.browser, 1)

    def setHtml(self, html):
        return self.browser.setHtml(html)

    def toHtml(self):
        return self.browser.toHtml()

    def toPlainText(self):
        return self.browser.toPlainText()

    def clear(self):
        return self.browser.clear()


_window = None


def _release_uncommitted(prepared):
    bridge.discard_analysis(prepared)


class Inspector(FocusMixin, ExportMixin, SettingsMixin, AnalysisToolsMixin, ProjectMixin, WorkspaceMixin, QtWidgets.QWidget):
    _WIDE_BREAKPOINT = 760
    _MIN_EXPANDED_EVIDENCE_H = 180

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiPanel")
        self.setProperty("_ii_explicit_i18n", True)
        self.setAttribute(QtCore.Qt.WA_StyledBackground, True)
        self.theme = None
        self.setAutoFillBackground(True)
        self.setWindowTitle("相互作用分析")
        self.setMinimumWidth(320)
        self.result = None
        self._workspaces = {}
        self._restoring_workspace = False
        self._suspending_workspace = False
        self._workspace_visibility = SourceVisibility(cmd)
        self.visible_indices = []
        self.active_indices = []
        self._pair_selected = False
        self._evidence_height = 0
        if self._persistence_enabled():
            raw_eh = self._preferences_store().value("evidenceHeight", 0)
            try:
                eh = int(raw_eh)
                self._evidence_height = eh if eh >= self._MIN_EXPANDED_EVIDENCE_H else 0
            except (TypeError, ValueError):
                self._evidence_height = 0
        self._overview = None
        self._focus_render_hook = None
        self._focus_render_busy = False
        self._focus_render_error = None
        self._focused_key = None
        self._focused_index = None
        self._focused_indices = ()
        self._refreshing_results = False
        self._last_i18n_diagram_token = None
        self.atom_filter_dialog = None
        self.scene_export_dialog = None
        self.diagram_export_dialog = None
        self._diagram_export_pending = None
        self.about_dialog = None
        self.selection_scope = None
        self._selection_indices = None
        self._target_labels = {}
        self._last_target_options = None
        self._committed_receptor_model = None
        self._evidence_collapsed = True
        self._progress_visible = False
        self._dirty_changed = False
        self._notice_message = ""
        self._busy = False
        self._just_committed = False
        self._job = None
        self._prepared = None
        self._cancel_requested = False
        self._clear_after_job = False
        self._clear_all_after_job = False
        self._source_guard = None
        self._last_observed_view = None
        self._last_observed_state = None
        self._last_counts = (0, 0, 0, 0, False)
        self._workspace_timer = QtCore.QTimer(self)
        self._workspace_timer.setSingleShot(True)
        self._workspace_timer.setInterval(250)
        self._workspace_timer.timeout.connect(self._remember_workspace)
        self._initial_theme = PluginTheme(host_background())
        self._source_stale = False
        self._stale_reason = ""
        self._analysis_started = 0
        self._analysis_start_timer = QtCore.QTimer(self)
        self._analysis_start_timer.setSingleShot(True)
        self._analysis_start_timer.timeout.connect(lambda: self._prepare_and_start())
        self._analysis_message = ""
        owner = weakref.ref(self)
        def cleanup_destroyed(*_):
            panel = owner()
            if panel is not None:
                panel._cancel_on_destroy()
        self._destroy_cleanup = cleanup_destroyed
        self.destroyed.connect(cleanup_destroyed)
        QtWidgets.QApplication.instance().aboutToQuit.connect(self._cancel_on_destroy)
        self.debounce = QtCore.QTimer(self)
        self.debounce.setSingleShot(True)
        self.debounce.setInterval(300)
        self.debounce.timeout.connect(self.validate_selections)
        self._search_timer = QtCore.QTimer(self)
        self._search_timer.setSingleShot(True)
        self._search_timer.setInterval(80)
        self._search_timer.timeout.connect(self._apply_search_now)
        self._search_from_edit = False
        self.reflow = QtCore.QTimer(self)
        self.reflow.setSingleShot(True)
        self.reflow.timeout.connect(self._size_evidence)

        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        self.panel_scroll = QtWidgets.QScrollArea(self)
        self.panel_scroll.setObjectName("iiPanelScroll")
        self.panel_scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.panel_scroll.setWidgetResizable(True)
        self.panel_scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.panel_scroll.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarAsNeeded)
        self.panel_scroll.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self.panel_content = QtWidgets.QWidget()
        self.panel_content.setObjectName("iiPanelContent")
        self.panel_content.setMinimumWidth(0)
        self.panel_content.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        layout = QtWidgets.QVBoxLayout(self.panel_content)
        layout.setSizeConstraint(QtWidgets.QLayout.SetNoConstraint)
        self.panel_scroll.setWidget(self.panel_content)
        outer.addWidget(self.panel_scroll)
        layout.setContentsMargins(10, 6, 10, 6)
        layout.setSpacing(5)

        self.title_actions = QtWidgets.QWidget()
        actions = QtWidgets.QHBoxLayout(self.title_actions)
        actions.setContentsMargins(0, 0, 0, 0)
        actions.setSpacing(3)
        self.advanced = QtWidgets.QAction("分析与显示设置…", self)
        self.advanced.setToolTip("分析判据、线半径和总览标签")
        self.change_targets = QtWidgets.QAction("更改分析目标…", self)
        self.change_targets.setCheckable(True)
        self.change_targets.toggled.connect(self._edit_targets)
        self._setup_extended_actions()

        self.project_button = QtWidgets.QPushButton("")
        self.project_button.setObjectName("iiHeaderIcon")
        self.project_button.setProperty("hideMenuIndicator", True)
        self.project_button.setAccessibleName("项目与离线报告")
        self.project_button.setToolTip("打开／保存分析项目（.iiproj）或导出离线 HTML 报告")
        self.project_button.setFixedSize(28, 26)
        self.project_button.setIconSize(QtCore.QSize(15, 15))
        self.project_menu = make_menu(self.project_button, self._initial_theme)
        self.project_menu.addAction(self.project_open_action)
        self.project_menu.addAction(self.project_save_action)
        self.project_menu.addSeparator()
        self.project_menu.addAction(self.project_report_action)
        self.project_button.setMenu(self.project_menu)

        self.settings_button = QtWidgets.QPushButton("")
        self.settings_button.setObjectName("iiHeaderIcon")
        self.settings_button.setAccessibleName("分析与显示设置")
        self.settings_button.setToolTip("分析判据、占有率策略与三维显示设置")
        self.settings_button.setFixedSize(28, 26)
        self.settings_button.setIconSize(QtCore.QSize(15, 15))
        self.settings_button.clicked.connect(self.advanced.trigger)

        self.more = QtWidgets.QPushButton("")
        self.more.setObjectName("iiMoreButton")
        self.more.setProperty("hideMenuIndicator", True)
        self.more.setAccessibleName("更多操作")
        self.more.setToolTip("更多操作、诊断明细、清除与关于")
        self.more.setFixedSize(28, 26)
        self.more.setIconSize(QtCore.QSize(16, 16))
        options = self.options_menu = make_menu(self.more, self._initial_theme)
        self.atom_details = options.addAction("A/B 原子过滤明细…", self.show_atom_details)
        self.atom_details.setEnabled(False)
        options.addSeparator()
        self.language_menu = prepare_menu(options.addMenu("语言 / Language"), self._initial_theme)
        self.language_menu.setProperty("_ii_skip_i18n", True)
        if self.language_menu.menuAction() is not None:
            self.language_menu.menuAction().setProperty("_ii_skip_i18n", True)
        self._language_group = QtWidgets.QActionGroup(self)
        self._language_group.setExclusive(True)
        self._language_actions = {}
        cur_lang = get_language()
        for code, label in available_languages():
            act = self.language_menu.addAction(label)
            act.setProperty("_ii_skip_i18n", True)
            act.setCheckable(True)
            act.setChecked(code == cur_lang)
            act.setData(code)
            act.triggered.connect(lambda checked=False, c=code: set_language(c))
            self._language_group.addAction(act)
            self._language_actions[code] = act
        options.addSeparator()
        self.clean = QtWidgets.QAction("清除本次", self)
        self.clean.triggered.connect(self.clear)
        options.addAction(self.clean)
        self.clear_workspaces_action = options.addAction("清除所有体系记录", self.clear_all_workspaces)
        options.addSeparator()
        self.about_action = options.addAction("关于 Interaction Inspector…", self.show_about)
        self.more.setMenu(options)

        actions.addWidget(self.project_button)
        actions.addWidget(self.settings_button)
        actions.addWidget(self.more)
        self.local_title = QtWidgets.QWidget()
        local = QtWidgets.QHBoxLayout(self.local_title)
        local.setContentsMargins(0, 0, 0, 2)
        local.setSpacing(6)
        local_dot = QtWidgets.QLabel()
        local_dot.setObjectName("iiBrandDot")
        local.addWidget(local_dot)
        local_heading = QtWidgets.QLabel("相互作用分析")
        local_heading.setObjectName("iiPanelTitle")
        local.addWidget(local_heading, 1)
        local.addWidget(self.title_actions)
        layout.addWidget(self.local_title)

        self.context_area = QtWidgets.QWidget()
        context = QtWidgets.QVBoxLayout(self.context_area)
        context.setContentsMargins(0, 0, 0, 0)
        context.setSpacing(4)
        layout.addWidget(self.context_area)

        self.workspace_bar = QtWidgets.QWidget()
        workspace_row = QtWidgets.QHBoxLayout(self.workspace_bar)
        workspace_row.setContentsMargins(0, 0, 0, 0)
        workspace_row.setSpacing(6)
        self.workspace_count_badge = QtWidgets.QLabel("")
        self.workspace_count_badge.setObjectName("iiWsBadge")
        self.workspace_count_badge.hide()
        workspace_row.addWidget(self.workspace_count_badge)
        self.workspace_selector = TargetComboBox()
        self.workspace_selector.setObjectName("iiWorkspaceSelector")
        self.workspace_selector.setMinimumContentsLength(6)
        self.workspace_selector.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.workspace_selector.setAccessibleName("切换已分析体系")
        self.workspace_selector.setToolTip("保留各体系的结果、筛选和三维视角；切回时核对结构来源。")
        self.workspace_selector.addItem("新体系 · 选择分析目标", None)
        self.workspace_selector.currentIndexChanged[int].connect(self._workspace_selected)
        workspace_row.addWidget(self.workspace_selector, 1)
        self.new_workspace_button = QtWidgets.QPushButton("+ 新体系")
        self.new_workspace_button.setObjectName("iiSecondaryBtn")
        self.new_workspace_button.setToolTip("保留当前记录，为另一个复合物选择分析目标")
        self.new_workspace_button.clicked.connect(self.new_workspace)
        workspace_row.addWidget(self.new_workspace_button)
        context.addWidget(self.workspace_bar)
        self.workspace_bar.hide()

        # Compact unified Context Header (single-row on wide >= 760px, ultra-tight 2-line on narrow dock)
        self.source_row = QtWidgets.QFrame()
        self.source_row.setObjectName("iiContextCard")
        source_box = QtWidgets.QVBoxLayout(self.source_row)
        source_box.setContentsMargins(8, 3, 8, 3)
        source_box.setSpacing(1)
        self._source_top_row = source = QtWidgets.QHBoxLayout()
        source.setContentsMargins(0, 0, 0, 0)
        source.setSpacing(6)
        self.source_caption = _ResultCaption()
        self.source_caption.setMinimumHeight(18)
        source.addWidget(self.source_caption, 1)
        self.source_status = QtWidgets.QLabel()
        self.source_status.setObjectName("iiMuted")
        source.addWidget(self.source_status)
        self.source_status.hide()
        self.edit_targets_button = QtWidgets.QPushButton("更改目标")
        self.edit_targets_button.setObjectName("iiContextAction")
        self.edit_targets_button.clicked.connect(lambda: self.change_targets.setChecked(not self.change_targets.isChecked()))
        source.addWidget(self.edit_targets_button)
        source_box.addLayout(source)
        self._source_meta_widget = QtWidgets.QWidget(self.source_row)
        meta_row = QtWidgets.QHBoxLayout(self._source_meta_widget)
        meta_row.setContentsMargins(0, 0, 0, 0)
        meta_row.setSpacing(8)
        self.context_meta_label = _StatusLabel("")
        meta_row.addWidget(self.context_meta_label, 1)
        self.result_label = QtWidgets.QLabel()
        self.result_label.setObjectName("iiMuted")
        meta_row.addWidget(self.result_label)
        self._source_meta_layout = meta_row
        source_box.addWidget(self._source_meta_widget)
        context.addWidget(self.source_row)
        self.source_row.hide()

        self.target_editor = QtWidgets.QFrame()
        self.target_editor.setObjectName("iiTargetCard")
        editor = QtWidgets.QVBoxLayout(self.target_editor)
        editor.setContentsMargins(10, 8, 10, 8)
        editor.setSpacing(4)
        header = QtWidgets.QHBoxLayout()
        header.setSpacing(6)
        heading = QtWidgets.QLabel("分析目标")
        heading.setObjectName("iiHeading")
        header.addWidget(heading)
        header.addStretch()
        self.advanced_targets = QtWidgets.QPushButton("高级选择")
        self.advanced_targets.setObjectName("iiTextAction")
        self.advanced_targets.setCheckable(True)
        self.advanced_targets.setToolTip("显示整个对象、链和命名选区，并允许输入选区表达式；收起时保留已选目标。")
        self.advanced_targets.toggled.connect(self._set_target_advanced)
        header.addWidget(self.advanced_targets)
        refresh = QtWidgets.QPushButton("刷新选区")
        refresh.setObjectName("iiTextAction")
        refresh.clicked.connect(self.refresh_targets)
        header.addWidget(refresh)
        editor.addLayout(header)
        self.target_selection_hint = QtWidgets.QLabel("依次选择受体 A 和配体／第二蛋白 B，可在下拉框中搜索名称。")
        self.target_selection_hint.setObjectName("iiMuted")
        self.target_selection_hint.setWordWrap(True)
        editor.addWidget(self.target_selection_hint)
        self.advanced_target_hint = QtWidgets.QLabel("高级选择可使用整个对象、整条链、命名选区或 PyMOL 表达式；收起时保留已选目标。")
        self.advanced_target_hint.setObjectName("iiMuted")
        self.advanced_target_hint.setWordWrap(True)
        self.advanced_target_hint.hide()
        editor.addWidget(self.advanced_target_hint)
        targets = QtWidgets.QGridLayout()
        targets.setHorizontalSpacing(8)
        targets.setVerticalSpacing(4)
        self.selectors = []
        for i, name in enumerate(("A", "B")):
            box = TargetSelectionComboBox()
            box.setObjectName("iiTargetSelector")
            box.setEditable(True)
            box.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
            box.setMinimumContentsLength(6)
            box.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
            box.setInsertPolicy(QtWidgets.QComboBox.NoInsert)
            box.setAccessibleName("受体 / 目标 A" if i == 0 else "配体、第二蛋白或同链区域 / 目标 B")
            box.lineEdit().setPlaceholderText("选择或搜索受体蛋白" if i == 0 else "选择配体／蛋白／残基区域")
            box.setToolTip("可搜索对象、链、配体名或残基号；需要更大范围或表达式时打开“高级选择”。")
            box.editTextChanged.connect(self.schedule_validation)
            box.activated[int].connect(lambda idx, side=i: self._target_committed(idx, side=side))
            label = QtWidgets.QLabel("受体 A" if i == 0 else "目标 B")
            label.setObjectName("ii" + name)
            label.setAlignment(QtCore.Qt.AlignCenter)
            label.setFixedWidth(62)
            label.setToolTip("第一个分析目标，通常选择受体蛋白。" if i == 0 else "第二个分析目标，可选择小分子、多肽、另一条蛋白或同链残基区域。")
            label.setBuddy(box)
            targets.addWidget(label, i, 0)
            targets.addWidget(box, i, 1)
            self.selectors.append(box)
        self.run_button = ActionButton("分析")
        self.run_button.setObjectName("iiRun")
        self.run_button.setMinimumWidth(68)
        self.run_button.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Fixed)
        self.run_button.clicked.connect(self.analyze)
        targets.setColumnStretch(1, 1)
        editor.addLayout(targets)
        self.auto_exclude_region = StyledCheckBox("同链区域自动从受体排除")
        self.auto_exclude_region.setObjectName("iiAutoExclude")
        self.auto_exclude_region.setChecked(True)
        self.auto_exclude_region.setToolTip(
            "当 B 是 A 同一条链内的一部分时，从 A 排除 B 涉及的完整残基；B 保持原选择。"
            "相同目标、跨链或部分交叠不会自动处理。")
        self.auto_exclude_region.toggled.connect(self.schedule_validation)
        editor.addWidget(self.auto_exclude_region)
        context.addWidget(self.target_editor)

        self.status_area = QtWidgets.QStackedWidget()
        self.status_area.setObjectName("iiStatusArea")
        self.status_area.setFixedHeight(30)
        self.normal_status = QtWidgets.QWidget()
        normal = QtWidgets.QHBoxLayout(self.normal_status)
        normal.setContentsMargins(0, 0, 0, 0)
        normal.setSpacing(8)
        self.preview = _StatusLabel()
        normal.addWidget(self.preview, 1)
        normal.addWidget(self.run_button)
        self.status_area.addWidget(self.normal_status)
        context.addWidget(self.status_area)

        self._build_settings(self.advanced)
        self.dirty_bar = QtWidgets.QWidget()
        dirty = QtWidgets.QHBoxLayout(self.dirty_bar)
        dirty.setContentsMargins(0, 0, 0, 0)
        self.dirty_label = _StatusLabel("条件已更改，当前显示上次结果")
        dirty.addWidget(self.dirty_label, 1)
        self.rerun = QtWidgets.QPushButton("重新分析")
        self.rerun.setObjectName("iiStatusAction")
        self.rerun.clicked.connect(self.analyze)
        dirty.addWidget(self.rerun)
        self.status_area.addWidget(self.dirty_bar)
        self.progress_area = QtWidgets.QWidget()
        progress_layout = QtWidgets.QVBoxLayout(self.progress_area)
        progress_layout.setContentsMargins(0, 0, 0, 0)
        progress_layout.setSpacing(1)
        progress_header = QtWidgets.QHBoxLayout()
        progress_header.setContentsMargins(0, 0, 0, 0)
        self.progress_label = _StatusLabel("准备分析")
        progress_header.addWidget(self.progress_label, 1)
        self.elapsed_label = QtWidgets.QLabel()
        self.elapsed_label.setObjectName("iiMuted")
        progress_header.addWidget(self.elapsed_label)
        self.cancel_button = QtWidgets.QPushButton("取消")
        self.cancel_button.setObjectName("iiTextAction")
        self.cancel_button.setAccessibleName("取消本次分析")
        self.cancel_button.clicked.connect(self.cancel_analysis)
        progress_header.addWidget(self.cancel_button)
        progress_layout.addLayout(progress_header)
        self.progress_bar = QtWidgets.QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setTextVisible(False)
        self.progress_bar.setFixedHeight(3)
        progress_layout.addWidget(self.progress_bar)
        self.status_area.addWidget(self.progress_area)
        self.notice_status = QtWidgets.QWidget()
        notice = QtWidgets.QHBoxLayout(self.notice_status)
        notice.setContentsMargins(0, 0, 0, 0)
        self.notice_label = _StatusLabel()
        notice.addWidget(self.notice_label, 1)
        notice_close = QtWidgets.QPushButton("关闭提示")
        notice_close.setObjectName("iiTextAction")
        notice_close.clicked.connect(self._dismiss_notice)
        notice.addWidget(notice_close)
        self.status_area.addWidget(self.notice_status)
        self.status_area.setCurrentWidget(self.normal_status)
        self.elapsed_timer = QtCore.QTimer(self)
        self.elapsed_timer.setInterval(100)
        self.elapsed_timer.timeout.connect(self._update_elapsed)

        self._evidence_filter = None
        self._temporarily_enabled_kind = None
        self._pocket_stage = PocketSurfaceController()
        self._white_stage = WhiteStageController()
        self.cards = CompactCards(KINDS, self.filter, self._choose_evidence_filter, self._show_scope,
                                  parent=self, on_all=self.show_all_types, popup_only=False,
                                  theme=self._initial_theme)
        self.filters = self.cards.filters
        self.evidence_buttons = self.cards.evidence_buttons
        self.scope_buttons = self.cards.scope_buttons

        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setObjectName("iiResultPages")
        self.contacts = VirtualContactsTable(("A ↔ B", "类型", "距离 / Å"))
        self.contacts.setIconSize(QtCore.QSize(9, 9))
        self.contacts.horizontalHeader().setSortIndicator(-1, QtCore.Qt.AscendingOrder)
        self.contacts.setSortingEnabled(True)
        self.contacts.horizontalHeader().setSortIndicatorShown(True)
        self.contacts.horizontalHeader().setDefaultAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        if self.contacts.horizontalHeaderItem(2) is not None:
            self.contacts.horizontalHeaderItem(2).setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.contacts.horizontalHeader().setToolTip("单击表头按残基对、类型或距离排序")
        self.contacts.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self.contacts.customContextMenuRequested.connect(self._show_contacts_context_menu)
        self.summary = PairTree()
        self.summary.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self.summary.customContextMenuRequested.connect(self._show_tree_context_menu)
        self.warnings = _WarningsPage(self._focus_clash_row)
        self.clash_panel = self.warnings.clash_panel
        self.clash_title = self.warnings.clash_title
        self.clash_table = self.warnings.clash_table
        self.tabs.addTab(self.summary, "残基对")
        self.tabs.addTab(self.contacts, "接触")
        self.tabs.addTab(self.warnings, "提示")
        self.interaction_map = InteractionMap()
        self.tabs.addTab(self.interaction_map, "二维关系图")
        self.ligand_diagram = LigandDiagram()
        self.ligand_diagram.set_async_layout(True)
        self.ligand_diagram.set_stable_layout(True)
        self.ligand_diagram.layout_finished.connect(lambda *_: self._sync_extended_actions())
        self.ligand_diagram.layout_finished.connect(self._complete_diagram_export)
        self.tabs.addTab(self.ligand_diagram, "配体结构图")
        self.tabs.tabBar().hide()

        self.residue_search = QtWidgets.QLineEdit()
        self.residue_search.setObjectName("iiResidueSearch")
        self.residue_search.setAccessibleName("搜索相互作用残基")
        self.residue_search.setPlaceholderText("搜索残基，如 ASP231")
        self.residue_search.setToolTip("匹配任一侧的链、残基名或编号。例如 A:ASP231、ASP、231 或 A:。")
        self.residue_search.setClearButtonEnabled(True)
        self.residue_search.textEdited.connect(self._on_search_edited)
        self.residue_search.textChanged.connect(self._on_search_text_changed)
        self.residue_search.returnPressed.connect(self._apply_search_now)

        self._search_row = search = QtWidgets.QHBoxLayout()
        search.setContentsMargins(0, 0, 0, 0)
        search.setSpacing(6)
        search.addWidget(self.residue_search, 1)
        self.filter_button = QtWidgets.QToolButton()
        self.filter_button.setObjectName("iiFilterButton")
        self.filter_button.setProperty("iconOnly", True)
        self.filter_button.setText("")
        self.filter_button.setToolButtonStyle(QtCore.Qt.ToolButtonIconOnly)
        self.filter_button.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
        self.filter_button.setIconSize(QtCore.QSize(15, 15))
        self.filter_button.setAccessibleName("筛选类型、证据和PyMOL选区")
        self.filter_button.setToolTip("按相互作用类型、符合/候选证据或 PyMOL 选区筛选。")
        self.filter_button.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.filter_button.setMenu(self.cards.menu)
        self.cards.menu.addSeparator()
        self.scope_menu = prepare_menu(self.cards.menu.addMenu("PyMOL 选区"), self._initial_theme)
        self.scope_menu.aboutToShow.connect(self._populate_scope_menu)
        search.addWidget(self.filter_button)

        self.results_region = QtWidgets.QWidget()
        results_layout = QtWidgets.QVBoxLayout(self.results_region)
        results_layout.setContentsMargins(0, 0, 0, 0)
        results_layout.setSpacing(5)
        results_layout.addLayout(search)
        results_layout.addWidget(self.cards)

        self.filter_summary = FilterSummary()
        self.filter_summary.reset_requested.connect(self.reset_filters)
        results_layout.addWidget(self.filter_summary)

        self.covalent_banner = _ElidedBannerButton("")
        self.covalent_banner.setObjectName("iiWarnPill")
        self.covalent_banner.setProperty("hasWarnings", True)
        self.covalent_banner.setCursor(QtCore.Qt.PointingHandCursor)
        self.covalent_banner.clicked.connect(self._focus_next_covalent)
        self.covalent_banner.hide()
        self._covalent_index = 0
        results_layout.addWidget(self.covalent_banner)

        self._list_header_widget = QtWidgets.QWidget(self.results_region)
        self._list_header_layout = list_header = QtWidgets.QHBoxLayout(self._list_header_widget)
        list_header.setContentsMargins(0, 0, 0, 0)
        list_header.setSpacing(6)
        self.view_navigation = ViewNavigation()
        self.view_button = self.view_navigation.compact_button
        self.view_navigation.changed.connect(self._navigate_view)
        list_header.addWidget(self.view_navigation, 1)
        self.status_button = QtWidgets.QPushButton("0")
        self.status_button.setObjectName("iiWarnPill")
        self.status_button.setProperty("hasWarnings", False)
        self.status_button.setIconSize(QtCore.QSize(13, 13))
        self.status_button.setAccessibleName("结构提示")
        self.status_button.setToolTip("查看本次分析的结构提示与注意事项")
        self.status_button.clicked.connect(lambda: self.tabs.setCurrentWidget(self.warnings))
        self.status_button.setEnabled(False)
        list_header.addWidget(self.status_button)
        results_layout.addWidget(self._list_header_widget)
        self._wide_chrome = None

        # In-diagram sub-mode bar: toggle chemical diagram vs residue map
        self._diagram_submode = None
        self.diagram_mode_bar = QtWidgets.QWidget()
        dm_layout = QtWidgets.QHBoxLayout(self.diagram_mode_bar)
        dm_layout.setContentsMargins(0, 0, 0, 0)
        dm_layout.setSpacing(4)
        self.diagram_chem_button = QtWidgets.QPushButton("化学结构图")
        self.diagram_chem_button.setObjectName("iiTextAction")
        self.diagram_chem_button.setCheckable(True)
        self.diagram_chem_button.setCursor(QtCore.Qt.PointingHandCursor)
        self.diagram_chem_button.setToolTip("显示配体／多肽二维化学结构及受体接触标注")
        self.diagram_chem_button.clicked.connect(lambda: self._choose_diagram_submode("ligand"))
        self.diagram_map_button = QtWidgets.QPushButton("残基关系图")
        self.diagram_map_button.setObjectName("iiTextAction")
        self.diagram_map_button.setCheckable(True)
        self.diagram_map_button.setCursor(QtCore.Qt.PointingHandCursor)
        self.diagram_map_button.setToolTip("显示 A/B 双侧残基二分接触网络（适合蛋白–蛋白大界面）")
        self.diagram_map_button.clicked.connect(lambda: self._choose_diagram_submode("map"))
        self._diagram_mode_group = QtWidgets.QButtonGroup(self)
        self._diagram_mode_group.setExclusive(True)
        self._diagram_mode_group.addButton(self.diagram_chem_button)
        self._diagram_mode_group.addButton(self.diagram_map_button)
        self.diagram_mode_hint = QtWidgets.QLabel("")
        self.diagram_mode_hint.setObjectName("iiMuted")
        dm_layout.addWidget(self.diagram_chem_button)
        dm_layout.addWidget(self.diagram_map_button)
        dm_layout.addStretch(1)
        dm_layout.addWidget(self.diagram_mode_hint)
        self.diagram_mode_bar.hide()
        results_layout.addWidget(self.diagram_mode_bar)

        self.split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        self.split.setHandleWidth(2)
        self.split.setChildrenCollapsible(False)
        self.split.addWidget(self.tabs)
        evidence_zone = self.evidence_zone = QtWidgets.QWidget()
        zone_layout = QtWidgets.QVBoxLayout(evidence_zone)
        zone_layout.setContentsMargins(0, 0, 0, 0)
        zone_layout.setSpacing(0)
        self.evidence_card = QtWidgets.QFrame(evidence_zone)
        self.evidence_card.setObjectName("iiEvidenceZone")
        zone_layout.addWidget(self.evidence_card, 1)
        zone_layout.addStretch(0)
        self._evidence_zone_layout = zone_layout
        evidence_layout = QtWidgets.QVBoxLayout(self.evidence_card)
        evidence_layout.setContentsMargins(10, 6, 10, 6)
        evidence_layout.setSpacing(5)
        evidence_header = QtWidgets.QHBoxLayout()
        evidence_header.setSpacing(6)
        self.evidence_title = _StatusLabel("几何证据")
        self.evidence_title.setObjectName("iiEvidenceTitle")
        evidence_header.addWidget(self.evidence_title, 1)
        self.locate = QtWidgets.QPushButton("定位")
        self.locate.setObjectName("iiReturnView")
        self.locate.setMinimumWidth(64)
        self.locate.setIconSize(QtCore.QSize(15, 15))
        self.locate.clicked.connect(self.locate_current)
        self.collapse_evidence = QtWidgets.QPushButton("详情")
        self.collapse_evidence.setObjectName("iiDisclosure")
        self.collapse_evidence.setAccessibleName("展开或收起详细证据")
        self.collapse_evidence.clicked.connect(self._toggle_evidence)
        evidence_header.addWidget(self.locate)
        evidence_header.addWidget(self.collapse_evidence)
        self.copy_button = ActionButton("复制")
        self.copy_button.setObjectName("iiDisclosure")
        self.copy_button.setToolTip("复制当前接触的论文引用或完整几何证据")
        self.copy_menu = make_menu(self.copy_button, self._initial_theme)
        self.copy_citation_action = self.copy_menu.addAction(
            "复制单行论文引用（Ctrl+Shift+C）", self.copy_current_citation)
        self.copy_evidence_action = self.copy_menu.addAction(
            "复制完整几何证据", self.copy_current_evidence)
        self.copy_button.setMenu(self.copy_menu)
        evidence_header.addWidget(self.copy_button)
        evidence_layout.addLayout(evidence_header)
        self.summary_detail = EvidenceSummary(evidence_zone, theme=self._initial_theme)
        self.summary_detail.layout_changed.connect(lambda: self.reflow.start(0))
        evidence_layout.addWidget(self.summary_detail)
        self._evidence_layout = evidence_layout
        self._detail_panel = None
        self.split.addWidget(evidence_zone)
        self.tabs.setMinimumHeight(85)
        self.split.setStretchFactor(0, 1)
        self.split.setStretchFactor(1, 0)
        self.split.splitterMoved.connect(self._remember_evidence_size)
        results_layout.addWidget(self.split, 1)

        self.results_stack = QtWidgets.QStackedWidget()
        self.empty_state = self._build_empty_state()
        self.results_stack.addWidget(self.empty_state)
        self.results_stack.addWidget(self.results_region)
        layout.addWidget(self.results_stack, 1)
        self._navigation = [_RowNavigation(self.contacts, self._select_contact)]
        self.summary.picked.connect(self._select_tree)
        self.interaction_map.picked.connect(self._select_map)
        self.ligand_diagram.picked.connect(self._select_ligand_diagram)
        self.ligand_diagram.export_requested.connect(self.export_ligand_diagram)
        self.ligand_diagram.overview_requested.connect(self._ligand_overview)
        self.summary.reconciled.connect(self._tree_reconciled)
        self.tabs.currentChanged.connect(self._tab_changed)

        self.footer_widget = QtWidgets.QFrame()
        self.footer_widget.setObjectName("iiFooterBar")
        self.footer_layout = footer = QtWidgets.QHBoxLayout(self.footer_widget)
        footer.setContentsMargins(0, 6, 0, 0)
        footer.setSpacing(6)
        self._compact_footer = None
        self.tools_tool_button = ActionButton("工具")
        self.tools_tool_button.setObjectName("iiToolPill")
        self.tools_tool_button.setProperty("monochromeIcon", True)
        self.tools_tool_button.setIconSize(QtCore.QSize(14, 14))
        self.tools_tool_button.setMinimumWidth(82)
        self.tools_tool_button.setToolTip("配体接触对比、多构象接触统计与界面埋藏面积")
        self.tools_tool_button.setCursor(QtCore.Qt.PointingHandCursor)
        self.tools_menu = self.analysis_tools_menu
        self.tools_tool_button.setMenu(self.tools_menu)
        footer.addWidget(self.tools_tool_button)

        self.stage_tool_button = ActionButton("舞台")
        self.stage_tool_button.setObjectName("iiToolPill")
        self.stage_tool_button.setProperty("monochromeIcon", True)
        self.stage_tool_button.setIconSize(QtCore.QSize(14, 14))
        self.stage_tool_button.setMinimumWidth(82)
        self.stage_tool_button.setToolTip("可逆三维舞台：开关半透明结合口袋表面与白底汇报预览（绝不改动原结构）")
        self.stage_tool_button.setCursor(QtCore.Qt.PointingHandCursor)
        self.stage_menu = make_menu(self.stage_tool_button, self._initial_theme)
        self.pocket_surface_action = self.stage_menu.addAction("半透明结合口袋表面（5 Å）")
        self.pocket_surface_action.setCheckable(True)
        self.pocket_surface_action.toggled.connect(self.toggle_pocket_surface)
        slider_action = QtWidgets.QWidgetAction(self.stage_menu)
        slider_box = QtWidgets.QWidget(self.stage_menu)
        slider_box.setObjectName("iiStageSliderBox")
        sb_layout = QtWidgets.QHBoxLayout(slider_box)
        sb_layout.setContentsMargins(14, 4, 12, 6)
        sb_layout.setSpacing(8)
        sb_lbl = QtWidgets.QLabel("口袋透明度", slider_box)
        sb_lbl.setObjectName("iiMuted")
        sb_layout.addWidget(sb_lbl)
        self.pocket_transparency_slider = QtWidgets.QSlider(QtCore.Qt.Horizontal, slider_box)
        self.pocket_transparency_slider.setRange(0, 85)
        self.pocket_transparency_slider.setSingleStep(5)
        self.pocket_transparency_slider.setPageStep(10)
        initial_pt = int(self._settings.pocket_transparency)
        self.pocket_transparency_slider.setValue(initial_pt)
        self._pocket_stage.set_transparency(initial_pt / 100.0)
        self.pocket_transparency_slider.setFixedWidth(104)
        self.pocket_transparency_slider.setToolTip("实时调节结合口袋表面的透明度（0% 不透明 — 85% 极透明，默认 40%）")
        sb_layout.addWidget(self.pocket_transparency_slider)
        self.pocket_transparency_value = QtWidgets.QLabel("{}%".format(initial_pt), slider_box)
        self.pocket_transparency_value.setObjectName("iiMuted")
        self.pocket_transparency_value.setFixedWidth(32)
        self.pocket_transparency_value.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        sb_layout.addWidget(self.pocket_transparency_value)
        self.pocket_transparency_slider.valueChanged.connect(self._on_pocket_transparency_changed)
        self.pocket_transparency_slider.sliderReleased.connect(self._flush_user_preferences)
        slider_action.setDefaultWidget(slider_box)
        self.stage_menu.addAction(slider_action)
        self.stage_menu.addSeparator()
        self.white_stage_action = self.stage_menu.addAction("白底汇报舞台（可逆）")
        self.white_stage_action.setCheckable(True)
        self.white_stage_action.toggled.connect(self.toggle_white_stage)
        self.stage_menu.addSeparator()
        self.reset_stage_action = self.stage_menu.addAction("还原全部舞台效果", self.reset_stage_effects)
        self.stage_tool_button.setMenu(self.stage_menu)
        footer.addWidget(self.stage_tool_button)
        footer.addStretch()

        self.save = ActionButton("导出")
        self.save.setObjectName("iiExport")
        self.save.setProperty("monochromeIcon", True)
        self.save.setIconSize(QtCore.QSize(14, 14))
        self.save.setMinimumWidth(88)
        self.export_menu = make_menu(self.save, self._initial_theme)
        self.detailed_export_menu = make_menu(self.export_menu, self._initial_theme, title="完整 CSV（含分析参数）")
        self.save.setMenu(self.export_menu)
        self._build_export_actions()
        footer.addWidget(self.save)
        layout.addWidget(self.footer_widget)
        self.footer_widget.hide()
        self.save.setEnabled(False)
        self.residue_search.setEnabled(False)
        self.clean.setEnabled(False)
        self._set_evidence([])
        self.refresh_theme()

        self.display_timer = QtCore.QTimer(self)
        self.display_timer.setInterval(1000)
        self.display_timer.timeout.connect(self._refresh_display)
        self.display_timer.start()
        self.source_timer = QtCore.QTimer(self)
        self.source_timer.setInterval(2500)
        self.source_timer.timeout.connect(self._check_structure)
        self.source_timer.start()
        self.refresh_targets()
        self._show_results(False)
        self._sync_status()
        self._sync_workspace_selector()

        # Productivity keyboard shortcuts scoped to this dock widget
        self._shortcut_search = QtWidgets.QShortcut(QtGui.QKeySequence("Ctrl+F"), self)
        self._shortcut_search.setContext(QtCore.Qt.WidgetWithChildrenShortcut)
        self._shortcut_search.activated.connect(self._focus_search_box)
        self._shortcut_escape = QtWidgets.QShortcut(QtGui.QKeySequence("Esc"), self)
        self._shortcut_escape.setContext(QtCore.Qt.WidgetWithChildrenShortcut)
        self._shortcut_escape.activated.connect(self._escape_focus)
        self._shortcut_citation = QtWidgets.QShortcut(QtGui.QKeySequence("Ctrl+Shift+C"), self)
        self._shortcut_citation.setContext(QtCore.Qt.WidgetWithChildrenShortcut)
        self._shortcut_citation.activated.connect(self.copy_current_citation)

        self.reflow.start(0)
        install_live_i18n(self, self._on_language_changed)

    @property
    def detail(self):
        if self._detail_panel is None:
            panel = self._detail_panel = EvidencePanel(
                self.evidence_zone, compact=True, theme=self.theme or self._initial_theme
            )
            panel.copy.hide()
            panel.row_changed.connect(self._choose_evidence)
            if hasattr(panel, "layout_changed"):
                panel.layout_changed.connect(lambda: self.reflow.start(0))
            self._evidence_layout.addWidget(panel, 1)
            panel.setVisible(bool(self.active_indices) and not self._evidence_collapsed)
            if self.active_indices and self.result is not None:
                panel.show_rows(self.result, self.active_indices, self.current_index)
        return self._detail_panel

    def materialize_all(self):
        """Construct all lazy dialogs, panes, and deferred views (for i18n/UI audits)."""
        self._ensure_settings_built()
        _ = self.detail
        self.interaction_map.ensure_layout()
        self.ligand_diagram.ensure_layout()

    def _schedule_remember_workspace(self):
        if self.result is not None and not self._restoring_workspace and not self._suspending_workspace:
            self._workspace_timer.start()

    def _on_language_changed(self):
        cur = get_language()
        for code, act in getattr(self, "_language_actions", {}).items():
            act.setChecked(code == cur)
        if self.contacts.model() is not None:
            self.contacts.model().refresh_i18n()
        self.view_navigation.refresh_i18n()
        if self.result is not None:
            if self.theme is not None:
                self.source_caption.show_result(self.result, self.theme)
            self._render_warnings(self.result)
            self._populate_clashes(self.result.get("clashes") or ())
            self._populate_covalent(self.result.get("covalent_bonds") or ())
            self.refresh_results()
            if hasattr(self, "ligand_diagram") and self.ligand_diagram.result is not None and not self.ligand_diagram._defer_layout:
                self.ligand_diagram._rebuild()
            if (hasattr(self, "interaction_map") and getattr(self.interaction_map, "result", None) is not None
                    and not getattr(self.interaction_map, "_deferred_layout", False)):
                self.interaction_map._rebuild()
        else:
            self.validate_selections()
        self._sync_workspace_selector()
        self._sync_status()
        self._update_dirty()
        self._update_locate_buttons()
        self._compact_footer = None
        self._sync_footer_density()
        if self.result is not None:
            self._last_i18n_diagram_token = (id(self.result), cur)
        if not is_default_language() and not is_live_retranslating():
            retranslate_widget_tree(self)

    def _build_empty_state(self):
        state = QtWidgets.QWidget()
        state.setObjectName("iiEmptyState")
        body = QtWidgets.QVBoxLayout(state)
        body.setContentsMargins(4, 14, 4, 14)
        body.setSpacing(10)
        self.empty_heading = QtWidgets.QLabel("从两个目标开始")
        self.empty_heading.setObjectName("iiEmptyHeading")
        body.addWidget(self.empty_heading)
        self.empty_caption = QtWidgets.QLabel("选择两个不重叠的结构区域，支持蛋白–配体和蛋白–蛋白分析。")
        self.empty_caption.setObjectName("iiMuted")
        self.empty_caption.setWordWrap(True)
        body.addWidget(self.empty_caption)
        steps = QtWidgets.QGridLayout()
        steps.setHorizontalSpacing(10)
        steps.setVerticalSpacing(10)
        for row, (title, caption) in enumerate((
                ("选择两侧", "在两行下拉框中搜索并选择受体 A、配体／第二蛋白 B。"),
                ("运行分析", "核对两侧原子数，然后点击“分析”。"),
                ("查看接触", "点击残基对定位三维并核对证据，也可切换二维关系图。"))):
            number = QtWidgets.QLabel(str(row + 1).zfill(2))
            number.setObjectName("iiStepNumber")
            number.setAlignment(QtCore.Qt.AlignCenter)
            steps.addWidget(number, row, 0, QtCore.Qt.AlignTop)
            copy = QtWidgets.QVBoxLayout()
            copy.setSpacing(2)
            heading = QtWidgets.QLabel(title)
            heading.setObjectName("iiStepTitle")
            detail = QtWidgets.QLabel(caption)
            detail.setObjectName("iiMuted")
            detail.setWordWrap(True)
            copy.addWidget(heading)
            copy.addWidget(detail)
            steps.addLayout(copy, row, 1)
        steps.setColumnStretch(1, 1)
        body.addLayout(steps)
        body.addStretch(1)
        return state

    def _use_batch_result(self, payload):
        prepared = payload.get("prepared")
        if self._busy:
            bridge.discard_analysis(prepared)
            self._notice("当前分析尚未完成，请完成后再查看对比接触。")
            return
        try:
            prepared["radius"] = self._line_width_val()
            prepared["label_mode"] = self._label_mode_val()
            result = bridge.finalize_analysis(prepared, payload["computed"])
            for box, expression in zip(self.selectors, (result["selection_a"], result["selection_b"])):
                box.blockSignals(True)
                box.setCurrentText(expression)
                box.blockSignals(False)
            self._apply_result_to_settings(result)
            self._commit_result(result)
        except Exception as error:
            bridge.discard_analysis(prepared)
            QtWidgets.QMessageBox.warning(self, tr("无法定位对比结果"), tr(str(error)))
            return
        index = payload.get("contact_index")
        if index is not None and index in self.visible_indices:
            self.tabs.setCurrentWidget(self.contacts)
            row = self._contact_source_row(index)
            if row >= 0:
                self.contacts.blockSignals(True)
                self.contacts.setCurrentCell(row, 0)
                self.contacts.blockSignals(False)
            self._set_evidence([index], index)
            self._locate(toggle=False)

    def show_about(self):
        if self.about_dialog is None:
            self.about_dialog = AboutDialog(parent=self, theme=self.theme)
        else:
            self.about_dialog.apply_theme(self.theme)
        self.about_dialog.show()
        if self.about_dialog.isMinimized():
            self.about_dialog.showNormal()
        self.about_dialog.raise_()
        self.about_dialog.activateWindow()

    def _show_results(self, available):
        self.results_stack.setCurrentWidget(self.results_region if available else self.empty_state)
        self.footer_widget.setVisible(available)
        self.view_navigation.set_enabled(available)
        self.filter_button.setEnabled(available)

    def _preferred_diagram_page(self):
        if self._diagram_submode == "ligand":
            return self.ligand_diagram
        if self._diagram_submode == "map":
            return self.interaction_map
        candidates = getattr(self.ligand_diagram, "_candidates", None) or ()
        return self.ligand_diagram if candidates else self.interaction_map

    def _choose_diagram_submode(self, mode):
        self._diagram_submode = mode
        self.tabs.setCurrentWidget(self.ligand_diagram if mode == "ligand" else self.interaction_map)

    def _sync_diagram_mode_bar(self):
        if not hasattr(self, "diagram_mode_bar"):
            return
        page = self.tabs.currentWidget()
        in_diagram = page in (self.ligand_diagram, self.interaction_map)
        self.diagram_mode_bar.setVisible(in_diagram)
        if not in_diagram:
            return
        self.diagram_chem_button.setChecked(page is self.ligand_diagram)
        self.diagram_map_button.setChecked(page is self.interaction_map)
        candidates = getattr(self.ligand_diagram, "_candidates", None) or ()
        if page is self.interaction_map and not candidates:
            _set_tr_prop(self.diagram_mode_hint, "text", "PPI 界面默认视图", self.diagram_mode_hint.setText)
            self.diagram_mode_hint.show()
        else:
            self.diagram_mode_hint.setText("")
            self.diagram_mode_hint.hide()

    def _navigate_view(self, key):
        if key == "diagram":
            page = self._preferred_diagram_page()
        else:
            page = {"pair": self.summary, "contact": self.contacts,
                    "map": self.interaction_map, "ligand": self.ligand_diagram,
                    "warnings": self.warnings}[key]
        self.tabs.setCurrentWidget(page)

    def _edit_targets(self, expanded, *, validate=True):
        self.target_editor.setVisible(expanded or self.result is None)
        _set_tr_prop(self.change_targets, "text", "收起目标编辑" if expanded else "更改分析目标…", self.change_targets.setText)
        _set_tr_prop(self.edit_targets_button, "text", "收起编辑" if expanded else "更改目标", self.edit_targets_button.setText)
        if expanded and not self._busy:
            self._progress_visible = False
        self._sync_status()
        if expanded:
            self.refresh_targets(validate=validate)
        self.reflow.start(0)

    def show_atom_details(self):
        if self.result is None:
            return
        if self.atom_filter_dialog is None:
            self.atom_filter_dialog = AtomFilterDialog(self)
        self.atom_filter_dialog.set_result(self.result)
        self.atom_filter_dialog.show()
        self.atom_filter_dialog.raise_()
        self.atom_filter_dialog.activateWindow()

    def open_selection_menu(self):
        if self.result is None:
            return
        menu = make_menu(self.residue_search, self.theme)
        self._populate_selection_menu(menu)
        exec_dialog(menu, self.residue_search.mapToGlobal(QtCore.QPoint(0, self.residue_search.height())))
        menu.deleteLater()

    def _populate_scope_menu(self):
        self._populate_selection_menu(self.scope_menu)

    def _populate_selection_menu(self, menu):
        menu.clear()
        names = set(cmd.get_names("selections")) - set(bridge.display_selections())
        current = menu.addAction(tr("使用当前 PyMOL 选区（sele）"))
        current.setEnabled("sele" in names)
        current.triggered.connect(lambda: self.use_selection_filter("sele"))
        others = sorted(names - {"sele"})
        if others:
            named = prepare_menu(menu.addMenu(tr("使用命名选区")), self.theme)
            for name in others:
                action = named.addAction(name)
                action.triggered.connect(lambda _checked=False, source=name: self.use_selection_filter(source))
        if self.selection_scope is not None:
            menu.addSeparator()
            refresh = menu.addAction(tr("重新读取选区"))
            name = self.selection_scope["name"]
            refresh.setEnabled(name in names)
            refresh.triggered.connect(lambda: self.use_selection_filter(name))
            menu.addAction(tr("清除选区筛选"), self.clear_selection_filter)

    def use_selection_filter(self, name="sele"):
        if self.result is None:
            return
        try:
            scope = read_selection(name)
            indices = matching_indices(self.result, scope)
        except Exception as error:
            self._notice("读取 PyMOL 选区时遇到问题 · " + str(error))
            return
        self.selection_scope = scope
        self._selection_indices = indices
        self.validate_selections()
        self._sync_status()
        if self.tabs.currentWidget() is self.warnings:
            self.tabs.setCurrentWidget(self.summary)
        self.refresh_results()

    def clear_selection_filter(self):
        self.selection_scope = self._selection_indices = None
        if self.result is not None:
            self.validate_selections()
            self._sync_status()
            self.refresh_results()

    def _notice(self, message):
        self._notice_message = message
        self.notice_label.setText(message)
        self._sync_status()

    def _dismiss_notice(self):
        self._notice_message = ""
        self._sync_status()

    def _sync_status(self):
        if not hasattr(self, "notice_status"):
            return
        editing = not self.target_editor.isHidden() or self.result is None
        self.run_button.setVisible(editing)
        self.status_area.setFixedHeight(30 if editing else 26)
        historical = self.result is not None and (self._source_stale or self._dirty_changed or self._busy or editing)
        self.source_status.setVisible(historical)
        _set_tr_prop(self.source_status, "text", "旧快照" if self._source_stale else "上次结果", self.source_status.setText)
        _set_tr_prop(self.source_status, "tip", self._stale_reason if self._source_stale else "下方仍显示上次分析结果。", self.source_status.setToolTip)
        if not editing and self.result is not None:
            counts = self.result.get("atom_filter", {})
            if "selected" in counts.get("A", {}) and "selected" in counts.get("B", {}):
                summary_atoms = "A {} 原子 · B {} 原子".format(counts["A"]["selected"], counts["B"]["selected"])
                self.preview.setText(summary_atoms)
                self.preview.setToolTip(tr("本次分析的原子数\nA：{}\nB：{}".format(self.result["selection_a"], self.result["selection_b"])))
                self.context_meta_label.setText(summary_atoms)
            else:
                self.context_meta_label.setText("构象 {}".format(self.result["state"]))
        if self._busy:
            page = self.progress_area
        elif self._notice_message:
            page = self.notice_status
        elif self.result is not None and self._source_stale and not editing:
            page = self.dirty_bar
        elif self._progress_visible:
            page = self.progress_area
        elif editing:
            page = self.normal_status
        elif self.result is not None and self._dirty_changed:
            page = self.dirty_bar
        else:
            page = self.normal_status
        self.status_area.setCurrentWidget(page)
        idle_collapsed = (page is self.normal_status and not editing and self.result is not None)
        self.status_area.setVisible(not idle_collapsed)

    def _update_dirty(self, *_):
        if self.result is None:
            self._dirty_changed = False
            self._sync_status()
            return
        result = self.result
        cur_state = cmd.get_state()
        self._last_observed_state = cur_state
        changed = (tuple(box.currentText().strip() for box in self.selectors) !=
                   (result.get("requested_selection_a", result["selection_a"]),
                    result.get("requested_selection_b", result["selection_b"]))
                   or self._overlap_mode() != result.get("overlap_mode", "auto")
                   or self._water_selection_text().strip() != (result.get("water_selection") or "")
                   or self._settings_values() != result["parameters"]
                   or cur_state != result["state"])
        self.dirty_label.setText("结构已变化，当前结果为旧快照。请重新分析。" if self._source_stale
                                 else "条件已更改，当前显示上次结果")
        self.dirty_label.setToolTip(tr(self._stale_reason if self._source_stale else "重新分析后才会使用新条件。"))
        self._dirty_changed = changed
        self.rerun.setEnabled(self.run_button.isEnabled() and not self._busy)
        self._sync_status()

    def _check_structure(self, force=False):
        if (self.result is not None and not self._source_stale
                and self.result.get("source_validation", {}).get("status") == "changed"):
            self._invalidate_source(self.result["source_validation"].get("reason") or "分析来源已变化。")
            return False
        if (self.result is None or self._source_guard is None or self._source_stale
                or (not force and ((not self.isVisible() and self._overview is None)
                                   or QtWidgets.QApplication.mouseButtons() != QtCore.Qt.NoButton))):
            return not self._source_stale
        try:
            unchanged, reason = check_signature(self._source_guard, fast=not force)
        except TypeError:
            unchanged, reason = check_signature(self._source_guard)
        if not unchanged:
            self._invalidate_source(reason)
        return unchanged

    def _invalidate_source(self, reason):
        self._source_stale = True
        for entry in self._workspaces.values():
            if entry["result"] is self.result:
                entry["stale"], entry["reason"] = True, reason
        if self.result is not None:
            self._workspace_visibility.forget(self.result)
        self._sync_workspace_selector()
        self._stale_reason = reason
        validation = dict(self.result.get("source_validation", {}))
        validation.update(status="changed", reason=reason)
        self.result["source_validation"] = validation
        try:
            bridge.retire_stale_result(self.result)
        except Exception as error:
            self._notice("清理旧标注时遇到问题 · " + str(error))
        self._source_guard = None
        self._last_observed_view = None
        self._last_observed_state = None
        self._last_counts = (0, 0, 0, 0, False)
        self._workspace_timer.stop()
        self._overview = self._focused_key = self._focused_index = None
        self._focused_indices = ()
        self._detach_focus_render()
        self.display_timer.setInterval(1000)
        self._update_locate_buttons()
        self._update_dirty()
        self._update_filter_summary()
        self._update_export(self._has_filters())

    def _remember_evidence_size(self, *_):
        if self.active_indices and not self._evidence_collapsed and self.split.orientation() == QtCore.Qt.Vertical:
            self._evidence_height = max(self._MIN_EXPANDED_EVIDENCE_H, self.split.sizes()[1])
            if self._persistence_enabled():
                self._preferences_store().setValue("evidenceHeight", self._evidence_height)

    def _chrome_overhead_height(self):
        """Measure visible chrome outside self.split so short docks know when to scroll."""
        layout = self.panel_content.layout()
        m = layout.contentsMargins()
        overhead = m.top() + m.bottom() + 8
        if not self.local_title.isHidden():
            overhead += max(24, self.local_title.sizeHint().height()) + layout.spacing()
        if not self.context_area.isHidden():
            overhead += self.context_area.sizeHint().height() + layout.spacing()
        if not self.footer_widget.isHidden():
            overhead += max(34, self.footer_widget.sizeHint().height()) + layout.spacing()
        if not self.results_region.isHidden():
            rl = self.results_region.layout()
            overhead += CONTROL_HEIGHT + 24 + rl.spacing() * 2
            if not self._list_header_widget.isHidden():
                overhead += 28 + rl.spacing()
            for widget in (self.filter_summary, self.covalent_banner, self.diagram_mode_bar):
                if not widget.isHidden():
                    overhead += max(20, widget.sizeHint().height()) + rl.spacing()
        return overhead

    def _sync_wide_chrome(self, wide):
        """Fold Context Header to 1 row and merge ViewNav + Search toolbar on wide desktop (>=760px)."""
        if wide == self._wide_chrome:
            return
        self._wide_chrome = wide
        if wide:
            # Move result_label inline into source top row (single 34px Context Header)
            self._source_meta_layout.removeWidget(self.result_label)
            idx = self._source_top_row.indexOf(self.edit_targets_button)
            self._source_top_row.insertWidget(max(0, idx), self.result_label)
            self._source_meta_widget.hide()
            # Combine view_navigation + residue_search + filter_button + status_button onto 1 toolbar row
            self._list_header_layout.removeWidget(self.view_navigation)
            self._list_header_layout.removeWidget(self.status_button)
            self.view_navigation.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)
            self._search_row.insertWidget(0, self.view_navigation)
            self._search_row.addWidget(self.status_button)
            self._list_header_widget.hide()
        else:
            # Restore compact 2-line Context Header & full-width search row on narrow dock
            self._source_top_row.removeWidget(self.result_label)
            self._source_meta_layout.addWidget(self.result_label)
            self._source_meta_widget.show()
            self._search_row.removeWidget(self.view_navigation)
            self._search_row.removeWidget(self.status_button)
            self.view_navigation.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
            self._list_header_layout.addWidget(self.view_navigation, 1)
            self._list_header_layout.addWidget(self.status_button)
            self._list_header_widget.show()

    def _size_evidence(self):
        if getattr(self, "_sizing_evidence", False):
            return
        self._sizing_evidence = True
        try:
            wide = self.width() >= self._WIDE_BREAKPOINT
            self._sync_wide_chrome(wide)
            target_orient = QtCore.Qt.Horizontal if wide else QtCore.Qt.Vertical
            if self.split.orientation() != target_orient:
                self.split.setOrientation(target_orient)
                self.split.setHandleWidth(4 if wide else 2)

            page = self.tabs.currentWidget()
            page_layout = page.layout() if page is not None else None
            minimum_top = max(85, page.minimumSizeHint().height() if page is not None else 85)
            if page_layout is not None and page_layout.hasHeightForWidth():
                minimum_top = max(minimum_top, page_layout.minimumHeightForWidth(max(160, self.tabs.width() - 4)))
            if page in (self.interaction_map, self.ligand_diagram):
                graph = page
                overhead = max(0, graph.height() - graph.view.viewport().height())
                if overhead <= 0:
                    overhead = max(60, graph.minimumSizeHint().height() - 112)
                minimum_top = max(minimum_top, overhead + max(112, graph.view.minimumHeight()))
            if self.tabs.minimumHeight() != minimum_top:
                self.tabs.setMinimumHeight(minimum_top)

            vp_h = self.panel_scroll.viewport().height()
            chrome_h = self._chrome_overhead_height()

            if not self.active_indices:
                self.evidence_zone.setMinimumWidth(0)
                self.evidence_zone.setMaximumWidth(16777215)
                required = chrome_h + minimum_top
                target_min = required if (vp_h > 0 and required > vp_h) else 0
                if self.panel_content.minimumHeight() != target_min:
                    self.panel_content.setMinimumHeight(target_min)
                return

            if wide:
                self.evidence_zone.setMinimumHeight(0)
                self.evidence_zone.setMaximumHeight(16777215)
                split_w = max(self.width() - 24, self.split.width())
                side_w = max(290, min(420, int(split_w * 0.35)))
                self.evidence_zone.setMinimumWidth(260)
                self.evidence_zone.setMaximumWidth(max(320, int(split_w * 0.44)))
                target_sizes = [max(360, split_w - side_w), side_w]
                if self.split.sizes() != target_sizes:
                    self.split.setSizes(target_sizes)
                if self._evidence_collapsed:
                    self._evidence_zone_layout.setStretch(0, 0)
                    self._evidence_zone_layout.setStretch(1, 1)
                    body = self.evidence_card.layout()
                    width = max(220, side_w)
                    content = body.heightForWidth(width) if body.hasHeightForWidth() else body.sizeHint().height()
                    natural = max(self.evidence_title.sizeHint().height() + 28, content)
                    if self.evidence_card.maximumHeight() != natural:
                        self.evidence_card.setMaximumHeight(natural)
                else:
                    self._evidence_zone_layout.setStretch(0, 1)
                    self._evidence_zone_layout.setStretch(1, 0)
                    if self.evidence_card.maximumHeight() != 16777215:
                        self.evidence_card.setMaximumHeight(16777215)
                required = chrome_h + max(minimum_top, 200)
                target_min = required if (vp_h > 0 and required > vp_h) else 0
                if self.panel_content.minimumHeight() != target_min:
                    self.panel_content.setMinimumHeight(target_min)
                return

            # Narrow vertical stack (< 760px)
            self._evidence_zone_layout.setStretch(0, 1)
            self._evidence_zone_layout.setStretch(1, 0)
            self.evidence_zone.setMinimumWidth(0)
            self.evidence_zone.setMaximumWidth(16777215)

            if self._evidence_collapsed:
                body = self.evidence_card.layout()
                width = max(200, self.evidence_card.width())
                content = body.heightForWidth(width) if body.hasHeightForWidth() else body.sizeHint().height()
                natural = max(self.evidence_title.sizeHint().height() + 28, content)
                if self.evidence_card.maximumHeight() != natural:
                    self.evidence_card.setMaximumHeight(natural)
                if self.evidence_zone.minimumHeight() != natural:
                    self.evidence_zone.setMinimumHeight(natural)
                required = chrome_h + minimum_top + natural + 6
                target_min = required if (vp_h > 0 and required > vp_h) else 0
                if self.panel_content.minimumHeight() != target_min:
                    self.panel_content.setMinimumHeight(target_min)
                split_h = max(minimum_top + natural, self.split.height(), (target_min or vp_h) - chrome_h)
                target_sizes = [max(minimum_top, split_h - natural), natural]
                if self.split.sizes() != target_sizes:
                    self.split.setSizes(target_sizes)
                return

            # Expanded detail in narrow vertical dock: guarantee >= 180px floor (no 65px slit!)
            body = self.detail.scroll.widget().layout()
            width = max(160, self.detail.scroll.viewport().width())
            content = body.heightForWidth(width) if body.hasHeightForWidth() else body.sizeHint().height()
            natural = max(self._MIN_EXPANDED_EVIDENCE_H, content + self.locate.sizeHint().height() + 22)
            floor_h = self._MIN_EXPANDED_EVIDENCE_H
            if self.evidence_card.maximumHeight() != natural:
                self.evidence_card.setMaximumHeight(natural)
            if self.evidence_zone.minimumHeight() != floor_h:
                self.evidence_zone.setMinimumHeight(floor_h)
            minimum_top = max(140, minimum_top)
            saved_h = max(floor_h, self._evidence_height) if self._evidence_height >= floor_h else natural
            required = chrome_h + minimum_top + floor_h + 6
            target_min = required if (vp_h > 0 and required > vp_h) else 0
            if self.panel_content.minimumHeight() != target_min:
                self.panel_content.setMinimumHeight(target_min)
            split_h = max(minimum_top + floor_h, self.split.height(), (target_min or vp_h) - chrome_h)
            evidence_h = max(floor_h, min(saved_h, max(floor_h, split_h - minimum_top)))
            target_sizes = [max(minimum_top, split_h - evidence_h), evidence_h]
            if self.split.sizes() != target_sizes:
                self.split.setSizes(target_sizes)
        finally:
            self._sizing_evidence = False

    def _toggle_evidence(self):
        self._evidence_collapsed = not self._evidence_collapsed
        self._set_evidence(self.active_indices, self.current_index, self._pair_selected)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if hasattr(self, "footer_layout"):
            self._sync_footer_density()
        if hasattr(self, "reflow"):
            self.reflow.start(0)

    def showEvent(self, event):
        super().showEvent(event)
        self.refresh_theme()
        if hasattr(self, "reflow"):
            self.reflow.start(0)

    def changeEvent(self, event):
        super().changeEvent(event)
        if event.type() in (
            QtCore.QEvent.ApplicationPaletteChange,
            QtCore.QEvent.PaletteChange,
            QtCore.QEvent.StyleChange,
        ):
            if self.theme is not None:
                self.refresh_theme()

    def _sync_footer_density(self):
        threshold = 350 if is_default_language() else 410
        compact = self.width() > 0 and self.width() < threshold
        if compact == self._compact_footer and self.theme is not None:
            return
        self._compact_footer = compact
        self.footer_layout.setSpacing(4 if compact else 6)
        for btn in (self.tools_tool_button, self.stage_tool_button):
            btn.setProperty("compact", compact)
            btn.style().unpolish(btn)
            btn.style().polish(btn)
        if self.theme is not None:
            if compact:
                empty = QtGui.QIcon()
                self.tools_tool_button.setIcon(empty)
                self.stage_tool_button.setIcon(empty)
                self.tools_tool_button.setMinimumWidth(62)
                self.stage_tool_button.setMinimumWidth(62)
                self.save.setIcon(empty)
                self.save.setFixedWidth(62 if is_default_language() else 72)
            else:
                self.tools_tool_button.setIcon(line_icon("tools", self.theme.values["text"], 14))
                self.stage_tool_button.setIcon(line_icon("stage", self.theme.values["text"], 14))
                self.tools_tool_button.setMinimumWidth(82)
                self.stage_tool_button.setMinimumWidth(82)
                self.save.setIcon(line_icon("export", self.theme.values["button_ink"], 14))
                self.save.setMinimumWidth(88)
                self.save.setMaximumWidth(16777215)

    def copy_current_evidence(self):
        text = self.detail.toPlainText()
        if not text:
            return
        QtWidgets.QApplication.clipboard().setText(text)
        QtWidgets.QToolTip.showText(
            self.copy_button.mapToGlobal(QtCore.QPoint(0, -8)),
            tr("已复制完整几何证据到剪贴板"),
            self.copy_button, QtCore.QRect(), 2200,
        )

    def _refresh_display(self):
        interval = 150 if self._overview is not None else 1000
        if self.display_timer.interval() != interval:
            self.display_timer.setInterval(interval)
        if self.result is not None and (self._overview is not None or self.isVisible()):
            cur_state = cmd.get_state()
            if cur_state != self._last_observed_state:
                self._update_dirty()
            cur_view = tuple(cmd.get_view())
            if self._overview is not None or cur_view != self._last_observed_view:
                bridge.refresh_overview_labels(self.result)
                if cur_view != self._last_observed_view:
                    self._last_observed_view = cur_view
                    entry = next((e for e in self._workspaces.values() if e["result"] is self.result), None)
                    if entry is not None and not self._restoring_workspace and not self._suspending_workspace:
                        inventory = self._workspace_visibility.molecular_objects()
                        if inventory == entry.get("inventory") or entry.get("view") is None:
                            entry["view"] = cur_view
        if self._focus_render_error is not None:
            error, self._focus_render_error = self._focus_render_error, None
            self._notice("标注同步提示 · " + error)

    def _on_search_edited(self, _text):
        self._search_from_edit = True
        if self.result is not None:
            self._search_timer.start()

    def _on_search_text_changed(self, _text):
        if self._search_from_edit:
            self._search_from_edit = False
            return
        self._search_timer.stop()
        self._apply_search_now()

    def _apply_search_now(self):
        self._search_timer.stop()
        if self.result is not None:
            if self.tabs.currentWidget() is self.warnings:
                self.tabs.setCurrentWidget(self.summary)
            self.refresh_results()

    def refresh_theme(self):
        background = host_background()
        if self.theme is not None and self.theme.background == background:
            return
        if self.theme is None and self._initial_theme.background == background:
            theme = self.theme = self._initial_theme
        else:
            theme = self.theme = PluginTheme(background)
        self.setPalette(theme.palette(self.palette()))
        for surface in (self.panel_scroll, self.panel_scroll.viewport(), self.panel_content):
            surface.setPalette(theme.palette(surface.palette()))
            surface.setAutoFillBackground(True)
        self.auto_exclude_region.setPalette(theme.palette(self.auto_exclude_region.palette()))
        # Single unified root stylesheet for the entire Inspector shell.
        self.setStyleSheet(
            PANEL_STYLE.substitute(theme.values) + "\n" + _SHELL_EXTRA_QSS.substitute(theme.values)
        )
        for menu in (
            self.options_menu, self.project_menu, self.language_menu, self.scope_menu,
            self.copy_menu, self.tools_menu, self.stage_menu, self.export_menu, self.detailed_export_menu,
        ):
            prepare_menu(menu, theme)
        if self._settings_built:
            self._apply_settings_theme(theme)
        if self.cards._theme is not theme:
            self.cards.set_theme(theme)
        if self._detail_panel is not None:
            self._detail_panel.set_theme(theme)
        if self.summary_detail.theme is not theme:
            self.summary_detail.set_theme(theme)
        self.summary.set_theme(theme)
        self.interaction_map.set_theme(theme)
        self.ligand_diagram.set_theme(theme)
        if self.scene_export_dialog is not None and hasattr(self.scene_export_dialog, "set_theme"):
            self.scene_export_dialog.set_theme(theme)
        if self.diagram_export_dialog is not None:
            self.diagram_export_dialog.set_theme(theme)
        if self.about_dialog is not None:
            self.about_dialog.apply_theme(theme)
        if self.atom_filter_dialog is not None:
            self.atom_filter_dialog.set_theme(theme)
        self._theme_extended_tools()
        self.view_navigation.set_theme(theme)
        self.filter_summary.set_theme(theme)
        if self.result:
            self.source_caption.show_result(self.result, theme)
            self._render_warnings(self.result)
        self.contacts.set_theme(theme)
        self.apply_dock_theme()
        self.project_button.setIcon(line_icon("project", theme.values["muted"], 15))
        self.settings_button.setIcon(line_icon("settings", theme.values["muted"], 15))
        self.more.setIcon(line_icon("more", theme.values["muted"], 16))
        self.filter_button.setIcon(line_icon("filter", theme.values["muted"], 15))
        self.tools_tool_button.setIcon(line_icon("tools", theme.values["text"], 14))
        self.stage_tool_button.setIcon(line_icon("stage", theme.values["text"], 14))
        warn_ink = theme.values["warn"] if self.status_button.property("hasWarnings") else theme.values["muted"]
        self.status_button.setIcon(line_icon("warning", warn_ink, 13))
        self.save.setIcon(line_icon("export", theme.values["button_ink"], 14))
        self._compact_footer = None
        self._sync_footer_density()
        self._update_locate_buttons()

    def apply_dock_theme(self):
        dock = self.parentWidget()
        if isinstance(dock, QtWidgets.QDockWidget):
            dock.installEventFilter(self)
            bar = dock.titleBarWidget()
            if bar is not None:
                bar.setPalette(self.theme.palette(bar.palette()))
                bar.setAutoFillBackground(True)
                bar.setStyleSheet(DOCK_STYLE.substitute(self.theme.values))
                if hasattr(bar, "_sync_icons"):
                    bar._sync_icons()

    def eventFilter(self, watched, event):
        if isinstance(watched, QtWidgets.QDockWidget) and event.type() == QtCore.QEvent.Close:
            if self._busy:
                self.cancel_analysis()
            if self._overview is not None:
                self._return_to_overview()
        return super().eventFilter(watched, event)

    def sizeHint(self):
        if self.isVisible() and self.width() >= 320:
            width = self.width()
        else:
            dock = self.parentWidget()
            keeper = getattr(dock, "_width_keeper", None)
            width = keeper.preferred_width if keeper is not None and keeper.preferred_width >= 320 else 400
        return QtCore.QSize(width, 780)

    def _selector_choice(self, side):
        box = self.selectors[side]
        expr = box.currentText().strip()
        if not expr:
            return None
        idx = box._expression_index(expr)
        if idx >= 0:
            choice = box.itemData(idx)
            if isinstance(choice, dict):
                return choice
        return None

    def _selector_model(self, side):
        choice = self._selector_choice(side)
        if choice is None:
            return None
        models = choice_models(choice)
        return models[0] if len(models) == 1 else None

    def _target_scope_stats(self):
        options = self._last_target_options
        if options is None:
            seen = set()
            options = []
            for box in self.selectors:
                for i in range(box.count()):
                    choice = box.itemData(i)
                    if isinstance(choice, dict):
                        expr = choice.get("expression")
                        if expr not in seen:
                            seen.add(expr)
                            options.append(choice)
        protein_models = {
            model for o in options if o.get("kind") == "protein"
            for model in choice_models(o)
        }
        ligand_models = {
            model for o in options if o.get("kind") == "ligand"
            for model in choice_models(o)
        }
        standalone_ligand_models = ligand_models - protein_models
        return options, protein_models, ligand_models, standalone_ligand_models

    def _sync_target_b_scope(self, *, reset_scope=False):
        box_b = self.selectors[1]
        if self.advanced_targets.isChecked():
            box_b.set_scope_context(None, receptor_expression="", auto_only_preferred=False, reset_scope=reset_scope)
            return
        model_a = self._selector_model(0)
        expr_a = self.selectors[0].currentText().strip()
        if not model_a:
            box_b.set_scope_context(None, receptor_expression="", auto_only_preferred=False, reset_scope=reset_scope)
            return
        options, _prot_models, _lig_models, standalone_lig_models = self._target_scope_stats()
        has_same_ligand = any(
            o.get("kind") == "ligand" and choice_models(o) == (model_a,)
            for o in options
        )
        # Auto-scope to current receptor structure only in co-crystal multi-structure sessions
        # (current receptor has >=1 ligand and no standalone ligand-only files such as docked SDFs).
        auto_only = bool(has_same_ligand and not standalone_lig_models)
        box_b.set_scope_context(
            model_a,
            receptor_expression=expr_a,
            auto_only_preferred=auto_only,
            reset_scope=reset_scope,
        )

    def _target_committed(self, _index=-1, *, side=None):
        """Validate synchronously on popup commit; safely sync Target B on Receptor A change."""
        self.debounce.stop()
        sync_note = None
        if side is None:
            sender = self.sender()
            if sender is self.selectors[0]:
                side = 0
            elif sender is self.selectors[1]:
                side = 1
        if side == 0 and not self.advanced_targets.isChecked():
            prev_model_a = self._committed_receptor_model
            new_model_a = self._selector_model(0)
            if new_model_a:
                cur_b_expr = self.selectors[1].currentText().strip()
                cur_b_model = self._selector_model(1)
                options, _prot_models, _lig_models, standalone_lig_models = self._target_scope_stats()
                same_ligands = [
                    o for o in options
                    if o.get("kind") == "ligand" and choice_models(o) == (new_model_a,)
                ]
                if not cur_b_expr:
                    if len(same_ligands) == 1 and not standalone_lig_models:
                        self.selectors[1].blockSignals(True)
                        try:
                            self.selectors[1].setCurrentText(same_ligands[0]["expression"])
                        finally:
                            self.selectors[1].blockSignals(False)
                        sync_note = "已自动匹配当前结构中的配体，可直接分析。"
                elif prev_model_a and prev_model_a != new_model_a and cur_b_model == prev_model_a:
                    if len(same_ligands) == 1 and not standalone_lig_models:
                        self.selectors[1].blockSignals(True)
                        try:
                            self.selectors[1].setCurrentText(same_ligands[0]["expression"])
                        finally:
                            self.selectors[1].blockSignals(False)
                        sync_note = "已自动切换为当前结构中的配体，可直接分析。"
                    else:
                        self.selectors[1].blockSignals(True)
                        try:
                            self.selectors[1].setCurrentText("")
                        finally:
                            self.selectors[1].blockSignals(False)
                        sync_note = "已清除原结构的目标 B，请为当前受体重新选择目标 B。"
            self._sync_target_b_scope(reset_scope=(new_model_a != prev_model_a))
        else:
            self._sync_target_b_scope()
        self.validate_selections(sync_note=sync_note)

    def schedule_validation(self, *_):
        self.run_button.setEnabled(False)
        self.debounce.start()
        self._update_dirty()

    def _set_target_advanced(self, enabled, refresh=True):
        _set_tr_prop(self.advanced_targets, "text", "收起高级" if enabled else "高级选择", self.advanced_targets.setText)
        self.advanced_target_hint.setVisible(enabled)
        for side, box in enumerate(self.selectors):
            box.set_advanced(enabled)
            ph = (
                "选择范围或输入 PyMOL 选区" if enabled else
                "选择或搜索受体蛋白" if side == 0 else "选择配体／蛋白／残基区域"
            )
            _set_tr_prop(box.lineEdit(), "ph", ph, box.lineEdit().setPlaceholderText)
        if refresh:
            self.refresh_targets()

    def refresh_targets(self, _checked=False, *, validate=True):
        try:
            advanced = self.advanced_targets.isChecked()
            options = target_options(cmd.get_state(), advanced=advanced)
            self._last_target_options = options
            orders = ({"protein": 0, "ligand": 1, "selection": 2, "object": 3, "chain": 4},
                      {"ligand": 0, "protein": 1, "selection": 2, "object": 3, "chain": 4})
            for side, (box, order) in enumerate(zip(self.selectors, orders)):
                box.blockSignals(True)
                try:
                    choices = options if advanced or side == 1 else [option for option in options if option["kind"] == "protein"]
                    box.set_options(sorted(choices, key=lambda option: order.get(option["kind"], 5)))
                finally:
                    box.blockSignals(False)
            self._target_labels.update((option["expression"], option["label"]) for option in options)
            # Auto-select unambiguous 1-receptor + 1-ligand complex on fresh sessions.
            if (self.result is None and not advanced
                    and not self.selectors[0].currentText().strip()
                    and not self.selectors[1].currentText().strip()):
                proteins = [o for o in options if o["kind"] == "protein"]
                ligands = [o for o in options if o["kind"] == "ligand"]
                if len(proteins) == 1 and len(ligands) == 1:
                    for box, choice in zip(self.selectors, (proteins[0], ligands[0])):
                        box.blockSignals(True)
                        box.setCurrentText(choice["expression"])
                        box.blockSignals(False)
            if validate:
                self.validate_selections()
            else:
                self._committed_receptor_model = self._selector_model(0)
                self._sync_target_b_scope()
        except Exception as error:
            self._last_target_options = None
            self._notice("无法读取当前选区 · " + str(error))
            self.run_button.setEnabled(False)

    def _overlap_mode(self):
        return "auto" if self.auto_exclude_region.isChecked() else "strict"

    def validate_selections(self, sync_note=None, *, cached_resolution=None):
        self._committed_receptor_model = self._selector_model(0)
        self._sync_target_b_scope()
        a, b = (box.currentText().strip() for box in self.selectors)
        for box in self.selectors:
            box.setToolTip(box.currentText())
        self.run_button.setEnabled(False)
        _set_tr_prop(self.empty_heading, "text", "先选择受体与配体两侧", self.empty_heading.setText)
        _set_tr_prop(self.empty_caption, "text",
                     "选择受体 A 与目标 B。同链区域可在 PyMOL 中标记后刷新，在 B 中选择该命名选区。",
                     self.empty_caption.setText)
        if not a or not b:
            missing = "受体 A 和配体／第二蛋白 B" if not a and not b else "受体 A" if not a else "配体／第二蛋白 B"
            self.preview.setText("请选择" + missing + "。")
            hint = sync_note or ("待选择：" + missing + "。同链分析：A 选蛋白链，B 选已标记的残基／区域。")
            _set_tr_prop(self.target_selection_hint, "text", hint, self.target_selection_hint.setText)
            self._sync_extended_actions()
            self._sync_settings_apply_button()
            return False
        try:
            state = cmd.get_state()
            if (isinstance(cached_resolution, dict)
                    and cached_resolution.get("requested_selection_a") == a
                    and cached_resolution.get("requested_selection_b") == b
                    and cached_resolution.get("state") == state
                    and cached_resolution.get("mode") == self._overlap_mode()):
                resolution = cached_resolution
            else:
                resolution = bridge.resolve_analysis_targets(a, b, state, mode=self._overlap_mode())
            na, nb, overlap = (resolution[key] for key in ("counts_a", "counts_b", "overlap"))
            if min(na, nb, overlap) < 0:
                raise ValueError("PyMOL 无法解析选区。")
        except Exception as error:
            self.preview.setText("选区表达式无效 · " + str(error))
            _set_tr_prop(self.target_selection_hint, "text",
                         "请检查 A、B 的选区表达式；识别到的目标可直接从下拉框选择。",
                         self.target_selection_hint.setText)
            self._sync_extended_actions()
            self._sync_settings_apply_button()
            return False
        text = "构象 {}   ·   A {} 原子   ·   B {} 原子".format(state, na, nb)
        if overlap:
            text += "   ·   重叠 {} 个原子，请调整选区。".format(overlap)
            _set_tr_prop(self.target_selection_hint, "text", resolution["reason"], self.target_selection_hint.setText)
        elif min(na, nb) == 0:
            text += "   ·   选区为空，请检查目标和构象。"
            _set_tr_prop(self.target_selection_hint, "text",
                         "{} 为空，请重新选择并核对当前构象。".format("受体 A" if na == 0 else "配体／第二蛋白 B"),
                         self.target_selection_hint.setText)
        self.preview.setText(text)
        ok = bool(na and nb and not overlap)
        self.run_button.setEnabled(ok and not self._busy)
        if ok:
            if resolution["active"]:
                _set_tr_prop(self.target_selection_hint, "text",
                             "同链区域已就绪：受体 A 排除 {} 个残基（{} 原子），B 保持原选择。".format(
                                 resolution["excluded_residue_count"], resolution["excluded_atoms"]),
                             self.target_selection_hint.setText)
                self.preview.setText(text + "   ·   A 已排除 {} 残基".format(resolution["excluded_residue_count"]))
            else:
                _set_tr_prop(self.target_selection_hint, "text",
                             sync_note or "受体 A 与配体／第二蛋白 B 均已就绪，可以开始分析。",
                             self.target_selection_hint.setText)
            _set_tr_prop(self.empty_heading, "text", "目标已就绪", self.empty_heading.setText)
            _set_tr_prop(self.empty_caption, "text",
                         "点击上方“分析”，查看当前构象的残基接触与几何证据。",
                         self.empty_caption.setText)
        self._update_dirty()
        self._sync_extended_actions()
        self._sync_settings_apply_button()
        return ok

    def analyze(self):
        if self._busy:
            return
        a, b = (box.currentText().strip() for box in self.selectors)
        if not a or not b:
            self.validate_selections()
            if self.result:
                self.change_targets.setChecked(True)
            return
        self.debounce.stop()
        self._analysis_request = dict(selection_a=a, selection_b=b, settings=self._settings_values(),
                                      state=cmd.get_state(), line_width=self._line_width_val(),
                                      label_mode=self._label_mode_val(),
                                      overlap_mode=self._overlap_mode(),
                                      water_selection=self._water_selection_text().strip() or None)
        self._cancel_requested = False
        self._just_committed = False
        self._notice_message = ""
        self._clear_after_job = False
        self._analysis_started = monotonic()
        self._analysis_message = "分析已结束"
        self._set_busy(True)
        self.progress_label.setText(("旧快照 · " if self._source_stale else "") + "读取结构…")
        self.progress_bar.setValue(0)
        self._update_elapsed()
        self._analysis_start_timer.start(16)

    def _set_busy(self, busy, *, cached_resolution=None):
        self._busy = busy
        self.workspace_selector.setEnabled(not busy)
        self.new_workspace_button.setEnabled(not busy)
        self.clear_workspaces_action.setEnabled(bool(self._workspaces) and not busy)
        self.target_editor.setEnabled(not busy)
        self.advanced.setEnabled(not busy)
        if hasattr(self, "settings_button"):
            self.settings_button.setEnabled(not busy)
        self.change_targets.setEnabled(not busy)
        self._sync_extended_actions()
        self._sync_settings_apply_button()
        self.clean.setEnabled(self.result is not None and not busy)
        _set_tr_prop(self.run_button, "text", "分析中…" if busy else ("重新分析" if self.result is not None else "分析"),
                     self.run_button.setText)
        self.run_button.setEnabled(not busy)
        self.rerun.setEnabled(not busy)
        self.progress_bar.setVisible(busy)
        self.cancel_button.setVisible(busy)
        self.cancel_button.setEnabled(busy)
        _set_tr_prop(self.cancel_button, "text", "取消", self.cancel_button.setText)
        self.elapsed_label.setVisible(busy)
        if busy:
            if self._settings_dialog is not None:
                self._settings_dialog.close()
            self._progress_visible = True
            self.elapsed_timer.start()
        else:
            self.elapsed_timer.stop()
            self.validate_selections(cached_resolution=cached_resolution)
        self._sync_status()
        self._update_locate_buttons()

    def _update_elapsed(self):
        raw = "{:.1f} 秒".format(max(0, monotonic() - self._analysis_started))
        _set_tr_prop(self.elapsed_label, "text", raw, self.elapsed_label.setText)

    def _cancel_on_destroy(self):
        for timer in (self._analysis_start_timer, self._search_timer, self._prefs_save_timer):
            try:
                timer.stop()
            except RuntimeError:
                pass
        self._detach_focus_render()
        self._pocket_stage.disable()
        self._white_stage.disable()
        self._close_extended_tools()
        if self.diagram_export_dialog is not None:
            try:
                self.diagram_export_dialog.close()
            except RuntimeError:
                pass
        origin, self._overview = self._overview, None
        if origin is not None and self.result is not None:
            try:
                bridge.clear_focus(self.result)
                view, state = origin
                with _pause_undo():
                    if cmd.get_state() != state:
                        cmd.set("state", state)
                    cmd.set_view(view, quiet=1)
            except (RuntimeError, ValueError, AttributeError):
                pass
        self._cancel_requested = True
        if self._job is not None:
            self._job.cancel()
        if self._prepared is not None:
            _release_uncommitted(self._prepared)
        for entry in list(self._workspaces.values()):
            try:
                bridge.clear_result(entry["result"])
            except (RuntimeError, ValueError, AttributeError):
                pass
        self._workspaces.clear()
        self._workspace_visibility.restore()

    def cancel_analysis(self):
        if not self._busy:
            return
        self._cancel_requested = True
        self.cancel_button.setEnabled(False)
        _set_tr_prop(self.cancel_button, "text", "取消中…", self.cancel_button.setText)
        self.progress_label.setText(("旧快照 · " if self._source_stale else "") + "正在取消，不会提交部分结果…")
        if self._job is not None:
            self._job.cancel()

    def _prepare_and_start(self):
        if not self._busy:
            return
        if self._cancel_requested:
            self._analysis_message = "已取消分析"
            self._analysis_done()
            return
        self._remember_workspace()
        try:
            prepared = bridge.prepare_analysis(**self._analysis_request)
        except Exception as error:
            self._analysis_message = "分析失败 · " + str(error)
            self._analysis_done()
            return
        self._prepared = prepared
        if self._cancel_requested:
            _release_uncommitted(prepared)
            self._analysis_message = "已取消分析"
            self._analysis_done()
            return
        job = self._job = AnalysisJob(prepared, QtWidgets.QApplication.instance())
        job.progress.connect(self._analysis_progress)
        job.finished.connect(self._analysis_succeeded)
        job.cancelled.connect(self._analysis_cancelled)
        job.failed.connect(self._analysis_failed)
        job.done.connect(self._analysis_done)
        job.done.connect(lambda data=prepared: _release_uncommitted(data))
        job.done.connect(job.deleteLater)
        job.start()

    def _analysis_progress(self, value, stage):
        if self._busy and not self._cancel_requested:
            self.progress_bar.setValue(value)
            self.progress_label.setText(("旧快照 · " if self._source_stale else "") + stage)

    def _analysis_succeeded(self, computed):
        if self._cancel_requested:
            self._analysis_cancelled()
            return
        self.progress_label.setText("复查结构并生成标注…")
        try:
            result = bridge.finalize_analysis(self._prepared, computed)
        except Exception as error:
            self._analysis_message = "未提交结果 · " + str(error)
            self._check_structure(force=True)
            return
        self._prepared["_committed"] = True
        self._commit_result(result)
        self._just_committed = True
        self._analysis_message = "分析完成 · {} 条接触".format(len(result["interactions"]))

    def _analysis_cancelled(self):
        self._analysis_message = "已取消分析，保留原有结果" if self.result is not None else "已取消分析"

    def _analysis_failed(self, message):
        self._analysis_message = "分析失败 · " + message

    def _analysis_done(self):
        self._job = None
        self._prepared = None
        just_committed = self._just_committed
        self._just_committed = False
        cached_res = self.result.get("selection_resolution") if (just_committed and self.result is not None) else None
        self._set_busy(False, cached_resolution=cached_res)
        if not just_committed:
            self._check_structure(force=True)
        self.progress_label.setText(self._analysis_message + " · {:.1f} 秒".format(monotonic() - self._analysis_started))
        self._progress_visible = True
        self._sync_status()
        QtCore.QTimer.singleShot(3500, self._hide_idle_progress)
        if self._clear_all_after_job:
            self._clear_all_after_job = False
            self.clear_all_workspaces()
        elif self._clear_after_job:
            self._clear_after_job = False
            self.clear()

    def _hide_idle_progress(self):
        if not self._busy:
            self._progress_visible = False
            self._sync_status()

    def _commit_result(self, result):
        incoming_view = tuple(cmd.get_view())
        previous = self.result
        previous_identity = workspace_identity(previous) if previous is not None else None
        self._suspend_current_workspace()
        identity = workspace_identity(result)
        for name, entry in list(self._workspaces.items()):
            if workspace_identity(entry["result"]) == identity and entry["result"] is not result:
                bridge.clear_result(entry["result"])
                self._workspaces.pop(name, None)
        entry = dict(result=result, title=workspace_title(result), identity=identity,
                     inventory=self._workspace_visibility.molecular_objects(), view=None,
                     stale=False, reason="", ui=None, focused=False,
                     source_visibility={obj: True for obj in result.get("object_states", {})})
        self._workspaces[result["name"]] = entry
        self._display_result(result)
        self._workspace_visibility.activate(result, entry["source_visibility"])
        if previous_identity != identity and tuple(cmd.get_view()) != incoming_view:
            with _pause_undo():
                cmd.set_view(incoming_view, quiet=1)
        self._remember_workspace()
        self._sync_workspace_selector()

    def _display_result(self, result, scene=True, refresh=True):
        a, b = (result.get("requested_selection_" + side, result["selection_" + side]) for side in ("a", "b"))
        if a in self._target_labels and b in self._target_labels:
            result["target_labels"] = [self._target_labels[a], self._target_labels[b]]
        for box, text in zip(self.selectors, (a, b)):
            box.blockSignals(True)
            box.setCurrentText(text)
            box.blockSignals(False)
        self.auto_exclude_region.blockSignals(True)
        self.auto_exclude_region.setChecked(result.get("overlap_mode", "auto") == "auto")
        self.auto_exclude_region.blockSignals(False)
        self._return_to_overview()
        if scene and cmd.get_state() != result["state"]:
            with _pause_undo():
                cmd.set("state", result["state"])
        self._reset_evidence_filter()
        self.result = result
        self._diagram_submode = None
        self._notice_message = ""
        self._progress_visible = False
        self._source_guard = bridge.result_guard(result)
        self._source_stale = False
        self._stale_reason = ""
        self._show_results(True)
        self.selection_scope = self._selection_indices = None
        self.atom_details.setEnabled(True)
        self.status_button.setEnabled(True)
        self._evidence_collapsed = True
        if self.atom_filter_dialog is not None:
            self.atom_filter_dialog.close()
        self.active_indices = []
        self.current_index = None
        self._pair_selected = False
        self.source_caption.show_result(result, self.theme)
        self.source_row.show()
        self.change_targets.setChecked(False)
        self._edit_targets(False)
        _set_tr_prop(self.run_button, "text", "重新分析", self.run_button.setText)
        self._update_dirty()
        self._search_timer.stop()
        self.residue_search.blockSignals(True)
        self.residue_search.clear()
        self.residue_search.blockSignals(False)
        self.residue_search.setEnabled(True)
        for checkbox in self.filters.values():
            checkbox.blockSignals(True)
            checkbox.setChecked(True)
            checkbox.blockSignals(False)
        self._render_warnings(result)
        clashes = result.get("clashes") or ()
        self._populate_clashes(clashes)
        self._populate_covalent(result.get("covalent_bonds") or ())
        warn_count = len(result["warnings"])
        self.status_button.setText(str(warn_count))
        warn_tip = (
            "查看结构提示（{} 条{}）".format(warn_count, " · 含 {} 对空间冲突".format(len(clashes)) if clashes else "")
            if warn_count else "当前分析没有结构提示"
        )
        _set_tr_prop(self.status_button, "tip", warn_tip, self.status_button.setToolTip)
        self.status_button.setProperty("hasWarnings", bool(warn_count))
        self.status_button.style().unpolish(self.status_button)
        self.status_button.style().polish(self.status_button)
        if self.theme is not None:
            warn_ink = self.theme.values["warn"] if warn_count else self.theme.values["muted"]
            self.status_button.setIcon(line_icon("warning", warn_ink, 13))
        self.tabs.blockSignals(True)
        self.tabs.setCurrentWidget(self.summary)
        self.tabs.blockSignals(False)
        self.view_navigation.set_current("pair")
        self._sync_diagram_mode_bar()
        if refresh:
            self.refresh_results()
        self.save.setEnabled(True)
        self.clean.setEnabled(True)
        self._sync_extended_actions()

    def refresh_results(self):
        self._search_timer.stop()
        if self._refreshing_results:
            return
        self._refreshing_results = True
        try:
            self._rebuild_results()
        finally:
            self._refreshing_results = False
        self._sync_focus_selection()

    def _rebuild_results(self):
        rows = self.result["interactions"]
        selected = self.active_indices[:]
        current = self.current_index
        query = "".join(self.residue_search.text().casefold().split()).replace("：", ":")
        eligible = defaultdict(list)
        for i, row in enumerate(rows):
            if ((self._selection_indices is None or i in self._selection_indices)
                    and self._matches_evidence(row) and (not query or
                    any(_matches_residue(row[key], query) for key in ("a_residue", "b_residue")))):
                eligible[row["type"]].append(i)
        self.visible_indices = [i for kind in KINDS if self.filters[kind].isChecked()
                                for i in eligible[kind]]
        try:
            bridge.set_row_filter(self.result, (i for members in eligible.values() for i in members))
        except Exception as error:
            self._notice("同步三维筛选时遇到问题 · " + str(error))
        contacts = []
        for i in self.visible_indices:
            row = rows[i]
            title, color = KINDS[row["type"]]
            title = ("候选" if row["status"] == "candidate" else "") + title
            a, b = row["a_residue"], row["b_residue"]
            pair = _short_residue(a) + " ↔ " + _short_residue(b)
            tip = lambda r=row, t=title, sa=a, sb=b: _contact_tooltip(r, t, sa, sb)
            contacts.append(((pair, title, "{:.2f}".format(row["distance"])), tip, color, i))
        _fill(self.contacts, contacts, self.theme)
        filtered = bool(query or self.selection_scope or self._evidence_filter
                        or any(not btn.isChecked() for btn in self.filters.values()))
        self.summary.set_rows(self.result, self.visible_indices, expand_single=filtered)
        self.interaction_map.set_rows(
            self.result, self.visible_indices,
            defer=self.tabs.currentWidget() is not self.interaction_map,
        )
        expanded = self.ligand_diagram._expanded_dialog
        self.ligand_diagram.set_rows(
            self.result, self.visible_indices,
            defer=self.tabs.currentWidget() is not self.ligand_diagram
            and not (expanded is not None and expanded.isVisible()),
        )
        if not is_default_language() and not is_live_retranslating():
            diag_token = (id(self.result), get_language())
            if self._last_i18n_diagram_token != diag_token:
                self._last_i18n_diagram_token = diag_token
                retranslate_widget_tree(self.ligand_diagram)
        pair_count = self.summary.topLevelItemCount()
        self.cards.show_result(self.result, self._evidence_filter)
        self._last_counts = (pair_count, len(contacts), len(self.result["summary"]), len(rows), filtered)
        self._sync_tab_header()
        self._update_export(filtered)
        self._update_filter_summary()
        visible = set(self.visible_indices)
        retained = current if current in visible else next((i for i in selected if i in visible), None)
        if retained is not None and self.tabs.currentWidget() is self.summary:
            self.summary.select_source(retained, as_pair=self._pair_selected)
            ids, index, parent = self.summary.current_target()
            self._set_evidence(ids, retained if parent else index, parent)
        elif retained is not None and self.tabs.currentWidget() is self.contacts:
            row = self._contact_source_row(retained)
            if row >= 0:
                self.contacts.blockSignals(True)
                self.contacts.setCurrentCell(row, 0)
                self.contacts.blockSignals(False)
            self._set_evidence([retained], retained)
        elif retained is not None and self.tabs.currentWidget() is self.interaction_map:
            self.interaction_map.select_source(retained, as_pair=self._pair_selected)
            ids = (self._map_pair_indices(retained) if self._pair_selected else
                   [i for i in selected if i in visible])
            self._set_evidence(ids, retained, self._pair_selected)
        elif retained is not None and self.tabs.currentWidget() is self.ligand_diagram:
            self.ligand_diagram.select_source(retained, as_pair=self._pair_selected)
            ids = self._map_pair_indices(retained) if self._pair_selected else [retained]
            self._set_evidence(ids, retained, self._pair_selected)
        else:
            self._set_evidence([])
        if self.active_indices:
            self.reflow.start(0)
        self._schedule_remember_workspace()

    def _sync_tab_header(self):
        if self.result is None:
            return
        pair_count, visible_count, total_pairs, total_rows, filtered = self._last_counts
        if self.tabs.currentWidget() is self.warnings:
            counts = trf("{} 条提示", len(self.result["warnings"]))
        elif filtered:
            counts = trf("{} / {} 对 · {} / {} 条", pair_count, total_pairs, visible_count, total_rows)
        else:
            counts = trf("{} 对 · {} 条", pair_count, visible_count)
        self.result_label.setText(counts)
        self.result_label.setToolTip(trf(
            "当前 {} 对残基、{} 条接触；本次分析共有 {} 对残基、{} 条接触。",
            pair_count, visible_count, total_pairs, total_rows,
        ))

    def _matches_evidence(self, row):
        return self._evidence_filter in (None, (row["type"], row["status"]))

    def evidence_filter_state(self):
        if self._evidence_filter is None:
            return {}
        kind, status = self._evidence_filter
        return {kind: status}

    def _set_temporary_type_visibility(self, kind, visible):
        button = self.filters[kind]
        if button.isChecked() == visible:
            return
        was_blocked = button.blockSignals(True)
        button.setChecked(visible)
        button.blockSignals(was_blocked)
        if self.result is not None:
            self._set_type_visibility(kind, visible)

    def _reset_evidence_filter(self):
        if self._temporarily_enabled_kind is not None:
            self._set_temporary_type_visibility(self._temporarily_enabled_kind, False)
        self._temporarily_enabled_kind = None
        self._evidence_filter = None

    def _choose_evidence_filter(self, kind, status):
        if self.result is None:
            return
        chosen = (kind, status)
        restore = self._evidence_filter == chosen
        self._reset_evidence_filter()
        if not restore:
            self._evidence_filter = chosen
            button = self.filters[kind]
            if not button.isChecked():
                self._temporarily_enabled_kind = kind
                self._set_temporary_type_visibility(kind, True)
            if self.tabs.currentWidget() is self.warnings:
                self.tabs.setCurrentWidget(self.summary)
        self.refresh_results()

    def _show_scope(self, kind):
        if self.result is None:
            return
        scope = self.result.get("applicability", {}).get(kind, {})
        reasons = [item["message"] for item in scope.get("reasons", [])]
        if not reasons:
            return
        label = KINDS[kind][0]
        caption = {"unavailable": "未评估", "limited": "受限"}.get(scope.get("status", "available"), "说明")
        self.tabs.setCurrentWidget(self.warnings)
        self._notice("{} · {}：{}".format(label, caption, "；".join(reasons)))

    def filter(self, kind, visible):
        if self.result is None:
            return
        self._reset_evidence_filter()
        self._set_type_visibility(kind, visible)
        self.refresh_results()

    def show_all_types(self):
        if self.result is None:
            return
        self._reset_evidence_filter()
        for kind, button in self.filters.items():
            button.blockSignals(True)
            button.setChecked(True)
            button.blockSignals(False)
            self._set_type_visibility(kind, True)
        self.refresh_results()

    def _has_filters(self):
        return bool(self.residue_search.text().strip() or self.selection_scope or self._evidence_filter
                    or any(not button.isChecked() for button in self.filters.values()))

    def _update_filter_summary(self):
        if self.result is None:
            self.filter_summary.set_summary("")
            return
        parts, details = [], []
        query = self.residue_search.text().strip()
        if query:
            parts.append(query)
            details.append("残基搜索：" + query)
        if self._evidence_filter:
            kind, status = self._evidence_filter
            evidence = ("候选" if status == "candidate" else "符合判据 · ") + KINDS[kind][0]
            parts.append(evidence)
            details.append("证据：" + evidence)
        if self.selection_scope:
            name = self.selection_scope["name"]
            parts.append("选区 " + name)
            details.append("选区 {}：{} 个残基，构象 {} 的快照".format(
                name, len(self.selection_scope["residues"]), self.selection_scope["state"]))
        enabled = [kind for kind, button in self.filters.items() if button.isChecked()]
        if len(enabled) < len(self.filters):
            full_types = "、".join(KINDS[kind][0] for kind in enabled) or "未选择"
            display_types = full_types if len(enabled) <= 2 else "{}/{}".format(len(enabled), len(self.filters))
            parts.append("类型 " + display_types)
            details.append("启用类型：" + full_types)
        if not parts:
            self.filter_summary.set_summary("")
            return
        prefix = "无匹配接触 · " if not self.visible_indices else "筛选 · "
        detail = "\n".join(details) + "\n重置会清除搜索、类型、证据和选区条件，保留分析参数。"
        if self.selection_scope:
            detail += "\n改变三维选区后，可从“选区”菜单重新读取。"
        self.filter_summary.set_summary(prefix + " · ".join(parts), detail)

    def reset_filters(self):
        if self.result is None:
            return
        self._search_timer.stop()
        self.residue_search.blockSignals(True)
        self.residue_search.clear()
        self.residue_search.blockSignals(False)
        self.selection_scope = self._selection_indices = None
        self.show_all_types()

    def _set_type_visibility(self, kind, visible):
        try:
            bridge.set_visible(self.result, kind, visible)
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, tr("三维标注"), tr(str(error)))

    def _set_evidence(self, indices, current=None, parent=False):
        self._pair_selected = bool(parent and indices)
        self.active_indices = list(indices)
        if self.active_indices and current not in self.active_indices:
            current = min(self.active_indices, key=lambda i: self.result["interactions"][i]["distance"])
        self.current_index = current if self.active_indices else None
        panels = [self.summary_detail]
        if not self._evidence_collapsed or self._detail_panel is not None:
            panels.append(self.detail)
        for panel in panels:
            if self.active_indices:
                panel.show_rows(self.result, self.active_indices, current)
            else:
                panel.clear()
        opened = bool(self.active_indices)
        title = "几何证据"
        if opened:
            row = self.result["interactions"][self.current_index]
            title = ("候选" if row["status"] == "candidate" else "") + KINDS[row["type"]][0] + " · 证据"
            if self._pair_selected and len(self.active_indices) > 1:
                title = "残基对 · {} 条接触".format(len(self.active_indices))
        self.evidence_title.setText(title)
        self.evidence_card.setMaximumHeight(16777215)
        self.locate.setVisible(opened)
        self.collapse_evidence.setVisible(opened)
        _set_tr_prop(self.collapse_evidence, "text", "详情" if self._evidence_collapsed else "收起",
                     self.collapse_evidence.setText)
        collapse_tip = "展开完整几何证据" if self._evidence_collapsed else "返回紧凑证据摘要"
        _set_tr_prop(self.collapse_evidence, "tip", collapse_tip, self.collapse_evidence.setToolTip)
        _set_tr_prop(self.collapse_evidence, "acc", collapse_tip, self.collapse_evidence.setAccessibleName)
        self.copy_button.setVisible(opened)
        self.summary_detail.setVisible(opened and self._evidence_collapsed)
        if self._detail_panel is not None:
            self._detail_panel.setVisible(opened and not self._evidence_collapsed)
        self.evidence_zone.setVisible(opened)
        self.evidence_zone.setMinimumHeight(0)
        self.evidence_zone.setMaximumHeight(16777215)
        if opened:
            self.reflow.start(0)
        self._update_locate_buttons()
        self._schedule_remember_workspace()

    def _contact_row_source(self, row):
        if row < 0 or row >= self.contacts.rowCount():
            return None
        stored = self.contacts.source_index_at(row)
        if stored is not None:
            return int(stored)
        return self.visible_indices[row] if 0 <= row < len(self.visible_indices) else None

    def _contact_source_row(self, source_index):
        row = self.contacts.row_for_source(source_index)
        if row >= 0:
            return row
        return self.visible_indices.index(source_index) if source_index in self.visible_indices else -1

    def _show_contacts_context_menu(self, pos):
        if self.result is None:
            return
        index = self.contacts.indexAt(pos)
        if not index.isValid():
            return
        source_index = self._contact_row_source(index.row())
        if source_index is None:
            return
        self.contacts.blockSignals(True)
        self.contacts.setCurrentCell(index.row(), 0)
        self.contacts.blockSignals(False)
        self._set_evidence([source_index], source_index)
        self._popup_contact_actions(self.contacts.viewport().mapToGlobal(pos), [source_index], source_index, False)

    def _show_tree_context_menu(self, pos):
        if self.result is None:
            return
        item = self.summary.itemAt(pos)
        if item is None:
            return
        self.summary.setCurrentItem(item)
        indices, source, parent = self.summary.current_target()
        if not indices:
            return
        current = indices[0] if source is None else source
        self._set_evidence(indices, current, parent)
        self._popup_contact_actions(self.summary.viewport().mapToGlobal(pos), indices, current, parent)

    def _popup_contact_actions(self, global_pos, indices, current, parent):
        row = self.result["interactions"][current]
        a_short = _short_residue(row["a_residue"])
        b_short = _short_residue(row["b_residue"])
        menu = make_menu(self, self.theme)
        act_locate = menu.addAction(tr("三维定位 / 切换聚焦"))
        act_cite = menu.addAction(tr("复制单行论文引用（Ctrl+Shift+C）"))
        act_copy = menu.addAction(tr("复制完整几何证据"))
        menu.addSeparator()
        act_filter_a = menu.addAction(tr("仅筛选受体残基：" + a_short))
        act_filter_b = menu.addAction(tr("仅筛选配体残基：" + b_short))
        act_clear_search = menu.addAction(tr("清除残基搜索")) if self.residue_search.text().strip() else None
        chosen = menu.exec_(global_pos) if hasattr(menu, "exec_") else menu.exec(global_pos)
        if chosen is None:
            return
        if chosen is act_locate:
            self._locate(toggle=False)
        elif chosen is act_cite:
            self.copy_current_citation()
        elif chosen is act_copy:
            self.copy_current_evidence()
        elif chosen is act_filter_a:
            self.residue_search.setText(a_short)
        elif chosen is act_filter_b:
            self.residue_search.setText(b_short)
        elif act_clear_search is not None and chosen is act_clear_search:
            self.residue_search.clear()

    def _select_contact(self, row, toggle):
        if self.tabs.currentWidget() is self.contacts:
            source_index = self._contact_row_source(row)
            if source_index is not None:
                self._set_evidence([source_index], source_index)
                self._locate(toggle)

    def _select_tree(self, indices, index, parent, toggle):
        if self.tabs.currentWidget() is self.summary and indices:
            self._set_evidence(indices, self.current_index if parent else index, parent)
            self._locate(toggle)

    def _map_pair_indices(self, index):
        row = self.result["interactions"][index]
        pair = (row["a_residue"], row["b_residue"])
        return [i for i in self.visible_indices
                if (self.result["interactions"][i]["a_residue"],
                    self.result["interactions"][i]["b_residue"]) == pair]

    def _select_map(self, indices, index, parent, toggle):
        if self.tabs.currentWidget() is self.interaction_map and indices:
            self._set_evidence(indices, self.current_index if parent else index, parent)
            self._locate(toggle)

    def _select_ligand_diagram(self, indices, index, parent, toggle):
        popup = self.ligand_diagram._expanded_dialog
        if indices and self.tabs.currentWidget() is not self.ligand_diagram and popup is not None and popup.isVisible():
            self.tabs.setCurrentWidget(self.ligand_diagram)
            self.ligand_diagram.select_source(index if index is not None else indices[0], as_pair=parent)
        if self.tabs.currentWidget() is self.ligand_diagram and indices:
            self._set_evidence(indices, index, parent)
            self._locate(toggle)

    def _ligand_overview(self):
        popup = self.ligand_diagram._expanded_dialog
        if self.tabs.currentWidget() is not self.ligand_diagram and popup is not None and popup.isVisible():
            self.tabs.setCurrentWidget(self.ligand_diagram)
            self.ligand_diagram.show_peptide_overview()
        if self.tabs.currentWidget() is self.ligand_diagram:
            self._return_to_overview()
            self._set_evidence([])
            self._remember_workspace_action()

    def _tree_reconciled(self, indices, current, parent):
        if self.tabs.currentWidget() is self.summary:
            self._set_evidence(indices, current, parent)
            if not self._refreshing_results:
                self._sync_focus_selection()

    def _tab_changed(self, _tab):
        current = self.current_index
        page = self.tabs.currentWidget()
        self.view_navigation.set_current({self.summary: "pair", self.contacts: "contact",
                                          self.interaction_map: "diagram", self.ligand_diagram: "diagram",
                                          self.warnings: "warnings"}[page])
        self._sync_diagram_mode_bar()
        if page is self.contacts and current in self.visible_indices:
            row = self._contact_source_row(current)
            if row >= 0:
                self.contacts.blockSignals(True)
                self.contacts.setCurrentCell(row, 0)
                self.contacts.blockSignals(False)
        if page is self.summary:
            if current in self.visible_indices:
                self.summary.select_source(current, as_pair=self._pair_selected)
            indices, source, parent = self.summary.current_target()
            self._set_evidence(indices, current if parent else source, parent)
        elif page is self.contacts:
            source_index = self._contact_row_source(self.contacts.currentRow())
            if source_index is not None:
                self._set_evidence([source_index], source_index)
        elif page in (self.interaction_map, self.ligand_diagram):
            diagram = page
            diagram.ensure_layout()
            if current in self.visible_indices:
                diagram.select_source(current, as_pair=self._pair_selected)
                ids = self._map_pair_indices(current) if self._pair_selected else [current]
                self._set_evidence(ids, current, self._pair_selected)
            else:
                ids, source, parent = diagram.current_target()
                self._set_evidence(ids, source, parent)
        else:
            self._set_evidence([])
        self._sync_clash_visibility()
        self._sync_focus_selection()
        self._sync_tab_header()
        self._schedule_remember_workspace()
        self.reflow.start(0)

    def _populate_covalent(self, bonds):
        self._covalent_index = 0
        if not bonds:
            self.covalent_banner.hide()
            return
        first = bonds[0]
        label = "{}：{}({}) — {}({}) · {:.2f} Å".format(
            first.get("kind", "共价键"),
            _short_residue(first["a_residue"]), first["a_atom"],
            _short_residue(first["b_residue"]), first["b_atom"],
            first["distance"],
        )
        if len(bonds) > 1:
            label += "（共 {} 条 · 点击依次定位）".format(len(bonds))
        else:
            label += " · 点击三维定位"
        _set_tr_prop(self.covalent_banner, "text", label, self.covalent_banner.setText)
        tip = (
            "检测到跨选区直接共价连接（不计入非共价接触统计）：\n"
            + "\n".join(
                "{}：{}({}) — {}({}) · {:.2f} Å".format(
                    b.get("kind", "共价键"), b["a_residue"], b["a_atom"],
                    b["b_residue"], b["b_atom"], b["distance"])
                for b in bonds[:10]
            )
        )
        _set_tr_prop(self.covalent_banner, "tip", tip, self.covalent_banner.setToolTip)
        self.covalent_banner.show()

    def _focus_next_covalent(self):
        if self.result is None or self._source_stale:
            return
        bonds = self.result.get("covalent_bonds") or ()
        if not bonds:
            return
        bond = bonds[self._covalent_index % len(bonds)]
        self._covalent_index = (self._covalent_index + 1) % len(bonds)
        try:
            if bridge.focus_covalent_bond(self.result, bond, lock_camera=self._lock_camera_val()):
                self._notice("已定位{}：{}({}) — {}({}) · {:.2f} Å".format(
                    bond.get("kind", "共价键"),
                    _short_residue(bond["a_residue"]), bond["a_atom"],
                    _short_residue(bond["b_residue"]), bond["b_atom"], bond["distance"]))
        except Exception as error:
            self._notice("无法定位共价键 · " + str(error))

    def _populate_clashes(self, clashes):
        self.clash_table.setRowCount(len(clashes))
        for i, item in enumerate(clashes):
            a_lbl = "{} ({})".format(_short_residue(item["a_residue"]), item["a_atom"])
            b_lbl = "{} ({})".format(_short_residue(item["b_residue"]), item["b_atom"])
            d_lbl = "{:.2f}".format(item["distance"])
            for j, text in enumerate((a_lbl, b_lbl, d_lbl)):
                cell = QtWidgets.QTableWidgetItem(text)
                if j == 2:
                    cell.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                cell.setToolTip(tr("{} ({}) ↔ {} ({}) · {:.3f} Å\n点击在 PyMOL 中三维定位该异常近距对".format(
                    item["a_residue"], item["a_atom"], item["b_residue"], item["b_atom"], item["distance"])))
                self.clash_table.setItem(i, j, cell)
        _set_tr_prop(self.clash_title, "text",
                     "空间冲突 / 异常近距（{} 对 < 1.5 Å · 点击在三维中定位）".format(len(clashes)),
                     self.clash_title.setText)
        row_h = self.clash_table.verticalHeader().defaultSectionSize()
        hdr_h = max(26, self.clash_table.horizontalHeader().sizeHint().height() + 4)
        self.clash_table.setFixedHeight(min(136, max(54, hdr_h + max(1, len(clashes)) * row_h + 6)))
        self._sync_clash_visibility()

    def _render_warnings(self, result):
        v = self.theme.values if self.theme is not None else {
            "text": "#e6e8ec", "muted": "#9aa4b2", "base": "#2b2e33", "surface": "#32363c",
            "divider": "#444850", "warn": "#f3c16e", "ok": "#5eead4", "accent": "#5eb8ff",
        }
        items = list(result.get("warnings") or ())
        clashes = list(result.get("clashes") or ())
        cov = list(result.get("covalent_bonds") or ())
        blocks = []
        summary_bits = [tr("提示 {} 条".format(len(items)))]
        if clashes:
            summary_bits.append(tr("空间冲突 {} 对".format(len(clashes))))
        if cov:
            summary_bits.append(tr("共价/二硫键 {} 条".format(len(cov))))
        blocks.append(
            '<div style="margin-bottom:10px; padding-bottom:8px; border-bottom:1px solid {divider};">'
            '<div style="font-size:13px; font-weight:600; color:{text};">{hdr}</div>'
            '<div style="font-size:12px; color:{muted}; margin-top:2px;">{bits}</div>'
            '</div>'.format(hdr=escape(tr("结构诊断与分析适用性")), bits=escape(" · ".join(summary_bits)), **v)
        )
        if not items:
            blocks.append(
                '<div style="padding:10px 12px; background:{base}; border:1px solid {divider};'
                ' border-left:3px solid {ok}; border-radius:6px; color:{text}; font-size:12px;">'
                '{ok_msg}</div>'.format(
                    ok_msg=escape(tr("✓ 当前体系结构完整，未发现需要人工复核的异常结构提示。")), **v
                )
            )
        else:
            warn_keys = ("氢", "冲突", "未检测", "排除", "缺", "异常", "警告", "占有率")
            for idx, text in enumerate(items, 1):
                is_warn = any(k in text for k in warn_keys)
                stripe = v["warn"] if is_warn else v["accent"]
                tag = tr("注意" if is_warn else "说明")
                blocks.append(
                    '<table width="100%" cellspacing="0" cellpadding="0" style="margin-bottom:8px;'
                    ' background:{base}; border:1px solid {divider}; border-radius:6px;">'
                    '<tr>'
                    '<td width="3" style="background:{stripe};"></td>'
                    '<td style="padding:8px 10px;">'
                    '<div style="font-size:11px; font-weight:600; color:{stripe}; margin-bottom:3px;">'
                    '{num:02d} · {tag}</div>'
                    '<div style="font-size:12px; line-height:1.5; color:{text};">{body}</div>'
                    '</td></tr></table>'.format(
                        num=idx, tag=escape(tag), stripe=stripe,
                        body=escape(tr(text)).replace("\n", "<br>"), **v
                    )
                )
        html = "".join(blocks)
        self.warnings.browser.setProperty("_ii_src_html", html)
        self.warnings.browser.setProperty("_ii_last_html", html)
        self.warnings.setHtml(html)

    def _sync_clash_visibility(self):
        clashes = (self.result or {}).get("clashes") or ()
        self.clash_panel.setVisible(bool(clashes))

    def _focus_clash_row(self, row, _col=0):
        if self.result is None or self._source_stale:
            return
        clashes = self.result.get("clashes") or ()
        if not (0 <= row < len(clashes)):
            return
        clash = clashes[row]
        try:
            if bridge.focus_clash(self.result, clash, lock_camera=self._lock_camera_val()):
                self._notice("已定位冲突对：{} ({}) ↔ {} ({}) · {:.2f} Å".format(
                    _short_residue(clash["a_residue"]), clash["a_atom"],
                    _short_residue(clash["b_residue"]), clash["b_atom"], clash["distance"]))
        except Exception as error:
            self._notice("无法定位冲突对 · " + str(error))

    def _focus_search_box(self):
        if self.residue_search.isEnabled():
            self.residue_search.setFocus()
            self.residue_search.selectAll()

    def _escape_focus(self):
        if self.result is not None and self._overview is not None:
            self._return_to_overview()

    def copy_current_citation(self):
        """Copy a concise publication-ready single-line description of the selected contact."""
        if self.result is None or self.current_index is None:
            return ""
        rows = self.result.get("interactions") or ()
        if not (0 <= self.current_index < len(rows)):
            return ""
        citation = format_contact_citation(self.result, rows[self.current_index])
        QtWidgets.QApplication.clipboard().setText(citation)
        self._notice("已复制接触描述：" + citation)
        return citation

    def _sync_stage_button(self):
        active = self._pocket_stage.active or self._white_stage.active
        _set_tr_prop(self.stage_tool_button, "text", "舞台 ●" if active else "舞台", self.stage_tool_button.setText)

    def _on_pocket_transparency_changed(self, percent):
        pct = int(percent)
        self.pocket_transparency_value.setText("{}%".format(pct))
        self._pocket_stage.set_transparency(pct / 100.0)
        self._settings.pocket_transparency = pct
        self._schedule_save_preferences()

    def toggle_pocket_surface(self, checked):
        if checked:
            if self.result is None:
                self.pocket_surface_action.blockSignals(True)
                self.pocket_surface_action.setChecked(False)
                self.pocket_surface_action.blockSignals(False)
                return
            try:
                guard = bridge.result_guard(self.result)
                transparency = self.pocket_transparency_slider.value() / 100.0
                name, count = self._pocket_stage.enable(self.result, guard=guard, transparency=transparency)
                self._notice("已生成结合口袋表面（{} 个受体残基副本 {}，透明度 {}%）；关闭即自动清除。".format(
                    count, name, int(round(transparency * 100))))
            except Exception as error:
                self.pocket_surface_action.blockSignals(True)
                self.pocket_surface_action.setChecked(False)
                self.pocket_surface_action.blockSignals(False)
                self._notice("无法生成口袋表面 · " + str(error))
        else:
            self._pocket_stage.disable()
            self._notice("已清除结合口袋表面副本。")
        self._sync_stage_button()

    def toggle_white_stage(self, checked):
        try:
            if checked:
                self._white_stage.enable()
                self._notice("已切换白底汇报舞台（无雾柔和光影）；再次点击即恢复原场景。")
            else:
                self._white_stage.disable()
                self._notice("已恢复原始 PyMOL 背景与光影设置。")
        except Exception as error:
            self.white_stage_action.blockSignals(True)
            self.white_stage_action.setChecked(self._white_stage.active)
            self.white_stage_action.blockSignals(False)
            self._notice("舞台切换失败 · " + str(error))
        self._sync_stage_button()

    def reset_stage_effects(self):
        for act in (self.pocket_surface_action, self.white_stage_action):
            act.blockSignals(True)
            act.setChecked(False)
            act.blockSignals(False)
        self._pocket_stage.disable()
        self._white_stage.disable()
        self._sync_stage_button()
        self._notice("已还原全部三维舞台效果。")

    def clear(self):
        if self._busy:
            self._clear_after_job = True
            self.cancel_analysis()
            return
        if self.result is None:
            return
        try:
            self._return_to_overview()
            bridge.clear_result(self.result)
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, tr("无法清除标注"), tr(str(error)))
            return
        for name, entry in list(self._workspaces.items()):
            if entry["result"] is self.result:
                self._workspaces.pop(name, None)
        if not self._workspaces:
            self._workspace_visibility.restore()
        else:
            self._workspace_visibility.draft()
        self._reset_result_ui()
        self._sync_workspace_selector()

    def _reset_result_ui(self, *, validate=True):
        self._diagram_export_pending = None
        self._diagram_submode = None
        self.result = None
        self._source_guard = None
        self._last_observed_view = None
        self._last_observed_state = None
        self._last_counts = (0, 0, 0, 0, False)
        self._workspace_timer.stop()
        self._search_timer.stop()
        self._source_stale = False
        self._stale_reason = ""
        self._notice_message = ""
        self._progress_visible = False
        self._dirty_changed = False
        self.filter_summary.set_summary("")
        self._show_results(False)
        self.selection_scope = self._selection_indices = None
        self.atom_details.setEnabled(False)
        self.status_button.setEnabled(False)
        self.status_button.setText("0")
        self.status_button.setProperty("hasWarnings", False)
        self.status_button.style().unpolish(self.status_button)
        self.status_button.style().polish(self.status_button)
        if self.theme is not None:
            self.status_button.setIcon(line_icon("warning", self.theme.values["muted"], 13))
        self.context_meta_label.setText("")
        if self.atom_filter_dialog is not None:
            self.atom_filter_dialog.close()
        self._reset_evidence_filter()
        self.visible_indices = []
        _fill(self.contacts, [])
        self.summary.set_rows(None, [])
        self.interaction_map.set_rows(None, [])
        self.ligand_diagram.set_rows(None, [])
        self.warnings.clear()
        self.clash_table.setRowCount(0)
        self.clash_panel.hide()
        self.covalent_banner.hide()
        self._pocket_stage.disable()
        if hasattr(self, "pocket_surface_action"):
            self.pocket_surface_action.blockSignals(True)
            self.pocket_surface_action.setChecked(False)
            self.pocket_surface_action.blockSignals(False)
            self._sync_stage_button()
        self.residue_search.blockSignals(True)
        self.residue_search.clear()
        self.residue_search.blockSignals(False)
        self.residue_search.setEnabled(False)
        self.cards.show_result(None)
        self._set_evidence([])
        self.source_row.hide()
        self.change_targets.setChecked(False)
        self._edit_targets(True, validate=validate)
        _set_tr_prop(self.run_button, "text", "分析", self.run_button.setText)
        self._sync_status()
        self.result_label.clear()
        self.view_navigation.set_current("pair")
        self.tabs.setCurrentWidget(self.summary)
        self._sync_diagram_mode_bar()
        self.clean.setEnabled(False)
        self._export_menu_state = None
        _set_tr_prop(self.save, "text", "导出", self.save.setText)
        self.save.setEnabled(False)
        self._sync_extended_actions()


def show_dialog():
    from .dock import present_panel
    global _window
    _window = present_panel(Inspector)
    return _window
