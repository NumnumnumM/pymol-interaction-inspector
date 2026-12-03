"""Compact Qt inspector for PyMOL's molecular viewport."""

from collections import defaultdict
from html import escape
from pathlib import Path
import re
from time import monotonic
import weakref

from pymol import cmd
from pymol.Qt import QtCore, QtGui, QtWidgets

from . import bridge
from .engine import DEFAULTS
from .compact_cards import CompactCards
from .evidence import EvidencePanel, EvidenceSummary
from .pair_tree import PairTree
from .interaction_map import InteractionMap
from .ligand_diagram import LigandDiagram
from .analysis_job import AnalysisJob
from .navigation import FilterSummary, ViewNavigation
from .structure_guard import check_signature
from .selection_filter import read_selection, matching_indices
from .targets import TargetSelectionComboBox, target_options
from .diagnostics import AtomFilterDialog
from .fluent import install_fluent
from .controls import ActionButton, TargetComboBox, install_control_style, line_icon
from .report import export_result, filtered_result
from .export_names import suggested_export_stem
from .workspace_ui import WorkspaceMixin
from .workspaces import SourceVisibility, workspace_identity, workspace_title
from .theme import DOCK_STYLE, PANEL_STYLE, PluginTheme, host_background
from .about import AboutDialog
from .project_ui import ProjectMixin
from .advanced_tools import AnalysisToolsMixin


KINDS = {
    "hbond": ("氢键", "#4CC9DC"),
    "hydrophobic": ("疏水接触", "#EAA94C"),
    "salt_bridge": ("盐桥", "#C18AD9"),
    "pi_stacking": ("π–π 堆积", "#5889D8"),
    "cation_pi": ("阳离子–π", "#C45D78"),
    "water_bridge": ("水桥", "#329F85"),
}
_window = None


def _release_uncommitted(prepared):
    bridge.discard_analysis(prepared)


def _table(columns):
    table = QtWidgets.QTableWidget(0, len(columns))
    table.setHorizontalHeaderLabels(columns)
    table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
    table.setShowGrid(False)
    table.setWordWrap(False)
    table.setAlternatingRowColors(True)
    table.verticalHeader().setMinimumSectionSize(21)
    table.verticalHeader().setDefaultSectionSize(24)
    table.verticalHeader().hide()
    table.horizontalHeader().setStretchLastSection(False)
    table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
    for i in range(1, len(columns)):
        table.horizontalHeader().setSectionResizeMode(i, QtWidgets.QHeaderView.ResizeToContents)
    table.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
    table.setMinimumHeight(65)
    return table


def _fill(table, rows, theme=None):
    table.blockSignals(True)
    table.setUpdatesEnabled(False)
    try:
        table.clearContents()
        table.setRowCount(len(rows))
        table.setCurrentCell(-1, -1)
        for i, (cells, tooltip, color) in enumerate(rows):
            for j, value in enumerate(cells):
                item = QtWidgets.QTableWidgetItem(str(value))
                item.setToolTip(tooltip)
                if j == 1 and color:
                    item.setData(QtCore.Qt.UserRole, color)
                    item.setForeground(QtGui.QColor(theme.category(color)))
                if j == len(cells) - 1:
                    item.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                table.setItem(i, j, item)
    finally:
        table.setUpdatesEnabled(True)
        table.blockSignals(False)


def _short_residue(value):
    _model, _segi, chain, residue = value.rsplit("/", 3)
    return (chain + ":" if chain != "-" else "") + residue.replace(" ", "")


def _matches_residue(value, query):
    """Match a chain, residue name, residue number (including insertion code), or combination."""
    _model, _segi, chain, residue = value.casefold().rsplit("/", 3)
    resn, _, resi = residue.rpartition(" ")
    prefix, separator, term = query.partition(":")
    if separator:
        if prefix != chain:
            return False
        if not term:
            return True
    else:
        term = prefix
        if term == chain:
            return True
    return term in (resn, resi, resn + resi)


_TOKEN = r'(?:"([^"\\]*)"|([\w.-]+))'
_MODEL_CHAIN = re.compile(r'(?:model\s+)?' + _TOKEN + r'\s+and\s+chain\s+' + _TOKEN, re.I)


class _ResultCaption(QtWidgets.QLabel):
    """Keep the saved result identifiable, including arbitrary PyMOL expressions."""
    def __init__(self):
        super().__init__()
        self.parts = []
        self.setTextFormat(QtCore.Qt.RichText)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.setMinimumHeight(28)

    def show_result(self, result, theme):
        a, b = (result.get("requested_selection_"+side, result["selection_"+side]) for side in ("a", "b"))
        parsed = [_MODEL_CHAIN.fullmatch(expr) for expr in (a, b)]
        self.parts = []
        labels = result.get("target_labels")
        if labels:
            a, b = labels
            prefix_a, separator_a, short_a = a.partition(" / ")
            prefix_b, separator_b, short_b = b.partition(" / ")
            if separator_a and separator_b and prefix_a == prefix_b:
                self.parts.append((prefix_a, "text"))
                a, b = short_a, short_b
        elif all(parsed):
            targets = [(m[1] or m[2], m[3] if m[3] is not None else m[4]) for m in parsed]
            if targets[0][0] == targets[1][0]:
                self.parts.append((targets[0][0], "text"))
                a, b = [chain + " 链" if chain else "空链" for _, chain in targets]
            else:
                a, b = [obj + "/" + (chain or "空链") for obj, chain in targets]
        self.parts.extend([(a, "side_a"), ("↔", "muted"), (b, "side_b")])
        resolution = result.get("selection_resolution", {})
        if resolution.get("active"):
            self.parts.append(("· A 排除 {} 残基".format(resolution["excluded_residue_count"]), "muted"))
        self.parts.append(("·  构象 {}".format(result["state"]), "muted"))
        self.colors = theme.values
        full = "A · {}\nB · {}\n构象 {}".format(result["selection_a"], result["selection_b"], result["state"])
        if resolution.get("active"):
            full += "\n" + resolution["reason"]
        self.setToolTip(full)
        self.setAccessibleName(full.replace("\n", "  "))
        self._fit()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit()

    def _fit(self):
        if not self.parts:
            return
        metrics = self.fontMetrics()
        words = [word for word, _ in self.parts]
        title_font = QtGui.QFont(self.font())
        title_font.setPixelSize(14)
        title_font.setWeight(QtGui.QFont.DemiBold)
        fonts = [QtGui.QFontMetrics(title_font) if role == "text" else metrics for _, role in self.parts]
        budget = self.width() - metrics.horizontalAdvance(" ") * (len(words) - 1) - 2
        widths = [font.horizontalAdvance(word) + 1 for font, word in zip(fonts, words)]
        if sum(widths) > budget:
            words = [w[:-2] if w.endswith(" 链") else w for w in words]
            words[-1] = words[-1].replace("·  ", "")
            widths = [font.horizontalAdvance(word) + 1 for font, word in zip(fonts, words)]
        # Reserve the state, and divide the remaining width among long expressions.
        remaining = max(0, budget - widths[-1])
        ordered = sorted(range(len(words) - 1), key=widths.__getitem__)
        for n, index in enumerate(ordered):
            widths[index] = min(widths[index], max(0, remaining // (len(ordered) - n)))
            remaining -= widths[index]
        chunks = []
        for word, (_, role), width, font in zip(words, self.parts, widths, fonts):
            text = escape(font.elidedText(word, QtCore.Qt.ElideMiddle, width))
            style = ";font-size:14px;font-weight:600" if role == "text" else ""
            color = self.colors["muted"] if role in ("side_a", "side_b") else self.colors[role]
            chunks.append('<span style="color:{}{}">{}</span>'.format(color, style, text))
        self.setText("&nbsp;".join(chunks))


class _StatusLabel(QtWidgets.QLabel):
    """Keep the status slot stable while retaining the complete message."""

    def __init__(self, text=""):
        super().__init__(text)
        self.setObjectName("iiMuted")
        self.setTextFormat(QtCore.Qt.PlainText)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.setMinimumWidth(0)

    def setText(self, text):
        super().setText(text)
        self.setToolTip(text)
        self.setAccessibleDescription(text)

    def minimumSizeHint(self):
        return QtCore.QSize(0, self.fontMetrics().height())

    def paintEvent(self, event):
        painter = QtGui.QPainter(self)
        painter.setFont(self.font())
        painter.setPen(self.palette().color(self.foregroundRole()))
        text = self.fontMetrics().elidedText(self.text(), QtCore.Qt.ElideRight, max(0, self.width()))
        painter.drawText(self.rect(), QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter, text)


class _RowNavigation(QtCore.QObject):
    """Handle a physical click once, even if it also changes the current row."""
    def __init__(self, view, choose):
        super().__init__(view)
        self.view = view
        self.viewport = view.viewport()
        self.choose = choose
        self.pressed = None
        self.viewport.installEventFilter(self)
        view.installEventFilter(self)
        view.selectionModel().currentRowChanged.connect(self._changed)

    def _changed(self, current, previous):
        if current.isValid() and self.pressed is None and not self.view.signalsBlocked():
            self.choose(current.row(), False)

    def eventFilter(self, obj, event):
        kind = event.type()
        if obj is self.viewport:
            if kind in (QtCore.QEvent.MouseButtonPress, QtCore.QEvent.MouseButtonDblClick):
                if event.button() == QtCore.Qt.LeftButton:
                    self.pressed = self.view.indexAt(event.pos()).row()
            elif kind == QtCore.QEvent.MouseButtonRelease and event.button() == QtCore.Qt.LeftButton:
                row = self.pressed
                self.pressed = None
                if row is not None and row >= 0 and row == self.view.indexAt(event.pos()).row():
                    self.choose(row, True)
            elif kind in (QtCore.QEvent.Hide, QtCore.QEvent.UngrabMouse):
                self.pressed = None
        elif kind == QtCore.QEvent.KeyPress and event.key() in (
                QtCore.Qt.Key_Space, QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter):
            index = self.view.currentIndex()
            if index.isValid() and not event.isAutoRepeat():
                self.choose(index.row(), True)
            return True
        return False


def _quoted(text):
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def _readings(row):
    """Label each measurement according to its endpoints and its vertex."""
    kind = row["type"]
    geometry = row.get("geometry", {})
    distance = "{:.2f}".format(row["distance"])
    if kind == "pi_stacking":
        subtype = {"parallel": "平行", "t_shaped": "T 形"}[row["subtype"]]
        return "环心 " + distance, "{} · 环面夹角 {:.1f}°".format(subtype, geometry["ring_angle_deg"])
    if kind == "cation_pi":
        return "中心 " + distance, "阳离子在 {} · 偏移 {:.2f} Å".format(
            row["cation_side"], geometry["offset_A"])
    if kind == "water_bridge":
        return "端点 " + distance, "A–Ow–B {:.1f}°".format(geometry["water_angle"])
    if kind == "hbond":
        angle = "未测" if row["angle"] is None else '{:.1f}°'.format(row["angle"])
        side = row["donor_side"] or "未定"
        return "D···A " + distance, "供体 {} · D–H···A {}".format(side, angle)
    if kind == "salt_bridge":
        return "中心 " + distance, "异号电荷基团"
    return "最近 " + distance, "{} 对疏水原子".format(len(row["atom_pairs"]))



class Inspector(AnalysisToolsMixin, ProjectMixin, WorkspaceMixin, QtWidgets.QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiPanel")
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
        self._evidence_height = QtCore.QSettings("PyMOL", "Interaction Inspector").value(
            "evidenceHeight", 0, type=int)
        self._overview = None
        self._focus_render_hook = None
        self._focus_render_busy = False
        self._focus_render_error = None
        self._focused_key = None
        self._focused_index = None
        self._focused_indices = ()
        self._refreshing_results = False
        self.review_dialog = None
        self.atom_filter_dialog = None
        self.batch_dialog = None
        self.scene_export_dialog = None
        self.diagram_export_dialog = None
        self._diagram_export_pending = None
        self.about_dialog = None
        self.selection_scope = None
        self._selection_indices = None
        self._target_labels = {}
        self._evidence_collapsed = True
        self._progress_visible = False
        self._dirty_changed = False
        self._notice_message = ""
        self._busy = False
        self._job = None
        self._prepared = None
        self._cancel_requested = False
        self._clear_after_job = False
        self._clear_all_after_job = False
        self._source_guard = None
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
        # A slot bound to the object being destroyed can be disconnected by
        # Qt before destroyed is emitted. This weak callback restores the
        # viewport even when a plugin host deletes the panel directly.
        self._destroy_cleanup = cleanup_destroyed
        self.destroyed.connect(cleanup_destroyed)
        QtWidgets.QApplication.instance().aboutToQuit.connect(self._cancel_on_destroy)
        self.debounce = QtCore.QTimer(self)
        self.debounce.setSingleShot(True)
        self.debounce.setInterval(300)
        self.debounce.timeout.connect(self.validate_selections)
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
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(8)
        self.title_actions = QtWidgets.QWidget()
        actions = QtWidgets.QHBoxLayout(self.title_actions)
        actions.setContentsMargins(0, 0, 0, 0)
        actions.setSpacing(4)
        self.advanced = QtWidgets.QAction("分析与显示设置…", self)
        self.advanced.setToolTip("分析判据、线半径和总览标签")
        self.more = QtWidgets.QPushButton("···")
        self.more.setProperty("hideMenuIndicator", True)
        self.more.setAccessibleName("更多操作")
        self.more.setFixedWidth(29)
        options = self.options_menu = QtWidgets.QMenu(self.more)
        self.change_targets = options.addAction("更改分析目标…")
        self.change_targets.setCheckable(True)
        self.change_targets.toggled.connect(self._edit_targets)
        options.addAction(self.advanced)
        self.batch_action = options.addAction("批量分析与配体对比…", self.open_batch_comparison)
        self._setup_extended_actions(options)
        self.atom_details = options.addAction("A/B 原子过滤明细…", self.show_atom_details)
        self.atom_details.setEnabled(False)
        self.enlarge = options.addAction("放大审阅当前接触…", self.open_review)
        self.enlarge.setEnabled(False)
        options.addSeparator()
        self.clean = QtWidgets.QAction("清除本次", self)
        self.clean.triggered.connect(self.clear)
        self.more.setMenu(options)
        actions.addWidget(self.more)
        self.local_title = QtWidgets.QWidget()
        local = QtWidgets.QHBoxLayout(self.local_title)
        local.setContentsMargins(0, 0, 0, 0)
        local.addWidget(QtWidgets.QLabel("相互作用分析"), 1)
        local.addWidget(self.title_actions)
        layout.addWidget(self.local_title)

        self.context_area = QtWidgets.QWidget()
        context = QtWidgets.QVBoxLayout(self.context_area)
        context.setContentsMargins(0, 0, 0, 0)
        context.setSpacing(4)
        layout.addWidget(self.context_area)
        workspace_row = QtWidgets.QHBoxLayout()
        workspace_row.setSpacing(8)
        workspace_row.addWidget(QtWidgets.QLabel("体系"))
        self.workspace_selector = TargetComboBox()
        self.workspace_selector.setObjectName("iiWorkspaceSelector")
        self.workspace_selector.setMinimumContentsLength(6)
        self.workspace_selector.setMinimumHeight(34)
        self.workspace_selector.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.workspace_selector.setAccessibleName("切换已分析体系")
        self.workspace_selector.setToolTip("保留各体系的结果、筛选和三维视角；切回时核对结构来源。")
        self.workspace_selector.addItem("新体系 · 选择分析目标", None)
        self.workspace_selector.currentIndexChanged[int].connect(self._workspace_selected)
        workspace_row.addWidget(self.workspace_selector, 1)
        self.new_workspace_button = QtWidgets.QPushButton("新体系")
        self.new_workspace_button.setObjectName("iiTextAction")
        self.new_workspace_button.setToolTip("保留当前记录，为另一个复合物选择分析目标")
        self.new_workspace_button.clicked.connect(self.new_workspace)
        workspace_row.addWidget(self.new_workspace_button)
        context.addLayout(workspace_row)
        self.source_row = QtWidgets.QWidget()
        source = QtWidgets.QHBoxLayout(self.source_row)
        source.setContentsMargins(0, 0, 0, 0)
        source.setSpacing(8)
        self.source_caption = _ResultCaption()
        self.source_caption.setMinimumHeight(24)
        source.addWidget(self.source_caption, 1)
        self.source_status = QtWidgets.QLabel()
        self.source_status.setObjectName("iiMuted")
        source.addWidget(self.source_status)
        self.source_status.hide()
        self.edit_targets_button = QtWidgets.QPushButton("更改目标")
        self.edit_targets_button.setObjectName("iiContextAction")
        self.edit_targets_button.setFixedHeight(22)
        self.edit_targets_button.clicked.connect(lambda: self.change_targets.setChecked(not self.change_targets.isChecked()))
        source.addWidget(self.edit_targets_button)
        context.addWidget(self.source_row)
        self.source_row.hide()
        self.target_editor = QtWidgets.QWidget()
        editor = QtWidgets.QVBoxLayout(self.target_editor)
        editor.setContentsMargins(0, 0, 0, 0)
        editor.setSpacing(4)
        header = QtWidgets.QHBoxLayout()
        header.setSpacing(8)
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
            box.setMinimumHeight(34)
            box.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
            box.setMinimumContentsLength(6)
            box.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
            box.setInsertPolicy(QtWidgets.QComboBox.NoInsert)
            box.setAccessibleName("受体 / 目标 A" if i == 0 else "配体、第二蛋白或同链区域 / 目标 B")
            box.lineEdit().setPlaceholderText("选择或搜索受体蛋白" if i == 0 else "选择配体／蛋白／残基区域")
            box.setToolTip("可搜索对象、链、配体名或残基号；需要更大范围或表达式时打开“高级选择”。")
            box.editTextChanged.connect(self.schedule_validation)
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
        self.run_button.setMinimumWidth(64)
        self.run_button.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Fixed)
        self.run_button.setMinimumHeight(32)
        self.run_button.clicked.connect(self.analyze)
        targets.setColumnStretch(1, 1)
        editor.addLayout(targets)
        self.auto_exclude_region = QtWidgets.QCheckBox("同链区域自动从受体排除")
        self.auto_exclude_region.setChecked(True)
        self.auto_exclude_region.setToolTip(
            "当 B 是 A 同一条链内的一部分时，从 A 排除 B 涉及的完整残基；B 保持原选择。"
            "相同目标、跨链或部分交叠不会自动处理。")
        self.auto_exclude_region.toggled.connect(self.schedule_validation)
        editor.addWidget(self.auto_exclude_region)
        context.addWidget(self.target_editor)
        self.status_area = QtWidgets.QStackedWidget()
        self.status_area.setObjectName("iiStatusArea")
        self.status_area.setFixedHeight(32)
        self.normal_status = QtWidgets.QWidget()
        normal = QtWidgets.QHBoxLayout(self.normal_status)
        normal.setContentsMargins(0, 0, 0, 0)
        normal.setSpacing(8)
        self.preview = _StatusLabel()
        normal.addWidget(self.preview, 1)
        normal.addWidget(self.run_button)
        self.status_settings = QtWidgets.QPushButton("判定参数")
        self.status_settings.setObjectName("iiTextAction")
        self.status_settings.setFixedHeight(20)
        self.status_settings.clicked.connect(self.advanced.trigger)
        normal.addWidget(self.status_settings)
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
        self.rerun.setFixedHeight(20)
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
        self.cancel_button.setFixedHeight(20)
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
        self.scope_dialog = None
        self.cards = CompactCards(KINDS, self.filter, self._choose_evidence_filter, self._show_scope,
                                  parent=self, on_all=self.show_all_types, popup_only=True)
        self.filters = self.cards.filters
        self.evidence_buttons = self.cards.evidence_buttons
        self.scope_buttons = self.cards.scope_buttons
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setObjectName("iiResultPages")
        self.contacts = _table(("A ↔ B", "类型", "距离 / Å"))
        self.summary = PairTree()
        self.warnings = QtWidgets.QPlainTextEdit()
        self.warnings.setObjectName("iiWarnings")
        self.warnings.setReadOnly(True)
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
        self.views_menu = options.addMenu("结果视图")
        self.view_actions = {}
        self.view_group = QtWidgets.QActionGroup(self)
        for page, title in ((self.summary, "残基对"), (self.contacts, "接触列表"),
                            (self.ligand_diagram, "配体结构图"),
                            (self.interaction_map, "残基关系图"), (self.warnings, "结构提示")):
            action = self.views_menu.addAction(title)
            action.setCheckable(True)
            self.view_group.addAction(action)
            action.triggered.connect(lambda _checked, target=page: self.tabs.setCurrentWidget(target))
            self.view_actions[page] = action
        self.view_actions[self.summary].setChecked(True)
        self.warning_action = options.addAction("结构提示", lambda: self.tabs.setCurrentWidget(self.warnings))
        self.warning_action.setEnabled(False)
        options.addSeparator()
        options.addAction(self.clean)
        self.clear_workspaces_action = options.addAction("清除所有体系记录", self.clear_all_workspaces)
        options.addSeparator()
        self.about_action = options.addAction("关于 Interaction Inspector…", self.show_about)
        self.residue_search = QtWidgets.QLineEdit()
        self.residue_search.setObjectName("iiResidueSearch")
        self.residue_search.setMinimumHeight(32)
        self.residue_search.setAccessibleName("搜索相互作用残基")
        self.residue_search.setPlaceholderText("搜索残基，如 ASP231")
        self.residue_search.setToolTip("匹配任一侧的链、残基名或编号。例如 A:ASP231、ASP、231 或 A:。")
        self.residue_search.setClearButtonEnabled(True)
        self.residue_search.textChanged.connect(self._search_changed)
        self.selection_action = QtWidgets.QAction("从 PyMOL 选区筛选接触", self)
        self.selection_action.setText("从 PyMOL 选区筛选接触")
        self.selection_action.setToolTip("从 PyMOL 选区筛选接触")
        self.selection_action.triggered.connect(self.open_selection_menu)
        self.selection_action.setEnabled(False)
        search = QtWidgets.QHBoxLayout()
        search.setContentsMargins(0, 0, 0, 0)
        search.setSpacing(8)
        search.addWidget(self.residue_search, 1)
        self.selection_button = QtWidgets.QPushButton("选区")
        self.selection_button.setObjectName("iiTextAction")
        self.selection_button.setToolTip("从 PyMOL 当前选区或命名选区筛选接触")
        self.selection_button.clicked.connect(self.open_selection_menu)
        self.selection_button.setEnabled(False)
        self.filter_button = QtWidgets.QToolButton()
        self.filter_button.setObjectName("iiFilterButton")
        self.filter_button.setText("筛选")
        self.filter_button.setAccessibleName("筛选类型、证据和PyMOL选区")
        self.filter_button.setToolTip("按相互作用类型、符合/候选证据或 PyMOL 选区筛选。")
        self.filter_button.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.filter_button.setMenu(self.cards.menu)
        self.cards.menu.addSeparator()
        self.scope_menu = self.cards.menu.addMenu("PyMOL 选区")
        self.scope_menu.aboutToShow.connect(self._populate_scope_menu)
        search.addWidget(self.filter_button)
        self.selection_button.hide()
        self.results_region = QtWidgets.QWidget()
        results_layout = QtWidgets.QVBoxLayout(self.results_region)
        results_layout.setContentsMargins(0, 0, 0, 0)
        results_layout.setSpacing(8)
        results_layout.addLayout(search)
        self.cards.hide()
        self.selection_bar = QtWidgets.QWidget()
        bar = QtWidgets.QHBoxLayout(self.selection_bar)
        bar.setContentsMargins(0, 0, 0, 0)
        bar.setSpacing(4)
        self.selection_label = QtWidgets.QLabel()
        self.selection_label.setTextFormat(QtCore.Qt.PlainText)
        bar.addWidget(self.selection_label, 1)
        self.selection_clear = QtWidgets.QPushButton("清除选区筛选")
        self.selection_clear.clicked.connect(self.clear_selection_filter)
        bar.addWidget(self.selection_clear)
        results_layout.addWidget(self.selection_bar)
        self.selection_bar.hide()
        list_header = QtWidgets.QHBoxLayout()
        list_header.setSpacing(8)
        self.view_navigation = ViewNavigation()
        self.view_button = self.view_navigation.compact_button
        self.view_navigation.changed.connect(self._navigate_view)
        list_header.addWidget(self.view_navigation, 1)
        self.result_label = QtWidgets.QLabel()
        self.result_label.setObjectName("iiMuted")
        list_header.addWidget(self.result_label)
        self.filter_summary = FilterSummary()
        self.filter_summary.reset_requested.connect(self.reset_filters)
        results_layout.addWidget(self.filter_summary)
        results_layout.addLayout(list_header)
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
        evidence_layout = QtWidgets.QVBoxLayout(self.evidence_card)
        evidence_layout.setContentsMargins(0, 12, 0, 0)
        evidence_layout.setSpacing(8)
        evidence_header = QtWidgets.QHBoxLayout()
        evidence_header.setSpacing(8)
        self.evidence_title = _StatusLabel("几何证据")
        self.evidence_title.setObjectName("iiEvidenceTitle")
        evidence_header.addWidget(self.evidence_title, 1)
        self.evidence_hint = QtWidgets.QLabel("选中接触后展开")
        self.evidence_hint.setObjectName("iiMuted")
        evidence_header.addWidget(self.evidence_hint)
        self.locate = QtWidgets.QPushButton("定位")
        self.locate.setObjectName("iiReturnView")
        self.locate.setMinimumWidth(64)
        self.locate.setIconSize(QtCore.QSize(16, 16))
        self.locate.clicked.connect(self.locate_current)
        self.collapse_evidence = QtWidgets.QPushButton("详情")
        self.collapse_evidence.setObjectName("iiDisclosure")
        self.collapse_evidence.setAccessibleName("展开或收起详细证据")
        self.collapse_evidence.clicked.connect(self._toggle_evidence)
        evidence_header.addWidget(self.locate)
        evidence_header.addWidget(self.collapse_evidence)
        self.copy_button = QtWidgets.QPushButton("复制")
        self.copy_button.setObjectName("iiDisclosure")
        self.copy_button.setToolTip("复制当前接触的完整几何证据与原子标识")
        self.copy_button.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self.detail.toPlainText()))
        evidence_header.addWidget(self.copy_button)
        evidence_layout.addLayout(evidence_header)
        self.summary_detail = EvidenceSummary(evidence_zone)
        self.summary_detail.layout_changed.connect(lambda: self.reflow.start(0))
        evidence_layout.addWidget(self.summary_detail)
        self.detail = EvidencePanel(evidence_zone, compact=True)
        self.detail.copy.hide()
        self.detail.row_changed.connect(self._choose_evidence)
        if hasattr(self.detail, "layout_changed"):
            self.detail.layout_changed.connect(lambda: self.reflow.start(0))
        evidence_layout.addWidget(self.detail, 1)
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

        self.footer_widget = QtWidgets.QWidget()
        footer = QtWidgets.QHBoxLayout(self.footer_widget)
        footer.setContentsMargins(0, 0, 0, 0)
        footer.setSpacing(8)
        self.status_button = QtWidgets.QPushButton("结构提示")
        self.status_button.setObjectName("iiTextAction")
        self.status_button.clicked.connect(lambda: self.tabs.setCurrentWidget(self.warnings))
        self.status_button.setEnabled(False)
        footer.addWidget(self.status_button)
        footer.addStretch()
        self.save = ActionButton("导出")
        self.save.setObjectName("iiExport")
        self.save.setProperty("monochromeIcon", True)
        self.save.setIconSize(QtCore.QSize(16, 16))
        self.save.setFixedSize(108, 34)
        self.export_menu = QtWidgets.QMenu(self.save)
        self.detailed_export_menu = QtWidgets.QMenu("完整 CSV（含分析参数）", self.export_menu)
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
        self.display_timer.setInterval(450)
        self.display_timer.timeout.connect(self._refresh_display)
        self.display_timer.start()
        self.source_timer = QtCore.QTimer(self)
        self.source_timer.setInterval(2500)
        self.source_timer.timeout.connect(self._check_structure)
        self.source_timer.start()
        self.refresh_targets()
        self._show_results(False)
        self._sync_status()
        self._control_style = install_control_style(self)
        self._fluent = install_fluent(self)
        self._sync_workspace_selector()

        # When PyMOL opens its terminal it can make the dock much shorter.
        # Keep controls at their measured minimum and scroll the body instead
        # of imposing that height on the host window or crushing the diagram.
        self.panel_content.installEventFilter(self)
        self.panel_scroll.viewport().installEventFilter(self)
        self.reflow.start(0)

    def _build_empty_state(self):
        state = QtWidgets.QWidget()
        state.setObjectName("iiEmptyState")
        body = QtWidgets.QVBoxLayout(state)
        body.setContentsMargins(4, 24, 4, 24)
        body.setSpacing(12)
        body.addStretch(1)
        self.empty_heading = QtWidgets.QLabel("从两个目标开始")
        self.empty_heading.setObjectName("iiEmptyHeading")
        body.addWidget(self.empty_heading)
        self.empty_caption = QtWidgets.QLabel("选择两个不重叠的结构区域，支持蛋白–配体和蛋白–蛋白分析。")
        self.empty_caption.setObjectName("iiMuted")
        self.empty_caption.setWordWrap(True)
        body.addWidget(self.empty_caption)
        steps = QtWidgets.QGridLayout()
        steps.setHorizontalSpacing(12)
        steps.setVerticalSpacing(14)
        for row, (title, caption) in enumerate((
                ("选择两侧", "在两行下拉框中搜索并选择受体 A、配体／第二蛋白 B。"),
                ("运行分析", "核对两侧原子数，然后点击“分析”。"),
                ("查看接触", "点击残基对定位三维并核对证据，也可切换二维关系图。"))):
            number = QtWidgets.QLabel(str(row + 1).zfill(2))
            number.setObjectName("iiStepNumber")
            number.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop)
            steps.addWidget(number, row, 0)
            copy = QtWidgets.QVBoxLayout()
            copy.setSpacing(3)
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
        body.addStretch(2)
        return state

    def open_batch_comparison(self):
        if self._busy:
            return
        from .batch_dialog import BatchComparisonDialog
        from .engine import _parameters
        try:
            settings = _parameters(self._settings_values())
            if self.batch_dialog is None:
                self.batch_dialog = BatchComparisonDialog(
                    parent=self, settings=settings, state=cmd.get_state(),
                    water_selection=self.water_selection.text().strip() or None)
                self.batch_dialog.result_requested.connect(self._use_batch_result)
                self.batch_dialog.set_receptor(self.selectors[0].currentText().strip())
            elif not self.batch_dialog._busy:
                # Reopening the modeless window refreshes the next batch's
                # inputs. Previously completed records retain their settings.
                self.batch_dialog.settings = settings
                self.batch_dialog.water_selection = self.water_selection.text().strip() or None
            if not self.batch_dialog._busy:
                self.batch_dialog.settings_label.setText(
                    "下一批次使用主窗口当前参数 · 占有率策略 {}；已有结果保留原参数".format(settings["occupancy_policy"]))
                self.batch_dialog.settings_label.setToolTip(
                    "\n".join("{} = {}".format(key, value) for key, value in settings.items()) +
                    "\n水选择：" + (self.batch_dialog.water_selection or "自动按目标对象读取"))
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, "无法打开批量分析", str(error))
            return
        self.batch_dialog.set_theme(self.theme)
        self.batch_dialog.show()
        self.batch_dialog.raise_()
        self.batch_dialog.activateWindow()

    def _use_batch_result(self, payload):
        prepared = payload.get("prepared")
        if self._busy:
            bridge.discard_analysis(prepared)
            self._notice("当前分析尚未完成，请完成后再查看对比接触。")
            return
        try:
            # Batch chemistry stays fixed, while the receiving main panel
            # supplies its current line and label presentation preferences.
            prepared["radius"] = self.line_width.value()
            prepared["label_mode"] = self.label_mode.currentData()
            result = bridge.finalize_analysis(prepared, payload["computed"])
            for box, expression in zip(self.selectors, (result["selection_a"], result["selection_b"])):
                box.blockSignals(True)
                box.setCurrentText(expression)
                box.blockSignals(False)
            for key, spin in self.thresholds.items():
                spin.blockSignals(True)
                spin.setValue(result["parameters"][key])
                spin.blockSignals(False)
            self.occupancy_policy.blockSignals(True)
            self.occupancy_policy.setCurrentIndex(self.occupancy_policy.findData(result["parameters"]["occupancy_policy"]))
            self.occupancy_policy.blockSignals(False)
            self.water_selection.setText(result.get("water_selection") or "")
            self._commit_result(result)
        except Exception as error:
            bridge.discard_analysis(prepared)
            QtWidgets.QMessageBox.warning(self, "无法定位对比结果", str(error))
            return
        index = payload.get("contact_index")
        if index is not None and index in self.visible_indices:
            self.tabs.setCurrentWidget(self.contacts)
            self.contacts.blockSignals(True)
            self.contacts.setCurrentCell(self.visible_indices.index(index), 0)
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
        for page, action in self.view_actions.items():
            action.setEnabled(available)
        self.view_navigation.set_enabled(available)
        self.filter_button.setEnabled(available)

    def _navigate_view(self, key):
        page = {"pair": self.summary, "contact": self.contacts,
                "map": self.interaction_map, "ligand": self.ligand_diagram,
                "warnings": self.warnings}[key]
        self.tabs.setCurrentWidget(page)

    def _edit_targets(self, expanded):
        self.target_editor.setVisible(expanded or self.result is None)
        self.change_targets.setText("收起目标编辑" if expanded else "更改分析目标…")
        self.edit_targets_button.setText("收起编辑" if expanded else "更改目标")
        if expanded and not self._busy:
            self._progress_visible = False
        self._sync_status()
        if expanded:
            self.refresh_targets()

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
        menu = QtWidgets.QMenu(self.residue_search)
        self._populate_selection_menu(menu)
        menu.exec_(self.residue_search.mapToGlobal(QtCore.QPoint(0, self.residue_search.height())))
        menu.deleteLater()

    def _populate_scope_menu(self):
        self._populate_selection_menu(self.scope_menu)

    def _populate_selection_menu(self, menu):
        menu.clear()
        names = set(cmd.get_names("selections")) - set(bridge.display_selections())
        current = menu.addAction("使用当前 PyMOL 选区（sele）")
        current.setEnabled("sele" in names)
        current.triggered.connect(lambda: self.use_selection_filter("sele"))
        others = sorted(names - {"sele"})
        if others:
            named = menu.addMenu("使用命名选区")
            for name in others:
                action = named.addAction(name)
                action.triggered.connect(lambda _checked=False, source=name: self.use_selection_filter(source))
        if self.selection_scope is not None:
            menu.addSeparator()
            refresh = menu.addAction("重新读取选区")
            name = self.selection_scope["name"]
            refresh.setEnabled(name in names)
            refresh.triggered.connect(lambda: self.use_selection_filter(name))
            menu.addAction("清除选区筛选", self.clear_selection_filter)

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
        self.selection_label.setText("选区筛选 · {} 个残基".format(len(scope["residues"]))
                                     + (" · 本次无接触" if not indices else ""))
        self.selection_label.setToolTip("选区 {} · 构象 {}\n已保存选区快照，与搜索文字及类型筛选共同生效。\n"
                                       "改变三维选区后，可在搜索框图标菜单中重新读取。".format(name, scope["state"]))
        self.selection_bar.hide()
        self.validate_selections()
        self._sync_status()
        if self.tabs.currentWidget() is self.warnings:
            self.tabs.setCurrentWidget(self.summary)
        self.refresh_results()

    def clear_selection_filter(self):
        self.selection_scope = self._selection_indices = None
        self.selection_bar.hide()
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
        self.status_settings.setVisible(not editing)
        self.status_area.setFixedHeight(32 if editing else 24)
        historical = self.result is not None and (self._source_stale or self._dirty_changed or self._busy or editing)
        self.source_status.setVisible(historical)
        self.source_status.setText("旧快照" if self._source_stale else "上次结果")
        self.source_status.setToolTip(self._stale_reason if self._source_stale else "下方仍显示上次分析结果。")
        if not editing and self.result is not None:
            counts = self.result.get("atom_filter", {})
            if "selected" in counts.get("A", {}) and "selected" in counts.get("B", {}):
                self.preview.setText("A {} 原子 · B {} 原子".format(counts["A"]["selected"], counts["B"]["selected"]))
                self.preview.setToolTip("本次分析的原子数\nA：{}\nB：{}".format(self.result["selection_a"], self.result["selection_b"]))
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

    def _settings_values(self):
        settings = {key: spin.value() for key, spin in self.thresholds.items()}
        settings["occupancy_policy"] = self.occupancy_policy.currentData()
        return settings

    def _update_dirty(self, *_):
        if self.result is None:
            self._dirty_changed = False
            self._sync_status()
            return
        result = self.result
        changed = (tuple(box.currentText().strip() for box in self.selectors) !=
                   (result.get("requested_selection_a", result["selection_a"]),
                    result.get("requested_selection_b", result["selection_b"]))
                   or self._overlap_mode() != result.get("overlap_mode", "auto")
                   or self.water_selection.text().strip() != (result.get("water_selection") or "")
                   or self._settings_values() != result["parameters"]
                   or cmd.get_state() != result["state"])
        self.dirty_label.setText("结构已变化，当前结果为旧快照。请重新分析。" if self._source_stale
                                 else "条件已更改，当前显示上次结果")
        self.dirty_label.setToolTip(self._stale_reason if self._source_stale else "重新分析后才会使用新条件。")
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
        self._overview = self._focused_key = self._focused_index = None
        self._focused_indices = ()
        self._detach_focus_render()
        self.display_timer.setInterval(450)
        self._update_locate_buttons()
        self._update_dirty()
        self._update_filter_summary()
        self._update_export(self._has_filters())

    def _remember_evidence_size(self, *_):
        if self.active_indices and not self._evidence_collapsed:
            self._evidence_height = self.split.sizes()[1]
            QtCore.QSettings("PyMOL", "Interaction Inspector").setValue("evidenceHeight", self._evidence_height)

    def _size_evidence(self):
        page = self.tabs.currentWidget()
        page_layout = page.layout() if page is not None else None
        minimum_top = max(85, page.minimumSizeHint().height() if page is not None else 85)
        if page_layout is not None and page_layout.hasHeightForWidth():
            minimum_top = max(minimum_top, page_layout.minimumHeightForWidth(max(160, self.tabs.width()-4)))
        if self.tabs.minimumHeight() != minimum_top:
            self.tabs.setMinimumHeight(minimum_top)
        if not self.active_indices:
            self._size_panel_body()
            return
        height = self.split.height()
        if self._evidence_collapsed:
            body = self.evidence_card.layout()
            width = self.evidence_card.width()
            content = body.heightForWidth(width) if body.hasHeightForWidth() else body.sizeHint().height()
            natural = max(self.evidence_title.sizeHint().height() + 32, content)
            self.evidence_card.setMaximumHeight(natural)
            self.evidence_zone.setMinimumHeight(natural)
            self.split.setSizes([max(minimum_top, height - natural), natural])
            self._size_panel_body()
            return
        body = self.detail.scroll.widget().layout()
        width = max(160, self.detail.scroll.viewport().width())
        content = body.heightForWidth(width) if body.hasHeightForWidth() else body.sizeHint().height()
        natural = max(100, content) + self.locate.sizeHint().height() + 24
        self.evidence_card.setMaximumHeight(natural)
        self.evidence_zone.setMinimumHeight(120)
        minimum_top = max(140, minimum_top)
        if page in (self.interaction_map, self.ligand_diagram):
            graph = page
            overhead = max(0, graph.height() - graph.view.viewport().height())
            minimum_top = max(minimum_top, overhead + max(100, graph.view.minimumHeight()))
        evidence_height = min(self._evidence_height or natural, max(120, height - minimum_top))
        self.split.setSizes([max(minimum_top, height - evidence_height), evidence_height])
        self._size_panel_body()

    def _size_panel_body(self):
        body = self.panel_content.layout()
        width = max(160, self.panel_scroll.viewport().width())
        natural = body.minimumSize().height()
        if body.hasHeightForWidth():
            natural = max(natural, body.minimumHeightForWidth(width))
        if self.panel_content.minimumHeight() != natural:
            self.panel_content.setMinimumHeight(natural)

    def _toggle_evidence(self):
        self._evidence_collapsed = not self._evidence_collapsed
        self._set_evidence(self.active_indices, self.current_index, self._pair_selected)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if hasattr(self, "reflow"):
            self.reflow.start(0)

    def _refresh_display(self):
        interval = 150 if self._overview is not None else 450
        if self.display_timer.interval() != interval:
            self.display_timer.setInterval(interval)
        if (self._overview is not None or self.isVisible() or self.settings_dialog.isVisible()
                or (self.scope_dialog is not None and self.scope_dialog.isVisible())
                or (self.review_dialog is not None and self.review_dialog.isVisible())
                or (self.batch_dialog is not None and self.batch_dialog.isVisible())
                or (self.scene_export_dialog is not None and self.scene_export_dialog.isVisible())
                or (self.diagram_export_dialog is not None and self.diagram_export_dialog.isVisible())):
            self.refresh_theme()
            if self.result is not None:
                bridge.refresh_overview_labels(self.result)
                self._update_dirty()
            if self._focus_render_error is not None:
                error, self._focus_render_error = self._focus_render_error, None
                self._notice("标注同步提示 · " + error)
            self._remember_workspace()

    def _attach_focus_render(self):
        """Refresh captions after PyMOL consumes pending camera motion.

        PyMOL may advance its view inside draw(), after a Qt Paint filter.
        Redraw once in the same GL context only when the captions changed;
        the corrected image is presented without waiting for another timer.
        """
        try:
            from pymol.gui import get_qtwindow
            window = get_qtwindow()
            viewport = getattr(window, "pymolwidget", None)
            if viewport is None or not callable(getattr(viewport, "paintGL", None)):
                return False
            if not callable(getattr(getattr(viewport, "pymol", None), "draw", None)):
                return False
            if self._focus_render_hook is not None:
                previous = self._focus_render_hook
                if previous[0] is viewport and viewport.paintGL is previous[1]:
                    return True
                self._detach_focus_render()
            original = viewport.paintGL
            overridden = "paintGL" in viewport.__dict__
            override = viewport.__dict__.get("paintGL")
            owner = weakref.ref(self)

            def synchronized_paint():
                panel = owner()
                if panel is None or panel._focus_render_busy:
                    return original()
                panel._focus_render_busy = True
                try:
                    original()
                    if panel._overview is not None and panel.result is not None:
                        try:
                            if bridge.refresh_focus_labels(panel.result):
                                viewport.pymol.draw()
                        except Exception as error:
                            # Do not let a native Qt paint callback propagate
                            # an exception. Retain the original renderer.
                            panel._focus_render_error = str(error)
                            panel._detach_focus_render()
                finally:
                    panel._focus_render_busy = False

            self._focus_render_hook = (viewport,synchronized_paint,overridden,override)
            viewport.paintGL = synchronized_paint
            return True
        except (AttributeError, RuntimeError):
            return False

    def _detach_focus_render(self):
        hook, self._focus_render_hook = self._focus_render_hook, None
        if hook is None:
            return
        viewport, wrapper, overridden, override = hook
        try:
            # Preserve another plugin's later wrapper instead of replacing it.
            if viewport.paintGL is wrapper:
                if overridden:
                    viewport.paintGL = override
                else:
                    del viewport.paintGL
        except (AttributeError, RuntimeError):
            pass

    def _build_export_actions(self):
        """Connect a stable menu once, before installing application filters."""
        self._export_actions = {}
        self._detailed_actions = {}
        self._export_menu_state = None
        self._export_menu_order = None
        for scope in (True, False):
            for extension in ("csv", "json"):
                action = QtWidgets.QAction(self)
                action.triggered.connect(lambda _checked, ext=extension, subset=scope: self.export(ext, subset))
                self._export_actions[scope, extension] = action
            action = QtWidgets.QAction(self)
            action.triggered.connect(lambda _checked, subset=scope: self.export("csv", subset, csv_mode="detailed"))
            self._detailed_actions[scope] = action
        self._export_separators = [QtWidgets.QAction(self) for _ in range(4)]
        for action in self._export_separators:
            action.setSeparator(True)
        self._export_map_action = QtWidgets.QAction("导出二维关系图 · PNG…（当前筛选）", self)
        self._export_map_action.triggered.connect(self.export_map)
        self._export_diagram_action = QtWidgets.QAction("配体结构图出图预览 · PNG / SVG…", self)
        self._export_diagram_action.triggered.connect(self.export_ligand_diagram)
        self._export_scene_action = QtWidgets.QAction("导出当前三维视图 · PNG…", self)
        self._export_scene_action.triggered.connect(self.export_scene)

    def _update_export(self, filtered):
        n = len(self.visible_indices)
        total = len(self.result["interactions"])
        state = (bool(filtered), n, total, self._source_stale)
        if self._export_menu_state == state:
            return
        self._export_menu_state = state
        self.save.setText("导出")
        self.save.setToolTip(("当前导出为结构变化前的旧快照。\n" if self._source_stale else "") +
                            "导出当前筛选 {} 条或全部 {} 条记录。CSV 使用简洁表格；JSON 和完整 CSV 保留全部数据。".format(n, total))
        if self._export_menu_order != bool(filtered) or not self.export_menu.actions():
            # Actions belong to the Inspector, so removing/reordering them does
            # not destroy their connections or retain an old result closure.
            for action in self.export_menu.actions():
                self.export_menu.removeAction(action)
            for action in self.detailed_export_menu.actions():
                self.detailed_export_menu.removeAction(action)
            for position, scope in enumerate((bool(filtered), not bool(filtered))):
                if position:
                    self.export_menu.addAction(self._export_separators[0])
                for extension in ("csv", "json"):
                    self.export_menu.addAction(self._export_actions[scope, extension])
                self.detailed_export_menu.addAction(self._detailed_actions[scope])
            self.export_menu.addAction(self._export_separators[1])
            self.export_menu.addMenu(self.detailed_export_menu)
            self.export_menu.addAction(self._export_separators[2])
            self.export_menu.addAction(self._export_map_action)
            self.export_menu.addAction(self._export_diagram_action)
            self.export_menu.addAction(self._export_separators[3])
            self.export_menu.addAction(self._export_scene_action)
            self._export_menu_order = bool(filtered)
        for scope in (filtered, not filtered):
            label = "导出当前筛选" if scope else "导出全部"
            if self._source_stale:
                label += "（旧快照）"
            count = n if scope else total
            for extension in ("csv", "json"):
                format_title = "CSV 简洁表格" if extension == "csv" else "JSON 完整数据"
                self._export_actions[scope, extension].setText("{} · {}…（{} 条）".format(label, format_title, count))
        for scope in (filtered, not filtered):
            title = "当前筛选" if scope else "全部结果"
            if self._source_stale:
                title += "（旧快照）"
            self._detailed_actions[scope].setText("{}…（{} 条）".format(title, n if scope else total))
        self._export_map_action.setEnabled(bool(self.visible_indices))
        self._export_diagram_action.setEnabled(bool(self.visible_indices))
        self._export_scene_action.setEnabled(not self._source_stale)

    def _search_changed(self, _text):
        if self.result is not None:
            if self.tabs.currentWidget() is self.warnings:
                self.tabs.setCurrentWidget(self.summary)
            self.refresh_results()

    def refresh_theme(self):
        background = host_background()
        if self.theme is not None and self.theme.background == background:
            return
        theme = self.theme = PluginTheme(background)
        self.setPalette(theme.palette(self.palette()))
        for surface in (self.panel_scroll, self.panel_scroll.viewport(), self.panel_content):
            surface.setPalette(theme.palette(surface.palette()))
            surface.setAutoFillBackground(True)
        self.settings_dialog.setPalette(theme.palette(self.settings_dialog.palette()))
        self.lock_camera.setPalette(theme.palette(self.lock_camera.palette()))
        self.lock_camera.setStyleSheet("QCheckBox {color:" + theme.values["text"] + "; spacing:6px;}")
        self.auto_exclude_region.setPalette(theme.palette(self.auto_exclude_region.palette()))
        self.auto_exclude_region.setStyleSheet("QCheckBox {color:" + theme.values["muted"] + "; spacing:6px;}")
        self.setStyleSheet(PANEL_STYLE.substitute(theme.values))
        self.cards.set_theme(theme)
        self.detail.set_theme(theme)
        self.summary_detail.set_theme(theme)
        self.summary.set_theme(theme)
        self.interaction_map.set_theme(theme)
        self.ligand_diagram.set_theme(theme)
        if self.batch_dialog is not None:
            self.batch_dialog.set_theme(theme)
        if self.scene_export_dialog is not None and hasattr(self.scene_export_dialog, "set_theme"):
            self.scene_export_dialog.set_theme(theme)
        if self.diagram_export_dialog is not None:
            self.diagram_export_dialog.set_theme(theme)
        if self.about_dialog is not None:
            self.about_dialog.apply_theme(theme)
        self._theme_extended_tools()
        self.view_navigation.set_theme(theme)
        self.filter_summary.set_theme(theme)
        if self.result:
            self.source_caption.show_result(self.result, theme)
        if self.review_dialog is not None:
            self.review_detail.set_theme(theme)
        for i in range(self.contacts.rowCount()):
            cell = self.contacts.item(i, 1)
            if cell is not None and cell.data(QtCore.Qt.UserRole):
                cell.setForeground(QtGui.QColor(theme.category(cell.data(QtCore.Qt.UserRole))))
        self.apply_dock_theme()
        self.save.setIcon(line_icon("export", theme.values["button_ink"]))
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

    def eventFilter(self, watched, event):
        if (hasattr(self, "panel_content")
                and watched in (self.panel_content, self.panel_scroll.viewport())
                and event.type() in (QtCore.QEvent.Resize, QtCore.QEvent.LayoutRequest)):
            self.reflow.start(0)
        if isinstance(watched, QtWidgets.QDockWidget) and event.type() == QtCore.QEvent.Close:
            if self._busy:
                self.cancel_analysis()
            if self._overview is not None:
                self._return_to_overview()
        return super().eventFilter(watched, event)

    def sizeHint(self):
        return QtCore.QSize(400, 780)

    def _build_settings(self, advanced):
        self.settings_dialog = QtWidgets.QDialog(self)
        self.settings_dialog.setObjectName("iiSettings")
        self.settings_dialog.setWindowTitle("分析设置")
        settings_layout = QtWidgets.QVBoxLayout(self.settings_dialog)
        thresholds = QtWidgets.QTabWidget()
        self.thresholds = {}
        tab_settings = {
            "基本": (("hbond_distance", "氢键 D···A 上限"), ("hbond_angle", "D–H···A 角下限"),
                    ("hydrophobic_distance", "疏水原子间距上限"), ("salt_distance", "电荷中心距上限")),
            "芳香环": (("ring_distance", "环中心距上限"), ("ring_angle", "平行 / T 形角度容差"),
                     ("ring_offset", "环面投影偏移上限"), ("cation_pi_distance", "阳离子–π 中心距上限"),
                     ("cation_pi_offset", "阳离子投影偏移上限")),
            "水桥": (("water_distance", "端点–水氧距离上限"), ("water_min_angle", "A–Ow–B 角下限"),
                    ("water_max_angle", "A–Ow–B 角上限")),
        }
        grids = {}
        for title, fields in tab_settings.items():
            page = QtWidgets.QWidget()
            grid = QtWidgets.QGridLayout(page)
            grids[title] = grid
            thresholds.addTab(page, title)
            for i, (key, label) in enumerate(fields):
                spin = QtWidgets.QDoubleSpinBox()
                angle = key.endswith("angle")
                maximum = 45 if key == "ring_angle" else (180 if angle else 20)
                spin.setRange(2.4 if key == "water_distance" else 0.1, maximum)
                spin.setDecimals(1 if angle else 2)
                spin.setSingleStep(1.0 if angle else 0.1)
                spin.setSuffix("°" if angle else " Å")
                spin.setValue(DEFAULTS[key])
                spin.valueChanged.connect(self._update_dirty)
                self.thresholds[key] = spin
                row, col = divmod(i, 2)
                grid.addWidget(QtWidgets.QLabel(label), row, 2 * col)
                grid.addWidget(spin, row, 2 * col + 1)
        self.occupancy_policy = QtWidgets.QComboBox()
        self.occupancy_policy.addItem("自动（Auto，默认）", "auto")
        self.occupancy_policy.addItem("严格（Strict）", "strict")
        self.occupancy_policy.currentIndexChanged.connect(self._update_dirty)
        occupancy_label = QtWidgets.QLabel("零占有率处理")
        occupancy_label.setBuddy(self.occupancy_policy)
        occupancy_help = (
            "自动：仅当整个对象或整条蛋白链的占有率全为零时，将零视为未提供，保留这些原子。"
            "只要同一条蛋白链中有正占有率原子，链内零占有率原子仍会被排除。\n"
            "严格：始终排除占有率为零的原子。"
        )
        self.occupancy_policy.setToolTip(occupancy_help)
        occupancy_label.setToolTip(occupancy_help)
        grids["基本"].addWidget(occupancy_label, 2, 0)
        grids["基本"].addWidget(self.occupancy_policy, 2, 1)
        self.water_selection = QtWidgets.QLineEdit()
        self.water_selection.setPlaceholderText("留空时使用目标对象内的水")
        self.water_selection.textChanged.connect(self._update_dirty)
        self.water_selection.setToolTip("可输入独立溶剂对象、命名选区或 PyMOL 表达式。程序会识别选区内的水分子。")
        grids["水桥"].addWidget(QtWidgets.QLabel("水选区（可选）"), 2, 0)
        grids["水桥"].addWidget(self.water_selection, 2, 1, 1, 3)
        display = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(display)
        self.line_width = QtWidgets.QDoubleSpinBox()
        self.line_width.setRange(bridge.MIN_LINE_RADIUS, bridge.MAX_LINE_RADIUS)
        self.line_width.setDecimals(2)
        self.line_width.setSingleStep(0.01)
        self.line_width.setSuffix(" Å")
        self.line_width.setValue(bridge.DEFAULT_LINE_RADIUS)
        self.line_width.setKeyboardTracking(False)
        self.line_width.setAccessibleName("相互作用指示线半径")
        self.line_width.valueChanged.connect(self._line_width_changed)
        form.addRow("接触线半径", self.line_width)
        self.label_mode = QtWidgets.QComboBox()
        self.label_mode.setAccessibleName("总览残基标签")
        for title, value in (("自动", "auto"), ("全部", "all"), ("仅选中", "focus")):
            self.label_mode.addItem(title, value)
        self.label_mode.setToolTip("自动模式在密集界面中显示少量分散的名称。点选接触可查看两端名称。")
        form.addRow("总览残基标签", self.label_mode)
        self.label_mode.currentIndexChanged.connect(self._label_mode_changed)
        self.focus_mode = QtWidgets.QComboBox()
        self.focus_mode.setAccessibleName("接触局部展示")
        self.focus_mode.addItem("接触两端 · 淡化主体", "local")
        self.focus_mode.addItem("接触两端 · 保持主体", "contact")
        self.focus_mode.setToolTip("仅显示当前相互作用两端完整残基的 sticks；蛋白–配体接触保留完整配体。淡化模式暂时提高主体透明度，返回总览时恢复。")
        form.addRow("局部展示", self.focus_mode)
        self.focus_radius = QtWidgets.QDoubleSpinBox()
        self.focus_radius.setRange(3.0, 10.0)
        self.focus_radius.setDecimals(1)
        self.focus_radius.setSingleStep(0.5)
        self.focus_radius.setSuffix(" Å")
        self.focus_radius.setValue(5.0)
        self.focus_radius.setKeyboardTracking(False)
        self.focus_radius.setAccessibleName("局部环境半径")
        self.focus_radius.setToolTip("以当前接触的完整两端残基为中心，显示该范围内的邻近残基。")
        # Retain the internal option for command/API compatibility. It no
        # longer changes the endpoint-only scene, so do not expose a dead row.
        self.focus_radius.setParent(display)
        self.focus_radius.hide()
        self.atom_label_mode = QtWidgets.QComboBox()
        self.atom_label_mode.setAccessibleName("关键原子标签")
        self.atom_label_mode.addItem("显示关键原子", True)
        self.atom_label_mode.addItem("隐藏原子名", False)
        self.atom_label_mode.setToolTip("原子名称贴近对应原子显示，与简洁 CSV 对应；密集时优先保留当前接触的标注。")
        form.addRow("关键原子标签", self.atom_label_mode)
        self.lock_camera = QtWidgets.QCheckBox("定位时保持当前取景")
        self.lock_camera.setToolTip("保留当前朝向、位置与缩放，只更新高亮和标注。")
        form.addRow("相机", self.lock_camera)
        focus_help = QtWidgets.QLabel("详情仅显示当前接触两端的完整残基，不显示周围灰色 sticks。原子名贴近原子，距离标在接触线上；N、O、S 等保留元素色。")
        focus_help.setObjectName("iiMuted")
        focus_help.setWordWrap(True)
        form.addRow(focus_help)
        for signal in (self.focus_mode.currentIndexChanged, self.focus_radius.valueChanged,
                       self.lock_camera.toggled, self.atom_label_mode.currentIndexChanged):
            signal.connect(self._focus_display_changed)
        thresholds.addTab(display, "显示")
        settings_layout.addWidget(thresholds)
        done = QtWidgets.QPushButton("完成")
        done.setObjectName("iiRun")
        done.clicked.connect(self.settings_dialog.accept)
        settings_layout.addWidget(done, 0, QtCore.Qt.AlignRight)
        advanced.triggered.connect(self.settings_dialog.open)


    def schedule_validation(self, *_):
        self.run_button.setEnabled(False)
        self.debounce.start()
        self._update_dirty()

    def _set_target_advanced(self, enabled):
        self.advanced_targets.setText("收起高级" if enabled else "高级选择")
        self.advanced_target_hint.setVisible(enabled)
        for side, box in enumerate(self.selectors):
            box.set_advanced(enabled)
            box.lineEdit().setPlaceholderText(
                "选择范围或输入 PyMOL 选区" if enabled else
                "选择或搜索受体蛋白" if side == 0 else "选择配体／蛋白／残基区域")
        self.refresh_targets()

    def refresh_targets(self):
        try:
            advanced = self.advanced_targets.isChecked()
            options = target_options(cmd.get_state(), advanced=advanced)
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
            self.validate_selections()
        except Exception as error:
            self._notice("无法读取当前选区 · " + str(error))
            self.run_button.setEnabled(False)

    def _overlap_mode(self):
        return "auto" if self.auto_exclude_region.isChecked() else "strict"

    def validate_selections(self):
        a, b = (box.currentText().strip() for box in self.selectors)
        for box in self.selectors:
            box.setToolTip(box.currentText())
        self.run_button.setEnabled(False)
        self.empty_heading.setText("先选择受体与配体两侧")
        self.empty_caption.setText("选择受体 A 与目标 B。同链区域可在 PyMOL 中标记后刷新，在 B 中选择该命名选区。")
        if not a or not b:
            missing = "受体 A 和配体／第二蛋白 B" if not a and not b else "受体 A" if not a else "配体／第二蛋白 B"
            self.preview.setText("请选择" + missing + "。")
            self.target_selection_hint.setText("待选择：" + missing + "。同链分析：A 选蛋白链，B 选已标记的残基／区域。")
            return False
        try:
            state = cmd.get_state()
            resolution = bridge.resolve_analysis_targets(a, b, state, mode=self._overlap_mode())
            na, nb, overlap = (resolution[key] for key in ("counts_a", "counts_b", "overlap"))
            if min(na, nb, overlap) < 0:
                raise ValueError("PyMOL 无法解析选区。")
        except Exception as error:
            self.preview.setText("选区表达式无效 · " + str(error))
            self.target_selection_hint.setText("请检查 A、B 的选区表达式；识别到的目标可直接从下拉框选择。")
            return False
        text = "构象 {}   ·   A {} 原子   ·   B {} 原子".format(state, na, nb)
        if overlap:
            text += "   ·   重叠 {} 个原子，请调整选区。".format(overlap)
            self.target_selection_hint.setText(resolution["reason"])
        elif min(na, nb) == 0:
            text += "   ·   选区为空，请检查目标和构象。"
            self.target_selection_hint.setText("{} 为空，请重新选择并核对当前构象。".format("受体 A" if na == 0 else "配体／第二蛋白 B"))
        self.preview.setText(text)
        ok = bool(na and nb and not overlap)
        self.run_button.setEnabled(ok and not self._busy)
        if ok:
            if resolution["active"]:
                self.target_selection_hint.setText(
                    "同链区域已就绪：受体 A 排除 {} 个残基（{} 原子），B 保持原选择。".format(
                        resolution["excluded_residue_count"], resolution["excluded_atoms"]))
                self.preview.setText(text + "   ·   A 已排除 {} 残基".format(resolution["excluded_residue_count"]))
            else:
                self.target_selection_hint.setText("受体 A 与配体／第二蛋白 B 均已就绪，可以开始分析。")
            self.empty_heading.setText("目标已就绪")
            self.empty_caption.setText("点击上方“分析”，查看当前构象的残基接触与几何证据。")
        self._update_dirty()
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
                                      state=cmd.get_state(), line_width=self.line_width.value(),
                                      label_mode=self.label_mode.currentData(),
                                      overlap_mode=self._overlap_mode(),
                                      water_selection=self.water_selection.text().strip() or None)
        self._cancel_requested = False
        self._notice_message = ""
        self._clear_after_job = False
        self._analysis_started = monotonic()
        self._analysis_message = "分析已结束"
        self._set_busy(True)
        self.progress_label.setText(("旧快照 · " if self._source_stale else "") + "读取结构…")
        self.progress_bar.setValue(0)
        self._update_elapsed()
        # Allow one paint before reading PyMOL. prepare_analysis validates the
        # freshly captured request, avoiding a second synchronous input scan.
        self._analysis_start_timer.start(16)

    def _set_busy(self, busy):
        self._busy = busy
        self.workspace_selector.setEnabled(not busy)
        self.new_workspace_button.setEnabled(not busy)
        self.clear_workspaces_action.setEnabled(bool(self._workspaces) and not busy)
        self.target_editor.setEnabled(not busy)
        self.advanced.setEnabled(not busy)
        self.change_targets.setEnabled(not busy)
        self.batch_action.setEnabled(not busy)
        self._sync_extended_actions()
        self.clean.setEnabled(self.result is not None and not busy)
        self.run_button.setText("分析中…" if busy else ("重新分析" if self.result is not None else "分析"))
        self.run_button.setEnabled(not busy)
        self.rerun.setEnabled(not busy)
        self.progress_bar.setVisible(busy)
        self.cancel_button.setVisible(busy)
        self.cancel_button.setEnabled(busy)
        self.cancel_button.setText("取消")
        self.elapsed_label.setVisible(busy)
        if busy:
            self.settings_dialog.close()
            self._progress_visible = True
            self.elapsed_timer.start()
        else:
            self.elapsed_timer.stop()
            self.validate_selections()
        self._sync_status()
        self._update_locate_buttons()

    def _update_elapsed(self):
        self.elapsed_label.setText("{:.1f} 秒".format(max(0, monotonic() - self._analysis_started)))

    def _cancel_on_destroy(self):
        try:
            self._analysis_start_timer.stop()
        except RuntimeError:
            pass
        self._detach_focus_render()
        self._close_extended_tools()
        if self.diagram_export_dialog is not None:
            try:
                self.diagram_export_dialog.close()
            except RuntimeError:
                pass
        if self.batch_dialog is not None:
            self.batch_dialog.cancel_and_release()
        # A host may delete the dock without sending Close. Restore only
        # the temporary focus lease here; no calls on destroyed Qt controls.
        origin, self._overview = self._overview, None
        if origin is not None and self.result is not None:
            try:
                bridge.clear_focus(self.result)
                view, state = origin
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
        self.cancel_button.setText("取消中…")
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
        self._analysis_message = "分析完成 · {} 条接触".format(len(result["interactions"]))

    def _analysis_cancelled(self):
        self._analysis_message = "已取消分析，保留原有结果" if self.result is not None else "已取消分析"

    def _analysis_failed(self, message):
        self._analysis_message = "分析失败 · " + message

    def _analysis_done(self):
        self._job = None
        self._prepared = None
        self._set_busy(False)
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
        if previous_identity != identity:
            cmd.set_view(incoming_view, quiet=1)
        self._remember_workspace()
        self._sync_workspace_selector()

    def _display_result(self, result, scene=True):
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
            cmd.set("state", result["state"])
        self._reset_evidence_filter()
        if self.scope_dialog is not None:
            self.scope_dialog.close()
        self.result = result
        self._notice_message = ""
        self._progress_visible = False
        self._source_guard = bridge.result_guard(result)
        self._source_stale = False
        self._stale_reason = ""
        self._show_results(True)
        self.selection_scope = self._selection_indices = None
        self.selection_bar.hide()
        self.selection_action.setEnabled(True)
        self.selection_button.setEnabled(True)
        self.atom_details.setEnabled(True)
        self.status_button.setEnabled(True)
        self.warning_action.setEnabled(True)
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
        self.run_button.setText("重新分析")
        self._update_dirty()
        self.residue_search.blockSignals(True)
        self.residue_search.clear()
        self.residue_search.blockSignals(False)
        self.residue_search.setEnabled(True)
        for checkbox in self.filters.values():
            checkbox.blockSignals(True)
            checkbox.setChecked(True)
            checkbox.blockSignals(False)
        self.warnings.setPlainText("\n\n".join(result["warnings"]) or "当前分析没有结构提示。")
        self.status_button.setText("结构提示 · {}".format(len(result["warnings"])))
        self.warning_action.setText("结构提示…（{}）".format(len(result["warnings"])))
        self.tabs.setTabText(2, "提示 ({})".format(len(result["warnings"])))
        self.tabs.blockSignals(True)
        self.tabs.setCurrentWidget(self.summary)
        self.tabs.blockSignals(False)
        self.view_actions[self.summary].setChecked(True)
        self.view_navigation.set_current("pair")
        self.refresh_results()
        self.save.setEnabled(True)
        self.clean.setEnabled(True)

    def refresh_results(self):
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
            measurement, rule = _readings(row)
            tooltip = "{}\n{} ↔ {}\n{} Å  ·  {}".format(title, a, b, measurement, rule)
            contacts.append(((pair, title, "{:.2f}".format(row["distance"])), tooltip, color))
        _fill(self.contacts, contacts, self.theme)
        filtered = bool(query or self.selection_scope or self._evidence_filter
                        or any(not btn.isChecked() for btn in self.filters.values()))
        self.summary.set_rows(self.result, self.visible_indices, expand_single=filtered)
        self.interaction_map.set_rows(self.result, self.visible_indices)
        expanded = self.ligand_diagram._expanded_dialog
        self.ligand_diagram.set_rows(self.result, self.visible_indices,
            defer=self.tabs.currentWidget() is not self.ligand_diagram
            and not (expanded is not None and expanded.isVisible()))
        pair_count = self.summary.topLevelItemCount()
        if self.review_dialog is not None:
            self._fill_review_list()
        self.cards.show_result(self.result, self._evidence_filter)
        self.tabs.setTabText(self.tabs.indexOf(self.summary), "残基对 {}".format(pair_count))
        self.tabs.setTabText(self.tabs.indexOf(self.contacts), "接触 {}".format(len(contacts)))
        if filtered:
            counts = "{} / {} 对 · {} / {} 条".format(
                pair_count, len(self.result["summary"]), len(contacts), len(rows))
        else:
            counts = "{} 对 · {} 条".format(pair_count, len(contacts))
        if self.tabs.currentWidget() is self.warnings:
            counts = "{} 条提示".format(len(self.result["warnings"]))
        self.result_label.setText(counts)
        self.result_label.setToolTip("当前 {} 对残基、{} 条接触；本次分析共有 {} 对残基、{} 条接触。".format(
            pair_count, len(contacts), len(self.result["summary"]), len(rows)))
        self._update_export(filtered)
        self._update_filter_summary()
        visible = set(self.visible_indices)
        retained = current if current in visible else next((i for i in selected if i in visible), None)
        if retained is not None and self.tabs.currentWidget() is self.summary:
            self.summary.select_source(retained, as_pair=self._pair_selected)
            ids, index, parent = self.summary.current_target()
            self._set_evidence(ids, retained if parent else index, parent)
        elif retained is not None and self.tabs.currentWidget() is self.contacts:
            self.contacts.blockSignals(True)
            self.contacts.setCurrentCell(self.visible_indices.index(retained), 0)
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
        if self.scope_dialog is None:
            self.scope_dialog = QtWidgets.QDialog(self)
            self.scope_dialog.setObjectName("iiSettings")
            self.scope_dialog.resize(390, 220)
            layout = QtWidgets.QVBoxLayout(self.scope_dialog)
            self.scope_text = QtWidgets.QPlainTextEdit()
            self.scope_text.setReadOnly(True)
            self.scope_text.setAccessibleName("判定范围和原因")
            layout.addWidget(self.scope_text)
            close = QtWidgets.QPushButton("关闭")
            close.clicked.connect(self.scope_dialog.close)
            layout.addWidget(close, 0, QtCore.Qt.AlignRight)
        label = KINDS[kind][0]
        title = label + " · " + self.scope_buttons[kind].text()
        self.scope_dialog.setWindowTitle(title)
        detail = [title]
        if scope.get("status") != "unavailable":
            detail.append("符合判据 {} 条，候选 {} 条。".format(scope["matched"], scope["candidate"]))
        self.scope_text.setPlainText("\n\n".join(detail + reasons))
        self.scope_dialog.show()
        self.scope_dialog.raise_()
        self.scope_dialog.activateWindow()

    def _label_mode_changed(self, _index):
        if self.result is not None:
            try:
                bridge.set_label_mode(self.result, self.label_mode.currentData())
            except Exception as error:
                self._notice("无法调整残基标签 · " + str(error))

    def _focus_display_changed(self, *_):
        self.focus_radius.setEnabled(self.focus_mode.currentData() == "local")
        if self.result is not None and not self._source_stale:
            try:
                notice = bridge.configure_focus(self.result, mode=self.focus_mode.currentData(),
                                                radius=self.focus_radius.value(),
                                                lock_camera=self.lock_camera.isChecked(),
                                                atom_labels=self.atom_label_mode.currentData())
                if notice:
                    self._notice(notice)
            except Exception as error:
                options = bridge.focus_options(self.result)
                for control, value in ((self.focus_mode, options["mode"]),
                                       (self.focus_radius, options["radius"]),
                                       (self.lock_camera, options["lock_camera"]),
                                       (self.atom_label_mode, options["atom_labels"])):
                    blocked = control.blockSignals(True)
                    if control in (self.focus_mode, self.atom_label_mode):
                        control.setCurrentIndex(control.findData(value))
                    elif control is self.focus_radius:
                        control.setValue(value)
                    else:
                        control.setChecked(value)
                    control.blockSignals(blocked)
                self.focus_radius.setEnabled(options["mode"] == "local")
                self._notice("无法调整局部展示 · " + str(error))

    def _line_width_changed(self, radius):
        if self.result is not None:
            try:
                bridge.set_line_width(self.result, radius)
            except Exception as error:
                self._notice("无法调整指示线 · " + str(error))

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
        self.residue_search.blockSignals(True)
        self.residue_search.clear()
        self.residue_search.blockSignals(False)
        self.selection_scope = self._selection_indices = None
        self.selection_bar.hide()
        self.show_all_types()

    def _set_type_visibility(self, kind, visible):
        try:
            bridge.set_visible(self.result, kind, visible)
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, "三维标注", str(error))

    def _set_evidence(self, indices, current=None, parent=False):
        self._pair_selected = bool(parent and indices)
        self.active_indices = list(indices)
        if self.active_indices and current not in self.active_indices:
            current = min(self.active_indices, key=lambda i: self.result["interactions"][i]["distance"])
        self.current_index = current if self.active_indices else None
        panels = [self.detail, self.summary_detail]
        if self.review_dialog is not None:
            panels.append(self.review_detail)
            self.review_list.blockSignals(True)
            self.review_list.setCurrentRow(self.visible_indices.index(current)
                                           if current in self.visible_indices else -1)
            self.review_list.blockSignals(False)
            self.review_locate.setEnabled(bool(indices))
        for panel in panels:
            if self.active_indices:
                panel.show_rows(self.result, self.active_indices, current)
            else:
                panel.clear()
        opened = bool(self.active_indices)
        title = "几何证据"
        if opened:
            row = self.result["interactions"][self.current_index]
            title = ("候选" if row["status"] == "candidate" else "") + KINDS[row["type"]][0] + " · 几何证据"
            if self._pair_selected and len(self.active_indices) > 1:
                title = "残基对 · {} 条接触".format(len(self.active_indices))
        self.evidence_title.setText(title)
        self.evidence_card.setMaximumHeight(16777215)
        self.locate.setVisible(opened)
        self.enlarge.setEnabled(opened)
        self.collapse_evidence.setVisible(opened)
        self.collapse_evidence.setText("详情" if self._evidence_collapsed else "收起")
        self.collapse_evidence.setToolTip("展开完整几何证据" if self._evidence_collapsed else "返回紧凑证据摘要")
        self.collapse_evidence.setAccessibleName(self.collapse_evidence.toolTip())
        self.copy_button.setVisible(opened)
        self.summary_detail.setVisible(opened and self._evidence_collapsed)
        self.detail.setVisible(opened and not self._evidence_collapsed)
        self.evidence_hint.hide()
        self.evidence_zone.setVisible(opened)
        self.evidence_zone.setMinimumHeight(0)
        self.evidence_zone.setMaximumHeight(16777215)
        if opened:
            self.reflow.start(0)
        self._update_locate_buttons()

    def _current_key(self):
        if self.current_index is None:
            return None
        if self._pair_selected:
            row = self.result["interactions"][self.current_index]
            return ("pair", row["a_residue"], row["b_residue"])
        if len(self.active_indices) > 1:
            return ("contacts", tuple(sorted(self.active_indices)))
        return ("contact", self.current_index)

    def _sync_focus_selection(self):
        if self._overview is None:
            return
        if not self.active_indices:
            self._return_to_overview()
            return
        members = tuple(sorted(self.active_indices))
        if members != self._focused_indices:
            self._locate(toggle=False, move_camera=False)
        else:
            self._focused_key = self._current_key()
            self._focused_index = self.current_index
            self._update_locate_buttons()

    def _update_locate_buttons(self):
        can_return = self._overview is not None and self._focused_key == self._current_key()
        self.locate.setText("返回" if can_return else "定位")
        self.locate.setAccessibleName("返回总览" if can_return else "三维定位")
        self.locate.setToolTip("恢复定位前的三维视角" if can_return else "在三维视窗中定位当前接触")
        if self._source_stale:
            self.locate.setToolTip("结构已变化，旧快照无法用于三维定位。请重新分析。")
        self.locate.setIcon(line_icon("return", self.theme.values["text"]) if can_return else QtGui.QIcon())
        self.locate.setEnabled(not self._source_stale and not self._busy)
        if self.review_dialog is not None:
            self.review_locate.setText("返回原视图" if can_return else "在三维中定位")
            self.review_locate.setEnabled(bool(self.active_indices) and not self._source_stale and not self._busy)

    def _return_to_overview(self):
        if self._overview is None:
            return
        view, state = self._overview
        try:
            if cmd.get_state() != state:
                cmd.set("state", state)
            cmd.set_view(view, animate=0)
        except Exception as error:
            self._notice("恢复原视图时遇到问题 · " + str(error))
        try:
            bridge.clear_focus(self.result)
        except Exception as error:
            self._notice("清理定位标注时遇到问题 · " + str(error))
        finally:
            self._overview = self._focused_key = self._focused_index = None
            self._focused_indices = ()
            self._detach_focus_render()
            self.display_timer.setInterval(450)
            self._update_locate_buttons()
            self._remember_workspace_action()

    def locate_current(self):
        self._locate(toggle=True)

    def _locate(self, toggle, *, move_camera=True):
        if not self.active_indices or self.result is None or self._busy:
            return
        if not self._check_structure(force=True):
            return
        try:
            key = self._current_key()
            if toggle and self._focused_key == key:
                self._return_to_overview()
                return
            origin = self._overview or (cmd.get_view(), cmd.get_state())
            bridge.configure_focus(self.result, mode=self.focus_mode.currentData(),
                                   radius=self.focus_radius.value(),
                                   lock_camera=self.lock_camera.isChecked(),
                                   atom_labels=self.atom_label_mode.currentData(), refresh=False)
            notice = bridge.focus(self.result, self.current_index, indices=self.active_indices,
                                  move_camera=move_camera)
            self._overview = origin
            self._focused_key = key
            self._focused_index = self.current_index
            self._focused_indices = tuple(sorted(self.active_indices))
            self._attach_focus_render()
            self.display_timer.setInterval(150)
            self._update_locate_buttons()
            if notice:
                self._notice(notice)
            self._remember_workspace_action()
        except Exception as error:
            self._notice("三维定位提示 · " + str(error))

    def _choose_evidence(self, index):
        self._set_evidence([index], index)
        if self.tabs.currentWidget() is self.summary:
            self.summary.select_source(index, as_pair=False)
        if self.tabs.currentWidget() is self.interaction_map:
            self.interaction_map.select_source(index, as_pair=False)
        if self.tabs.currentWidget() is self.ligand_diagram:
            self.ligand_diagram.select_source(index, as_pair=False)
        self._locate(toggle=False)

    def _fill_review_list(self):
        self.review_list.blockSignals(True)
        try:
            self.review_list.clear()
            for i in self.visible_indices:
                row = self.result["interactions"][i]
                kind = KINDS[row["type"]][0]
                text = "{} ↔ {}\n{}{}   {:.2f} Å".format(
                    _short_residue(row["a_residue"]), _short_residue(row["b_residue"]),
                    "候选" if row["status"] == "candidate" else "", kind, row["distance"])
                item = QtWidgets.QListWidgetItem(text)
                icon = QtGui.QPixmap(7, 7)
                icon.fill(QtGui.QColor(self.theme.values["muted"]))
                item.setIcon(QtGui.QIcon(icon))
                item.setToolTip(row["a_residue"] + " ↔ " + row["b_residue"])
                self.review_list.addItem(item)
        finally:
            self.review_list.blockSignals(False)

    def _review_changed(self, position, toggle=False):
        if not 0 <= position < len(self.visible_indices):
            return
        index = self.visible_indices[position]
        if self.tabs.currentWidget() is self.contacts:
            self.contacts.blockSignals(True)
            self.contacts.setCurrentCell(position, 0)
            self.contacts.blockSignals(False)
        else:
            self.tabs.blockSignals(True)
            self.tabs.setCurrentWidget(self.summary)
            self.tabs.blockSignals(False)
            self.summary.select_source(index)
        self._set_evidence([index], index)
        self._locate(toggle)

    def open_review(self):
        if not self.active_indices:
            return
        if self.review_dialog is None:
            self.review_dialog = QtWidgets.QDialog(self)
            self.review_dialog.setObjectName("iiReview")
            self.review_dialog.setWindowTitle("相互作用 · 证据审阅")
            self.review_dialog.resize(830, 590)
            layout = QtWidgets.QVBoxLayout(self.review_dialog)
            self.review_list = QtWidgets.QListWidget()
            self.review_list.setObjectName("iiReviewList")
            self.review_list.setAccessibleName("已筛选接触")
            self.review_detail = EvidencePanel(self.review_dialog)
            self.review_detail.set_theme(self.theme)
            self.review_detail.row_changed.connect(self._choose_evidence)
            self._navigation.append(_RowNavigation(self.review_list, self._review_changed))
            split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
            split.setChildrenCollapsible(False)
            split.addWidget(self.review_list)
            split.addWidget(self.review_detail)
            split.setSizes([235, 530])
            layout.addWidget(split)
            self.review_locate = QtWidgets.QPushButton("在三维中定位")
            self.review_locate.setObjectName("iiRun")
            self.review_locate.clicked.connect(self.locate_current)
            layout.addWidget(self.review_locate, 0, QtCore.Qt.AlignRight)
            self._fill_review_list()
        self._set_evidence(self.active_indices, self.current_index, self._pair_selected)
        self.review_dialog.show()
        self.review_dialog.raise_()
        self.review_dialog.activateWindow()

    def _select_contact(self, row, toggle):
        if self.tabs.currentWidget() is self.contacts and 0 <= row < len(self.visible_indices):
            self._set_evidence([self.visible_indices[row]])
            self._locate(toggle)

    def contact_clicked(self, row, _col):
        self._select_contact(row, True)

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
        self.view_actions[page].setChecked(True)
        self.view_navigation.set_current({self.summary: "pair", self.contacts: "contact",
                                          self.interaction_map: "map", self.ligand_diagram: "ligand",
                                          self.warnings: "warnings"}[page])
        if page is self.contacts and current in self.visible_indices:
            self.contacts.blockSignals(True)
            self.contacts.setCurrentCell(self.visible_indices.index(current), 0)
            self.contacts.blockSignals(False)
        if page is self.summary:
            if current in self.visible_indices:
                self.summary.select_source(current, as_pair=self._pair_selected)
            indices, source, parent = self.summary.current_target()
            self._set_evidence(indices, current if parent else source, parent)
        elif page is self.contacts and 0 <= self.contacts.currentRow() < len(self.visible_indices):
            self._set_evidence([self.visible_indices[self.contacts.currentRow()]])
        elif page in (self.interaction_map, self.ligand_diagram):
            diagram = page
            if page is self.ligand_diagram:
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
        self._sync_focus_selection()
        if self.result is not None:
            self.refresh_results()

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
            QtWidgets.QMessageBox.warning(self, "无法清除标注", str(error))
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

    def _reset_result_ui(self):
        self._diagram_export_pending = None
        self.result = None
        self._source_guard = None
        self._source_stale = False
        self._stale_reason = ""
        self._notice_message = ""
        self._progress_visible = False
        self._dirty_changed = False
        self.filter_summary.set_summary("")
        self._show_results(False)
        self.selection_scope = self._selection_indices = None
        self.selection_bar.hide()
        self.selection_action.setEnabled(False)
        self.selection_button.setEnabled(False)
        self.atom_details.setEnabled(False)
        self.status_button.setEnabled(False)
        self.status_button.setText("结构提示")
        self.warning_action.setEnabled(False)
        if self.atom_filter_dialog is not None:
            self.atom_filter_dialog.close()
        self._reset_evidence_filter()
        if self.scope_dialog is not None:
            self.scope_dialog.close()
        self.visible_indices = []
        if self.review_dialog is not None:
            self._fill_review_list()
            self.review_dialog.close()
        _fill(self.contacts, [])
        self.summary.set_rows(None, [])
        self.interaction_map.set_rows(None, [])
        self.ligand_diagram.set_rows(None, [])
        self.warnings.clear()
        self.residue_search.clear()
        self.residue_search.setEnabled(False)
        for page, title in ((self.summary, "残基对"), (self.contacts, "接触"),
                            (self.warnings, "提示"), (self.interaction_map, "二维关系图"),
                            (self.ligand_diagram, "配体结构图")):
            self.tabs.setTabText(self.tabs.indexOf(page), title)
        self.cards.show_result(None)
        self._set_evidence([])
        self.source_row.hide()
        self.change_targets.setChecked(False)
        self._edit_targets(True)
        self.run_button.setText("分析")
        self._sync_status()
        self.result_label.clear()
        self.view_actions[self.summary].setChecked(True)
        self.view_navigation.set_current("pair")
        self.tabs.setCurrentWidget(self.summary)
        self.clean.setEnabled(False)
        self._export_menu_state = None
        self.save.setText("导出")
        self.save.setEnabled(False)

    def export_scene(self, _checked=False):
        if self.result is None or not self._check_structure(force=True):
            return
        from .scene_export import SceneExportDialog
        if self.scene_export_dialog is not None:
            self.scene_export_dialog.close()
        self.scene_export_dialog = SceneExportDialog(
            self.result, parent=self, visible_indices=None)
        if hasattr(self.scene_export_dialog, "set_theme"):
            self.scene_export_dialog.set_theme(self.theme)
        self.scene_export_dialog.show()
        self.scene_export_dialog.raise_()
        self.scene_export_dialog.activateWindow()

    def export_ligand_diagram(self, _checked=False):
        if self.result is None or not self.visible_indices:
            return
        if self.ligand_diagram.has_active_drag():
            self._notice("请先完成当前拖动，再打开二维出图预览。")
            return
        self.tabs.setCurrentWidget(self.ligand_diagram)
        self.ligand_diagram.ensure_layout()
        if self.ligand_diagram._layout_job_key is not None:
            self._diagram_export_pending = (id(self.result), tuple(self.visible_indices))
            self._notice("正在排布二维结构图，完成后打开出图预览。")
            return
        self._diagram_export_pending = None
        if hasattr(self.ligand_diagram, "has_diagram") and not self.ligand_diagram.has_diagram():
            self._notice("当前目标没有可绘制的小分子或多肽结构；请检查目标选区。")
            return
        try:
            from .diagram_export import DiagramExportDialog
            dialog = DiagramExportDialog(self.ligand_diagram, parent=self, theme=self.theme)
        except Exception as error:
            self._notice("无法打开二维出图预览 · " + str(error))
            return
        if self.diagram_export_dialog is not None:
            self.diagram_export_dialog.close()
            self.diagram_export_dialog.deleteLater()
        self.diagram_export_dialog = dialog
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()

    def _complete_diagram_export(self):
        token = self._diagram_export_pending
        if token is None:
            return
        self._diagram_export_pending = None
        if (token == (id(self.result), tuple(self.visible_indices))
                and self.tabs.currentWidget() is self.ligand_diagram):
            self.export_ligand_diagram()

    def export_map(self, _checked=False):
        if self.result is None or not self.visible_indices:
            return
        self._check_structure(force=True)
        dialog = QtWidgets.QFileDialog(self, "导出二维关系图（当前筛选）")
        dialog.setAcceptMode(QtWidgets.QFileDialog.AcceptSave)
        dialog.setNameFilter("PNG 图片 (*.png)")
        dialog.setDefaultSuffix("png")
        dialog.selectFile(suggested_export_stem(self.result, stale=self._source_stale, map_image=True) + ".png")
        if not dialog.exec_():
            return
        self._check_structure(force=True)
        try:
            filename = Path(dialog.selectedFiles()[0])
            if filename.suffix.lower() != ".png":
                raise ValueError("请选择扩展名为 .png 的文件。")
            if not self.interaction_map.export_image(str(filename)):
                raise ValueError("无法写入二维关系图。")
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, "导出失败", str(error))
            return
        self.save.setToolTip(str(filename))
        QtWidgets.QToolTip.showText(self.save.mapToGlobal(QtCore.QPoint(0, -8)),
                                   "已导出二维关系图\n" + filename.name,
                                   self.save, QtCore.QRect(), 3500)

    def export(self, extension, filtered=False, csv_mode="concise"):
        if self.result is None:
            return
        self._check_structure(force=True)
        file_filter = (("CSV 完整表格 (*.csv)" if csv_mode == "detailed" else "CSV 简洁表格 (*.csv)")
                       if extension == "csv" else "JSON 完整结果 (*.json)")
        # Let Qt apply the selected extension before it asks about overwriting.
        dialog = QtWidgets.QFileDialog(self, "导出当前筛选" if filtered else "导出全部结果")
        dialog.setAcceptMode(QtWidgets.QFileDialog.AcceptSave)
        dialog.setNameFilter(file_filter)
        dialog.setDefaultSuffix(extension)
        stem = suggested_export_stem(self.result, filtered=filtered, stale=self._source_stale)
        if extension == "csv" and csv_mode == "detailed":
            stem += "_full"
        dialog.selectFile(stem + "." + extension)
        if not dialog.exec_():
            return
        self._check_structure(force=True)
        try:
            filename = Path(dialog.selectedFiles()[0])
            if filename.suffix.lower() != "." + extension:
                raise ValueError("请选择扩展名为 .{} 的文件。".format(extension))
            data = self.result
            if filtered:
                data = filtered_result(data, self.visible_indices, self.residue_search.text().strip(),
                                       [k for k, button in self.filters.items() if button.isChecked()],
                                       self.evidence_filter_state(), self.selection_scope)
            export_result(data, filename, csv_mode=csv_mode)
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, "导出失败", str(error))
            return
        self.save.setToolTip(str(filename))
        message = "已导出 {} 条记录\n{}".format(len(data["interactions"]), filename.name)
        QtWidgets.QToolTip.showText(self.save.mapToGlobal(QtCore.QPoint(0, -8)), message,
                                   self.save, QtCore.QRect(), 3500)


def show_dialog():
    from .dock import present_panel
    global _window
    _window = present_panel(Inspector)
    return _window

