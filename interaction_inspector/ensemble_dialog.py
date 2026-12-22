"""Multi-state PyMOL contact analysis with cancellable per-state snapshots."""
from math import ceil
from pathlib import Path
from time import monotonic
import re
import weakref
from pymol import cmd
from .qt_compat import QtCore, QtGui, QtWidgets
from . import bridge
from .ensemble_job import EnsembleJob
from .ensemble import export_ensemble
from .ensemble_tables import VirtualHeatmapTable, FrameStatusTable
from .ensemble_chart_data import (
    KINDS as KIND_ORDER, TYPE_NAMES as KINDS, active_frame_summary,
    build_chart_data, contact_metrics, export_contact_distances, kind_color, project_chart_data,
)
from .stage_controls import EnsembleHotspotController
from .ensemble_charts import EnsembleReportCanvas
from .ensemble_widgets import (
    DistanceEvolutionPanel, FrequencyBarDelegate, NumericTableItem, TypeBadgeDelegate,
    _FREQ_ROLE, _KIND_ROLE, _ROW_ROLE, _STATUS_ROLE,
)
from .trajectory_reader import TrajectoryReader
from .theme import PluginTheme, PANEL_STYLE, host_background
from .controls import (install_control_style, ChevronSpinBox, ChevronDoubleSpinBox,
                       TargetComboBox, ActionButton, line_icon)
from .fluent import install_fluent
from .i18n import is_default_language, is_live_retranslating, retranslate_widget_tree
from .ui_widgets import _VirtualTableModel, _VirtualTableWidget, _color_brush


SHORT_KIND_LABELS = {
    'hbond': '氢键',
    'hydrophobic': '疏水',
    'salt_bridge': '盐桥',
    'pi_stacking': 'π–π',
    'cation_pi': '阳–π',
    'water_bridge': '水桥',
    'halogen_bond': '卤键',
    'metal_coordination': '金属',
}


class _EnsembleContactsModel(_VirtualTableModel):
    """Virtual table model for EnsembleDialog.contacts with precomputed row tuples."""

    def __init__(self, headers, parent=None):
        super().__init__(headers, parent)
        self._rows = []

    def _row_count(self):
        return len(self._rows)

    def clear_rows(self):
        if not self._rows and not self._extra:
            return
        self.beginResetModel()
        self._rows = []
        self._extra.clear()
        self.endResetModel()

    def set_rows(self, display_rows, theme=None):
        self.beginResetModel()
        if theme is not None:
            self._theme = theme
        built = []
        for row in display_rows:
            metrics = contact_metrics(row)
            run_frac = metrics['max_run_fraction']
            run_text = '{} ({:.0%})'.format(metrics['max_run'], run_frac) if run_frac is not None else '—'
            mean_val = metrics['mean']
            mean_txt = '{:.2f} ± {:.2f}'.format(mean_val, metrics['std']) if mean_val is not None else '—'
            cells = (
                _residue(row['a_residue']),
                _residue(row['b_residue']),
                KINDS.get(row['type'], row['type']),
                '候选' if row['status'] == 'candidate' else '满足规则',
                '{}/{}'.format(row['frames_present'], row['valid_frames']),
                '{:.1%}'.format(row['frequency']),
                run_text,
                '{:.2f}'.format(row['minimum']),
                '{:.2f}'.format(row['median']),
                mean_txt,
                '{:.2f}'.format(row['maximum']),
            )
            sort_keys = (
                cells[0], cells[1], cells[2], cells[3],
                float(row['frames_present']),
                float(row['frequency']),
                float(metrics['max_run']),
                float(row['minimum']),
                float(row['median']),
                float(mean_val if mean_val is not None else 0.0),
                float(row['maximum']),
            )
            built.append((row, cells, sort_keys))
        self._rows = built
        self._extra.clear()
        self.endResetModel()

    def _cell_data(self, row, col, role):
        key_extra = (row, col, int(role))
        if key_extra in self._extra:
            return self._extra[key_extra]
        src_row, cells, _sort_keys = self._rows[row]
        if role == _ROW_ROLE and col == 0:
            return src_row
        if role == _KIND_ROLE and col in (2, 5):
            return src_row['type']
        if role == _FREQ_ROLE and col == 5:
            return src_row['frequency']
        if role == _STATUS_ROLE and col == 5:
            return src_row['status']
        if role == QtCore.Qt.DisplayRole:
            from .i18n import tr
            val = cells[col]
            return val if col in (4, 5, 7, 8, 9, 10) else tr(val)
        if role == QtCore.Qt.ForegroundRole and col == 3 and src_row['status'] == 'candidate' and self._theme is not None:
            return _color_brush(self._theme.values['warn'])
        if role == QtCore.Qt.TextAlignmentRole and col in (4, 6, 7, 8, 9, 10):
            return int(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        return None

    def sort(self, column, order=QtCore.Qt.AscendingOrder):
        if column < 0 or column >= len(self._headers) or not self._rows:
            return
        reverse = (order == QtCore.Qt.DescendingOrder)
        self.layoutAboutToBeChanged.emit()
        self._rows.sort(key=lambda item: item[2][column], reverse=reverse)
        self._extra.clear()
        self.layoutChanged.emit()


def _table(columns):
    model = _EnsembleContactsModel(columns)
    table = _VirtualTableWidget(model)
    model.setParent(table)
    table.verticalHeader().setDefaultSectionSize(30)
    header = table.horizontalHeader()
    header_style = QtWidgets.QStyleFactory.create('Fusion')
    header_style.setParent(header)
    header.setStyle(header_style)
    header.setStretchLastSection(False)
    return table


def _residue(key):
    return '{} {} · {}链'.format(key[4], key[3], key[2] or '空')


def _residue_search_blob(row):
    a = row['a_residue']
    b = row['b_residue']
    return ' '.join((
        str(a[2]), str(a[3]), str(a[4]), '{}:{} {}'.format(a[2], a[4], a[3]), '{}:{}'.format(a[2], a[3]),
        str(b[2]), str(b[3]), str(b[4]), '{}:{} {}'.format(b[2], b[4], b[3]), '{}:{}'.format(b[2], b[3]),
        KINDS.get(row['type'], row['type']),
    )).lower()


def _selection_caption(selection):
    """Present common object/chain expressions without changing their meaning."""
    parts = []
    for word in ('model', 'chain', 'resn', 'resi'):
        match = re.search(r'\b'+word+r'\s+(?:"([^"]*)"|\'([^\']*)\'|([^\s()]+))', selection)
        if match:
            value = next((item for item in match.groups() if item is not None), '')
            if word == 'chain':
                value = (value or '空')+' 链'
            elif word == 'resi':
                value = '区域 '+value
            parts.append(value)
    if parts and not re.search(r'\b(?:resn|resi)\s+', selection):
        if re.search(r'\bnot\s+polymer\.protein\b', selection):
            parts.append('非蛋白选区')
        elif re.search(r'\bpolymer\.protein\b', selection):
            parts.append('蛋白')
    caption = ' · '.join(parts) if parts else selection
    return caption if len(caption) <= 80 else caption[:77]+'…'


class _HotspotColorBar(QtWidgets.QWidget):
    """Compact horizontal gradient legend matching PyMOL's 3D hotspot palette."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFixedSize(164, 12)

    def paintEvent(self, event):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing, True)
        rect = QtCore.QRectF(0.5, 1.0, self.width() - 1.0, self.height() - 2.0)
        grad = QtGui.QLinearGradient(rect.left(), 0, rect.right(), 0)
        grad.setColorAt(0.00, QtGui.QColor('#f4f2a8'))  # paleyellow (~10%)
        grad.setColorAt(0.45, QtGui.QColor('#ffd029'))  # yellow (~50%)
        grad.setColorAt(0.75, QtGui.QColor('#ff7b1c'))  # orange (~80%)
        grad.setColorAt(1.00, QtGui.QColor('#e81e1e'))  # crimson red (100%)
        p.setPen(QtCore.Qt.NoPen)
        p.setBrush(grad)
        p.drawRoundedRect(rect, 5.0, 5.0)
        p.end()


class EnsembleDialog(QtWidgets.QDialog):
    """The caller handles frame_requested by obtaining a fresh source guard.

    Payload includes state, original contact index, pair and frozen signature.
    This dialog itself never changes the current PyMOL frame or source object.
    """
    frame_requested = QtCore.Signal(object)

    def __init__(self, parent=None, selection_a='', selection_b='', settings=None,
                 water_selection=None, overlap_mode='auto', theme=None):
        super().__init__(parent)
        self.setObjectName('iiSettings')
        self.setWindowTitle('多构象接触统计')
        self.setModal(False)
        self.resize(1280, 860)
        self.setMinimumSize(720, 480)
        self.selection_a, self.selection_b = str(selection_a), str(selection_b)
        self.settings = dict(settings or {})
        self.water_selection, self.overlap_mode = water_selection, overlap_mode
        self.records, self.statistics = [], None
        self._job, self._prepared = None, None
        self._search_backend = 'auto'
        self._guards = []
        self._reader = None
        self._feed_index = self._processed = 0
        self._validation_items = []
        self._phase, self._abort_validation = 'idle', False
        self._abort_aggregation = False
        self._last_update = 0.
        self._validation_timer = QtCore.QTimer(self)
        self._validation_timer.setSingleShot(True)
        self._validation_timer.timeout.connect(self._validate_next)
        owner = weakref.ref(self)
        def cleanup(*_):
            current = owner()
            if current is not None:
                current._closing = current._cancel_requested = True
                if current._job is not None:
                    current._job.close()
                current._release_guards()
        self.destroyed.connect(cleanup)
        self._busy = self._closing = self._cancel_requested = False
        self._index = -1
        self._validation_index = 0
        self._display_rows = []
        self._chart_model_key = None
        self._chart_model = None
        self._chart_base_key = self._chart_base_model = None
        self._elapsed_seconds = None
        self._selected_contact = None
        self._detected_states = 1
        self._hotspot = EnsembleHotspotController()

        try:
            objects = set(cmd.get_object_list('('+self.selection_a+') or ('+self.selection_b+')'))
            last_state = max([cmd.count_states(name) for name in objects] or [1])
        except Exception:
            last_state = 1
        self._detected_states = last_state

        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(16, 12, 16, 12)
        outer.setSpacing(8)

        # --- Header bar: brand + title + A/B identity pills + primary actions ---
        heading = QtWidgets.QHBoxLayout()
        heading.setSpacing(8)
        dot = QtWidgets.QLabel()
        dot.setObjectName('iiBrandDot')
        heading.addWidget(dot)
        title = QtWidgets.QLabel('多构象接触统计')
        title.setObjectName('iiHeading')
        heading.addWidget(title)

        cap_a = _selection_caption(self.selection_a)
        cap_b = _selection_caption(self.selection_b)
        self.badge_a = QtWidgets.QLabel('A · {}'.format(cap_a))
        self.badge_a.setObjectName('iiA')
        self.badge_a.setTextFormat(QtCore.Qt.PlainText)
        self.badge_a.setToolTip('A：' + self.selection_a)
        self.badge_a.setMaximumWidth(240)
        self.badge_a.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Fixed)
        arrow_lbl = QtWidgets.QLabel('↔')
        arrow_lbl.setObjectName('iiMuted')
        self.badge_b = QtWidgets.QLabel('B · {}'.format(cap_b))
        self.badge_b.setObjectName('iiB')
        self.badge_b.setTextFormat(QtCore.Qt.PlainText)
        self.badge_b.setToolTip('B：' + self.selection_b)
        self.badge_b.setMaximumWidth(240)
        self.badge_b.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Fixed)
        heading.addWidget(self.badge_a)
        heading.addWidget(arrow_lbl)
        heading.addWidget(self.badge_b)
        heading.addStretch(1)

        self.target_button = ActionButton('目标详情')
        self.target_button.setCheckable(True)
        self.target_button.setAutoDefault(False)
        self.target_button.setObjectName('iiTextAction')
        heading.addWidget(self.target_button)
        self.scope_button = ActionButton('分析范围')
        self.scope_button.setCheckable(True)
        self.scope_button.setAutoDefault(False)
        heading.addWidget(self.scope_button)
        self.run_button = ActionButton('分析构象')
        self.run_button.setObjectName('iiRun')
        self.run_button.setAutoDefault(False)
        self.run_button.clicked.connect(self.run)
        self.cancel_button = ActionButton('取消')
        self.cancel_button.setAutoDefault(False)
        self.cancel_button.clicked.connect(self.cancel)
        heading.addWidget(self.run_button)
        heading.addWidget(self.cancel_button)
        outer.addLayout(heading)

        # Canonical plain-text context label kept updated for callers/accessibility
        self.context_label = QtWidgets.QLabel('A：{}  ↔  B：{}'.format(cap_a, cap_b))
        self.context_label.setTextFormat(QtCore.Qt.PlainText)
        self.context_label.setToolTip('A：{}\nB：{}'.format(self.selection_a, self.selection_b))
        self.context_label.hide()
        outer.addWidget(self.context_label)

        # --- Collapsible Target Details Drawer ---
        self.target_details = QtWidgets.QFrame()
        self.target_details.setObjectName('iiContextCard')
        details = QtWidgets.QVBoxLayout(self.target_details)
        details.setContentsMargins(10, 8, 10, 8)
        details.setSpacing(4)
        self.target_label = QtWidgets.QLabel('A：{}\nB：{}'.format(self.selection_a, self.selection_b))
        self.target_label.setTextFormat(QtCore.Qt.PlainText)
        self.target_label.setWordWrap(True)
        details.addWidget(self.target_label)
        purpose = QtWidgets.QHBoxLayout()
        purpose.setSpacing(8)
        self.purpose_label = QtWidgets.QLabel('同一体系 · 不同构象')
        self.purpose_label.setObjectName('iiStepTitle')
        self.note_label = QtWidgets.QLabel('统计已载入 state 的接触出现比例')
        self.note_label.setObjectName('iiMuted')
        self.note_label.setWordWrap(True)
        explanation = ('使用同一目标对的多个 PyMOL state；不同配体复合物请使用“配体接触对比”。\n'
                       '例如 100 个有效构象中有 80 个出现某接触，出现率为 80%；失败或不兼容构象不计入分母。\n'
                       '工具不生成新构象；静态对象读取 state 1。构象未必有时间顺序，出现率不代表亲和力。')
        for label in (self.purpose_label, self.note_label):
            label.setTextFormat(QtCore.Qt.PlainText)
            label.setToolTip(explanation)
            purpose.addWidget(label)
        purpose.addStretch(1)
        details.addLayout(purpose)
        outer.addWidget(self.target_details)
        self.target_details.hide()
        self.target_button.toggled.connect(self.target_details.setVisible)

        # --- Collapsible Scope Bar with Quick Presets ---
        self.scope_widget = QtWidgets.QFrame()
        self.scope_widget.setObjectName('iiContextCard')
        scope_layout = QtWidgets.QHBoxLayout(self.scope_widget)
        scope_layout.setContentsMargins(10, 6, 10, 6)
        scope_layout.setSpacing(8)
        for attr, text, value in (('first_state', '起始', 1), ('last_state', '终止', last_state), ('stride', '步长', 1)):
            lbl = QtWidgets.QLabel(text)
            lbl.setObjectName('iiMuted')
            scope_layout.addWidget(lbl)
            spin = ChevronSpinBox()
            spin.setRange(1, 100000)
            spin.setValue(value)
            spin.setMaximumWidth(96)
            spin.valueChanged.connect(self._update_scope_preview)
            setattr(self, attr, spin)
            scope_layout.addWidget(spin)
        self.scope_preview = QtWidgets.QLabel('')
        self.scope_preview.setObjectName('iiMuted')
        scope_layout.addWidget(self.scope_preview)
        scope_layout.addStretch(1)
        self.preset_button = QtWidgets.QToolButton()
        self.preset_button.setObjectName('iiFilterButton')
        self.preset_button.setText('采样预设')
        self.preset_button.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.preset_menu = QtWidgets.QMenu(self.preset_button)
        self.preset_menu.addAction('全部构象（步长 1）', lambda: self._apply_scope_preset('all'))
        self.preset_menu.addAction('前 100 构象（快速预览）', lambda: self._apply_scope_preset('first100'))
        self.preset_menu.addAction('均匀采样约 100 帧', lambda: self._apply_scope_preset('sample100'))
        self.preset_menu.addAction('均匀采样约 200 帧', lambda: self._apply_scope_preset('sample200'))
        self.preset_button.setMenu(self.preset_menu)
        scope_layout.addWidget(self.preset_button)
        outer.addWidget(self.scope_widget)
        self.scope_button.toggled.connect(self.scope_widget.setVisible)
        self.scope_button.setChecked(True)
        self._update_scope_preview()

        # --- 4 KPI Summary Cards ---
        kpi_row = QtWidgets.QHBoxLayout()
        kpi_row.setSpacing(8)
        self.kpi_values = {}
        self.kpi_subs = {}
        self._kpi_cards = []
        kpi_specs = (
            ('valid', '有效构象 / 采样总数', 'ok', '待分析'),
            ('groups', '筛选接触组 / 总计', 'accent', '按残基对 × 类型 × 证据'),
            ('stable', '高频稳定接触（≥ 50%）', 'side_a', '尚未统计'),
            ('active', '每帧活跃接触（Mean ± SD）', 'text', '尚未统计'),
        )
        for key, caption, role, sub_default in kpi_specs:
            card = QtWidgets.QFrame()
            card.setObjectName('iiKpiCard')
            card.setMinimumWidth(0)
            cl = QtWidgets.QVBoxLayout(card)
            cl.setContentsMargins(10, 7, 10, 7)
            cl.setSpacing(2)
            lbl = QtWidgets.QLabel(caption)
            lbl.setObjectName('iiKpiLabel')
            lbl.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
            val_row = QtWidgets.QHBoxLayout()
            val_row.setContentsMargins(0, 0, 0, 0)
            val_row.setSpacing(6)
            val = QtWidgets.QLabel('—')
            val.setObjectName('iiKpiValue_' + role)
            val.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
            val_row.addWidget(val, 1)
            if key == 'valid':
                self.na_jump_button = QtWidgets.QPushButton('')
                self.na_jump_button.setObjectName('iiWarnPill')
                self.na_jump_button.setProperty('hasWarnings', True)
                self.na_jump_button.setToolTip('点击查看异常 NA 构象详情')
                self.na_jump_button.clicked.connect(self._jump_to_invalid_frames)
                self.na_jump_button.hide()
                val_row.addWidget(self.na_jump_button)
            sub = QtWidgets.QLabel(sub_default)
            sub.setObjectName('iiKpiSub')
            sub.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
            cl.addWidget(lbl)
            cl.addLayout(val_row)
            cl.addWidget(sub)
            kpi_row.addWidget(card, 1)
            self.kpi_values[key] = val
            self.kpi_subs[key] = sub
            self._kpi_cards.append(card)
        outer.addLayout(kpi_row)

        # --- Slim Progress Bar + Status Line ---
        self.progress = QtWidgets.QProgressBar()
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        outer.addWidget(self.progress)

        status_row = QtWidgets.QHBoxLayout()
        status_row.setSpacing(10)
        self.summary = QtWidgets.QLabel('尚未运行')
        self.summary.setObjectName('iiMuted')
        self.summary.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Fixed)
        self.message = QtWidgets.QLabel(
            '当前目标仅检测到 1 个 state；载入多个构象后可统计出现比例。' if last_state <= 1 else
            '已检测到 {} 个 state；按残基对、类型和证据统计，失败或不兼容构象记为 NA。'.format(last_state))
        self.message.setObjectName('iiMuted')
        self.message.setToolTip('按残基对、相互作用类型和证据状态统计；失败或原子不匹配的构象记为 NA，不计入有效构象数。')
        self.message.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        status_row.addWidget(self.summary)
        status_row.addWidget(self.message, 1)
        outer.addLayout(status_row)

        # --- Global Shared Filter Bar (drives ALL 4 tabs simultaneously) ---
        self.filter_frame = QtWidgets.QFrame()
        self.filter_frame.setObjectName('iiGlobalFilterBar')
        fbar = QtWidgets.QHBoxLayout(self.filter_frame)
        fbar.setContentsMargins(8, 5, 8, 5)
        fbar.setSpacing(6)

        self.residue_search = QtWidgets.QLineEdit()
        self.residue_search.setObjectName('iiSearchEdit')
        self.residue_search.setPlaceholderText('搜索残基 / 链（如 TYR、A:60）…')
        self.residue_search.setClearButtonEnabled(True)
        self.residue_search.setMinimumWidth(90)
        self.residue_search.textChanged.connect(self._on_filter_changed)
        fbar.addWidget(self.residue_search, 1)

        self.type_filters = {}
        for kind in KIND_ORDER:
            btn = QtWidgets.QPushButton(SHORT_KIND_LABELS[kind])
            btn.setObjectName('iiTypeChip')
            btn.setCheckable(True)
            btn.setChecked(True)
            btn.setProperty('kind', kind)
            btn.setToolTip('显示 / 隐藏{}接触'.format(KINDS[kind]))
            btn.toggled.connect(self._on_filter_changed)
            fbar.addWidget(btn)
            self.type_filters[kind] = btn

        self.evidence_filter = TargetComboBox()
        self.evidence_filter.addItem('全部证据', 'all')
        self.evidence_filter.addItem('仅符合判据', 'matched')
        self.evidence_filter.addItem('仅候选', 'candidate')
        self.evidence_filter.setMinimumWidth(112)
        self.evidence_filter.setMaximumWidth(148)
        self.evidence_filter.setToolTip('按证据状态筛选所有视图')
        self.evidence_filter.currentIndexChanged.connect(self._on_filter_changed)
        fbar.addWidget(self.evidence_filter)

        freq_lbl = QtWidgets.QLabel('≥')
        freq_lbl.setObjectName('iiMuted')
        fbar.addWidget(freq_lbl)
        self.minimum_frequency = ChevronDoubleSpinBox()
        self.minimum_frequency.setRange(0, 100)
        self.minimum_frequency.setSuffix(' %')
        self.minimum_frequency.setDecimals(1)
        self.minimum_frequency.setMinimumWidth(68)
        self.minimum_frequency.setMaximumWidth(86)
        self.minimum_frequency.setKeyboardTracking(False)
        self.minimum_frequency.setToolTip('全局最小出现率阈值，同步应用于画板、统计表和热图')
        self.minimum_frequency.valueChanged.connect(self._on_filter_changed)
        fbar.addWidget(self.minimum_frequency)

        self.reset_filter_button = QtWidgets.QPushButton('重置')
        self.reset_filter_button.setObjectName('iiTextAction')
        self.reset_filter_button.setToolTip('清除所有筛选条件')
        self.reset_filter_button.setEnabled(False)
        self.reset_filter_button.clicked.connect(self.reset_filters)
        fbar.addWidget(self.reset_filter_button)
        outer.addWidget(self.filter_frame)

        # --- 4-Tab Workbench ---
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setObjectName('iiResultPages')

        # Tab 0: 汇报画板 (Left: Wide Report Canvas | Right: Distance Drawer + Chart Options)
        self.chart_tab = QtWidgets.QWidget()
        chart_layout = QtWidgets.QHBoxLayout(self.chart_tab)
        chart_layout.setContentsMargins(0, 8, 0, 0)
        chart_layout.setSpacing(12)

        self.report_scroll = QtWidgets.QScrollArea()
        self.report_scroll.setObjectName('iiReportPreviewScroll')
        self.report_scroll.viewport().setObjectName('iiReportPreviewViewport')
        self.report_scroll.setWidgetResizable(True)
        self.report_scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.report_canvas = EnsembleReportCanvas()
        self.report_canvas.contact_requested.connect(self._activate_report_cell)
        self.report_canvas.row_selected.connect(self._select_report_row)
        self.report_canvas.frame_double_clicked.connect(self._jump_to_state_index)
        self.report_scroll.setWidget(self.report_canvas)
        chart_layout.addWidget(self.report_scroll, 1)

        self.chart_options_scroll = QtWidgets.QScrollArea()
        self.chart_options_scroll.setObjectName('iiReportOptionsScroll')
        self.chart_options_scroll.viewport().setObjectName('iiReportOptionsViewport')
        self.chart_options_scroll.setWidgetResizable(True)
        self.chart_options_scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.chart_options_scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.chart_options_scroll.setMinimumWidth(215)
        self.chart_options_scroll.setMaximumWidth(296)

        options_widget = self.chart_options = QtWidgets.QWidget()
        options_widget.setObjectName('iiReportOptions')
        options_widget.setMinimumWidth(0)
        options_widget.setAttribute(QtCore.Qt.WA_StyledBackground, True)
        options_layout = QtWidgets.QVBoxLayout(options_widget)
        # Keep top margin >= 6px so top edge remains pure base surface for theme checks,
        # and generous right margin so vertical scrollbar never overlaps controls.
        options_layout.setContentsMargins(10, 6, 14, 10)
        options_layout.setSpacing(8)

        self.distance_panel = DistanceEvolutionPanel()
        self.distance_panel.occurrence_requested.connect(self._emit_contact)
        self.distance_panel.export_requested.connect(self.export_selected_contact_csv)
        options_layout.addWidget(self.distance_panel)

        sep = QtWidgets.QFrame()
        sep.setFrameShape(QtWidgets.QFrame.HLine)
        sep.setObjectName('iiSectionDivider')
        options_layout.addWidget(sep)

        def section(text):
            label = QtWidgets.QLabel(text)
            label.setObjectName('iiStepTitle')
            options_layout.addWidget(label)

        section('图表组合')
        for attr, text, checked in (
            ('chart_count_check', '接触数量变化', True),
            ('chart_ranking_check', '高频接触排行', True),
            ('chart_timeline_check', '接触出现分布', True),
            ('chart_total_check', '叠加总接触曲线', True),
            ('chart_unified_check', '紧凑融合视图', True),
        ):
            control = QtWidgets.QCheckBox(text)
            control.setChecked(checked)
            setattr(self, attr, control)
            options_layout.addWidget(control)
            control.toggled.connect(self._update_report)

        section('高频接触数量')
        self.chart_top_n = ChevronSpinBox()
        self.chart_top_n.setRange(1, 20)
        self.chart_top_n.setValue(6)
        self.chart_top_n.setKeyboardTracking(False)
        self.chart_top_n.setToolTip('排行和出现分布显示出现率最高的前 N 组；数量曲线包含全部筛选接触。')
        options_layout.addWidget(self.chart_top_n)

        section('画布背景')
        self.chart_background = TargetComboBox()
        self.chart_background.addItem('跟随 PyMOL', 'host')
        self.chart_background.addItem('深灰 · 演示', 'dark')
        self.chart_background.addItem('白底 · 汇报', 'light')
        self.chart_background.setToolTip('仅调整图表画布和导出背景；插件界面继续使用 PyMOL 侧栏背景。')
        options_layout.addWidget(self.chart_background)

        self.time_axis_check = QtWidgets.QCheckBox('使用时间轴 / ns')
        self.time_axis_check.setToolTip('仅用于按时间顺序排列的轨迹；请填写原始相邻帧的实际间隔，不能由帧数推断总时长。')
        options_layout.addWidget(self.time_axis_check)

        self.time_options = QtWidgets.QWidget()
        self.time_options.setObjectName('iiReportTimeOptions')
        time_layout = QtWidgets.QVBoxLayout(self.time_options)
        time_layout.setContentsMargins(0, 0, 0, 0)
        time_layout.setSpacing(5)
        time_layout.addWidget(QtWidgets.QLabel('原始帧间隔 / ns'))
        self.frame_interval = ChevronDoubleSpinBox()
        self.frame_interval.setDecimals(6)
        self.frame_interval.setRange(.000001, 1000000.)
        self.frame_interval.setValue(.01)
        self.frame_interval.setKeyboardTracking(False)
        time_layout.addWidget(self.frame_interval)
        time_layout.addWidget(QtWidgets.QLabel('原始首帧时间 / ns'))
        self.time_origin = ChevronDoubleSpinBox()
        self.time_origin.setDecimals(6)
        self.time_origin.setRange(-1e9, 1e9)
        self.time_origin.setKeyboardTracking(False)
        self.time_origin.setToolTip('原始构象 1 的时间；分析起点不是 1 时，仍按原始构象编号换算。')
        time_layout.addWidget(self.time_origin)
        options_layout.addWidget(self.time_options)
        self.time_options.hide()

        section('导出格式')
        self.chart_format = TargetComboBox()
        self.chart_format.addItem('SVG · 矢量', '.svg')
        self.chart_format.addItem('PDF · 矢量', '.pdf')
        self.chart_format.addItem('PNG · 300 dpi', '.png')
        options_layout.addWidget(self.chart_format)
        options_layout.addStretch(1)

        self.chart_options_scroll.setWidget(options_widget)
        chart_layout.addWidget(self.chart_options_scroll)

        self.chart_top_n.valueChanged.connect(self._update_report)
        self.chart_background.currentIndexChanged.connect(self._update_report)
        self.time_axis_check.toggled.connect(self.time_options.setVisible)
        self.time_axis_check.toggled.connect(self._update_report)
        self.frame_interval.valueChanged.connect(self._update_report)
        self.time_origin.valueChanged.connect(self._update_report)

        # Tab 1: 接触统计 (Sortable + Inline Frequency Bar + Mean ± SD + Max Run)
        self.contacts = _table([
            'A 残基', 'B 残基', '类型', '证据', '出现 / 有效构象',
            '出现率', '最长连续', '最小 / Å', '中位 / Å', '均值 ± SD / Å', '最大 / Å',
        ])
        self.contacts.setSortingEnabled(True)
        self.contacts.horizontalHeader().setSortIndicator(5, QtCore.Qt.DescendingOrder)
        self.contacts.setItemDelegateForColumn(2, TypeBadgeDelegate(self))
        self.contacts.setItemDelegateForColumn(5, FrequencyBarDelegate(self))
        self.contacts.cellClicked.connect(self._select_table_row)
        self.contacts.cellDoubleClicked.connect(self._activate_row)

        # Tab 2: 残基 × 构象 (Toolbar + Frozen-Column Semantic Heatmap)
        base_theme = theme or PluginTheme(host_background())
        self.heatmap_tab = QtWidgets.QWidget()
        hmap_layout = QtWidgets.QVBoxLayout(self.heatmap_tab)
        hmap_layout.setContentsMargins(0, 6, 0, 0)
        hmap_layout.setSpacing(6)
        hmap_bar = QtWidgets.QHBoxLayout()
        hmap_bar.setSpacing(8)
        hmap_bar.addWidget(QtWidgets.QLabel('跳转构象'))
        self.heatmap_jump_spin = ChevronSpinBox()
        self.heatmap_jump_spin.setRange(1, 100000)
        self.heatmap_jump_spin.setValue(1)
        self.heatmap_jump_spin.setMaximumWidth(96)
        hmap_bar.addWidget(self.heatmap_jump_spin)
        self.heatmap_jump_button = ActionButton('定位列')
        self.heatmap_jump_button.clicked.connect(self._jump_heatmap_state)
        hmap_bar.addWidget(self.heatmap_jump_button)
        hmap_bar.addWidget(QtWidgets.QLabel('格宽'))
        self.heatmap_density = TargetComboBox()
        self.heatmap_density.addItem('紧凑 (24px)', 24)
        self.heatmap_density.addItem('标准 (36px)', 36)
        self.heatmap_density.addItem('宽松 (52px)', 52)
        self.heatmap_density.setCurrentIndex(1)
        self.heatmap_density.setMinimumWidth(144)
        self.heatmap_density.setMaximumWidth(176)
        self.heatmap_density.currentIndexChanged.connect(self._change_heatmap_density)
        hmap_bar.addWidget(self.heatmap_density)
        hmap_bar.addStretch(1)
        legend_lbl = QtWidgets.QLabel('实色块：符合判据 · 边框块：候选 · 斜纹：NA 构象（首列冻结）')
        legend_lbl.setObjectName('iiMuted')
        hmap_bar.addWidget(legend_lbl)
        hmap_layout.addLayout(hmap_bar)
        self.heatmap = VirtualHeatmapTable(base_theme)
        self.heatmap.doubleClicked.connect(lambda index: self._activate_cell(index.row(), index.column()))
        self.heatmap.row_activated.connect(self._select_display_row)
        hmap_layout.addWidget(self.heatmap, 1)

        # Tab 3: 构象状态 (Status Filter Strip + FrameStatusTable)
        self.frames_tab = QtWidgets.QWidget()
        frames_layout = QtWidgets.QVBoxLayout(self.frames_tab)
        frames_layout.setContentsMargins(0, 6, 0, 0)
        frames_layout.setSpacing(6)
        fstrip = QtWidgets.QHBoxLayout()
        fstrip.setSpacing(6)
        self._frame_filter_group = QtWidgets.QButtonGroup(self)
        self._frame_filter_group.setExclusive(True)
        self.frames_all_btn = QtWidgets.QPushButton('全部构象')
        self.frames_valid_btn = QtWidgets.QPushButton('仅有效')
        self.frames_invalid_btn = QtWidgets.QPushButton('仅异常 NA')
        for btn, mode in ((self.frames_all_btn, 'all'), (self.frames_valid_btn, 'valid'),
                          (self.frames_invalid_btn, 'invalid')):
            btn.setObjectName('iiSubTabPill')
            btn.setCheckable(True)
            self._frame_filter_group.addButton(btn)
            btn.clicked.connect(lambda _checked=False, m=mode: self._set_frame_filter(m))
            fstrip.addWidget(btn)
        self.frames_all_btn.setChecked(True)
        fstrip.addStretch(1)
        frames_layout.addLayout(fstrip)
        self.frames = FrameStatusTable(base_theme)
        frames_layout.addWidget(self.frames, 1)

        self.tabs.addTab(self.chart_tab, '汇报画板')
        self.tabs.addTab(self.contacts, '接触统计')
        self.tabs.addTab(self.heatmap_tab, '残基 × 构象')
        self.tabs.addTab(self.frames_tab, '构象状态')
        outer.addWidget(self.tabs, 1)

        # --- Compact 3D Hotspot Color-Bar Legend (visible while 3D hotspot map is active) ---
        self.hotspot_legend_bar = QtWidgets.QFrame()
        self.hotspot_legend_bar.setObjectName('iiGlobalFilterBar')
        hl = QtWidgets.QHBoxLayout(self.hotspot_legend_bar)
        hl.setContentsMargins(10, 5, 10, 5)
        hl.setSpacing(8)
        hl_title = QtWidgets.QLabel('三维热点图例（受体残基接触出现率）：')
        hl_title.setObjectName('iiStepTitle')
        hl_title.setStyleSheet('font-size:12px;')
        hl.addWidget(hl_title)
        zero_chip = QtWidgets.QLabel('■ 0% 未接触（半透浅灰）')
        zero_chip.setObjectName('iiMuted')
        hl.addWidget(zero_chip)
        low_lbl = QtWidgets.QLabel('低频')
        low_lbl.setObjectName('iiMuted')
        hl.addWidget(low_lbl)
        self.hotspot_colorbar = _HotspotColorBar(self.hotspot_legend_bar)
        hl.addWidget(self.hotspot_colorbar)
        high_lbl = QtWidgets.QLabel('100% 核心锚点')
        high_lbl.setObjectName('iiMuted')
        hl.addWidget(high_lbl)
        hl.addStretch(1)
        hl_note = QtWidgets.QLabel('原受体已临时隐藏以消除重影，点「清除热力图」一键复原')
        hl_note.setObjectName('iiMuted')
        hl.addWidget(hl_note)
        self.hotspot_legend_bar.hide()
        outer.addWidget(self.hotspot_legend_bar)

        # --- Footer ---
        footer = QtWidgets.QHBoxLayout()
        footer.setSpacing(8)
        self.heatmap_note = QtWidgets.QLabel('单击接触行查看距离演变；双击统计行、分布区间或热图“出现”格定位三维接触。')
        self.heatmap_note.setObjectName('iiMuted')
        self.heatmap_note.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        footer.addWidget(self.heatmap_note, 1)
        self.hotspot_map_button = ActionButton('三维热力图')
        self.hotspot_map_button.setToolTip('将各受体残基的多构象接触出现率（0–100%）直接投影着色至三维结构：浅灰=未接触，淡黄→金黄→橙红=核心锚定热点；原受体临时隐藏避免重影，可一键复原')
        self.hotspot_map_button.clicked.connect(self.map_hotspots_3d)
        footer.addWidget(self.hotspot_map_button)
        self.hotspot_clear_button = ActionButton('清除热力图')
        self.hotspot_clear_button.setToolTip('删除三维接触热力图副本')
        self.hotspot_clear_button.clicked.connect(self.clear_hotspots_3d)
        self.hotspot_clear_button.hide()
        footer.addWidget(self.hotspot_clear_button)
        self.export_button = ActionButton('完整数据')
        self.export_button.setToolTip('导出全部接触和构象状态，不受当前筛选及高频接触数量限制。')
        self.export_button.clicked.connect(self.export)
        footer.addWidget(self.export_button)
        self.copy_chart_button = ActionButton('复制图表')
        self.copy_chart_button.setToolTip('将当前汇报画板高清图片直接复制到系统剪贴板，便于粘贴进 PPT / Word')
        self.copy_chart_button.clicked.connect(self.copy_chart_image)
        footer.addWidget(self.copy_chart_button)
        self.chart_export_button = ActionButton('导出图表')
        self.chart_export_button.setObjectName('iiExport')
        self.chart_export_button.clicked.connect(self.export_chart)
        footer.addWidget(self.chart_export_button)
        outer.addLayout(footer)

        self.set_theme(base_theme)
        self._control_style = install_control_style(self)
        self._fluent = install_fluent(self)
        self._set_busy(False)
        from .i18n import install_live_i18n
        self.setProperty('_ii_explicit_i18n', True)
        install_live_i18n(self, self._update_report)

    # --- Scope helpers ---
    def _update_scope_preview(self, *_):
        first, last, stride = self.first_state.value(), self.last_state.value(), self.stride.value()
        if first > last:
            self.scope_preview.setText('起始大于终止')
            return
        count = ((last - first) // stride) + 1
        self.scope_preview.setText('预计采样 {} 个构象（已载入 {}）'.format(count, self._detected_states))

    def _apply_scope_preset(self, mode):
        total = max(1, self._detected_states)
        self.first_state.setValue(1)
        if mode == 'all':
            self.last_state.setValue(total)
            self.stride.setValue(1)
        elif mode == 'first100':
            self.last_state.setValue(min(100, total))
            self.stride.setValue(1)
        elif mode == 'sample100':
            self.last_state.setValue(total)
            self.stride.setValue(max(1, ceil(total / 100)))
        elif mode == 'sample200':
            self.last_state.setValue(total)
            self.stride.setValue(max(1, ceil(total / 200)))

    # --- Theme styling ---
    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        values = theme.values
        chip_css = []
        for kind in KIND_ORDER:
            fg, bg, border = theme.category_tint(kind_color(kind, theme.dark))
            chip_css.append(
                'QPushButton#iiTypeChip[kind="{k}"]:checked {{color:{fg}; background:{bg}; border:1px solid {bd};}}'
                .format(k=kind, fg=fg, bg=bg, bd=border)
            )
        extra_css = (
            'QSpinBox {background:%(surface)s;color:%(text)s;border:1px solid %(border)s;border-radius:6px;padding:3px 6px;}'
            'QHeaderView {background:%(raised)s;}'
            'QTableWidget {gridline-color:%(border)s;background:%(base)s;alternate-background-color:%(surface)s;}'
            'QWidget#iiReportOptions {background:%(base)s;border-left:1px solid %(border)s;}'
            'QWidget#iiReportOptionsViewport,QWidget#iiReportPreviewViewport,QWidget#iiReportTimeOptions {background:%(base)s;color:%(text)s;}'
            'QScrollArea {background:%(base)s;border:0;}'
            'QCheckBox {color:%(text)s;spacing:7px;background:transparent;font-size:12px;}'
            'QFrame#iiKpiCard {background:%(surface)s;border:1px solid %(border)s;border-radius:8px;}'
            'QLabel#iiKpiLabel {font-size:11px;color:%(muted)s;font-weight:500;}'
            'QLabel#iiKpiSub {font-size:11px;color:%(muted)s;}'
            'QLabel#iiKpiValue_ok {font-size:17px;font-weight:700;color:%(ok)s;}'
            'QLabel#iiKpiValue_accent {font-size:17px;font-weight:700;color:%(accent)s;}'
            'QLabel#iiKpiValue_side_a {font-size:17px;font-weight:700;color:%(side_a)s;}'
            'QLabel#iiKpiValue_text {font-size:17px;font-weight:700;color:%(text)s;}'
            'QFrame#iiGlobalFilterBar {background:%(surface)s;border:1px solid %(border)s;border-radius:8px;}'
            'QLineEdit#iiSearchEdit {background:%(base)s;color:%(text)s;border:1px solid %(border)s;border-radius:6px;padding:3px 8px;font-size:12px;}'
            'QLineEdit#iiSearchEdit:focus {border-color:%(accent)s;}'
            'QPushButton#iiTypeChip {background:%(base)s;color:%(muted)s;border:1px solid %(divider)s;border-radius:11px;padding:2px 8px;font-size:11.5px;font-weight:600;}'
            'QPushButton#iiTypeChip:hover {border-color:%(border_strong)s;color:%(text)s;}'
            'QPushButton#iiSubTabPill {background:%(surface)s;color:%(muted)s;border:1px solid %(border)s;border-radius:12px;padding:3px 10px;font-size:12px;font-weight:500;}'
            'QPushButton#iiSubTabPill:checked {background:%(selected)s;color:%(select_ink)s;border-color:%(accent)s;font-weight:600;}'
            'QFrame#iiDistanceCard {background:%(surface)s;border:1px solid %(border)s;border-radius:8px;}'
            'QLabel#iiDistPair {font-size:12px;font-weight:600;color:%(text)s;}'
            'QFrame#iiMiniStat {background:%(base)s;border:1px solid %(divider)s;border-radius:6px;}'
            'QLabel#iiMiniStatLabel {font-size:10px;color:%(muted)s;}'
            'QLabel#iiMiniStatValue {font-size:11px;font-weight:600;color:%(text)s;}'
            'QPushButton#iiDistAction {background:%(raised)s;color:%(text)s;border:1px solid %(border)s;border-radius:6px;padding:4px 6px;font-size:11.5px;font-weight:500;}'
            'QPushButton#iiDistAction:hover {background:%(hover)s;border-color:%(accent_border)s;}'
            'QPushButton#iiDistAction:disabled {background:%(base)s;color:%(disabled_ink)s;border-color:%(divider)s;}'
            'QFrame#iiSectionDivider {color:%(divider)s;background:%(divider)s;max-height:1px;border:0;}'
            'QPushButton:checked {background:%(selected)s;color:%(select_ink)s;border-color:%(accent)s;}'
        ) % values
        self.setStyleSheet(PANEL_STYLE.substitute(values) + extra_css + ''.join(chip_css))
        self.chart_export_button.setIcon(line_icon('export', values['button_ink']))
        self.chart_export_button.setProperty('monochromeIcon', True)

        # Pin scroll area palettes explicitly so dark PyMOL sidebar never leaks light QApplication backgrounds.
        for area in (self.chart_options_scroll, self.report_scroll):
            area.setPalette(theme.palette(area.palette()))
            viewport = area.viewport()
            viewport.setPalette(theme.palette(viewport.palette()))
            viewport.setBackgroundRole(QtGui.QPalette.Window)
            viewport.setAutoFillBackground(True)
        for widget in [self.chart_options, *self.chart_options.findChildren(QtWidgets.QWidget)]:
            widget.setPalette(theme.palette(widget.palette()))
        self.report_canvas.set_theme(theme)
        self.distance_panel.set_theme(theme)

        for table in (self.contacts, self.heatmap, self.frames):
            header = table.horizontalHeader()
            palette = theme.palette(header.palette())
            palette.setColor(QtGui.QPalette.Window, QtGui.QColor(values['raised']))
            palette.setColor(QtGui.QPalette.Base, QtGui.QColor(values['raised']))
            header.setPalette(palette)
            header.viewport().setPalette(palette)
            header.viewport().setAutoFillBackground(True)
        self.heatmap.set_theme(theme)
        self.frames.set_theme(theme)
        self.contacts.viewport().update()
        self._update_report()

    def _set_busy(self, busy):
        self._busy = busy
        for control in (self.first_state, self.last_state, self.stride, self.preset_button, self.run_button):
            control.setEnabled(not busy)
        self.cancel_button.setEnabled(busy)
        self.export_button.setEnabled(not busy and self.statistics is not None)
        self.hotspot_map_button.setEnabled(not busy and bool(self._display_rows))
        self.hotspot_clear_button.setVisible(self._hotspot.active)
        self.hotspot_legend_bar.setVisible(self._hotspot.active)
        selected = any(control.isChecked() for control in (
            self.chart_count_check, self.chart_ranking_check, self.chart_timeline_check))
        can_chart = not busy and self._chart_model is not None and selected
        self.chart_export_button.setEnabled(can_chart)
        self.copy_chart_button.setEnabled(can_chart)
        self.progress.setVisible(busy)
        if busy:
            self.scope_button.setChecked(False)

    # --- Global Filter helpers ---
    def _filter_signature(self):
        search = self.residue_search.text().strip().lower()
        kinds = tuple(k for k in KIND_ORDER if self.type_filters[k].isChecked())
        evidence = self.evidence_filter.currentData() or 'all'
        min_freq = float(self.minimum_frequency.value())
        return (search, kinds, evidence, min_freq)

    def _has_active_filters(self):
        search, kinds, evidence, min_freq = self._filter_signature()
        return bool(search or len(kinds) != len(KIND_ORDER) or evidence != 'all' or min_freq > 0.0)

    def reset_filters(self):
        widgets = (self.residue_search, self.evidence_filter, self.minimum_frequency, *self.type_filters.values())
        for w in widgets:
            w.blockSignals(True)
        try:
            self.residue_search.clear()
            for btn in self.type_filters.values():
                btn.setChecked(True)
            self.evidence_filter.setCurrentIndex(0)
            self.minimum_frequency.setValue(0.0)
        finally:
            for w in widgets:
                w.blockSignals(False)
        self._on_filter_changed()

    def _on_filter_changed(self, *_):
        self.reset_filter_button.setEnabled(self._has_active_filters())
        if self.statistics is not None:
            self._render()

    # --- Analysis lifecycle ---
    def run(self):
        if self._busy:
            return
        first, last, stride = self.first_state.value(), self.last_state.value(), self.stride.value()
        if first > last:
            self.message.setText('起始构象不能大于终止构象。')
            return
        try:
            objects = set(cmd.get_object_list('('+self.selection_a+') or ('+self.selection_b+')'))
            available = max([cmd.count_states(name) for name in objects] or [1])
            self._detected_states = available
            if last > available:
                self.message.setText('终止构象超出已载入的最大 state（{}）；静态对象不能当作多帧重复统计。'.format(available))
                return
            self._search_backend = 'grid' if available >= 2048 else 'auto'
        except Exception as error:
            self.message.setText('无法读取构象范围：'+str(error))
            return
        states = list(range(first, last+1, stride))
        self._release_guards()
        self.records = [dict(state=s, status='pending') for s in states]
        self._state_indices = {state: index for index, state in enumerate(states)}
        self.statistics = None
        self._chart_model_key = self._chart_model = None
        self._chart_base_key = self._chart_base_model = None
        self._elapsed_seconds = None
        self._selected_contact = None
        self.report_canvas.set_data(None)
        self.distance_panel.set_contact(None)
        self._index = -1
        self._feed_index = self._processed = 0
        self._started_at, self._last_update = monotonic(), 0.
        self._validation_items = []
        self._phase, self._abort_validation = 'reading', False
        self._abort_aggregation = False
        self._closing = self._cancel_requested = False
        self._set_busy(True)
        self.progress.setValue(0)
        self.contacts.setRowCount(0)
        self.heatmap.clear_data()
        self.frames.clear_data()
        self._reset_kpis()
        self.summary.setText('准备统计 {} 个构象'.format(len(states)))
        self.message.setText('正在准备轨迹读取；按当前步长分析全部所选构象。')
        QtCore.QTimer.singleShot(0, self._next)

    def _reset_kpis(self):
        for key in self.kpi_values:
            self.kpi_values[key].setText('—')
        self.na_jump_button.hide()
        self.kpi_subs['valid'].setText('分析中…')
        self.kpi_subs['groups'].setText('等待结果')
        self.kpi_subs['stable'].setText('等待结果')
        self.kpi_subs['active'].setText('等待结果')

    def _next(self):
        if self._closing:
            return
        if self._job is None:
            if not self._busy:
                return
            try:
                self._reader = TrajectoryReader(self.selection_a, self.selection_b, self.settings,
                    water_selection=self.water_selection, overlap_mode=self.overlap_mode, sealed=True)
                job = self._job = EnsembleJob(self, search_backend=self._search_backend)
                job.input_needed.connect(self._next)
                job.frame_finished.connect(self._completed)
                job.frame_failed.connect(self._failed)
                job.frame_cancelled.connect(self._cancelled)
                job.frames_drained.connect(self._begin_validation)
                job.statistics_ready.connect(self._statistics_ready)
                job.failed.connect(self._batch_failed)
                job.done.connect(lambda current=job: self._job_done(current))
                job.start()
                if self._cancel_requested:
                    job.cancel()
            except Exception as error:
                self._batch_failed(str(error))
            return
        if self._cancel_requested or self._feed_index >= len(self.records):
            self._job.finish_input()
            return
        if not self._job.can_submit:
            return
        index = self._feed_index
        self._feed_index += 1
        self._index = index
        record = self.records[index]
        state = record['state']
        self._update_progress(state)
        try:
            prepared = self._reader.read(state)
            record['source_signature'] = prepared['source_signature']
            record['signature_kind'] = prepared.get('signature_kind', 'legacy')
            record['status'] = 'running'
            if not self._job.submit(index, prepared):
                raise RuntimeError('轨迹计算队列已关闭。')
        except Exception as error:
            self._failed(index, str(error))
            if isinstance(error, bridge.SourceChangedError):
                self._cancel_requested = True
                self._job.cancel()
        if self._feed_index >= len(self.records):
            self._job.finish_input()

    def _update_progress(self, state=None, force=False):
        now = monotonic()
        if not force and now - self._last_update < .1:
            return
        self._last_update = now
        self.progress.setValue(round(85*self._processed/max(1, len(self.records))))
        elapsed = max(.001, now - self._started_at)
        rate = self._processed / elapsed
        remaining = (len(self.records)-self._processed)/rate if rate else 0
        extra = ' · {:.1f} 帧/秒 · 预计剩余 {:.0f} 秒'.format(rate, remaining) if rate else ''
        self.message.setText('读取／分析构象 {} · 已完成 {}/{}{}'.format(
            state if state is not None else '—', self._processed, len(self.records), extra))

    def _completed(self, index, record):
        if self._closing:
            return
        if self._cancel_requested:
            self._cancelled(index)
            return
        previous = self.records[index]
        record['source_signature'] = previous.get('source_signature')
        record['signature_kind'] = previous.get('signature_kind', 'legacy')
        self.records[index] = record
        self._processed += 1
        self._update_progress(record['state'])

    def _failed(self, index, message):
        if 0 <= index < len(self.records):
            self.records[index].update(status='error', error=str(message))
            self._processed += 1
            self._update_progress(self.records[index]['state'])

    def _cancelled(self, index):
        self._failed(index, '该构象计算已取消；不计入有效分母。')
        if 0 <= index < len(self.records):
            self.records[index]['status'] = 'cancelled'

    def _job_done(self, job):
        if self._job is job:
            self._job = None
            self._phase = 'idle'
            if self._busy:
                self._release_guards()
                self._set_busy(False)
        job.deleteLater()

    def _begin_validation(self):
        if self._closing:
            return
        for record in self.records:
            if record['status'] in ('pending', 'running'):
                record.update(status='cancelled', error='尚未分析；批次已取消。')
        self._validation_items = [i for i, record in enumerate(self.records) if record['status'] == 'complete']
        self._validation_index = 0
        self._phase = 'validation'
        self._validation_error = ''
        if self._reader is not None:
            valid, reason = self._reader.begin_validation()
            if not valid:
                self._validation_error = reason
        self.message.setText('核对轨迹来源…')
        self._validation_timer.start(0)

    def _validate_next(self):
        if self._closing:
            return
        if self._abort_validation:
            for index in self._validation_items[self._validation_index:]:
                self.records[index].update(status='cancelled', error='来源核对已取消；未核对构象不计入有效分母。')
            self._validation_index = len(self._validation_items)
        deadline = monotonic() + .012
        while self._validation_index < len(self._validation_items) and monotonic() < deadline:
            index = self._validation_items[self._validation_index]
            record = self.records[index]
            valid, reason = ((False, self._validation_error) if self._validation_error else
                             self._reader.validate(record['state'], record['source_signature']))
            if not valid:
                record.update(status='invalid', error=reason)
            self._validation_index += 1
        self.progress.setValue(85+round(10*self._validation_index/max(1, len(self._validation_items))))
        self.message.setText('核对来源 {}/{}'.format(self._validation_index, len(self._validation_items)))
        if self._validation_index < len(self._validation_items):
            self._validation_timer.start(0)
            return
        if self._reader is not None:
            valid, reason = self._reader.end_validation()
            if not valid:
                for index in self._validation_items:
                    self.records[index].update(status='invalid', error=reason)
        self._release_guards()
        self._phase = 'aggregate'
        self.message.setText('正在汇总有效构象与接触出现率…')
        self._job.aggregate(self.records)

    def _statistics_ready(self, statistics):
        if not self._closing and not self._abort_aggregation:
            self.statistics = statistics
            self._elapsed_seconds = monotonic() - self._started_at
            self._render()
            self.progress.setValue(100)
            elapsed = monotonic() - self._started_at
            self._elapsed_seconds = elapsed
            self._update_kpis()
            self.scope_button.setChecked(False)
            self.message.setText('统计完成 · 用时 {:.1f} 秒{}'.format(elapsed,
                '（已取消，保留已核对结果）' if self._cancel_requested else ''))
            self.message.setToolTip('失败／不兼容构象为 NA，不计入出现率分母；接触组按残基对、类型和证据状态分别统计。')
            if not is_default_language() and not is_live_retranslating():
                retranslate_widget_tree(self)

    def _batch_failed(self, message):
        self.message.setText('构象统计失败：' + str(message))
        if self._job is not None:
            self._job.close()
        self._release_guards()
        if self._job is None or not self._job.is_running:
            if self._job is not None:
                self._job_done(self._job)
            self._set_busy(False)

    # --- Rendering & KPI updates ---
    def _update_kpis(self):
        if self.statistics is None:
            return
        result = self.statistics
        valid = result['valid_frames']
        total = result['total_frames']
        invalid = result.get('invalid_frames', max(0, total - valid))
        self.kpi_values['valid'].setText('{} / {}'.format(valid, total))
        if invalid:
            self.na_jump_button.setText('{} NA 帧 →'.format(invalid))
            self.na_jump_button.show()
            self.kpi_subs['valid'].setText('有效率 {:.1%} · 异常不计入分母'.format(valid / total if total else 0.0))
        else:
            self.na_jump_button.hide()
            self.kpi_subs['valid'].setText('全部采样构象均有效' if total else '无可用构象')

        total_groups = len(result['rows'])
        shown_groups = len(self._display_rows)
        self.kpi_values['groups'].setText('{} / {} 组'.format(shown_groups, total_groups))
        type_counts = {}
        for row in self._display_rows:
            type_counts[row['type']] = type_counts.get(row['type'], 0) + 1
        top_types = sorted(type_counts.items(), key=lambda kv: (-kv[1], KIND_ORDER.index(kv[0]) if kv[0] in KIND_ORDER else 99))[:3]
        self.kpi_subs['groups'].setText(' · '.join('{} {}'.format(SHORT_KIND_LABELS.get(k, k), n) for k, n in top_types) or '无匹配接触组')

        stable_rows = [row for row in self._display_rows if row['frequency'] is not None and row['frequency'] >= 0.5 - 1e-12]
        self.kpi_values['stable'].setText('{} 组'.format(len(stable_rows)))
        if self._display_rows:
            top = self._display_rows[0]
            self.kpi_subs['stable'].setText('最高 {} {:.0%}'.format(
                '{}–{}'.format(top['a_residue'][4] + str(top['a_residue'][3]), top['b_residue'][4] + str(top['b_residue'][3])),
                top['frequency']))
        else:
            self.kpi_subs['stable'].setText('无高于当前阈值的接触')

        if self._chart_base_model is not None and valid:
            _, mean_act, std_act = active_frame_summary(self._chart_base_model['counts'], self._chart_base_model['valid_mask'])
            if mean_act is not None:
                self.kpi_values['active'].setText('{:.1f} ± {:.1f}'.format(mean_act, std_act))
            else:
                self.kpi_values['active'].setText('0.0')
        else:
            self.kpi_values['active'].setText('NA' if not valid else '0.0')
        if self._elapsed_seconds is not None:
            self.kpi_subs['active'].setText('当前筛选范围 · 用时 {:.1f} s'.format(self._elapsed_seconds))
        else:
            self.kpi_subs['active'].setText('当前筛选范围每有效帧活跃数')

        # Update Frame Status tab filter counts
        self.frames_all_btn.setText('全部 ({})'.format(total))
        self.frames_valid_btn.setText('仅有效 ({})'.format(valid))
        self.frames_invalid_btn.setText('仅异常 NA ({})'.format(invalid))

    def _render(self, *_):
        if self.statistics is None:
            return
        result = self.statistics
        self.summary.setText('有效 {} / {} 个构象 · {} 组接触'.format(
            result['valid_frames'], result['total_frames'], len(result['rows'])))
        search, active_kinds, evidence_mode, min_freq = self._filter_signature()
        active_set = set(active_kinds)
        tokens = [tok for tok in search.split() if tok]
        filtered = []
        for row in result['rows']:
            freq = row.get('frequency')
            if freq is None or freq * 100.0 + 1e-8 < min_freq:
                continue
            if row['type'] not in active_set:
                continue
            if evidence_mode != 'all' and row['status'] != evidence_mode:
                continue
            if tokens:
                blob = _residue_search_blob(row)
                if not all(tok in blob for tok in tokens):
                    continue
            filtered.append(row)
        filtered.sort(key=lambda row: (-row['frequency'], row['a_residue'], row['b_residue'], row['type'], row['status']))
        self._display_rows = filtered

        # Populate sortable Contacts table via virtual model (O(1) item overhead)
        was_sorting = self.contacts.isSortingEnabled()
        hdr = self.contacts.horizontalHeader()
        sort_col = hdr.sortIndicatorSection()
        sort_ord = hdr.sortIndicatorOrder()
        self.contacts.setUpdatesEnabled(False)
        self.contacts.setSortingEnabled(False)
        try:
            self.contacts.model().set_rows(self._display_rows, theme=self.theme)
            if was_sorting and sort_col >= 0:
                self.contacts.model().sort(sort_col, sort_ord)
        finally:
            self.contacts.setSortingEnabled(was_sorting)
            self.contacts.setUpdatesEnabled(True)

        header = self.contacts.horizontalHeader()
        for column in (0, 1):
            header.setSectionResizeMode(column, QtWidgets.QHeaderView.Stretch)
        widths = (0, 0, 108, 76, 98, 134, 88, 66, 66, 94, 66)
        for col, w in enumerate(widths):
            if col >= 2:
                self.contacts.setColumnWidth(col, w)

        self.heatmap.set_result(self._display_rows, result['states'])
        if result['states']:
            self.heatmap_jump_spin.setRange(result['states'][0], result['states'][-1])
        self.frames.set_frames(result['frames'])
        self._update_report()
        self._update_kpis()
        self._sync_selected_contact()
        self.export_button.setEnabled(not self._busy)
        self.hotspot_map_button.setEnabled(not self._busy and bool(self._display_rows))
        if not is_default_language() and not is_live_retranslating():
            retranslate_widget_tree(self)

    def _sync_selected_contact(self):
        if self.statistics is None or not self._display_rows:
            self._selected_contact = None
            self.distance_panel.set_contact(None)
            return
        if self._selected_contact not in self._display_rows:
            self._selected_contact = self._display_rows[0]
        self.distance_panel.set_contact(self._selected_contact, self.statistics['states'], self.settings)
        if self._chart_model is not None:
            timeline = self._chart_model.get('timeline', ())
            idx = next((i for i, e in enumerate(timeline) if e['row'] is self._selected_contact), None)
            self.report_canvas.set_selected_row(idx)

    def _select_report_row(self, row_index):
        if self._chart_model is None or self.statistics is None:
            return
        timeline = self._chart_model.get('timeline', ())
        if 0 <= row_index < len(timeline):
            self._selected_contact = timeline[row_index]['row']
            self.distance_panel.set_contact(self._selected_contact, self.statistics['states'], self.settings)

    def _select_display_row(self, row_index):
        if self.statistics is not None and 0 <= row_index < len(self._display_rows):
            self._selected_contact = self._display_rows[row_index]
            self.distance_panel.set_contact(self._selected_contact, self.statistics['states'], self.settings)

    def _select_table_row(self, row, _column):
        item = self.contacts.item(row, 0)
        entry = item.data(_ROW_ROLE) if item is not None else None
        if entry is None and 0 <= row < len(self._display_rows):
            entry = self._display_rows[row]
        if entry is not None and self.statistics is not None:
            self._selected_contact = entry
            self.distance_panel.set_contact(entry, self.statistics['states'], self.settings)

    def _update_report(self, *_):
        """Only prepare read-only chart arrays when data/axis/filter changes."""
        panels = tuple(name for control, name in (
            (self.chart_count_check, 'counts'),
            (self.chart_ranking_check, 'ranking'),
            (self.chart_timeline_check, 'timeline'),
        ) if control.isChecked())
        self.report_canvas.set_options(
            panels=panels,
            background=self.chart_background.currentData() or 'host',
            dpi=300,
            show_total=self.chart_total_check.isChecked(),
            unified_lower=self.chart_unified_check.isChecked(),
        )
        if self.statistics is None:
            self.chart_export_button.setEnabled(False)
            self.copy_chart_button.setEnabled(False)
            return
        step = self.frame_interval.value() if self.time_axis_check.isChecked() else None
        origin = self.time_origin.value() if step is not None else 0.
        fsig = self._filter_signature()
        key = (id(self.statistics), fsig, self.chart_top_n.value(), step, origin)
        try:
            if key != self._chart_model_key:
                base_key = (id(self.statistics), fsig)
                if base_key != self._chart_base_key:
                    self._chart_base_model = build_chart_data(
                        self.statistics, self._display_rows, top_n=20, title=self._report_title())
                    self._chart_base_key = base_key
                self._chart_model = project_chart_data(
                    self._chart_base_model, top_n=self.chart_top_n.value(),
                    time_step_ns=step, time_origin_ns=origin, title=self._report_title())
                self._chart_model_key = key
                self.report_canvas.set_data(self._chart_model)
            self.chart_export_button.setEnabled(not self._busy and bool(panels))
            self.copy_chart_button.setEnabled(not self._busy and bool(panels))
            self.heatmap_note.setText('曲线含全部 {} 组筛选接触；排行／分布显示前 {} 组。NA 不计入分母。'.format(
                len(self._display_rows), min(self.chart_top_n.value(), len(self._display_rows))))
            self.heatmap_note.setToolTip(
                '接触组 = 残基对 × 类型 × 证据状态。图表为逐帧统计的可视化；'
                '完整 CSV／JSON 不受当前筛选或前 N 组限制。双击分布区间或热图出现格可定位三维接触。')
        except (ValueError, TypeError, KeyError) as error:
            self._chart_model_key = self._chart_model = None
            self.report_canvas.set_data(None)
            self.chart_export_button.setEnabled(False)
            self.copy_chart_button.setEnabled(False)
            self.message.setText('图表准备失败：'+str(error))

    # --- Cross-tab navigation & heatmap/frame controls ---
    def _jump_to_invalid_frames(self):
        self.frames_invalid_btn.setChecked(True)
        self.frames.set_status_filter('invalid')
        self.tabs.setCurrentWidget(self.frames_tab)

    def _set_frame_filter(self, mode):
        self.frames.set_status_filter(mode)

    def _change_heatmap_density(self, *_):
        px = self.heatmap_density.currentData()
        if px:
            self.heatmap.set_cell_width(int(px))

    def _jump_heatmap_state(self):
        state = self.heatmap_jump_spin.value()
        landed = self.heatmap.scroll_to_state(state)
        if landed is not None:
            self.message.setText('热图已定位至构象 #{}。'.format(landed))

    def _jump_to_state_index(self, state_index):
        if self._chart_model is None:
            return
        states = self._chart_model['states']
        if not (0 <= state_index < len(states)):
            return
        state = states[state_index]
        self.heatmap_jump_spin.setValue(state)
        self.tabs.setCurrentWidget(self.heatmap_tab)
        self.heatmap.scroll_to_state(state)

    def _report_title(self):
        return 'A：{} ↔ B：{}'.format(_selection_caption(self.selection_a),
                                 _selection_caption(self.selection_b))

    def _export_stem(self):
        caption = _selection_caption(self.selection_a).split(' · ')[0]
        return re.sub(r'[^\w.-]+', '_', caption, flags=re.UNICODE).strip('._')[:80] or 'ensemble'

    def _activate_report_cell(self, row, column):
        if self._chart_model is None:
            return
        timeline = self._chart_model['timeline']
        states = self._chart_model['states']
        if not 0 <= row < len(timeline) or not 0 <= column < len(states):
            return
        entry = timeline[row]['row']
        state = states[column]
        occurrence = next((item for item in entry['occurrences'] if item['state'] == state), None)
        if occurrence is not None:
            self._emit_contact(entry, occurrence)

    def map_hotspots_3d(self):
        if self.statistics is None or self._busy or not self._display_rows:
            return
        state = self.statistics['states'][0] if self.statistics.get('states') else 1
        try:
            name, count = self._hotspot.map_hotspots(
                self._display_rows, self.selection_a, selection_b=self.selection_b, state=state)
            self.hotspot_clear_button.show()
            self.hotspot_legend_bar.show()
            self.message.setText(
                '三维热力图已生成（{} 个接触残基已按出现率着色：淡黄→橙红；原受体已临时隐藏，点「清除热力图」复原）。'.format(count))
        except Exception as error:
            self.message.setText('三维热力图映射失败：' + str(error))

    def clear_hotspots_3d(self):
        self._hotspot.clear()
        self.hotspot_clear_button.hide()
        self.hotspot_legend_bar.hide()
        self.message.setText('已清除三维接触热力图并恢复原受体显示。')

    def copy_chart_image(self):
        if self.statistics is None or self._busy:
            return False
        self._update_report()
        if self._chart_model is None or not self.copy_chart_button.isEnabled():
            return False
        try:
            image = self.report_canvas.render_image(dpi=220)
            QtWidgets.QApplication.clipboard().setImage(image)
            self.message.setText('已复制汇报图到剪贴板（{} × {} px），可直接 Ctrl+V 粘贴。'.format(image.width(), image.height()))
            return True
        except Exception as error:
            self.message.setText('复制图表失败：' + str(error))
            return False

    def export_chart(self):
        if self.statistics is None or self._busy:
            return
        self._update_report()
        if self._chart_model is None or not self.chart_export_button.isEnabled():
            return
        suffix = self.chart_format.currentData() or '.svg'
        selected = {'.svg': 'SVG (*.svg)', '.pdf': 'PDF (*.pdf)', '.png': 'PNG 300 dpi (*.png)'}[suffix]
        from .i18n import tr
        path, chosen = QtWidgets.QFileDialog.getSaveFileName(self, tr('导出接触变化图'),
            self._export_stem()+'_contact_changes'+suffix,
            'SVG (*.svg);;PDF (*.pdf);;PNG 300 dpi (*.png)', selected)
        if path:
            try:
                target = Path(path)
                if not target.suffix:
                    suffix = '.png' if 'PNG' in chosen else '.pdf' if 'PDF' in chosen else '.svg'
                    target = target.with_suffix(suffix)
                self.report_canvas.export(target, dpi=300)
                self.message.setText('图表已导出：'+str(target))
            except Exception as error:
                self.message.setText('图表导出失败：'+str(error))

    def _activate_row(self, row, _column):
        item = self.contacts.item(row, 0)
        entry = item.data(_ROW_ROLE) if item is not None else None
        if entry is None:
            if not 0 <= row < len(self._display_rows):
                return
            entry = self._display_rows[row]
        if entry['occurrences']:
            self._emit_contact(entry, entry['occurrences'][0])

    def _activate_cell(self, row, column):
        if column < 1 or self.statistics is None or column > len(self.statistics['states']) or not 0 <= row < len(self._display_rows):
            return
        entry = self._display_rows[row]
        state = self.statistics['states'][column-1]
        occurrence = next((o for o in entry['occurrences'] if o['state'] == state), None)
        if occurrence is not None:
            self._emit_contact(entry, occurrence)

    def _emit_contact(self, entry, occurrence):
        state = occurrence['state']
        idx_map = getattr(self, '_state_indices', {})
        record = self.records[idx_map[state]] if state in idx_map and idx_map[state] < len(self.records) else {}
        self.frame_requested.emit(dict(
            state=state, contact_index=occurrence['index'],
            a_residue=entry['a_residue'], b_residue=entry['b_residue'], type=entry['type'], status=entry['status'],
            source_signature=record.get('source_signature'), selection_a=self.selection_a,
            signature_kind=record.get('signature_kind', 'legacy'),
            selection_b=self.selection_b, settings=dict(self.settings), water_selection=self.water_selection,
            overlap_mode=self.overlap_mode))

    def export(self):
        if self.statistics is None:
            return
        from .i18n import tr
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr('导出完整构象统计'), self._export_stem()+'_ensemble_contacts.csv',
                                                      'CSV (*.csv);;JSON (*.json)')
        if path:
            try:
                export_ensemble(self.statistics, Path(path))
                self.message.setText('已导出：'+path+('；另含 _states.csv 构象状态表' if Path(path).suffix.lower() == '.csv' else ''))
            except Exception as error:
                self.message.setText('导出失败：'+str(error))

    def export_selected_contact_csv(self, row=None):
        target_row = row if row is not None else self._selected_contact
        if self.statistics is None or target_row is None:
            return
        stem = '{}_{}_{}_{}'.format(
            self._export_stem(),
            target_row['a_residue'][4] + str(target_row['a_residue'][3]),
            target_row['b_residue'][4] + str(target_row['b_residue'][3]),
            target_row['type'],
        )
        safe = re.sub(r'[^\w.-]+', '_', stem, flags=re.UNICODE).strip('._')[:90] or 'contact_distances'
        from .i18n import tr
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, tr('导出单接触逐帧距离'), safe + '_distances.csv', 'CSV (*.csv)')
        if path:
            try:
                target = Path(path)
                if target.suffix.lower() != '.csv':
                    target = target.with_suffix('.csv')
                x_vals = self._chart_model['x'] if self._chart_model is not None else self.statistics['states']
                axis_label = self._chart_model['axis_label'] if self._chart_model is not None else '构象编号'
                export_contact_distances(
                    target_row, target, states=self.statistics['states'],
                    x=x_vals, axis_label=axis_label,
                )
                self.message.setText('已导出单接触逐帧距离：' + str(target))
            except Exception as error:
                self.message.setText('单接触距离导出失败：' + str(error))

    def cancel(self):
        self._cancel_requested = True
        if self._phase == 'validation':
            self._abort_validation = True
        if self._phase == 'aggregate':
            self._abort_aggregation = True
            if self._job is not None:
                self._job.close()
            if not self._closing:
                self.message.setText('已取消汇总；没有发布未完成的统计。')
        if self._job is not None:
            self._job.cancel()
        self.cancel_button.setEnabled(False)

    def _release_guards(self):
        self._validation_timer.stop()
        if self._reader is not None:
            self._reader.close()
            self._reader = None
        if self._prepared is not None:
            bridge.discard_analysis(self._prepared)
            self._prepared = None
        for _, guard in self._guards:
            guard.close()
        self._guards = []

    def cancel_and_release(self):
        self._closing = True
        self.cancel()
        self._hotspot.clear()
        if self._job is not None:
            self._job.close()
        self._release_guards()
        if self._job is None:
            self._set_busy(False)

    def closeEvent(self, event):
        self.cancel_and_release()
        super().closeEvent(event)
