"""Direct system comparison with typed cells and inspectable correspondence."""
from .i18n import is_default_language, is_live_retranslating, retranslate_widget_tree, tr, trf

from .qt_compat import QtCore, QtGui, QtWidgets

from .comparison import ComparisonError
from .cross_comparison import comparison_blocker, comparison_label
from .comparison_widgets import _table, _item, _STATES
from .fingerprint import KINDS, TYPE_NAMES, build_fingerprint, export_fingerprint, select_rows
from .fingerprint_matrix import TypedFingerprintTable, DISTANCE_LABELS
from .ensemble_chart_data import kind_color
from .comparison_details import build_pair_details, export_pair_details
from .comparison_details_panel import ComparisonDetailsPanel
from .comparison_evidence import ComparisonEvidencePane
from .residue_mapping import plan_mapping, residue_label
from .theme import PluginTheme, apply_dialog_theme, host_background
from .controls import ActionButton, TargetComboBox
from .dialog_kit import apply_table_header_style, configure_dialog, make_menu


def _label(text='', muted=False):
    widget = QtWidgets.QLabel(text)
    widget.setTextFormat(QtCore.Qt.PlainText)
    widget.setWordWrap(True)
    if muted:
        widget.setObjectName('iiMuted')
    return widget


class _ViewTools(QtWidgets.QStackedWidget):
    """Non-overlapping filter toolbar stack placed above ``result_views``."""


class _MappingTabHost(QtWidgets.QWidget):
    """Embedded tab page for site mapping & audit (replaces nested QDialog)."""

    def __init__(self, dialog, parent=None):
        super().__init__(parent)
        self._owner = dialog

    def show(self):
        self._owner._ensure_mapping_dialog()
        self._owner.result_views.setCurrentWidget(self)

    def hide(self):
        if self._owner.result_views.currentWidget() is self:
            self._owner.result_views.setCurrentIndex(0)

    def raise_(self):
        pass

    def activateWindow(self):
        pass


class FingerprintDialog(QtWidgets.QDialog):
    contact_requested = QtCore.Signal(object)
    batch_requested = QtCore.Signal()

    def __init__(self, parent=None, records=(), theme=None):
        super().__init__(parent)
        self.setProperty('_ii_explicit_i18n', True)
        self.records, self.matrix, self._matrix_records = [], None, []
        self._building, self._shown_rows, self._source_rows = False, [], []
        self._maps, self._reviewed, self._mapping_boxes = {}, {}, []
        self._extra_indices, self._primary_indices = set(), ()
        self._active_column, self._issues_dirty = None, True
        self._mapping_dialog = None
        self._mapping_built = False
        self._reference_index = None
        self._mapping_proposals = {}
        self.pair_comparison, self._detail_feature = None, None
        self.theme = theme or PluginTheme(host_background())
        self._generation_timer = QtCore.QTimer(self)
        self._generation_timer.setSingleShot(True)
        self._generation_timer.timeout.connect(self.generate)

        scaffold = configure_dialog(
            self,
            '配体接触对比',
            size=(1140, 820),
            min_size=(700, 460),
            object_name='iiFingerprint',
            margins=(16, 12, 16, 12),
            spacing=8,
            modal=False,
            build_header=False,
            on_language_change=self._on_language_change,
        )
        layout = scaffold.layout
        heading = QtWidgets.QHBoxLayout()
        heading.setSpacing(7)
        brand_dot = QtWidgets.QLabel()
        brand_dot.setObjectName('iiBrandDot')
        heading.addWidget(brand_dot)
        title = _label('配体接触对比')
        title.setObjectName('iiHeading')
        title.setWordWrap(False)
        heading.addWidget(title)
        self.summary = _label('', True)
        self.summary.setWordWrap(False)
        self.summary.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        heading.addWidget(self.summary, 1)

        self.batch_button = QtWidgets.QPushButton('批量添加配体…')
        self.batch_button.setObjectName('iiSecondaryBtn')
        self.batch_button.setProperty('compact', True)
        self.batch_button.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)
        self.batch_button.setToolTip('选定 1 个受体并勾选多个配体或对接 Pose，后台依次分析后直接加入本对比矩阵')
        self.batch_button.clicked.connect(self.batch_requested.emit)
        heading.addWidget(self.batch_button)
        self.issues_button = QtWidgets.QPushButton('对应检查')
        self.issues_button.setObjectName('iiWarnPill')
        self.issues_button.setProperty('hasWarnings', True)
        self.issues_button.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)
        self.issues_button.clicked.connect(self.open_issues)
        heading.addWidget(self.issues_button)
        self.settings_button = QtWidgets.QPushButton('对应设置')
        self.mapping_button = self.settings_button
        self.settings_button.setObjectName('iiComparisonQuiet')
        self.settings_button.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)
        self.settings_button.clicked.connect(self.open_mapping)
        heading.addWidget(self.settings_button)
        self.more_button = QtWidgets.QPushButton('更多体系')
        self.more_button.setObjectName('iiComparisonQuiet')
        self.more_button.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)
        self.more_button.setCheckable(True)
        self.more_button.toggled.connect(self._toggle_systems)
        heading.addWidget(self.more_button)
        self.build_button = QtWidgets.QPushButton('刷新')
        self.build_button.setObjectName('iiComparisonQuiet')
        self.build_button.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)
        self.build_button.setToolTip('选择体系或修改对应后自动更新；需要时可重新生成当前对比。')
        self.build_button.clicked.connect(self.generate)
        heading.addWidget(self.build_button)
        layout.addLayout(heading)

        selection = QtWidgets.QHBoxLayout()
        selection.setSpacing(8)
        self.primary = [TargetComboBox(), TargetComboBox()]
        for column, (box, badge_id) in enumerate(zip(self.primary, ('iiA', 'iiB'))):
            if column == 1:
                arrow = _label('↔', True)
                arrow.setWordWrap(False)
                selection.addWidget(arrow)
            badge = _label('体系 ' + str(column + 1))
            badge.setObjectName(badge_id)
            badge.setWordWrap(False)
            selection.addWidget(badge)
            box.setMinimumWidth(0)
            box.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
            selection.addWidget(box, 1)
            box.currentIndexChanged.connect(self._primary_changed)
        layout.addLayout(selection)

        self.systems = QtWidgets.QListWidget()
        self.systems.setObjectName('iiFingerprintSystems')
        self.systems.setMaximumHeight(105)
        self.systems.setMinimumHeight(65)
        self.systems.hide()
        self.extra_panel = self.systems
        self.systems.itemChanged.connect(self._extras_changed)
        layout.addWidget(self.systems)

        # Compact clickable KPI pills (shared / only-1 / only-2 / NA) + numbering note
        kpi_row = QtWidgets.QHBoxLayout()
        kpi_row.setSpacing(6)
        self.kpi_pills = {}
        for key, text, role, mode in (
            ('shared', '共同 0', 'ok', 'shared'),
            ('lost', '仅体系1 0', 'side_a', 'different'),
            ('new', '仅体系2 0', 'side_b', 'different'),
            ('unavailable', 'NA 0', 'warn', 'unavailable'),
        ):
            pill = QtWidgets.QPushButton(text)
            pill.setObjectName('iiCmpKpi_' + role)
            pill.setCursor(QtCore.Qt.PointingHandCursor)
            pill.setToolTip('点击切换到“差异明细”并筛选此类记录')
            pill.clicked.connect(lambda _c=False, m=mode: self._jump_detail_filter(m))
            pill.hide()
            kpi_row.addWidget(pill)
            self.kpi_pills[key] = pill
        self.numbering = _label('', True)
        self.numbering.setWordWrap(False)
        self.numbering.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        kpi_row.addWidget(self.numbering, 1)
        layout.addLayout(kpi_row)

        self.status = _label('请选择两个已分析体系。', True)
        layout.addWidget(self.status)

        self.matrix_filters = QtWidgets.QWidget()
        filters = QtWidgets.QHBoxLayout(self.matrix_filters)
        filters.setContentsMargins(0, 0, 0, 0)
        self.search = QtWidgets.QLineEdit()
        self.search.setPlaceholderText('搜索残基，如 ASP231')
        self.search.setClearButtonEnabled(True)
        self.search.setMinimumWidth(0)
        self.search.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.search.textChanged.connect(self._fill_matrix)
        filters.addWidget(self.search, 1)
        self.filter = TargetComboBox()
        for value, text in (('contact', '有接触位点'), ('different', '接触差异'),
                            ('shared', '共同接触'), ('unavailable', '需核查 / NA'),
                            ('all', '全部受体位点')):
            self.filter.addItem(text, value)
        self.filter.setToolTip('各筛选独立：共同接触也可能伴随其它差异。差异按至少两个可比较体系判断。')
        self.filter.currentIndexChanged.connect(self._fill_matrix)
        filters.addWidget(self.filter)

        self.splitter = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.splitter.setChildrenCollapsible(False)
        matrix_pane = QtWidgets.QWidget()
        ml = QtWidgets.QVBoxLayout(matrix_pane)
        ml.setContentsMargins(0, 4, 0, 0)
        ml.setSpacing(5)
        # Compact 8-type semantic toggle bar synced across Matrix & Details
        chip_bar = QtWidgets.QHBoxLayout()
        chip_bar.setContentsMargins(0, 0, 0, 0)
        chip_bar.setSpacing(5)
        self.type_chips = {}
        for kind in KINDS:
            chip = QtWidgets.QPushButton(TYPE_NAMES[kind])
            chip.setObjectName('iiCmpTypeChip')
            chip.setProperty('kind', kind)
            chip.setCheckable(True)
            chip.setChecked(True)
            chip.setCursor(QtCore.Qt.PointingHandCursor)
            chip.setToolTip('显示 / 隐藏“{}”列及差异明细'.format(TYPE_NAMES[kind]))
            chip.toggled.connect(self._sync_type_filters)
            chip_bar.addWidget(chip)
            self.type_chips[kind] = chip
        chip_bar.addStretch(1)
        self.type_reset_button = QtWidgets.QPushButton('全部类型')
        self.type_reset_button.setObjectName('iiComparisonQuiet')
        self.type_reset_button.setEnabled(False)
        self.type_reset_button.clicked.connect(self._reset_type_filters)
        chip_bar.addWidget(self.type_reset_button)
        ml.addLayout(chip_bar)
        self.empty = _label('准备对比中。')
        self.empty.setAlignment(QtCore.Qt.AlignCenter)
        ml.addWidget(self.empty)
        self.matrix_table = TypedFingerprintTable(self.theme)
        self.matrix_table.set_compact_system_labels(True)
        self.matrix_table.setMinimumHeight(125)
        self.delegate = self.matrix_table.delegate
        self.matrix_table.currentCellChanged.connect(self._show_cell)
        ml.addWidget(self.matrix_table, 1)

        self.result_views = QtWidgets.QTabWidget()
        self.result_views.addTab(matrix_pane, '矩阵总览')
        self.details_panel = ComparisonDetailsPanel(self.theme)
        self.details_panel.set_embedded(True)
        self.details_panel.feature_selected.connect(self._detail_selected)
        self.result_views.addTab(self.details_panel, '差异明细')
        self.result_views.setTabToolTip(1, '对照上方体系 1 与体系 2，保留两侧条数、最近距离及原始证据。更多体系请在矩阵总览查看。')
        self._mapping_pane = _MappingTabHost(self)
        self._mapping_dialog = self._mapping_pane
        self.result_views.addTab(self._mapping_pane, '位点对应与核查')
        self.result_views.setTabToolTip(2, '编号来源只决定位点名称；选中的体系都参与比较。缺失、突变和无法确认的对应保留为 NA。')

        self.view_tools = _ViewTools()
        self.view_tools.setObjectName('iiComparisonViewTools')
        self.view_tools.addWidget(self.matrix_filters)
        self.view_tools.addWidget(self.details_panel.take_toolbar())
        self.view_tools.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)

        left_pane = QtWidgets.QWidget()
        left_layout = QtWidgets.QVBoxLayout(left_pane)
        left_layout.setContentsMargins(0, 0, 0, 0)
        left_layout.setSpacing(6)
        left_layout.addWidget(self.view_tools)
        left_layout.addWidget(self.result_views, 1)
        self.splitter.addWidget(left_pane)

        self.evidence_pane = ComparisonEvidencePane(self.theme)
        self.evidence_pane.setMinimumHeight(90)
        self.evidence_system = self.evidence_pane.system
        self.evidence_system.currentIndexChanged.connect(self._show_detail_evidence)
        self.cell_caption = self.evidence_pane.caption
        self.evidence = self.evidence_pane.table
        self.measure = self.evidence_pane.measure
        self.locate_button = self.evidence_pane.locate
        self.evidence.itemSelectionChanged.connect(self._sync_locate)
        self.evidence.itemDoubleClicked.connect(lambda *_: self._locate())
        self.locate_button.clicked.connect(self._locate)
        self.splitter.addWidget(self.evidence_pane)
        self.splitter.setStretchFactor(0, 3)
        self.splitter.setStretchFactor(1, 1)
        layout.addWidget(self.splitter, 1)

        self.legend = _label('实色 符合判据　空心 候选　— 无接触　NA 不可比较', True)
        self.legend.setMinimumWidth(0)
        self.legend.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.legend.setToolTip('实色为符合判据，空心为候选；— 仅表示可比较但无该类接触，NA 不作为接触丢失。')
        bottom = QtWidgets.QHBoxLayout()
        bottom.addWidget(self.legend, 1)
        self.export_button = ActionButton('导出')
        self.export_button.setObjectName('iiExport')
        self.export_button.setMinimumWidth(95)
        self.export_menu = make_menu(self, self.theme)
        self.csv_button = self.export_menu.addAction('CSV 表格', lambda: self._export('csv'))
        self.json_button = self.export_menu.addAction('JSON 数据', lambda: self._export('json'))
        self.export_button.setMenu(self.export_menu)
        bottom.addWidget(self.export_button)
        close = QtWidgets.QPushButton('关闭')
        close.setObjectName('iiSecondaryBtn')
        close.clicked.connect(self.close)
        bottom.addWidget(close)
        layout.addLayout(bottom)
        self.result_views.currentChanged.connect(self._view_changed)
        self.set_theme(self.theme)
        self.set_records(records)
        self._sync_splitter()
        scaffold.finalize()

    def _on_language_change(self):
        self.matrix_table.fit_columns()
        self._fit_evidence_columns()

    def _fit_evidence_columns(self):
        header = self.evidence.horizontalHeader()
        fm = header.fontMetrics()
        dist_item = self.evidence.horizontalHeaderItem(1)
        label = dist_item.text() if dist_item is not None else '距离 / Å'
        self.evidence.setColumnWidth(1, max(80, fm.horizontalAdvance(tr(label)) + 24))

    def _ensure_mapping_dialog(self):
        if not self._mapping_built:
            self._mapping_built = True
            self._setup_mapping_dialog()
            if self.theme is not None:
                self._theme_mapping_dialog(self.theme)
            self._sync_reference()
            self._populate_mapping_controls()
            self._fill_residues()
            if not is_default_language():
                retranslate_widget_tree(self._mapping_pane)

    def materialize_all(self):
        """Construct lazy mapping dialog and tables for audits."""
        self._ensure_mapping_dialog()

    @property
    def mapping_dialog(self):
        self._ensure_mapping_dialog()
        return self._mapping_dialog

    @property
    def reference(self):
        self._ensure_mapping_dialog()
        return self._reference

    @property
    def mapping_table(self):
        self._ensure_mapping_dialog()
        return self._mapping_table

    @property
    def details_target(self):
        self._ensure_mapping_dialog()
        return self._details_target

    @property
    def residues(self):
        self._ensure_mapping_dialog()
        return self._residues

    @property
    def issues(self):
        self._ensure_mapping_dialog()
        return self._issues

    @property
    def mapping_status(self):
        self._ensure_mapping_dialog()
        return self._mapping_status

    @property
    def tabs(self):
        self._ensure_mapping_dialog()
        return self._tabs

    @property
    def intro(self):
        self._ensure_mapping_dialog()
        return self._intro

    @property
    def suggest_button(self):
        self._ensure_mapping_dialog()
        return self._suggest_button

    def _setup_mapping_dialog(self):
        pane = self._mapping_pane
        layout = QtWidgets.QVBoxLayout(pane)
        layout.setContentsMargins(0, 8, 0, 0)
        layout.setSpacing(6)
        self._intro = _label('编号来源只决定位点名称；选中的体系都参与比较。缺失、突变和无法确认的对应保留为 NA。', True)
        layout.addWidget(self._intro)
        top = QtWidgets.QHBoxLayout()
        top.addWidget(_label('行编号来源'))
        self._reference = TargetComboBox()
        self._reference.currentIndexChanged.connect(self._on_reference_combo_changed)
        top.addWidget(self._reference, 1)
        self._suggest_button = QtWidgets.QPushButton('重新建议对应')
        self._suggest_button.setObjectName('iiSecondaryBtn')
        self._suggest_button.setProperty('compact', True)
        self._suggest_button.clicked.connect(self._suggest)
        top.addWidget(self._suggest_button)
        layout.addLayout(top)
        self._tabs = QtWidgets.QTabWidget()
        self._mapping_table = _table(['体系', '编号来源链', '对应受体链', '可比较 / 对齐', '说明'])
        self._tabs.addTab(self._mapping_table, '受体链对应')
        detail = QtWidgets.QWidget()
        dl = QtWidgets.QVBoxLayout(detail)
        dl.setContentsMargins(0, 8, 0, 0)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(_label('查看体系'))
        self._details_target = TargetComboBox()
        self._details_target.currentIndexChanged.connect(self._fill_residues)
        bar.addWidget(self._details_target, 1)
        dl.addLayout(bar)
        self._residues = _table(['编号来源残基', '对应残基', '状态', '说明'])
        dl.addWidget(self._residues, 1)
        self._tabs.addTab(detail, '残基明细')
        self._issues = _table(['体系', '受体位点', '情况', '说明'])
        self._issues.itemDoubleClicked.connect(self._open_issue)
        self._tabs.addTab(self._issues, '需核查与未对应')
        self._tabs.currentChanged.connect(lambda index: self._fill_issues() if index == 2 else None)
        layout.addWidget(self._tabs, 1)
        self._mapping_status = _label('双击异常条目，可在主窗口查看该体系的原始证据。', True)
        layout.addWidget(self._mapping_status)

    def _on_reference_combo_changed(self, _index):
        if not self._mapping_built:
            return
        self._reference_index = self._reference.currentData()
        self._suggest()

    def _theme_mapping_dialog(self, theme):
        for table in (self._mapping_table, self._residues, self._issues):
            apply_table_header_style(table, theme, row_height=32, background_key='raised', hide_vertical=True, no_frame=False)
            table.viewport().update()

    def set_theme(self, theme):
        self.theme = theme
        chip_css = []
        for kind in KINDS:
            fg, bg, border = theme.category_tint(kind_color(kind, theme.dark))
            chip_css.append(
                'QPushButton#iiCmpTypeChip[kind="{k}"]:checked {{color:{fg}; background:{bg}; border:1px solid {bd};}}'
                .format(k=kind, fg=fg, bg=bg, bd=border)
            )
        extra_css = (
            'QSplitter::handle {background:%(border)s;width:1px;height:1px;}'
            'QTabWidget::pane {border:0;}'
            'QStackedWidget#iiComparisonViewTools QLineEdit {font-size:%(font_small)spx;min-height:%(compact_inner_h)spx;max-height:%(compact_inner_h)spx;padding:0 8px;border-radius:6px;}'
            'QStackedWidget#iiComparisonViewTools QComboBox {font-size:%(font_small)spx;min-height:%(compact_inner_h)spx;max-height:%(compact_inner_h)spx;padding:0 26px 0 8px;border-radius:6px;}'
            % theme.values
        ) + ''.join(chip_css)
        apply_dialog_theme(self, theme, extra_qss=extra_css)
        if self._mapping_built:
            self._theme_mapping_dialog(theme)
        self.evidence_pane.setPalette(theme.palette(self.evidence_pane.palette()))
        self.evidence_pane.setAutoFillBackground(True)
        self.systems.setPalette(theme.palette(self.systems.palette()))
        self.systems.viewport().setPalette(theme.palette(self.systems.viewport().palette()))
        self.systems.viewport().setAutoFillBackground(True)
        apply_table_header_style(self.evidence, theme, row_height=36, background_key='raised', hide_vertical=True, no_frame=False)
        self.evidence.viewport().update()
        self.matrix_table.set_theme(theme)
        self.details_panel.set_theme(theme)
        self.evidence_pane.set_theme(theme)
        self._fit_evidence_columns()

    def set_records(self, records):
        records = [r['result'] if 'result' in r else r for r in records]
        if records and len(records) == len(self.records) and all(a is b for a, b in zip(records, self.records)):
            if self.matrix is None and self.build_button.isEnabled():
                self._generation_timer.start(0)
            return
        self._invalidate()
        self._building = True
        self.records = records
        self._extra_indices = set()
        self.systems.clear()
        for box in self.primary:
            box.clear()
        for index, record in enumerate(records):
            text = comparison_label(record)
            for box in self.primary:
                box.addItem(text, index)
                box.setItemData(index, text, QtCore.Qt.ToolTipRole)
            item = QtWidgets.QListWidgetItem(text)
            item.setData(QtCore.Qt.UserRole, index)
            item.setToolTip(text)
            item.setFlags(item.flags() | QtCore.Qt.ItemIsUserCheckable)
            item.setCheckState(QtCore.Qt.Unchecked)
            self.systems.addItem(item)
        self.primary[0].setCurrentIndex(0 if records else -1)
        self.primary[1].setCurrentIndex(1 if len(records) > 1 else -1)
        self._primary_indices = tuple(box.currentData() for box in self.primary)
        self._sync_system_checks()
        self._sync_reference()
        self.more_button.setEnabled(len(records) > 2)
        self._building = False
        self._suggest()

    def _selected(self):
        indices = []
        for index in list(box.currentData() for box in self.primary) + sorted(self._extra_indices):
            if index is not None and 0 <= index < len(self.records) and index not in indices:
                indices.append(index)
        return indices

    def _sync_system_checks(self):
        blocker = QtCore.QSignalBlocker(self.systems)
        primary = [box.currentData() for box in self.primary]
        selected = self._selected()
        for row in range(self.systems.count()):
            item = self.systems.item(row)
            index = item.data(QtCore.Qt.UserRole)
            item.setCheckState(QtCore.Qt.Checked if index in primary or index in self._extra_indices
                               else QtCore.Qt.Unchecked)
            prefix = '体系 {} · '.format(selected.index(index) + 1) if index in selected else ''
            item.setText(prefix + comparison_label(self.records[index]))
        del blocker

    def _sync_reference(self):
        selected = self._selected()
        current = self._reference.currentData() if self._mapping_built else self._reference_index
        chosen = current if current in selected else (selected[0] if selected else None)
        self._reference_index = chosen
        if not self._mapping_built:
            return
        blocker = QtCore.QSignalBlocker(self._reference)
        self._reference.clear()
        for index in selected:
            self._reference.addItem(comparison_label(self.records[index]), index)
        self._reference.setCurrentIndex(self._reference.findData(chosen) if chosen is not None else -1)
        del blocker
        self.numbering.setText(tr('编号沿用 ' + comparison_label(self.records[chosen])) if chosen is not None else '')
        self.numbering.setToolTip(tr('编号来源用于建立受体位点对应，不代表标准答案；可在“位点对应与核查”标签页修改。'))

    def _primary_changed(self, *_):
        if self._building:
            return
        current = tuple(box.currentData() for box in self.primary)
        self._extra_indices.difference_update(self._primary_indices)
        self._extra_indices.difference_update(current)
        self._primary_indices = current
        self._sync_system_checks()
        self._sync_reference()
        self._toggle_systems(self.more_button.isChecked())
        self._suggest()

    def _extras_changed(self, item):
        if self._building:
            return
        primary = {box.currentData() for box in self.primary}
        index = item.data(QtCore.Qt.UserRole)
        if index not in primary:
            if item.checkState() == QtCore.Qt.Checked:
                self._extra_indices.add(index)
            else:
                self._extra_indices.discard(index)
        self._sync_system_checks()
        self._sync_reference()
        self._suggest()

    def _toggle_systems(self, checked):
        self.systems.setVisible(checked)
        count = len(self._extra_indices)
        self.more_button.setText(('收起体系' if checked else '更多体系') + (' · {}'.format(count) if count else ''))

    def _invalidate(self):
        self._generation_timer.stop()
        self.matrix, self._matrix_records = None, []
        self.pair_comparison, self._detail_feature = None, None
        self.details_panel.clear_comparison()
        self.evidence_system.clear()
        self._shown_rows, self._source_rows = [], []
        self._active_column, self._issues_dirty = None, True
        self.matrix_table.clear_matrix()
        self.evidence.setRowCount(0)
        if self._mapping_built:
            self._issues.setRowCount(0)
            self._residues.setRowCount(0)
        self.summary.setText('等待更新对比')
        self.cell_caption.setText('体系或对应已变更，正在更新。')
        self.cell_caption.show()
        self.measure.clear()
        self.status.show()
        self.empty.setText('正在检查所选体系与受体对应。')
        self.empty.show()
        self.issues_button.setText('对应检查')
        self.issues_button.setEnabled(False)
        self.issues_button.hide()
        for pill in self.kpi_pills.values():
            pill.hide()
        self.export_button.setEnabled(False)
        for button in (self.csv_button, self.json_button, self.locate_button):
            button.setEnabled(False)

    def _selection_error(self):
        first, second = (box.currentData() for box in self.primary)
        if first is None or second is None or len(self.records) < 2:
            return '当前不足两个已分析体系；请点击右上角「批量添加配体…」一键批量分析多配体／对接 Pose，或在主面板分别分析后保留体系。'
        if first == second:
            return '体系 1 和体系 2 相同，请选择两个不同的已分析体系。'
        return ''

    def _populate_mapping_controls(self):
        if not self._mapping_built:
            return
        self._mapping_boxes = []
        self._mapping_table.setRowCount(0)
        self._details_target.clear()
        reference = self._reference_index
        if reference is None or reference not in self._selected():
            return
        for index in self._selected():
            if index == reference:
                continue
            record = self.records[index]
            self._details_target.addItem(comparison_label(record), index)
            proposal = self._mapping_proposals.get(index)
            if isinstance(proposal, str):
                row = self._mapping_table.rowCount()
                self._mapping_table.insertRow(row)
                for col, value in enumerate((comparison_label(record), '—', '无法建立对应', 'NA', proposal)):
                    self._mapping_table.setItem(row, col, _item(value))
                continue
            if not proposal:
                continue
            suggested = self._maps.get(index) or {
                tuple(c['reference_chain']): c.get('target_chain') for c in proposal['chains']
            }
            for chain in proposal['reference_chains']:
                row = self._mapping_table.rowCount()
                self._mapping_table.insertRow(row)
                self._mapping_table.setItem(row, 0, _item(comparison_label(record)))
                self._mapping_table.setItem(row, 1, _item(chain['label']))
                box = TargetComboBox()
                box.addItem('未指定 / NA', None)
                for target in proposal['target_chains']:
                    box.addItem(target['label'], tuple(target['key']))
                target_key = suggested.get(tuple(chain['key']))
                box.setCurrentIndex(next((i for i in range(1, box.count())
                    if target_key is not None and tuple(box.itemData(i)) == tuple(target_key)), 0))
                box.currentIndexChanged.connect(self._review)
                self._mapping_table.setCellWidget(row, 2, box)
                self._mapping_table.setRowHeight(row, 38)
                self._mapping_boxes.append((row, index, tuple(chain['key']), box))
        self._sync_mapping_table_review()

    def _sync_mapping_table_review(self):
        if not self._mapping_built:
            return
        for index, reviewed in self._reviewed.items():
            mapping, reason = reviewed.get('mapping'), reviewed.get('reason', '')
            for row, target_index, key, _box in self._mapping_boxes:
                if target_index != index:
                    continue
                chain = next((c for c in (mapping or {}).get('chains', ())
                              if tuple(c['reference_chain']) == key), {})
                score = '{} / {}'.format(chain.get('usable', 0), chain.get('aligned', 0))
                explanation = reason or chain.get('reason') or '自动对应；缺失、突变等位点保留为 NA。'
                self._mapping_table.setItem(row, 3, _item(score))
                self._mapping_table.setItem(row, 4, _item(explanation))
        self._mapping_table.resizeColumnsToContents()
        for column, width in ((0, 210), (1, 180), (2, 225), (3, 112)):
            self._mapping_table.setColumnWidth(column, width)

    def _suggest(self, *_):
        if self._building:
            return
        self._invalidate()
        self._building = True
        self._mapping_boxes, self._maps, self._reviewed = [], {}, {}
        self._mapping_proposals = {}
        reference = self._reference.currentData() if self._mapping_built else self._reference_index
        self._reference_index = reference
        try:
            problem = self._selection_error()
            if problem:
                raise ComparisonError(problem)
            if reference is None or reference not in self._selected():
                raise ComparisonError('请在对应设置中选择一个已参与比较的编号来源。')
            self.numbering.setText(tr('编号沿用 ' + comparison_label(self.records[reference])))
            for index in self._selected():
                if index == reference:
                    continue
                record = self.records[index]
                try:
                    proposal = plan_mapping(self.records[reference], record)
                except (ComparisonError, KeyError, TypeError, ValueError) as error:
                    self._mapping_proposals[index] = str(error)
                    continue
                self._mapping_proposals[index] = proposal
                self._maps[index] = {
                    tuple(c['reference_chain']): tuple(c['target_chain'])
                    for c in proposal['chains']
                    if c.get('target_chain') is not None
                }
            if self._mapping_built:
                self._populate_mapping_controls()
        except (ComparisonError, KeyError, TypeError, ValueError) as error:
            self.status.setText(str(error))
            self.empty.setText(str(error))
            self.build_button.setEnabled(False)
            self._building = False
            return
        self._building = False
        self._review()

    def _review(self, *_):
        if self._building:
            return
        self._invalidate()
        self._reviewed = {}
        ref = self._reference.currentData() if self._mapping_built else self._reference_index
        self._reference_index = ref
        if self._mapping_built:
            self._maps = {}
            for _row, index, key, box in self._mapping_boxes:
                self._maps.setdefault(index, {})
                if box.currentData() is not None:
                    self._maps[index][key] = tuple(box.currentData())
        try:
            problem = self._selection_error()
            if problem:
                raise ComparisonError(problem)
            if ref is None or ref not in self._selected():
                raise ComparisonError('编号来源未参与当前对比。')
            invalid = comparison_blocker(self.records[ref], self.records[ref])
            if invalid:
                raise ComparisonError('编号来源无效：' + invalid)
            notes = []
            for index in self._selected():
                if index == ref:
                    continue
                reason = comparison_blocker(self.records[ref], self.records[index])
                try:
                    mapping = plan_mapping(self.records[ref], self.records[index], self._maps.get(index, {}))
                except (ComparisonError, KeyError, TypeError, ValueError) as error:
                    mapping = None
                    reason = (reason + ' ' + str(error)).strip()
                self._reviewed[index] = dict(mapping=mapping, reason=reason)
                if reason:
                    notes.append(comparison_label(self.records[index]) + '：整列 NA，' + reason)
            self.status.setText('正在更新 {} 个体系的接触对比。'.format(len(self._selected())))
            self.status.setToolTip('\n'.join(notes))
            self.build_button.setEnabled(True)
            if self._mapping_built:
                self._sync_mapping_table_review()
                self._fill_residues()
            self._generation_timer.start(0)
        except (ComparisonError, KeyError, TypeError, ValueError) as error:
            self.status.setText(str(error))
            self.empty.setText(str(error))
            self.build_button.setEnabled(False)

    def _fill_residues(self, *_):
        if not self._mapping_built or self._building:
            return
        self._residues.setRowCount(0)
        mapping = self._reviewed.get(self._details_target.currentData(), {}).get('mapping') or {}
        for pair in mapping.get('pairs', []) + mapping.get('missing', []):
            row = self._residues.rowCount()
            self._residues.insertRow(row)
            values = (residue_label(pair['reference_residue']) if pair['reference_residue'] else '—',
                      residue_label(pair['target_residue']) if pair['target_residue'] else '—',
                      _STATES.get(pair['status'], pair['status']), pair.get('reason', ''))
            for column, value in enumerate(values):
                self._residues.setItem(row, column, _item(value))
        self._residues.resizeColumnsToContents()

    def generate(self, *_):
        self._generation_timer.stop()
        try:
            problem = self._selection_error()
            if problem:
                raise ComparisonError(problem)
            indices = self._selected()
            records = [self.records[i] for i in indices]
            ref_id = self._reference.currentData() if self._mapping_built else self._reference_index
            reference = indices.index(ref_id)
            maps = {new: self._maps[old] for new, old in enumerate(indices) if old in self._maps}
            matrix = build_fingerprint(records, reference, maps)
            self.matrix, self._matrix_records = matrix, records
            self.pair_comparison = build_pair_details(matrix, 0, 1)
            self.details_panel.set_comparison(self.pair_comparison)
            self.csv_button.setEnabled(True)
            self.json_button.setEnabled(True)
            self.export_button.setEnabled(True)
            self.status.setText('每组为同一受体位点；各体系分别占一行。点击类型格子查看原始证据。')
            self._issues_dirty = True
            na_count = sum(row['has_unavailable'] for row in matrix['rows'])
            unmapped = sum(len(column['unmapped_contacts']) for column in matrix['columns'])
            self.issues_button.setText('需核查 {}'.format(na_count + unmapped))
            self.issues_button.setVisible(bool(na_count or unmapped))
            self.issues_button.setEnabled(True)
            self.issues_button.setToolTip('不可比较 {} 个受体位点；未对应接触 {} 处。点击查看原因和原始证据。'.format(na_count, unmapped))
            self._update_kpi_pills()
            self._fill_matrix()
            self._sync_type_filters()
            self._view_changed(self.result_views.currentIndex())
            if self._mapping_dialog is not None and self._mapping_dialog.isVisible() and self._tabs.currentIndex() == 2:
                self._fill_issues()
            if not is_default_language() and not is_live_retranslating():
                retranslate_widget_tree(self)
        except (ComparisonError, ValueError, KeyError, TypeError) as error:
            self._invalidate()
            self.status.setText(str(error))
            self.empty.setText(str(error))

    def _fill_matrix(self, *_):
        if self.matrix is None:
            return
        matrix = self.matrix
        self._shown_rows = select_rows(matrix, self.filter.currentData(), self.search.text())
        self.matrix_table.set_matrix(matrix, self._shown_rows)
        self.summary.setText('{} 个体系 · {} / {} 个位点'.format(
            len(matrix['columns']), len(self._shown_rows), len(matrix['rows'])))
        self.summary.setToolTip(self.summary.text())
        self._source_rows, self._active_column = [], None
        self.evidence.setRowCount(0)
        self.measure.clear()
        self.locate_button.setEnabled(False)
        self.empty.setVisible(not self._shown_rows)
        if not self._shown_rows:
            self.empty.setText('当前筛选没有位点。可清空搜索、切换“全部受体位点”，或查看“需核查与未对应”。')
            self.cell_caption.setText('当前没有选中的原始接触。')
            self.cell_caption.show()
            return
        count = len(matrix['columns'])
        selected = (0, 1)
        found = False
        for visible, source_row in enumerate(self._shown_rows):
            for column, cell in enumerate(matrix['rows'][source_row]['cells']):
                features = cell['observed_features']
                if features:
                    kind_column = 2 if cell['state'] == 'unavailable' else 2 + KINDS.index(features[0]['type'])
                    selected = visible * count + column, kind_column
                    found = True
                    break
            if found:
                break
        self.matrix_table.setCurrentCell(*selected)
        if self.result_views.currentIndex() == 0:
            self._show_cell(*selected)
        else:
            self._show_detail_evidence()

    def _show_cell(self, row, column, *_):
        if self.matrix is None or self.result_views.currentIndex() != 0:
            return
        source = self.matrix_table.source_at(row, column)
        if source is None:
            return
        source_row, system_index, kind = source
        cell = self.matrix['rows'][source_row]['cells'][system_index]
        features = [feature for feature in cell['observed_features'] if kind is None or feature['type'] == kind]
        identity = residue_label(cell['target_residue']) if cell['target_residue'] else '无明确对应'
        self._show_evidence(system_index, features, identity,
                            cell['reason'] if cell['state'] == 'unavailable' else '', kind)

    def set_view(self, view):
        """Both public entry methods reuse these views and their selections."""
        self.result_views.setCurrentIndex(1 if view == 'details' else 0)
        self._view_changed(self.result_views.currentIndex())

    def _view_changed(self, index):
        if index == 2:
            self._ensure_mapping_dialog()
            self.view_tools.hide()
            if self._tabs.currentIndex() == 2:
                self._fill_issues()
            return
        self.view_tools.show()
        details = index == 1
        self.view_tools.setCurrentIndex(index)
        self.legend.setText(tr('仅体系 1 / 2：单侧接触　NA：需核查' if details else
                               '实色 符合判据　空心 候选　— 无接触　NA 不可比较'))
        self.evidence_system.setVisible(details)
        self.status.setVisible(self.matrix is None)
        self.csv_button.setText(tr('导出明细 CSV' if details else '导出矩阵 CSV'))
        self.json_button.setText(tr('导出明细 JSON' if details else '导出矩阵 JSON'))
        self.export_button.setToolTip(tr('导出体系 1 / 2 的完整明细，保留 NA 与未对应接触；不受当前筛选影响。' if details else
                                         '导出完整矩阵，保留全部位点、NA 与未对应接触；不受当前筛选影响。'))
        self._source_rows, self._active_column = [], None
        self.evidence.setRowCount(0)
        self.measure.clear()
        self.locate_button.setEnabled(False)
        if self.matrix is None:
            return
        self._update_heading_summary()
        if details:
            counts = self.pair_comparison['counts'] if self.pair_comparison else {}
            self.status.setText('全部明细：共同 {} · 仅体系 1 {} · 仅体系 2 {} · 需核查 {}'.format(
                counts.get('shared', 0), counts.get('lost', 0), counts.get('new', 0), counts.get('unavailable', 0)))
            self._show_detail_evidence()
        else:
            self.status.setText('每组为同一受体位点；各体系分别占一行。点击类型格子查看原始证据。')
            row, column = self.matrix_table.currentRow(), self.matrix_table.currentColumn()
            if self.matrix_table.source_at(row, column) is None and self.matrix_table.rowCount():
                row, column = 0, 1
                self.matrix_table.setCurrentCell(row, column)
            if self.matrix_table.source_at(row, column) is not None:
                self._show_cell(row, column)
            else:
                self.cell_caption.setText('当前矩阵筛选没有位点。可清空搜索或切换“全部受体位点”。')

    def _update_kpi_pills(self):
        if self.pair_comparison is None:
            for pill in self.kpi_pills.values():
                pill.hide()
            return
        counts = self.pair_comparison.get('counts') or {}
        specs = (
            ('shared', '共同 {}', counts.get('shared', 0), True),
            ('lost', '仅体系1 {}', counts.get('lost', 0), True),
            ('new', '仅体系2 {}', counts.get('new', 0), True),
            ('unavailable', 'NA {}', counts.get('unavailable', 0), bool(counts.get('unavailable', 0))),
        )
        for key, template, number, visible in specs:
            pill = self.kpi_pills[key]
            pill.setText(template.format(number))
            pill.setVisible(visible)

    def _jump_detail_filter(self, mode):
        if self.pair_comparison is None:
            return
        self.set_view('details')
        self.details_panel.filter_rows(self.details_panel.search.text(), mode)

    def _sync_type_filters(self, *_):
        active = [kind for kind in KINDS if self.type_chips[kind].isChecked()]
        all_checked = len(active) == len(KINDS)
        self.type_reset_button.setEnabled(not all_checked)
        for offset, kind in enumerate(KINDS):
            self.matrix_table.setColumnHidden(2 + offset, not self.type_chips[kind].isChecked())
        self.details_panel.set_allowed_kinds(None if all_checked else active)

    def _reset_type_filters(self):
        for chip in self.type_chips.values():
            chip.blockSignals(True)
            chip.setChecked(True)
            chip.blockSignals(False)
        self._sync_type_filters()

    def _update_heading_summary(self):
        if self.matrix is None:
            return
        if self.result_views.currentIndex() == 1 and self.pair_comparison is not None:
            self.summary.setText('{} / {} 条明细'.format(len(self.details_panel._shown), len(self.pair_comparison['features'])))
        else:
            self.summary.setText('{} / {} 位点 · {} 个体系'.format(
                len(self._shown_rows), len(self.matrix['rows']), len(self.matrix['columns'])))
        self.summary.setToolTip(self.summary.text())

    def _detail_selected(self, feature):
        self._detail_feature = feature if isinstance(feature, dict) else None
        blocker = QtCore.QSignalBlocker(self.evidence_system)
        preferred = self.evidence_system.currentData()
        self.evidence_system.clear()
        if self._detail_feature is not None and self.matrix is not None:
            choices = []
            for number, prefix in enumerate(('reference', 'target'), 1):
                column = feature.get(prefix + '_column', number - 1)
                if not isinstance(column, int) or not 0 <= column < len(self.matrix['columns']):
                    continue
                choices.append((column, prefix))
                label = '体系 {} · {}'.format(number, self.matrix['columns'][column]['label'])
                self.evidence_system.addItem(label, column)
                self.evidence_system.setItemData(self.evidence_system.count()-1, label, QtCore.Qt.ToolTipRole)
            available = [column for column, prefix in choices if feature.get(prefix + '_rows')]
            chosen = preferred if preferred in available else (available[0] if available else
                                                              (choices[0][0] if choices else None))
            self.evidence_system.setCurrentIndex(self.evidence_system.findData(chosen))
        del blocker
        self._update_heading_summary()
        if self.result_views.currentIndex() == 1:
            self._show_detail_evidence()

    def _show_detail_evidence(self, *_):
        if self.result_views.currentIndex() != 1:
            return
        self._source_rows, self._active_column = [], None
        self.evidence.setRowCount(0)
        self.measure.clear()
        self.locate_button.setEnabled(False)
        feature, column = self._detail_feature, self.evidence_system.currentData()
        if self.matrix is None or feature is None or column is None:
            self.cell_caption.setText('当前明细筛选没有记录。可清除搜索或选择其它变化类型。')
            self.cell_caption.show()
            return
        prefix = 'reference' if column == feature.get('reference_column', 0) else 'target'
        identity = feature.get(prefix + '_residue')
        rows = feature.get(prefix + '_rows', [])
        kind = feature.get('type') if feature.get('type') in KINDS else None
        features = []
        if rows and kind:
            features.append(dict(type=kind, status=feature.get('status'),
                count=feature.get(prefix + '_count'),
                nearest_distance=feature.get(prefix + '_distance'), source_rows=list(rows),
                distance_definition=feature.get('distance_definition', '')))
        self._show_evidence(column, features, residue_label(identity) if identity else '未建立对应位点',
                            feature.get('reason', '') if feature['change'] == 'unavailable' else '', kind,
                            unmapped=feature.get('matrix_row') is None)
        if not rows and feature['change'] != 'unavailable':
            self.measure.setText('此侧未检出该类型与证据状态的接触记录。')

    def _show_evidence(self, column_index, features, identity, reason='', kind=None, unmapped=False):
        self._source_rows = []
        self.evidence.setRowCount(0)
        self.locate_button.setEnabled(False)
        self._active_column = column_index
        source = self.matrix['columns'][column_index]
        self.evidence_pane.set_context(self._matrix_records[source['record_index']], source['interactions'])
        full_caption = '体系 {} · {}'.format(column_index + 1, source['label'])
        if reason or not any(feature['source_rows'] for feature in features):
            full_caption += '\n' + identity + (' · ' + TYPE_NAMES[kind] if kind else '')
        self.cell_caption.setText(full_caption +
            ('\n' + ('未对应 / NA：' if unmapped else 'NA：') + reason + ' 原始接触仅供核查，不参与差异判断。' if reason else ''))
        self.cell_caption.setToolTip(source['label'] + '\n' + identity + ('\n' + reason if reason else ''))
        self.cell_caption.setVisible(self.result_views.currentIndex() == 0 or bool(reason) or
                                     not any(feature['source_rows'] for feature in features))
        rows = sorted({index for feature in features for index in feature['source_rows']})
        self._source_rows = [i for i in rows if isinstance(i, int) and 0 <= i < len(source['interactions'])]
        definitions = list(dict.fromkeys(DISTANCE_LABELS.get(feature['distance_definition'],
                                            feature['distance_definition']) for feature in features))
        measurement_hint = ('距离定义：' + '；'.join(definitions) if definitions else
                            ('该位点暂无可回查的原始接触。' if reason else
                             '该类型没有接触记录。' if kind else '该位点没有原始接触记录。'))
        for evidence_row, source_index in enumerate(self._source_rows):
            evidence = source['interactions'][source_index]
            self.evidence.insertRow(evidence_row)
            text = self.evidence_pane.contact_label(evidence)
            kind_lbl = TYPE_NAMES.get(evidence.get('type'), evidence.get('type', ''))
            status_lbl = '候选' if evidence.get('status') == 'candidate' else '符合判据'
            angle = evidence.get('angle')
            tip_parts = [
                trf('原始记录 {}', source_index + 1),
                '{} · {}'.format(kind_lbl, status_lbl),
                '{} ↔ {}'.format(evidence.get('a_residue', ''), evidence.get('b_residue', '')),
                trf('距离 {:.2f} Å', float(evidence['distance'])) + (
                    ' · ' + trf('角度 {:.1f}°', float(angle)) if angle is not None else ''
                ),
            ]
            if evidence.get('notes'):
                tip_parts.append(str(evidence['notes']))
            tip = '\n'.join(tip_parts)
            for col, value in enumerate((text, '{:.2f}'.format(evidence['distance']))):
                item = _item(value)
                item.setData(QtCore.Qt.UserRole, source_index)
                item.setToolTip(tip)
                self.evidence.setItem(evidence_row, col, item)
            self.evidence.setRowHeight(evidence_row, 36)
        if self._source_rows:
            self.evidence.selectRow(0)
        self.evidence_pane.sync_selection()
        if not self._source_rows:
            self.measure.setText(measurement_hint)
        self._sync_locate()

    def _fill_issues(self):
        if not self._issues_dirty:
            return
        self.issues.setRowCount(0)
        if self.matrix is None:
            return
        for source_row, row in enumerate(self.matrix['rows']):
            for column_index, cell in enumerate(row['cells']):
                if cell['state'] != 'unavailable':
                    continue
                reference = residue_label(row['reference_residue'])
                target = residue_label(cell['target_residue']) if cell['target_residue'] else '无明确对应'
                self._issue_row(column_index, reference + ' ↔ ' + target,
                    'NA · ' + _STATES.get(cell['mapping_status'], cell['mapping_status']), cell['reason'],
                    dict(kind='cell', source_row=source_row, column=column_index))
        for column_index, column in enumerate(self.matrix['columns']):
            for index, entry in enumerate(column['unmapped_contacts']):
                self._issue_row(column_index, residue_label(entry['target_residue']), '未对应接触',
                    (column['reason'] + ' ' + entry['reason']).strip(),
                    dict(kind='unmapped', index=index, column=column_index))
        self.issues.resizeColumnsToContents()
        for column, width in ((0, 220), (1, 265), (2, 130)):
            self.issues.setColumnWidth(column, width)
        self.mapping_status.setText('双击条目查看原始证据；NA 与未对应均不视为无接触。' if self.issues.rowCount()
                                    else '所选体系没有需核查或未对应的接触。')
        self._issues_dirty = False

    def _issue_row(self, column_index, identity, state, reason, payload):
        row = self.issues.rowCount()
        self.issues.insertRow(row)
        for column, value in enumerate((self.matrix['columns'][column_index]['label'], identity, state, reason)):
            item = _item(value)
            item.setData(QtCore.Qt.UserRole, payload)
            self.issues.setItem(row, column, item)

    def _open_issue(self, item):
        if self.matrix is None:
            return
        payload = item.data(QtCore.Qt.UserRole)
        if not isinstance(payload, dict):
            return
        self.result_views.setCurrentIndex(0)
        column = payload['column']
        if payload['kind'] == 'cell':
            source_row = payload['source_row']
            if source_row not in self._shown_rows:
                self.search.clear()
                self.filter.setCurrentIndex(self.filter.findData('unavailable'))
                self._fill_matrix()
            if source_row in self._shown_rows:
                row = self._shown_rows.index(source_row) * len(self.matrix['columns']) + column
                self.matrix_table.setCurrentCell(row, 2)
                self._show_cell(row, 2)
        else:
            source = self.matrix['columns'][column]
            entry = source['unmapped_contacts'][payload['index']]
            self.matrix_table.clearSelection()
            # The evidence now belongs to an item outside the matrix. Clear
            # its current index as well so clicking the former cell restores
            # that cell's source, even when its coordinates have not changed.
            self.matrix_table.selectionModel().clearCurrentIndex()
            self._show_evidence(column, entry['features'], residue_label(entry['target_residue']),
                                (source['reason'] + ' ' + entry['reason']).strip(), unmapped=True)

    def open_mapping(self, *_):
        self._ensure_mapping_dialog()
        self._tabs.setCurrentIndex(0)
        self.result_views.setCurrentWidget(self._mapping_pane)

    def _open_mapping(self, index=0):
        self.open_mapping()
        self._tabs.setCurrentIndex(index)

    def open_issues(self, *_):
        self._ensure_mapping_dialog()
        self._fill_issues()
        self._tabs.setCurrentIndex(2)
        self.result_views.setCurrentWidget(self._mapping_pane)

    @staticmethod
    def _contact_ends(record, evidence):
        atoms = {atom['id']: atom for atom in record.get('chemical_structure', {}).get('atoms', [])}
        parts = []
        for side in ('a', 'b'):
            identities = {tuple(str(atoms[i].get(k, '')) for k in ('object', 'segi', 'chain', 'resi', 'resn'))
                          for i in evidence.get(side + '_ids', []) if i in atoms}
            parts.append(' / '.join(residue_label(key) for key in sorted(identities)) or
                         str(evidence.get(side + '_residue', '')))
        return ' ↔ '.join(parts)

    def _sync_locate(self):
        self.locate_button.setEnabled(self.matrix is not None and self._active_column is not None and
                                      0 <= self.evidence.currentRow() < len(self._source_rows))

    def _locate(self, *_):
        row = self.evidence.currentRow()
        if self.matrix is None or self._active_column is None or not 0 <= row < len(self._source_rows):
            return
        column = self.matrix['columns'][self._active_column]
        self.contact_requested.emit(dict(result=self._matrix_records[column['record_index']],
                                         contact_index=self._source_rows[row]))

    def _export(self, suffix):
        if self.matrix is None:
            return
        details = self.result_views.currentIndex() == 1
        if details and self.pair_comparison is None:
            return
        from .i18n import tr
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self,
            tr('导出体系 1 / 2 完整差异明细' if details else '导出完整接触矩阵'),
            ('ligand-contact-differences.' if details else 'ligand-contact-fingerprint.') + suffix,
            suffix.upper() + ' (*.' + suffix + ')')
        if path:
            try:
                exporter = export_pair_details if details else export_fingerprint
                exporter(self.pair_comparison if details else self.matrix,
                         path if path.lower().endswith('.' + suffix) else path + '.' + suffix)
            except (OSError, ValueError, TypeError) as error:
                QtWidgets.QMessageBox.warning(self, tr('无法导出'), tr(str(error)))

    def _sync_splitter(self):
        if not hasattr(self, 'splitter'):
            return
        horizontal = self.width() >= 1020
        orientation = QtCore.Qt.Horizontal if horizontal else QtCore.Qt.Vertical
        if self.splitter.orientation() != orientation:
            self.splitter.setOrientation(orientation)
        self.evidence_pane.layout().setContentsMargins(10 if horizontal else 0, 0 if horizontal else 8, 0, 0)
        self.evidence_pane.setMinimumWidth(270 if horizontal else 0)
        self.matrix_table.setMinimumHeight(125 if horizontal else 46)
        self.splitter.setSizes([max(250, self.width() - 345), 310] if horizontal else [200, 120])

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._sync_splitter()

    def showEvent(self, event):
        super().showEvent(event)
        if self.matrix is None and self.build_button.isEnabled():
            self._generation_timer.start(0)

    def closeEvent(self, event):
        self._generation_timer.stop()
        super().closeEvent(event)
