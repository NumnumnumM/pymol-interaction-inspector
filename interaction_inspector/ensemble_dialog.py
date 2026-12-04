"""Multi-state PyMOL contact analysis with cancellable per-state snapshots."""
from copy import deepcopy
from pathlib import Path
from time import monotonic
import re
import weakref
from pymol import cmd
from pymol.Qt import QtCore, QtGui, QtWidgets
from . import bridge
from .ensemble_job import EnsembleJob
from .ensemble import export_ensemble
from .ensemble_tables import VirtualHeatmapTable, FrameStatusTable
from .ensemble_chart_data import build_chart_data, project_chart_data
from .ensemble_charts import EnsembleReportCanvas
from .trajectory_reader import TrajectoryReader
from .theme import PluginTheme, PANEL_STYLE, host_background
from .controls import (install_control_style, ChevronSpinBox, ChevronDoubleSpinBox,
                       TargetComboBox, ActionButton, line_icon)
from .fluent import install_fluent

KINDS = {'hbond':'氢键','hydrophobic':'疏水','salt_bridge':'盐桥',
         'pi_stacking':'π–π','cation_pi':'阳离子–π','water_bridge':'水桥'}


def _table(columns):
    table = QtWidgets.QTableWidget(0,len(columns))
    table.setHorizontalHeaderLabels(columns)
    table.setAlternatingRowColors(True)
    table.verticalHeader().hide()
    table.verticalHeader().setMinimumSectionSize(24)
    table.verticalHeader().setDefaultSectionSize(30)
    table.setWordWrap(False)
    table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    header = table.horizontalHeader()
    header_style = QtWidgets.QStyleFactory.create('Fusion')
    header_style.setParent(header)
    header.setStyle(header_style)
    header.setStretchLastSection(False)
    return table


def _residue(key):
    return '{} {} · {}链'.format(key[4],key[3],key[2] or '空')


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
    if parts and not re.search(r'\b(?:resn|resi)\s+',selection):
        if re.search(r'\bnot\s+polymer\.protein\b',selection):
            parts.append('非蛋白选区')
        elif re.search(r'\bpolymer\.protein\b',selection):
            parts.append('蛋白')
    caption = ' · '.join(parts) if parts else selection
    return caption if len(caption) <= 80 else caption[:77]+'…'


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
        self.resize(1240, 860)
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
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(20,16,20,14)
        outer.setSpacing(10)
        heading = QtWidgets.QHBoxLayout()
        title = QtWidgets.QLabel('接触变化 · 汇报画板')
        title.setObjectName('iiHeading')
        heading.addWidget(title)
        heading.addStretch(1)
        self.target_button = ActionButton('目标详情')
        self.target_button.setCheckable(True)
        self.target_button.setObjectName('iiTextAction')
        heading.addWidget(self.target_button)
        self.scope_button = ActionButton('分析范围')
        self.scope_button.setCheckable(True)
        heading.addWidget(self.scope_button)
        self.run_button = ActionButton('分析构象')
        self.run_button.setObjectName('iiRun')
        self.run_button.clicked.connect(self.run)
        self.cancel_button = ActionButton('取消')
        self.cancel_button.clicked.connect(self.cancel)
        heading.addWidget(self.run_button)
        heading.addWidget(self.cancel_button)
        outer.addLayout(heading)
        self.context_label = QtWidgets.QLabel('A：{}  ↔  B：{}'.format(
            _selection_caption(self.selection_a), _selection_caption(self.selection_b)))
        self.context_label.setTextFormat(QtCore.Qt.PlainText)
        self.context_label.setWordWrap(True)
        self.context_label.setToolTip('A：{}\nB：{}'.format(self.selection_a,self.selection_b))
        outer.addWidget(self.context_label)
        self.target_details = QtWidgets.QWidget()
        details = QtWidgets.QVBoxLayout(self.target_details)
        details.setContentsMargins(0,0,0,0)
        details.setSpacing(5)
        self.target_label = QtWidgets.QLabel('A：{}\nB：{}'.format(self.selection_a,self.selection_b))
        self.target_label.setTextFormat(QtCore.Qt.PlainText)
        self.target_label.setWordWrap(True)
        details.addWidget(self.target_label)
        purpose = QtWidgets.QHBoxLayout()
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
        self.scope_widget = QtWidgets.QWidget()
        scope = QtWidgets.QVBoxLayout(self.scope_widget)
        scope.setContentsMargins(0,0,0,0)
        scope.setSpacing(4)
        bar = QtWidgets.QHBoxLayout()
        try:
            objects = set(cmd.get_object_list('('+self.selection_a+') or ('+self.selection_b+')'))
            last_state = max([cmd.count_states(name) for name in objects] or [1])
        except Exception:
            last_state = 1
        for attr, text, value in (('first_state','起始',1), ('last_state','终止',last_state), ('stride','步长',1)):
            bar.addWidget(QtWidgets.QLabel(text))
            spin = ChevronSpinBox()
            spin.setRange(1,100000)
            spin.setValue(value)
            setattr(self,attr,spin)
            bar.addWidget(spin)
        bar.addStretch()
        scope.addLayout(bar)
        outer.addWidget(self.scope_widget)
        self.scope_button.toggled.connect(self.scope_widget.setVisible)
        self.scope_button.setChecked(True)
        self.progress = QtWidgets.QProgressBar()
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        outer.addWidget(self.progress)
        self.message = QtWidgets.QLabel(
            '当前目标仅检测到 1 个 state；载入多个构象后可统计出现比例。' if last_state <= 1 else
            '已检测到 {} 个 state；按残基对、类型和证据统计，失败或不兼容构象记为 NA。'.format(last_state))
        self.message.setToolTip('按残基对、相互作用类型和证据状态统计；失败或原子不匹配的构象记为 NA，不计入有效构象数。')
        self.message.setWordWrap(True)
        filter_bar = QtWidgets.QHBoxLayout()
        self.summary = QtWidgets.QLabel('尚未运行')
        self.summary.setWordWrap(True)
        filter_bar.addWidget(self.summary,1)
        filter_bar.addWidget(self.message,2)
        self.minimum_frequency = ChevronDoubleSpinBox()
        self.minimum_frequency.setRange(0,100)
        self.minimum_frequency.setSuffix(' %')
        self.minimum_frequency.setDecimals(1)
        self.minimum_frequency.setKeyboardTracking(False)
        self.minimum_frequency.valueChanged.connect(self._render)
        outer.addLayout(filter_bar)
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setObjectName('iiResultPages')
        self.chart_tab = QtWidgets.QWidget()
        chart_layout = QtWidgets.QHBoxLayout(self.chart_tab)
        chart_layout.setContentsMargins(0,12,0,0)
        chart_layout.setSpacing(18)
        self.chart_options_scroll = QtWidgets.QScrollArea()
        self.chart_options_scroll.setObjectName('iiReportOptionsScroll')
        self.chart_options_scroll.viewport().setObjectName('iiReportOptionsViewport')
        self.chart_options_scroll.setWidgetResizable(True)
        self.chart_options_scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.chart_options_scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.chart_options_scroll.setMinimumWidth(160)
        self.chart_options_scroll.setMaximumWidth(195)
        options_widget = self.chart_options = QtWidgets.QWidget()
        options_widget.setObjectName('iiReportOptions')
        options_widget.setAttribute(QtCore.Qt.WA_StyledBackground,True)
        options_layout = QtWidgets.QVBoxLayout(options_widget)
        options_layout.setContentsMargins(0,0,12,0)
        options_layout.setSpacing(8)
        def section(text):
            label = QtWidgets.QLabel(text)
            label.setObjectName('iiStepTitle')
            options_layout.addWidget(label)
        section('图表组合')
        for attr,text in (('chart_count_check','接触数量变化'),
                          ('chart_ranking_check','高频接触排行'),
                          ('chart_timeline_check','接触出现分布')):
            control = QtWidgets.QCheckBox(text)
            control.setChecked(True)
            setattr(self,attr,control)
            options_layout.addWidget(control)
            control.toggled.connect(self._update_report)
        section('高频接触数量')
        self.chart_top_n = ChevronSpinBox()
        self.chart_top_n.setRange(1,20)
        self.chart_top_n.setValue(6)
        self.chart_top_n.setKeyboardTracking(False)
        self.chart_top_n.setToolTip('排行和出现分布显示出现率最高的前 N 组；数量曲线包含全部筛选接触。')
        options_layout.addWidget(self.chart_top_n)
        section('最小出现率')
        options_layout.addWidget(self.minimum_frequency)
        section('画布背景')
        self.chart_background = TargetComboBox()
        self.chart_background.addItem('跟随 PyMOL','host')
        self.chart_background.addItem('深灰 · 演示','dark')
        self.chart_background.addItem('白底 · 汇报','light')
        options_layout.addWidget(self.chart_background)
        self.chart_background.setToolTip('仅调整图表画布和导出背景；插件界面继续使用 PyMOL 侧栏背景。')
        self.time_axis_check = QtWidgets.QCheckBox('使用时间轴 / ns')
        self.time_axis_check.setToolTip('仅用于按时间顺序排列的轨迹；请填写原始相邻帧的实际间隔，不能由帧数推断总时长。')
        options_layout.addWidget(self.time_axis_check)
        self.time_options = QtWidgets.QWidget()
        self.time_options.setObjectName('iiReportTimeOptions')
        time_layout = QtWidgets.QVBoxLayout(self.time_options)
        time_layout.setContentsMargins(0,0,0,0)
        time_layout.setSpacing(5)
        time_layout.addWidget(QtWidgets.QLabel('原始帧间隔 / ns'))
        self.frame_interval = ChevronDoubleSpinBox()
        self.frame_interval.setDecimals(6)
        self.frame_interval.setRange(.000001,1000000.)
        self.frame_interval.setValue(.01)
        self.frame_interval.setKeyboardTracking(False)
        time_layout.addWidget(self.frame_interval)
        time_layout.addWidget(QtWidgets.QLabel('原始首帧时间 / ns'))
        self.time_origin = ChevronDoubleSpinBox()
        self.time_origin.setDecimals(6)
        self.time_origin.setRange(-1e9,1e9)
        self.time_origin.setKeyboardTracking(False)
        self.time_origin.setToolTip('原始构象 1 的时间；分析起点不是 1 时，仍按原始构象编号换算。')
        time_layout.addWidget(self.time_origin)
        options_layout.addWidget(self.time_options)
        self.time_options.hide()
        section('图表格式')
        self.chart_format = TargetComboBox()
        self.chart_format.addItem('SVG · 矢量','.svg')
        self.chart_format.addItem('PDF · 矢量','.pdf')
        self.chart_format.addItem('PNG · 300 dpi','.png')
        options_layout.addWidget(self.chart_format)
        options_layout.addStretch(1)
        self.chart_options_scroll.setWidget(options_widget)
        chart_layout.addWidget(self.chart_options_scroll)
        self.report_scroll = QtWidgets.QScrollArea()
        self.report_scroll.setObjectName('iiReportPreviewScroll')
        self.report_scroll.viewport().setObjectName('iiReportPreviewViewport')
        self.report_scroll.setWidgetResizable(True)
        self.report_scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.report_canvas = EnsembleReportCanvas()
        if hasattr(self.report_canvas, 'contact_requested'):
            self.report_canvas.contact_requested.connect(self._activate_report_cell)
        self.report_scroll.setWidget(self.report_canvas)
        chart_layout.addWidget(self.report_scroll,1)
        self.chart_top_n.valueChanged.connect(self._update_report)
        self.chart_background.currentIndexChanged.connect(self._update_report)
        self.time_axis_check.toggled.connect(self.time_options.setVisible)
        self.time_axis_check.toggled.connect(self._update_report)
        self.frame_interval.valueChanged.connect(self._update_report)
        self.time_origin.valueChanged.connect(self._update_report)
        self.contacts = _table(['A 残基','B 残基','类型','证据','出现 / 有效构象','出现率',
                                '最小 / Å','中位 / Å','最大 / Å'])
        self.contacts.cellDoubleClicked.connect(self._activate_row)
        self.heatmap = VirtualHeatmapTable(theme or PluginTheme(host_background()))
        self.heatmap.doubleClicked.connect(lambda index: self._activate_cell(index.row(), index.column()))
        self.frames = FrameStatusTable(theme or PluginTheme(host_background()))
        self.tabs.addTab(self.chart_tab,'汇报画板')
        self.tabs.addTab(self.contacts,'接触统计')
        self.tabs.addTab(self.heatmap,'残基 × 构象')
        self.tabs.addTab(self.frames,'构象状态')
        outer.addWidget(self.tabs,1)
        footer = QtWidgets.QHBoxLayout()
        self.heatmap_note = QtWidgets.QLabel('双击统计行或热图中“出现”的格子定位该构象接触。')
        self.heatmap_note.setWordWrap(True)
        footer.addWidget(self.heatmap_note,1)
        self.export_button = ActionButton('完整数据')
        self.export_button.setToolTip('导出全部接触和构象状态，不受最小出现率及高频接触数量限制。')
        self.export_button.clicked.connect(self.export)
        footer.addWidget(self.export_button)
        self.chart_export_button = ActionButton('导出图表')
        self.chart_export_button.setObjectName('iiExport')
        self.chart_export_button.clicked.connect(self.export_chart)
        footer.addWidget(self.chart_export_button)
        outer.addLayout(footer)
        self.set_theme(theme or PluginTheme(host_background()))
        self._control_style = install_control_style(self)
        self._fluent = install_fluent(self)
        self._set_busy(False)

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        values = theme.values
        self.setStyleSheet(PANEL_STYLE.substitute(values) +
            'QSpinBox {background:'+values['surface']+';color:'+values['text']+';border:1px solid '+values['border']+';padding:4px 6px;}' +
            'QHeaderView {background:'+values['raised']+';} QTableWidget {gridline-color:'+values['border']+';}' +
            'QWidget#iiReportOptions {background:'+values['base']+';border-right:1px solid '+values['border']+';}' +
            'QWidget#iiReportOptionsViewport,QWidget#iiReportPreviewViewport,QWidget#iiReportTimeOptions {background:'+values['base']+';color:'+values['text']+';}' +
            'QScrollArea {background:'+values['base']+';border:0;}' +
            'QCheckBox {color:'+values['text']+';spacing:7px;background:transparent;}' +
            'QPushButton:checked {background:'+values['selected']+';color:'+values['select_ink']+';}')
        self.chart_export_button.setIcon(line_icon('export',values['button_ink']))
        self.chart_export_button.setProperty('monochromeIcon',True)
        # PyMOL can style its sidebar dark while QApplication keeps a light
        # native palette. QScrollArea makes its content autofill using that
        # palette, so pin the owned surfaces and their text explicitly.
        for area in (self.chart_options_scroll,self.report_scroll):
            area.setPalette(theme.palette(area.palette()))
            viewport = area.viewport()
            viewport.setPalette(theme.palette(viewport.palette()))
            viewport.setBackgroundRole(QtGui.QPalette.Window)
            viewport.setAutoFillBackground(True)
        for widget in [self.chart_options,*self.chart_options.findChildren(QtWidgets.QWidget)]:
            widget.setPalette(theme.palette(widget.palette()))
        self.report_canvas.set_theme(theme)
        # Windows paints the empty part of a header through its viewport,
        # whose palette can retain the host's original light background.
        for table in (self.contacts,self.heatmap,self.frames):
            header = table.horizontalHeader()
            palette = theme.palette(header.palette())
            palette.setColor(QtGui.QPalette.Window,QtGui.QColor(values['raised']))
            palette.setColor(QtGui.QPalette.Base,QtGui.QColor(values['raised']))
            header.setPalette(palette)
            header.viewport().setPalette(palette)
            header.viewport().setAutoFillBackground(True)
        self.heatmap.set_theme(theme)
        self.frames.set_theme(theme)
        if self.statistics is not None:
            self._render()
        else:
            self._update_report()

    def _set_busy(self, busy):
        self._busy = busy
        for control in (self.first_state,self.last_state,self.stride,self.run_button):
            control.setEnabled(not busy)
        self.cancel_button.setEnabled(busy)
        self.export_button.setEnabled(not busy and self.statistics is not None)
        selected = any(control.isChecked() for control in (
            self.chart_count_check,self.chart_ranking_check,self.chart_timeline_check))
        self.chart_export_button.setEnabled(not busy and self._chart_model is not None and selected)
        self.progress.setVisible(busy)
        if busy:
            self.scope_button.setChecked(False)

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
            if last > available:
                self.message.setText('终止构象超出已载入的最大 state（{}）；静态对象不能当作多帧重复统计。'.format(available))
                return
            # With many native states, repeated small NumPy operations can
            # spend more time handing off the GIL than filtering candidates.
            # Keep coordinate packing vectorized and use the exact grid only
            # in this worker's search context. All selected frames are kept.
            self._search_backend = 'grid' if available >= 2048 else 'auto'
        except Exception as error:
            self.message.setText('无法读取构象范围：'+str(error))
            return
        states = list(range(first,last+1,stride))
        self._release_guards()
        self.records = [dict(state=s,status='pending') for s in states]
        self._state_indices = {state: index for index, state in enumerate(states)}
        self.statistics = None
        self._chart_model_key = self._chart_model = None
        self._chart_base_key = self._chart_base_model = None
        self._elapsed_seconds = None
        self.report_canvas.set_data(None)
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
        self.summary.setText('准备统计 {} 个构象'.format(len(states)))
        self.message.setText('正在准备轨迹读取；按当前步长分析全部所选构象。')
        QtCore.QTimer.singleShot(0,self._next)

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
        self.progress.setValue(round(85*self._processed/max(1,len(self.records))))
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
            self.records[index].update(status='error',error=str(message))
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
        self.progress.setValue(85+round(10*self._validation_index/max(1,len(self._validation_items))))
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
            self.scope_button.setChecked(False)
            self.message.setText('统计完成 · 用时 {:.1f} 秒{}'.format(elapsed,
                '（已取消，保留已核对结果）' if self._cancel_requested else ''))
            self.message.setToolTip('失败／不兼容构象为 NA，不计入出现率分母；接触组按残基对、类型和证据状态分别统计。')

    def _batch_failed(self, message):
        self.message.setText('构象统计失败：' + str(message))
        if self._job is not None:
            self._job.close()
        self._release_guards()
        if self._job is None or not self._job.is_running:
            if self._job is not None:
                self._job_done(self._job)
            self._set_busy(False)

    def _render(self, *_):
        if self.statistics is None:
            return
        result = self.statistics
        self.summary.setText('有效 {} / {} 个构象 · {} 组接触'.format(result['valid_frames'],result['total_frames'],len(result['rows'])))
        self._display_rows = [row for row in result['rows'] if row['frequency']*100+1e-8 >= self.minimum_frequency.value()]
        self._display_rows.sort(key=lambda row:(-row['frequency'],row['a_residue'],row['b_residue'],row['type'],row['status']))
        self.contacts.setRowCount(len(self._display_rows))
        for i,row in enumerate(self._display_rows):
            values = [_residue(row['a_residue']),_residue(row['b_residue']),KINDS.get(row['type'],row['type']),
                '候选' if row['status']=='candidate' else '满足规则',
                '{}/{}'.format(row['frames_present'],row['valid_frames']),'{:.1%}'.format(row['frequency']),
                *['{:.2f}'.format(row[field]) for field in ('minimum','median','maximum')]]
            for j,value in enumerate(values):
                self.contacts.setItem(i,j,QtWidgets.QTableWidgetItem(value))
        self.heatmap.set_result(self._display_rows, result['states'])
        self.heatmap_note.setText('热图可滚动查看全部 {} 组／{} 个构象；双击出现格定位原始接触。'.format(
            len(self._display_rows),len(result['states'])))
        self.frames.set_frames(result['frames'])
        self.contacts.resizeColumnsToContents()
        header = self.contacts.horizontalHeader()
        for column in (0,1):
            header.setSectionResizeMode(column,QtWidgets.QHeaderView.Stretch)
        self._update_report()
        self.export_button.setEnabled(not self._busy)

    def _update_report(self, *_):
        """Only prepare read-only chart arrays when data/axis/filter changes."""
        panels = tuple(name for control,name in (
            (self.chart_count_check,'counts'), (self.chart_ranking_check,'ranking'),
            (self.chart_timeline_check,'timeline')) if control.isChecked())
        self.report_canvas.set_options(panels=panels,
            background=self.chart_background.currentData() or 'host',dpi=300)
        if self.statistics is None:
            self.chart_export_button.setEnabled(False)
            return
        step = self.frame_interval.value() if self.time_axis_check.isChecked() else None
        origin = self.time_origin.value() if step is not None else 0.
        key = (id(self.statistics), self.minimum_frequency.value(),
               self.chart_top_n.value(),step,origin)
        try:
            if key != self._chart_model_key:
                base_key = (id(self.statistics),self.minimum_frequency.value())
                if base_key != self._chart_base_key:
                    self._chart_base_model = build_chart_data(self.statistics,self._display_rows,
                        top_n=20,title=self._report_title())
                    self._chart_base_key = base_key
                self._chart_model = project_chart_data(self._chart_base_model,
                    top_n=self.chart_top_n.value(),time_step_ns=step,time_origin_ns=origin,
                    title=self._report_title())
                self._chart_model_key = key
                self.report_canvas.set_data(self._chart_model)
            self.chart_export_button.setEnabled(not self._busy and bool(panels))
            self.heatmap_note.setText('曲线含全部 {} 组筛选接触；排行／分布显示前 {} 组。NA 不计入分母。'.format(
                len(self._display_rows),min(self.chart_top_n.value(),len(self._display_rows))))
            self.heatmap_note.setToolTip('接触组 = 残基对 × 类型 × 证据状态。图表为逐帧统计的可视化；完整 CSV／JSON 不受当前筛选或前 N 组限制。双击原始热图中的出现格可定位三维接触。')
        except (ValueError,TypeError,KeyError) as error:
            self._chart_model_key = self._chart_model = None
            self.report_canvas.set_data(None)
            self.chart_export_button.setEnabled(False)
            self.message.setText('图表准备失败：'+str(error))

    def _report_title(self):
        return 'A：{} ↔ B：{}'.format(_selection_caption(self.selection_a),
                                 _selection_caption(self.selection_b))

    def _export_stem(self):
        caption = _selection_caption(self.selection_a).split(' · ')[0]
        return re.sub(r'[^\w.-]+','_',caption,flags=re.UNICODE).strip('._')[:80] or 'ensemble'

    def _activate_report_cell(self,row,column):
        if self._chart_model is None:
            return
        timeline = self._chart_model['timeline']
        states = self._chart_model['states']
        if not 0 <= row < len(timeline) or not 0 <= column < len(states):
            return
        entry = timeline[row]['row']
        state = states[column]
        occurrence = next((item for item in entry['occurrences'] if item['state']==state),None)
        if occurrence is not None:
            self._emit_contact(entry,occurrence)

    def export_chart(self):
        if self.statistics is None or self._busy:
            return
        self._update_report()
        if self._chart_model is None or not self.chart_export_button.isEnabled():
            return
        suffix = self.chart_format.currentData() or '.svg'
        selected = {'.svg':'SVG (*.svg)', '.pdf':'PDF (*.pdf)', '.png':'PNG 300 dpi (*.png)'}[suffix]
        path,chosen = QtWidgets.QFileDialog.getSaveFileName(self,'导出接触变化图',
            self._export_stem()+'_contact_changes'+suffix,
            'SVG (*.svg);;PDF (*.pdf);;PNG 300 dpi (*.png)',selected)
        if path:
            try:
                target = Path(path)
                if not target.suffix:
                    suffix = '.png' if 'PNG' in chosen else '.pdf' if 'PDF' in chosen else '.svg'
                    target = target.with_suffix(suffix)
                self.report_canvas.export(target,dpi=300)
                self.message.setText('图表已导出：'+str(target))
            except Exception as error:
                self.message.setText('图表导出失败：'+str(error))

    def _activate_row(self, row, _column):
        if not 0 <= row < len(self._display_rows):
            return
        entry = self._display_rows[row]
        self._emit_contact(entry,entry['occurrences'][0])

    def _activate_cell(self,row,column):
        if column < 1 or self.statistics is None or column > len(self.statistics['states']) or not 0 <= row < len(self._display_rows):
            return
        entry = self._display_rows[row]
        state = self.statistics['states'][column-1]
        occurrence = next((o for o in entry['occurrences'] if o['state']==state),None)
        if occurrence is not None:
            self._emit_contact(entry,occurrence)

    def _emit_contact(self,entry,occurrence):
        state = occurrence['state']
        record = self.records[self._state_indices[state]]
        self.frame_requested.emit(dict(state=state, contact_index=occurrence['index'],
            a_residue=entry['a_residue'],b_residue=entry['b_residue'],type=entry['type'],status=entry['status'],
            source_signature=record.get('source_signature'),selection_a=self.selection_a,
            signature_kind=record.get('signature_kind', 'legacy'),
            selection_b=self.selection_b,settings=dict(self.settings),water_selection=self.water_selection,
            overlap_mode=self.overlap_mode))

    def export(self):
        if self.statistics is None:
            return
        path,_ = QtWidgets.QFileDialog.getSaveFileName(self,'导出完整构象统计',self._export_stem()+'_ensemble_contacts.csv',
                                                      'CSV (*.csv);;JSON (*.json)')
        if path:
            try:
                export_ensemble(self.statistics,Path(path))
                self.message.setText('已导出：'+path+('；另含 _states.csv 构象状态表' if Path(path).suffix.lower()=='.csv' else ''))
            except Exception as error:
                self.message.setText('导出失败：'+str(error))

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
        for _,guard in self._guards:
            guard.close()
        self._guards = []

    def cancel_and_release(self):
        self._closing = True
        self.cancel()
        if self._job is not None:
            self._job.close()
        self._release_guards()
        if self._job is None:
            self._set_busy(False)

    def closeEvent(self,event):
        self.cancel_and_release()
        super().closeEvent(event)
