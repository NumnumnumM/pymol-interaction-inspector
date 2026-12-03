"""Multi-state PyMOL contact analysis with cancellable per-state snapshots."""
from copy import deepcopy
from pathlib import Path
import weakref
from pymol import cmd
from pymol.Qt import QtCore, QtGui, QtWidgets
from . import bridge
from .analysis_job import AnalysisJob
from .comparison import completed_record
from .ensemble import aggregate_ensemble, export_ensemble
from .structure_guard import check_signature
from .theme import PluginTheme, PANEL_STYLE, host_background
from .controls import install_control_style, ChevronSpinBox, ChevronDoubleSpinBox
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
    header.setStretchLastSection(True)
    return table


def _residue(key):
    return '{} {} · {}链'.format(key[4],key[3],key[2] or '空')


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
        self.setWindowTitle('多构象接触出现率')
        self.setModal(False)
        self.resize(1080, 760)
        self.setMinimumSize(720, 480)
        self.selection_a, self.selection_b = str(selection_a), str(selection_b)
        self.settings = dict(settings or {})
        self.water_selection, self.overlap_mode = water_selection, overlap_mode
        self.records, self.statistics = [], None
        self._job, self._prepared = None, None
        self._guards = []
        owner = weakref.ref(self)
        def cleanup(*_):
            current = owner()
            if current is not None:
                current._closing = current._cancel_requested = True
                if current._job is not None:
                    current._job.cancel()
                current._release_guards()
        self.destroyed.connect(cleanup)
        self._busy = self._closing = self._cancel_requested = False
        self._index = -1
        self._validation_index = 0
        self._display_rows = []
        outer = QtWidgets.QVBoxLayout(self)
        target = QtWidgets.QLabel('A：{}\nB：{}'.format(self.selection_a,self.selection_b))
        target.setWordWrap(True)
        outer.addWidget(target)
        note = QtWidgets.QLabel('分析已载入 PyMOL 的多个 state；静态对象读取 state 1。构象集合不一定具有时间顺序，出现率不代表亲和力。')
        note.setWordWrap(True)
        outer.addWidget(note)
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
        self.run_button = QtWidgets.QPushButton('分析构象')
        self.run_button.clicked.connect(self.run)
        self.cancel_button = QtWidgets.QPushButton('取消')
        self.cancel_button.clicked.connect(self.cancel)
        bar.addWidget(self.run_button)
        bar.addWidget(self.cancel_button)
        outer.addLayout(bar)
        self.progress = QtWidgets.QProgressBar()
        outer.addWidget(self.progress)
        self.message = QtWidgets.QLabel('按残基对、相互作用类型和证据状态统计；失败或原子不匹配的构象记为 NA。')
        self.message.setWordWrap(True)
        outer.addWidget(self.message)
        filter_bar = QtWidgets.QHBoxLayout()
        self.summary = QtWidgets.QLabel('尚未运行')
        filter_bar.addWidget(self.summary,1)
        filter_bar.addWidget(QtWidgets.QLabel('最小出现率'))
        self.minimum_frequency = ChevronDoubleSpinBox()
        self.minimum_frequency.setRange(0,100)
        self.minimum_frequency.setSuffix(' %')
        self.minimum_frequency.setDecimals(1)
        self.minimum_frequency.valueChanged.connect(self._render)
        filter_bar.addWidget(self.minimum_frequency)
        outer.addLayout(filter_bar)
        self.tabs = QtWidgets.QTabWidget()
        self.contacts = _table(['A 残基','B 残基','类型','证据','出现 / 有效构象','出现率',
                                '最小 / Å','中位 / Å','最大 / Å'])
        self.contacts.cellDoubleClicked.connect(self._activate_row)
        self.heatmap = _table(['残基对'])
        self.heatmap.cellDoubleClicked.connect(self._activate_cell)
        self.frames = _table(['构象','状态','说明'])
        self.tabs.addTab(self.contacts,'接触统计')
        self.tabs.addTab(self.heatmap,'残基 × 构象')
        self.tabs.addTab(self.frames,'构象状态')
        outer.addWidget(self.tabs,1)
        footer = QtWidgets.QHBoxLayout()
        self.heatmap_note = QtWidgets.QLabel('双击统计行或热图中“出现”的格子定位该构象接触。')
        self.heatmap_note.setWordWrap(True)
        footer.addWidget(self.heatmap_note,1)
        self.export_button = QtWidgets.QPushButton('导出 CSV / JSON')
        self.export_button.clicked.connect(self.export)
        footer.addWidget(self.export_button)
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
            'QHeaderView {background:'+values['raised']+';} QTableWidget {gridline-color:'+values['border']+';}')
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
        if self.statistics is not None:
            self._render()

    def _set_busy(self, busy):
        self._busy = busy
        for control in (self.first_state,self.last_state,self.stride,self.run_button):
            control.setEnabled(not busy)
        self.cancel_button.setEnabled(busy)
        self.export_button.setEnabled(not busy and self.statistics is not None)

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
        except Exception as error:
            self.message.setText('无法读取构象范围：'+str(error))
            return
        states = list(range(first,last+1,stride))
        if len(states) > 10000:
            self.message.setText('一次最多采样 10000 个构象；请增大步长或缩小范围。')
            return
        self._release_guards()
        self.records = [dict(state=s,status='pending') for s in states]
        self.statistics = None
        self._index = -1
        self._closing = self._cancel_requested = False
        self._set_busy(True)
        self.progress.setValue(0)
        self.contacts.setRowCount(0)
        self.heatmap.setRowCount(0)
        QtCore.QTimer.singleShot(0,self._next)

    def _next(self):
        if self._closing:
            self._finish()
            return
        if self._cancel_requested:
            for record in self.records:
                if record['status'] == 'pending':
                    record.update(status='cancelled',error='尚未分析；批次已取消。')
            self._begin_validation()
            return
        self._index += 1
        if self._index >= len(self.records):
            self._begin_validation()
            return
        record = self.records[self._index]
        state = record['state']
        self.message.setText('正在读取构象 {}（{}/{}）'.format(state,self._index+1,len(self.records)))
        try:
            self._prepared = bridge.prepare_analysis(self.selection_a,self.selection_b,self.settings,state,
                name='ia_ensemble',water_selection=self.water_selection,overlap_mode=self.overlap_mode)
            record['status'] = 'running'
            self._job = AnalysisJob(self._prepared,self)
            self._job.progress.connect(self._progress)
            self._job.finished.connect(self._completed)
            self._job.failed.connect(self._failed)
            self._job.cancelled.connect(self._cancelled)
            self._job.done.connect(self._job_done)
            self._job.start()
        except Exception as error:
            self._failed(str(error))
            self._job_done()

    def _progress(self, value, message):
        self.progress.setValue(round(90*(self._index+value/100)/max(1,len(self.records))))
        self.message.setText('构象 {} · {}'.format(self.records[self._index]['state'],message))

    def _completed(self, computed):
        if self._closing or self._cancel_requested:
            self._cancelled()
            return
        prepared = self._prepared
        valid, reason = check_signature(prepared['source_guard'])
        if not valid:
            self._failed(reason)
            return
        record = completed_record(prepared,computed,'state '+str(prepared['state']))
        # Same rule identifier used by bridge.finalize_analysis; ensemble
        # records deliberately avoid publishing a molecular scene per state.
        record['rules_version'] = '1.1.0'
        record['source_signature'] = prepared['source_guard'].digest
        self.records[self._index] = record
        self._guards.append((self._index, prepared['source_guard']))
        # Retain lightweight guards until the final per-state validation.
        self._prepared = None

    def _failed(self, message):
        if 0 <= self._index < len(self.records):
            self.records[self._index].update(status='error',error=str(message))
        if self._prepared is not None:
            bridge.discard_analysis(self._prepared)
            self._prepared = None

    def _cancelled(self):
        self._failed('该构象计算已取消；不计入有效分母。')
        if 0 <= self._index < len(self.records):
            self.records[self._index]['status'] = 'cancelled'

    def _job_done(self):
        job, self._job = self._job, None
        if job is not None:
            job.deleteLater()
        QtCore.QTimer.singleShot(0,self._next)

    def _begin_validation(self):
        self._validation_index = 0
        QtCore.QTimer.singleShot(0,self._validate_next)

    def _validate_next(self):
        if self._closing or self._validation_index >= len(self._guards):
            self._finish()
            return
        index, guard = self._guards[self._validation_index]
        valid, reason = check_signature(guard)
        if not valid:
            self.records[index].update(status='invalid',error=reason)
        guard.close()
        self._validation_index += 1
        self.message.setText('核对来源 {}/{}'.format(self._validation_index,len(self._guards)))
        self.progress.setValue(90+round(10*self._validation_index/max(1,len(self._guards))))
        QtCore.QTimer.singleShot(0,self._validate_next)

    def _finish(self):
        self._release_guards()
        if not self._closing:
            self.statistics = aggregate_ensemble(self.records)
            self._render()
            self.progress.setValue(100)
            self.message.setText('完成：以有效构象作分母；失败、原子／键连接不一致的构象为 NA。距离为每构象该组接触的最近报告距离。')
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
        shown_rows = self._display_rows[:200]
        states = result['states'][:300]
        self.heatmap.clear()
        self.heatmap.setColumnCount(len(states)+1)
        self.heatmap.setRowCount(len(shown_rows))
        self.heatmap.setHorizontalHeaderLabels(['残基对 / 类型 / 证据']+[str(s) for s in states])
        self.heatmap.horizontalHeader().setStretchLastSection(False)
        for i,row in enumerate(shown_rows):
            label = '{} ↔ {} · {}{}'.format(_residue(row['a_residue']),_residue(row['b_residue']),
                KINDS.get(row['type'],row['type']),' / 候选' if row['status']=='candidate' else '')
            self.heatmap.setItem(i,0,QtWidgets.QTableWidgetItem(label))
            for j,value in enumerate(row['state_values'][:300],1):
                item = QtWidgets.QTableWidgetItem('NA' if value is None else '●' if value else '')
                item.setTextAlignment(QtCore.Qt.AlignCenter)
                item.setToolTip('构象 {}：{}'.format(states[j-1],'不可用' if value is None else '出现' if value else '未出现'))
                color = self.theme.values['raised'] if value is None else self.theme.values['selected'] if value else self.theme.values['base']
                item.setBackground(QtGui.QColor(color))
                self.heatmap.setItem(i,j,item)
        self.heatmap.setColumnWidth(0,350)
        for j in range(1,len(states)+1):
            self.heatmap.setColumnWidth(j,36)
        self.heatmap_note.setText('双击出现格定位接触。热图显示前 {} 组／{} 个构象；CSV/JSON 始终导出完整统计。'.format(len(shown_rows),len(states)))
        self.frames.setRowCount(len(result['frames']))
        for i,frame in enumerate(result['frames']):
            for j,value in enumerate((str(frame['state']), '有效' if frame['status']=='complete' else 'NA · '+frame['status'],frame['error'])):
                self.frames.setItem(i,j,QtWidgets.QTableWidgetItem(str(value)))
        self.contacts.resizeColumnsToContents()
        self.frames.resizeColumnsToContents()
        self.export_button.setEnabled(not self._busy)

    def _activate_row(self, row, _column):
        if not 0 <= row < len(self._display_rows):
            return
        entry = self._display_rows[row]
        self._emit_contact(entry,entry['occurrences'][0])

    def _activate_cell(self,row,column):
        if column < 1 or not 0 <= row < min(200,len(self._display_rows)):
            return
        entry = self._display_rows[row]
        state = self.statistics['states'][column-1]
        occurrence = next((o for o in entry['occurrences'] if o['state']==state),None)
        if occurrence is not None:
            self._emit_contact(entry,occurrence)

    def _emit_contact(self,entry,occurrence):
        state = occurrence['state']
        record = next(r for r in self.records if r['state']==state)
        self.frame_requested.emit(dict(state=state, contact_index=occurrence['index'],
            a_residue=entry['a_residue'],b_residue=entry['b_residue'],type=entry['type'],status=entry['status'],
            source_signature=record.get('source_signature'),selection_a=self.selection_a,
            selection_b=self.selection_b,settings=dict(self.settings),water_selection=self.water_selection,
            overlap_mode=self.overlap_mode))

    def export(self):
        if self.statistics is None:
            return
        path,_ = QtWidgets.QFileDialog.getSaveFileName(self,'导出构象统计','ensemble_contacts.csv',
                                                      'CSV (*.csv);;JSON (*.json)')
        if path:
            try:
                export_ensemble(self.statistics,Path(path))
                self.message.setText('已导出：'+path+('；另含 _states.csv 构象状态表' if Path(path).suffix.lower()=='.csv' else ''))
            except Exception as error:
                self.message.setText('导出失败：'+str(error))

    def cancel(self):
        self._cancel_requested = True
        if self._job is not None:
            self._job.cancel()
        self.cancel_button.setEnabled(False)

    def _release_guards(self):
        if self._prepared is not None:
            bridge.discard_analysis(self._prepared)
            self._prepared = None
        for _,guard in self._guards:
            guard.close()
        self._guards = []

    def cancel_and_release(self):
        self._closing = True
        self.cancel()
        self._release_guards()

    def closeEvent(self,event):
        self.cancel_and_release()
        super().closeEvent(event)
