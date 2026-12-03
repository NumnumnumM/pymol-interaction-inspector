"""Modeless buried-SASA analysis and plugin-owned surface colouring."""
from copy import deepcopy
from uuid import uuid4
from pathlib import Path
from pymol import cmd
from pymol.Qt import QtCore, QtGui, QtWidgets
from .interface_area import compute_interface_area, export_interface_area
from .science_job import ScienceJob
from .theme import PluginTheme, PANEL_STYLE, host_background
from .controls import install_control_style, ChevronDoubleSpinBox, TargetComboBox
from .fluent import install_fluent
from .structure_guard import check_signature, _pause_undo
from . import bridge

_SURFACE_LEASES = {}


def private_surface_selections():
    return {lease for lease,_count in _SURFACE_LEASES.values()}


def _release_surfaces(names):
    with _pause_undo():
        for name in list(names):
            lease,count = _SURFACE_LEASES.pop(name,(None,0))
            present = cmd.get_names('objects')
            selections = cmd.get_names('selections')
            owned = (lease in selections and name in present
                     and cmd.count_atoms('%'+lease)==count
                     and cmd.count_atoms('model "'+name+'"')==count
                     and cmd.count_atoms('(%'+lease+') and model "'+name+'"')==count)
            if owned:
                cmd.delete(name)
            if lease in selections:
                cmd.delete(lease)
    names.clear()


class InterfaceAreaDialog(QtWidgets.QDialog):
    residue_requested = QtCore.Signal(object)

    def __init__(self, parent=None, result=None, theme=None):
        super().__init__(parent)
        self.setObjectName('iiSettings')
        self.setWindowTitle('结合界面面积')
        self.setModal(False)
        self.resize(900, 650)
        self.setMinimumSize(620, 430)
        self.result = result
        self.structure = deepcopy((result or {}).get('chemical_structure') or {})
        self.area_result = None
        self._job, self._closing = None, False
        self._mapped = []
        self.destroyed.connect(lambda _obj=None, names=self._mapped: _release_surfaces(names))
        self._mapped_atoms = {}
        self._token = uuid4().hex[:12]
        outer = QtWidgets.QVBoxLayout(self)
        note = QtWidgets.QLabel('按当前 A/B 选区计算重原子溶剂可及面积；只描述几何埋藏，不是结合能。')
        note.setWordWrap(True)
        outer.addWidget(note)
        tools = QtWidgets.QHBoxLayout()
        tools.addWidget(QtWidgets.QLabel('探针'))
        self.probe = ChevronDoubleSpinBox()
        self.probe.setRange(.1, 5.)
        self.probe.setValue(1.4)
        self.probe.setSuffix(' Å')
        tools.addWidget(self.probe)
        tools.addWidget(QtWidgets.QLabel('每原子采样'))
        self.samples = TargetComboBox()
        for number in (120, 240, 480, 960):
            self.samples.addItem(str(number), number)
        self.samples.setCurrentIndex(1)
        tools.addWidget(self.samples)
        tools.addStretch()
        self.run_button = QtWidgets.QPushButton('计算面积')
        self.run_button.clicked.connect(self.run)
        self.cancel_button = QtWidgets.QPushButton('取消')
        self.cancel_button.clicked.connect(self.cancel)
        self.cancel_button.setEnabled(False)
        tools.addWidget(self.run_button)
        tools.addWidget(self.cancel_button)
        outer.addLayout(tools)
        self.progress = QtWidgets.QProgressBar()
        self.progress.setRange(0, 100)
        outer.addWidget(self.progress)
        self.message = QtWidgets.QLabel('沿用该次分析的替代构象和占有率策略；不包含水和无机金属。')
        self.message.setWordWrap(True)
        outer.addWidget(self.message)
        self.summary = QtWidgets.QLabel('尚未计算')
        self.summary.setWordWrap(True)
        outer.addWidget(self.summary)
        self.table = QtWidgets.QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(['区域','残基 / 链','孤立 SASA / Å²','复合 SASA / Å²',
                                             '埋藏面积 / Å²','埋藏比例','来源对象'])
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        header = self.table.horizontalHeader()
        header_style = QtWidgets.QStyleFactory.create('Fusion')
        header_style.setParent(header)
        header.setStyle(header_style)
        header.setStretchLastSection(True)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setMinimumSectionSize(24)
        self.table.verticalHeader().setDefaultSectionSize(30)
        self.table.setWordWrap(False)
        self.table.setAlternatingRowColors(True)
        self.table.cellDoubleClicked.connect(self._choose_residue)
        outer.addWidget(self.table, 1)
        footer = QtWidgets.QHBoxLayout()
        self.map_button = QtWidgets.QPushButton('三维显示埋藏面积')
        self.map_button.clicked.connect(self.map_surface)
        self.clear_button = QtWidgets.QPushButton('清除面积表面')
        self.clear_button.clicked.connect(self.clear_surface)
        self.export_button = QtWidgets.QPushButton('导出 CSV / JSON')
        self.export_button.clicked.connect(self.export)
        footer.addWidget(self.map_button)
        footer.addWidget(self.clear_button)
        footer.addStretch()
        footer.addWidget(self.export_button)
        outer.addLayout(footer)
        self.set_theme(theme or PluginTheme(host_background()))
        self._control_style = install_control_style(self)
        self._fluent = install_fluent(self)
        self._enable()

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet(PANEL_STYLE.substitute(theme.values) +
            'QHeaderView {background:'+theme.values['raised']+';} QTableWidget {gridline-color:'+theme.values['border']+';}')
        header = self.table.horizontalHeader()
        palette = theme.palette(header.palette())
        palette.setColor(QtGui.QPalette.Window,QtGui.QColor(theme.values['raised']))
        palette.setColor(QtGui.QPalette.Base,QtGui.QColor(theme.values['raised']))
        header.setPalette(palette)
        header.viewport().setPalette(palette)
        header.viewport().setAutoFillBackground(True)

    def _enable(self):
        busy = self._job is not None
        self.run_button.setEnabled(not busy and bool(self.structure))
        self.cancel_button.setEnabled(busy)
        for control in (self.samples, self.probe):
            control.setEnabled(not busy)
        self.export_button.setEnabled(not busy and self.area_result is not None)
        self.map_button.setEnabled(not busy and self.area_result is not None)
        self.clear_button.setEnabled(bool(self._mapped))

    def run(self):
        if self._job is not None:
            return
        self._closing = False
        self.clear_surface()
        self.area_result = None
        self.table.setRowCount(0)
        self.progress.setValue(0)
        self.summary.setText('正在计算…')
        self._job = ScienceJob(compute_interface_area,
            dict(structure=deepcopy(self.structure), settings=dict(self.result.get('parameters', {})),
                 probe_radius=self.probe.value(), samples=self.samples.currentData()), self)
        self._job.progress.connect(self._progress)
        self._job.finished.connect(self._completed)
        self._job.failed.connect(self._failed)
        self._job.cancelled.connect(lambda: self.message.setText('面积计算已取消；没有发布部分结果。'))
        self._job.done.connect(self._done)
        self._enable()
        self._job.start()

    def _progress(self, value, message):
        self.progress.setValue(value)
        self.message.setText(message)

    def _completed(self, result):
        if self._closing:
            return
        self.area_result = result
        self.progress.setValue(100)
        totals = result['totals']
        self.summary.setText('A 埋藏 {:.2f} Å²　B 埋藏 {:.2f} Å²\n总埋藏 SASA = ΔA + ΔB：{:.2f} Å²　平均界面面积 = 总埋藏 / 2：{:.2f} Å²'.format(
            totals['A']['buried_sasa'], totals['B']['buried_sasa'], result['total_buried_sasa'], result['mean_interface_area']))
        note = '冻结坐标计算完成；三维表面只在插件创建的副本上着色，不改原始坐标或 B 因子。'
        if result.get('warnings'):
            note += '\n'+result['warnings'][0]+(' 其余提示见 JSON。' if len(result['warnings'])>1 else '')
        self.message.setText(note)
        self._rows = sorted(result['residues'], key=lambda row: -row['buried_sasa'])
        self.table.setRowCount(len(self._rows))
        for i, row in enumerate(self._rows):
            obj, segi, chain, resi, resn = row['residue']
            values = [row['side'], '{} {} · {}链'.format(resn,resi,chain or '空'),
                '{:.2f}'.format(row['isolated_sasa']), '{:.2f}'.format(row['complex_sasa']),
                '{:.2f}'.format(row['buried_sasa']),
                '{:.1%}'.format(row['buried_sasa']/row['isolated_sasa'] if row['isolated_sasa'] else 0), obj]
            for j, value in enumerate(values):
                item = QtWidgets.QTableWidgetItem(str(value))
                item.setData(QtCore.Qt.UserRole, i)
                self.table.setItem(i,j,item)
        self.table.resizeColumnsToContents()

    def _failed(self, message):
        if not self._closing:
            self.message.setText('计算失败：'+message)
            self.summary.setText('没有可用面积结果')

    def _done(self):
        job, self._job = self._job, None
        if job is not None:
            job.deleteLater()
        self._enable()

    def cancel(self):
        if self._job is not None:
            self._job.cancel()

    def map_surface(self):
        if self.area_result is None:
            return
        guard = bridge.result_guard(self.result)
        valid, reason = check_signature(guard)
        if not valid:
            self.message.setText('不能显示三维：'+reason)
            return
        from chempy import Atom, Bond
        from chempy.models import Indexed
        self.clear_surface()
        included = {row['id'] for row in self.area_result['atoms']}
        original = {atom['id']: atom for atom in self.structure['atoms']}
        model, indices = Indexed(), {}
        for aid in sorted(included):
            raw, atom = original[aid], Atom()
            for key in ('name','elem','resn','resi','chain','segi'):
                setattr(atom, 'symbol' if key == 'elem' else key, str(raw.get(key) or ''))
            atom.coord = list(raw['coord'])
            atom.q = float(raw.get('occupancy') if raw.get('occupancy') is not None else 1.)
            atom.formal_charge = int(raw.get('formal_charge') or 0)
            indices[aid] = len(model.atom)
            model.atom.append(atom)
        for a,b,order in self.structure.get('bonds', []):
            if a in indices and b in indices:
                bond = Bond()
                bond.index, bond.order = [indices[a],indices[b]], order
                model.bond.append(bond)
        name = '_ia_area_'+self._token
        if name in cmd.get_names('objects'):
            self.message.setText('面积副本名称已被占用，请关闭并重新打开此窗口。')
            return
        try:
            with _pause_undo():
                cmd.load_model(model, name, state=1, zoom=0)
                self._mapped.append(name)
                lease=cmd.get_unused_name('_ia_area_copy',alwaysnumber=1)
                cmd.select(lease,'model "'+name+'"',enable=0)
                _SURFACE_LEASES[name]=(lease,len(model.atom))
                cmd.hide('everything', name)
                cmd.show('surface', name)
                cmd.set('transparency', .25, name)
                cmd.color('gray70', name)
                colors = ('marine','cyan','yellow','orange','red')
                peak = max((r['buried_sasa'] for r in self._rows), default=1.) or 1.
                for row in self._rows:
                    numbers = [indices[i]+1 for i in row['atom_ids']]
                    self._mapped_atoms[(row['side'], tuple(row['residue']))] = numbers
                    if row['buried_sasa'] > 0:
                        color = colors[min(4, int(row['buried_sasa']/peak*4.999))]
                        cmd.color(color, 'model "{}" and index {}'.format(name, '+'.join(map(str,numbers))))
            self.message.setText('插件副本表面：蓝 → 青 → 黄 → 红表示每残基埋藏面积递增；灰色为 0。原结构保持不变。')
        except Exception as error:
            self.clear_surface()
            self.message.setText('无法建立面积表面：'+str(error))
        self._enable()

    def _choose_residue(self, row, _column):
        if not 0 <= row < len(getattr(self,'_rows',[])):
            return
        record = self._rows[row]
        self.residue_requested.emit(dict(side=record['side'], residue=record['residue']))

    def clear_surface(self):
        _release_surfaces(self._mapped)
        self._mapped_atoms.clear()
        self._enable()

    def export(self):
        if self.area_result is None:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, '导出界面面积', 'interface_area.csv',
                                                       'CSV (*.csv);;JSON (*.json)')
        if path:
            try:
                export_interface_area(self.area_result, Path(path))
                self.message.setText('已导出：'+path)
            except Exception as error:
                self.message.setText('导出失败：'+str(error))

    def cancel_and_release(self):
        self._closing = True
        self.cancel()
        self.clear_surface()

    def closeEvent(self, event):
        self.cancel_and_release()
        super().closeEvent(event)
