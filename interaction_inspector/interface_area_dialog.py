"""Modeless buried-SASA analysis and plugin-owned surface colouring."""
from copy import deepcopy
from uuid import uuid4
from pathlib import Path
from pymol import cmd
from .qt_compat import QtCore, QtGui, QtWidgets
from .interface_area import compute_interface_area, export_interface_area
from .science_job import ScienceJob
from .theme import PluginTheme, apply_dialog_theme, host_background
from .controls import ChevronDoubleSpinBox, TargetComboBox, line_icon
from .dialog_kit import BarCellDelegate, apply_table_header_style, configure_dialog
from .i18n import is_default_language, retranslate_widget_tree, tr
from .structure_guard import check_signature, _pause_undo, _range_expression
from . import bridge

_SURFACE_LEASES = {}
_BURIAL_RATIO_ROLE = QtCore.Qt.UserRole + 1
_BURIAL_SIDE_ROLE = QtCore.Qt.UserRole + 2


def private_surface_selections():
    return {lease for lease, _count in _SURFACE_LEASES.values()}


def private_surface_objects():
    return set(_SURFACE_LEASES.keys())


def _release_surfaces(names):
    with _pause_undo():
        for name in list(names):
            lease, count = _SURFACE_LEASES.pop(name, (None, 0))
            present = cmd.get_names('objects')
            selections = cmd.get_names('selections')
            owned = (lease in selections and name in present
                     and cmd.count_atoms('%' + lease) == count
                     and cmd.count_atoms('model "' + name + '"') == count
                     and cmd.count_atoms('(%' + lease + ') and model "' + name + '"') == count)
            if owned:
                cmd.delete(name)
            if lease in selections:
                cmd.delete(lease)
    names.clear()


def _burial_bar_color(index, frac, theme):
    side = index.data(_BURIAL_SIDE_ROLE)
    if side == 'B':
        return theme.values['side_b']
    if frac >= 0.85:
        return '#ef4444' if theme.dark else '#dc2626'
    if frac >= 0.60:
        return '#f97316' if theme.dark else '#ea580c'
    return theme.values['side_a']


class _BurialBarDelegate(BarCellDelegate):
    """Compatibility alias delegating horizontal burial bars to ``BarCellDelegate``."""

    def __init__(self, owner):
        super().__init__(owner, ratio_role=_BURIAL_RATIO_ROLE, color_fn=_burial_bar_color)


class InterfaceAreaDialog(QtWidgets.QDialog):
    residue_requested = QtCore.Signal(object)

    def __init__(self, parent=None, result=None, theme=None):
        super().__init__(parent)
        self.result = result
        self.structure = deepcopy((result or {}).get('chemical_structure') or {})
        self.area_result = None
        self._job, self._closing = None, False
        self._mapped = []
        self.destroyed.connect(lambda _obj=None, names=self._mapped: _release_surfaces(names))
        self._mapped_atoms = {}
        self._token = uuid4().hex[:12]

        target_desc = ''
        if isinstance(result, dict):
            labels = result.get('target_labels')
            if labels and len(labels) == 2:
                target_desc = '{}  ↔  {}'.format(labels[0], labels[1])
            elif result.get('selection_a') and result.get('selection_b'):
                target_desc = '{}  ↔  {}'.format(result['selection_a'], result['selection_b'])

        scaffold = configure_dialog(
            self,
            '界面埋藏面积（SASA）',
            target_desc or '按当前 A/B 选区计算重原子几何埋藏面积（非结合能）。',
            size=(920, 650),
            min_size=(640, 440),
            object_name='iiInterfaceArea',
            margins=(16, 14, 16, 14),
            spacing=10,
            modal=False,
            build_header=True,
            on_language_change=self._fit_table_columns,
        )
        self.setWindowTitle('结合界面面积')
        self.context_note = scaffold.subtitle_label
        outer = scaffold.layout

        if scaffold.title_row is not None:
            tools = scaffold.title_row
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
            self.run_button = QtWidgets.QPushButton('计算面积')
            self.run_button.setObjectName('iiRun')
            self.run_button.clicked.connect(self.run)
            self.cancel_button = QtWidgets.QPushButton('取消')
            self.cancel_button.clicked.connect(self.cancel)
            self.cancel_button.setEnabled(False)
            tools.addWidget(self.run_button)
            tools.addWidget(self.cancel_button)

        # 4 KPI Cards
        kpi_row = QtWidgets.QHBoxLayout()
        kpi_row.setSpacing(8)
        self.kpi_values = {}
        self._kpi_cards = []
        for key, caption, role in (
            ('a', '受体 A 埋藏 ΔA', 'side_a'),
            ('b', '配体 B 埋藏 ΔB', 'side_b'),
            ('total', '总埋藏 ΔA + ΔB', 'text'),
            ('mean', '平均界面面积 / 2', 'ok'),
        ):
            card = QtWidgets.QFrame()
            card.setObjectName('iiKpiCard')
            card_layout = QtWidgets.QVBoxLayout(card)
            card_layout.setContentsMargins(12, 8, 12, 8)
            card_layout.setSpacing(2)
            lbl = QtWidgets.QLabel(caption)
            lbl.setObjectName('iiKpiLabel')
            val = QtWidgets.QLabel('—')
            val.setObjectName('iiKpiValue_' + role)
            val.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
            card_layout.addWidget(lbl)
            card_layout.addWidget(val)
            kpi_row.addWidget(card, 1)
            self.kpi_values[key] = val
            self._kpi_cards.append(card)
        outer.addLayout(kpi_row)

        # Slim progress bar (only visible while computing)
        self.progress = QtWidgets.QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(4)
        self.progress.hide()
        outer.addWidget(self.progress)

        # Status + hidden canonical summary label for accessibility/API compatibility
        status_row = QtWidgets.QHBoxLayout()
        status_row.setSpacing(8)
        self.message = QtWidgets.QLabel('沿用该次分析的替代构象和占有率策略；只描述几何埋藏，不是结合能。不包含水和无机金属。')
        self.message.setObjectName('iiMuted')
        self.message.setWordWrap(True)
        self.message.setMinimumWidth(0)
        status_row.addWidget(self.message, 1)
        self.status_badge = QtWidgets.QLabel('待计算')
        self.status_badge.setObjectName('iiAreaBadge')
        status_row.addWidget(self.status_badge)
        outer.addLayout(status_row)

        self.summary = QtWidgets.QLabel('尚未计算')
        self.summary.setObjectName('iiAreaSummary')
        self.summary.setWordWrap(True)
        self.summary.hide()
        outer.addWidget(self.summary)

        # Table with inline burial progress bars
        self.table = QtWidgets.QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(['区域', '残基 / 链', '孤立 SASA / Å²', '复合 SASA / Å²',
                                             '埋藏面积 / Å²', '埋藏比例', '来源对象'])
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        header = self.table.horizontalHeader()
        header.setStretchLastSection(True)
        self.table.setWordWrap(False)
        self.table.setAlternatingRowColors(True)
        self.table.setItemDelegateForColumn(5, _BurialBarDelegate(self))
        self.table.cellDoubleClicked.connect(self._choose_residue)
        outer.addWidget(self.table, 1)

        footer = QtWidgets.QHBoxLayout()
        footer.setSpacing(8)
        self.map_button = QtWidgets.QPushButton('三维显示埋藏面积')
        self.map_button.setObjectName('iiSecondaryBtn')
        self.map_button.clicked.connect(self.map_surface)
        self.clear_button = QtWidgets.QPushButton('清除面积表面')
        self.clear_button.setObjectName('iiSecondaryBtn')
        self.clear_button.clicked.connect(self.clear_surface)
        self.export_button = QtWidgets.QPushButton('导出 CSV / JSON')
        self.export_button.setObjectName('iiExport')
        self.export_button.setIconSize(QtCore.QSize(14, 14))
        self.export_button.clicked.connect(self.export)
        self.close_button = QtWidgets.QPushButton('关闭')
        self.close_button.setObjectName('iiSecondaryBtn')
        self.close_button.clicked.connect(self.close)
        footer.addWidget(self.map_button)
        footer.addWidget(self.clear_button)
        footer.addStretch()
        footer.addWidget(self.export_button)
        footer.addWidget(self.close_button)
        outer.addLayout(footer)

        self.set_theme(theme or PluginTheme(host_background()))
        self._fit_table_columns()
        self._enable()
        scaffold.finalize()

    def _fit_table_columns(self):
        header = self.table.horizontalHeader()
        header.setMinimumSectionSize(44)
        if self.table.rowCount() > 0:
            self.table.resizeColumnsToContents()
        fm = header.fontMetrics()
        min_widths = (50, 114, 108, 108, 110, 126)
        for col, base_w in enumerate(min_widths):
            item = self.table.horizontalHeaderItem(col)
            label = tr(item.text()) if item is not None else ''
            text_w = fm.horizontalAdvance(label) + 18 if label else 0
            cur_w = self.table.columnWidth(col) if self.table.rowCount() > 0 else 0
            self.table.setColumnWidth(col, max(base_w, text_w, cur_w))

    def set_theme(self, theme):
        self.theme = theme
        apply_dialog_theme(self, theme, 'QTableWidget {gridline-color:%(divider)s;}' % theme.values)
        self.export_button.setIcon(line_icon('export', theme.values['button_ink'], 14))
        apply_table_header_style(self.table, theme, row_height=30, background_key='surface', hide_vertical=True, no_frame=False)
        for row in range(self.table.rowCount()):
            side_item = self.table.item(row, 0)
            if side_item is not None:
                side = side_item.text()
                color = theme.values['side_a'] if side == 'A' else theme.values['side_b']
                side_item.setForeground(QtGui.QColor(color))
        self.table.viewport().update()

    def _enable(self):
        busy = self._job is not None
        self.run_button.setEnabled(not busy and bool(self.structure))
        self.cancel_button.setEnabled(busy)
        self.progress.setVisible(busy)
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
        self.status_badge.setText('计算中…')
        for val in self.kpi_values.values():
            val.setText('…')
        self._job = ScienceJob(compute_interface_area,
            dict(structure=deepcopy(self.structure), settings=dict(self.result.get('parameters', {})),
                 probe_radius=self.probe.value(), samples=self.samples.currentData()), self)
        self._job.progress.connect(self._progress)
        self._job.finished.connect(self._completed)
        self._job.failed.connect(self._failed)
        self._job.cancelled.connect(self._cancelled)
        self._job.done.connect(self._done)
        self._enable()
        self._job.start()

    def _cancelled(self):
        self.message.setText('面积计算已取消；没有发布部分结果。')
        self.status_badge.setText('已取消')
        for val in self.kpi_values.values():
            val.setText('—')

    def _progress(self, value, message):
        self.progress.setValue(value)
        self.message.setText(message)

    def _completed(self, result):
        if self._closing:
            return
        self.area_result = result
        self.progress.setValue(100)
        totals = result['totals']
        da = totals['A']['buried_sasa']
        db = totals['B']['buried_sasa']
        total = result['total_buried_sasa']
        mean = result['mean_interface_area']
        self.kpi_values['a'].setText('{:.2f} Å²'.format(da))
        self.kpi_values['b'].setText('{:.2f} Å²'.format(db))
        self.kpi_values['total'].setText('{:.2f} Å²'.format(total))
        self.kpi_values['mean'].setText('{:.2f} Å²'.format(mean))
        self.summary.setText('A 埋藏 {:.2f} Å²　B 埋藏 {:.2f} Å²\n总埋藏 SASA = ΔA + ΔB：{:.2f} Å²　平均界面面积 = 总埋藏 / 2：{:.2f} Å²'.format(
            da, db, total, mean))
        note = '冻结坐标计算完成；三维表面只在插件创建的副本上着色，不改原始坐标或 B 因子。'
        if result.get('warnings'):
            note += '\n' + result['warnings'][0] + (' 其余提示见 JSON。' if len(result['warnings']) > 1 else '')
        self.message.setText(note)
        self._rows = sorted(result['residues'], key=lambda row: -row['buried_sasa'])
        self.status_badge.setText('● 计算完成 · {} 残基'.format(len(self._rows)))
        self.table.setRowCount(len(self._rows))
        for i, row in enumerate(self._rows):
            obj, segi, chain, resi, resn = row['residue']
            ratio = row['buried_sasa'] / row['isolated_sasa'] if row['isolated_sasa'] else 0.0
            values = [row['side'], '{} {} · {}链'.format(resn, resi, chain or '空'),
                      '{:.2f}'.format(row['isolated_sasa']), '{:.2f}'.format(row['complex_sasa']),
                      '{:.2f}'.format(row['buried_sasa']), '{:.1%}'.format(ratio), obj]
            for j, value in enumerate(values):
                item = QtWidgets.QTableWidgetItem(str(value))
                item.setData(QtCore.Qt.UserRole, i)
                if j == 0:
                    item.setTextAlignment(QtCore.Qt.AlignCenter)
                    color = self.theme.values['side_a'] if row['side'] == 'A' else self.theme.values['side_b']
                    item.setForeground(QtGui.QColor(color))
                    font = item.font()
                    font.setBold(True)
                    item.setFont(font)
                elif j in (2, 3, 4):
                    item.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                    if j == 4 and row['buried_sasa'] > 0:
                        font = item.font()
                        font.setBold(True)
                        item.setFont(font)
                elif j == 5:
                    item.setData(_BURIAL_RATIO_ROLE, ratio)
                    item.setData(_BURIAL_SIDE_ROLE, row['side'])
                self.table.setItem(i, j, item)
        self._fit_table_columns()
        if not is_default_language():
            retranslate_widget_tree(self)

    def _failed(self, message):
        if not self._closing:
            self.message.setText('计算失败：' + message)
            self.summary.setText('没有可用面积结果')
            self.status_badge.setText('计算失败')
            for val in self.kpi_values.values():
                val.setText('—')
            from .i18n import is_default_language, retranslate_widget_tree
            if not is_default_language():
                retranslate_widget_tree(self)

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
            self.message.setText('不能显示三维：' + reason)
            return
        from chempy import Atom, Bond
        from chempy.models import Indexed
        self.clear_surface()
        included = {row['id'] for row in self.area_result['atoms']}
        original = {atom['id']: atom for atom in self.structure['atoms']}
        model, indices = Indexed(), {}
        for aid in sorted(included):
            raw, atom = original[aid], Atom()
            for key in ('name', 'elem', 'resn', 'resi', 'chain', 'segi'):
                setattr(atom, 'symbol' if key == 'elem' else key, str(raw.get(key) or ''))
            atom.coord = list(raw['coord'])
            atom.q = float(raw.get('occupancy') if raw.get('occupancy') is not None else 1.)
            atom.formal_charge = int(raw.get('formal_charge') or 0)
            indices[aid] = len(model.atom)
            model.atom.append(atom)
        for a, b, order in self.structure.get('bonds', []):
            if a in indices and b in indices:
                bond = Bond()
                bond.index, bond.order = [indices[a], indices[b]], order
                model.bond.append(bond)
        name = '_ia_area_' + self._token
        if name in cmd.get_names('objects'):
            self.message.setText('面积副本名称已被占用，请关闭并重新打开此窗口。')
            return
        try:
            with _pause_undo():
                cmd.load_model(model, name, state=1, zoom=0)
                self._mapped.append(name)
                lease = cmd.get_unused_name('_ia_area_copy', alwaysnumber=1)
                cmd.select(lease, 'model "' + name + '"', enable=0)
                _SURFACE_LEASES[name] = (lease, len(model.atom))
                cmd.hide('everything', name)
                cmd.show('surface', name)
                cmd.set('transparency', .25, name)
                cmd.color('gray70', name)
                colors = ('marine', 'cyan', 'yellow', 'orange', 'red')
                peak = max((r['buried_sasa'] for r in self._rows), default=1.) or 1.
                buckets = {color: [] for color in colors}
                for row in self._rows:
                    numbers = [indices[i] + 1 for i in row['atom_ids']]
                    self._mapped_atoms[(row['side'], tuple(row['residue']))] = numbers
                    if row['buried_sasa'] > 0 and numbers:
                        color = colors[min(4, int(row['buried_sasa'] / peak * 4.999))]
                        buckets[color].extend(numbers)
                for color in colors:
                    bucket = buckets[color]
                    if bucket:
                        cmd.color(color, 'model "{}" and index {}'.format(name, _range_expression(sorted(set(bucket)))))
            self.message.setText('插件副本表面：蓝 → 青 → 黄 → 红表示每残基埋藏面积递增；灰色为 0。原结构保持不变。')
        except Exception as error:
            self.clear_surface()
            self.message.setText('无法建立面积表面：' + str(error))
        self._enable()

    def _choose_residue(self, row, _column):
        if not 0 <= row < len(getattr(self, '_rows', [])):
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
        from .i18n import tr
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr('导出界面面积'), 'interface_area.csv',
                                                       'CSV (*.csv);;JSON (*.json)')
        if path:
            try:
                export_interface_area(self.area_result, Path(path))
                self.message.setText('已导出：' + path)
            except Exception as error:
                self.message.setText('导出失败：' + str(error))

    def cancel_and_release(self):
        self._closing = True
        self.cancel()
        self.clear_surface()

    def closeEvent(self, event):
        self.cancel_and_release()
        super().closeEvent(event)
