"""Virtual ensemble tables: allocate data roles only for visible cells.

The scientific lists remain owned by the statistics result. These models keep
read-only references; a 10,001-state heatmap does not create 10,001 widgets or
QTableWidgetItems for each contact row, nor truncate the available states.
"""
from pymol.Qt import QtCore, QtGui, QtWidgets

from .fingerprint import TYPE_NAMES


def _residue(key):
    return '{} {} · {}链'.format(key[4], key[3], key[2] or '空')


def _contact_label(row):
    return '{} ↔ {} · {} / {}'.format(
        _residue(row['a_residue']), _residue(row['b_residue']),
        TYPE_NAMES.get(row['type'], row['type']),
        '候选' if row['status'] == 'candidate' else '符合判据')


class _HeatmapModel(QtCore.QAbstractTableModel):
    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.theme = theme
        self.rows, self.states = (), ()

    def set_result(self, rows, states):
        if any(len(row['state_values']) != len(states) for row in rows):
            raise ValueError('热图的构象数量与逐构象统计不一致。')
        self.beginResetModel()
        self.rows, self.states = rows, states
        self.endResetModel()

    def rowCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.states) + 1

    def headerData(self, section, orientation, role=QtCore.Qt.DisplayRole):
        if role != QtCore.Qt.DisplayRole:
            return None
        if orientation == QtCore.Qt.Horizontal:
            if section == 0:
                return '残基对 / 类型 / 证据'
            return str(self.states[section-1]) if 0 < section <= len(self.states) else None
        return str(section + 1)

    def data(self, index, role=QtCore.Qt.DisplayRole):
        if not index.isValid() or not (0 <= index.row() < len(self.rows)
                                       and 0 <= index.column() <= len(self.states)):
            return None
        row, column = self.rows[index.row()], index.column()
        if column == 0:
            if role in (QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole):
                return _contact_label(row)
            if role == QtCore.Qt.TextAlignmentRole:
                return int(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
            return None
        value = row['state_values'][column-1]
        if role == QtCore.Qt.DisplayRole:
            return 'NA' if value is None else '●' if value else ''
        if role == QtCore.Qt.ToolTipRole:
            return _contact_label(row) + '\n构象 {}：{}'.format(self.states[column-1],
                '不可用' if value is None else '出现' if value else '未出现')
        if role == QtCore.Qt.TextAlignmentRole:
            return int(QtCore.Qt.AlignCenter)
        if role == QtCore.Qt.BackgroundRole:
            return QtGui.QColor(self.theme.values['raised'] if value is None else
                               self.theme.values['selected'] if value else self.theme.values['base'])
        if role == QtCore.Qt.ForegroundRole:
            return QtGui.QColor(self.theme.values['muted'] if value is None else self.theme.values['text'])
        return None


class _FrameModel(QtCore.QAbstractTableModel):
    HEADERS = ('构象', '状态', '说明')

    def __init__(self, parent=None):
        super().__init__(parent)
        self.frames = ()

    def set_frames(self, frames):
        self.beginResetModel()
        self.frames = frames
        self.endResetModel()

    def rowCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.frames)

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.HEADERS)

    def headerData(self, section, orientation, role=QtCore.Qt.DisplayRole):
        if role == QtCore.Qt.DisplayRole:
            return self.HEADERS[section] if orientation == QtCore.Qt.Horizontal and 0 <= section < 3 else (
                str(section+1) if orientation == QtCore.Qt.Vertical else None)
        return None

    def data(self, index, role=QtCore.Qt.DisplayRole):
        if not index.isValid() or not (0 <= index.row() < len(self.frames) and 0 <= index.column() < 3):
            return None
        if role not in (QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole):
            return None
        frame = self.frames[index.row()]
        values = (str(frame['state']), '有效' if frame['status'] == 'complete' else 'NA · '+frame['status'],
                  str(frame.get('error', '')))
        return values[index.column()]


class _VirtualTable(QtWidgets.QTableView):
    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.theme = theme
        self.setAlternatingRowColors(True)
        self.setWordWrap(False)
        self.setShowGrid(False)
        self.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.verticalHeader().hide()
        self.verticalHeader().setMinimumSectionSize(24)
        self.verticalHeader().setDefaultSectionSize(30)
        self.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        header = self.horizontalHeader()
        self._header_style = QtWidgets.QStyleFactory.create('Fusion')
        self._header_style.setParent(header)
        header.setStyle(self._header_style)
        header.setStretchLastSection(False)

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.viewport().setPalette(theme.palette(self.viewport().palette()))
        self.viewport().setAutoFillBackground(True)
        header = self.horizontalHeader()
        palette = theme.palette(header.palette())
        for role in (QtGui.QPalette.Window, QtGui.QPalette.Base):
            palette.setColor(role, QtGui.QColor(theme.values['raised']))
        header.setPalette(palette)
        header.viewport().setPalette(palette)
        header.viewport().setAutoFillBackground(True)
        model = self.model()
        if isinstance(model, _HeatmapModel):
            model.theme = theme
            if model.rowCount() and model.columnCount():
                model.dataChanged.emit(model.index(0, 0),
                    model.index(model.rowCount()-1, model.columnCount()-1),
                    [QtCore.Qt.BackgroundRole, QtCore.Qt.ForegroundRole])
        self.viewport().update()

    def rowCount(self):
        return self.model().rowCount()

    def columnCount(self):
        return self.model().columnCount()


class VirtualHeatmapTable(_VirtualTable):
    def __init__(self, theme, parent=None):
        super().__init__(theme, parent)
        self._data_model = _HeatmapModel(theme, self)
        self.setModel(self._data_model)
        self.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectItems)
        header = self.horizontalHeader()
        header.setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        header.setMinimumSectionSize(28)
        header.setDefaultSectionSize(36)
        self.setColumnWidth(0, 350)
        self.set_theme(theme)

    def set_result(self, rows, states):
        self._data_model.set_result(rows, states)
        self.setColumnWidth(0, 350)

    def clear_data(self):
        self.set_result((), ())


class FrameStatusTable(_VirtualTable):
    def __init__(self, theme, parent=None):
        super().__init__(theme, parent)
        self._data_model = _FrameModel(self)
        self.setModel(self._data_model)
        self.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        header = self.horizontalHeader()
        header.setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        header.setSectionResizeMode(2, QtWidgets.QHeaderView.Stretch)
        self.setColumnWidth(0, 90)
        self.setColumnWidth(1, 140)
        self.set_theme(theme)

    def set_frames(self, frames):
        self._data_model.set_frames(frames)

    def clear_data(self):
        self.set_frames(())
