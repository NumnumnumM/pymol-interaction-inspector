"""Virtual ensemble tables: allocate data roles only for visible cells.

The scientific lists remain owned by the statistics result. These models keep
read-only references; a 10,001-state heatmap does not create 10,001 widgets or
QTableWidgetItems for each contact row, nor truncate the available states.
"""
from bisect import bisect_left

from .qt_compat import QtCore, QtGui, QtWidgets

from .fingerprint import TYPE_NAMES
from .ensemble_chart_data import kind_color
from .i18n import is_default_language, tr


def _residue(key):
    return '{} {} · {}链'.format(key[4], key[3], key[2] or '空')


def _contact_label(row):
    return '{} ↔ {} · {} / {}'.format(
        _residue(row['a_residue']), _residue(row['b_residue']),
        TYPE_NAMES.get(row['type'], row['type']),
        '候选' if row['status'] == 'candidate' else '符合判据')


def _pair_only_label(row):
    return '{} ↔ {}'.format(_residue(row['a_residue']), _residue(row['b_residue']))


def _meta_label(row):
    return '{} · {}'.format(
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
                return tr('残基对 / 类型 / 证据')
            return str(self.states[section-1]) if 0 < section <= len(self.states) else None
        return str(section + 1)

    def refresh_i18n(self):
        cols = self.columnCount()
        if cols > 0:
            self.headerDataChanged.emit(QtCore.Qt.Horizontal, 0, cols - 1)
        rows = self.rowCount()
        if rows > 0 and cols > 0:
            self.dataChanged.emit(
                self.index(0, 0),
                self.index(rows - 1, cols - 1),
                [QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole],
            )

    def data(self, index, role=QtCore.Qt.DisplayRole):
        if not index.isValid() or not (0 <= index.row() < len(self.rows)
                                       and 0 <= index.column() <= len(self.states)):
            return None
        row, column = self.rows[index.row()], index.column()
        if column == 0:
            if role in (QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole):
                return tr(_contact_label(row))
            if role == QtCore.Qt.TextAlignmentRole:
                return int(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
            return None
        value = row['state_values'][column-1]
        if role == QtCore.Qt.DisplayRole:
            return 'NA' if value is None else '●' if value else ''
        if role == QtCore.Qt.ToolTipRole:
            return tr(_contact_label(row) + '\n构象 {}：{}'.format(self.states[column-1],
                '不可用' if value is None else '出现' if value else '未出现'))
        if role == QtCore.Qt.TextAlignmentRole:
            return int(QtCore.Qt.AlignCenter)
        if role == QtCore.Qt.BackgroundRole:
            return QtGui.QColor(self.theme.values['raised'] if value is None else
                               self.theme.values['selected'] if value else self.theme.values['base'])
        if role == QtCore.Qt.ForegroundRole:
            return QtGui.QColor(self.theme.values['muted'] if value is None else self.theme.values['text'])
        return None


class _FrozenColumnModel(QtCore.QAbstractTableModel):
    """O(1) single-column adapter exposing only column 0 of ``_HeatmapModel``."""

    def __init__(self, source, parent=None):
        super().__init__(parent)
        self.source = source
        source.modelAboutToBeReset.connect(self.beginResetModel)
        source.modelReset.connect(self.endResetModel)
        source.dataChanged.connect(self._forward_change)
        source.headerDataChanged.connect(self._forward_header_change)

    def _forward_header_change(self, orientation, first, last):
        if orientation == QtCore.Qt.Horizontal:
            if first <= 0 <= last:
                self.headerDataChanged.emit(orientation, 0, 0)
        else:
            self.headerDataChanged.emit(orientation, first, last)

    def refresh_i18n(self):
        self.headerDataChanged.emit(QtCore.Qt.Horizontal, 0, 0)
        rows = self.rowCount()
        if rows > 0:
            self.dataChanged.emit(
                self.index(0, 0),
                self.index(rows - 1, 0),
                [QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole],
            )

    def _forward_change(self, top_left, bottom_right, roles=None):
        if top_left.column() <= 0 <= bottom_right.column() and self.rowCount():
            self.dataChanged.emit(
                self.index(top_left.row(), 0),
                self.index(min(bottom_right.row(), self.rowCount() - 1), 0),
                roles or [],
            )

    def rowCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else self.source.rowCount()

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else 1

    def headerData(self, section, orientation, role=QtCore.Qt.DisplayRole):
        return self.source.headerData(section, orientation, role)

    def data(self, index, role=QtCore.Qt.DisplayRole):
        if not index.isValid() or index.column() != 0:
            return None
        return self.source.data(self.source.index(index.row(), 0), role)


class _HeatmapCellDelegate(QtWidgets.QStyledItemDelegate):
    """Paint 6-type semantic cells & crisp frozen labels without mutating model data roles."""

    def __init__(self, table, frozen_mode=False):
        super().__init__(table)
        self.table = table
        self.frozen_mode = frozen_mode

    def paint(self, painter, option, index):
        source = self.table._data_model
        if not index.isValid() or not (0 <= index.row() < len(source.rows)):
            super().paint(painter, option, index)
            return
        row = source.rows[index.row()]
        theme = self.table.theme
        v = theme.values
        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        col_color = QtGui.QColor(theme.category(kind_color(row['type'], theme.dark)))
        rect = option.rect

        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing)

        # Base row fill
        alt = (index.row() % 2 == 1)
        if selected:
            base_bg = QtGui.QColor(v['selected'])
        elif alt:
            base_bg = QtGui.QColor(v['surface'])
        else:
            base_bg = QtGui.QColor(v['base'])
        painter.fillRect(rect, base_bg)

        # Subtle bottom hairline
        painter.setPen(QtGui.QPen(QtGui.QColor(v['divider']), 0.7))
        painter.drawLine(rect.left(), rect.bottom(), rect.right(), rect.bottom())

        if self.frozen_mode or index.column() == 0:
            # Left semantic category stripe
            painter.setPen(QtCore.Qt.NoPen)
            painter.setBrush(col_color)
            painter.drawRoundedRect(QtCore.QRectF(rect.left() + 5, rect.top() + 5, 3.5, max(8, rect.height() - 10)), 1.75, 1.75)

            # Right column separator on frozen pane
            if self.frozen_mode:
                painter.setPen(QtGui.QPen(QtGui.QColor(v['border']), 1.0))
                painter.drawLine(rect.right(), rect.top(), rect.right(), rect.bottom())

            from .i18n import tr
            pair_text = tr(_pair_only_label(row))
            meta_text = tr(_meta_label(row))
            font_meta = QtGui.QFont(option.font)
            font_meta.setPixelSize(max(10, option.font.pixelSize() - 1 if option.font.pixelSize() > 0 else 11))
            meta_w = QtGui.QFontMetrics(font_meta).horizontalAdvance(meta_text) + 14

            pair_rect = QtCore.QRect(rect.left() + 14, rect.top(), max(40, rect.width() - meta_w - 18), rect.height())
            font_pair = QtGui.QFont(option.font)
            font_pair.setWeight(QtGui.QFont.DemiBold)
            painter.setFont(font_pair)
            painter.setPen(QtGui.QColor(v['select_ink'] if selected else v['text']))
            elided_pair = QtGui.QFontMetrics(font_pair).elidedText(pair_text, QtCore.Qt.ElideRight, pair_rect.width())
            painter.drawText(pair_rect, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter, elided_pair)

            meta_rect = QtCore.QRect(rect.right() - meta_w, rect.top(), meta_w - 6, rect.height())
            painter.setFont(font_meta)
            painter.setPen(QtGui.QColor(v['select_ink'] if selected else (v['warn'] if row['status'] == 'candidate' else v['muted'])))
            painter.drawText(meta_rect, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, meta_text)
            painter.restore()
            return

        # State cell (column >= 1)
        state_col = index.column() - 1
        if not (0 <= state_col < len(row['state_values'])):
            painter.restore()
            return
        value = row['state_values'][state_col]
        if value is None:
            # NA hatched cell
            na_bg = QtGui.QColor(v['raised'])
            painter.fillRect(rect.adjusted(1, 1, -1, -1), na_bg)
            hatch = QtGui.QBrush(QtGui.QColor(v['muted']), QtCore.Qt.BDiagPattern)
            painter.fillRect(rect.adjusted(1, 1, -1, -1), hatch)
            if rect.width() >= 26:
                font_na = QtGui.QFont(option.font)
                font_na.setPixelSize(10)
                font_na.setWeight(QtGui.QFont.DemiBold)
                painter.setFont(font_na)
                painter.setPen(QtGui.QColor(v['muted']))
                painter.drawText(rect, QtCore.Qt.AlignCenter, 'NA')
        elif value:
            # Present contact: solid pill for matched, translucent outlined pill for candidate
            pad_x = 3.5 if rect.width() >= 28 else 2.0
            pad_y = 4.5
            cell = QtCore.QRectF(rect.left() + pad_x, rect.top() + pad_y,
                                 max(6.0, rect.width() - pad_x * 2),
                                 max(8.0, rect.height() - pad_y * 2))
            if row['status'] == 'candidate':
                soft = QtGui.QColor(col_color)
                soft.setAlpha(60 if theme.dark else 48)
                painter.setBrush(soft)
                painter.setPen(QtGui.QPen(col_color, 1.3))
                painter.drawRoundedRect(cell, 4.0, 4.0)
            else:
                painter.setPen(QtCore.Qt.NoPen)
                painter.setBrush(col_color)
                painter.drawRoundedRect(cell, 4.0, 4.0)
            if selected:
                painter.setPen(QtGui.QPen(QtGui.QColor(v['text']), 1.4))
                painter.setBrush(QtCore.Qt.NoBrush)
                painter.drawRoundedRect(cell.adjusted(-1, -1, 1, 1), 4.5, 4.5)
        else:
            # Absent contact: clean subtle center dot
            dot_c = QtGui.QColor(v['border'])
            painter.setPen(QtCore.Qt.NoPen)
            painter.setBrush(dot_c)
            painter.drawEllipse(QtCore.QPointF(rect.center()), 1.4, 1.4)
        painter.restore()


class _FrameModel(QtCore.QAbstractTableModel):
    HEADERS = ('构象', '状态', '说明')
    _HEADER_TR_KEYS = ('构象序号', '状态', '状态说明')

    def __init__(self, theme=None, parent=None):
        super().__init__(parent)
        self.theme = theme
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
            if orientation == QtCore.Qt.Horizontal and 0 <= section < 3:
                return self.HEADERS[section] if is_default_language() else tr(self._HEADER_TR_KEYS[section])
            return str(section+1) if orientation == QtCore.Qt.Vertical else None
        return None

    def refresh_i18n(self):
        self.headerDataChanged.emit(QtCore.Qt.Horizontal, 0, len(self.HEADERS) - 1)
        if self.frames:
            self.dataChanged.emit(
                self.index(0, 0),
                self.index(len(self.frames) - 1, len(self.HEADERS) - 1),
                [QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole],
            )

    def data(self, index, role=QtCore.Qt.DisplayRole):
        if not index.isValid() or not (0 <= index.row() < len(self.frames) and 0 <= index.column() < 3):
            return None
        frame = self.frames[index.row()]
        ok = (frame['status'] == 'complete')
        if role in (QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole):
            values = (str(frame['state']), tr('有效') if ok else 'NA · ' + frame['status'],
                      tr(str(frame.get('error', ''))))
            return values[index.column()]
        if role == QtCore.Qt.ForegroundRole and self.theme is not None:
            v = self.theme.values
            if index.column() == 1:
                return QtGui.QColor(v['ok'] if ok else v['warn'])
            if index.column() == 2 and not ok:
                return QtGui.QColor(v['muted'])
        if role == QtCore.Qt.TextAlignmentRole and index.column() == 0:
            return int(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        return None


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

    def _apply_header_theme(self, view, theme):
        header = view.horizontalHeader()
        palette = theme.palette(header.palette())
        for role in (QtGui.QPalette.Window, QtGui.QPalette.Base):
            palette.setColor(role, QtGui.QColor(theme.values['raised']))
        header.setPalette(palette)
        header.viewport().setPalette(palette)
        header.viewport().setAutoFillBackground(True)

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.viewport().setPalette(theme.palette(self.viewport().palette()))
        self.viewport().setAutoFillBackground(True)
        self._apply_header_theme(self, theme)
        model = self.model()
        if isinstance(model, _HeatmapModel):
            model.theme = theme
            if model.rowCount() and model.columnCount():
                model.dataChanged.emit(model.index(0, 0),
                    model.index(model.rowCount()-1, model.columnCount()-1),
                    [QtCore.Qt.BackgroundRole, QtCore.Qt.ForegroundRole])
        elif isinstance(model, _FrameModel):
            model.theme = theme
            if model.rowCount() and model.columnCount():
                model.dataChanged.emit(model.index(0, 0),
                    model.index(model.rowCount()-1, model.columnCount()-1),
                    [QtCore.Qt.ForegroundRole])
        self.viewport().update()

    def rowCount(self):
        return self.model().rowCount()

    def columnCount(self):
        return self.model().columnCount()


class VirtualHeatmapTable(_VirtualTable):
    row_activated = QtCore.Signal(int)

    def __init__(self, theme, parent=None):
        super().__init__(theme, parent)
        self._data_model = _HeatmapModel(theme, self)
        self.setModel(self._data_model)
        self.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectItems)
        self._cell_delegate = _HeatmapCellDelegate(self, frozen_mode=False)
        self.setItemDelegate(self._cell_delegate)
        header = self.horizontalHeader()
        header.setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        header.setMinimumSectionSize(20)
        header.setDefaultSectionSize(36)
        self.setColumnWidth(0, 350)

        # Synchronized frozen first column (QTableView, never QTableWidget)
        self._frozen_model = _FrozenColumnModel(self._data_model, self)
        self._frozen = QtWidgets.QTableView(self)
        self._frozen.setObjectName('iiFrozenHeatmapColumn')
        self._frozen.setModel(self._frozen_model)
        self._frozen.setItemDelegate(_HeatmapCellDelegate(self, frozen_mode=True))
        self._frozen.setFocusPolicy(QtCore.Qt.NoFocus)
        self._frozen.verticalHeader().hide()
        self._frozen.verticalHeader().setMinimumSectionSize(24)
        self._frozen.verticalHeader().setDefaultSectionSize(30)
        self._frozen.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self._frozen.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self._frozen.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self._frozen.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self._frozen.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self._frozen.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self._frozen.setFrameShape(QtWidgets.QFrame.NoFrame)
        self._frozen.setShowGrid(False)
        self._frozen.setWordWrap(False)
        fheader = self._frozen.horizontalHeader()
        self._frozen_header_style = QtWidgets.QStyleFactory.create('Fusion')
        self._frozen_header_style.setParent(fheader)
        fheader.setStyle(self._frozen_header_style)
        fheader.setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        fheader.setStretchLastSection(False)
        self._frozen.setColumnWidth(0, 350)

        self.viewport().stackUnder(self._frozen)
        self.verticalScrollBar().valueChanged.connect(self._frozen.verticalScrollBar().setValue)
        self._frozen.verticalScrollBar().valueChanged.connect(self.verticalScrollBar().setValue)
        header.sectionResized.connect(self._on_section_resized)
        self._frozen.clicked.connect(lambda idx: self.row_activated.emit(idx.row()))
        self._frozen.doubleClicked.connect(lambda idx: self.row_activated.emit(idx.row()))
        self.set_theme(theme)
        self._update_frozen_geometry()

    def _on_section_resized(self, logical_index, _old_size, new_size):
        if logical_index == 0:
            self._frozen.setColumnWidth(0, new_size)
            self._update_frozen_geometry()

    def _update_frozen_geometry(self):
        fw = self.frameWidth()
        col_w = self.columnWidth(0)
        vh = self.viewport().height()
        hh = self.horizontalHeader().height()
        self._frozen.horizontalHeader().setFixedHeight(hh)
        self._frozen.setGeometry(fw, fw, col_w, vh + hh)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._update_frozen_geometry()

    def showEvent(self, event):
        super().showEvent(event)
        self._update_frozen_geometry()

    def set_theme(self, theme):
        super().set_theme(theme)
        if hasattr(self, '_frozen'):
            self._frozen.setPalette(theme.palette(self._frozen.palette()))
            self._frozen.viewport().setPalette(theme.palette(self._frozen.viewport().palette()))
            self._frozen.viewport().setAutoFillBackground(True)
            self._apply_header_theme(self._frozen, theme)
            self._frozen.viewport().update()

    def set_cell_width(self, pixels):
        pixels = max(20, min(80, int(pixels)))
        header = self.horizontalHeader()
        header.setDefaultSectionSize(pixels)
        self.setColumnWidth(0, 350)
        self._frozen.setColumnWidth(0, 350)
        self._update_frozen_geometry()
        self.viewport().update()

    def scroll_to_state(self, state):
        states = self._data_model.states
        if not states:
            return None
        pos = bisect_left(states, int(state))
        if pos >= len(states):
            pos = len(states) - 1
        elif pos > 0 and abs(states[pos - 1] - state) < abs(states[pos] - state):
            pos -= 1
        col = pos + 1
        row = max(0, self.currentIndex().row()) if self._data_model.rowCount() else 0
        if self._data_model.rowCount():
            idx = self._data_model.index(row, col)
            self.setCurrentIndex(idx)
            self.scrollTo(idx, QtWidgets.QAbstractItemView.PositionAtCenter)
            # Make sure the scrolled column is not hidden beneath the frozen pane
            rect = self.visualRect(idx)
            frozen_w = self.columnWidth(0)
            if rect.left() < frozen_w:
                bar = self.horizontalScrollBar()
                bar.setValue(max(bar.minimum(), bar.value() - (frozen_w - rect.left() + 12)))
        return states[pos]

    def set_result(self, rows, states):
        self._data_model.set_result(rows, states)
        self.setColumnWidth(0, 350)
        self._frozen.setColumnWidth(0, 350)
        self._update_frozen_geometry()

    def clear_data(self):
        self.set_result((), ())


class FrameStatusTable(_VirtualTable):
    def __init__(self, theme, parent=None):
        super().__init__(theme, parent)
        self._all_frames = ()
        self._status_filter = 'all'
        self._data_model = _FrameModel(theme, self)
        self.setModel(self._data_model)
        self.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        header = self.horizontalHeader()
        header.setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        header.setSectionResizeMode(2, QtWidgets.QHeaderView.Stretch)
        self.setColumnWidth(0, 90)
        self.setColumnWidth(1, 145)
        self.set_theme(theme)

    def set_frames(self, frames):
        self._all_frames = frames
        self._apply_filter()

    def set_status_filter(self, mode):
        if mode not in ('all', 'valid', 'invalid'):
            mode = 'all'
        if mode == self._status_filter:
            return
        self._status_filter = mode
        self._apply_filter()

    def _apply_filter(self):
        if self._status_filter == 'all':
            self._data_model.set_frames(self._all_frames)
        elif self._status_filter == 'valid':
            self._data_model.set_frames([f for f in self._all_frames if f['status'] == 'complete'])
        else:
            self._data_model.set_frames([f for f in self._all_frames if f['status'] != 'complete'])

    def clear_data(self):
        self._all_frames = ()
        self._data_model.set_frames(())
