"""Reusable table, caption, status, and row-navigation widgets for Inspector."""

import re
from html import escape

from .i18n import trf
from .qt_compat import QtCore, QtGui, QtWidgets


KINDS = {
    "hbond": ("氢键", "#4CC9DC"),
    "hydrophobic": ("疏水接触", "#EAA94C"),
    "salt_bridge": ("盐桥", "#C18AD9"),
    "pi_stacking": ("π–π 堆积", "#5889D8"),
    "cation_pi": ("阳离子–π", "#C45D78"),
    "water_bridge": ("水桥", "#329F85"),
    "halogen_bond": ("卤键", "#E56B4E"),
    "metal_coordination": ("金属配位", "#7FB038"),
}


def _table(columns, *, resize_to_contents=True):
    table = QtWidgets.QTableWidget(0, len(columns))
    table.setHorizontalHeaderLabels(columns)
    table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
    table.setShowGrid(False)
    table.setWordWrap(False)
    table.setAlternatingRowColors(True)
    table.verticalHeader().setMinimumSectionSize(24)
    table.verticalHeader().setDefaultSectionSize(28)
    table.verticalHeader().hide()
    table.horizontalHeader().setStretchLastSection(False)
    table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
    mode = QtWidgets.QHeaderView.ResizeToContents if resize_to_contents else QtWidgets.QHeaderView.Interactive
    for i in range(1, len(columns)):
        table.horizontalHeader().setSectionResizeMode(i, mode)
    table.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
    table.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
    table.setMinimumHeight(65)
    return table


_DOT_CACHE = {}
_BRUSH_CACHE = {}


def _color_dot(hex_color):
    key = str(hex_color or "")
    if key in _DOT_CACHE:
        return _DOT_CACHE[key]
    pm = QtGui.QPixmap(16, 16)
    pm.fill(QtCore.Qt.transparent)
    p = QtGui.QPainter(pm)
    p.setRenderHint(QtGui.QPainter.Antialiasing, True)
    p.setPen(QtCore.Qt.NoPen)
    p.setBrush(QtGui.QColor(key))
    p.drawEllipse(3, 3, 10, 10)
    p.end()
    pm.setDevicePixelRatio(2.0)
    icon = QtGui.QIcon(pm)
    _DOT_CACHE[key] = icon
    return icon


def _color_brush(hex_color):
    key = str(hex_color or "")
    brush = _BRUSH_CACHE.get(key)
    if brush is None:
        brush = QtGui.QBrush(QtGui.QColor(key))
        _BRUSH_CACHE[key] = brush
    return brush


class _VirtualCellItem:
    """Lightweight QTableWidgetItem-compatible proxy backed by a virtual model cell."""

    __slots__ = ("_model", "_row", "_col")

    def __init__(self, model, row, col):
        self._model = model
        self._row = int(row)
        self._col = int(col)

    def row(self):
        return self._row

    def column(self):
        return self._col

    def data(self, role):
        return self._model._cell_data(self._row, self._col, role)

    def setData(self, role, value):
        self._model.setData(self._model.index(self._row, self._col), value, role)

    def text(self):
        val = self.data(QtCore.Qt.DisplayRole)
        return "" if val is None else str(val)

    def setText(self, value):
        self.setData(QtCore.Qt.DisplayRole, value)

    def toolTip(self):
        val = self.data(QtCore.Qt.ToolTipRole)
        return "" if val is None else str(val)

    def setToolTip(self, value):
        self.setData(QtCore.Qt.ToolTipRole, value)

    def icon(self):
        val = self.data(QtCore.Qt.DecorationRole)
        return val if isinstance(val, QtGui.QIcon) else QtGui.QIcon()

    def foreground(self):
        val = self.data(QtCore.Qt.ForegroundRole)
        if isinstance(val, QtGui.QBrush):
            return val
        if isinstance(val, QtGui.QColor):
            return QtGui.QBrush(val)
        return QtGui.QBrush()

    def background(self):
        val = self.data(QtCore.Qt.BackgroundRole)
        if isinstance(val, QtGui.QBrush):
            return val
        if isinstance(val, QtGui.QColor):
            return QtGui.QBrush(val)
        return QtGui.QBrush()

    def textAlignment(self):
        val = self.data(QtCore.Qt.TextAlignmentRole)
        return int(val) if val is not None else 0

    def setTextAlignment(self, alignment):
        self.setData(QtCore.Qt.TextAlignmentRole, int(alignment))

    def font(self):
        val = self.data(QtCore.Qt.FontRole)
        return val if isinstance(val, QtGui.QFont) else QtGui.QFont()


class _VirtualHeaderItem:
    """Lightweight horizontalHeaderItem proxy backed by a virtual table model."""

    __slots__ = ("_model", "_col")

    def __init__(self, model, col):
        self._model = model
        self._col = int(col)

    def data(self, role):
        return self._model.headerData(self._col, QtCore.Qt.Horizontal, role)

    def setData(self, role, value):
        self._model.setHeaderData(self._col, QtCore.Qt.Horizontal, value, role)

    def text(self):
        val = self.data(QtCore.Qt.DisplayRole)
        return "" if val is None else str(val)

    def setText(self, value):
        self.setData(QtCore.Qt.DisplayRole, value)

    def toolTip(self):
        val = self.data(QtCore.Qt.ToolTipRole)
        return "" if val is None else str(val)

    def setToolTip(self, value):
        self.setData(QtCore.Qt.ToolTipRole, value)

    def textAlignment(self):
        val = self.data(QtCore.Qt.TextAlignmentRole)
        return int(val) if val is not None else 0

    def setTextAlignment(self, alignment):
        self.setData(QtCore.Qt.TextAlignmentRole, int(alignment))

    def foreground(self):
        val = self.data(QtCore.Qt.ForegroundRole)
        if isinstance(val, QtGui.QBrush):
            return val
        if isinstance(val, QtGui.QColor):
            return QtGui.QBrush(val)
        return QtGui.QBrush()

    def setForeground(self, brush):
        self.setData(QtCore.Qt.ForegroundRole, brush)


class _VirtualTableModel(QtCore.QAbstractTableModel):
    """Base QAbstractTableModel providing widget-API parity and live i18n refresh."""

    def __init__(self, headers, parent=None):
        super().__init__(parent)
        self._headers = list(headers)
        self._header_tips = {}
        self._header_alignments = {}
        self._header_foregrounds = {}
        self._extra = {}
        self._theme = None

    def rowCount(self, parent=QtCore.QModelIndex()):
        if parent.isValid():
            return 0
        return self._row_count()

    def columnCount(self, parent=QtCore.QModelIndex()):
        if parent.isValid():
            return 0
        return self._column_count()

    def _row_count(self):
        return 0

    def _column_count(self):
        return len(self._headers)

    def _cell_data(self, row, col, role):
        key = (row, col, int(role))
        if key in self._extra:
            return self._extra[key]
        return None

    def data(self, index, role=QtCore.Qt.DisplayRole):
        if not index.isValid():
            return None
        row, col = index.row(), index.column()
        if not (0 <= row < self._row_count() and 0 <= col < self._column_count()):
            return None
        key = (row, col, int(role))
        if key in self._extra:
            return self._extra[key]
        return self._cell_data(row, col, role)

    def setData(self, index, value, role=QtCore.Qt.EditRole):
        if not index.isValid():
            return False
        self._extra[(index.row(), index.column(), int(role))] = value
        self.dataChanged.emit(index, index, [role])
        return True

    def headerData(self, section, orientation, role=QtCore.Qt.DisplayRole):
        if orientation == QtCore.Qt.Horizontal and 0 <= section < len(self._headers):
            if role == QtCore.Qt.DisplayRole:
                from .i18n import tr
                return tr(self._headers[section])
            if role == QtCore.Qt.ToolTipRole:
                tip = self._header_tips.get(section)
                if tip:
                    from .i18n import tr
                    return tr(tip)
            if role == QtCore.Qt.TextAlignmentRole:
                return self._header_alignments.get(section)
            if role == QtCore.Qt.ForegroundRole:
                return self._header_foregrounds.get(section)
        return None

    def setHeaderData(self, section, orientation, value, role=QtCore.Qt.EditRole):
        if orientation == QtCore.Qt.Horizontal and 0 <= section < len(self._headers):
            if role in (QtCore.Qt.DisplayRole, QtCore.Qt.EditRole):
                self._headers[section] = str(value)
                self.headerDataChanged.emit(orientation, section, section)
                return True
            if role == QtCore.Qt.ToolTipRole:
                self._header_tips[section] = str(value)
                self.headerDataChanged.emit(orientation, section, section)
                return True
            if role == QtCore.Qt.TextAlignmentRole:
                self._header_alignments[section] = int(value)
                self.headerDataChanged.emit(orientation, section, section)
                return True
            if role == QtCore.Qt.ForegroundRole:
                self._header_foregrounds[section] = value
                self.headerDataChanged.emit(orientation, section, section)
                return True
        return False

    def set_theme(self, theme):
        self._theme = theme
        cols = self._column_count()
        rows = self._row_count()
        if rows > 0 and cols > 0:
            self.dataChanged.emit(self.index(0, 0), self.index(rows - 1, cols - 1))

    def refresh_i18n(self):
        cols = self._column_count()
        rows = self._row_count()
        if cols > 0:
            self.headerDataChanged.emit(QtCore.Qt.Horizontal, 0, cols - 1)
        if rows > 0 and cols > 0:
            self.dataChanged.emit(self.index(0, 0), self.index(rows - 1, cols - 1))


class _VirtualTableWidget(QtWidgets.QTableView):
    """QTableView with QTableWidget-compatible inspection, selection, and sort API."""

    currentCellChanged = QtCore.Signal(int, int, int, int)
    cellClicked = QtCore.Signal(int, int)
    cellDoubleClicked = QtCore.Signal(int, int)
    itemDoubleClicked = QtCore.Signal(object)
    itemSelectionChanged = QtCore.Signal()

    def __init__(self, model=None, parent=None):
        super().__init__(parent)
        self._sel_connected = None
        self.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.setShowGrid(False)
        self.setWordWrap(False)
        self.setAlternatingRowColors(True)
        self.verticalHeader().setMinimumSectionSize(24)
        self.verticalHeader().setDefaultSectionSize(28)
        self.verticalHeader().hide()
        self.horizontalHeader().setStretchLastSection(False)
        self.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.setMinimumHeight(65)
        self.clicked.connect(self._on_clicked)
        self.doubleClicked.connect(self._on_double_clicked)
        if model is not None:
            self.setModel(model)

    def setModel(self, model):
        if self._sel_connected is not None:
            try:
                self._sel_connected.currentChanged.disconnect(self._on_current_changed)
                self._sel_connected.selectionChanged.disconnect(self._on_selection_changed)
            except Exception:
                pass
        super().setModel(model)
        sm = self.selectionModel()
        self._sel_connected = sm
        if sm is not None:
            sm.currentChanged.connect(self._on_current_changed)
            sm.selectionChanged.connect(self._on_selection_changed)

    def _on_clicked(self, index):
        if index.isValid():
            self.cellClicked.emit(index.row(), index.column())

    def _on_double_clicked(self, index):
        if index.isValid():
            self.cellDoubleClicked.emit(index.row(), index.column())
            item = self.item(index.row(), index.column())
            if item is not None:
                self.itemDoubleClicked.emit(item)

    def _on_current_changed(self, current, previous):
        cr = current.row() if current.isValid() else -1
        cc = current.column() if current.isValid() else -1
        pr = previous.row() if previous.isValid() else -1
        pc = previous.column() if previous.isValid() else -1
        self.currentCellChanged.emit(cr, cc, pr, pc)

    def _on_selection_changed(self, _selected, _deselected):
        self.itemSelectionChanged.emit()

    def rowCount(self):
        m = self.model()
        return m.rowCount() if m is not None else 0

    def columnCount(self):
        m = self.model()
        return m.columnCount() if m is not None else 0

    def item(self, row, col):
        m = self.model()
        if m is None or not (0 <= row < m.rowCount() and 0 <= col < m.columnCount()):
            return None
        return _VirtualCellItem(m, row, col)

    def horizontalHeaderItem(self, col):
        m = self.model()
        if m is None or not (0 <= col < m.columnCount()):
            return None
        return _VirtualHeaderItem(m, col)

    def setRowCount(self, count):
        m = self.model()
        if count == 0 and m is not None and hasattr(m, "clear_rows"):
            m.clear_rows()

    def clearContents(self):
        m = self.model()
        if m is not None and hasattr(m, "clear_rows"):
            m.clear_rows()

    def currentRow(self):
        idx = self.currentIndex()
        return idx.row() if idx.isValid() else -1

    def currentColumn(self):
        idx = self.currentIndex()
        return idx.column() if idx.isValid() else -1

    def setCurrentCell(self, row, col):
        m = self.model()
        sm = self.selectionModel()
        if m is None or sm is None:
            return
        if row < 0 or col < 0 or row >= m.rowCount() or col >= m.columnCount():
            sm.clearCurrentIndex()
            sm.clearSelection()
            return
        idx = m.index(row, col)
        flags = QtCore.QItemSelectionModel.ClearAndSelect
        if self.selectionBehavior() == QtWidgets.QAbstractItemView.SelectRows:
            flags |= QtCore.QItemSelectionModel.Rows
        sm.setCurrentIndex(idx, flags)

    def selectedItems(self):
        m = self.model()
        sm = self.selectionModel()
        if m is None or sm is None:
            return []
        return [_VirtualCellItem(m, idx.row(), idx.column()) for idx in sm.selectedIndexes()]

    def visualItemRect(self, item):
        if item is None or self.model() is None:
            return QtCore.QRect()
        return self.visualRect(self.model().index(item.row(), item.column()))

    def scrollToItem(self, item, hint=QtWidgets.QAbstractItemView.EnsureVisible):
        if item is None or self.model() is None:
            return
        self.scrollTo(self.model().index(item.row(), item.column()), hint)

    def sortItems(self, column, order=QtCore.Qt.AscendingOrder):
        m = self.model()
        if m is not None:
            m.sort(column, order)
        hdr = self.horizontalHeader()
        if hdr is not None:
            prev = hdr.blockSignals(True)
            hdr.setSortIndicator(column, order)
            hdr.blockSignals(prev)

    def setSortingEnabled(self, enable):
        was = self.isSortingEnabled()
        if bool(enable) == was:
            return
        if not enable:
            super().setSortingEnabled(False)
            return
        hdr = self.horizontalHeader()
        if hdr is not None and hdr.sortIndicatorSection() < 0:
            super().setSortingEnabled(True)
            hdr.setSortIndicator(-1, hdr.sortIndicatorOrder())
        else:
            super().setSortingEnabled(True)

    def set_theme(self, theme):
        m = self.model()
        if m is not None and hasattr(m, "set_theme"):
            m.set_theme(theme)


class _ContactsTableModel(_VirtualTableModel):
    """Virtual model for Inspector.contacts (O(1) repopulation, lazy ToolTipRole)."""

    def __init__(self, headers, parent=None):
        super().__init__(headers, parent)
        self._rows = []
        self._source_to_row = {}

    def _row_count(self):
        return len(self._rows)

    def clear_rows(self):
        if not self._rows and not self._extra:
            return
        self.beginResetModel()
        self._rows = []
        self._source_to_row = {}
        self._extra.clear()
        self.endResetModel()

    def set_rows(self, rows, theme=None):
        self.beginResetModel()
        if theme is not None:
            self._theme = theme
        parsed = []
        src_map = {}
        for idx, entry in enumerate(rows):
            if len(entry) >= 4:
                cells, tooltip, color, source_index = entry[:4]
            else:
                cells, tooltip, color = entry[:3]
                source_index = None
            cells_t = tuple(str(v) for v in cells)
            num_key = None
            if cells_t:
                try:
                    num_key = float(cells_t[-1].split()[0])
                except (TypeError, ValueError):
                    num_key = None
            src_int = int(source_index) if source_index is not None else None
            parsed.append((cells_t, tooltip, color, src_int, num_key))
            if src_int is not None:
                src_map[src_int] = idx
        self._rows = parsed
        self._source_to_row = src_map
        self._extra.clear()
        self.endResetModel()

    def source_index_at(self, row):
        if 0 <= row < len(self._rows):
            return self._rows[row][3]
        return None

    def row_for_source(self, source_index):
        if source_index is None:
            return -1
        return self._source_to_row.get(int(source_index), -1)

    def _cell_data(self, row, col, role):
        key = (row, col, int(role))
        if key in self._extra:
            return self._extra[key]
        cells, tooltip, color, source_index, num_key = self._rows[row]
        ncols = len(cells)
        if role == QtCore.Qt.DisplayRole:
            from .i18n import tr
            val = cells[col]
            return val if col == 0 else tr(val)
        if role == QtCore.Qt.ToolTipRole:
            from .i18n import tr
            tip = tooltip() if callable(tooltip) else tooltip
            return tr(tip)
        if role == QtCore.Qt.UserRole + 1 and col == 0:
            return source_index
        if col == 1 and color:
            if role == QtCore.Qt.UserRole:
                return color
            resolved = self._theme.category(color) if self._theme is not None else color
            if role == QtCore.Qt.ForegroundRole:
                return _color_brush(resolved)
            if role == QtCore.Qt.DecorationRole:
                return _color_dot(resolved)
        if col == ncols - 1:
            if role == QtCore.Qt.TextAlignmentRole:
                return int(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
            if role == QtCore.Qt.UserRole + 2:
                return num_key
        return None

    def sort(self, column, order=QtCore.Qt.AscendingOrder):
        if column < 0 or column >= len(self._headers) or not self._rows:
            return
        reverse = (order == QtCore.Qt.DescendingOrder)
        self.layoutAboutToBeChanged.emit()
        if column == len(self._headers) - 1:
            def _key(entry):
                num = entry[4]
                return (0, num) if num is not None else (1, entry[0][column])
        else:
            def _key(entry):
                return entry[0][column]
        self._rows.sort(key=_key, reverse=reverse)
        self._source_to_row = {
            entry[3]: idx for idx, entry in enumerate(self._rows) if entry[3] is not None
        }
        self._extra.clear()
        self.layoutChanged.emit()


class VirtualContactsTable(_VirtualTableWidget):
    """Virtual contacts table avoiding O(N) QTableWidgetItem churn and ResizeToContents freezes."""

    def __init__(self, columns, parent=None):
        model = _ContactsTableModel(columns, parent)
        super().__init__(model, parent)
        model.setParent(self)
        hdr = self.horizontalHeader()
        hdr.setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        for i in range(1, len(columns) - 1):
            hdr.setSectionResizeMode(i, QtWidgets.QHeaderView.Interactive)
        if len(columns) > 1:
            hdr.setSectionResizeMode(len(columns) - 1, QtWidgets.QHeaderView.Fixed)
        self._apply_default_widths()

    def _apply_default_widths(self):
        widths = {1: 102, 2: 122, 3: 158, 4: 66}
        for col, w in widths.items():
            if col < self.columnCount():
                self.setColumnWidth(col, w)

    def fit_columns_once(self):
        m = self.model()
        if m is None or m.rowCount() == 0:
            self._apply_default_widths()
            return
        metrics = self.fontMetrics()
        hdr_metrics = self.horizontalHeader().fontMetrics()
        sample_n = min(48, m.rowCount())
        cols = m.columnCount()
        caps = {1: (88, 136), 2: (104, 152), 3: (110, 210), 4: (58, 92)}
        for c in range(1, cols):
            lo, hi = caps.get(c, (70, 180))
            htxt = str(m.headerData(c, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole) or "")
            best = hdr_metrics.horizontalAdvance(htxt) + 22
            if c == 1:
                best += 18
            for r in range(sample_n):
                txt = str(m.data(m.index(r, c), QtCore.Qt.DisplayRole) or "")
                w = metrics.horizontalAdvance(txt) + (34 if c == 1 else 18)
                if w > best:
                    best = w
            self.setColumnWidth(c, max(lo, min(hi, best)))

    def set_virtual_rows(self, rows, theme=None):
        was_sorting = self.isSortingEnabled()
        hdr = self.horizontalHeader()
        sort_col = hdr.sortIndicatorSection()
        sort_ord = hdr.sortIndicatorOrder()
        prev_sig = self.blockSignals(True)
        self.setUpdatesEnabled(False)
        if was_sorting:
            super().setSortingEnabled(False)
        try:
            self.model().set_rows(rows, theme=theme)
            self.setCurrentCell(-1, -1)
            if was_sorting and sort_col >= 0:
                self.model().sort(sort_col, sort_ord)
            self.fit_columns_once()
        finally:
            if was_sorting:
                super().setSortingEnabled(True)
                if sort_col < 0:
                    hdr.setSortIndicator(-1, sort_ord)
                else:
                    hdr.setSortIndicator(sort_col, sort_ord)
            self.setUpdatesEnabled(True)
            self.blockSignals(prev_sig)

    def source_index_at(self, row):
        return self.model().source_index_at(row)

    def row_for_source(self, source_index):
        return self.model().row_for_source(source_index)


class _SortableItem(QtWidgets.QTableWidgetItem):
    """Table cell supporting exact numeric sort keys via UserRole + 2."""

    def __lt__(self, other):
        left = self.data(QtCore.Qt.UserRole + 2)
        right = other.data(QtCore.Qt.UserRole + 2)
        if left is not None and right is not None:
            try:
                return float(left) < float(right)
            except (TypeError, ValueError):
                pass
        return super().__lt__(other)


def _fill(table, rows, theme=None):
    if hasattr(table, "set_virtual_rows"):
        table.set_virtual_rows(rows, theme=theme)
        return
    table.blockSignals(True)
    table.setUpdatesEnabled(False)
    was_sorting = table.isSortingEnabled()
    sort_col = table.horizontalHeader().sortIndicatorSection()
    sort_ord = table.horizontalHeader().sortIndicatorOrder()
    if was_sorting:
        table.setSortingEnabled(False)
    try:
        table.clearContents()
        table.setRowCount(len(rows))
        table.setCurrentCell(-1, -1)
        for i, entry in enumerate(rows):
            if len(entry) >= 4:
                cells, tooltip, color, source_index = entry[:4]
            else:
                cells, tooltip, color = entry[:3]
                source_index = None
            tip_str = tooltip() if callable(tooltip) else tooltip
            for j, value in enumerate(cells):
                item = _SortableItem(str(value))
                item.setToolTip(tip_str)
                if j == 0 and source_index is not None:
                    item.setData(QtCore.Qt.UserRole + 1, int(source_index))
                if j == 1 and color:
                    item.setData(QtCore.Qt.UserRole, color)
                    resolved = theme.category(color) if theme is not None else color
                    item.setForeground(QtGui.QColor(resolved))
                    item.setIcon(_color_dot(resolved))
                if j == len(cells) - 1:
                    item.setTextAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
                    try:
                        item.setData(QtCore.Qt.UserRole + 2, float(str(value).split()[0]))
                    except (TypeError, ValueError):
                        pass
                table.setItem(i, j, item)
    finally:
        if was_sorting:
            if sort_col >= 0:
                table.setSortingEnabled(True)
                table.sortItems(sort_col, sort_ord)
            else:
                table.horizontalHeader().setSortIndicator(-1, sort_ord)
                table.setSortingEnabled(True)
                if table.horizontalHeader().sortIndicatorSection() != -1:
                    table.horizontalHeader().setSortIndicator(-1, sort_ord)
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


_LABEL_PREFIXES = ("蛋白链 · ", "配体 · ", "命名选区 · ", "整个对象 · ", "整条链 · ")


def _strip_role_prefix(text):
    for prefix in _LABEL_PREFIXES:
        if text.startswith(prefix):
            return text[len(prefix):]
    return text


class _ElidedBannerButton(QtWidgets.QPushButton):
    """Clickable status/warning pill that cleanly elides on narrow docks instead of clipping."""

    def __init__(self, text="", parent=None):
        super().__init__(text, parent)
        self._full_text = str(text)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.setMinimumWidth(0)

    def setText(self, text):
        self._full_text = str(text)
        self._fit_text()

    def fullText(self):
        return self._full_text

    def _fit_text(self):
        if not self._full_text:
            super().setText("")
            return
        avail = self.width() - 18 if self.isVisible() and self.width() > 40 else 1000
        elided = self.fontMetrics().elidedText(self._full_text, QtCore.Qt.ElideMiddle, max(40, avail))
        super().setText(elided)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit_text()

    def showEvent(self, event):
        super().showEvent(event)
        self._fit_text()


class _ResultCaption(QtWidgets.QLabel):
    """Keep the saved result identifiable, including arbitrary PyMOL expressions."""

    def __init__(self):
        super().__init__()
        self.parts = []
        self.setTextFormat(QtCore.Qt.RichText)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.setMinimumHeight(28)

    def show_result(self, result, theme):
        a, b = (result.get("requested_selection_" + side, result["selection_" + side]) for side in ("a", "b"))
        parsed = [_MODEL_CHAIN.fullmatch(expr) for expr in (a, b)]
        self.parts = []
        labels = result.get("target_labels")
        if labels:
            a, b = (_strip_role_prefix(str(item)) for item in labels)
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
        from .i18n import tr
        metrics = self.fontMetrics()
        words = [tr(word) for word, _ in self.parts]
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
            if role == "text":
                style = ";font-size:13.5px;font-weight:600"
            elif role in ("side_a", "side_b"):
                style = ";font-weight:600"
            else:
                style = ""
            color = self.colors[role]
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
        from .i18n import is_default_language, tr
        if isinstance(text, str):
            self.setProperty("_ii_src_text", text)
            self.setProperty("_ii_src_tip", text)
            rendered = text if is_default_language() else tr(text)
            self.setProperty("_ii_last_text", rendered)
            self.setProperty("_ii_last_tip", rendered)
        else:
            rendered = text
        super().setText(rendered)
        self.setToolTip(rendered)
        self.setAccessibleDescription(rendered)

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
        angle = "未测" if row["angle"] is None else "{:.1f}°".format(row["angle"])
        side = row["donor_side"] or "未定"
        return "D···A " + distance, "供体 {} · D–H···A {}".format(side, angle)
    if kind == "salt_bridge":
        return "中心 " + distance, "异号电荷基团"
    if kind == "halogen_bond":
        angle = "未测" if row.get("angle") is None else "{:.1f}°".format(row["angle"])
        side = row.get("donor_side") or "未定"
        return "X···Y " + distance, "卤素 {} · C–X···Y {}".format(side, angle)
    if kind == "metal_coordination":
        metal = str(geometry.get("metal_element") or "金属")
        lig = str(geometry.get("ligand_element") or "配体")
        return "配位 " + distance, "{} – {} 配位键".format(metal, lig)
    return trf("最近 ") + distance, trf("{} 对疏水原子", len(row.get("atom_pairs") or ()))
