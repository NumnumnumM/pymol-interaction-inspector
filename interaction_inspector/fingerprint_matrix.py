"""A typed contact matrix with one explicit source-system row per residue.

The projection changes presentation only. Every selectable cell keeps its
original residue, system and interaction type so evidence can be retrieved
without inferring biological equivalence from colors or empty marks.
"""
from .i18n import tr
from .dialog_kit import apply_table_header_style
from .i18n import tr
from .qt_compat import QtCore, QtGui, QtWidgets

from .fingerprint import KINDS, TYPE_NAMES
from .residue_mapping import residue_label
from .theme import _legible, _mix
from .ui_widgets import _VirtualTableModel, _VirtualTableWidget


COLORS = dict(zip(KINDS, ('#45c6d4', '#efa945', '#bf86d3', '#729de0', '#d77e99', '#4ab3a9', '#e56b4e', '#86bd42')))
DISTANCE_LABELS = {
    'donor_acceptor': '供受体间距', 'closest_atom_pair': '最近原子间距',
    'charge_centers': '电荷中心间距', 'ring_centroids': '芳环中心间距',
    'cation_center_ring_centroid': '阳离子–芳环中心间距',
    'endpoint_A_endpoint_B': '两端原子间距',
    'halogen_acceptor': '卤素–受体间距',
    'metal_donor': '金属–配位原子间距',
}


def _identity_tooltip(key):
    if not key:
        return '无明确对应'
    return '{}\n对象：{} · 片段：{} · 链：{}'.format(
        residue_label(key), key[0], key[1] or '—', key[2] or '空链')


class _KeyboardFocusTracker(QtCore.QObject):
    """Keep keyboard navigation visible without native dotted mouse focus."""
    def __init__(self, table):
        super().__init__(table)
        self.table, self.keyboard = table, False
        table.installEventFilter(self)
        table.viewport().installEventFilter(self)

    def eventFilter(self, watched, event):
        kind = event.type()
        previous = self.keyboard
        if kind == QtCore.QEvent.KeyPress:
            self.keyboard = True
        elif kind == QtCore.QEvent.MouseButtonPress:
            self.keyboard = False
        elif kind == QtCore.QEvent.FocusIn:
            self.keyboard = event.reason() in (QtCore.Qt.TabFocusReason,
                QtCore.Qt.BacktabFocusReason, QtCore.Qt.ShortcutFocusReason)
        if previous != self.keyboard:
            self.table.viewport().update()
        return False


class QuietFocusDelegate(QtWidgets.QStyledItemDelegate):
    """A standard table delegate with the plugin's keyboard-only focus line."""
    def __init__(self, table, theme_getter):
        super().__init__(table)
        self.table, self.theme_getter = table, theme_getter
        self.tracker = _KeyboardFocusTracker(table)

    def paint(self, painter, option, index):
        clean = QtWidgets.QStyleOptionViewItem(option)
        clean.state &= ~QtWidgets.QStyle.State_HasFocus
        super().paint(painter, clean, index)
        if self.tracker.keyboard and option.state & QtWidgets.QStyle.State_HasFocus:
            painter.save()
            painter.setPen(QtGui.QPen(QtGui.QColor(self.theme_getter().values['focus']), 1))
            painter.setBrush(QtCore.Qt.NoBrush)
            painter.drawRect(QtCore.QRectF(option.rect).adjusted(.5, .5, -.5, -.5))
            painter.restore()


class _TypeHeader(QtWidgets.QHeaderView):
    """A quiet header with an explicit color key for each contact type."""
    def __init__(self, table):
        super().__init__(QtCore.Qt.Horizontal, table)
        self.table = table

    def paintSection(self, painter, rect, logical_index):
        painter.save()
        super().paintSection(painter, rect, logical_index)
        painter.restore()
        if logical_index < 2 or logical_index >= len(KINDS) + 2:
            return
        painter.save()
        color = self.table.kind_colors.get(KINDS[logical_index - 2])
        if color:
            painter.setRenderHint(QtGui.QPainter.Antialiasing)
            painter.setPen(QtCore.Qt.NoPen)
            painter.setBrush(QtGui.QColor(color))
            painter.drawRoundedRect(QtCore.QRectF(rect.center().x() - 12,
                                                 rect.bottom() - 4, 24, 2.6), 1.3, 1.3)
        painter.restore()


class _TypeDelegate(QtWidgets.QStyledItemDelegate):
    """Solid and outlined marks may coexist; NA is a single spanning cell."""
    def __init__(self, table):
        super().__init__(table)
        self.table = table

    def paint(self, painter, option, index):
        data = index.data(QtCore.Qt.UserRole)
        if not isinstance(data, dict) or 'cell' not in data:
            return super().paint(painter, option, index)
        values = self.table.theme.values
        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        background = values['selected'] if selected else (
            self.table.group_background if data['group'] % 2 else values['base'])
        painter.save()
        painter.fillRect(option.rect, QtGui.QColor(background))
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        rect = QtCore.QRectF(option.rect).adjusted(9, 3, -9, -3)
        color = values['select_ink'] if selected else values['text']
        painter.setPen(QtGui.QColor(color))
        if index.column() < 2:
            painter.setFont(option.font)
            alignment = QtCore.Qt.AlignVCenter | QtCore.Qt.AlignLeft
            if index.column() == 0:
                font = QtGui.QFont(option.font)
                font.setBold(True)
                painter.setFont(font)
                # A residue spans its source-system rows. Keep its name in
                # the visible portion when the first row scrolls offscreen.
                visible = rect.intersected(QtCore.QRectF(self.table.viewport().rect()))
                painter.drawText(visible, alignment, tr(index.data(QtCore.Qt.DisplayRole) or ''))
            else:
                if self.table._compact_system_labels:
                    font = QtGui.QFont(option.font)
                    font.setPixelSize(12)
                    painter.setFont(font)
                    painter.setPen(QtGui.QColor(values['muted'] if not selected else values['select_ink']))
                    alignment = QtCore.Qt.AlignCenter
                painter.drawText(rect, alignment, painter.fontMetrics().elidedText(
                    tr(index.data(QtCore.Qt.DisplayRole) or ''), QtCore.Qt.ElideRight, max(1, int(rect.width()))))
        elif data['cell']['state'] == 'unavailable':
            painter.setPen(QtGui.QColor(values['muted']))
            painter.drawText(rect, QtCore.Qt.AlignCenter, tr('NA · 不可比较'))
        else:
            features = [f for f in data['cell']['features'] if f['type'] == data['kind']]
            statuses = [status for status in ('matched', 'candidate')
                        if any(f['status'] == status for f in features)]
            if not statuses:
                font = QtGui.QFont(option.font)
                font.setPixelSize(12)
                painter.setFont(font)
                painter.setPen(QtGui.QColor(values['muted']))
                painter.drawText(rect, QtCore.Qt.AlignCenter, '—')
            else:
                mark_color = QtGui.QColor(self.table.kind_colors[data['kind']])
                painter.setPen(QtGui.QPen(mark_color, 1.6))
                width = min(24., (rect.width() - 6 * (len(statuses) - 1)) / len(statuses))
                total = width * len(statuses) + 6 * (len(statuses) - 1)
                left = rect.center().x() - total / 2
                for pos, status in enumerate(statuses):
                    box = QtCore.QRectF(left + pos * (width + 6), rect.center().y() - 4.5, width, 9)
                    painter.setBrush(QtGui.QBrush(mark_color) if status == 'matched' else QtCore.Qt.NoBrush)
                    painter.drawRoundedRect(box, 4.5, 4.5)
        if data['group_end'] or index.column() == 0:
            separator = QtGui.QColor(values['border'])
            separator.setAlpha(80)
            painter.setPen(QtGui.QPen(separator, 1))
            painter.drawLine(option.rect.bottomLeft(), option.rect.bottomRight())
        if self.table._focus_tracker.keyboard and option.state & QtWidgets.QStyle.State_HasFocus:
            painter.setPen(QtGui.QPen(QtGui.QColor(values['focus']), 1))
            painter.setBrush(QtCore.Qt.NoBrush)
            painter.drawRect(QtCore.QRectF(option.rect).adjusted(.5, .5, -.5, -.5))
        painter.restore()


class _TypedFingerprintModel(_VirtualTableModel):
    """Virtual model for TypedFingerprintTable with lazy delegate metadata and tooltips."""

    def __init__(self, headers, parent=None):
        super().__init__(headers, parent)
        self._matrix = None
        self._row_sources = []
        self._row_common = []
        self._compact_system_labels = False
        self._kind_colors = {}

    def _row_count(self):
        return len(self._row_sources)

    def clear_matrix(self):
        if self._matrix is None and not self._row_sources and not self._extra:
            return
        self.beginResetModel()
        self._matrix = None
        self._row_sources = []
        self._row_common = []
        self._extra.clear()
        self.endResetModel()

    def set_matrix(self, matrix, shown_rows):
        self.beginResetModel()
        self._matrix = matrix
        self._row_sources = []
        self._row_common = []
        self._extra.clear()
        count = len(matrix['columns'])
        for group, source_row in enumerate(shown_rows):
            site = matrix['rows'][source_row]
            key = site['reference_residue']
            site_label = '{} {}'.format(key[4], key[3])
            for system_index, (column, cell) in enumerate(zip(matrix['columns'], site['cells'])):
                self._row_sources.append((source_row, system_index))
                self._row_common.append((
                    group,
                    dict(cell=cell, source_row=source_row, column_index=system_index,
                         group=group, group_end=system_index == count - 1),
                    site_label,
                    key,
                    column,
                    cell,
                ))
        self.endResetModel()

    def set_compact_system_labels(self, compact):
        self._compact_system_labels = bool(compact)
        rows = len(self._row_sources)
        if rows > 0:
            self.dataChanged.emit(self.index(0, 1), self.index(rows - 1, 1))

    def set_kind_colors(self, kind_colors):
        self._kind_colors = dict(kind_colors)
        if self._headers:
            self.headerDataChanged.emit(QtCore.Qt.Horizontal, 2, len(self._headers) - 1)

    def headerData(self, section, orientation, role=QtCore.Qt.DisplayRole):
        if orientation == QtCore.Qt.Horizontal and 2 <= section < 2 + len(KINDS):
            kind = KINDS[section - 2]
            if role == QtCore.Qt.ForegroundRole and kind in self._kind_colors:
                return QtGui.QBrush(QtGui.QColor(self._kind_colors[kind]))
            if role == QtCore.Qt.ToolTipRole:
                return tr(TYPE_NAMES[kind] + '\n实色：符合判据；空心：候选')
        return super().headerData(section, orientation, role)

    def _cell_data(self, row, col, role):
        key_extra = (row, col, int(role))
        if key_extra in self._extra:
            return self._extra[key_extra]
        _group, common, site_label, key, column, cell = self._row_common[row]
        unavailable = cell['state'] == 'unavailable'
        kind = None if (col < 2 or unavailable) else KINDS[col - 2]
        if role == QtCore.Qt.UserRole:
            out = dict(common)
            out['kind'] = kind
            return out
        if role == QtCore.Qt.DisplayRole:
            if col == 0:
                return site_label
            if col == 1:
                lbl = '体系 {}'.format(common['column_index'] + 1) if self._compact_system_labels else column['label']
                return tr(lbl)
            if unavailable:
                return tr('NA · 不可比较')
            parts = [f for f in cell['features'] if f['type'] == kind]
            txt = ' / '.join('候选' if f['status'] == 'candidate' else '符合判据' for f in parts) or '—'
            return tr(txt)
        if role == QtCore.Qt.ToolTipRole:
            if col == 0:
                return tr(_identity_tooltip(key))
            source_tooltip = column['label'] + '\n' + _identity_tooltip(cell['target_residue'])
            if col == 1:
                return tr(source_tooltip)
            if unavailable:
                return tr(source_tooltip + '\nNA：' + cell['reason'])
            parts = [f for f in cell['features'] if f['type'] == kind]
            evidence = [
                '{} · {} 条 · {:.2f} Å\n{}'.format(
                    '候选' if f['status'] == 'candidate' else '符合判据',
                    f['count'],
                    f['nearest_distance'],
                    DISTANCE_LABELS.get(f['distance_definition'], f['distance_definition']),
                )
                for f in parts
            ]
            explanation = TYPE_NAMES[kind] + '\n' + ('\n'.join(evidence) or '可比较，该类型无接触。')
            return tr(source_tooltip + '\n' + explanation)
        return None


class TypedFingerprintTable(_VirtualTableWidget):
    """Six type columns, grouped receptor sites, and explicit system labels.

    ``source_at`` returns ``(matrix_row, system_column, kind)``. Label columns
    and unavailable spanning cells return ``None`` for kind, allowing callers
    to show all observed evidence for that source. An empty comparable type
    cell still returns its kind; it must not display unrelated evidence.
    """
    def __init__(self, theme, parent=None):
        headers = ['受体残基', '体系'] + [TYPE_NAMES[k] for k in KINDS]
        model = _TypedFingerprintModel(headers)
        super().__init__(model, parent)
        model.setParent(self)
        self.setObjectName('iiTypedFingerprint')
        self.theme = theme
        self.kind_colors = {}
        self._compact_system_labels = False
        self._matrix = None
        self._row_sources = []
        self._focus_tracker = _KeyboardFocusTracker(self)
        self.setHorizontalHeader(_TypeHeader(self))
        self.setWordWrap(False)
        self.setShowGrid(False)
        self.setAlternatingRowColors(False)
        self.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectItems)
        self.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.verticalHeader().hide()
        self.verticalHeader().setMinimumSectionSize(30)
        self.verticalHeader().setDefaultSectionSize(34)
        header = self.horizontalHeader()
        header.setMinimumHeight(36)
        header.setStretchLastSection(False)
        apply_table_header_style(self, theme, row_height=34, background_key='raised', hide_vertical=True, no_frame=False)
        self.verticalHeader().setMinimumSectionSize(30)
        header.setSectionResizeMode(0, QtWidgets.QHeaderView.Interactive)
        header.setSectionResizeMode(1, QtWidgets.QHeaderView.Interactive)
        for column in range(2, 2 + len(KINDS)):
            header.setSectionResizeMode(column, QtWidgets.QHeaderView.Stretch)
        self.delegate = _TypeDelegate(self)
        self.setItemDelegate(self.delegate)
        self.set_theme(theme)
        self.fit_columns()

    def fit_columns(self):
        header = self.horizontalHeader()
        header.setMinimumSectionSize(72)
        fm = header.fontMetrics()
        col0_w = max(126, fm.horizontalAdvance(tr('受体残基')) + 24)
        self.setColumnWidth(0, col0_w)
        col1_base = 96 if self._compact_system_labels else 190
        self.setColumnWidth(1, col1_base if self._compact_system_labels else max(col1_base, fm.horizontalAdvance(tr('体系')) + 24))
        type_widths = [max(72, fm.horizontalAdvance(tr(TYPE_NAMES[k])) + 20) for k in KINDS]
        needs_custom = any(w > 72 for w in type_widths)
        for offset, w in enumerate(type_widths):
            col = 2 + offset
            if needs_custom:
                header.setSectionResizeMode(col, QtWidgets.QHeaderView.Interactive)
                self.setColumnWidth(col, w)
            else:
                header.setSectionResizeMode(col, QtWidgets.QHeaderView.Stretch)

    def set_theme(self, theme):
        self.theme = theme
        self.group_background = _mix(theme.values['base'], theme.values['text'], .025)
        grounds = tuple(theme.values[key] for key in ('base', 'surface', 'raised', 'selected'))
        self.kind_colors = {kind: _legible(color, grounds) for kind, color in COLORS.items()}
        self.model().set_kind_colors(self.kind_colors)
        apply_table_header_style(self, theme, row_height=34, background_key='raised', hide_vertical=True, no_frame=False)
        self.verticalHeader().setMinimumSectionSize(30)
        self.fit_columns()
        self.viewport().update()
        self.horizontalHeader().viewport().update()

    def set_compact_system_labels(self, compact=True):
        """Use stable source ordinals in dense views; keep full tooltips."""
        self._compact_system_labels = bool(compact)
        self.fit_columns()
        self.model().set_compact_system_labels(compact)
        self.viewport().update()

    def clear_matrix(self):
        self._matrix = None
        self._row_sources = []
        self.clearSpans()
        self.model().clear_matrix()

    def set_matrix(self, matrix, shown_rows):
        blocker = QtCore.QSignalBlocker(self)
        self.clearSpans()
        self._matrix = matrix
        self.model().set_matrix(matrix, shown_rows)
        self._row_sources = list(self.model()._row_sources)
        count = len(matrix['columns'])
        for group, source_row in enumerate(shown_rows):
            site = matrix['rows'][source_row]
            first = group * count
            for system_index, cell in enumerate(site['cells']):
                if cell['state'] == 'unavailable':
                    self.setSpan(first + system_index, 2, 1, len(KINDS))
            if count > 1:
                self.setSpan(first, 0, count, 1)
        del blocker
        self.viewport().update()

    def source_at(self, row, column):
        if self._matrix is None or not (0 <= row < len(self._row_sources)
                                       and 0 <= column < self.columnCount()):
            return None
        source_row, system_index = self._row_sources[row]
        cell = self._matrix['rows'][source_row]['cells'][system_index]
        kind = KINDS[column - 2] if column >= 2 and cell['state'] != 'unavailable' else None
        return source_row, system_index, kind
