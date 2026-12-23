"""Compact source evidence with its measurement kept beside the selection."""
from math import isfinite

from .qt_compat import QtCore, QtGui, QtWidgets

from .comparison import DISTANCE_DEFINITIONS
from .controls import TargetComboBox
from .comparison_widgets import _table
from .fingerprint import TYPE_NAMES
from .fingerprint_matrix import COLORS, DISTANCE_LABELS
from .theme import PANEL_STYLE, _legible


def _label(name, text=''):
    label = QtWidgets.QLabel(text)
    label.setObjectName(name)
    label.setTextFormat(QtCore.Qt.PlainText)
    label.setWordWrap(True)
    label.setMinimumWidth(0)
    return label


class _EvidenceFocus(QtCore.QObject):
    """Track this table's input method without changing application focus."""
    def __init__(self, table):
        super().__init__(table)
        self.table = table
        self.keyboard_mode = False
        table.installEventFilter(self)
        table.viewport().installEventFilter(self)

    def eventFilter(self, obj, event):
        mode = self.keyboard_mode
        if event.type() == QtCore.QEvent.MouseButtonPress:
            self.keyboard_mode = False
        elif event.type() == QtCore.QEvent.KeyPress:
            if event.key() not in (QtCore.Qt.Key_Control, QtCore.Qt.Key_Shift,
                                    QtCore.Qt.Key_Alt, QtCore.Qt.Key_Meta):
                self.keyboard_mode = True
        elif event.type() == QtCore.QEvent.FocusIn:
            if event.reason() in (QtCore.Qt.TabFocusReason, QtCore.Qt.BacktabFocusReason,
                                   QtCore.Qt.ShortcutFocusReason):
                self.keyboard_mode = True
            elif event.reason() == QtCore.Qt.MouseFocusReason:
                self.keyboard_mode = False
        if mode != self.keyboard_mode:
            self.table.viewport().update()
        return False


class _EvidenceDelegate(QtWidgets.QStyledItemDelegate):
    def __init__(self, pane):
        super().__init__(pane.table)
        self.pane = pane

    def focus_visible(self, option):
        return bool(self.pane.focus_tracker.keyboard_mode and
                    option.state & QtWidgets.QStyle.State_HasFocus)

    def paint(self, painter, option, index):
        draw = QtWidgets.QStyleOptionViewItem(option)
        show_focus = self.focus_visible(option)
        draw.state &= ~QtWidgets.QStyle.State_HasFocus
        if index.column() == 1:
            draw.displayAlignment = QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter
        super().paint(painter, draw, index)
        if show_focus:
            painter.save()
            painter.setPen(QtGui.QPen(QtGui.QColor(self.pane.theme.values['focus']), 1))
            painter.setBrush(QtCore.Qt.NoBrush)
            painter.drawRect(QtCore.QRectF(option.rect).adjusted(.5, .5, -.5, -.5))
            painter.restore()


class ComparisonEvidencePane(QtWidgets.QWidget):
    """Presentation only; source rows continue to be owned by the controller.

    Call ``set_context`` after clearing the old table and before populating it.
    The first item's UserRole is the original interaction index, not its visible
    row number. No structure queries, analyses or source mutations occur here.
    """
    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.setObjectName('iiComparisonEvidence')
        self.theme = theme
        self._atoms, self._interactions = {}, ()
        self._selected_kind = None
        layout = QtWidgets.QVBoxLayout(self)
        layout.setSizeConstraint(QtWidgets.QLayout.SetMinimumSize)
        layout.setContentsMargins(12, 3, 0, 0)
        layout.setSpacing(8)
        self.heading = _label('iiEvidenceHeading', '接触详情')
        layout.addWidget(self.heading)
        self.system = TargetComboBox()
        self.system.setMinimumWidth(0)
        self.system.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.system.setToolTip('切换查看该条明细两侧的原始接触。')
        self.system.hide()
        layout.addWidget(self.system)
        self.caption = _label('iiEvidenceCaption')
        layout.addWidget(self.caption)
        self.metric_row = QtWidgets.QWidget()
        metric_layout = QtWidgets.QHBoxLayout(self.metric_row)
        metric_layout.setContentsMargins(0, 0, 0, 0)
        metric_layout.setSpacing(12)
        self.metric = _label('iiEvidenceMetric', '—')
        self.metric.setWordWrap(False)
        metric_layout.addWidget(self.metric)
        self.kind_label = _label('iiEvidenceKind')
        self.kind_label.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.kind_label.hide()
        metric_layout.addWidget(self.kind_label, 1)
        layout.addWidget(self.metric_row)
        self.measure = _label('iiEvidenceMeasure')
        layout.addWidget(self.measure)
        self.pair_label = _label('iiEvidencePair')
        self.pair_label.hide()
        layout.addWidget(self.pair_label)
        self.table = _table(['原始接触', '距离 / Å'])
        self.table.setObjectName('iiComparisonEvidenceTable')
        self.table.setWordWrap(True)
        self.table.setMinimumSize(0, 85)
        self.table.setMaximumHeight(210)
        self.table.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
        self.table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(1, QtWidgets.QHeaderView.Fixed)
        self.table.horizontalHeader().setStretchLastSection(False)
        self.table.setColumnWidth(1, 80)
        self.table.verticalHeader().setDefaultSectionSize(48)
        self.table.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.table.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.focus_tracker = _EvidenceFocus(self.table)
        self.delegate = _EvidenceDelegate(self)
        self.table.setItemDelegate(self.delegate)
        self.table.itemSelectionChanged.connect(self.sync_selection)
        self.table.model().rowsInserted.connect(self._fit_table)
        self.table.model().rowsRemoved.connect(self._rows_removed)
        self.table.verticalHeader().sectionResized.connect(self._fit_table)
        layout.addWidget(self.table)
        self.locate = QtWidgets.QPushButton('在三维中定位')
        self.locate.setObjectName('iiComparisonLocate')
        self.locate.setEnabled(False)
        layout.addWidget(self.locate, 0, QtCore.Qt.AlignLeft)
        layout.addStretch(1)
        self.set_theme(theme)
        self._fit_table()

    def set_theme(self, theme):
        self.theme = theme
        values = theme.values
        self.setPalette(theme.palette(self.palette()))
        self.setAutoFillBackground(True)
        self.setStyleSheet(PANEL_STYLE.substitute(values) + '''
QWidget#iiComparisonEvidence {background:%(base)s; border:0;}
QLabel#iiEvidenceHeading {font-size:13px; font-weight:600; color:%(text)s;}
QLabel#iiEvidenceCaption, QLabel#iiEvidenceMeasure {font-size:12px; color:%(muted)s;}
QLabel#iiEvidenceKind {font-size:12px; font-weight:600;}
QLabel#iiEvidenceMetric {font-size:18px; font-weight:600; color:%(text)s;}
QLabel#iiEvidencePair {font-size:13px; color:%(text)s;}
QTableWidget#iiComparisonEvidenceTable {font-size:13px; background:%(surface)s; border:1px solid %(border)s; border-radius:6px;}
QTableWidget#iiComparisonEvidenceTable::item {padding:4px 6px; border:0;}
QPushButton#iiComparisonLocate {font-size:13px; font-weight:500; min-height:28px; max-height:28px; padding:0 12px; background:%(raised)s;
    color:%(text)s; border:1px solid %(border)s; border-radius:6px;}
QPushButton#iiComparisonLocate:hover {background:%(hover)s; border-color:%(accent)s;}
QPushButton#iiComparisonLocate:disabled {color:%(disabled_ink)s; background:%(base)s;}
''' % values)
        self.table.setPalette(theme.palette(self.table.palette()))
        self.table.viewport().setPalette(theme.palette(self.table.viewport().palette()))
        self.table.viewport().setAutoFillBackground(True)
        header = self.table.horizontalHeader()
        palette = theme.palette(header.palette())
        for role in (QtGui.QPalette.Window, QtGui.QPalette.Base):
            palette.setColor(role, QtGui.QColor(values['raised']))
        header.setPalette(palette)
        header.viewport().setPalette(palette)
        header.viewport().setAutoFillBackground(True)
        self._color_kind()
        self.table.viewport().update()

    def set_context(self, record, interactions):
        self._atoms = {a['id']: a for a in record.get('chemical_structure', {}).get('atoms', ())}
        self._interactions = interactions
        self._clear_summary()

    def clear_context(self):
        self._atoms, self._interactions = {}, ()
        self._clear_summary()

    def _clear_summary(self):
        self._selected_kind = None
        self.metric.setText('—')
        self.metric.setToolTip('选择一条原始接触查看测量值。')
        self.measure.clear()
        self.kind_label.clear()
        self.kind_label.hide()
        self.pair_label.clear()
        self.pair_label.hide()
        self.locate.setEnabled(False)

    def _rows_removed(self, *_):
        if not self.table.rowCount():
            self._clear_summary()
        self._fit_table()

    def _fit_table(self, *_):
        count = self.table.rowCount()
        self.table.setVisible(bool(count))
        height = self.table.horizontalHeader().height() + 2
        for row in range(count):
            height += self.table.rowHeight(row)
            if height >= 210:
                break
        height = max(85, min(210, height))
        if self.table.maximumHeight() != height:
            self.table.setMaximumHeight(height)

    def _side_residues(self, evidence, side):
        atoms = [self._atoms[i] for i in evidence.get(side + '_ids', ()) if i in self._atoms]
        keys = sorted({(str(a.get('resn', '')), str(a.get('resi', '')), str(a.get('chain', '')))
                       for a in atoms})
        if keys:
            return ' / '.join('{} {} · {}链'.format(name, number, chain or '空')
                              for name, number, chain in keys)
        return str(evidence.get(side + '_residue') or '未标记残基')

    def contact_label(self, evidence):
        """Short atom labels for the list; the selected residues stay above it."""
        ends = []
        for side in ('a', 'b'):
            names = sorted({str(self._atoms[i].get('name') or '?')
                            for i in evidence.get(side + '_ids', ()) if i in self._atoms})
            ends.append(', '.join(names[:4]) + ('…' if len(names) > 4 else '') if names else
                        str(evidence.get(side + '_residue') or '未标记原子'))
        kind = TYPE_NAMES.get(evidence.get('type'), str(evidence.get('type', '')))
        status = '候选' if evidence.get('status') == 'candidate' else '符合判据'
        return '{} ↔ {}\n{} · {}'.format(ends[0], ends[1], kind, status)

    def _color_kind(self):
        color = COLORS.get(self._selected_kind, self.theme.values['muted'])
        color = _legible(color, (self.theme.values['base'],))
        self.kind_label.setStyleSheet('color:{};'.format(color))

    def sync_selection(self):
        item = self.table.item(self.table.currentRow(), 0)
        index = item.data(QtCore.Qt.UserRole) if item is not None else None
        if type(index) is not int or not 0 <= index < len(self._interactions):
            self._clear_summary()
            return
        evidence = self._interactions[index]
        self._selected_kind = kind = evidence.get('type')
        value = evidence.get('distance')
        valid_value = isinstance(value, (int, float)) and not isinstance(value, bool) and isfinite(value)
        self.metric.setText('{:.2f} Å'.format(value) if valid_value else '—')
        definition = DISTANCE_LABELS.get(DISTANCE_DEFINITIONS.get(kind), '')
        self.measure.setText(definition)
        self.metric.setToolTip('原始记录 {} · {}'.format(index + 1, definition))
        self.kind_label.setText('{} · {}'.format(TYPE_NAMES.get(kind, str(kind or '')),
            '候选' if evidence.get('status') == 'candidate' else '符合判据'))
        self.kind_label.show()
        self._color_kind()
        self.pair_label.setText(self._side_residues(evidence, 'a') + '\n↔ ' + self._side_residues(evidence, 'b'))
        self.pair_label.show()
        self.pair_label.setToolTip('原始记录 {}\n{}'.format(index + 1, self.pair_label.text()))
        self.table.resizeRowsToContents()
        for row in range(self.table.rowCount()):
            if self.table.rowHeight(row) < 48:
                self.table.setRowHeight(row, 48)
        self._fit_table()
