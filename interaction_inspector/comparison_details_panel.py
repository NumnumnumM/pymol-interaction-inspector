"""A paired detail view of the same data shown by the contact matrix."""
from .qt_compat import QtCore, QtGui, QtWidgets

from .controls import TargetComboBox
from .fingerprint import TYPE_NAMES
from .fingerprint_matrix import COLORS, DISTANCE_LABELS, QuietFocusDelegate
from .residue_mapping import residue_label
from .theme import PANEL_STYLE, _legible
from .ui_widgets import _VirtualTableModel, _VirtualTableWidget, _color_brush


CHANGES = {'shared': '共同', 'lost': '仅体系 1', 'new': '仅体系 2',
           'unavailable': '需核查 · NA'}
_CHANGE_ROLE = QtCore.Qt.UserRole + 1
_TYPE_ROLE = QtCore.Qt.UserRole + 2


class _DetailBadgeDelegate(QuietFocusDelegate):
    """Paint crisp change-status pills (col 0) and semantic type dots (col 3)."""

    def paint(self, painter, option, index):
        col = index.column()
        theme = self.theme_getter()
        if col not in (0, 3) or theme is None:
            super().paint(painter, option, index)
            return
        v = theme.values
        opt = QtWidgets.QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = opt.text
        opt.text = ''
        opt.state &= ~QtWidgets.QStyle.State_HasFocus
        style = opt.widget.style() if opt.widget is not None else QtWidgets.QApplication.style()
        style.drawControl(QtWidgets.QStyle.CE_ItemViewItem, opt, painter, opt.widget)

        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        rect = option.rect.adjusted(6, 4, -6, -4)
        if col == 0:
            change = index.data(_CHANGE_ROLE)
            if change == 'shared':
                fg, bg, bd = v['ok'], v['base'], v['ok']
            elif change == 'lost':
                fg, bg, bd = v['side_a'], v['side_a_bg'], v['side_a_border']
            elif change == 'new':
                fg, bg, bd = v['side_b'], v['side_b_bg'], v['side_b_border']
            else:
                fg, bg, bd = v['warn'], v['warn_bg'], v['warn_border']
            pill_h = min(22, rect.height())
            pill = QtCore.QRectF(rect.left(), rect.center().y() - pill_h / 2.0,
                                 max(48.0, min(rect.width(), 84.0)), pill_h)
            bg_c = QtGui.QColor(bg)
            if change == 'shared':
                bg_c = QtGui.QColor(v['ok']); bg_c.setAlpha(34 if theme.dark else 24)
            bd_c = QtGui.QColor(bd)
            if change == 'shared':
                bd_c.setAlpha(120 if theme.dark else 95)
            painter.setPen(QtGui.QPen(bd_c, 1.0))
            painter.setBrush(bg_c)
            painter.drawRoundedRect(pill, 5.0, 5.0)
            font = QtGui.QFont(option.font)
            font.setWeight(QtGui.QFont.DemiBold)
            font.setPixelSize(11)
            painter.setFont(font)
            painter.setPen(QtGui.QColor(v['select_ink'] if selected else fg))
            from .i18n import tr
            painter.drawText(pill, QtCore.Qt.AlignCenter, tr(text))
        elif col == 3:
            from .i18n import tr
            kind = index.data(_TYPE_ROLE)
            lines = text.split('\n', 1)
            dot_hex = COLORS.get(kind)
            inner = option.rect.adjusted(8, 0, -6, 0)
            left_x = inner.left()
            cy = inner.center().y()
            if dot_hex:
                dot_c = QtGui.QColor(_legible(dot_hex, (v['base'], v['surface'], v['selected'])))
                painter.setPen(QtCore.Qt.NoPen)
                painter.setBrush(dot_c)
                painter.drawEllipse(QtCore.QPointF(left_x + 4.0, cy), 3.8, 3.8)
                left_x += 13
            font_top = QtGui.QFont(option.font)
            font_top.setWeight(QtGui.QFont.DemiBold)
            painter.setFont(font_top)
            painter.setPen(QtGui.QColor(v['select_ink'] if selected else v['text']))
            top_label = tr(lines[0])
            w1 = QtGui.QFontMetrics(font_top).horizontalAdvance(top_label)
            painter.drawText(QtCore.QRect(left_x, inner.top(), max(0, inner.right() - left_x), inner.height()),
                             QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter | QtCore.Qt.TextSingleLine, top_label)
            if len(lines) > 1:
                suffix = ' · ' + tr('候选' if '候选' in lines[1] else '符合' if '符合' in lines[1] else lines[1])
                font_sub = QtGui.QFont(option.font)
                font_sub.setPixelSize(11)
                painter.setFont(font_sub)
                sub_color = v['warn'] if '候选' in lines[1] else v['muted']
                painter.setPen(QtGui.QColor(v['select_ink'] if selected else sub_color))
                sx = left_x + w1 + 2
                avail = max(0, inner.right() - sx)
                if avail > 12:
                    elided = QtGui.QFontMetrics(font_sub).elidedText(suffix, QtCore.Qt.ElideRight, avail)
                    painter.drawText(QtCore.QRect(sx, inner.top(), avail, inner.height()),
                                     QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter | QtCore.Qt.TextSingleLine, elided)
        if self.tracker.keyboard and option.state & QtWidgets.QStyle.State_HasFocus:
            painter.setPen(QtGui.QPen(QtGui.QColor(v['focus']), 1))
            painter.setBrush(QtCore.Qt.NoBrush)
            painter.drawRect(QtCore.QRectF(option.rect).adjusted(.5, .5, -.5, -.5))
        painter.restore()


def _label(text=''):
    label = QtWidgets.QLabel(text)
    label.setObjectName('iiMuted')
    label.setTextFormat(QtCore.Qt.PlainText)
    label.setWordWrap(True)
    return label


def _residue(key):
    return residue_label(key) if key else '—'


def _distance(value):
    return '—' if value is None else '{:.2f}'.format(value)


def _count(value):
    return '—' if value is None else str(value)


def _identity(key):
    if not key:
        return '未建立对应'
    return '{}\n对象：{} · 片段：{} · 链：{}'.format(
        residue_label(key), key[0], key[1] or '—', key[2] or '空链')


def _detail_tooltip(feature):
    lines = [CHANGES[feature['change']]]
    for label, side in (('体系 1', 'reference'), ('体系 2', 'target')):
        rows = feature.get(side + '_rows') or []
        lines.append(label + '：' + _identity(feature.get(side + '_residue')))
        lines.append('原始接触记录：' + ('、'.join(str(i + 1) for i in rows) or '—'))
    definition = feature.get('distance_definition')
    if definition:
        lines.append('距离定义：' + DISTANCE_LABELS.get(definition, definition))
    if feature.get('reason'):
        lines.append('NA 原因：' + feature['reason'])
    return '\n'.join(lines)


class _ComparisonDetailsModel(_VirtualTableModel):
    """Virtual model for ComparisonDetailsPanel.table."""

    def __init__(self, headers, parent=None):
        super().__init__(headers, parent)
        self._features = []
        self._shown = []
        self._grounds = ()

    def _row_count(self):
        return len(self._shown)

    def clear_rows(self):
        if not self._shown and not self._features and not self._extra:
            return
        self.beginResetModel()
        self._features = []
        self._shown = []
        self._extra.clear()
        self.endResetModel()

    def set_rows(self, features, shown, theme=None):
        self.beginResetModel()
        if theme is not None:
            self._theme = theme
            v = theme.values
            self._grounds = (v['base'], v['surface'], v['selected'])
        self._features = features or []
        self._shown = list(shown)
        self._extra.clear()
        self.endResetModel()

    def set_theme(self, theme):
        self._theme = theme
        if theme is not None:
            v = theme.values
            self._grounds = (v['base'], v['surface'], v['selected'])
        rows = self._row_count()
        cols = self._column_count()
        if rows > 0 and cols > 0:
            self.dataChanged.emit(self.index(0, 0), self.index(rows - 1, cols - 1))

    def _cell_data(self, row, col, role):
        key_extra = (row, col, int(role))
        if key_extra in self._extra:
            return self._extra[key_extra]
        source_index = self._shown[row]
        feature = self._features[source_index]
        if role == QtCore.Qt.UserRole:
            return source_index
        if role == _CHANGE_ROLE and col == 0:
            return feature['change']
        if role == _TYPE_ROLE and col == 3:
            return feature.get('type')
        if role == QtCore.Qt.TextAlignmentRole and col in (4, 5):
            return int(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        if role == QtCore.Qt.ForegroundRole and self._theme is not None:
            values = self._theme.values
            if col == 0:
                change = feature['change']
                color = values['side_a'] if change == 'lost' else (
                    values['side_b'] if change == 'new' else values['muted'])
                return _color_brush(color)
            if col == 3:
                kind = feature.get('type')
                if kind in COLORS:
                    return _color_brush(_legible(COLORS[kind], self._grounds))
        if role == QtCore.Qt.DisplayRole:
            from .i18n import tr
            if col == 0:
                return tr(CHANGES[feature['change']])
            if col == 1:
                return tr(_residue(feature.get('reference_residue')))
            if col == 2:
                return tr(_residue(feature.get('target_residue')))
            if col == 3:
                kind, status = feature.get('type'), feature.get('status')
                type_text = TYPE_NAMES.get(kind, str(kind)) if kind else '对应位点'
                if status:
                    type_text += '\n' + ('候选' if status == 'candidate' else '符合判据')
                elif feature['change'] == 'unavailable':
                    type_text += '\n无可比较接触'
                return tr(type_text)
            if col == 4:
                return '{} / {}'.format(_count(feature.get('reference_count')), _count(feature.get('target_count')))
            if col == 5:
                return '{} / {}'.format(_distance(feature.get('reference_distance')), _distance(feature.get('target_distance')))
        if role == QtCore.Qt.ToolTipRole:
            from .i18n import tr
            return tr(_detail_tooltip(feature))
        return None


class ComparisonDetailsPanel(QtWidgets.QWidget):
    """Readable first/second-system changes without another selection workflow.

    The source dictionary is read only. Selection emits its full feature so
    the owner can show either source's original evidence. ``None`` clears
    evidence when the current search or filter has no matching rows.
    """
    feature_selected = QtCore.Signal(object)

    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.setObjectName('iiComparisonDetails')
        self.theme, self.comparison = theme, None
        self._shown, self._pair_text = [], ''
        self._allowed_kinds = None
        self._embedded = False
        self.setMinimumSize(0, 90)
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        self.scroll = QtWidgets.QScrollArea()
        self.scroll.setObjectName('iiComparisonDetailsScroll')
        self.scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.scroll.setWidgetResizable(True)
        self.scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.scroll.setMinimumSize(0, 90)
        outer.addWidget(self.scroll)
        self.content = QtWidgets.QWidget()
        self.scroll.setWidget(self.content)
        layout = QtWidgets.QVBoxLayout(self.content)
        layout.setSizeConstraint(QtWidgets.QLayout.SetMinimumSize)
        layout.setContentsMargins(0, 4, 0, 0)
        layout.setSpacing(6)

        self.scope_note = _label('差异明细对照上方体系 1 与体系 2；更多体系请在矩阵总览查看。')
        layout.addWidget(self.scope_note)
        self.pair_caption = _label()
        self.pair_caption.setWordWrap(False)
        self.pair_caption.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        layout.addWidget(self.pair_caption)
        self.toolbar = QtWidgets.QWidget()
        self.toolbar.setObjectName('iiComparisonDetailToolbar')
        self.toolbar.setStyleSheet('QLineEdit {min-height:0;padding:3px 8px;border-radius:6px;}'
                                   'QComboBox {min-height:0;padding:0 28px 0 9px;border-radius:6px;}')
        bar = QtWidgets.QHBoxLayout(self.toolbar)
        bar.setContentsMargins(0, 0, 0, 0)
        bar.setSpacing(7)
        self.search = QtWidgets.QLineEdit()
        self.search.setPlaceholderText('搜索残基，如 ASP231')
        self.search.setToolTip('搜索体系 1 或体系 2 的残基名称、位置和链。')
        self.search.setClearButtonEnabled(True)
        self.search.setMinimumWidth(0)
        self.search.setMinimumHeight(30)
        self.search.setMaximumHeight(34)
        bar.addWidget(self.search, 1)
        self.filter = TargetComboBox()
        for title, value in (('全部明细', 'all'), ('仅一侧接触', 'different'),
                             ('共同接触', 'shared'), ('需核查 / NA', 'unavailable')):
            self.filter.addItem(title, value)
        self.filter.setToolTip('仅一侧接触只包含可比较位点；不可比较的记录单独列为 NA。')
        self.filter.setMinimumHeight(30)
        self.filter.setMaximumHeight(34)
        bar.addWidget(self.filter)
        layout.addWidget(self.toolbar)
        details_model = _ComparisonDetailsModel(['变化', '体系 1 受体', '体系 2 受体', '类型 / 证据',
                                                 '条数 1 / 2', '距离 1 / 2（Å）'])
        self.table = _VirtualTableWidget(details_model)
        details_model.setParent(self.table)
        self.table.setMinimumSize(0, 90)
        self.delegate = _DetailBadgeDelegate(self.table, lambda: self.theme)
        self.table.setItemDelegate(self.delegate)
        self.table.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.table.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.table.verticalHeader().setDefaultSectionSize(44)
        self.table.horizontalHeader().setStretchLastSection(False)
        self.table.horizontalHeader().setMinimumSectionSize(65)
        for column, width in enumerate((100, 122, 122, 143, 90, 144)):
            self.table.horizontalHeader().setSectionResizeMode(column, QtWidgets.QHeaderView.Interactive)
            self.table.setColumnWidth(column, width)
        self.table.horizontalHeaderItem(4).setToolTip('两侧原始接触记录数；— 表示无法判断，0 表示可比较但没有该接触。')
        self.table.horizontalHeaderItem(5).setToolTip('分别列出两侧同类、同证据接触的最近报告距离。不同类型使用不同距离定义。')
        layout.addWidget(self.table, 1)
        self.empty = _label('选择两个已分析体系后，自动显示接触差异。')
        layout.addWidget(self.empty)
        self.summary = _label()
        layout.addWidget(self.summary)
        self.table.currentCellChanged.connect(lambda *_: self._emit_selection())
        self.search.textChanged.connect(lambda *_: self._fill())
        self.filter.currentIndexChanged.connect(lambda *_: self._fill())
        self.set_theme(theme)

    def take_toolbar(self):
        """Move the existing controls to a host toolbar without copying state."""
        self.content.layout().removeWidget(self.toolbar)
        self.toolbar.setParent(None)
        return self.toolbar

    def set_embedded(self, embedded=True):
        """Let the comparison window own pair labels and overall statistics.

        Embedded pages need only their local search and table. Keeping the
        repeated scope labels in a short splitter pane would put every data
        row below its viewport even though nothing was technically overlapping.
        """
        self._embedded = bool(embedded)
        for widget in (self.scope_note, self.pair_caption, self.summary):
            widget.setVisible(not self._embedded)
        self.content.layout().setContentsMargins(0, 0 if self._embedded else 4, 0, 0)
        self.content.layout().invalidate()
        self.content.layout().activate()
        self.scroll.verticalScrollBar().setValue(0)

    def set_theme(self, theme):
        self.theme = theme
        style = PANEL_STYLE.substitute(theme.values) + (
            'QScrollArea#iiComparisonDetailsScroll {background:' + theme.values['base'] + ';border:0;}')
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet(style)
        for widget in (self.scroll, self.scroll.viewport(), self.content, self.table, self.table.viewport()):
            widget.setPalette(theme.palette(widget.palette()))
            widget.setAutoFillBackground(True)
        header = self.table.horizontalHeader()
        palette = theme.palette(header.palette())
        for role in (QtGui.QPalette.Window, QtGui.QPalette.Base):
            palette.setColor(role, QtGui.QColor(theme.values['raised']))
        header.setPalette(palette)
        header.viewport().setPalette(palette)
        header.viewport().setAutoFillBackground(True)
        self._color_items()
        self.table.viewport().update()

    def set_comparison(self, comparison):
        self.comparison = comparison
        self._pair_text = '体系 1：{}　↔　体系 2：{}'.format(
            comparison['reference_label'], comparison['target_label'])
        self.pair_caption.setToolTip(self._pair_text)
        self._refresh_caption()
        self._fill(preserve=False)

    def clear_comparison(self):
        blocker = QtCore.QSignalBlocker(self.table)
        self.comparison, self._shown, self._pair_text = None, [], ''
        self.table.setRowCount(0)
        del blocker
        self.pair_caption.clear()
        self.pair_caption.setToolTip('')
        self.summary.clear()
        self.empty.setText('体系或对应已变更，更新后显示当前接触差异。')
        self.empty.show()
        self.feature_selected.emit(None)

    def set_allowed_kinds(self, kinds):
        """Optionally restrict displayed detail rows to active interaction types."""
        new_kinds = None if kinds is None else set(kinds)
        if new_kinds == self._allowed_kinds:
            return
        self._allowed_kinds = new_kinds
        if self.comparison is not None:
            self._fill()

    def filter_rows(self, query='', mode='all'):
        index = self.filter.findData(mode)
        if index < 0:
            raise ValueError('Unknown detail filter: ' + str(mode))
        blockers = [QtCore.QSignalBlocker(self.search), QtCore.QSignalBlocker(self.filter)]
        self.search.setText(query)
        self.filter.setCurrentIndex(index)
        del blockers
        self._fill()

    def _fill(self, preserve=True):
        if self.comparison is None:
            return
        previous = self._shown[self.table.currentRow()] if (preserve and
            0 <= self.table.currentRow() < len(self._shown)) else None
        query = self.search.text().casefold().replace(' ', '')
        mode = self.filter.currentData()
        self._shown = []
        features = self.comparison['features']
        for index, feature in enumerate(features):
            change = feature['change']
            included = (mode == 'all' or mode == 'different' and change in ('new', 'lost')
                        or mode == 'shared' and change == 'shared'
                        or mode == 'unavailable' and change == 'unavailable')
            if included and self._allowed_kinds is not None and feature.get('type') is not None:
                included = feature['type'] in self._allowed_kinds
            keys = [feature.get(side + '_residue') for side in ('reference', 'target')]
            text = ' '.join(' '.join(map(str, key)) + ' ' + str(key[4]) + str(key[3])
                            for key in keys if key)
            if included and (not query or query in text.casefold().replace(' ', '')):
                self._shown.append(index)
        blocker = QtCore.QSignalBlocker(self.table)
        self.table.model().set_rows(features, self._shown, theme=self.theme)
        if self._shown:
            selected = self._shown.index(previous) if previous in self._shown else 0
            self.table.setCurrentCell(selected, 0)
            self.table.selectRow(selected)
        del blocker
        self.empty.setVisible(not self._shown)
        if not self._shown:
            self.empty.setText('没有符合当前筛选的明细。可清除搜索或切换“全部明细”。' if features
                               else '两侧没有可列出的接触差异；未检出接触不代表体系无效。')
        counts = self.comparison['counts']
        self.summary.setText('显示 {} / {} 条 · 共同 {} · 仅体系 1 {} · 仅体系 2 {} · NA {}'.format(
            len(self._shown), len(features), counts.get('shared', 0), counts.get('lost', 0),
            counts.get('new', 0), counts.get('unavailable', 0)))
        self._emit_selection()

    def _tooltip(self, feature):
        return _detail_tooltip(feature)

    def _color_items(self):
        if self.comparison is None:
            return
        self.table.set_theme(self.theme)

    def _emit_selection(self):
        row = self.table.currentRow()
        feature = self.comparison['features'][self._shown[row]] if (
            self.comparison is not None and 0 <= row < len(self._shown)) else None
        self.feature_selected.emit(feature)

    def _refresh_caption(self):
        self.pair_caption.setText(self.pair_caption.fontMetrics().elidedText(
            self._pair_text, QtCore.Qt.ElideRight, max(1, self.pair_caption.width())))

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._refresh_caption()
