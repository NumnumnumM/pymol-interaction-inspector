"""A native, keyboard-navigable residue-pair tree for the inspector sidebar."""

from collections import Counter, defaultdict

from .bridge import COLORS
from .controls import paint_chevron
from .evidence import _kind, _NAMES
from .i18n import is_default_language, tr
from .qt_compat import QtCore, QtGui, QtWidgets
from .ui_widgets import KINDS


_ROLE = QtCore.Qt.UserRole
_LABEL = _ROLE + 1
_I18N_SRC = _ROLE + 41
_I18N_LAST = _ROLE + 42
_KIND_ORDER = {name: i for i, name in enumerate(COLORS)}


def _inherits_root_qss(widget):
    win = widget.window()
    return win is not None and win is not widget and (
        win.objectName() == "iiPanel" or bool(win.property("iiDialog"))
    )


def _set_item_tr(item, col, zh_text):
    rendered = tr(zh_text)
    item.setData(col, _I18N_SRC, zh_text)
    item.setData(col, _I18N_LAST, rendered)
    item.setText(col, rendered)
    return rendered


def _short(full):
    _, _, chain, residue = full.rsplit("/", 3)
    return (chain + ":" if chain != "-" else "") + residue.replace(" ", "")


def _atom_name(result, row, side):
    atom_id = row[side + "_ids"][0]
    atom = result.get("atoms", {}).get(atom_id)
    if atom:
        return "{}{} {}".format(atom["resn"], atom["resi"], atom["name"])
    return atom_id


def _child_label(result, row):
    kind = row["type"]
    if kind == "hbond":
        a, b = _atom_name(result, row, "a"), _atom_name(result, row, "b")
        if row.get("donor_side") == "B":
            return b + " → " + a, "供体–受体距离"
        if row.get("donor_side") == "A":
            return a + " → " + b, "供体–受体距离"
        return a + " ↔ " + b, "重原子间距，供受体方向未定"
    if kind == "hydrophobic":
        return (_atom_name(result, row, "a") + " ↔ " + _atom_name(result, row, "b"),
                "最近疏水原子间距（{} 对接触原子）".format(len(row["atom_pairs"])))
    if kind == "salt_bridge":
        return "电荷基团中心距", "两侧异号电荷基团的中心距"
    if kind == "pi_stacking":
        shape = "平行" if row["subtype"] == "parallel" else "T 形"
        return shape + " · 两环中心距", "两个芳香环的中心距"
    if kind == "cation_pi":
        side = row["cation_side"]
        opposite = "B" if side == "A" else "A"
        return "{} 阳离子中心 ↔ {} 环心".format(side, opposite), "阳离子中心与芳香环中心的距离"
    if kind == "halogen_bond":
        a, b = _atom_name(result, row, "a"), _atom_name(result, row, "b")
        if row.get("donor_side") == "B":
            return b + " → " + a, "卤素供体–受体距离"
        if row.get("donor_side") == "A":
            return a + " → " + b, "卤素供体–受体距离"
        return a + " ↔ " + b, "卤键间距"
    if kind == "metal_coordination":
        a, b = _atom_name(result, row, "a"), _atom_name(result, row, "b")
        return a + " – " + b, "金属配位键距离"
    water = _short(row["water_residue"])
    return water + " · 端点间距", "两端重原子间距，桥接水为 " + row["water_residue"]


class PairTree(QtWidgets.QTreeWidget):
    """Pick source records without relying on the transient visual row number."""

    picked = QtCore.Signal(object, object, bool, bool)
    reconciled = QtCore.Signal(object, object, bool)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiPairTree")
        self.setAccessibleName("残基对与相互作用")
        self.setColumnCount(3)
        self.setHeaderLabels(["残基对", "相互作用", "条数 / Å"])
        self.setHeaderHidden(True)
        self.headerItem().setToolTip(2, "残基对显示记录条数，接触显示测量距离（Å）。")
        self.headerItem().setTextAlignment(2, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.header().setStretchLastSection(False)
        self.header().setMinimumSectionSize(30)
        self.header().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        for col in (1, 2):
            self.header().setSectionResizeMode(col, QtWidgets.QHeaderView.Fixed)
        self.setIndentation(12)
        self.setAlternatingRowColors(False)
        self.setExpandsOnDoubleClick(False)
        self.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.setTextElideMode(QtCore.Qt.ElideNone)
        self.setWordWrap(True)
        self.setMinimumHeight(75)
        self.result = None
        self._groups = {}
        self._children = {}
        self._pending_children = {}
        self._source_to_group = {}
        self._expanded = set()
        self._auto_pair = None
        self._press_item = None
        self._disclosure_child = None
        self._mouse_down = False
        self._theme = None
        self._swatch_theme_bg = None
        self._kind_swatches = {}
        self._kind_foregrounds = {}
        self._layout_width = None
        self._first_col_width = None
        self._type_col_width = None
        self._longest_value = ""
        self._atom_font = None
        self._group_font = None
        self._type_font = None
        self.currentItemChanged.connect(self._current_changed)
        self.itemExpanded.connect(self._on_item_expanded)
        self.itemCollapsed.connect(self._collapsed)
        self._fit_columns()

    def set_theme(self, theme):
        self._theme = theme
        self.setPalette(theme.palette(self.palette()))
        if not _inherits_root_qss(self):
            self.setStyleSheet("""
              QTreeWidget#iiPairTree {background:%(canvas)s;
                color:%(text)s; border:1px solid %(divider)s; border-radius:8px;
                font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
                font-size:13px; font-weight:400;}
              QTreeWidget#iiPairTree::item {padding:5px 4px; border:0;}
              QTreeWidget#iiPairTree::item:hover {background:%(hover)s;}
              QTreeWidget#iiPairTree::item:selected, QTreeWidget#iiPairTree::item:selected:!active,
              QTreeWidget#iiPairTree::branch:selected {background:%(selected)s; color:%(select_ink)s;}
              QHeaderView::section {font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
                font-size:12px; font-weight:600; background:%(surface)s;
                color:%(muted)s; padding:4px; border:0; border-bottom:1px solid %(border)s;}
            """ % theme.values)
        if self._swatch_theme_bg != theme.background:
            self._swatch_theme_bg = theme.background
            self._kind_swatches.clear()
            self._kind_foregrounds.clear()
        for item in self._children.values():
            self._color(item)
        for item in self._groups.values():
            self._color(item)
        self._fit_columns(force=True)

    def _color(self, item):
        kind = item.data(1, _ROLE)
        if kind and self._theme:
            if self._swatch_theme_bg != self._theme.background:
                self._swatch_theme_bg = self._theme.background
                self._kind_swatches.clear()
                self._kind_foregrounds.clear()
            if kind not in self._kind_swatches:
                raw = KINDS.get(kind, ("", self._theme.values["muted"]))[1]
                color = self._theme.category(raw)
                foreground = QtGui.QBrush(QtGui.QColor(color))
                swatch = QtGui.QPixmap(7, 7)
                swatch.fill(QtCore.Qt.transparent)
                painter = QtGui.QPainter(swatch)
                painter.setRenderHint(QtGui.QPainter.Antialiasing)
                painter.setPen(QtCore.Qt.NoPen)
                painter.setBrush(foreground)
                painter.drawEllipse(QtCore.QRectF(1, 1, 5, 5))
                painter.end()
                self._kind_swatches[kind] = QtGui.QIcon(swatch)
                self._kind_foregrounds[kind] = foreground
            item.setForeground(1, self._kind_foregrounds[kind])
            item.setIcon(1, self._kind_swatches[kind])

    def _target(self, item):
        if item is None:
            return [], None, False
        if item.parent() is None:
            return list(item.data(2, _ROLE)), None, True
        index = item.data(0, _ROLE)
        return [index], index, False

    def current_target(self):
        return self._target(self.currentItem())

    def select_source(self, index, as_pair=False):
        """Select silently when synchronising another view. Reveal the source if needed."""
        item = self._children.get(index)
        if item is None:
            pair = self._source_to_group.get(index)
            if pair is not None and pair in self._pending_children:
                group = self._groups.get(pair)
                if group is not None:
                    self._materialize_group(group, pair)
                    item = self._children.get(index)
        if item is None:
            return False
        blocker = QtCore.QSignalBlocker(self)
        parent = item.parent()
        if as_pair:
            item = parent
        else:
            parent.setExpanded(True)
            self._expanded.add(parent.data(0, _ROLE))
        self.setCurrentItem(item)
        self.scrollToItem(item, QtWidgets.QAbstractItemView.EnsureVisible)
        del blocker
        return True

    def _ensure_fonts(self):
        base = self.font()
        if self._atom_font is None:
            self._atom_font = QtGui.QFont(base)
            self._atom_font.setPixelSize(13)
            self._group_font = QtGui.QFont(self._atom_font)
            self._group_font.setWeight(QtGui.QFont.DemiBold)
            self._type_font = QtGui.QFont(self._atom_font)
            self._type_font.setPixelSize(12)
        return self._atom_font, self._group_font, self._type_font

    def _build_child_item(self, group, idx, header_prefix, rows):
        atom_font, _, type_font = self._ensure_fonts()
        row = rows[idx]
        endpoints, measurement = _child_label(self.result, row)
        kind_raw = _kind(row)
        distance = "{:.2f} Å".format(row["distance"])
        child = QtWidgets.QTreeWidgetItem(group, [tr(endpoints), tr(kind_raw), distance])
        child.setData(0, _ROLE, idx)
        child.setData(0, _LABEL, endpoints)
        child.setData(0, _I18N_SRC, endpoints)
        child.setData(0, _I18N_LAST, child.text(0))
        child.setData(1, _I18N_SRC, kind_raw)
        child.setData(1, _I18N_LAST, child.text(1))
        child.setFont(0, atom_font)
        child.setFont(1, type_font)
        child.setData(1, _ROLE, row["type"])
        self._children[idx] = child
        parts = [header_prefix, endpoints, kind_raw, measurement + " " + distance]
        if row["type"] == "water_bridge":
            geo = row["geometry"]
            parts.append("A–水氧 {:.2f} Å，B–水氧 {:.2f} Å".format(
                geo["leg_a"]["distance"], geo["leg_b"]["distance"]))
        self._style_item(child, "\n".join(parts))
        return child

    def _materialize_group(self, group, pair):
        pending = self._pending_children.pop(pair, None)
        if pending is None or self.result is None:
            return
        indices, header_prefix = pending
        rows = self.result["interactions"]
        blocker = QtCore.QSignalBlocker(self)
        was_updates = self.updatesEnabled()
        self.setUpdatesEnabled(False)
        try:
            metric = self.fontMetrics()
            atom_font, _, _ = self._ensure_fonts()
            atom_metric = QtGui.QFontMetrics(atom_font)
            first_w = (self._first_col_width - self.indentation()) if self._first_col_width else 180
            type_w = (self._type_col_width - 10) if self._type_col_width else 96
            for idx in indices:
                child = self._build_child_item(group, idx, header_prefix, rows)
                self._size_item(child, first_w, type_w, metric=metric, first_metric=atom_metric)
        finally:
            self.setUpdatesEnabled(was_updates)
            del blocker

    def _on_item_expanded(self, item):
        pair = item.data(0, _ROLE)
        if isinstance(pair, tuple):
            self._expanded.add(pair)
            if pair in self._pending_children:
                self._materialize_group(item, pair)
            elif self._first_col_width:
                metric = self.fontMetrics()
                atom_metric = QtGui.QFontMetrics(self._ensure_fonts()[0])
                first_w = self._first_col_width - self.indentation()
                type_w = (self._type_col_width or 96) - 10
                for i in range(item.childCount()):
                    ch = item.child(i)
                    if not ch.data(0, _ROLE + 2):
                        self._size_item(ch, first_w, type_w, metric=metric, first_metric=atom_metric)

    def set_rows(self, result, visible_indices, expand_single=False):
        """Rebuild from filtered source indices, retaining visible selection and disclosure."""
        same_run = result is self.result
        current = self.currentItem()
        key = current.data(0, _ROLE) if current is not None and same_run else None
        position = self.verticalScrollBar().value() if same_run else 0
        if not same_run:
            self._expanded.clear()
            self._auto_pair = None
        self._press_item = self._disclosure_child = None
        self._mouse_down = False
        self.result = result
        blocker = QtCore.QSignalBlocker(self)
        self.setUpdatesEnabled(False)
        try:
            self.clear()
            self._groups.clear()
            self._children.clear()
            self._pending_children.clear()
            self._source_to_group.clear()
            self._longest_value = ""
            grouped = defaultdict(list)
            rows = result["interactions"] if result is not None else []
            for index in visible_indices:
                row = rows[index]
                grouped[row["a_residue"], row["b_residue"]].append(index)
            auto = next(iter(grouped)) if expand_single and len(grouped) == 1 else None
            if auto is not None and auto != self._auto_pair:
                self._expanded.add(auto)
            self._auto_pair = auto
            _atom_font, group_font, type_font = self._ensure_fonts()
            defer_children = len(visible_indices) > 200
            for pair in sorted(grouped, key=lambda p: (-len(grouped[p]), p)):
                indices = sorted(grouped[pair], key=lambda i: (
                    _KIND_ORDER[rows[i]["type"]], rows[i]["distance"], i))
                counts = Counter(_kind(rows[i]) for i in indices)
                kinds = {rows[i]["type"] for i in indices}
                captions = ["{} {}".format(name, count) for name, count in counts.items()]
                title = _short(pair[0]) + " ↔ " + _short(pair[1])
                kind_caption = ""
                if len(kinds) == 1:
                    kind_caption = next(iter(counts)) if len(counts) == 1 else _NAMES[next(iter(kinds))]
                item = QtWidgets.QTreeWidgetItem(self, [title, "", str(len(indices))])
                if kind_caption:
                    _set_item_tr(item, 1, kind_caption)
                item.setFont(0, group_font)
                item.setFont(1, type_font)
                item.setData(0, _ROLE, pair)
                item.setData(2, _ROLE, indices)
                if len(kinds) == 1:
                    item.setData(1, _ROLE, next(iter(kinds)))
                self._groups[pair] = item
                tip = "{} ↔ {}\n{}".format(*pair, " · ".join(captions))
                self._style_item(item, tip)
                header_prefix = tip.split("\n", 1)[0]
                for idx in indices:
                    self._source_to_group[idx] = pair
                if defer_children and pair not in self._expanded:
                    self._pending_children[pair] = (indices, header_prefix)
                    item.setChildIndicatorPolicy(QtWidgets.QTreeWidgetItem.ShowIndicator)
                    for idx in indices:
                        dtxt = "{:.2f} Å".format(rows[idx]["distance"])
                        if len(dtxt) > len(self._longest_value):
                            self._longest_value = dtxt
                else:
                    for idx in indices:
                        self._build_child_item(item, idx, header_prefix, rows)
                item.setExpanded(pair in self._expanded)
            self._fit_columns(force=True)
            previous = self._groups.get(key) if isinstance(key, tuple) else self._children.get(key)
            if previous is None and isinstance(key, int):
                pair = self._source_to_group.get(key)
                if pair is not None and pair in self._pending_children:
                    self._materialize_group(self._groups[pair], pair)
                    previous = self._children.get(key)
            self.setCurrentItem(previous)
            self.verticalScrollBar().setValue(position)
        finally:
            self.setUpdatesEnabled(True)
            del blocker

    def _style_item(self, item, tooltip):
        item.setTextAlignment(2, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        if len(item.text(2)) > len(self._longest_value):
            self._longest_value = item.text(2)
        rendered_tip = tr(tooltip)
        item.setData(0, _ROLE + 43, tooltip)
        item.setData(0, _ROLE + 44, rendered_tip)
        item.setToolTip(0, rendered_tip)
        self._color(item)

    def _fit_columns(self, force=False):
        width = self.viewport().width()
        if width < 100 or (not force and self._layout_width == width):
            return
        self._layout_width = width
        metric = self.fontMetrics()
        value_width = max(metric.horizontalAdvance(tr("条数 / Å")) + 8,
                          metric.horizontalAdvance(self._longest_value) + 9,
                          54)
        # Keep type column proportional so narrow docks do not clip either column.
        if is_default_language():
            type_width = max(72, min(124, width - value_width - 178))
        else:
            type_width = max(86, min(132, width - value_width - 166))
        self.setColumnWidth(1, type_width)
        self.setColumnWidth(2, value_width)
        first = max(90, width - value_width - type_width - self.indentation() - 10)
        self._first_col_width = first
        self._type_col_width = type_width
        atom_font, _, _ = self._ensure_fonts()
        atom_metric = QtGui.QFontMetrics(atom_font)
        for group in self._groups.values():
            self._size_item(group, first, type_width - 10, metric=metric)
            if group.isExpanded():
                for i in range(group.childCount()):
                    self._size_item(group.child(i), first - self.indentation(), type_width - 10,
                                    metric=metric, first_metric=atom_metric)

    def _size_item(self, item, first_width, type_width, metric=None, first_metric=None):
        if metric is None:
            metric = self.fontMetrics()
        atom_label = item.data(0, _LABEL)
        if first_metric is None:
            first_metric = QtGui.QFontMetrics(item.font(0)) if atom_label else metric
        if atom_label:
            caption = tr(atom_label)
            measured = max(metric.horizontalAdvance(caption), first_metric.horizontalAdvance(caption))
            if measured > first_width:
                for separator in (" → ", " ↔ ", " · "):
                    if separator in caption:
                        caption = caption.replace(separator, separator.rstrip() + "\n", 1)
                        break
            if caption != item.text(0):
                item.setText(0, caption)
                item.setData(0, _I18N_LAST, caption)
            item.setData(0, _ROLE + 2, True)
        flags = QtCore.Qt.TextWordWrap | QtCore.Qt.AlignLeft
        t0 = item.text(0)
        t1 = item.text(1)
        if ("\n" not in t0 and first_metric.horizontalAdvance(t0) <= first_width
                and metric.horizontalAdvance(t1) <= type_width):
            item.setSizeHint(0, QtCore.QSize(0, 32))
            return
        h = max(metric.boundingRect(0, 0, max(8, w), 2048, flags, txt).height()
                for txt, w in ((t0, first_width), (t1, type_width)))
        item.setSizeHint(0, QtCore.QSize(0, max(32, h + 8)))

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit_columns()

    def drawRow(self, painter, option, index):
        super().drawRow(painter, option, index)
        if self._theme and not index.parent().isValid() and index.row() > 0:
            color = QtGui.QColor(self._theme.values["border"])
            color.setAlpha(75)
            painter.save()
            painter.setPen(QtGui.QPen(color, 1))
            painter.drawLine(0, option.rect.top(), self.viewport().width(), option.rect.top())
            painter.restore()
        if self._theme and option.state & QtWidgets.QStyle.State_Selected:
            painter.save()
            painter.setRenderHint(QtGui.QPainter.Antialiasing)
            painter.setPen(QtCore.Qt.NoPen)
            painter.setBrush(QtGui.QColor(self._theme.values["mint"]))
            pill = QtCore.QRectF(option.rect.left() + 1, option.rect.top() + 3,
                                 3.0, max(4.0, option.rect.height() - 6.0))
            painter.drawRoundedRect(pill, 1.5, 1.5)
            painter.restore()

    def drawBranches(self, painter, rect, index):
        if not self._theme or index.parent().isValid() or not self.model().hasChildren(index):
            super().drawBranches(painter, rect, index)
            return
        x = rect.right() - self.indentation() // 2 + 1
        y = rect.center().y()
        if self.layoutDirection() == QtCore.Qt.RightToLeft:
            x = rect.left() + self.indentation() // 2
        painter.save()
        if self.selectionModel().isSelected(index):
            painter.fillRect(rect, QtGui.QColor(self._theme.values["selected"]))
        direction = "down" if self.isExpanded(index) else (
            "left" if self.layoutDirection() == QtCore.Qt.RightToLeft else "right")
        paint_chevron(painter, QtCore.QRectF(x - 5, y - 6, 10, 12), direction,
                      QtGui.QColor(self._theme.values["muted"]))
        painter.restore()

    def _current_changed(self, current, previous):
        if current is not None and not self._mouse_down:
            self.picked.emit(*self._target(current), False)

    def _collapsed(self, parent):
        self._expanded.discard(parent.data(0, _ROLE))
        child = self._disclosure_child or self.currentItem()
        if child is None or child.parent() != parent:
            return
        source = child.data(0, _ROLE)
        blocker = QtCore.QSignalBlocker(self)
        self.setCurrentItem(parent)
        del blocker
        self.reconciled.emit(list(parent.data(2, _ROLE)), source, True)

    def _begin_mouse(self, event):
        self._mouse_down = event.button() == QtCore.Qt.LeftButton
        self._press_item = self.itemAt(event.pos()) if self._mouse_down else None
        self._disclosure_child = None
        item = self._press_item
        if item is not None and item.parent() is None:
            cell = self.visualRect(self.indexFromItem(item, 0))
            outside = event.pos().x() < cell.left()
            if self.layoutDirection() == QtCore.Qt.RightToLeft:
                outside = event.pos().x() > cell.right()
            if outside:
                self._disclosure_child = self.currentItem()
                self._press_item = None

    def mousePressEvent(self, event):
        self._begin_mouse(event)
        super().mousePressEvent(event)

    def mouseDoubleClickEvent(self, event):
        self._begin_mouse(event)
        super().mouseDoubleClickEvent(event)

    def viewportEvent(self, event):
        etype = event.type()
        if etype in (QtCore.QEvent.Hide, QtCore.QEvent.UngrabMouse):
            self._mouse_down = False
            self._press_item = self._disclosure_child = None
        elif etype == QtCore.QEvent.ToolTip:
            item = self.itemAt(event.pos())
            if item is not None:
                tip = item.toolTip(0)
                if tip:
                    QtWidgets.QToolTip.showText(event.globalPos(), tr(tip), self.viewport())
                    return True
        return super().viewportEvent(event)

    def mouseReleaseEvent(self, event):
        item = self._press_item
        super().mouseReleaseEvent(event)
        try:
            if item is not None and event.button() == QtCore.Qt.LeftButton and self.itemAt(event.pos()) is item:
                if item.parent() is None:
                    item.setExpanded(True)
                self.setCurrentItem(item)
                self.picked.emit(*self._target(item), True)
        finally:
            self._mouse_down = False
            self._press_item = self._disclosure_child = None

    def keyPressEvent(self, event):
        if event.key() in (QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter, QtCore.Qt.Key_Space):
            item = self.currentItem()
            if item is not None and not event.isAutoRepeat():
                if item.parent() is None:
                    item.setExpanded(True)
                self.picked.emit(*self._target(item), True)
            event.accept()
            return
        super().keyPressEvent(event)
