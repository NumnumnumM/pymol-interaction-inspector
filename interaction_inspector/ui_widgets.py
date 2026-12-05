"""Reusable table, caption, status, and row-navigation widgets for Inspector."""

import re
from html import escape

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


def _table(columns):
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
    for i in range(1, len(columns)):
        table.horizontalHeader().setSectionResizeMode(i, QtWidgets.QHeaderView.ResizeToContents)
    table.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
    table.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
    table.setMinimumHeight(65)
    return table


_DOT_CACHE = {}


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
            for j, value in enumerate(cells):
                item = _SortableItem(str(value))
                item.setToolTip(tooltip)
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
    return "最近 " + distance, "{} 对疏水原子".format(len(row.get("atom_pairs") or ()))
