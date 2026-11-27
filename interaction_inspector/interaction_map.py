"""A filtered, bipartite residue contact map with source-record navigation."""

from collections import Counter, defaultdict
from html import escape

from pymol.Qt import QtCore, QtGui, QtWidgets

from .bridge import COLORS
from .evidence import _NAMES
from .theme import _legible


_QT = QtCore.Qt
_ORDER = {kind: index for index, kind in enumerate(COLORS)}
_DISCLAIMER = "拓扑示意，节点位置不代表空间坐标。"


def _short(residue):
    _model, _segi, chain, label = residue.rsplit("/", 3)
    return (chain + ":" if chain != "-" else "") + label.replace(" ", "")


def _tooltip(lines):
    return "<div>" + "<br>".join(escape(str(line)) for line in lines) + "</div>"


class _ResidueItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, key, caption, width):
        super().__init__()
        self.owner, self.key, self.caption = owner, key, caption
        self.bounds = QtCore.QRectF(0, 0, width, 30)
        self.highlighted = False
        self.setAcceptHoverEvents(True)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setCursor(_QT.PointingHandCursor)
        self.setZValue(2)

    def boundingRect(self):
        return self.bounds.adjusted(-2, -2, 2, 2)

    def paint(self, painter, option, widget=None):
        v = self.owner.theme.values
        fill = v["selected"] if self.highlighted else v["surface"]
        border = v["accent"] if self.highlighted else v["border"]
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setPen(QtGui.QPen(QtGui.QColor(border), 1))
        painter.setBrush(QtGui.QColor(fill))
        painter.drawRoundedRect(self.bounds, 2, 2)
        font = QtGui.QFont(self.owner.font())
        font.setPixelSize(12)
        painter.setFont(font)
        painter.setPen(QtGui.QColor(v["text"]))
        text = QtGui.QFontMetrics(font).elidedText(self.caption, _QT.ElideMiddle, round(self.bounds.width())-12)
        painter.drawText(self.bounds.adjusted(6, 0, -6, 0), _QT.AlignCenter, text)

    def mousePressEvent(self, event):
        event.accept()

    def mouseReleaseEvent(self, event):
        if self.bounds.contains(event.pos()):
            self.owner.highlight_node(self.key)
        event.accept()


class _ContactItem(QtWidgets.QGraphicsPathItem):
    def __init__(self, owner, pair, kind, status, indices, path):
        super().__init__(path)
        self.owner, self.pair = owner, pair
        self.kind, self.status, self.indices = kind, status, tuple(indices)
        self.hovered = False
        self.setAcceptHoverEvents(True)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setCursor(_QT.PointingHandCursor)
        self.setZValue(0)

    def boundingRect(self):
        return super().boundingRect().adjusted(-5, -5, 5, 5)

    def shape(self):
        stroke = QtGui.QPainterPathStroker()
        stroke.setWidth(6)
        return stroke.createStroke(self.path())

    def refresh(self, emphasized=True, selected=False):
        color = self.owner.kind_color(self.kind)
        color.setAlpha(255 if emphasized else 50)
        pen = QtGui.QPen(color, 3 if selected or self.hovered else 1.6)
        pen.setCapStyle(_QT.RoundCap)
        pen.setJoinStyle(_QT.RoundJoin)
        if self.status == "candidate":
            pen.setStyle(_QT.DashLine)
        self.setPen(pen)
        self.setZValue(1 if selected or self.hovered else 0)

    def hoverEnterEvent(self, event):
        self.hovered = True
        self.owner._update_highlights()
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self.hovered = False
        self.owner._update_highlights()
        super().hoverLeaveEvent(event)

    def mousePressEvent(self, event):
        self._pressed = QtCore.QPointF(event.scenePos())
        event.accept()

    def mouseReleaseEvent(self, event):
        start = getattr(self, "_pressed", event.scenePos())
        if (event.scenePos()-start).manhattanLength() < 6:
            self.owner.activate_edge(self)
        event.accept()


class _MapView(QtWidgets.QGraphicsView):
    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.setRenderHint(QtGui.QPainter.Antialiasing)
        self.setRenderHint(QtGui.QPainter.TextAntialiasing)
        self.setDragMode(QtWidgets.QGraphicsView.ScrollHandDrag)
        self.setTransformationAnchor(QtWidgets.QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QtWidgets.QGraphicsView.AnchorViewCenter)
        self.setAlignment(_QT.AlignHCenter | _QT.AlignTop)
        self.setHorizontalScrollBarPolicy(_QT.ScrollBarAlwaysOff)
        self.horizontalScrollBar().valueChanged.connect(self._keep_fit_origin)
        self.setFocusPolicy(_QT.StrongFocus)
        self.setAccessibleName("二维残基接触关系图")
        self.setAccessibleDescription("上下键选择残基对，回车或空格定位与返回。Ctrl 加滚轮缩放，拖动空白平移。")

    def _keep_fit_origin(self, value):
        # On Windows, native scrollbar metrics can exceed the local QSS width.
        # Qt then retains a small horizontal range even though all nodes fit.
        # Hide and lock that range in width-fit mode; leave manual zoom pannable.
        if not self.owner._manual_zoom and value != 0:
            self.horizontalScrollBar().setValue(0)

    def wheelEvent(self, event):
        if event.modifiers() & _QT.ControlModifier:
            self.owner.zoom(1.2 if event.angleDelta().y() > 0 else 1/1.2)
            event.accept()
        else:
            super().wheelEvent(event)

    def keyPressEvent(self, event):
        key = event.key()
        if key in (_QT.Key_Down, _QT.Key_Right, _QT.Key_Up, _QT.Key_Left):
            self.owner.step_selection(1 if key in (_QT.Key_Down, _QT.Key_Right) else -1)
        elif key in (_QT.Key_Return, _QT.Key_Enter, _QT.Key_Space):
            if self.owner._selected_pair is not None and not event.isAutoRepeat():
                if self.owner._selected_index is None:
                    self.owner.activate_pair(self.owner._selected_pair)
                else:
                    edges = self.owner.pair_edges[self.owner._selected_pair]
                    edge = next(item for item in edges if self.owner._selected_index in item.indices)
                    self.owner.activate_edge(edge)
        elif key in (_QT.Key_Plus, _QT.Key_Equal):
            self.owner.zoom(1.2)
        elif key == _QT.Key_Minus:
            self.owner.zoom(1/1.2)
        elif key == _QT.Key_0:
            self.owner.fit_width()
        else:
            super().keyPressEvent(event)
            return
        event.accept()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not self.owner._manual_zoom:
            self.owner._resize_timer.start(0)


class _Legend(QtWidgets.QWidget):
    """Draw two readable legend rows without platform-dependent icon padding."""

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self.setMinimumHeight(22)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)

    def _entries(self):
        return [kind for kind in COLORS if any(edge.kind == kind for edges in self.owner.pair_edges.values() for edge in edges)]

    def _layout_entries(self, width):
        font = QtGui.QFont(self.font())
        font.setPixelSize(12)
        metric = QtGui.QFontMetrics(font)
        x, y, entries = 0, 0, []
        for kind in self._entries():
            size = 24 + metric.horizontalAdvance(_NAMES[kind]) + 16
            if x and x+size > width:
                x, y = 0, y+22
            entries.append((kind, x, y))
            x += size
        return font, entries, y+22

    def paintEvent(self, event):
        if self.owner.theme is None:
            return
        painter = QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        font, entries, _ = self._layout_entries(max(40, self.width()))
        painter.setFont(font)
        for kind, x, y in entries:
            painter.setPen(QtGui.QPen(self.owner.kind_color(kind), 2))
            painter.drawLine(QtCore.QPointF(x, y+11), QtCore.QPointF(x+16, y+11))
            painter.setPen(QtGui.QColor(self.owner.theme.values["muted"]))
            painter.drawText(QtCore.QRectF(x+23, y, 100, 22), _QT.AlignLeft | _QT.AlignVCenter, _NAMES[kind])

    def resizeEvent(self, event):
        super().resizeEvent(event)
        height = self._layout_entries(max(40, self.width()))[2]
        if height != self.height():
            self.setFixedHeight(height)


class InteractionMap(QtWidgets.QWidget):
    """Present the visible source records as a schematic A/B contact network."""

    picked = QtCore.Signal(object, object, bool, bool)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiInteractionMap")
        self.theme = None
        self.result = None
        self.visible_indices = []
        self.node_items, self.pair_edges = {}, {}
        self.pair_indices = {}
        self._selected_pair = self._selected_index = self._highlighted_node = None
        self._selected_members = []
        self._as_pair = True
        self._manual_zoom = False
        self._building = False
        self._resize_timer = QtCore.QTimer(self)
        self._resize_timer.setSingleShot(True)
        self._resize_timer.timeout.connect(self._resize_scene)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        toolbar = QtWidgets.QHBoxLayout()
        toolbar.setContentsMargins(0, 0, 0, 0)
        toolbar.setSpacing(3)
        self.count_label = QtWidgets.QLabel("暂无接触")
        toolbar.addWidget(self.count_label, 1)
        self.fit_button = QtWidgets.QPushButton("适应宽度")
        self.fit_button.setAccessibleName("二维图适应宽度")
        self.fit_button.setToolTip("恢复可读大小，按宽度排列；大量节点可纵向滚动。")
        self.fit_button.clicked.connect(self.fit_width)
        toolbar.addWidget(self.fit_button)
        self.zoom_out, self.zoom_in = QtWidgets.QPushButton("−"), QtWidgets.QPushButton("+")
        for button, direction in ((self.zoom_out, -1), (self.zoom_in, 1)):
            button.setFixedWidth(27)
            button.setAccessibleName("缩小二维图" if direction < 0 else "放大二维图")
            button.clicked.connect(lambda _checked=False, d=direction: self.zoom(1.2 if d > 0 else 1/1.2))
            toolbar.addWidget(button)
        layout.addLayout(toolbar)
        self.legend = _Legend(self)
        layout.addWidget(self.legend)
        self.status_legend = QtWidgets.QLabel("实线：符合判据　虚线：候选")
        layout.addWidget(self.status_legend)
        self.scene = QtWidgets.QGraphicsScene(self)
        self.view = _MapView(self)
        self.view.setScene(self.scene)
        layout.addWidget(self.view, 1)
        self.hint = QtWidgets.QLabel("点击连线联动三维；Ctrl＋滚轮缩放。")
        self.hint.setWordWrap(True)
        layout.addWidget(self.hint)
        self.disclaimer = QtWidgets.QLabel(_DISCLAIMER)
        self.disclaimer.setWordWrap(True)
        layout.addWidget(self.disclaimer)
        self.setMinimumWidth(0)

    def kind_color(self, kind):
        color = QtGui.QColor.fromRgbF(*COLORS[kind])
        # Retain the scientific hue with sufficient contrast on either host.
        if self.theme is not None:
            color = QtGui.QColor(_legible(color.name(), (self.theme.values["base"],)))
        return color

    def set_theme(self, theme):
        self.theme = theme
        v = theme.values
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet("""
          QWidget#iiInteractionMap {background:%(base)s; color:%(text)s;}
          QWidget#iiInteractionMap QLabel {background:transparent; color:%(muted)s; font-size:12px;}
          QWidget#iiInteractionMap QPushButton {font-size:12px; padding:3px 6px; min-height:20px;}
          QWidget#iiInteractionMap QGraphicsView {background:%(base)s; border:0;}
        """ % v)
        self.scene.setBackgroundBrush(QtGui.QColor(v["base"]))
        self._rebuild()
        self.legend.update()

    def set_rows(self, result, visible_indices):
        indices = list(dict.fromkeys(visible_indices))
        if result is self.result and indices == self.visible_indices:
            return
        same_run = result is self.result
        self.result, self.visible_indices = result, indices
        if not same_run:
            self._selected_pair = self._selected_index = self._highlighted_node = None
            self._selected_members = []
            self._manual_zoom = False
        self._rebuild()
        if not same_run:
            self.view.verticalScrollBar().setValue(0)

    def _rebuild(self):
        if self._building:
            return
        self._building = True
        try:
            if not self._manual_zoom:
                self.view.setHorizontalScrollBarPolicy(_QT.ScrollBarAlwaysOff)
                self.view.horizontalScrollBar().setValue(0)
            center = self.view.mapToScene(self.view.viewport().rect().center())
            self.scene.clear()
            self.node_items, self.pair_edges, self.pair_indices = {}, {}, {}
            rows = self.result["interactions"] if self.result is not None else []
            grouped = defaultdict(list)
            for index in self.visible_indices:
                if not 0 <= index < len(rows):
                    raise ValueError("二维图中的记录索引无效。")
                row = rows[index]
                grouped[(row["a_residue"], row["b_residue"])].append(index)
            self.pair_indices = dict(grouped)
            if self._selected_pair not in grouped:
                self._selected_pair = self._selected_index = None
                self._selected_members = []
            elif not self._as_pair:
                self._selected_members = [index for index in self._selected_members if index in grouped[self._selected_pair]]
                if self._selected_members:
                    if self._selected_index not in self._selected_members:
                        self._selected_index = min(self._selected_members, key=lambda i: (rows[i]["distance"], i))
                else:
                    self._selected_pair = self._selected_index = None
            self._build_graph(rows, grouped)
            counts = Counter(side for side, _residue in self.node_items)
            self.count_label.setText("A {} · B {}".format(counts["A"], counts["B"]) if grouped else "暂无接触")
            self.count_label.setToolTip("目标 A {} 个残基，目标 B {} 个残基；{} 对接触、{} 条记录。".format(
                counts["A"], counts["B"], len(grouped), len(self.visible_indices)))
            self.count_label.setAccessibleName(self.count_label.toolTip())
            for button in (self.fit_button, self.zoom_in, self.zoom_out):
                button.setEnabled(bool(grouped))
            self.legend.setFixedHeight(self.legend._layout_entries(max(40, self.legend.width()))[2])
            self.legend.setVisible(bool(grouped))
            self.status_legend.setVisible(bool(grouped))
            if self._manual_zoom:
                self.view.centerOn(center)
            else:
                self.view.resetTransform()
            self.legend.update()
        finally:
            self._building = False
        self._update_highlights()

    def _build_graph(self, rows, grouped):
        if self.theme is None:
            return
        values = self.theme.values
        width = max(290, self.view.viewport().width()-8)
        node_width = min(142, max(94, width*.31))
        column_x = (8, width-8-node_width)
        sides = [[residue for residue in sorted({p[side] for p in grouped})] for side in (0, 1)]
        # Barycentric ordering reduces crossings while retaining deterministic IDs.
        for _ in range(3):
            for side in (1, 0):
                ranks = {name: i for i, name in enumerate(sides[1-side])}
                scores = defaultdict(list)
                for pair in grouped:
                    scores[pair[side]].append(ranks[pair[1-side]])
                sides[side].sort(key=lambda name: (sum(scores[name])/len(scores[name]), name))
        count = max([len(side) for side in sides]+[1])
        graph_height = max(40, (count-1)*42)
        font = QtGui.QFont(self.font())
        font.setPixelSize(12)
        for side, names in enumerate(sides):
            heading = self.scene.addSimpleText("目标 " + ("A" if side == 0 else "B"), font)
            heading.setBrush(QtGui.QColor(values["side_a" if side == 0 else "side_b"]))
            heading.setPos(column_x[side]+4, 6)
            compact_counts = Counter(_short(name) for name in names)
            for order, residue in enumerate(names):
                caption = _short(residue)
                if compact_counts[caption] > 1:
                    model, segi, _chain, _label = residue.rsplit("/", 3)
                    caption = model + "/" + (segi + "/" if segi != "-" else "") + caption
                key = ("A" if side == 0 else "B", residue)
                item = _ResidueItem(self, key, caption, node_width)
                y = 38 + (graph_height/2 if len(names) == 1 else order*graph_height/max(1, len(names)-1))
                item.setPos(column_x[side], y)
                related = [pair for pair in grouped if pair[side] == residue]
                item.setToolTip(_tooltip(["目标 " + key[0], residue,
                                           "{} 对接触；点击高亮关联连线。".format(len(related))]))
                self.scene.addItem(item)
                self.node_items[key] = item
        for pair, indices in grouped.items():
            a, b = self.node_items["A", pair[0]], self.node_items["B", pair[1]]
            start = a.pos()+QtCore.QPointF(node_width, 15)
            end = b.pos()+QtCore.QPointF(0, 15)
            channels = defaultdict(list)
            for index in indices:
                row = rows[index]
                channels[(row["type"], row["status"])].append(index)
            edges = self.pair_edges[pair] = []
            for n, ((kind, status), members) in enumerate(sorted(channels.items(), key=lambda entry: (_ORDER[entry[0][0]], entry[0][1]))):
                offset = (n-(len(channels)-1)/2)*6
                left, right = start+QtCore.QPointF(0, offset), end+QtCore.QPointF(0, offset)
                middle = (left.x()+right.x())/2
                # Separate steep parallel channels along their normal too;
                # vertical offsets alone become indistinguishable on tall maps.
                normal = -1 if right.y() > left.y() else (1 if right.y() < left.y() else 0)
                span = right.x()-left.x()
                middle += normal*max(-span*.35, min(span*.35, offset*2))
                path = QtGui.QPainterPath(left)
                path.cubicTo(middle, left.y(), middle, right.y(), right.x(), right.y())
                edge = _ContactItem(self, pair, kind, status, members, path)
                label = ("候选" if status == "candidate" else "符合判据 · ") + _NAMES[kind]
                lines = [pair[0] + " ↔ " + pair[1], label + " · {} 条".format(len(members))]
                for index in members:
                    row = rows[index]
                    line = "{:.2f} Å".format(row["distance"])
                    if row["type"] == "water_bridge":
                        line += " · 桥接水 " + row["water_residue"]
                    if row.get("notes"):
                        line += " · " + row["notes"]
                    lines.append(line)
                lines.append("点击查看这类接触并在三维中定位；再次点击返回原视图。")
                edge.setToolTip(_tooltip(lines))
                self.scene.addItem(edge)
                edges.append(edge)
        if not grouped:
            empty = self.scene.addSimpleText("当前筛选没有可显示的接触。", font)
            empty.setBrush(QtGui.QColor(values["muted"]))
            empty.setPos(12, 40)
        self.scene.setSceneRect(0, 0, width, graph_height+86 if grouped else 110)

    def _update_highlights(self):
        if self._building:
            return
        selected = self._selected_pair
        relevant = set()
        if self._highlighted_node is not None:
            side, residue = self._highlighted_node
            relevant = {pair for pair in self.pair_indices if pair[0 if side == "A" else 1] == residue}
        elif selected is not None:
            relevant = {selected}
        for key, node in self.node_items.items():
            side, residue = key
            node.highlighted = key == self._highlighted_node or any(pair[0 if side == "A" else 1] == residue for pair in relevant)
            node.update()
        for pair, edges in self.pair_edges.items():
            for edge in edges:
                chosen = pair == selected and (self._as_pair or self._selected_index in edge.indices)
                edge.refresh(not relevant or pair in relevant, chosen)

    def highlight_node(self, key):
        if key not in self.node_items:
            return
        self._highlighted_node = None if self._highlighted_node == key else key
        self._update_highlights()

    def activate_pair(self, pair, toggle=True):
        if pair not in self.pair_indices:
            return False
        self._selected_pair, self._selected_index, self._as_pair = pair, None, True
        self._selected_members = list(self.pair_indices[pair])
        self._highlighted_node = None
        self._update_highlights()
        self.picked.emit(list(self.pair_indices[pair]), None, True, toggle)
        return True

    def activate_edge(self, edge):
        if edge not in self.pair_edges.get(edge.pair, []):
            return False
        self._selected_pair, self._as_pair = edge.pair, False
        self._selected_members = list(edge.indices)
        if self._selected_index not in edge.indices:
            self._selected_index = min(edge.indices, key=lambda i: (self.result["interactions"][i]["distance"], i))
        self._highlighted_node = None
        self._update_highlights()
        self.picked.emit(list(edge.indices), self._selected_index, False, True)
        return True

    def select_source(self, index, as_pair=False):
        if index not in self.visible_indices or self.result is None:
            return False
        row = self.result["interactions"][index]
        self._selected_pair = (row["a_residue"], row["b_residue"])
        self._selected_index = None if as_pair else index
        self._selected_members = list(self.pair_indices[self._selected_pair]) if as_pair else [index]
        self._as_pair = as_pair
        self._highlighted_node = None
        self._update_highlights()
        if self._selected_pair in self.pair_edges:
            edge = self.pair_edges[self._selected_pair][0]
            self.view.ensureVisible(edge.boundingRect().adjusted(-10, -10, 10, 10))
        return True

    def current_target(self):
        if self._selected_pair not in self.pair_indices:
            return [], None, False
        if not self._as_pair and self._selected_index is not None:
            return list(self._selected_members), self._selected_index, False
        return list(self.pair_indices[self._selected_pair]), None, True

    def step_selection(self, direction):
        pairs = sorted(self.pair_indices)
        if not pairs:
            return
        position = pairs.index(self._selected_pair) if self._selected_pair in pairs else (-1 if direction > 0 else 0)
        pair = pairs[(position+direction) % len(pairs)]
        self.activate_pair(pair, toggle=False)
        if self.pair_edges[pair]:
            self.view.ensureVisible(self.pair_edges[pair][0].boundingRect())

    def pair_point(self, pair):
        """Return an exposed line position for native hit-testing and navigation."""
        for edge in self.pair_edges.get(pair, []):
            for fraction in (.5, .35, .65, .2, .8):
                point = edge.path().pointAtPercent(fraction)
                hit = self.scene.itemAt(point, self.view.transform())
                if isinstance(hit, _ContactItem) and hit.pair == pair:
                    return point
        edges = self.pair_edges.get(pair, [])
        return edges[0].path().pointAtPercent(.5) if edges else QtCore.QPointF()

    def contact_point(self, source_index):
        """Return an exposed position on this source record's type/status line."""
        for edges in self.pair_edges.values():
            for edge in edges:
                if source_index not in edge.indices:
                    continue
                for fraction in (.5, .35, .65, .2, .8, .12, .88, .05, .95):
                    point = edge.path().pointAtPercent(fraction)
                    if self.scene.itemAt(point, self.view.transform()) is edge:
                        return point
                return edge.path().pointAtPercent(.5)
        return QtCore.QPointF()

    def _resize_scene(self):
        if self._building:
            return
        self.view.resetTransform()
        self._rebuild()

    def fit_width(self):
        self._manual_zoom = False
        self.view.setHorizontalScrollBarPolicy(_QT.ScrollBarAlwaysOff)
        self.view.resetTransform()
        self._rebuild()
        self.view.horizontalScrollBar().setValue(0)

    def zoom(self, factor):
        current = self.view.transform().m11()
        target = max(.7, min(2.5, current*factor))
        self._manual_zoom = True
        self.view.setHorizontalScrollBarPolicy(_QT.ScrollBarAsNeeded)
        self.view.scale(target/current, target/current)

    def export_image(self, path):
        """Export every visible pair, including legend and the topology caveat."""
        if self.theme is None or not self.pair_indices:
            raise ValueError("当前没有可导出的二维关系图。")
        bounds = self.scene.sceneRect()
        logical_width = max(480, bounds.width()+32)
        font = QtGui.QFont(self.font())
        font.setPixelSize(12)
        metric = QtGui.QFontMetrics(font)
        kinds = {edge.kind for edges in self.pair_edges.values() for edge in edges}
        entries, x, y = [], 16, 58
        for kind in COLORS:
            if kind not in kinds:
                continue
            size = metric.horizontalAdvance(_NAMES[kind])+49
            if x+size > logical_width-16:
                x, y = 16, y+22
            entries.append((kind, x, y, size))
            x += size
        header = y+50
        total_height = bounds.height()+header+16
        scale = 2
        if (max(logical_width, total_height)*scale > 16000
                or logical_width*total_height*scale*scale > 32000000):
            raise ValueError("二维图过大，超过 PNG 图片上限；请先缩小筛选范围后再导出。")
        image = QtGui.QImage(max(1, round(logical_width*scale)), max(1, round(total_height*scale)),
                             QtGui.QImage.Format_ARGB32_Premultiplied)
        if image.isNull():
            raise ValueError("二维图过大，无法创建图片；请先缩小筛选范围。")
        image.setText("Selection A", str(self.result.get("selection_a", "")))
        image.setText("Selection B", str(self.result.get("selection_b", "")))
        validation = self.result.get("source_validation", {})
        image.setText("Source status", validation.get("status", "unknown"))
        image.setText("Source validation reason", validation.get("reason", ""))
        image.setText("Description", _DISCLAIMER + " 仅包含当前筛选记录。")
        image.fill(QtGui.QColor(self.theme.values["base"]))
        painter = QtGui.QPainter(image)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setRenderHint(QtGui.QPainter.TextAntialiasing)
        painter.scale(scale, scale)
        font = QtGui.QFont(self.font())
        font.setPixelSize(14)
        font.setWeight(QtGui.QFont.DemiBold)
        painter.setFont(font)
        painter.setPen(QtGui.QColor(self.theme.values["text"]))
        title = ("旧快照 · " if validation.get("status") == "changed" else "") + "二维残基接触关系图 · {} 对 / {} 条".format(len(self.pair_indices), len(self.visible_indices))
        painter.drawText(QtCore.QRectF(16, 10, logical_width-32, 24), _QT.AlignLeft | _QT.AlignVCenter, title)
        font.setPixelSize(12)
        font.setWeight(QtGui.QFont.Normal)
        painter.setFont(font)
        painter.setPen(QtGui.QColor(self.theme.values["muted"]))
        painter.drawText(QtCore.QRectF(16, 34, logical_width-32, 20), _QT.AlignLeft | _QT.AlignVCenter, _DISCLAIMER)
        for kind, x, y, size in entries:
            painter.setPen(QtGui.QPen(self.kind_color(kind), 2))
            painter.drawLine(QtCore.QPointF(x, y+10), QtCore.QPointF(x+16, y+10))
            painter.setPen(QtGui.QColor(self.theme.values["muted"]))
            painter.drawText(QtCore.QRectF(x+23, y, size-23, 20), _QT.AlignLeft | _QT.AlignVCenter, _NAMES[kind])
        painter.drawText(QtCore.QRectF(16, header-23, logical_width-32, 20), _QT.AlignLeft | _QT.AlignVCenter,
                         "实线：符合判据　虚线：候选　·　仅包含当前筛选记录")
        # Preserve source units and readable type while centering narrow panels.
        hover_states = []
        for edges in self.pair_edges.values():
            for edge in edges:
                hover_states.append((edge, edge.hovered))
                edge.hovered = False
                edge.refresh(True, False)
        for node in self.node_items.values():
            node.highlighted = False
        try:
            self.scene.render(painter, QtCore.QRectF((logical_width-bounds.width())/2, header,
                                                    bounds.width(), bounds.height()), bounds)
        finally:
            for edge, hovered in hover_states:
                edge.hovered = hovered
            self._update_highlights()
        painter.end()
        return image.save(str(path), "PNG")
