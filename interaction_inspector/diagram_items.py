"""Interactive 2D chemical diagram scene items and graphics view."""

from html import escape
import math

from .diagram_window import EditDragViewMixin
from .qt_compat import QtCore, QtGui, QtWidgets
from .theme import _legible


_QT = QtCore.Qt
_ELEMENT_COLORS = {
    "N": "#4e8ef7", "O": "#e05a5a", "S": "#cfa72b", "P": "#d9822b",
    "F": "#46a868", "CL": "#46a868", "BR": "#b87a42", "I": "#a370cc",
    "B": "#c07d5b", "SE": "#cfa72b",
}


def _tooltip(lines):
    return "<div>" + "<br>".join(escape(str(line)) for line in lines) + "</div>"


def _short(key):
    fields = key.rsplit("/", 3)
    return ((fields[-2] + ":" if fields[-2] != "-" else "") + fields[-1].replace(" ", "")) if len(fields) == 4 else key


def _charge(atom):
    try:
        value = int(atom.get("formal_charge", 0))
    except (ValueError, TypeError):
        return ""
    return (str(abs(value)) if abs(value) > 1 else "") + ("+" if value > 0 else "−") if value else ""


class _AtomItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, atom, degree):
        super().__init__()
        self.owner, self.atom, self.degree = owner, atom, degree
        element = str(atom.get("elem", "?")).upper()
        self.label = element.title() if element != "C" or not degree or _charge(atom) else ""
        self.setZValue(4)
        self.setToolTip(_tooltip([
            atom.get("name", ""),
            "元素 " + element,
            "形式电荷 " + str(atom.get("formal_charge", 0)),
            str(atom["id"]),
        ]))

    def boundingRect(self):
        return QtCore.QRectF(-19, -13, 38, 26) if self.label else QtCore.QRectF(-5, -5, 10, 10)

    def paint(self, painter, option, widget=None):
        if not self.label:
            return
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        values = self.owner.theme.values
        element = str(self.atom.get("elem", "")).upper()
        color = _legible(_ELEMENT_COLORS.get(element, values["text"]), (values["base"],))
        font = QtGui.QFont(self.owner.font())
        font.setPixelSize(16)
        font.setWeight(QtGui.QFont.DemiBold)
        painter.setFont(font)
        width = QtGui.QFontMetricsF(font).horizontalAdvance(self.label)
        rect = QtCore.QRectF(-width / 2 - 2.5, -10, width + 5, 20)
        painter.setPen(_QT.NoPen)
        painter.setBrush(QtGui.QColor(values["base"]))
        painter.drawRoundedRect(rect, 5, 5)
        painter.setPen(QtGui.QColor(color))
        painter.drawText(rect, _QT.AlignCenter, self.label)
        charge = _charge(self.atom)
        if charge:
            font.setPixelSize(11)
            painter.setFont(font)
            painter.drawText(QtCore.QRectF(width / 2 + 1, -17, 22, 16), _QT.AlignLeft | _QT.AlignVCenter, charge)


class _BondItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, a, b, order):
        super().__init__()
        self.owner, self.a, self.b, self.order = owner, a, b, order
        self.setZValue(2)
        self.setToolTip("源结构键级：{}".format(order))

    def boundingRect(self):
        return QtCore.QRectF(self.a, self.b).normalized().adjusted(-9, -9, 9, 9)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        pen = QtGui.QPen(QtGui.QColor(self.owner.theme.values["text"]), 1.75)
        pen.setCapStyle(_QT.RoundCap)
        painter.setPen(pen)
        vector = self.b - self.a
        length = math.hypot(vector.x(), vector.y()) or 1.0
        normal = QtCore.QPointF(-vector.y() / length, vector.x() / length)
        try:
            order = float(self.order)
        except (ValueError, TypeError):
            order = 0
        if order == 2:
            offsets = (-2.6, 2.6)
        elif order == 3:
            offsets = (-4, 0, 4)
        else:
            offsets = (0,)
        if order not in (1, 2, 3, 4, 1.5):
            pen.setStyle(_QT.DotLine)
            painter.setPen(pen)
        for offset in offsets:
            painter.drawLine(self.a + normal * offset, self.b + normal * offset)
        if order in (4, 1.5):
            # Only explicitly supplied aromatic orders get an aromatic stroke.
            pen.setStyle(_QT.DashLine)
            pen.setWidthF(1.15)
            painter.setPen(pen)
            painter.drawLine(self.a + vector * 0.15 + normal * 4, self.b - vector * 0.15 + normal * 4)


class _ContactItem(QtWidgets.QGraphicsPathItem):
    def __init__(self, owner, pair, kind, status, indices, path):
        super().__init__(path)
        self.owner, self.pair, self.kind, self.status = owner, pair, kind, status
        self.indices, self.hovered = tuple(indices), False
        self.setZValue(0)
        self.setAcceptHoverEvents(True)
        self.setCursor(_QT.PointingHandCursor)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.refresh()

    def shape(self):
        stroke = QtGui.QPainterPathStroker()
        stroke.setWidth(9)
        return stroke.createStroke(self.path())

    def boundingRect(self):
        return super().boundingRect().adjusted(-6, -6, 6, 6)

    def refresh(self):
        chosen = (self.pair == self.owner._selected_pair
                  and (self.owner._as_pair or self.owner._selected_index in self.indices))
        color = self.owner.kind_color(self.kind)
        if self.owner._selected_pair is not None and not chosen:
            color.setAlpha(95)
        pen = QtGui.QPen(color, 2.8 if chosen or self.hovered else 1.6)
        pen.setStyle(_QT.DotLine if self.status == "candidate" else _QT.DashLine)
        pen.setCapStyle(_QT.RoundCap)
        self.setPen(pen)
        self.setZValue(1 if chosen or self.hovered else 0)

    def hoverEnterEvent(self, event):
        self.hovered = True
        self.refresh()
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self.hovered = False
        self.refresh()
        super().hoverLeaveEvent(event)

    def mousePressEvent(self, event):
        self._pressed = QtCore.QPointF(event.scenePos())
        event.accept()

    def mouseReleaseEvent(self, event):
        if (event.scenePos() - getattr(self, "_pressed", event.scenePos())).manhattanLength() < 6:
            self.owner.activate_edge(self)
        event.accept()


class _ResidueItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, pair, caption, details, width=112):
        super().__init__()
        self.owner, self.pair, self.caption, self.details = owner, pair, caption, details
        self.bounds = QtCore.QRectF(0, 0, width, 44)
        self.setZValue(5)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setCursor(_QT.PointingHandCursor)

    def boundingRect(self):
        return self.bounds.adjusted(-1, -1, 1, 1)

    def paint(self, painter, option, widget=None):
        values = self.owner.theme.values
        selected = self.owner._selected_pair == self.pair
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setPen(QtGui.QPen(QtGui.QColor(values["accent"] if selected else values["border"]), 1.2 if selected else 1.0))
        painter.setBrush(QtGui.QColor(values["selected"] if selected else values["surface"]))
        painter.drawRoundedRect(self.bounds, 6, 6)
        font = QtGui.QFont(self.owner.font())
        font.setPixelSize(13)
        font.setWeight(QtGui.QFont.DemiBold)
        painter.setFont(font)
        painter.setPen(QtGui.QColor(values["select_ink"] if selected else values["text"]))
        metric = QtGui.QFontMetrics(font)
        from .i18n import tr
        caption = metric.elidedText(tr(self.caption), _QT.ElideMiddle, round(self.bounds.width()) - 14)
        painter.drawText(self.bounds.adjusted(7, 2, -7, -20), _QT.AlignCenter, caption)
        font.setPixelSize(11)
        font.setWeight(QtGui.QFont.Normal)
        painter.setFont(font)
        painter.setPen(QtGui.QColor(values["muted"]))
        details = QtGui.QFontMetrics(font).elidedText(tr(self.details), _QT.ElideRight, round(self.bounds.width()) - 12)
        painter.drawText(self.bounds.adjusted(6, 22, -6, -3), _QT.AlignCenter, details)

    def mousePressEvent(self, event):
        event.accept()

    def mouseReleaseEvent(self, event):
        if self.bounds.contains(event.pos()):
            self.owner.activate_pair(self.pair)
        event.accept()


class _DiagramView(EditDragViewMixin, QtWidgets.QGraphicsView):
    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self._last_interactive_click = QtCore.QElapsedTimer()
        self.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        self.setDragMode(QtWidgets.QGraphicsView.ScrollHandDrag)
        self.setTransformationAnchor(QtWidgets.QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QtWidgets.QGraphicsView.AnchorViewCenter)
        self.setAccessibleName("配体二维化学相互作用图")
        self.setAccessibleDescription("点击接触联动三维；双击空白处打开独立窗口。Ctrl 加滚轮缩放，拖动平移。")

    def _interactive_at(self, position):
        item = self.itemAt(position)
        edges = [edge for values in self.owner.pair_edges.values() for edge in values]
        while item is not None:
            if (item.flags() & (QtWidgets.QGraphicsItem.ItemIsSelectable | QtWidgets.QGraphicsItem.ItemIsMovable)
                    or item in edges or isinstance(item, _ResidueItem) or item.data(0) in (
                    "peptide_number", "peptide_index", "peptide_detail")):
                return True
            item = item.parentItem()
        return False

    def mousePressEvent(self, event):
        if self._interactive_at(event.pos()):
            self._last_interactive_click.start()
        super().mousePressEvent(event)

    def mouseDoubleClickEvent(self, event):
        if self.owner.edit_drag_available():
            self.owner.drag_mouse_press(self, event)
            event.accept()
            return
        recent = (self._last_interactive_click.isValid() and self._last_interactive_click.elapsed()
                  <= QtWidgets.QApplication.doubleClickInterval() + 100)
        if recent or self._interactive_at(event.pos()):
            event.accept()
        elif event.button() == _QT.LeftButton and self.owner.has_diagram():
            QtCore.QTimer.singleShot(0, self.owner.enlarge_diagram)
            event.accept()
        else:
            super().mouseDoubleClickEvent(event)

    def wheelEvent(self, event):
        if event.modifiers() & _QT.ControlModifier:
            self.owner.zoom(1.2 if event.angleDelta().y() > 0 else 1 / 1.2)
            event.accept()
        else:
            super().wheelEvent(event)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not self.owner._manual_zoom and not self.owner.has_active_drag():
            self.owner._fit_timer.start(0)

    def drawForeground(self, painter, rect):
        super().drawForeground(painter, rect)
        from .diagram_window import draw_edit_canvas
        draw_edit_canvas(self, painter, rect, self.owner)

    def keyPressEvent(self, event):
        if event.key() in (_QT.Key_Down, _QT.Key_Right, _QT.Key_Up, _QT.Key_Left):
            self.owner.step_selection(1 if event.key() in (_QT.Key_Down, _QT.Key_Right) else -1)
        elif event.key() in (_QT.Key_Return, _QT.Key_Enter, _QT.Key_Space):
            if not event.isAutoRepeat():
                members, index, as_pair = self.owner.current_target()
                if members:
                    self.owner.picked.emit(members, index, as_pair, True)
        elif event.key() in (_QT.Key_Equal, _QT.Key_Plus):
            self.owner.zoom(1.2)
        elif event.key() == _QT.Key_Minus:
            self.owner.zoom(1 / 1.2)
        elif event.key() == _QT.Key_0:
            self.owner.fit_width()
        else:
            super().keyPressEvent(event)
            return
        event.accept()
