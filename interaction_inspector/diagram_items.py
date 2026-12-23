"""Interactive 2D chemical diagram scene items and graphics view."""

from .diagram_window import EditDragViewMixin
from .qt_compat import QtCore, QtGui, QtWidgets


_QT = QtCore.Qt


def _short(key):
    fields = key.rsplit("/", 3)
    return ((fields[-2] + ":" if fields[-2] != "-" else "") + fields[-1].replace(" ", "")) if len(fields) == 4 else key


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
