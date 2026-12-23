"""Plugin-local, scale-independent line indicators for native Qt controls."""

import weakref

from .qt_compat import QtCore, QtGui, QtWidgets


def paint_chevron(painter, rect, direction, color):
    if QtCore.QRectF(rect).isEmpty():
        return
    center = QtCore.QRectF(rect).center()
    if direction == "down":
        points = ((-4, -2), (0, 2), (4, -2))
    elif direction == "up":
        points = ((-4, 2), (0, -2), (4, 2))
    elif direction == "left":
        points = ((2, -4), (-2, 0), (2, 4))
    else:
        points = ((-2, -4), (2, 0), (-2, 4))
    painter.save()
    painter.setRenderHint(QtGui.QPainter.Antialiasing)
    pen = QtGui.QPen(color, 1.5)
    pen.setCapStyle(QtCore.Qt.RoundCap)
    pen.setJoinStyle(QtCore.Qt.RoundJoin)
    painter.setPen(pen)
    painter.setBrush(QtCore.Qt.NoBrush)
    polyline = QtGui.QPolygonF([center + QtCore.QPointF(x, y) for x, y in points])
    painter.drawPolyline(polyline)
    painter.restore()


def _indicator_color(option, enabled=True, role=QtGui.QPalette.ButtonText):
    color = option.palette.color(QtGui.QPalette.Active if enabled else QtGui.QPalette.Disabled,role)
    if not enabled and color == option.palette.color(QtGui.QPalette.Active,role):
        # A parent's `color:` QSS can flatten every palette group to the same
        # ink. Keep unavailable steps visibly disabled in that case as well.
        background = option.palette.color(QtGui.QPalette.Base)
        color = QtGui.QColor(*(round(a+(b-a)*.45)
                              for a,b in zip(color.getRgb()[:3],background.getRgb()[:3])))
    return color


class TargetComboBox(QtWidgets.QComboBox):
    """Paint the editable target selector's mark independently of QSS images."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setProperty("hideMenuIndicator", True)
        self.setProperty("selectorChrome", True)

    def indicator_rect(self):
        option = QtWidgets.QStyleOptionComboBox()
        self.initStyleOption(option)
        return self.style().subControlRect(QtWidgets.QStyle.CC_ComboBox, option,
                                          QtWidgets.QStyle.SC_ComboBoxArrow, self)

    def paintEvent(self, event):
        option = QtWidgets.QStyleOptionComboBox()
        self.initStyleOption(option)
        rect = self.style().subControlRect(QtWidgets.QStyle.CC_ComboBox, option,
                                          QtWidgets.QStyle.SC_ComboBoxArrow, self)
        # QStyleSheetStyle can paint its own native arrow without forwarding
        # PE_IndicatorArrowDown to ChevronStyle. Suppress only that subcontrol;
        # Qt still owns the frame, label, popup hit area and editable line edit.
        option.subControls &= ~QtWidgets.QStyle.SC_ComboBoxArrow
        painter = QtWidgets.QStylePainter(self)
        painter.drawComplexControl(QtWidgets.QStyle.CC_ComboBox, option)
        painter.drawControl(QtWidgets.QStyle.CE_ComboBoxLabel, option)
        paint_chevron(painter, rect, "down", _indicator_color(option,self.isEnabled()))


class _ChevronSpinBoxMixin:
    """Paint line indicators independently of native and nested QSS arrows.

    The native spin box keeps its original subcontrol geometry and all input
    handling. Only the arrow painting is shared with the target selectors.
    """

    def indicator_rects(self):
        option = QtWidgets.QStyleOptionSpinBox()
        self.initStyleOption(option)
        return {direction: self.style().subControlRect(QtWidgets.QStyle.CC_SpinBox,
                    option, control, self)
                for direction, control in (('up',QtWidgets.QStyle.SC_SpinBoxUp),
                                           ('down',QtWidgets.QStyle.SC_SpinBoxDown))}

    def paintEvent(self, event):
        option = QtWidgets.QStyleOptionSpinBox()
        self.initStyleOption(option)
        rects = self.indicator_rects()
        option.subControls &= ~(QtWidgets.QStyle.SC_SpinBoxUp | QtWidgets.QStyle.SC_SpinBoxDown)
        painter = QtWidgets.QStylePainter(self)
        painter.drawComplexControl(QtWidgets.QStyle.CC_SpinBox, option)
        if self.buttonSymbols() == QtWidgets.QAbstractSpinBox.NoButtons:
            return
        for direction, flag in (('up',QtWidgets.QAbstractSpinBox.StepUpEnabled),
                                ('down',QtWidgets.QAbstractSpinBox.StepDownEnabled)):
            paint_chevron(painter, rects[direction], direction,
                          _indicator_color(option,bool(self.isEnabled() and option.stepEnabled & flag)))


class ChevronSpinBox(_ChevronSpinBoxMixin, QtWidgets.QSpinBox):
    """Native integer input with the plugin's two line chevrons."""


class ChevronDoubleSpinBox(_ChevronSpinBoxMixin, QtWidgets.QDoubleSpinBox):
    """Native decimal input with the plugin's two line chevrons."""


class ActionButton(QtWidgets.QPushButton):
    """Keep the complete action label centered, including an optional menu mark.

    Qt's push-button label reserves platform-dependent menu-indicator space.
    Painting only the label here keeps the same spacing at every display scale,
    while QPushButton still owns activation, menus, accessibility and focus.
    """

    def __init__(self, text, parent=None):
        super().__init__(text, parent)
        self.setProperty("hideMenuIndicator", True)

    def _label_flags(self):
        flags = QtCore.Qt.AlignCenter | QtCore.Qt.TextShowMnemonic
        if not self.style().styleHint(QtWidgets.QStyle.SH_UnderlineShortcut, None, self):
            flags |= QtCore.Qt.TextHideMnemonic
        return flags

    def content_rects(self):
        """Return the logical-pixel rectangles used to paint the centered label."""
        metrics = self.fontMetrics()
        text_width = metrics.size(QtCore.Qt.TextShowMnemonic, self.text()).width()
        text_height = metrics.height()
        icon_size = self.iconSize() if not self.icon().isNull() else QtCore.QSize(0, 0)
        has_text, has_icon, has_menu = bool(self.text()), not self.icon().isNull(), self.menu() is not None
        icon_gap = 6 if has_icon and has_text else 0
        menu_gap = 12 if has_menu and (has_icon or has_text) else 0
        width = text_width + icon_size.width() + icon_gap + menu_gap + (8 if has_menu else 0)
        height = max(text_height, icon_size.height(), 4 if has_menu else 0)
        center = QtCore.QRectF(self.rect()).center()
        x = center.x() - width / 2
        result = {"content": QtCore.QRectF(x, center.y() - height / 2, width, height)}
        if has_icon:
            result["icon"] = QtCore.QRectF(x, center.y() - icon_size.height() / 2,
                                          icon_size.width(), icon_size.height())
            x += icon_size.width() + icon_gap
        if has_text:
            result["text"] = QtCore.QRectF(x, center.y() - text_height / 2, text_width, text_height)
            x += text_width
        if has_menu:
            result["chevron"] = QtCore.QRectF(x + menu_gap, center.y() - 2, 8, 4)
        if self.layoutDirection() == QtCore.Qt.RightToLeft:
            for key in ("text", "icon", "chevron"):
                if key in result:
                    rect = result[key]
                    rect.moveLeft(self.width() - rect.right())
        return result

    def paintEvent(self, event):
        option = QtWidgets.QStyleOptionButton()
        self.initStyleOption(option)
        painter = QtWidgets.QStylePainter(self)
        # Draw the existing QSS surface without a second native arrow or label.
        option.features &= ~QtWidgets.QStyleOptionButton.HasMenu
        self.style().drawControl(QtWidgets.QStyle.CE_PushButtonBevel, option, painter, self)
        rects = self.content_rects()
        group = QtGui.QPalette.Active if self.isEnabled() else QtGui.QPalette.Disabled
        color = option.palette.color(group, QtGui.QPalette.ButtonText)
        painter.setFont(self.font())
        painter.setPen(color)
        if "icon" in rects:
            mode = QtGui.QIcon.Normal if self.isEnabled() else QtGui.QIcon.Disabled
            state = QtGui.QIcon.On if self.isChecked() else QtGui.QIcon.Off
            if self.property("monochromeIcon"):
                # Recolor a symbolic icon together with its text and chevron;
                # the disabled QIcon generator otherwise uses a different gray.
                ratio = self.devicePixelRatioF()
                size = self.iconSize()
                symbol = QtGui.QPixmap(round(size.width() * ratio), round(size.height() * ratio))
                symbol.setDevicePixelRatio(ratio)
                symbol.fill(QtCore.Qt.transparent)
                ink = QtGui.QPainter(symbol)
                self.icon().paint(ink, QtCore.QRect(QtCore.QPoint(), size), QtCore.Qt.AlignCenter, mode, state)
                ink.setCompositionMode(QtGui.QPainter.CompositionMode_SourceIn)
                ink.fillRect(QtCore.QRect(QtCore.QPoint(), size), color)
                ink.end()
                painter.drawPixmap(rects["icon"].topLeft(), symbol)
            else:
                self.icon().paint(painter, rects["icon"].toRect(), QtCore.Qt.AlignCenter, mode, state)
        if "text" in rects:
            painter.drawText(rects["text"], self._label_flags(), self.text())
        if "chevron" in rects:
            paint_chevron(painter, rects["chevron"], "down", color)
        if option.state & QtWidgets.QStyle.State_HasFocus:
            focus = QtWidgets.QStyleOptionFocusRect()
            focus.initFrom(self)
            focus.rect = self.rect().adjusted(3, 3, -3, -3)
            focus.backgroundColor = option.palette.color(group, QtGui.QPalette.Button)
            self.style().drawPrimitive(QtWidgets.QStyle.PE_FrameFocusRect, focus, painter, self)


class ChevronStyle(QtWidgets.QProxyStyle):
    """Own a platform-style clone and replace only directional indicators."""

    _arrows = {
        QtWidgets.QStyle.PE_IndicatorArrowDown: "down",
        QtWidgets.QStyle.PE_IndicatorArrowUp: "up",
        QtWidgets.QStyle.PE_IndicatorArrowLeft: "left",
        QtWidgets.QStyle.PE_IndicatorArrowRight: "right",
        QtWidgets.QStyle.PE_IndicatorSpinDown: "down",
        QtWidgets.QStyle.PE_IndicatorSpinUp: "up",
    }

    def __init__(self, parent=None):
        # Use an owned Qt style instead of consulting the application style lazily.
        super().__init__(QtWidgets.QStyleFactory.create("Fusion"))
        self.setParent(parent)

    def pixelMetric(self, metric, option=None, widget=None):
        if metric == QtWidgets.QStyle.PM_MenuButtonIndicator:
            return 14
        if metric in (QtWidgets.QStyle.PM_SmallIconSize,
                      QtWidgets.QStyle.PM_IndicatorWidth,
                      QtWidgets.QStyle.PM_IndicatorHeight):
            return 16
        return super().pixelMetric(metric, option, widget)

    def _color(self, option, widget, selected=False):
        group = QtGui.QPalette.Active if option.state & QtWidgets.QStyle.State_Enabled else QtGui.QPalette.Disabled
        role = QtGui.QPalette.HighlightedText if selected else QtGui.QPalette.ButtonText
        if isinstance(widget, QtWidgets.QMenu):
            role = QtGui.QPalette.HighlightedText if selected else QtGui.QPalette.WindowText
        return option.palette.color(group, role)

    def drawPrimitive(self, element, option, painter, widget=None):
        if element in (QtWidgets.QStyle.PE_IndicatorCheckBox,
                       QtWidgets.QStyle.PE_IndicatorItemViewItemCheck):
            rect = QtCore.QRectF(option.rect).adjusted(0.5, 0.5, -0.5, -0.5)
            side = min(rect.width(), rect.height())
            box = QtCore.QRectF(rect.center().x() - side / 2.0,
                                rect.center().y() - side / 2.0, side, side)
            checked = bool(option.state & QtWidgets.QStyle.State_On)
            indeterminate = bool(option.state & QtWidgets.QStyle.State_NoChange)
            enabled = bool(option.state & QtWidgets.QStyle.State_Enabled)
            hovered = bool(option.state & QtWidgets.QStyle.State_MouseOver)
            base_color = option.palette.color(QtGui.QPalette.Window)
            dark = base_color.lightness() < 128
            primary = QtGui.QColor("#3394f0" if hovered else "#1f85e5") if dark else QtGui.QColor("#0550ae" if hovered else "#0969da")
            if not enabled:
                primary = option.palette.color(QtGui.QPalette.Disabled, QtGui.QPalette.ButtonText)
            painter.save()
            painter.setRenderHint(QtGui.QPainter.Antialiasing)
            if checked or indeterminate:
                painter.setPen(QtCore.Qt.NoPen)
                painter.setBrush(primary)
                painter.drawRoundedRect(box, 4.0, 4.0)
                check_pen = QtGui.QPen(QtGui.QColor("#ffffff"), 1.8)
                check_pen.setCapStyle(QtCore.Qt.RoundCap)
                check_pen.setJoinStyle(QtCore.Qt.RoundJoin)
                painter.setPen(check_pen)
                if indeterminate:
                    cy = box.center().y()
                    painter.drawLine(QtCore.QPointF(box.left() + side * 0.25, cy),
                                     QtCore.QPointF(box.right() - side * 0.25, cy))
                else:
                    pts = QtGui.QPolygonF([
                        QtCore.QPointF(box.left() + side * 0.24, box.top() + side * 0.52),
                        QtCore.QPointF(box.left() + side * 0.43, box.top() + side * 0.72),
                        QtCore.QPointF(box.left() + side * 0.78, box.top() + side * 0.30),
                    ])
                    painter.drawPolyline(pts)
            else:
                fill = option.palette.color(QtGui.QPalette.AlternateBase if enabled else QtGui.QPalette.Window)
                if hovered and enabled:
                    border = primary
                else:
                    text_c = option.palette.color(
                        QtGui.QPalette.Active if enabled else QtGui.QPalette.Disabled,
                        QtGui.QPalette.WindowText,
                    )
                    weight = 0.34 if enabled else 0.22
                    border = QtGui.QColor(
                        round(base_color.red() + (text_c.red() - base_color.red()) * weight),
                        round(base_color.green() + (text_c.green() - base_color.green()) * weight),
                        round(base_color.blue() + (text_c.blue() - base_color.blue()) * weight),
                    )
                painter.setPen(QtGui.QPen(border, 1.2))
                painter.setBrush(fill)
                painter.drawRoundedRect(box, 4.0, 4.0)
            painter.restore()
            return
        direction = self._arrows.get(element)
        if direction is not None:
            if widget is not None and widget.property("hideMenuIndicator"):
                return
            selected = bool(option.state & QtWidgets.QStyle.State_Selected)
            rect = QtCore.QRectF(option.rect)
            if isinstance(widget, QtWidgets.QToolButton) and widget.menu() is not None:
                rect.moveCenter(QtCore.QPointF(rect.center().x(), QtCore.QRectF(widget.rect()).center().y()))
            paint_chevron(painter, rect, direction, self._color(option, widget, selected))
            return
        super().drawPrimitive(element, option, painter, widget)

    def drawControl(self, element, option, painter, widget=None):
        # The native Windows menu renderer can draw its submenu triangle without
        # calling PE_IndicatorArrowRight, so reserve and paint that mark explicitly.
        if element == QtWidgets.QStyle.CE_MenuItem and option.menuItemType == QtWidgets.QStyleOptionMenuItem.SubMenu:
            label = QtWidgets.QStyleOptionMenuItem(option)
            label.menuItemType = QtWidgets.QStyleOptionMenuItem.Normal
            super().drawControl(element, label, painter, widget)
            indicator = QtCore.QRect(option.rect.right() - 20, option.rect.center().y() - 7, 14, 14)
            direction = "right"
            if option.direction == QtCore.Qt.RightToLeft:
                indicator.moveLeft(option.rect.left() + 6)
                direction = "left"
            selected = bool(option.state & QtWidgets.QStyle.State_Selected)
            paint_chevron(painter, indicator, direction, self._color(option, widget, selected))
            return
        super().drawControl(element, option, painter, widget)


class _ControlStyleController(QtCore.QObject):
    def __init__(self, panel):
        super().__init__(panel)
        self.panel = panel
        application = QtWidgets.QApplication.instance()
        # Dock-title controls can outlive the panel. Their style must do so too.
        style = getattr(application, "_interaction_inspector_control_style", None)
        if style is None:
            style = ChevronStyle(application)
            application._interaction_inspector_control_style = style
        self.style = style
        self._widgets = weakref.WeakSet()
        self._installed = weakref.WeakSet()
        self._active = True
        panel.destroyed.connect(self._cleanup)
        self._attach_subtree(panel)
        self._sync_dock_title()

    def _belongs(self, widget):
        parent = self.panel.parentWidget()
        title = parent.titleBarWidget() if isinstance(parent, QtWidgets.QDockWidget) else None
        current = widget
        while current is not None:
            if current is self.panel or current is title:
                return True
            current = current.parentWidget()
        return False

    def _apply(self, widget):
        controls = (QtWidgets.QAbstractButton, QtWidgets.QComboBox, QtWidgets.QAbstractSpinBox,
                    QtWidgets.QMenu, QtWidgets.QLineEdit)
        if isinstance(widget, controls) and widget not in self._widgets:
            self._widgets.add(widget)
            widget.setStyle(self.style)

    def _attach_subtree(self, root, apply_style=True):
        if root is None or not self._active:
            return
        stack = [root]
        while stack:
            cur = stack.pop()
            if not isinstance(cur, QtWidgets.QWidget):
                continue
            if apply_style:
                self._apply(cur)
            if cur not in self._installed:
                try:
                    cur.installEventFilter(self)
                    self._installed.add(cur)
                except RuntimeError:
                    continue
            if isinstance(cur, (QtWidgets.QPushButton, QtWidgets.QToolButton)):
                try:
                    menu = cur.menu()
                    if menu is not None:
                        stack.append(menu)
                except RuntimeError:
                    pass
            try:
                for ch in cur.children():
                    if isinstance(ch, QtWidgets.QWidget):
                        stack.append(ch)
            except RuntimeError:
                pass

    def _sync_dock_title(self):
        try:
            parent = self.panel.parentWidget()
        except RuntimeError:
            return
        title = parent.titleBarWidget() if isinstance(parent, QtWidgets.QDockWidget) else None
        if title is not None:
            self._attach_subtree(title)

    def eventFilter(self, watched, event):
        if not self._active:
            return False
        etype = event.type()
        if etype == QtCore.QEvent.ChildAdded:
            child = event.child()
            if isinstance(child, QtWidgets.QWidget) and self._belongs(watched):
                self._attach_subtree(child, apply_style=False)
        elif etype == QtCore.QEvent.ParentChange:
            if watched is self.panel:
                self._sync_dock_title()
            elif isinstance(watched, QtWidgets.QWidget) and self._belongs(watched):
                self._attach_subtree(watched)
        elif etype in (QtCore.QEvent.Polish, QtCore.QEvent.Show):
            if isinstance(watched, QtWidgets.QWidget) and self._belongs(watched):
                self._apply(watched)
        return False

    def _cleanup(self):
        self._active = False
        for obj in list(self._installed):
            try:
                obj.removeEventFilter(self)
            except RuntimeError:
                pass
        self._installed.clear()
        self._widgets.clear()


def install_control_style(panel):
    return _ControlStyleController(panel)


def line_icon(name, color, size=16):
    """Draw small return/export pictograms at common display scales."""
    icon = QtGui.QIcon()
    for ratio in (1, 1.5, 2, 3):
        pixmap = QtGui.QPixmap(round(size * ratio), round(size * ratio))
        pixmap.setDevicePixelRatio(ratio)
        pixmap.fill(QtCore.Qt.transparent)
        painter = QtGui.QPainter(pixmap)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.scale(size / 16, size / 16)
        pen = QtGui.QPen(QtGui.QColor(color), 1.5)
        pen.setCapStyle(QtCore.Qt.RoundCap)
        pen.setJoinStyle(QtCore.Qt.RoundJoin)
        painter.setPen(pen)
        painter.setBrush(QtCore.Qt.NoBrush)
        path = QtGui.QPainterPath()
        if name == "return":
            path.moveTo(5.5, 3.5)
            path.lineTo(2.5, 6.5)
            path.lineTo(5.5, 9.5)
            path.moveTo(3, 6.5)
            path.lineTo(9, 6.5)
            path.quadTo(13, 6.5, 13, 10)
            path.quadTo(13, 13, 9.5, 13)
            path.lineTo(6.5, 13)
        elif name == "back":
            path.moveTo(13, 8)
            path.lineTo(3, 8)
            path.moveTo(7, 4)
            path.lineTo(3, 8)
            path.lineTo(7, 12)
        elif name == "export":
            path.moveTo(8, 2.5)
            path.lineTo(8, 10)
            path.moveTo(4.5, 6.5)
            path.lineTo(8, 10)
            path.lineTo(11.5, 6.5)
            path.moveTo(3, 10)
            path.lineTo(3, 13)
            path.lineTo(13, 13)
            path.lineTo(13, 10)
        elif name == "more":
            painter.setPen(QtCore.Qt.NoPen)
            painter.setBrush(QtGui.QColor(color))
            for cx in (3.5, 8.0, 12.5):
                painter.drawEllipse(QtCore.QPointF(cx, 8.0), 1.35, 1.35)
        elif name == "close":
            path.moveTo(4.2, 4.2)
            path.lineTo(11.8, 11.8)
            path.moveTo(11.8, 4.2)
            path.lineTo(4.2, 11.8)
        elif name == "float":
            path.addRoundedRect(QtCore.QRectF(3.0, 5.2, 7.8, 7.8), 1.5, 1.5)
            path.moveTo(7.8, 3.0)
            path.lineTo(13.0, 3.0)
            path.lineTo(13.0, 8.2)
            path.moveTo(13.0, 3.0)
            path.lineTo(8.2, 7.8)
        elif name == "dock":
            path.addRoundedRect(QtCore.QRectF(2.8, 3.2, 10.4, 9.6), 1.5, 1.5)
            path.moveTo(9.2, 3.4)
            path.lineTo(9.2, 12.6)
        elif name == "project":
            path.moveTo(2.4, 4.8)
            path.quadTo(2.4, 3.5, 3.7, 3.5)
            path.lineTo(6.5, 3.5)
            path.lineTo(7.9, 5.0)
            path.lineTo(12.3, 5.0)
            path.quadTo(13.6, 5.0, 13.6, 6.3)
            path.lineTo(13.6, 11.7)
            path.quadTo(13.6, 13.0, 12.3, 13.0)
            path.lineTo(3.7, 13.0)
            path.quadTo(2.4, 13.0, 2.4, 11.7)
            path.closeSubpath()
        elif name == "settings":
            path.addEllipse(QtCore.QPointF(8.0, 8.0), 2.3, 2.3)
            for x1, y1, x2, y2 in (
                (8.0, 2.2, 8.0, 4.0), (8.0, 12.0, 8.0, 13.8),
                (2.2, 8.0, 4.0, 8.0), (12.0, 8.0, 13.8, 8.0),
                (3.9, 3.9, 5.2, 5.2), (10.8, 10.8, 12.1, 12.1),
                (12.1, 3.9, 10.8, 5.2), (5.2, 10.8, 3.9, 12.1),
            ):
                path.moveTo(x1, y1)
                path.lineTo(x2, y2)
        elif name == "compare":
            path.addRoundedRect(QtCore.QRectF(2.2, 3.0, 4.8, 10.0), 1.2, 1.2)
            path.addRoundedRect(QtCore.QRectF(9.0, 3.0, 4.8, 10.0), 1.2, 1.2)
            path.moveTo(7.0, 8.0)
            path.lineTo(9.0, 8.0)
        elif name == "ensemble":
            path.moveTo(2.2, 12.8)
            path.lineTo(13.8, 12.8)
            path.moveTo(3.0, 10.2)
            path.lineTo(6.0, 6.6)
            path.lineTo(9.0, 8.6)
            path.lineTo(13.0, 3.6)
        elif name == "area":
            poly = QtGui.QPolygonF([
                QtCore.QPointF(8.0, 2.3), QtCore.QPointF(13.0, 5.15),
                QtCore.QPointF(13.0, 10.85), QtCore.QPointF(8.0, 13.7),
                QtCore.QPointF(3.0, 10.85), QtCore.QPointF(3.0, 5.15),
                QtCore.QPointF(8.0, 2.3),
            ])
            path.addPolygon(poly)
        elif name == "warning":
            path.moveTo(8.0, 2.8)
            path.lineTo(13.6, 12.8)
            path.lineTo(2.4, 12.8)
            path.closeSubpath()
            path.moveTo(8.0, 6.4)
            path.lineTo(8.0, 9.4)
            path.moveTo(8.0, 11.1)
            path.lineTo(8.0, 11.3)
        elif name == "filter":
            path.moveTo(2.4, 3.4)
            path.lineTo(13.6, 3.4)
            path.lineTo(9.4, 8.2)
            path.lineTo(9.4, 12.8)
            path.lineTo(6.6, 11.4)
            path.lineTo(6.6, 8.2)
            path.closeSubpath()
        elif name == "locate":
            path.addEllipse(QtCore.QPointF(8.0, 8.0), 4.0, 4.0)
            path.moveTo(8.0, 2.2)
            path.lineTo(8.0, 4.2)
            path.moveTo(8.0, 11.8)
            path.lineTo(8.0, 13.8)
            path.moveTo(2.2, 8.0)
            path.lineTo(4.2, 8.0)
            path.moveTo(11.8, 8.0)
            path.lineTo(13.8, 8.0)
        elif name == "popout":
            path.addRoundedRect(QtCore.QRectF(2.6, 5.2, 7.6, 8.0), 1.4, 1.4)
            path.moveTo(8.2, 2.8)
            path.lineTo(13.2, 2.8)
            path.lineTo(13.2, 7.8)
            path.moveTo(13.2, 2.8)
            path.lineTo(7.8, 8.2)
        elif name == "tools":
            path.addRoundedRect(QtCore.QRectF(2.5, 2.5, 4.5, 4.5), 1.0, 1.0)
            path.addRoundedRect(QtCore.QRectF(9.0, 2.5, 4.5, 4.5), 1.0, 1.0)
            path.addRoundedRect(QtCore.QRectF(2.5, 9.0, 4.5, 4.5), 1.0, 1.0)
            path.addRoundedRect(QtCore.QRectF(9.0, 9.0, 4.5, 4.5), 1.0, 1.0)
        elif name == "stage":
            path.addRoundedRect(QtCore.QRectF(2.4, 3.2, 11.2, 8.2), 1.4, 1.4)
            path.moveTo(5.6, 13.4)
            path.lineTo(10.4, 13.4)
            path.moveTo(8.0, 11.4)
            path.lineTo(8.0, 13.4)
        else:
            painter.end()
            raise ValueError("不支持的线形图标：" + str(name))
        if not path.isEmpty():
            painter.drawPath(path)
        painter.end()
        icon.addPixmap(pixmap)
    return icon


class DiagramBackButton(ActionButton):
    """The same explicit overview action in the dock and diagram window."""

    def __init__(self, parent=None):
        super().__init__("返回全部接触", parent)
        self.setObjectName("iiDiagramBack")
        self.setProperty("monochromeIcon", True)
        self.setIconSize(QtCore.QSize(15, 15))
        self.setAutoDefault(False)
        self.setDefault(False)
        self.setAccessibleName("返回全部接触总览")
        self.setToolTip("返回当前筛选的全部接触，并恢复进入详情前的取景。快捷键：Alt＋←。")
        self.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)

    def apply_theme(self, theme):
        self.setIcon(line_icon("back", theme.values["select_ink"]))
        self.setStyleSheet("""
          QPushButton#iiDiagramBack {background:%(selected)s;color:%(select_ink)s;
            border:1px solid %(accent)s;border-radius:6px;padding:0 10px;
            min-height:24px;max-height:24px;font-size:12px;font-weight:600;}
          QPushButton#iiDiagramBack:hover {background:%(hover)s;}
          QPushButton#iiDiagramBack:pressed {background:%(surface)s;}
          QPushButton#iiDiagramBack:focus {border-color:%(focus)s;}
        """ % theme.values)
