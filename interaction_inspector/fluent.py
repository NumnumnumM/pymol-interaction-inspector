"""Plugin-local Qt materials and keyboard focus, without changing the PyMOL window."""

import ctypes
import sys
import weakref

from .qt_compat import QtCore, QtGui, QtWidgets


# Subtree-scoped filters intercept only plugin widgets instead of installing a
# QApplication filter over all PyMOL widgets.
_MENU_EVENTS = frozenset((QtCore.QEvent.Polish, QtCore.QEvent.Show))
_FOCUS_GEOMETRY_EVENTS = frozenset((
    QtCore.QEvent.Move, QtCore.QEvent.Resize, QtCore.QEvent.Show, QtCore.QEvent.Hide,
    QtCore.QEvent.ParentChange, QtCore.QEvent.WindowActivate, QtCore.QEvent.WindowDeactivate,
))
_INPUT_EVENTS = frozenset((QtCore.QEvent.KeyPress, QtCore.QEvent.MouseButtonPress, QtCore.QEvent.FocusIn))
_OBSERVED_EVENTS = _MENU_EVENTS | _FOCUS_GEOMETRY_EVENTS | _INPUT_EVENTS | frozenset((QtCore.QEvent.ChildAdded,))
_KEYBOARD_FOCUS_REASONS = frozenset((QtCore.Qt.TabFocusReason, QtCore.Qt.BacktabFocusReason,
                                     QtCore.Qt.ShortcutFocusReason))

def animations_enabled():
    """Read Windows' client-area animation preference each time a response starts."""
    if sys.platform == "win32":
        enabled = ctypes.c_int(1)
        if ctypes.windll.user32.SystemParametersInfoW(0x1042, 0, ctypes.byref(enabled), 0):
            return bool(enabled.value)
    return True


class _FocusRing(QtWidgets.QWidget):
    def __init__(self, scope):
        super().__init__(scope)
        self.setObjectName("iiFluentFocus")
        self.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents)
        self.setAttribute(QtCore.Qt.WA_NoSystemBackground)
        self.setAttribute(QtCore.Qt.WA_TranslucentBackground)
        self.setFocusPolicy(QtCore.Qt.NoFocus)
        self.target_rect = QtCore.QRect()
        self.ring_rect = QtCore.QRectF()
        self.color = QtGui.QColor("#0078d4")
        self.hide()

    def show_target(self, rect):
        self.setGeometry(self.parentWidget().rect())
        self.target_rect = QtCore.QRect(rect)
        self.ring_rect = QtCore.QRectF(rect).adjusted(-3, -3, 3, 3)
        self.show()
        self.raise_()
        self.update()

    def paintEvent(self, event):
        painter = QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setPen(QtGui.QPen(self.color, 2))
        painter.setBrush(QtCore.Qt.NoBrush)
        painter.drawRoundedRect(self.ring_rect, 4, 4)


class FluentController(QtCore.QObject):
    def __init__(self, panel):
        super().__init__(panel)
        self.panel = panel
        self._active = True
        self.keyboard_mode = False
        self.focus_target = None
        self.focus_overlay = None
        self._overlays = {}
        self._menus = {}
        self._installed = weakref.WeakSet()
        self._focus_timer = QtCore.QTimer(self)
        self._focus_timer.setSingleShot(True)
        self._focus_timer.timeout.connect(self.refresh_focus)
        application = QtWidgets.QApplication.instance()
        if application is not None:
            application.focusChanged.connect(self._focus_changed)
        panel.destroyed.connect(self._deactivate)
        self._attach_subtree(panel)
        self._sync_dock_title()
        for menu in panel.findChildren(QtWidgets.QMenu):
            self._prepare_menu(menu)

    def _attach_subtree(self, root, prepare_menus=True):
        if root is None or not self._active:
            return
        stack = [root]
        while stack:
            cur = stack.pop()
            if isinstance(cur, _FocusRing) or cur in self._installed:
                continue
            try:
                cur.installEventFilter(self)
                self._installed.add(cur)
                if prepare_menus and isinstance(cur, QtWidgets.QMenu):
                    self._prepare_menu(cur)
                elif isinstance(cur, (QtWidgets.QPushButton, QtWidgets.QToolButton)):
                    menu = cur.menu()
                    if menu is not None:
                        stack.append(menu)
                for ch in cur.children():
                    if isinstance(ch, QtWidgets.QWidget):
                        stack.append(ch)
            except RuntimeError:
                pass

    def _sync_dock_title(self):
        dock = self._dock()
        if dock is not None:
            title = dock.titleBarWidget()
            if title is not None:
                self._attach_subtree(title)

    @property
    def animations_enabled(self):
        return animations_enabled()

    @property
    def reduced_motion(self):
        return not self.animations_enabled

    def _dock(self):
        try:
            parent = self.panel.parentWidget()
        except RuntimeError:
            self._active = False
            return None
        return parent if isinstance(parent, QtWidgets.QDockWidget) else None

    def _deactivate(self):
        self._active = False
        application = QtWidgets.QApplication.instance()
        if application is not None:
            try:
                application.focusChanged.disconnect(self._focus_changed)
            except (TypeError, RuntimeError):
                pass
        for obj in list(self._installed):
            try:
                obj.removeEventFilter(self)
            except RuntimeError:
                pass
        self._installed.clear()
        self._focus_timer.stop()

    def _focus_changed(self, _old, _new):
        try:
            visible = self.panel.isVisible()
        except RuntimeError:
            visible = False
        if self._active and visible and (self.keyboard_mode or self.focus_overlay is not None):
            self._focus_timer.start(0)

    def belongs(self, widget):
        if not self._active:
            return False
        dock = self._dock()
        if not self._active:
            return False
        title = dock.titleBarWidget() if dock else None
        current = widget
        while current is not None:
            if current is self.panel or current is title:
                return True
            current = current.parentWidget()
        return False

    def _prepare_menu(self, menu):
        if menu not in self._menus:
            # Opaque popup windows fill their corners before Qt paints items.
            # Rounded translucent windows can expose black backing pixels on
            # Windows, including in submenus created after the panel opens.
            menu.setAttribute(QtCore.Qt.WA_TranslucentBackground, False)
            menu.setAttribute(QtCore.Qt.WA_NoSystemBackground, False)
            menu.setAttribute(QtCore.Qt.WA_StyledBackground, True)
            menu.setAutoFillBackground(True)
            menu.clearMask()
            self._menus[menu] = None
            menu.destroyed.connect(lambda: self._menus.pop(menu, None))
        theme = getattr(self.panel, "theme", None)
        if theme is not None:
            token = tuple(sorted(theme.values.items()))
            palette = menu.palette()
            state = (token, palette.cacheKey())
            if self._menus[menu] != state:
                themed = theme.palette(palette)
                if palette != themed:
                    menu.setPalette(themed)
                self._menus[menu] = (token, menu.palette().cacheKey())

    def eventFilter(self, watched, event):
        if not self._active:
            return False
        kind = event.type()
        if kind not in _OBSERVED_EVENTS:
            return False
        if kind == QtCore.QEvent.ChildAdded:
            child = event.child()
            if isinstance(child, QtWidgets.QWidget) and not isinstance(child, _FocusRing):
                if self.belongs(watched):
                    self._attach_subtree(child, prepare_menus=False)
            return False
        if not isinstance(watched, QtWidgets.QWidget) or isinstance(watched, _FocusRing):
            return False
        if watched is self.panel and kind == QtCore.QEvent.ParentChange:
            self._sync_dock_title()
        menu_event = isinstance(watched, QtWidgets.QMenu) and kind in _MENU_EVENTS
        focus_visible = self.keyboard_mode or self.focus_overlay is not None
        if not menu_event:
            if kind in _FOCUS_GEOMETRY_EVENTS and not focus_visible:
                return False
            if kind == QtCore.QEvent.Polish:
                return False
            if kind == QtCore.QEvent.FocusIn and not focus_visible and event.reason() not in _KEYBOARD_FOCUS_REASONS:
                return False
        if not self.belongs(watched):
            return False
        if menu_event:
            self._prepare_menu(watched)
        if kind == QtCore.QEvent.KeyPress:
            self.keyboard_mode = True
            self._focus_timer.start(0)
        elif kind == QtCore.QEvent.MouseButtonPress:
            self.keyboard_mode = False
            self._focus_timer.start(0)
        elif kind == QtCore.QEvent.FocusIn:
            if event.reason() in _KEYBOARD_FOCUS_REASONS:
                self.keyboard_mode = True
            self._focus_timer.start(0)
        elif kind in _FOCUS_GEOMETRY_EVENTS and focus_visible:
            self._focus_timer.start(0)
        return False

    def refresh_focus(self):
        for overlay in list(self._overlays.values()):
            try:
                overlay.hide()
            except RuntimeError:
                continue
        self.focus_overlay = self.focus_target = None
        if not self._active or not self.keyboard_mode:
            return
        target = QtWidgets.QApplication.activePopupWidget() or QtWidgets.QApplication.focusWidget()
        if target is None or not self.belongs(target) or not target.isVisible():
            return
        window = target.window()
        dock = self._dock()
        scope = dock or self.panel
        if window is not self.panel.window():
            scope = window
        if isinstance(target, QtWidgets.QMenu):
            action = target.activeAction()
            if action is None:
                return
            rect = target.actionGeometry(action)
        else:
            rect = QtCore.QRect(target.mapTo(scope, QtCore.QPoint()), target.size())
        overlay = self._overlays.get(scope)
        if overlay is None:
            overlay = self._overlays[scope] = _FocusRing(scope)
            scope.destroyed.connect(lambda: self._overlays.pop(scope, None))
        theme = getattr(self.panel, "theme", None)
        overlay.color = QtGui.QColor(theme.values.get("focus", "#0078d4") if theme else "#0078d4")
        overlay.show_target(rect)
        self.focus_target, self.focus_overlay = target, overlay


def install_fluent(panel):
    return FluentController(panel)
