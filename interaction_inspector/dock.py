"""Host the inspector beside the native PyMOL viewport; keep one panel per window."""

from .dialog_kit import fit_on_show, fit_window_to_screen
from .i18n import language_bus, tr
from .qt_compat import QtCore, QtWidgets


DOCK_NAME = "interaction_inspector_dock"
_standalone = None


def _add_title_bar(dock):
    # QDockWidget's native title clips taller CJK glyphs on some Qt5 styles.
    # Allocate the title from the real QLabel and button size hints. The plain
    # QWidget propagates title-bar mouse events to Qt for dragging/double-click.
    title_bar = QtWidgets.QWidget(dock)
    title_bar.setObjectName("iiDockTitle")
    title_bar.setAttribute(QtCore.Qt.WA_StyledBackground, True)
    layout = QtWidgets.QHBoxLayout(title_bar)
    layout.setContentsMargins(12, 5, 8, 5)
    layout.setSpacing(6)
    brand_dot = QtWidgets.QLabel(title_bar)
    brand_dot.setObjectName("iiBrandDot")
    brand_dot.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents)
    layout.addWidget(brand_dot)
    title = QtWidgets.QLabel(dock.windowTitle(), title_bar)
    title.setObjectName("iiDockCaption")
    title.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents)
    dock.windowTitleChanged.connect(title.setText)
    layout.addWidget(title, 1)
    panel = dock.widget()
    if hasattr(panel, "title_actions"):
        layout.addWidget(panel.title_actions)
        panel.local_title.hide()
    float_button = QtWidgets.QToolButton(title_bar)
    close_button = QtWidgets.QToolButton(title_bar)
    float_button.setObjectName("iiDockFloat")
    close_button.setObjectName("iiDockClose")
    for button in (float_button, close_button):
        button.setFixedSize(26, 26)
        button.setIconSize(QtCore.QSize(14, 14))
        layout.addWidget(button)

    def _sync_icons():
        from .controls import line_icon
        theme = getattr(panel, "theme", None)
        ink = theme.values["muted"] if theme is not None else "#adb5bd"
        float_button.setIcon(line_icon("dock" if dock.isFloating() else "float", ink, 14))
        close_button.setIcon(line_icon("close", ink, 14))

    def describe_float(floating):
        label = tr("停靠侧栏" if floating else "浮动侧栏")
        float_button.setAccessibleName(label)
        float_button.setToolTip(label)
        _sync_icons()

    title_bar._sync_icons = _sync_icons
    describe_float(dock.isFloating())
    dock.topLevelChanged.connect(describe_float)
    float_button.clicked.connect(lambda checked=False: dock.setFloating(not dock.isFloating()))
    float_button.setVisible(isinstance(dock.parentWidget(), QtWidgets.QMainWindow))
    close_button.setAccessibleName(tr("关闭侧栏"))
    close_button.setToolTip(tr("关闭侧栏"))
    close_button.clicked.connect(dock.close)

    import weakref
    dock_ref = weakref.ref(dock)
    close_ref = weakref.ref(close_button)

    def _on_lang_changed(_lang):
        d = dock_ref()
        if d is None:
            return
        d.setWindowTitle(tr("相互作用分析"))
        describe_float(d.isFloating())
        cb = close_ref()
        if cb is not None:
            cb.setAccessibleName(tr("关闭侧栏"))
            cb.setToolTip(tr("关闭侧栏"))
        win = d.parentWidget()
        contents = getattr(win, "contentsPanelDockWidget", None)
        if isinstance(contents, QtWidgets.QDockWidget) and contents.windowTitle() in ("PyMOL 对象", "PyMOL Objects"):
            contents.setWindowTitle(tr("PyMOL 对象"))

    title_bar._lang_handler = _on_lang_changed
    language_bus().changed.connect(_on_lang_changed, owner=dock)
    dock.setTitleBarWidget(title_bar)


def _pymol_window():
    from pymol.gui import get_qtwindow
    window = get_qtwindow()
    return window if isinstance(window, QtWidgets.QMainWindow) else None


class _DockWidthKeeper(QtCore.QObject):
    """Keep tabified PyMOL right-sidebar width synced without snap-back or flicker."""

    def __init__(self, window, dock, initial_width):
        super().__init__(dock)
        import os
        self.window = window
        self.dock = dock
        self.preferred_width = int(initial_width)
        self._applying = False
        self._persist = (
            not os.environ.get("II_DISABLE_SETTINGS_PERSISTENCE")
            and os.environ.get("QT_QPA_PLATFORM", "").lower() != "offscreen"
        )
        self._settings = QtCore.QSettings("PyMOL", "Interaction Inspector") if self._persist else None
        if self._settings is not None:
            saved = self._settings.value("dockWidth")
            if saved is not None:
                try:
                    val = int(saved)
                    if 320 <= val <= 1200:
                        self.preferred_width = val
                except (TypeError, ValueError):
                    pass
        self._save_timer = QtCore.QTimer(self)
        self._save_timer.setSingleShot(True)
        self._save_timer.setInterval(250)
        self._save_timer.timeout.connect(self._flush_saved_width)
        dock.installEventFilter(self)
        dock.visibilityChanged.connect(self._on_visibility_changed)

    def _flush_saved_width(self):
        if self._settings is not None and 320 <= self.preferred_width <= 1200:
            self._settings.setValue("dockWidth", self.preferred_width)

    def _is_active_docked_tab(self):
        if self.dock is None or self.dock.isFloating() or not self.dock.isVisible():
            return False
        return not self.dock.visibleRegion().isEmpty()

    def sync_tabified_contents(self, width, force=False):
        """Mirror width onto PyMOL's hidden tabified contents panel.

        Qt does not resize inactive tabified QDockWidgets, leaving PyMOL 3's
        hidden ContentsPanelFrame with a stale width so every scene update
        emits resizeDocks(stale_width). Keeping the hidden panel mirrored to
        the active dock width makes PyMOL's resizeDocks a zero-delta no-op.
        """
        contents = getattr(self.window, "contentsPanelDockWidget", None)
        if not isinstance(contents, QtWidgets.QDockWidget):
            return
        if contents.isFloating() or self.dock.isFloating():
            return
        if contents not in self.window.tabifiedDockWidgets(self.dock):
            return
        if not force and not contents.visibleRegion().isEmpty():
            return
        target = int(width)
        if target < 275:
            return
        frame = getattr(self.window, "contentsPanelFrame", None) or contents.widget()
        offset = int(getattr(frame, "width_offset", 0) or 0) if frame is not None else 0
        if contents.width() != target:
            contents.resize(target, contents.height())
        if isinstance(frame, QtWidgets.QWidget):
            frame_target = target + offset
            if frame.width() != frame_target:
                frame.resize(frame_target, frame.height())

    def apply_width(self, width=None):
        target = int(self.preferred_width if width is None else width)
        if 320 <= target <= 1200:
            self.preferred_width = target
        self._applying = True
        try:
            self.window.resizeDocks([self.dock], [self.preferred_width], QtCore.Qt.Horizontal)
            self.sync_tabified_contents(self.preferred_width, force=True)
        finally:
            self._applying = False

    def _on_visibility_changed(self, visible):
        if visible and not self._applying and self._is_active_docked_tab():
            w = self.dock.width()
            if 320 <= w <= 1200:
                self.preferred_width = w
                self.sync_tabified_contents(w)

    def eventFilter(self, watched, event):
        if watched is self.dock and not self._applying and event.type() == QtCore.QEvent.Resize:
            if self._is_active_docked_tab():
                w = event.size().width()
                if 320 <= w <= 1200:
                    if w != self.preferred_width:
                        self.preferred_width = w
                        if self._settings is not None:
                            self._save_timer.start()
                    self.sync_tabified_contents(w)
        return super().eventFilter(watched, event)


def _make_dock(window, panel):
    dock = QtWidgets.QDockWidget(tr("相互作用分析"), window)
    dock.setObjectName(DOCK_NAME)
    dock.setAllowedAreas(QtCore.Qt.LeftDockWidgetArea | QtCore.Qt.RightDockWidgetArea)
    dock.setFeatures(QtWidgets.QDockWidget.DockWidgetMovable |
                     QtWidgets.QDockWidget.DockWidgetFloatable |
                     QtWidgets.QDockWidget.DockWidgetClosable)
    dock.setWidget(panel)
    _add_title_bar(dock)
    panel.apply_dock_theme()

    def _clamp_floating_dock(floating, _dock=dock, _win=window):
        if floating:
            QtCore.QTimer.singleShot(
                0,
                lambda: (
                    fit_window_to_screen(_dock, parent=_win, center=False, only_if_overflow=True)
                    if _dock.isFloating() and _dock.isVisible()
                    else None
                ),
            )

    dock.topLevelChanged.connect(_clamp_floating_dock)
    window.addDockWidget(QtCore.Qt.RightDockWidgetArea, dock)

    # Share the existing right side column with PyMOL's object list instead of
    # consuming a second column of the 3D viewport.
    contents = getattr(window, "contentsPanelDockWidget", None)
    if (isinstance(contents, QtWidgets.QDockWidget) and not contents.isHidden()
            and not contents.isFloating() and window.dockWidgetArea(contents) == QtCore.Qt.RightDockWidgetArea):
        if not contents.windowTitle():
            contents.setWindowTitle(tr("PyMOL 对象"))
        window.tabifyDockWidget(contents, dock)
    default_width = max(355, min(420, round(window.width() * 0.32)))
    keeper = _DockWidthKeeper(window, dock, default_width)
    dock._width_keeper = keeper
    keeper._applying = True
    try:
        dock.show()
        dock.raise_()
    finally:
        keeper._applying = False
    keeper.apply_width()
    return dock


def present_panel(factory):
    """Raise the existing dock and preserve selections, results and float state."""
    global _standalone
    window = _pymol_window()
    if window is not None:
        dock = window.findChild(QtWidgets.QDockWidget, DOCK_NAME)
        if dock is None:
            panel = _standalone.widget() if _standalone is not None else factory()
            if _standalone is not None:
                # A real GUI can be attached after an embedded/headless launch.
                panel.setParent(None)
                _standalone.close()
                _standalone.deleteLater()
                _standalone = None
            dock = _make_dock(window, panel)
        else:
            was_hidden = dock.isHidden()
            keeper = getattr(dock, "_width_keeper", None)
            saved_width = keeper.preferred_width if keeper is not None else None
            dock.widget().refresh_targets()
            dock.widget().refresh_theme()
            if was_hidden and keeper is not None:
                keeper._applying = True
                try:
                    dock.show()
                    dock.raise_()
                finally:
                    keeper._applying = False
                if not dock.isFloating():
                    keeper.apply_width(saved_width)
            else:
                dock.show()
                dock.raise_()
        if dock.isFloating():
            dock.activateWindow()
        return dock.widget()

    if _standalone is None:
        _standalone = QtWidgets.QDockWidget(tr("相互作用分析"))
        _standalone.setObjectName(DOCK_NAME)
        _standalone.setWidget(factory())
        _add_title_bar(_standalone)
        _standalone.widget().apply_dock_theme()
        fit_window_to_screen(_standalone, preferred_size=(440, 740), min_size=(320, 420), center=True)
        fit_on_show(_standalone, preferred_size=(440, 740), min_size=(320, 420), center=True)
    else:
        _standalone.widget().refresh_targets()
        _standalone.widget().refresh_theme()
    _standalone.show()
    _standalone.raise_()
    _standalone.activateWindow()
    return _standalone.widget()
