"""Host the inspector beside the native PyMOL viewport; keep one panel per window."""

from pymol.Qt import QtCore, QtWidgets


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
    layout.setContentsMargins(12, 4, 8, 4)
    layout.setSpacing(4)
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
    for button, text in ((float_button, "↗"), (close_button, "×")):
        button.setText(text)
        button.setFixedSize(24, 24)
        layout.addWidget(button)

    def describe_float(floating):
        label = "停靠侧栏" if floating else "浮动侧栏"
        float_button.setText("↙" if floating else "↗")
        float_button.setAccessibleName(label)
        float_button.setToolTip(label)

    describe_float(dock.isFloating())
    dock.topLevelChanged.connect(describe_float)
    float_button.clicked.connect(lambda checked=False: dock.setFloating(not dock.isFloating()))
    float_button.setVisible(isinstance(dock.parentWidget(), QtWidgets.QMainWindow))
    close_button.setAccessibleName("关闭侧栏")
    close_button.setToolTip("关闭侧栏")
    close_button.clicked.connect(dock.close)
    dock.setTitleBarWidget(title_bar)


def _pymol_window():
    from pymol.gui import get_qtwindow
    window = get_qtwindow()
    return window if isinstance(window, QtWidgets.QMainWindow) else None


def _make_dock(window, panel):
    dock = QtWidgets.QDockWidget("相互作用分析", window)
    dock.setObjectName(DOCK_NAME)
    dock.setAllowedAreas(QtCore.Qt.LeftDockWidgetArea | QtCore.Qt.RightDockWidgetArea)
    dock.setFeatures(QtWidgets.QDockWidget.DockWidgetMovable |
                     QtWidgets.QDockWidget.DockWidgetFloatable |
                     QtWidgets.QDockWidget.DockWidgetClosable)
    dock.setWidget(panel)
    _add_title_bar(dock)
    panel.apply_dock_theme()
    window.addDockWidget(QtCore.Qt.RightDockWidgetArea, dock)

    # Share the existing side column with PyMOL's object list instead of
    # splitting its height or consuming a second column of the viewport.
    contents = getattr(window, "contentsPanelDockWidget", None)
    if (isinstance(contents, QtWidgets.QDockWidget) and not contents.isHidden()
            and not contents.isFloating() and window.dockWidgetArea(contents) == QtCore.Qt.RightDockWidgetArea):
        if not contents.windowTitle():
            contents.setWindowTitle("PyMOL 对象")
        window.tabifyDockWidget(contents, dock)
    dock.show()
    dock.raise_()
    width = max(355, min(400, round(window.width() * 0.32)))
    window.resizeDocks([dock], [width], QtCore.Qt.Horizontal)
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
            dock.widget().refresh_targets()
            dock.widget().refresh_theme()
            dock.show()
            dock.raise_()
        if dock.isFloating():
            dock.activateWindow()
        return dock.widget()

    if _standalone is None:
        _standalone = QtWidgets.QDockWidget("相互作用分析")
        _standalone.setObjectName(DOCK_NAME)
        _standalone.setWidget(factory())
        _add_title_bar(_standalone)
        _standalone.widget().apply_dock_theme()
        _standalone.resize(440, 740)
    else:
        _standalone.widget().refresh_targets()
        _standalone.widget().refresh_theme()
    _standalone.show()
    _standalone.raise_()
    _standalone.activateWindow()
    return _standalone.widget()
