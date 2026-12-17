"""Dual PyQt5 / PyQt6 compatibility bridge for PyMOL 2.x–3.2+ runtimes.

PyMOL 3.2+ ships PyQt6, where Qt enums are strictly scoped (e.g.
``Qt.AlignmentFlag.AlignLeft``) and ``QAction`` / ``QActionGroup`` /
``QShortcut`` moved from ``QtWidgets`` to ``QtGui``. PyMOL 2.x–3.1 ships
PyQt5, where scoped enum containers do not exist.

This module provides a single local import point for plugin Qt modules and
installs non-destructive enum aliases on Qt6 classes (never overwriting any
native Qt6 attribute or mutating ``QApplication`` style/palette state).
"""

from enum import Enum
from importlib import import_module


def _import_qt():
    """Import Qt modules from pymol.Qt, falling back to standalone Qt bindings."""
    last_error = None
    for package in ("pymol.Qt", "PyQt5", "PyQt6", "PySide6", "PySide2"):
        try:
            root = import_module(package)
            core = getattr(root, "QtCore", None) or import_module(package + ".QtCore")
            gui = getattr(root, "QtGui", None) or import_module(package + ".QtGui")
            widgets = getattr(root, "QtWidgets", None) or import_module(package + ".QtWidgets")
            return core, gui, widgets
        except ImportError as exc:
            last_error = exc
    raise ImportError(
        "No compatible Qt binding found (tried pymol.Qt, PyQt5, PyQt6, PySide6, PySide2)."
    ) from last_error


QtCore, QtGui, QtWidgets = _import_qt()

if not hasattr(QtCore, "Signal") and hasattr(QtCore, "pyqtSignal"):
    QtCore.Signal = QtCore.pyqtSignal
if not hasattr(QtCore, "Slot") and hasattr(QtCore, "pyqtSlot"):
    QtCore.Slot = QtCore.pyqtSlot
if not hasattr(QtCore, "Property") and hasattr(QtCore, "pyqtProperty"):
    QtCore.Property = QtCore.pyqtProperty


IS_QT6 = getattr(QtCore, "QT_VERSION", 0) >= 0x060000 or not hasattr(QtCore.Qt, "AlignLeft")

QAction = getattr(QtGui, "QAction", None) or getattr(QtWidgets, "QAction")
QActionGroup = getattr(QtGui, "QActionGroup", None) or getattr(QtWidgets, "QActionGroup")
QShortcut = getattr(QtGui, "QShortcut", None) or getattr(QtWidgets, "QShortcut")


def import_qt_submodule(name):
    """Import a matching Qt submodule (e.g. ``QtSvg``, ``QtTest``) for the active binding."""
    root = QtCore.__name__.split(".", 1)[0]
    return import_module(root + "." + name)


def exec_dialog(widget, *args, **kwargs):
    """Run a Qt dialog or menu across PyQt5 and PyQt6."""
    runner = getattr(widget, "exec_", None) or getattr(widget, "exec")
    return runner(*args, **kwargs)


def event_pos(event):
    """Return a QPoint for mouse/wheel events on both PyQt5 and PyQt6."""
    position = getattr(event, "position", None)
    if callable(position):
        return position().toPoint()
    return event.pos()


def event_posf(event):
    """Return a QPointF for mouse/wheel events on both PyQt5 and PyQt6."""
    position = getattr(event, "position", None)
    if callable(position):
        return position()
    local = getattr(event, "localPos", None)
    if callable(local):
        return local()
    return QtCore.QPointF(event.pos())


def event_global_pos(event):
    """Return a QPoint for global mouse coordinates on both PyQt5 and PyQt6."""
    global_position = getattr(event, "globalPosition", None)
    if callable(global_position):
        return global_position().toPoint()
    return event.globalPos()


def _expose_enums(cls):
    """Expose scoped Python Enum members on *cls* without overwriting existing attributes."""
    for attr in dir(cls):
        if attr.startswith("_"):
            continue
        try:
            nested = getattr(cls, attr)
        except Exception:
            continue
        if isinstance(nested, type) and issubclass(nested, Enum):
            for member_name, member in nested.__members__.items():
                if not hasattr(cls, member_name):
                    try:
                        setattr(cls, member_name, member)
                    except (AttributeError, TypeError):
                        pass


def _install_qt6_compat():
    if not IS_QT6:
        return
    classes = (
        QtCore.Qt,
        QtCore.QEvent,
        QtCore.QIODevice,
        QtCore.QIODeviceBase if hasattr(QtCore, "QIODeviceBase") else QtCore.QIODevice,
        QtCore.QSettings,
        QtCore.QSocketNotifier,
        QtCore.QTimer,
        QtCore.QRegularExpression,
        QtGui.QColor,
        QtGui.QFont,
        QtGui.QIcon,
        QtGui.QImage,
        QtGui.QKeySequence,
        QtGui.QPageLayout,
        QtGui.QPageSize,
        QtGui.QPagedPaintDevice,
        QtGui.QPainter,
        QtGui.QPalette,
        QtGui.QPen,
        QtGui.QBrush,
        QtWidgets.QAbstractItemView,
        QtWidgets.QAbstractScrollArea,
        QtWidgets.QAbstractSpinBox,
        QtWidgets.QComboBox,
        QtWidgets.QDialog,
        QtWidgets.QDialogButtonBox,
        QtWidgets.QDockWidget,
        QtWidgets.QFileDialog,
        QtWidgets.QFrame,
        QtWidgets.QGraphicsItem,
        QtWidgets.QGraphicsView,
        QtWidgets.QHeaderView,
        QtWidgets.QLayout,
        QtWidgets.QLineEdit,
        QtWidgets.QListView,
        QtWidgets.QMessageBox,
        QtWidgets.QSizePolicy,
        QtWidgets.QSlider,
        QtWidgets.QStyle,
        QtWidgets.QStyleOption,
        QtWidgets.QStyleOptionButton,
        QtWidgets.QStyleOptionComboBox,
        QtWidgets.QStyleOptionMenuItem,
        QtWidgets.QStyleOptionSpinBox,
        QtWidgets.QStyleOptionViewItem,
        QtWidgets.QTabWidget,
        QtWidgets.QToolButton,
        QtWidgets.QTreeWidgetItem,
    )
    for cls in classes:
        _expose_enums(cls)

    # Also bridge QAction / QActionGroup / QShortcut onto QtWidgets if absent
    # so plugin callers and test suites written against Qt5 work unchanged.
    for name, symbol in (("QAction", QAction), ("QActionGroup", QActionGroup), ("QShortcut", QShortcut)):
        if not hasattr(QtWidgets, name):
            setattr(QtWidgets, name, symbol)

    # Ensure QIODevice.WriteOnly (lives on QIODeviceBase.OpenModeFlag in Qt6).
    if hasattr(QtCore, "QIODeviceBase"):
        for attr in ("OpenModeFlag",):
            nested = getattr(QtCore.QIODeviceBase, attr, None)
            if nested is not None:
                for member_name, member in nested.__members__.items():
                    if not hasattr(QtCore.QIODevice, member_name):
                        setattr(QtCore.QIODevice, member_name, member)

    # Bridge QDialog.exec_ / QMenu.exec_ / QEventLoop.exec_ if older callers invoke exec_().
    def _wrap_exec(method):
        def _exec(self, *args, **kwargs):
            return method(self, *args, **kwargs)
        return _exec

    for cls in (QtWidgets.QDialog, QtWidgets.QMenu, QtCore.QEventLoop):
        if not hasattr(cls, "exec_") and hasattr(cls, "exec"):
            setattr(cls, "exec_", _wrap_exec(cls.exec))

    # Bridge Qt5 mouse event position helpers for callers/tests expecting localPos/globalPos.
    if not hasattr(QtGui.QMouseEvent, "localPos") and hasattr(QtGui.QMouseEvent, "position"):
        setattr(QtGui.QMouseEvent, "localPos", lambda self: self.position())
    if not hasattr(QtGui.QMouseEvent, "globalPos") and hasattr(QtGui.QMouseEvent, "globalPosition"):
        setattr(QtGui.QMouseEvent, "globalPos", lambda self: self.globalPosition().toPoint())

    # QKeySequence.StandardKey members like Undo / Redo / Copy.
    _expose_enums(QtGui.QKeySequence)


_install_qt6_compat()
