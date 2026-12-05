"""Native input and nested-stylesheet coverage for shared line indicators."""
import os
import unittest
from contextlib import contextmanager
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets, import_qt_submodule
    QtTest = import_qt_submodule('QtTest')
    from interaction_inspector import controls
    from interaction_inspector.theme import PluginTheme, PANEL_STYLE
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.interface_area_dialog import InterfaceAreaDialog
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class ChevronControlTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.widgets = []

    def tearDown(self):
        for widget in self.widgets:
            widget.close(); widget.deleteLater()
        self.events()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)

    def events(self):
        for _ in range(5): self.app.processEvents()

    def show(self,widget):
        self.widgets.append(widget)
        widget.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        widget.show(); self.events()
        return widget

    def wheel(self,widget,steps):
        local = QtCore.QPointF(widget.rect().center())
        event = QtGui.QWheelEvent(local,QtCore.QPointF(widget.mapToGlobal(local.toPoint())),
            QtCore.QPoint(),QtCore.QPoint(0,120*steps),QtCore.Qt.NoButton,
            QtCore.Qt.NoModifier,QtCore.Qt.NoScrollPhase,False)
        self.app.sendEvent(widget,event)

    @contextmanager
    def indicators(self):
        # Retaining a live QPainter in MagicMock.call_args would outlive the
        # widget's paintEvent and can crash Qt when that widget is destroyed.
        original = controls.paint_chevron
        calls = []
        def paint(painter,rect,direction,color):
            calls.append((direction,color.name()))
            return original(painter,rect,direction,color)
        with patch.object(controls,'paint_chevron',new=paint):
            yield calls

    def test_integer_and_decimal_keep_keyboard_wheel_buttons_and_bounds(self):
        for spin in (controls.ChevronSpinBox(),controls.ChevronDoubleSpinBox()):
            spin.setRange(1,3); spin.setSingleStep(1); spin.setValue(2)
            self.show(spin)
            spin.setFocus(); QtTest.QTest.keyClick(spin,QtCore.Qt.Key_Up)
            self.assertEqual(spin.value(),3)
            QtTest.QTest.keyClick(spin,QtCore.Qt.Key_Up)
            self.assertEqual(spin.value(),3)
            self.wheel(spin,-1); self.assertEqual(spin.value(),2)
            QtTest.QTest.mouseClick(spin,QtCore.Qt.LeftButton,
                                   pos=spin.indicator_rects()['down'].center())
            self.assertEqual(spin.value(),1)
            self.wheel(spin,-1); self.assertEqual(spin.value(),1)
            spin.setEnabled(False); QtTest.QTest.keyClick(spin,QtCore.Qt.Key_Up)
            self.wheel(spin,1); self.assertEqual(spin.value(),1)

    def test_explicit_indicators_survive_nested_qss_and_show_limit_state(self):
        spin = self.show(controls.ChevronSpinBox())
        theme = PluginTheme('#333333')
        spin.setPalette(theme.palette(spin.palette()))
        spin.setStyleSheet('QSpinBox {background:#333333;color:white;padding:6px;}'
                          'QSpinBox::up-arrow,QSpinBox::down-arrow {width:12px;height:12px;}')
        spin.setRange(1,3)
        active = spin.palette().color(QtGui.QPalette.Active,QtGui.QPalette.ButtonText).name()
        disabled = None
        for value,active_index in ((1,0),(3,1)):
            spin.setValue(value)
            with self.indicators() as calls:
                spin.grab()
            self.assertEqual([c[0] for c in calls],['up','down'])
            self.assertEqual(calls[active_index][1],active)
            self.assertNotEqual(calls[1-active_index][1],active)
            disabled = calls[1-active_index][1]
        spin.setEnabled(False)
        with self.indicators() as calls:
            spin.grab()
        self.assertEqual([c[1] for c in calls],[disabled,disabled])
        spin.setButtonSymbols(QtWidgets.QAbstractSpinBox.NoButtons)
        with self.indicators() as calls:
            spin.grab()
        self.assertFalse(calls)

    def test_parentless_combo_uses_one_line_indicator_and_preserves_selection(self):
        combo = controls.TargetComboBox(); combo.addItems(['120','240','480'])
        self.show(combo)
        for editable in (False,True):
            combo.setEditable(editable); combo.setCurrentIndex(0)
            QtTest.QTest.keyClick(combo,QtCore.Qt.Key_Down)
            self.assertEqual(combo.currentIndex(),1)
            self.wheel(combo,-1); self.assertEqual(combo.currentIndex(),2)
            self.wheel(combo,-1); self.assertEqual(combo.currentIndex(),2)
            combo.setEnabled(False)
            self.wheel(combo,1); self.assertEqual(combo.currentIndex(),2)
            combo.setEnabled(True)
            with self.indicators() as calls:
                combo.grab()
            self.assertEqual([c[0] for c in calls],['down'])
            self.assertFalse(combo.indicator_rect().isEmpty())

    def test_dynamic_controls_and_dialogs_do_not_change_host_style(self):
        host = self.show(QtWidgets.QWidget())
        unchanged = self.show(QtWidgets.QComboBox())
        app_style, original_style = self.app.style(), unchanged.style()
        controller = controls.install_control_style(host)
        # Created after installation, then reparented into the instrumented tree.
        spin = controls.ChevronDoubleSpinBox()
        spin.setParent(host); spin.show(); self.events()
        self.assertIn(spin,controller._widgets)
        self.assertIs(self.app.style(),app_style)
        self.assertIs(unchanged.style(),original_style)
        for theme in (PluginTheme('#333333'),PluginTheme('#f0f0f0')):
            ensemble = self.show(EnsembleDialog(selection_a='none',selection_b='none',theme=theme))
            area = self.show(InterfaceAreaDialog(theme=theme))
            self.assertIsInstance(ensemble.first_state,controls.ChevronSpinBox)
            self.assertIsInstance(ensemble.minimum_frequency,controls.ChevronDoubleSpinBox)
            self.assertIsInstance(area.probe,controls.ChevronDoubleSpinBox)
            self.assertIsInstance(area.samples,controls.TargetComboBox)
            header = ensemble.contacts.horizontalHeader()
            self.assertTrue(any(style.objectName() == 'fusion' for style in header.findChildren(QtWidgets.QStyle)))
            self.assertEqual(header.viewport().palette().color(QtGui.QPalette.Window).name(),theme.values['raised'])
            self.assertIs(self.app.style(),app_style)


if __name__ == '__main__': unittest.main()
