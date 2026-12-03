"""Application event filtering must stay local and cheap during publication."""
import os
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.fluent import FluentController
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class FluentPerformanceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.panel = QtWidgets.QWidget()
        self.panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.panel.resize(500, 300)
        self.panel.theme = PluginTheme('#333333')
        self.button = QtWidgets.QPushButton('Inspect', self.panel)
        self.button.setGeometry(30, 40, 100, 30)
        self.controller = FluentController(self.panel)
        self.foreign = QtWidgets.QWidget()
        self.foreign.setAttribute(QtCore.Qt.WA_DontShowOnScreen)

    def tearDown(self):
        if self.controller._active:
            self.controller._deactivate()
        self.foreign.close(); self.foreign.deleteLater()
        self.panel.close(); self.panel.deleteLater()
        self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def event(self, widget, kind):
        self.assertFalse(self.controller.eventFilter(widget, QtCore.QEvent(kind)))

    def test_action_layout_and_style_events_never_walk_widget_parents(self):
        kinds = (QtCore.QEvent.ActionAdded, QtCore.QEvent.ActionRemoved, QtCore.QEvent.LayoutRequest,
                 QtCore.QEvent.PolishRequest, QtCore.QEvent.Paint, QtCore.QEvent.PaletteChange,
                 QtCore.QEvent.EnabledChange, QtCore.QEvent.FontChange, QtCore.QEvent.DynamicPropertyChange)
        with patch.object(self.controller, 'belongs', side_effect=AssertionError('Ownership walk is unnecessary')):
            for kind in kinds:
                self.event(self.button, kind)
                self.event(self.foreign, kind)

    def test_mouse_mode_without_overlay_skips_geometry_and_focus_timers(self):
        kinds = (QtCore.QEvent.Move, QtCore.QEvent.Resize, QtCore.QEvent.Show, QtCore.QEvent.Hide,
                 QtCore.QEvent.ParentChange, QtCore.QEvent.WindowActivate, QtCore.QEvent.WindowDeactivate)
        self.controller._focus_timer.stop()
        with patch.object(self.controller, 'belongs', side_effect=AssertionError('No ring needs repositioning')):
            for kind in kinds:
                self.event(self.button, kind)
            self.assertFalse(self.controller.eventFilter(self.button,
                QtGui.QFocusEvent(QtCore.QEvent.FocusIn, QtCore.Qt.MouseFocusReason)))
            self.controller._focus_changed(None, self.foreign)
        self.assertFalse(self.controller._focus_timer.isActive())

    def test_dynamic_submenus_still_receive_opaque_corner_configuration(self):
        menu = QtWidgets.QMenu(self.panel)
        menu.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        menu.setAttribute(QtCore.Qt.WA_TranslucentBackground)
        menu.setAttribute(QtCore.Qt.WA_NoSystemBackground)
        sub = menu.addMenu('Details')
        sub.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        sub.setAttribute(QtCore.Qt.WA_TranslucentBackground)
        sub.setAttribute(QtCore.Qt.WA_NoSystemBackground)
        for value in (menu, sub):
            self.event(value, QtCore.QEvent.Polish)
            self.assertFalse(value.testAttribute(QtCore.Qt.WA_TranslucentBackground))
            self.assertFalse(value.testAttribute(QtCore.Qt.WA_NoSystemBackground))
            self.assertTrue(value.testAttribute(QtCore.Qt.WA_StyledBackground))
            self.assertTrue(value.autoFillBackground())
            self.assertEqual(value.palette().color(QtGui.QPalette.Window).name(), '#333333')
            self.event(value, QtCore.QEvent.Show)
            self.assertFalse(self.controller._focus_timer.isActive())
        # QSS may turn autoFillBackground off because the style now paints
        # the complete opaque surface; verify the actual corners as well.
        for value in (menu, sub):
            value.setStyleSheet('QMenu {background:#333333; border:1px solid #555555; border-radius:0px;}')
            value.addAction('Inspect contact'); value.resize(180, 90)
            image = value.grab().toImage()
            self.assertFalse(image.isNull())
            for x, y in ((0, 0), (image.width()-1, 0), (0, image.height()-1), (image.width()-1, image.height()-1)):
                color = image.pixelColor(x, y)
                self.assertEqual(color.alpha(), 255)
                self.assertGreater(max(color.red(), color.green(), color.blue()), 0)

    def test_unchanged_menu_palette_is_not_reapplied_and_theme_changes_still_work(self):
        menu = QtWidgets.QMenu(self.panel)
        menu.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        with patch.object(menu, 'setPalette', wraps=menu.setPalette) as setter:
            self.controller._prepare_menu(menu)
            first = setter.call_count
            self.controller._prepare_menu(menu)
            self.controller._prepare_menu(menu)
            self.assertEqual(setter.call_count, first)
            self.panel.theme = PluginTheme('#eeeeee')
            self.controller._prepare_menu(menu)
            self.assertGreater(setter.call_count, first)
            self.assertEqual(menu.palette().color(QtGui.QPalette.Window).name(), '#eeeeee')
            changed = QtGui.QPalette(menu.palette())
            changed.setColor(QtGui.QPalette.Window, QtGui.QColor('#ff0000'))
            menu.setPalette(changed)
            self.controller._prepare_menu(menu)
            self.assertEqual(menu.palette().color(QtGui.QPalette.Window).name(), '#eeeeee')

    def test_keyboard_focus_ring_moves_and_mouse_press_hides_it(self):
        self.panel.show(); self.app.processEvents()
        event = QtGui.QFocusEvent(QtCore.QEvent.FocusIn, QtCore.Qt.TabFocusReason)
        self.assertFalse(self.controller.eventFilter(self.button, event))
        self.assertTrue(self.controller.keyboard_mode)
        with patch.object(QtWidgets.QApplication, 'activePopupWidget', return_value=None), \
                patch.object(QtWidgets.QApplication, 'focusWidget', return_value=self.button):
            self.controller.refresh_focus()
            overlay = self.controller.focus_overlay
            self.assertIs(self.controller.focus_target, self.button)
            self.assertIsNotNone(overlay); self.assertTrue(overlay.isVisible())
            before = QtCore.QRect(overlay.target_rect)
            self.button.move(80, 90)
            self.event(self.button, QtCore.QEvent.Move)
            self.controller.refresh_focus()
            self.assertNotEqual(overlay.target_rect, before)
        press = QtGui.QMouseEvent(QtCore.QEvent.MouseButtonPress, QtCore.QPointF(5, 5),
                                 QtCore.Qt.LeftButton, QtCore.Qt.LeftButton, QtCore.Qt.NoModifier)
        self.assertFalse(self.controller.eventFilter(self.button, press))
        self.controller.refresh_focus()
        self.assertFalse(self.controller.keyboard_mode)
        self.assertIsNone(self.controller.focus_overlay)
        self.assertFalse(overlay.isVisible())

    def test_dock_title_is_owned_but_foreign_widgets_and_menus_are_untouched(self):
        dock = QtWidgets.QDockWidget()
        dock.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        title = QtWidgets.QWidget(dock)
        title_button = QtWidgets.QPushButton('Options', title)
        dock.setTitleBarWidget(title); dock.setWidget(self.panel)
        self.assertTrue(self.controller.belongs(title_button))
        self.assertFalse(self.controller.belongs(self.foreign))
        foreign_menu = QtWidgets.QMenu(self.foreign)
        foreign_menu.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        before = QtGui.QPalette(foreign_menu.palette())
        self.event(foreign_menu, QtCore.QEvent.Show)
        self.assertNotIn(foreign_menu, self.controller._menus)
        self.assertEqual(foreign_menu.palette(), before)
        self.assertFalse(self.controller.eventFilter(self.foreign,
            QtGui.QKeyEvent(QtCore.QEvent.KeyPress, QtCore.Qt.Key_Tab, QtCore.Qt.NoModifier)))
        self.assertFalse(self.controller.keyboard_mode)
        dock.setWidget(None); self.panel.setParent(None)
        dock.close(); dock.deleteLater()

    def test_destroyed_panel_stops_pending_refresh_and_future_filter_work(self):
        self.controller.keyboard_mode = True
        self.controller._focus_timer.start(0)
        self.panel.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.assertFalse(self.controller._active)
        self.assertFalse(self.controller.eventFilter(self.foreign, QtCore.QEvent(QtCore.QEvent.KeyPress)))
        self.controller._focus_changed(None, self.foreign)
        # Avoid a second C++ call on the deleted panel in tearDown.
        self.panel = QtWidgets.QWidget()
        self.panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)


if __name__ == '__main__':
    unittest.main()
