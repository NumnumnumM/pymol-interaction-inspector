"""Native Qt regressions for the reusable, scene-sharing diagram window."""

from importlib import import_module
import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
except ImportError:
    QtWidgets = None

if QtWidgets is not None:
    from interaction_inspector.diagram_window import DiagramWindow
    from interaction_inspector.ligand_diagram import LigandDiagram, _ResidueItem
    from interaction_inspector.theme import PluginTheme
    QtTest = import_module(QtCore.__name__.split(".")[0] + ".QtTest")


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class DiagramWindowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        # A detached drawing snapshot is sufficient: no live PyMOL session,
        # molecular analysis, file loading, or chemistry perception is involved.
        self.owner = LigandDiagram()
        self.owner.set_theme(PluginTheme("#333333"))
        self.owner.result = {"name": "window-test", "interactions": []}
        self.owner._ligand_key = "ligand-a"
        self.owner.scene.clear()
        self.owner.scene.setSceneRect(0, 0, 1000, 1050)
        marker = self.owner.scene.addRect(460, 480, 80, 90)
        self.owner.atom_items = {"dummy-atom": marker}
        self.owner.count_label.setText("窗口测试 · 1 个重原子")
        self.owner.expand_button.setEnabled(True)
        self.owner.resize(440, 640)
        self.owner.show()
        self.pump()
        self.owner._fit_timer.stop()

    def tearDown(self):
        window = self.owner._expanded_dialog
        if window is not None:
            window.close()
        self.owner.close()
        self.owner.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def pump(self):
        # Queued fits and native resize/scroll-bar updates need an event turn.
        for _ in range(3):
            self.app.processEvents()

    def open_window(self):
        self.owner.enlarge_diagram()
        self.pump()
        window = self.owner._expanded_dialog
        self.assertIsInstance(window, DiagramWindow)
        self.assertTrue(window.isVisible())
        return window

    def camera(self, view):
        center = view.mapToScene(view.viewport().rect().center())
        return view.transform().m11(), (center.x(), center.y())

    def assert_camera(self, view, expected):
        scale, center = self.camera(view)
        self.assertAlmostEqual(scale, expected[0], places=6)
        # Scroll bars store integer device pixels, so sub-pixel rounding is
        # allowed when a saved scene coordinate is restored.
        tolerance = 2. / max(scale, .1)
        self.assertAlmostEqual(center[0], expected[1][0], delta=tolerance)
        self.assertAlmostEqual(center[1], expected[1][1], delta=tolerance)

    def manual_camera(self, window, percent=175, center=(640, 710)):
        window.zoom_slider.setValue(percent)
        window.diagram_view.centerOn(*center)
        self.pump()
        self.assertEqual(window.diagram_view.mode, "manual")
        return self.camera(window.diagram_view)

    def test_toolbar_opens_one_modeless_window_sharing_the_original_scene(self):
        self.assertEqual(self.owner.expand_button.text(), "独立窗口")
        QtTest.QTest.mouseClick(self.owner.expand_button, QtCore.Qt.LeftButton)
        self.pump()
        window = self.owner._expanded_dialog
        self.assertIsInstance(window, DiagramWindow)
        self.assertIs(window.diagram_view.scene(), self.owner.scene)
        self.assertIs(self.owner.view.scene(), self.owner.scene)
        self.assertFalse(window.isModal())
        self.assertTrue(window.windowFlags() & QtCore.Qt.WindowMaximizeButtonHint)
        self.owner.enlarge_diagram()
        self.pump()
        self.assertIs(self.owner._expanded_dialog, window)
        self.assertEqual(self.owner.findChildren(DiagramWindow), [window])
        item = self.owner.scene.addRect(20, 30, 10, 10)
        self.assertIn(item, window.diagram_view.scene().items())

    def test_empty_canvas_double_click_opens_the_window(self):
        point = self.owner.view.mapFromScene(QtCore.QPointF(200, 200))
        self.assertIsNone(self.owner.view.itemAt(point))
        QtTest.QTest.mouseDClick(self.owner.view.viewport(), QtCore.Qt.LeftButton, pos=point)
        self.pump()
        self.assertIsInstance(self.owner._expanded_dialog, DiagramWindow)
        self.assertTrue(self.owner._expanded_dialog.isVisible())

    def test_double_click_on_an_interactive_item_does_not_open_window(self):
        item = _ResidueItem(self.owner, ("protein", "ligand-a"), "ASP 9", "1 条接触")
        item.setPos(170, 170)
        self.owner.scene.addItem(item)
        point = self.owner.view.mapFromScene(item.sceneBoundingRect().center())
        self.assertIs(self.owner.view.itemAt(point), item)
        QtTest.QTest.mouseDClick(self.owner.view.viewport(), QtCore.Qt.LeftButton, pos=point)
        self.pump()
        self.assertIsNone(self.owner._expanded_dialog)

    def test_contact_click_followed_by_rebuild_does_not_turn_into_canvas_double_click(self):
        item = _ResidueItem(self.owner, ("protein", "ligand-a"), "ASP 9", "1 条接触")
        item.setPos(170, 170)
        self.owner.scene.addItem(item)
        point = self.owner.view.mapFromScene(item.sceneBoundingRect().center())
        activated = []

        def rebuild(pair):
            activated.append(pair)
            self.owner.scene.removeItem(item)

        self.owner.activate_pair = rebuild
        QtTest.QTest.mouseClick(self.owner.view.viewport(), QtCore.Qt.LeftButton, pos=point)
        self.pump()
        self.assertEqual(activated, [("protein", "ligand-a")])
        self.assertIsNone(self.owner.view.itemAt(point))
        QtTest.QTest.mouseDClick(self.owner.view.viewport(), QtCore.Qt.LeftButton, pos=point)
        self.pump()
        self.assertIsNone(self.owner._expanded_dialog)

    def test_width_all_and_actual_size_have_distinct_readable_scales(self):
        window = self.open_window()
        view = window.diagram_view
        window.resize(900, 570)
        self.pump()
        QtTest.QTest.mouseClick(window.fit_width_button, QtCore.Qt.LeftButton)
        self.pump()
        width_scale = view.transform().m11()
        self.assertEqual(view.mode, "width")
        self.assertLessEqual(1000 * width_scale, view.viewport().width())
        self.assertGreater(1000 * width_scale, view.viewport().width() * .85)
        QtTest.QTest.mouseClick(window.fit_all_button, QtCore.Qt.LeftButton)
        self.pump()
        all_scale = view.transform().m11()
        self.assertEqual(view.mode, "all")
        self.assertLess(all_scale, width_scale)
        self.assertLessEqual(1050 * all_scale, view.viewport().height())
        self.assertLessEqual(1000 * all_scale, view.viewport().width())
        QtTest.QTest.mouseClick(window.actual_size_button, QtCore.Qt.LeftButton)
        self.assertEqual(view.mode, "manual")
        self.assertAlmostEqual(view.transform().m11(), 1.)
        self.assertEqual(window.zoom_slider.value(), 100)
        self.assertEqual(window.zoom_label.text(), "100%")

    def test_zoom_slider_and_buttons_stay_in_sync_at_both_limits(self):
        window = self.open_window()
        view = window.diagram_view
        self.assertEqual((window.zoom_slider.minimum(), window.zoom_slider.maximum()), (10, 400))
        for percent in (10, 175, 400):
            with self.subTest(percent=percent):
                window.zoom_slider.setValue(percent)
                self.assertAlmostEqual(view.transform().m11(), percent / 100.)
                self.assertEqual(window.zoom_label.text(), str(percent) + "%")
                self.assertEqual(view.mode, "manual")
        view.zoom(1000)
        self.assertAlmostEqual(view.transform().m11(), 4.)
        self.assertEqual(window.zoom_slider.value(), 400)
        self.assertEqual(window.zoom_label.text(), "400%")
        view.zoom(.00001)
        self.assertAlmostEqual(view.transform().m11(), .1)
        self.assertEqual(window.zoom_slider.value(), 10)
        self.assertEqual(window.zoom_label.text(), "10%")

    def test_independent_zoom_does_not_change_the_docked_camera(self):
        window = self.open_window()
        docked = self.camera(self.owner.view)
        self.manual_camera(window)
        self.assert_camera(self.owner.view, docked)
        self.owner.zoom(1.2)
        detached = self.camera(window.diagram_view)
        self.owner.fit_width()
        self.pump()
        self.assert_camera(window.diagram_view, detached)

    def test_reopening_reuses_window_and_preserves_manual_zoom_and_pan(self):
        window = self.open_window()
        expected = self.manual_camera(window)
        self.owner.enlarge_diagram()
        self.pump()
        self.assertIs(self.owner._expanded_dialog, window)
        self.assert_camera(window.diagram_view, expected)
        window.close()
        self.pump()
        self.assertFalse(window.isVisible())
        self.assertIs(self.open_window(), window)
        self.assertEqual(window.diagram_view.mode, "manual")
        self.assert_camera(window.diagram_view, expected)

    def test_scene_rebuild_in_the_same_context_keeps_manual_camera(self):
        window = self.open_window()
        token = (id(self.owner.result), "ligand-a", None)
        window.sync_context(token)
        expected = self.manual_camera(window)
        scene = self.owner.scene
        window.before_scene_change()
        scene.clear()
        scene.setSceneRect(0, 0, 1000, 1050)
        marker = scene.addRect(490, 510, 20, 20)
        self.owner.atom_items = {"rebuilt-atom": marker}
        window.sync_context(token)
        self.pump()
        self.assertIs(window.diagram_view.scene(), scene)
        self.assertEqual(window.diagram_view.mode, "manual")
        self.assert_camera(window.diagram_view, expected)

    def test_new_context_fits_width_and_returning_context_restores_camera(self):
        window = self.open_window()
        first = (id(self.owner.result), "ligand-a", None)
        second = (id(self.owner.result), "ligand-a", 7)
        window.sync_context(first)
        first_camera = self.manual_camera(window, 175, (640, 710))
        window.before_scene_change()
        window.sync_context(second)
        self.assertEqual(window.diagram_view.mode, "width")
        second_camera = self.manual_camera(window, 225, (520, 570))
        window.before_scene_change()
        window.sync_context(first)
        self.pump()
        self.assertEqual(window.diagram_view.mode, "manual")
        self.assert_camera(window.diagram_view, first_camera)
        window.before_scene_change()
        window.sync_context(second)
        self.pump()
        self.assert_camera(window.diagram_view, second_camera)

    def test_resize_recomputes_fit_modes_but_keeps_manual_camera(self):
        window = self.open_window()
        window.resize(760, 540)
        self.pump()
        view = window.diagram_view
        view.fit_width()
        before = view.transform().m11()
        window.resize(980, 600)
        self.pump()
        self.assertEqual(view.mode, "width")
        self.assertGreater(view.transform().m11(), before)
        expected = self.manual_camera(window)
        window.resize(900, 570)
        self.pump()
        self.assertEqual(view.mode, "manual")
        self.assert_camera(view, expected)

    def test_f11_fullscreen_and_escape_return_to_the_open_window(self):
        window = self.open_window()
        window.activateWindow()
        self.app.setActiveWindow(window)
        window.diagram_view.setFocus()
        self.pump()
        QtTest.QTest.keyClick(window, QtCore.Qt.Key_F11)
        self.pump()
        self.assertTrue(window.isFullScreen())
        QtTest.QTest.keyClick(window.diagram_view, QtCore.Qt.Key_Escape)
        self.pump()
        self.assertFalse(window.isFullScreen())
        self.assertTrue(window.isVisible(), "Esc must leave fullscreen without closing the diagram")
        window.showMaximized()
        self.pump()
        QtTest.QTest.mouseClick(window.fullscreen_button, QtCore.Qt.LeftButton)
        self.pump()
        self.assertTrue(window.isFullScreen())
        QtTest.QTest.keyClick(window, QtCore.Qt.Key_Escape)
        self.pump()
        self.assertTrue(window.isMaximized())
        self.assertTrue(window.isVisible())

    def test_closing_window_preserves_the_owner_scene_and_snapshot(self):
        window = self.open_window()
        scene, result = self.owner.scene, self.owner.result
        items = set(scene.items())
        bounds = QtCore.QRectF(scene.sceneRect())
        window.close()
        self.pump()
        self.assertTrue(self.owner.isVisible())
        self.assertIs(self.owner.scene, scene)
        self.assertIs(self.owner.result, result)
        self.assertEqual(set(scene.items()), items)
        self.assertEqual(scene.sceneRect(), bounds)
        self.assertTrue(self.owner.has_diagram())
        self.assertIs(self.open_window().diagram_view.scene(), scene)


if __name__ == "__main__":
    unittest.main()
