"""Native back-navigation preserves the exact filtered analysis and cameras."""

from copy import deepcopy
from importlib import import_module
import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
except ImportError:
    QtWidgets = None

if QtWidgets is not None:
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.theme import PluginTheme
    from tests.test_small_molecule_diagram import _fixture
    from tests.test_peptide_model import fixture as peptide_fixture
    QtTest = import_module(QtCore.__name__.split(".")[0] + ".QtTest")


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class DiagramNavigationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.owner = LigandDiagram()
        self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(440, 750)
        self.owner.set_theme(PluginTheme("#333333"))
        self.owner.show()
        self.result = _fixture()
        self.owner.set_rows(self.result, [0, 1, 2, 3])
        self.returns = []
        self.owner.overview_requested.connect(lambda: self.returns.append(True))
        self.pump()

    def tearDown(self):
        if self.owner._expanded_dialog is not None:
            self.owner._expanded_dialog.close()
        self.owner.close()
        self.owner.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def indices(self):
        return [c["index"] for c in self.owner._peptide_plan["contacts"]]

    def click_contact(self, index, view=None):
        view = view or self.owner.view
        item = self.owner.number_items[index][0]
        view.ensureVisible(item)
        self.pump()
        position = view.mapFromScene(item.sceneBoundingRect().center())
        QtTest.QTest.mouseClick(view.viewport(), QtCore.Qt.LeftButton, pos=position)
        self.pump()

    def click_back(self, window=None):
        button = (window or self.owner).overview_button
        self.assertTrue(button.isVisible())
        self.assertTrue(button.isEnabled())
        QtTest.QTest.mouseClick(button, QtCore.Qt.LeftButton)
        self.pump()

    def camera(self, view):
        center = view.mapToScene(view.viewport().rect().center())
        return view.transform().m11(), (center.x(), center.y())

    def assert_camera(self, view, expected):
        actual = self.camera(view)
        self.assertAlmostEqual(actual[0], expected[0], places=6)
        for a, b in zip(actual[1], expected[1]):
            self.assertAlmostEqual(a, b, delta=2 / actual[0])

    def open_window(self):
        self.owner.enlarge_diagram()
        self.pump()
        return self.owner._expanded_dialog

    def send_back_key(self, target, window):
        window.activateWindow()
        self.app.setActiveWindow(window)
        target.setFocus()
        self.pump()
        QtTest.QTest.keyClick(target, QtCore.Qt.Key_Left, QtCore.Qt.AltModifier)
        self.pump()

    def test_sidebar_return_restores_filtered_rows_and_manual_overview_camera(self):
        original = deepcopy(self.result)
        self.owner.set_rows(self.result, [1, 3])
        self.pump()
        self.owner.zoom(2.4)
        self.owner.view.centerOn(420, 380)
        self.pump()
        expected = self.camera(self.owner.view)
        self.assertFalse(self.owner.overview_button.isVisible())
        # Table selection keeps the original overview camera; the actual button
        # dispatch below is the same route used after a diagram contact click.
        self.owner.select_source(1)
        self.pump()
        self.assertEqual(self.indices(), [1])
        self.click_back()
        self.assertEqual(self.indices(), [1, 3])
        self.assertEqual(self.owner.visible_indices, [1, 3])
        self.assertEqual(self.returns, [True])
        self.assert_camera(self.owner.view, expected)
        self.assertTrue(self.owner._manual_zoom)
        self.assertEqual(self.result, original)
        self.assertFalse(self.owner.overview_button.isVisible())
        self.assertFalse(self.owner.back_shortcut.isEnabled())

    def test_window_return_restores_its_own_camera_and_shared_filtered_scene(self):
        self.owner.set_rows(self.result, [0, 2, 3])
        window = self.open_window()
        window.diagram_view.set_scale(1.7)
        window.diagram_view.centerOn(430, 405)
        self.pump()
        expected = self.camera(window.diagram_view)
        # Source selection does not pan the independent overview camera before
        # its per-context snapshot is saved during the scene rebuild.
        self.owner.select_source(2)
        self.pump()
        self.assertEqual(self.indices(), [2])
        self.click_back(window)
        self.assertEqual(self.indices(), [0, 2, 3])
        self.assertIs(window.diagram_view.scene(), self.owner.scene)
        self.assert_camera(window.diagram_view, expected)
        self.assertEqual(self.returns, [True])
        self.assertFalse(window.overview_button.isVisible())
        self.assertFalse(window.back_shortcut.isEnabled())

    def test_alt_left_returns_once_from_each_active_surface_and_not_overview(self):
        self.click_contact(0)
        self.assertEqual(self.indices(), [0])
        self.send_back_key(self.owner.view, self.owner)
        self.assertEqual(self.indices(), [0, 1, 2, 3])
        self.assertEqual(len(self.returns), 1)
        self.send_back_key(self.owner.view, self.owner)
        self.assertEqual(len(self.returns), 1)
        window = self.open_window()
        self.click_contact(3, window.diagram_view)
        self.assertEqual(self.indices(), [3])
        self.send_back_key(window.diagram_view, window)
        self.assertEqual(self.indices(), [0, 1, 2, 3])
        self.assertEqual(len(self.returns), 2)

    def test_shortcut_does_not_capture_a_sibling_input(self):
        host = QtWidgets.QWidget()
        host.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        layout = QtWidgets.QVBoxLayout(host)
        outside = QtWidgets.QLineEdit()
        self.owner.setParent(host)
        layout.addWidget(self.owner)
        layout.addWidget(outside)
        host.resize(440, 850)
        host.show()
        try:
            self.owner.select_source(1)
            self.pump()
            self.send_back_key(outside, host)
            self.assertEqual(self.indices(), [1])
            self.assertFalse(self.returns)
            self.send_back_key(self.owner.view, host)
            self.assertEqual(self.indices(), [0, 1, 2, 3])
            self.assertEqual(self.returns, [True])
        finally:
            self.owner.setParent(None)
            host.close()
            host.deleteLater()

    def test_independent_return_remains_usable_after_owner_tab_is_hidden(self):
        self.owner.select_source(2)
        window = self.open_window()
        self.owner.hide()
        self.pump()
        self.assertTrue(window.isVisible())
        self.send_back_key(window.diagram_view, window)
        self.assertEqual(self.indices(), [0, 1, 2, 3])
        self.assertEqual(self.returns, [True])
        self.assertFalse(window.overview_button.isVisible())

    def test_filtered_out_contact_empty_filter_and_invalid_snapshot_leave_no_back_action(self):
        self.owner.select_source(3)
        self.owner.set_rows(self.result, [0])
        self.pump()
        self.assertEqual(self.indices(), [0])
        self.assertFalse(self.owner.overview_button.isVisible())
        self.assertFalse(self.owner.back_shortcut.isEnabled())
        self.owner.set_rows(self.result, [])
        self.pump()
        self.assertTrue(self.owner.has_diagram())
        self.assertEqual(self.indices(), [])
        self.assertFalse(self.owner.overview_button.isEnabled())
        broken = _fixture()
        broken["interactions"][0]["a_ids"] = ["missing-source-atom"]
        self.owner.set_rows(broken, [0])
        self.pump()
        self.assertFalse(self.owner.has_diagram())
        self.assertFalse(self.owner.peptide_controls.isVisible())
        self.assertFalse(self.owner.back_shortcut.isEnabled())
        self.owner.set_rows(None, [])
        self.assertFalse(self.owner.overview_button.isEnabled())
        self.assertFalse(self.returns)

    def test_peptide_return_preserves_source_numbering_and_exact_filter(self):
        structure, rows = peptide_fixture()
        result = dict(interactions=rows, chemical_structure=structure, parameters={})
        self.owner.set_rows(result, [1, 2, 4])
        self.pump()
        self.assertTrue(self.owner._peptide_mode)
        numbering = {c["index"]: c["number"] for c in self.owner._peptide_plan["contacts"]}
        self.click_contact(2)
        self.assertEqual(self.indices(), [2])
        self.click_back()
        self.assertEqual(set(self.indices()), {1, 2, 4})
        self.assertEqual({c["index"]: c["number"] for c in self.owner._peptide_plan["contacts"]}, numbering)
        self.assertEqual(self.returns, [True])

    def test_back_affordance_fits_narrow_dark_and_light_panels_with_visible_arrow(self):
        for base in ("#333333", "#f0f0f0"):
            self.owner.set_theme(PluginTheme(base))
            self.owner.select_source(1)
            for width in (320, 440):
                with self.subTest(base=base, width=width):
                    self.owner.resize(width, 740)
                    self.pump()
                    button = self.owner.overview_button
                    self.assertEqual(self.owner.width(), width)
                    self.assertTrue(button.isVisible())
                    self.assertTrue(self.owner.peptide_controls.rect().contains(button.geometry()))
                    self.assertTrue(self.owner.peptide_controls.rect().contains(self.owner.navigation_label.geometry()))
                    for rect in button.content_rects().values():
                        self.assertTrue(QtCore.QRectF(button.rect()).adjusted(1, 1, -1, -1).contains(rect))
                    self.assertIn("返回", button.accessibleName())
                    icon = button.icon().pixmap(16, 16).toImage()
                    self.assertFalse(icon.isNull())
                    self.assertGreater(sum(icon.pixelColor(x, y).alpha() > 0
                                           for x in range(icon.width()) for y in range(icon.height())), 15)
                    self.assertFalse(button.isCheckable())


if __name__ == "__main__":
    unittest.main()
