"""Short PyMOL docks scroll without crushing scientific drawing controls."""

from copy import deepcopy
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from tests.diagram_wait import wait_for_diagram
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge
    from interaction_inspector.ui import Inspector
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class ResponsiveLayoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.directory = TemporaryDirectory()
        settings = QtCore.QSettings(str(Path(self.directory.name) / "settings.ini"), QtCore.QSettings.IniFormat)
        self.settings_patch = patch.object(QtCore, "QSettings", return_value=settings)
        self.settings_patch.start()
        for record in list(bridge._RESULTS.values()):
            bridge.clear_result(record)
        cmd.reinitialize()
        cmd.fragment("val", "receptor")
        cmd.alter("receptor", "chain='A'")
        cmd.fragment("benzene", "ligand")
        cmd.alter("ligand", "resn='UNL'")
        cmd.translate([3.6, 0., 0.], "ligand")
        self.result = bridge.run_analysis("receptor", "ligand")
        self.assertTrue(self.result["interactions"])
        self.panel = Inspector()
        self.panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.panel.display_timer.stop()
        self.panel.source_timer.stop()
        self.panel._display_result(self.result)
        self.panel.tabs.setCurrentWidget(self.panel.ligand_diagram)
        self.panel.ligand_diagram.select_source(0)
        self.panel._set_evidence([0], 0, False)
        self.panel.resize(440, 900)
        self.panel.show()
        self.hosts = []
        self.pump()

    def tearDown(self):
        self.panel.setParent(None)
        self.panel.display_timer.stop()
        self.panel.source_timer.stop()
        self.panel.close()
        self.panel.deleteLater()
        for host in self.hosts:
            host.close()
            host.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        for record in list(bridge._RESULTS.values()):
            bridge.clear_result(record)
        cmd.reinitialize()
        self.settings_patch.stop()
        self.directory.cleanup()

    def pump(self):
        for _ in range(16):
            self.app.processEvents()

        wait_for_diagram(self.app,getattr(self.panel,"ligand_diagram",None))

    def assert_drawing_controls_do_not_overlap(self):
        graph = self.panel.ligand_diagram
        self.assertGreaterEqual(graph.view.height(), 112)
        occupied = []
        for i in range(graph.layout().count()):
            item = graph.layout().itemAt(i)
            widget = item.widget()
            if widget is not None and widget.isHidden():
                continue
            rect = item.geometry()
            if rect.height() > 0:
                occupied.append(rect)
        for before, after in zip(occupied, occupied[1:]):
            self.assertLess(before.bottom(), after.top(), (before, after))
        button = graph.overview_button
        self.assertTrue(button.isVisible())
        for rect in button.content_rects().values():
            self.assertTrue(QtCore.QRectF(button.rect()).contains(rect))

    def test_short_sidebar_keeps_controls_and_all_source_contacts_reachable(self):
        source = deepcopy(self.result["chemical_structure"])
        graph = self.panel.ligand_diagram
        for width in (320, 440):
            for height in (300, 420, 650, 900):
                with self.subTest(width=width, height=height):
                    self.panel.resize(width, height)
                    self.pump()
                    self.assertEqual(self.panel.size(), QtCore.QSize(width, height))
                    self.assert_drawing_controls_do_not_overlap()
                    self.assertEqual([c["index"] for c in graph._peptide_plan["contacts"]], [0])
                    if height <= 420:
                        self.assertGreater(self.panel.panel_scroll.verticalScrollBar().maximum(), 0)
                    self.panel.panel_scroll.ensureWidgetVisible(self.panel.save)
                    self.pump()
                    center = self.panel.save.mapTo(self.panel.panel_scroll.viewport(), self.panel.save.rect().center())
                    self.assertTrue(self.panel.panel_scroll.viewport().rect().contains(center))
        self.assertEqual(self.result["chemical_structure"], source)

    def test_terminal_can_open_and_close_without_growing_the_main_window(self):
        host = QtWidgets.QMainWindow()
        host.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        host.setCorner(QtCore.Qt.BottomRightCorner, QtCore.Qt.BottomDockWidgetArea)
        host.resize(1000, 940)
        center = QtWidgets.QWidget()
        center.setMinimumSize(100, 100)
        host.setCentralWidget(center)
        dock = QtWidgets.QDockWidget("Inspector", host)
        dock.setWidget(self.panel)
        host.addDockWidget(QtCore.Qt.RightDockWidgetArea, dock)
        terminal = QtWidgets.QDockWidget("Terminal", host)
        terminal.setWidget(QtWidgets.QPlainTextEdit())
        host.addDockWidget(QtCore.Qt.BottomDockWidgetArea, terminal)
        terminal.hide()
        self.hosts.append(host)
        host.show()
        host.resizeDocks([dock], [440], QtCore.Qt.Horizontal)
        self.pump()
        expanded_height = self.panel.height()
        terminal.show()
        host.resizeDocks([terminal], [480], QtCore.Qt.Vertical)
        self.pump()
        self.assertEqual(host.height(), 940)
        self.assertLess(self.panel.height(), expanded_height)
        self.assertGreater(self.panel.panel_scroll.verticalScrollBar().maximum(), 0)
        self.assert_drawing_controls_do_not_overlap()
        terminal.hide()
        self.pump()
        self.assertGreater(self.panel.height(), expanded_height-10)
        self.assertEqual(self.panel.panel_scroll.verticalScrollBar().maximum(), 0)
        self.assertGreater(self.panel.ligand_diagram.view.height(), 112)

    def test_expanded_evidence_cannot_take_the_chemical_toolbar_space(self):
        self.panel._evidence_collapsed = False
        self.panel._set_evidence([0], 0, False)
        for height in (300, 420, 900):
            self.panel.resize(320, height)
            self.pump()
            self.assert_drawing_controls_do_not_overlap()
            self.assertGreaterEqual(self.panel.detail.scroll.height(), 60)
        self.panel.ligand_diagram.overview_button.click()
        self.pump()
        self.assertIsNone(self.panel.ligand_diagram._peptide_detail_index)
        self.assertEqual(len(self.panel.ligand_diagram._peptide_plan["contacts"]), len(self.result["interactions"]))


if __name__ == "__main__":
    unittest.main()
