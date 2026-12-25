"""Runtime event-dispatch overhead, opaque-corner menu factory, dialog_kit, and export_io tests."""
import importlib.util
import os
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch
from xml.etree import ElementTree as ET

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

try:
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets
    from interaction_inspector import controls, dialog_kit, export_io
    from interaction_inspector.theme import PANEL_STYLE, PluginTheme
    from interaction_inspector.ui import Inspector
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt required")
class RuntimeFoundationPerformanceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self._widgets = []

    def tearDown(self):
        for w in reversed(self._widgets):
            try:
                if hasattr(w, "ligand_diagram"):
                    w.ligand_diagram.cancel_layout()
                w.close()
                w.deleteLater()
            except RuntimeError:
                pass
        for _ in range(4):
            self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def _track(self, widget):
        self._widgets.append(widget)
        widget.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        return widget

    def test_legacy_filters_removed_and_plugin_and_foreign_mouse_move_dispatch_is_fast(self):
        self.assertIsNone(importlib.util.find_spec("interaction_inspector.fluent"))
        self.assertFalse(hasattr(controls, "install_control_style"))
        self.assertFalse(hasattr(controls, "ChevronStyle"))

        bare_btn = self._track(QtWidgets.QPushButton("Run"))
        bare_btn.show()
        foreign = self._track(QtWidgets.QWidget())
        foreign.show()
        insp = self._track(Inspector())
        insp.show()
        self.app.processEvents()

        # Warm up
        pos = QtCore.QPointF(1.0, 1.0)
        def _mouse_move():
            return QtGui.QMouseEvent(
                QtCore.QEvent.MouseMove, pos,
                QtCore.Qt.NoButton, QtCore.Qt.NoButton, QtCore.Qt.NoModifier,
            )

        for _ in range(500):
            self.app.sendEvent(bare_btn, _mouse_move())
            self.app.sendEvent(insp.run_button, _mouse_move())
            self.app.sendEvent(foreign, _mouse_move())

        n_events = 50_000
        # Run 3 interleaved passes and compare median to avoid OS scheduler jitter.
        bare_times, btn_times, foreign_times = [], [], []
        for _ in range(3):
            t0 = time.perf_counter()
            for _ in range(n_events):
                self.app.sendEvent(bare_btn, _mouse_move())
            bare_times.append(time.perf_counter() - t0)

            t1 = time.perf_counter()
            for _ in range(n_events):
                self.app.sendEvent(insp.run_button, _mouse_move())
            btn_times.append(time.perf_counter() - t1)

            t2 = time.perf_counter()
            for _ in range(n_events):
                self.app.sendEvent(foreign, _mouse_move())
            foreign_times.append(time.perf_counter() - t2)

        bare_med = sorted(bare_times)[1]
        btn_med = sorted(btn_times)[1]
        foreign_med = sorted(foreign_times)[1]
        plugin_ratio = btn_med / max(1e-6, bare_med)
        foreign_ratio = foreign_med / max(1e-6, bare_med)
        self.assertLess(
            plugin_ratio, 1.5,
            f"50k MouseMove on Inspector.run_button too slow: {plugin_ratio:.2f}x "
            f"({btn_med*1000:.1f}ms vs bare {bare_med*1000:.1f}ms)",
        )
        self.assertLess(
            foreign_ratio, 2.0,
            f"50k MouseMove on foreign widget too slow: {foreign_ratio:.2f}x "
            f"({foreign_med*1000:.1f}ms vs bare {bare_med*1000:.1f}ms)",
        )

    def test_make_menu_and_prepare_menu_guarantee_opaque_corners_and_avoid_redundant_palette(self):
        parent = self._track(QtWidgets.QWidget())
        dark = PluginTheme("#333333")
        light = PluginTheme("#eeeeee")
        parent.theme = dark

        menu = self._track(dialog_kit.make_menu(parent, dark))
        sub = dialog_kit.prepare_menu(menu.addMenu("Details"), dark)
        sub.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        for value in (menu, sub):
            self.assertFalse(value.testAttribute(QtCore.Qt.WA_TranslucentBackground))
            self.assertFalse(value.testAttribute(QtCore.Qt.WA_NoSystemBackground))
            self.assertTrue(value.testAttribute(QtCore.Qt.WA_StyledBackground))
            self.assertTrue(value.autoFillBackground())
            self.assertEqual(value.palette().color(QtGui.QPalette.Window).name(), "#333333")
        # QSS may turn autoFillBackground off because the style now paints
        # the complete opaque surface; verify the actual grabbed corners as well.
        for value in (menu, sub):
            value.setStyleSheet("QMenu {background:#333333; border:1px solid #555555; border-radius:0px;}")
            value.addAction("Inspect contact")
            value.resize(180, 90)
            image = value.grab().toImage()
            self.assertFalse(image.isNull())
            for x, y in ((0, 0), (image.width() - 1, 0), (0, image.height() - 1), (image.width() - 1, image.height() - 1)):
                color = image.pixelColor(x, y)
                self.assertEqual(color.alpha(), 255)
                self.assertGreater(max(color.red(), color.green(), color.blue()), 0)

        dialog_kit.prepare_menu(menu, dark)
        with patch.object(menu, "setPalette", wraps=menu.setPalette) as setter:
            dialog_kit.prepare_menu(menu, dark)
            dialog_kit.prepare_menu(menu, dark)
            self.assertEqual(setter.call_count, 0)
            dialog_kit.prepare_menu(menu, light)
            self.assertEqual(setter.call_count, 1)
            self.assertEqual(menu.palette().color(QtGui.QPalette.Window).name(), "#eeeeee")
            changed = QtGui.QPalette(menu.palette())
            changed.setColor(QtGui.QPalette.Window, QtGui.QColor("#ff0000"))
            menu.setPalette(changed)
            dialog_kit.prepare_menu(menu, light)
            self.assertEqual(menu.palette().color(QtGui.QPalette.Window).name(), "#eeeeee")

    def test_dialog_kit_scaffolding_table_headers_delegates_and_zoom_pill(self):
        theme = PluginTheme("#2b2e34")
        dlg = self._track(QtWidgets.QDialog())
        chrome = dialog_kit.configure_dialog(
            dlg, "Demo Dialog", "Subtitle",
            theme=theme, size=(520, 360), min_size=(400, 280), object_name="iiDemoDialog",
        )
        self.assertTrue(dlg.property("iiDialog"))
        self.assertEqual(dlg.objectName(), "iiDemoDialog")
        self.assertIn('[iiDialog="true"]', dlg.styleSheet())
        self.assertEqual(chrome.layout.contentsMargins().left(), 16)
        self.assertEqual(chrome.layout.spacing(), 8)

        table = QtWidgets.QTableWidget(2, 3, dlg)
        table.setHorizontalHeaderLabels(["Status", "Type", "Occupancy"])
        header = dialog_kit.apply_table_header_style(table, theme, row_height=30)
        self.assertTrue(any(s.objectName() == "fusion" for s in header.findChildren(QtWidgets.QStyle)))
        self.assertEqual(table.verticalHeader().defaultSectionSize(), 30)
        self.assertEqual(table.frameShape(), QtWidgets.QFrame.NoFrame)
        self.assertEqual(header.viewport().palette().color(QtGui.QPalette.Window).name(), theme.values["raised"])

        it0 = QtWidgets.QTableWidgetItem("共同")
        it0.setData(QtCore.Qt.UserRole + 1, "shared")
        it1 = QtWidgets.QTableWidgetItem("氢键\n候选")
        it1.setData(QtCore.Qt.UserRole + 2, "hbond")
        it2 = QtWidgets.QTableWidgetItem("75.0%")
        it2.setData(QtCore.Qt.UserRole + 1, 0.75)
        it2.setData(QtCore.Qt.UserRole + 2, "hbond")
        table.setItem(0, 0, it0)
        table.setItem(0, 1, it1)
        table.setItem(0, 2, it2)
        table.setItemDelegate(dialog_kit.TypeDotDelegate(dlg, dot_column=1, pill_column=0, pill_role=QtCore.Qt.UserRole + 1))
        table.setItemDelegateForColumn(2, dialog_kit.BarCellDelegate(dlg))
        chrome.layout.addWidget(table, 1)

        pill = dialog_kit.ZoomPill(dlg)
        steps, fits = [], []
        pill.zoom_step_requested.connect(steps.append)
        pill.fit_requested.connect(lambda: fits.append(True))
        pill.zoom_in.click()
        pill.zoom_out.click()
        pill.fit_button.click()
        pill.set_scale(1.25)
        self.assertEqual(len(steps), 2)
        self.assertEqual(fits, [True])
        self.assertEqual(pill.zoom_readout.text(), "125%")
        chrome.layout.addWidget(pill)

        dlg.show()
        self.app.processEvents()
        self.assertFalse(dlg.grab().toImage().isNull())

    def test_export_io_atomic_png_svg_and_clipboard(self):
        img = QtGui.QImage(32, 24, QtGui.QImage.Format_ARGB32_Premultiplied)
        img.fill(QtGui.QColor("#1f85e5"))
        with tempfile.TemporaryDirectory() as td:
            png_path = Path(td) / "test.png"
            self.assertTrue(export_io.save_png_atomic(png_path, img))
            loaded = QtGui.QImage(str(png_path))
            self.assertFalse(loaded.isNull())
            self.assertEqual((loaded.width(), loaded.height()), (32, 24))

            svg_path = Path(td) / "test.svg"
            self.assertTrue(
                export_io.save_svg_atomic(
                    svg_path,
                    (64, 48),
                    lambda painter: painter.fillRect(0, 0, 64, 48, QtGui.QColor("#333333")),
                    title="A & B <Test>",
                    description="Notes & <tags>",
                )
            )
            raw_svg = svg_path.read_text(encoding="utf-8")
            self.assertNotIn("&amp;amp;", raw_svg)
            root = ET.fromstring(raw_svg)
            ns = "{http://www.w3.org/2000/svg}"
            self.assertEqual(root.find(ns + "title").text, "A & B <Test>")
            self.assertEqual(root.find(ns + "desc").text, "Notes & <tags>")

        self.assertTrue(export_io.copy_pixmap_to_clipboard(img))


if __name__ == "__main__":
    unittest.main()
