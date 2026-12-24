"""Regression tests for automatic screen-geometry fitting across all popup dialogs."""

import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

try:
    from pymol import cmd
    from interaction_inspector import bridge
    from interaction_inspector.qt_compat import QtCore, QtWidgets
    from interaction_inspector.about import AboutDialog
    from interaction_inspector.batch_dialog import BatchScreeningDialog
    from interaction_inspector.diagnostics import AtomFilterDialog
    from interaction_inspector.diagram_export import DiagramExportDialog
    from interaction_inspector.diagram_window import DiagramWindow
    from interaction_inspector.dialog_kit import (
        _window_frame_margins,
        fit_on_show,
        fit_window_to_screen,
        screen_available_geometry,
    )
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.i18n import get_language, set_language
    from interaction_inspector.interface_area_dialog import InterfaceAreaDialog
    from interaction_inspector.scene_export import SceneExportDialog
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.ui import Inspector
except ImportError:
    cmd = None
    QtWidgets = None


QW = QtWidgets.QWidget if QtWidgets is not None else None


def _in_scroll_area(widget, top):
    parent = widget.parentWidget()
    while parent is not None and parent is not top:
        if isinstance(parent, QtWidgets.QScrollArea):
            return True
        parent = parent.parentWidget()
    return False


@unittest.skipIf(cmd is None or QtWidgets is None, "Native PyMOL/Qt runtime required")
class DialogScreenFitTests(unittest.TestCase):
    """Verify every popup dialog/window auto-fits current screen bounds without bottom clipping."""

    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self._prev_lang = get_language()
        set_language("zh_CN", persist=False)
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.pseudoatom("sf_rec", name="N", elem="N", pos=[0.0, 0.0, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("sf_rec", name="CA", elem="C", pos=[1.4, 0.0, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("sf_rec", name="CB", elem="C", pos=[2.2, 1.2, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("sf_rec", name="O", elem="O", pos=[2.0, -1.0, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("sf_lig", name="C1", elem="C", pos=[5.5, 1.2, 0.0], resn="LIG", chain="B", resi="1", hetatm=1)
        cmd.pseudoatom("sf_lig", name="C2", elem="C", pos=[6.8, 1.2, 0.0], resn="LIG", chain="B", resi="1", hetatm=1)
        cmd.pseudoatom("sf_lig", name="O1", elem="O", pos=[4.8, -1.0, 0.0], resn="LIG", chain="B", resi="1", hetatm=1)
        cmd.bond("sf_lig and name C1", "sf_lig and name C2")
        cmd.bond("sf_lig and name C1", "sf_lig and name O1")
        cmd.alter("all", "q=1.0")
        self.theme = PluginTheme("#2b2b2b")
        self.widgets = []

    def tearDown(self):
        set_language(self._prev_lang, persist=False)
        for widget in reversed(self.widgets):
            try:
                if hasattr(widget, "ligand_diagram"):
                    widget.ligand_diagram.cancel_layout()
                if hasattr(widget, "cancel_and_release"):
                    widget.cancel_and_release()
                widget.close()
                widget.deleteLater()
            except RuntimeError:
                pass
        self.pump(8)
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)

    def pump(self, count=5):
        for _ in range(count):
            self.app.processEvents()

    def _track(self, widget):
        widget.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        self.widgets.append(widget)
        return widget

    def _build_panel_with_result(self):
        panel = self._track(Inspector())
        panel.resize(420, 760)
        panel.ligand_diagram.set_async_layout(False)
        result = bridge.run_analysis("sf_rec", "sf_lig", name="sf_run")
        panel._commit_result(result)
        panel.tabs.setCurrentWidget(panel.ligand_diagram)
        panel.show()
        self.pump(10)
        self.assertTrue(panel.ligand_diagram.has_diagram())
        return panel, result

    def _build_all_ten_dialogs(self, panel, result):
        panel._ensure_settings_built()
        settings_dlg = panel.settings_dialog
        settings_dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        atom_dlg = self._track(AtomFilterDialog(panel, theme=self.theme))
        atom_dlg.set_result(result)
        return [
            ("DiagramExportDialog", self._track(DiagramExportDialog(panel.ligand_diagram, panel, theme=self.theme))),
            ("SceneExportDialog", self._track(SceneExportDialog(result, panel, theme=self.theme))),
            ("EnsembleDialog", self._track(EnsembleDialog(panel, selection_a="sf_rec", selection_b="sf_lig", theme=self.theme))),
            ("FingerprintDialog", self._track(FingerprintDialog(panel, records=[result], theme=self.theme))),
            ("InterfaceAreaDialog", self._track(InterfaceAreaDialog(panel, result=result, theme=self.theme))),
            ("BatchScreeningDialog", self._track(BatchScreeningDialog(panel, theme=self.theme))),
            ("SettingsDialog", settings_dlg),
            ("DiagramWindow", self._track(DiagramWindow(panel.ligand_diagram))),
            ("AboutDialog", self._track(AboutDialog(panel, theme=self.theme))),
            ("AtomFilterDialog", atom_dlg),
        ]

    def _assert_fits_rect(self, name, dlg, avail_rect, *, check_width_strict=True):
        sz = QW.size(dlg)
        msh = QW.minimumSizeHint(dlg)
        pos = QW.frameGeometry(dlg).topLeft()
        fl, ft, fr, fb = _window_frame_margins(dlg)
        frame_w, frame_h = fl + fr, ft + fb
        outer = QtCore.QRect(pos.x(), pos.y(), sz.width() + frame_w, sz.height() + frame_h)

        if check_width_strict:
            self.assertLessEqual(
                sz.width(), avail_rect.width() - frame_w,
                f"{name}: width {sz.width()} + frame {frame_w} exceeds screen width {avail_rect.width()}",
            )
            self.assertTrue(
                avail_rect.contains(outer),
                f"{name}: outer frame {outer} not contained in {avail_rect}",
            )
        else:
            self.assertGreaterEqual(outer.top(), avail_rect.top(), f"{name}: top clipped above {avail_rect}")
            self.assertLessEqual(outer.bottom(), avail_rect.bottom(), f"{name}: bottom clipped below {avail_rect}")

        self.assertLessEqual(
            sz.height(), avail_rect.height() - frame_h,
            f"{name}: height {sz.height()} + frame {frame_h} exceeds screen height {avail_rect.height()}",
        )
        self.assertLessEqual(
            msh.height(), sz.height(),
            f"{name}: internal minimumSizeHint height {msh.height()} exceeds fitted height {sz.height()}",
        )

        # Every non-scrolled visible push button (especially bottom footer actions) must lie inside dialog height
        footer_buttons = [
            btn for btn in dlg.findChildren(QtWidgets.QPushButton)
            if btn.isVisible() and not btn.isHidden() and not _in_scroll_area(btn, dlg)
        ]
        self.assertTrue(footer_buttons, f"{name}: expected visible action buttons")
        for btn in footer_buttons:
            bottom_right = btn.mapTo(dlg, QtCore.QPoint(btn.width(), btn.height()))
            self.assertLessEqual(
                bottom_right.y(), sz.height(),
                f"{name}: button {btn.text()!r} bottom y={bottom_right.y()} clipped past dialog height={sz.height()}",
            )

    def test_fit_window_to_screen_across_common_and_multimonitor_geometries(self):
        cases = (
            ("150pct_1080p", QtCore.QRect(0, 0, 1280, 660), (1280, 860), (800, 600)),
            ("laptop_768p", QtCore.QRect(0, 0, 1366, 728), (1280, 860), (800, 600)),
            ("125pct_1080p", QtCore.QRect(0, 0, 1536, 824), (1280, 860), (800, 600)),
            ("desktop_1080p", QtCore.QRect(0, 0, 1920, 1040), (1100, 820), (680, 460)),
            ("neg_monitor", QtCore.QRect(-1920, 0, 1920, 1040), (1280, 860), (720, 460)),
            ("tiny_netbook", QtCore.QRect(0, 0, 1024, 600), (1100, 820), (800, 600)),
        )
        for tag, rect, pref, mins in cases:
            with self.subTest(screen=tag):
                self.assertEqual(screen_available_geometry(available_rect=rect), rect)
                win = self._track(QtWidgets.QDialog())
                fit_window_to_screen(win, preferred_size=pref, min_size=mins, available_rect=rect)
                sz = QW.size(win)
                ms = QW.minimumSize(win)
                pos = QW.frameGeometry(win).topLeft()
                fl, ft, fr, fb = _window_frame_margins(win)
                outer = QtCore.QRect(pos.x(), pos.y(), sz.width() + fl + fr, sz.height() + ft + fb)
                self.assertTrue(rect.contains(outer), f"{tag}: {outer} not inside {rect}")
                self.assertLessEqual(ms.width(), sz.width())
                self.assertLessEqual(ms.height(), sz.height())
                if tag in ("desktop_1080p", "neg_monitor"):
                    # Normal/large screens preserve the exact preferred desktop size
                    self.assertEqual((sz.width(), sz.height()), pref)
                else:
                    self.assertLessEqual(sz.height(), rect.height() - (ft + fb))

    def test_fit_window_to_screen_tolerates_shadowed_size_attribute(self):
        class _ShadowDialog(QtWidgets.QDialog):
            def __init__(self):
                super().__init__()
                self.size = QtWidgets.QComboBox(self)

        dlg = self._track(_ShadowDialog())
        rect = QtCore.QRect(0, 0, 1280, 660)
        fit_window_to_screen(dlg, preferred_size=(900, 800), min_size=(500, 400), available_rect=rect)
        sz = QW.size(dlg)
        self.assertLessEqual(sz.height(), 660 - 44)
        self.assertGreaterEqual(sz.width(), 500)

    def test_all_ten_dialogs_fit_1280x660_and_1536x824_without_bottom_clipping(self):
        panel, result = self._build_panel_with_result()
        for screen_label, rect in (
            ("1280x660", QtCore.QRect(0, 0, 1280, 660)),
            ("1536x824", QtCore.QRect(0, 0, 1536, 824)),
            ("neg_monitor", QtCore.QRect(-1920, 0, 1920, 1040)),
        ):
            for name, dlg in self._build_all_ten_dialogs(panel, result):
                with self.subTest(screen=screen_label, dialog=name):
                    fitter = getattr(dlg, "_ii_screen_fitter", None)
                    self.assertIsNotNone(fitter, f"{name} is missing fit_on_show hook")
                    fitter.available_rect = rect
                    fitter._shown_once = False
                    dlg.show()
                    self.pump(6)
                    self._assert_fits_rect(name, dlg, rect, check_width_strict=True)
                    if name == "DiagramExportDialog":
                        self.assertIsInstance(dlg.controls_scroll, QtWidgets.QScrollArea)
                        self.assertTrue(dlg.controls_scroll.widgetResizable())
                        self.assertEqual(
                            dlg.controls_scroll.horizontalScrollBarPolicy(),
                            QtCore.Qt.ScrollBarAlwaysOff,
                        )
                        for widget in (dlg.message, dlg.copy_button, dlg.export_button):
                            br = widget.mapTo(dlg, QtCore.QPoint(widget.width(), widget.height()))
                            self.assertLessEqual(br.y(), QW.size(dlg).height())
                    if name == "SettingsDialog":
                        dlg.hide()
                    else:
                        dlg.close()

    def test_all_ten_dialogs_fit_1280x660_in_english_without_vertical_clipping(self):
        set_language("en_US", persist=False)
        panel, result = self._build_panel_with_result()
        rect = QtCore.QRect(0, 0, 1280, 660)
        strict_width = self.app.platformName().lower() != "offscreen"
        for name, dlg in self._build_all_ten_dialogs(panel, result):
            with self.subTest(dialog=name):
                dlg._ii_screen_fitter.available_rect = rect
                dlg._ii_screen_fitter._shown_once = False
                dlg.show()
                self.pump(6)
                self._assert_fits_rect(name, dlg, rect, check_width_strict=strict_width)
                if name == "SettingsDialog":
                    dlg.hide()
                else:
                    dlg.close()

    def test_all_ten_dialogs_fit_extreme_1024x600_screen_in_zh_cn(self):
        panel, result = self._build_panel_with_result()
        rect = QtCore.QRect(0, 0, 1024, 600)
        for name, dlg in self._build_all_ten_dialogs(panel, result):
            with self.subTest(dialog=name):
                dlg._ii_screen_fitter.available_rect = rect
                dlg._ii_screen_fitter._shown_once = False
                dlg.show()
                self.pump(6)
                self._assert_fits_rect(name, dlg, rect, check_width_strict=True)
                if name == "SettingsDialog":
                    dlg.hide()
                else:
                    dlg.close()

    def test_cached_dialog_reclamp_on_smaller_screen_and_preserves_valid_user_resize(self):
        panel, result = self._build_panel_with_result()
        dlg = self._track(EnsembleDialog(panel, selection_a="sf_rec", selection_b="sf_lig", theme=self.theme))
        large = QtCore.QRect(0, 0, 1920, 1040)
        small = QtCore.QRect(0, 0, 1280, 660)

        # 1. Initial open on large 1080p screen uses full preferred size 1280x860
        dlg._ii_screen_fitter.available_rect = large
        dlg.show()
        self.pump(4)
        self.assertEqual((dlg.width(), dlg.height()), (1280, 860))

        # 2. Hide and re-open on smaller 1280x660 screen -> automatically re-clamps inside bounds
        dlg.hide()
        self.pump(2)
        dlg._ii_screen_fitter.available_rect = small
        dlg.show()
        self.pump(4)
        self._assert_fits_rect("EnsembleDialog_reopen_small", dlg, small)

        # 3. User manually resizes smaller within bounds and moves inside screen -> re-open preserves it!
        dlg.resize(860, 490)
        dlg.move(120, 40)
        self.pump(2)
        dlg.hide()
        self.pump(2)
        dlg.show()
        self.pump(4)
        self.assertEqual((dlg.width(), dlg.height()), (860, 490))
        self.assertEqual((dlg.x(), dlg.y()), (120, 40))

        # 4. If cached dialog drifts partially off-screen, re-open clamps position while keeping size
        dlg.hide()
        dlg.move(1050, 420)
        self.pump(2)
        dlg.show()
        self.pump(4)
        self.assertEqual((dlg.width(), dlg.height()), (860, 490))
        self._assert_fits_rect("EnsembleDialog_reclamp_pos", dlg, small)

    def test_standalone_floating_dock_fits_small_screen(self):
        dock = self._track(QtWidgets.QDockWidget("Interaction Inspector"))
        dock.setWidget(QtWidgets.QWidget())
        small = QtCore.QRect(0, 0, 1280, 660)
        fit_on_show(dock, preferred_size=(440, 740), min_size=(320, 420), center=True, available_rect=small)
        dock.show()
        self.pump(4)
        fl, ft, fr, fb = _window_frame_margins(dock)
        self.assertLessEqual(dock.height(), small.height() - (ft + fb))
        outer = QtCore.QRect(dock.x(), dock.y(), dock.width() + fl + fr, dock.height() + ft + fb)
        self.assertTrue(small.contains(outer))

    def test_ensemble_hotspot_legend_note_is_unclipped_at_1280x660(self):
        panel, _result = self._build_panel_with_result()
        rect = QtCore.QRect(0, 0, 1280, 660)
        for lang in ("zh_CN", "en_US"):
            with self.subTest(lang=lang):
                set_language(lang, persist=False)
                dlg = self._track(EnsembleDialog(panel, selection_a="sf_rec", selection_b="sf_lig", theme=self.theme))
                dlg._ii_screen_fitter.available_rect = rect
                dlg.hotspot_legend_bar.show()
                dlg.show()
                self.pump(6)
                self._assert_fits_rect(
                    f"EnsembleDialog_hotspot_{lang}",
                    dlg,
                    rect,
                    check_width_strict=(self.app.platformName().lower() != "offscreen"),
                )
                note = dlg.hotspot_note_label
                self.assertTrue(note.wordWrap())
                needed_h = note.heightForWidth(note.width()) if note.hasHeightForWidth() else note.sizeHint().height()
                self.assertGreaterEqual(note.height(), needed_h)
                if self.app.platformName().lower() != "offscreen":
                    self.assertGreaterEqual(note.width(), note.fontMetrics().horizontalAdvance(note.text()))
                dlg.close()


if __name__ == "__main__":
    unittest.main()
