"""Tests for the Workbench Ribbon (Option A) UI layout, chips, dock, and SASA KPI cards."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge
    from interaction_inspector.interface_area_dialog import (
        InterfaceAreaDialog,
        _BURIAL_RATIO_ROLE,
        _BURIAL_SIDE_ROLE,
    )
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.ui import Inspector
    from interaction_inspector.ui_widgets import KINDS
    from tests.diagram_wait import wait_for_diagram
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class WorkbenchUITests(unittest.TestCase):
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
        cmd.fragment("val", "wb_rec")
        cmd.alter("wb_rec", "chain='A'")
        cmd.fragment("benzene", "wb_lig")
        cmd.alter("wb_lig", "resn='UNL'")
        cmd.translate([3.6, 0.0, 0.0], "wb_lig")
        self.panel = Inspector()
        self.panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.panel.display_timer.stop()
        self.panel.source_timer.stop()
        self.panel.resize(400, 820)
        self.panel.show()
        self.pump()

    def tearDown(self):
        self.panel._cancel_on_destroy()
        self.panel.display_timer.stop()
        self.panel.source_timer.stop()
        self.panel.close()
        self.panel.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        for record in list(bridge._RESULTS.values()):
            bridge.clear_result(record)
        cmd.reinitialize()
        self.settings_patch.stop()
        self.directory.cleanup()

    def pump(self, turns=8):
        for _ in range(turns):
            self.app.processEvents()
        wait_for_diagram(self.app, getattr(self.panel, "ligand_diagram", None))

    def wait(self, predicate, seconds=12):
        start = monotonic()
        while predicate() and monotonic() - start < seconds:
            self.app.processEvents()
        self.assertFalse(predicate(), "Timed out waiting for async job")

    def test_header_actions_context_card_chips_and_bottom_tool_dock(self):
        # Before analysis: workspace bar hidden; unique 1-receptor+1-ligand pair auto-selected -> ensemble enabled
        self.assertTrue(self.panel.workspace_bar.isHidden())
        self.assertTrue(self.panel.workspace_count_badge.isHidden())
        self.assertTrue(self.panel.tools_tool_button.isEnabled())
        self.assertTrue(self.panel.comparison_action.isEnabled())
        self.assertTrue(self.panel.ensemble_action.isEnabled())
        self.assertFalse(self.panel.interface_area_action.isEnabled())
        # Clearing target B disables pre-analysis ensemble launch
        saved_b = self.panel.selectors[1].currentText()
        self.panel.selectors[1].setCurrentText("")
        self.panel.validate_selections()
        self.assertFalse(self.panel.ensemble_action.isEnabled())
        self.panel.selectors[1].setCurrentText(saved_b)
        self.panel.validate_selections()
        self.assertTrue(self.panel.ensemble_action.isEnabled())
        self.assertIn(self.panel.project_open_action, self.panel.project_menu.actions())
        self.assertIn(self.panel.project_save_action, self.panel.project_menu.actions())
        self.assertIn(self.panel.project_report_action, self.panel.project_menu.actions())

        # Commit a real analysis: single system keeps workspace bar collapsed for progressive disclosure
        result = bridge.run_analysis("wb_rec", "wb_lig", name="wb_run_1")
        self.panel._commit_result(result)
        self.pump()

        self.assertTrue(self.panel.workspace_bar.isHidden())
        self.assertFalse(self.panel.workspace_count_badge.isHidden())
        self.assertEqual(self.panel.workspace_count_badge.text(), "1 体系")
        self.assertFalse(self.panel.source_row.isHidden())
        self.assertTrue(self.panel.status_area.isHidden())
        self.assertIn("原子", self.panel.context_meta_label.text())
        self.assertTrue(self.panel.result_label.text())

        # Inline colored type chips are visible and interactive
        self.assertFalse(self.panel.cards.popup_only)
        self.assertFalse(self.panel.cards.isHidden())
        initial_count = len(self.panel.visible_indices)
        self.assertGreater(initial_count, 0)
        chip = self.panel.cards.filters["hydrophobic"]
        self.assertTrue(chip.isChecked())
        chip.click()
        self.pump()
        self.assertFalse(chip.isChecked())
        self.assertEqual(len(self.panel.visible_indices), 0)
        self.panel.cards.all_button.click()
        self.pump()
        self.assertEqual(len(self.panel.visible_indices), initial_count)

        # Warning pill toggles to warnings tab
        warn_count = len(result["warnings"])
        self.assertEqual(self.panel.status_button.text(), str(warn_count))
        self.assertEqual(bool(self.panel.status_button.property("hasWarnings")), bool(warn_count))
        self.panel.status_button.click()
        self.pump()
        self.assertIs(self.panel.tabs.currentWidget(), self.panel.warnings)

        # Consolidated Tools menu actions mirror analysis availability
        self.assertTrue(self.panel.tools_tool_button.isEnabled())
        self.assertTrue(self.panel.comparison_action.isEnabled())
        self.assertTrue(self.panel.ensemble_action.isEnabled())
        self.assertTrue(self.panel.interface_area_action.isEnabled())
        self.assertIn(self.panel.comparison_action, self.panel.tools_menu.actions())
        self.assertIn(self.panel.ensemble_action, self.panel.tools_menu.actions())
        self.assertIn(self.panel.interface_area_action, self.panel.tools_menu.actions())

        # Expanding targets restores status_area cleanly
        self.panel.edit_targets_button.click()
        self.pump()
        self.assertFalse(self.panel.target_editor.isHidden())
        self.assertFalse(self.panel.status_area.isHidden())

    def test_streamlined_diagram_edit_strip_and_floating_zoom_overlay(self):
        result = bridge.run_analysis("wb_rec", "wb_lig", name="wb_run_diagram")
        self.panel._commit_result(result)
        self.panel.tabs.setCurrentWidget(self.panel.ligand_diagram)
        self.pump(16)
        graph = self.panel.ligand_diagram
        self.assertTrue(graph.edit_controls.compact_toolbar)
        self.assertFalse(graph.edit_controls.mode_switch.isHidden())
        self.assertTrue(graph.edit_controls.isHidden())
        self.assertTrue(graph.edit_controls.tools.isHidden())

        # Switching to edit mode reveals the contextual edit strip
        graph.edit_controls.edit.click()
        self.pump()
        self.assertFalse(graph.edit_controls.isHidden())
        self.assertFalse(graph.edit_controls.tools.isHidden())

        # Back to browse mode hides the contextual strip completely
        graph.edit_controls.browse.click()
        self.pump()
        self.assertTrue(graph.edit_controls.isHidden())

        # Floating zoom overlay sits inside viewport and tracks scale
        self.assertTrue(graph.view.viewport().rect().contains(graph.zoom_overlay.geometry().center()))
        before_text = graph.zoom_readout.text()
        graph.zoom_in.click()
        self.pump()
        self.assertNotEqual(graph.zoom_readout.text(), before_text)

    def test_interface_area_dialog_kpi_cards_and_burial_delegate_roles(self):
        result = bridge.run_analysis("wb_rec", "wb_lig", name="wb_run_sasa")
        dialog = InterfaceAreaDialog(parent=self.panel, result=result, theme=PluginTheme("#2b2d30"))
        dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        dialog.show()
        self.pump()
        try:
            self.assertTrue(dialog.progress.isHidden())
            dialog.samples.setCurrentIndex(0)
            dialog.run()
            self.wait(lambda: dialog._job is not None)
            self.pump()
            self.assertTrue(dialog.progress.isHidden())
            for key in ("a", "b", "total", "mean"):
                self.assertIn("Å²", dialog.kpi_values[key].text())
            self.assertGreater(dialog.table.rowCount(), 0)
            pct_item = dialog.table.item(0, 5)
            self.assertIsNotNone(pct_item.data(_BURIAL_RATIO_ROLE))
            self.assertIn(pct_item.data(_BURIAL_SIDE_ROLE), ("A", "B"))
            # Theme switch across light and dark keeps tokens consistent
            for base in ("#f2f4f7", "#27292d"):
                theme = PluginTheme(base)
                dialog.set_theme(theme)
                self.assertEqual(dialog.theme.background, base)
        finally:
            dialog.close()
            dialog.deleteLater()

    def test_category_colors_are_distinct_and_legible_on_dark_and_light_themes(self):
        for base in ("#27292d", "#f4f5f7"):
            theme = PluginTheme(base)
            resolved = {kind: theme.category(hex_color) for kind, (_, hex_color) in KINDS.items()}
            self.assertEqual(len(set(resolved.values())), len(KINDS))
            for color in resolved.values():
                self.assertNotEqual(color, theme.values["muted"])


if __name__ == "__main__":
    unittest.main()
