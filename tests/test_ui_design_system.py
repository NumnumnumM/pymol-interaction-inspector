"""Design-system, control-height parity, form-alignment, and progressive-disclosure tests."""

import os
from pathlib import Path
import re
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

PACKAGE_DIR = Path(__file__).resolve().parents[1] / "interaction_inspector"

try:
    from pymol import cmd
    from interaction_inspector.qt_compat import QtCore, QtWidgets
    from interaction_inspector import bridge
    from interaction_inspector.about import AboutDialog
    from interaction_inspector.batch_dialog import BatchScreeningDialog
    from interaction_inspector.diagnostics import AtomFilterDialog
    from interaction_inspector.diagram_export import DiagramExportDialog
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.interface_area_dialog import InterfaceAreaDialog
    from interaction_inspector.scene_export import SceneExportDialog
    from interaction_inspector.targets import LigandTargetDialog
    from interaction_inspector.theme import CONTROL_HEIGHT, PANEL_STYLE, PluginTheme
    from interaction_inspector.ui import Inspector
except ImportError:
    cmd = None
    QtWidgets = None
    CONTROL_HEIGHT = 30


class DesignTokenStaticTests(unittest.TestCase):
    """Pure-stdlib static checks verifying design-token hygiene."""

    def test_zero_half_pixel_font_sizes_in_package(self):
        offenders = []
        pattern = re.compile(r"font-size\s*:\s*\d+\.5px")
        for path in sorted(PACKAGE_DIR.glob("*.py")):
            text = path.read_text(encoding="utf-8")
            for lineno, line in enumerate(text.splitlines(), 1):
                if pattern.search(line):
                    offenders.append(f"{path.name}:{lineno}: {line.strip()}")
        self.assertEqual(offenders, [], "Half-pixel font sizes blur on Windows DPI scaling:\n" + "\n".join(offenders))

    def test_theme_defines_shared_dialog_chrome_selectors(self):
        theme_text = (PACKAGE_DIR / "theme.py").read_text(encoding="utf-8")
        for selector in (
            "#iiSectionTitle",
            "#iiDivider",
            "#iiSectionDivider",
            "#iiKpiCard",
            "#iiKpiLabel",
            "#iiKpiValue_ok",
            "build_dialog_header",
            "make_section_title",
            "make_divider",
            "align_form_labels",
            "apply_dialog_theme",
            "control_height",
            "compact_height",
            'iiDialog="true"',
            "#iiDiagramBack",
            "#iiZoomPill",
        ):
            self.assertIn(selector, theme_text)


@unittest.skipIf(cmd is None or QtWidgets is None, "Native PyMOL/Qt runtime required")
class UiDesignSystemGeometryTests(unittest.TestCase):
    """Verify exact rendered control-height parity, form alignment, and dock decluttering."""

    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.pseudoatom("ds_rec", name="N", elem="N", pos=[0.0, 0.0, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("ds_rec", name="CA", elem="C", pos=[1.4, 0.0, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("ds_rec", name="CB", elem="C", pos=[2.2, 1.2, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("ds_rec", name="O", elem="O", pos=[2.0, -1.0, 0.0], resn="ALA", chain="A", resi="10", hetatm=0)
        cmd.pseudoatom("ds_lig", name="C1", elem="C", pos=[5.5, 1.2, 0.0], resn="LIG", chain="B", resi="1", hetatm=1)
        cmd.pseudoatom("ds_lig", name="C2", elem="C", pos=[6.8, 1.2, 0.0], resn="LIG", chain="B", resi="1", hetatm=1)
        cmd.pseudoatom("ds_lig", name="O1", elem="O", pos=[4.8, -1.0, 0.0], resn="LIG", chain="B", resi="1", hetatm=1)
        cmd.bond("ds_lig and name C1", "ds_lig and name C2")
        cmd.bond("ds_lig and name C1", "ds_lig and name O1")
        cmd.pseudoatom("ds_lig2", name="C1", elem="C", pos=[5.2, 1.4, 0.2], resn="LG2", chain="C", resi="2", hetatm=1)
        cmd.pseudoatom("ds_lig2", name="C2", elem="C", pos=[6.5, 1.4, 0.2], resn="LG2", chain="C", resi="2", hetatm=1)
        cmd.bond("ds_lig2 and name C1", "ds_lig2 and name C2")
        cmd.alter("all", "q=1.0")
        self.widgets = []

    def tearDown(self):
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

    def show_widget(self, widget, size=None):
        widget.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        if size is not None:
            widget.resize(*size)
        widget.show()
        self.widgets.append(widget)
        self.pump(6)
        return widget

    def assert_uniform_height(self, widgets, expected=CONTROL_HEIGHT, tolerance=1, context=""):
        heights = [(w.objectName() or type(w).__name__, w.height()) for w in widgets]
        for label, h in heights:
            self.assertAlmostEqual(
                h, expected, delta=tolerance,
                msg=f"{context}: control {label} height={h}px != {expected}px ({heights})",
            )

    def test_metric_height_helpers_preserve_parity_and_scale_with_font(self):
        from interaction_inspector import theme as theme_mod
        from interaction_inspector.qt_compat import QtGui
        self.assertEqual(theme_mod.CONTROL_HEIGHT, 30)
        self.assertEqual(theme_mod.COMPACT_HEIGHT, 24)
        self.assertEqual(theme_mod.control_height(), 30)
        self.assertEqual(theme_mod.compact_height(), 24)
        large = QtGui.QFont("Segoe UI")
        large.setPixelSize(24)
        self.assertGreater(theme_mod.control_height(large), 30)
        self.assertGreater(theme_mod.compact_height(large), 24)

    def test_diagram_export_controls_share_exact_height_and_left_edge(self):
        panel = self.show_widget(Inspector(), (420, 760))
        panel.ligand_diagram.set_async_layout(False)
        result = bridge.run_analysis("ds_rec", "ds_lig", name="ds_run_export")
        panel._commit_result(result)
        panel.tabs.setCurrentWidget(panel.ligand_diagram)
        self.pump(12)
        self.assertTrue(panel.ligand_diagram.has_diagram())
        dlg = self.show_widget(DiagramExportDialog(panel.ligand_diagram, theme=PluginTheme("#2b2b2b")))
        inputs = [
            dlg.preset, dlg.units, dlg.width_spin, dlg.height_spin,
            dlg.dpi, dlg.background, dlg.font_scale, dlg.line_scale,
        ]
        self.assert_uniform_height(inputs, CONTROL_HEIGHT, context="DiagramExportDialog inputs")
        # All inputs across Size & Appearance sections must align vertically on both left and right edges
        xs = [w.mapTo(dlg, QtCore.QPoint(0, 0)).x() for w in inputs]
        rights = [w.mapTo(dlg, QtCore.QPoint(w.width(), 0)).x() for w in inputs]
        self.assertLessEqual(max(xs) - min(xs), 1, f"Misaligned left edges in DiagramExportDialog: {xs}")
        self.assertLessEqual(max(rights) - min(rights), 1, f"Misaligned right edges in DiagramExportDialog: {rights}")
        # Footer buttons share uniform height and font size
        footer_btns = [dlg.copy_button, dlg.export_button]
        self.assert_uniform_height(footer_btns, CONTROL_HEIGHT, context="DiagramExportDialog footer")

    def test_settings_scene_batch_area_about_and_diagnostics_control_parity(self):
        theme = PluginTheme("#2b2b2b")
        panel = self.show_widget(Inspector(), (420, 760))
        result = bridge.run_analysis("ds_rec", "ds_lig", name="ds_run_dialogs")
        panel._commit_result(result)
        self.pump(8)

        # SettingsDialog
        panel._ensure_settings_built()
        sdlg = self.show_widget(panel.settings_dialog)
        self.assert_uniform_height(
            [panel._settings_preset, panel._occupancy_policy, panel._thresholds["hbond_distance"]],
            CONTROL_HEIGHT, context="SettingsDialog",
        )

        # SceneExportDialog
        scene_dlg = self.show_widget(SceneExportDialog(result, panel))
        scene_dlg.set_theme(theme)
        self.pump(4)
        self.assert_uniform_height(
            [scene_dlg.size, scene_dlg.background, scene_dlg.title_edit, scene_dlg.pml_button, scene_dlg.copy_button],
            CONTROL_HEIGHT, context="SceneExportDialog",
        )

        # BatchScreeningDialog
        batch_dlg = self.show_widget(BatchScreeningDialog(panel, theme=theme))
        self.assert_uniform_height(
            [batch_dlg.receptor_combo, batch_dlg.search_edit, batch_dlg.refresh_button,
             batch_dlg.cancel_button, batch_dlg.run_button],
            CONTROL_HEIGHT, context="BatchScreeningDialog",
        )

        # InterfaceAreaDialog
        area_dlg = self.show_widget(InterfaceAreaDialog(panel, result=result, theme=theme))
        self.assert_uniform_height(
            [area_dlg.probe, area_dlg.samples, area_dlg.run_button, area_dlg.cancel_button,
             area_dlg.map_button, area_dlg.clear_button, area_dlg.export_button],
            CONTROL_HEIGHT, context="InterfaceAreaDialog",
        )

        # AboutDialog
        about_dlg = self.show_widget(AboutDialog(panel, theme=theme))
        self.assert_uniform_height(
            [about_dlg.github_button, about_dlg.copy_button, about_dlg.close_button],
            CONTROL_HEIGHT, context="AboutDialog",
        )

        # AtomFilterDialog (now fully themed with unified margins)
        atom_dlg = self.show_widget(AtomFilterDialog(panel, theme=theme))
        atom_dlg.set_result(result)
        self.pump(4)
        self.assertIn("iiSettings", atom_dlg.styleSheet())
        self.assertEqual(atom_dlg.layout().contentsMargins().left(), 16)

    def test_main_dock_progressive_disclosure_three_tab_nav_and_consolidated_footer(self):
        panel = self.show_widget(Inspector(), (420, 760))
        # View bar has exactly 3 primary items: pair, contact, diagram
        self.assertEqual(list(panel.view_navigation.buttons.keys()), ["pair", "contact", "diagram"])
        # Duplicate status_settings removed; consolidated footer has Tools, Stage, Export
        self.assertFalse(hasattr(panel, "status_settings"))
        self.assert_uniform_height(
            [panel.selectors[0], panel.selectors[1], panel.run_button],
            CONTROL_HEIGHT, context="Inspector target editor",
        )

        # Single system keeps workspace bar collapsed
        res1 = bridge.run_analysis("ds_rec", "ds_lig", name="ds_ws_1")
        panel._commit_result(res1)
        self.pump(8)
        self.assertTrue(panel.workspace_bar.isHidden())
        self.assert_uniform_height(
            [panel.residue_search, panel.filter_button,
             panel.tools_tool_button, panel.stage_tool_button, panel.save],
            CONTROL_HEIGHT, context="Inspector results & footer",
        )

        # Clicking "二维图" shows in-diagram sub-mode bar and switches cleanly between chemical/map
        panel.view_navigation.buttons["diagram"].click()
        self.pump(12)
        self.assertFalse(panel.diagram_mode_bar.isHidden())
        self.assertIs(panel.tabs.currentWidget(), panel.ligand_diagram)
        self.assertTrue(panel.diagram_chem_button.isChecked())
        panel.diagram_map_button.click()
        self.pump(6)
        self.assertIs(panel.tabs.currentWidget(), panel.interaction_map)
        self.assertTrue(panel.diagram_map_button.isChecked())
        panel.view_navigation.buttons["pair"].click()
        self.pump(4)
        self.assertTrue(panel.diagram_mode_bar.isHidden())

        # Adding a second distinct system automatically reveals the workspace switcher bar
        res2 = bridge.run_analysis("ds_rec", "ds_lig2", name="ds_ws_2")
        panel._commit_result(res2)
        self.pump(6)
        self.assertFalse(panel.workspace_bar.isHidden())
        self.assertEqual(panel.workspace_count_badge.text(), "2 体系")
        self.assert_uniform_height(
            [panel.workspace_selector, panel.new_workspace_button],
            CONTROL_HEIGHT, context="Inspector workspace bar",
        )

        # PPI / non-ligand complex automatically defaults 2D View to Residue Map
        panel._diagram_submode = None
        panel.ligand_diagram._candidates = []
        panel.view_navigation.buttons["diagram"].click()
        self.pump(6)
        self.assertIs(panel.tabs.currentWidget(), panel.interaction_map)
        self.assertTrue(panel.diagram_map_button.isChecked())
        self.assertFalse(panel.diagram_mode_hint.isHidden())


if __name__ == "__main__":
    unittest.main()
