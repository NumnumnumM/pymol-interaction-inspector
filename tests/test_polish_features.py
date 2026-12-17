"""Tests for settings persistence/presets, citations, distance CSV, HTML report, PML export, and comparison workbench."""
import csv
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector.analysis_report import render_report, report_page
    from interaction_inspector.bridge import clear_result, focus_clash, run_analysis
    from interaction_inspector.engine import DEFAULTS
    from interaction_inspector.ensemble_chart_data import export_contact_distances
    from interaction_inspector.evidence import format_contact_citation
    from interaction_inspector.fingerprint import KINDS
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.scene_export import (
        SceneExportDialog, build_scene_pml, export_scene_pml, export_scene_png,
    )
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.ui import Inspector
except ImportError:
    QtWidgets = None

from tests.test_cross_comparison import add_contact, record


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt required")
class PolishFeaturesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def _destroy(self, widget):
        for name in ("display_timer", "source_timer", "reflow"):
            timer = getattr(widget, name, None)
            if timer is not None:
                timer.stop()
        widget.close()
        widget.deleteLater()
        self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def test_settings_presets_reset_and_qsettings_persistence(self):
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(self._destroy, panel)
        with TemporaryDirectory() as tmp:
            ini = Path(tmp) / "prefs.ini"
            store = QtCore.QSettings(str(ini), QtCore.QSettings.IniFormat)
            panel.apply_criterion_preset("crystal_strict")
            self.assertAlmostEqual(panel.thresholds["hbond_distance"].value(), 3.2)
            self.assertAlmostEqual(panel.thresholds["halogen_distance"].value(), 3.5)
            self.assertAlmostEqual(panel.thresholds["metal_distance"].value(), 2.6)
            panel.lock_camera.setChecked(True)
            panel.line_width.setValue(0.14)
            panel.save_user_preferences(store=store)

            panel.reset_default_settings()
            self.assertAlmostEqual(panel.thresholds["hbond_distance"].value(), DEFAULTS["hbond_distance"])
            self.assertAlmostEqual(panel.thresholds["halogen_distance"].value(), DEFAULTS["halogen_distance"])
            self.assertFalse(panel.lock_camera.isChecked())

            store2 = QtCore.QSettings(str(ini), QtCore.QSettings.IniFormat)
            panel.load_user_preferences(store=store2)
            self.assertAlmostEqual(panel.thresholds["hbond_distance"].value(), 3.2)
            self.assertAlmostEqual(panel.thresholds["metal_distance"].value(), 2.6)
            self.assertTrue(panel.lock_camera.isChecked())
            self.assertAlmostEqual(panel.line_width.value(), 0.14)

    def test_citation_formatting_and_contact_distance_csv_export(self):
        result = {
            "atoms": {
                "a1": {"chain": "A", "resn": "TYR", "resi": "185", "name": "OH"},
                "b1": {"chain": "B", "resn": "LIG", "resi": "501", "name": "CL1"},
            }
        }
        row = {
            "type": "halogen_bond", "status": "matched",
            "a_ids": ["a1"], "b_ids": ["b1"], "distance": 3.18, "angle": 168.4,
        }
        citation = format_contact_citation(result, row)
        self.assertIn("A:TYR185(OH)", citation)
        self.assertIn("B:LIG501(CL1)", citation)
        self.assertIn("卤键", citation)
        self.assertIn("3.18 Å", citation)
        self.assertIn("∠C–X···Y = 168.4°", citation)

        ensemble_row = {
            "a_residue": ["c", "", "A", "185", "TYR"],
            "b_residue": ["c", "", "B", "501", "LIG"],
            "type": "hbond", "status": "matched",
            "state_values": [1, 0, None, 1],
            "occurrences": [{"state": 1, "distance": 2.75, "index": 0},
                            {"state": 4, "distance": 2.91, "index": 1}],
        }
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "hbond.csv"
            export_contact_distances(ensemble_row, out, states=(1, 2, 3, 4))
            with out.open("r", encoding="utf-8-sig") as f:
                rows = list(csv.reader(f))
            self.assertEqual(len(rows), 5)
            self.assertEqual(rows[1][2:4], ["present", "2.750"])
            self.assertEqual(rows[2][2:4], ["absent", ""])
            self.assertEqual(rows[3][2:4], ["NA", ""])
            self.assertEqual(rows[4][2:4], ["present", "2.910"])

    def test_modern_html_report_supports_themes_clashes_and_eight_kinds(self):
        svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 200 100"><text x="10" y="20">TYR 185</text></svg>'
        mock_res = {
            "interactions": [
                {"type": "halogen_bond", "status": "matched", "a_residue": "c/-/A/TYR 185",
                 "b_residue": "c/-/B/LIG 501", "distance": 3.15, "angle": 165.0, "donor_side": "B",
                 "notes": "C-Cl...O", "geometry": {}},
                {"type": "metal_coordination", "status": "matched", "a_residue": "c/-/A/ZN 500",
                 "b_residue": "c/-/B/HIS 94", "distance": 2.12, "angle": None, "donor_side": "A",
                 "notes": "Zn-N", "geometry": {}},
            ],
            "clashes": [{"a_residue": "c/-/A/ALA 1", "a_atom": "CA",
                         "b_residue": "c/-/B/LIG 1", "b_atom": "C1", "distance": 1.12}],
            "parameters": dict(DEFAULTS), "warnings": [], "state": 1, "plugin_version": "2.16.2",
        }
        page = report_page(mock_res, "测试体系", svg, [{"index": 0, "number": "01", "label": (50.0, 50.0)}])
        html = render_report([page])
        self.assertIn("default-src 'none'", html)
        match = re.search(r'<script id="report-i18n" type="application/json">(.*?)</script>', html)
        self.assertIsNotNone(match)
        i18n_payload = json.loads(match.group(1))
        self.assertEqual(i18n_payload["names"]["halogen_bond"], "卤键")
        self.assertEqual(i18n_payload["names"]["metal_coordination"], "金属配位")
        self.assertEqual(set(i18n_payload["names"]), set(KINDS))
        self.assertIn("themeBtn", html)
        self.assertIn("dlSvg", html)
        self.assertIn("1.12", html)

    def test_scene_publication_preset_and_pml_script_preserve_scene(self):
        cmd.reinitialize()
        cmd.viewport(640, 480)
        cmd.fragment("val", "rec_p")
        cmd.fragment("val", "lig_p")
        cmd.translate([3.5, 0, 0], "lig_p")
        result = run_analysis("rec_p", "lig_p")
        self.addCleanup(clear_result, result)
        before_mode = cmd.get("ray_trace_mode")
        before_amb = cmd.get("ambient")
        with TemporaryDirectory() as tmp:
            png = Path(tmp) / "pub.png"
            pml = Path(tmp) / "pub.pml"
            export_scene_png(result, png, 512, "white", publication_preset=True, title="Pub Fig")
            self.assertTrue(png.is_file())
            self.assertEqual(cmd.get("ray_trace_mode"), before_mode)
            self.assertEqual(cmd.get("ambient"), before_amb)

            script = build_scene_pml(result, "pub.png", 2048, "white", publication_preset=True, title="Pub Fig")
            self.assertIn("set_view (", script)
            self.assertIn("set ray_trace_mode, 1", script)
            self.assertIn("ray 2048, 1536", script)
            export_scene_pml(result, pml, 2048, "white", publication_preset=True)
            self.assertTrue(pml.is_file())

            # Dialog controls exist cleanly
            dlg = SceneExportDialog(result)
            self.addCleanup(self._destroy, dlg)
            self.assertTrue(hasattr(dlg, "publication_preset"))
            self.assertTrue(hasattr(dlg, "pml_button"))

            # Clash focus CGO works & cleans up cleanly
            clash = {"a_point": [0.0, 0.0, 0.0], "b_point": [1.0, 0.0, 0.0], "distance": 1.0}
            self.assertTrue(focus_clash(result, clash, lock_camera=True))

    def test_fingerprint_workbench_kpi_pills_and_type_chip_sync(self):
        r1 = record("sys_one", "A")
        r2 = record("sys_two", "X", start=101)
        add_contact(r1, 3, "hbond", "matched", 2.8)
        add_contact(r2, 103, "hbond", "matched", 2.9)
        add_contact(r1, 5, "hydrophobic", "matched", 3.6)
        add_contact(r2, 106, "salt_bridge", "matched", 3.1)
        dlg = FingerprintDialog(records=[r1, r2], theme=PluginTheme("#333333"))
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        dlg.show()
        self.app.processEvents()
        self.addCleanup(self._destroy, dlg)

        self.assertTrue(dlg.kpi_pills["shared"].isVisible())
        self.assertIn("1", dlg.kpi_pills["shared"].text())

        # Uncheck hydrophobic chip -> column hidden in matrix and filtered in details
        dlg.type_chips["hydrophobic"].setChecked(False)
        self.assertTrue(dlg.matrix_table.isColumnHidden(2 + KINDS.index("hydrophobic")))
        self.assertTrue(dlg.type_reset_button.isEnabled())

        # Reset restores column visibility
        dlg.type_reset_button.click()
        self.assertFalse(dlg.matrix_table.isColumnHidden(2 + KINDS.index("hydrophobic")))
        self.assertFalse(dlg.type_reset_button.isEnabled())

        # Clicking KPI pill switches to Details tab filtered to 'shared'
        dlg.kpi_pills["shared"].click()
        self.assertEqual(dlg.result_views.currentIndex(), 1)
        self.assertEqual(dlg.details_panel.filter.currentData(), "shared")


if __name__ == "__main__":
    unittest.main()
