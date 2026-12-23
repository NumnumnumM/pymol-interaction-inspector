"""Native integration of analytical A/B identity throughout same-chain drawings."""
from copy import deepcopy
import os
import re
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from tests.diagram_wait import wait_for_diagram
from unittest.mock import patch
from xml.etree import ElementTree

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector import bridge, ui
    from interaction_inspector.ligand_layout import residue_key
    from interaction_inspector.peptide_layout import _endpoints
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None


def _on_pill_border(point, node, tol=1e-3):
    bx, by, bw, bh = node.get("pill_rect") or node["bounds"]
    px, py = point
    return (bx - tol <= px <= bx + bw + tol and by - tol <= py <= by + bh + tol
            and min(abs(px - bx), abs(px - (bx + bw)), abs(py - by), abs(py - (by + bh))) <= tol)


def _endpoint_matches(point, expected, node):
    if node.get("display_mode") in ("pill", "spine_chip"):
        return _on_pill_border(point, node)
    return all(abs(a - b) < 1e-6 for a, b in zip(point, expected))


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class RegionDiagramTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_type = QtCore.QSettings

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.fab("AVDKLY", "region_model", chain="A")
        self.a = 'model "region_model" and chain "A" and polymer.protein'
        self.temp = TemporaryDirectory()
        settings = self.settings_type(str(Path(self.temp.name) / "settings.ini"), self.settings_type.IniFormat)
        self.settings_patch = patch.object(QtCore, "QSettings", return_value=settings)
        self.settings_patch.start()
        self.owner = ui.Inspector()
        self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(440, 780)
        self.owner.show()
        self.pump()

    def tearDown(self):
        for timer in (self.owner.display_timer, self.owner.source_timer, self.owner.debounce, self.owner.reflow):
            timer.stop()
        self.owner.close()
        self.owner.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.settings_patch.stop()
        self.temp.cleanup()
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

        wait_for_diagram(self.app,getattr(self.owner,"ligand_diagram",None))

    def run_region(self, b=None, a=None, mode="auto"):
        result = bridge.run_analysis(a or self.a, b or self.a + " and resi 3",
                                    settings={"hydrophobic_distance": 8.0}, overlap_mode=mode)
        self.owner._commit_result(result)
        self.owner.tabs.setCurrentWidget(self.owner.ligand_diagram)
        self.pump()
        return result, self.owner.ligand_diagram

    def assert_roles(self, graph, result, expected_indices=None):
        plan = graph._peptide_plan
        self.assertIsNotNone(plan, graph.hint.text())
        self.assertTrue(plan.get("diagram_regions"))
        structure = result["chemical_structure"]
        atoms = {atom["id"]: atom for atom in structure["atoms"]}
        expected_roles = {}
        for side in ("A", "B"):
            for atom_id in structure["ids_" + side.lower()]:
                expected_roles[residue_key(atoms[atom_id])] = side
        title_items = {item.data(1): item for item in graph.scene.items()
                       if item.data(0) == "peptide_residue_title"}
        for entry in plan["fragments"]:
            side = expected_roles[entry["key"]]
            self.assertEqual(entry["analysis_side"], side)
            self.assertEqual(entry["fragment"]["analysis_side"], side)
            self.assertIn("A受体" if side == "A" else "B选取", entry["title"]["text"])
            item = title_items[entry["occurrence"]]
            self.assertEqual(item.data(2), side)
            self.assertEqual(item.color, "side_" + side.lower())
            self.assertIn("受体区域 A" if side == "A" else "选取区域 B", item.toolTip())
        for contact in plan["contacts"]:
            row = result["interactions"][contact["index"]]
            self.assertEqual(contact["row"]["a_ids"], row["a_ids"])
            self.assertEqual(contact["row"]["b_ids"], row["b_ids"])
            candidates = [(left, right) for left in plan["fragments"] for right in plan["fragments"]
                          if left["role"] == "ligand" and right["role"] == "receptor"
                          and left["key"] == contact["row"]["ligandFragment"]
                          and right["key"] == contact["row"]["receptorFragment"]]
            self.assertTrue(any(
                _endpoint_matches(contact["points"][0], exp_s, left)
                and _endpoint_matches(contact["points"][-1], exp_e, right)
                for left, right in candidates
                for exp_s, exp_e in (_endpoints(contact["row"], left, right),)
            ))
        if expected_indices is not None:
            self.assertEqual({c["index"] for c in plan["contacts"]}, set(expected_indices))
        self.assertIn("受体区域 A", graph.legend.text())
        self.assertIn("选取区域 B", graph.legend.text())
        return plan

    def test_single_residue_same_chain_has_both_role_labels_without_changing_identity(self):
        result, graph = self.run_region()
        original = deepcopy(result["chemical_structure"])
        self.assertGreater(len(result["interactions"]), 0)
        plan = self.assert_roles(graph, result, range(len(result["interactions"])))
        self.assertEqual({n["analysis_side"] for n in plan["fragments"]}, {"A", "B"})
        self.assertEqual({n["fragment"]["chain"] for n in plan["fragments"]}, {"A"})
        self.assertEqual(result["chemical_structure"], original)
        self.assertTrue(all("analysis_side" not in atom for atom in original["atoms"]))

    def test_reverse_receptor_contour_keeps_original_a_and_b_roles(self):
        result, graph = self.run_region(self.a + " and resi 3-4")
        index = next(i for i, c in enumerate(graph._candidates) if c.get("side") == "A")
        graph.ligand_selector.setCurrentIndex(index)
        self.pump()
        plan = self.assert_roles(graph, result, range(len(result["interactions"])))
        self.assertEqual(plan["trace_side"], "A")
        contours = [item for item in graph.scene.items()
                    if item.data(0) in ("peptide_spine", "peptide_contour")]
        self.assertTrue(contours)
        for item in contours:
            if item.data(0) == "peptide_spine":
                self.assertIsNotNone(item._color)
                self.assertEqual(item._color.name(), graph.theme.values["side_a"])
            else:
                self.assertEqual(item.pen().color().name(), graph.theme.values["side_a"])

    def test_detail_and_png_svg_exports_include_both_regions(self):
        # Windows Qt's offscreen font engine can cull otherwise valid scene
        # text. Verify vector glyph inclusion in an isolated native platform,
        # keeping its widget hidden just like the rest of this test fixture.
        if QtGui.QGuiApplication.platformName() == "offscreen":
            environment = dict(os.environ, QT_QPA_PLATFORM="windows")
            tested = subprocess.run([sys.executable, "-m", "unittest",
                                     "tests.test_region_diagram.RegionDiagramTests."
                                     "test_detail_and_png_svg_exports_include_both_regions"],
                                    cwd=Path(__file__).resolve().parents[1], env=environment,
                                    capture_output=True, text=True, errors="replace", timeout=30)
            self.assertEqual(tested.returncode, 0, tested.stdout + tested.stderr)
            return
        result, graph = self.run_region()
        graph.activate_peptide_contact(0)
        self.pump()
        plan = self.assert_roles(graph, result, [0])
        self.assertEqual(len(plan["fragments"]), 2)
        png = Path(self.temp.name) / "regional.png"
        svg = Path(self.temp.name) / "regional.svg"
        graph.export_image(png)
        graph.export_image(svg)
        image = QtGui.QImage(str(png))
        self.assertFalse(image.isNull())
        self.assertEqual(image.text("Region A"), "受体区域 A")
        self.assertEqual(image.text("Region B"), "选取区域 B")
        text = " ".join(ElementTree.fromstring(svg.read_bytes()).itertext())
        for label in ("受体区域 A", "选取区域 B", "A 受体", "B 选取"):
            self.assertIn(re.sub(r"\s+", "", label), re.sub(r"\s+", "", text))
        graph.show_peptide_overview()
        self.pump()
        self.assert_roles(graph, result, range(len(result["interactions"])))

    def test_independent_window_and_themes_keep_region_legend_synchronized(self):
        result, graph = self.run_region(self.a + " and resi 3-4")
        graph.enlarge_diagram()
        self.pump()
        window = graph._expanded_dialog
        for base in ("#333333", "#f0f0f0"):
            graph.set_theme(PluginTheme(base))
            self.pump()
            self.assert_roles(graph, result)
            self.assertFalse(window.region_legend.isHidden())
            for side in ("a", "b"):
                self.assertIn(graph.theme.values["side_"+side], window.region_legend.text())
                self.assertIn(graph.theme.values["side_"+side], graph.legend.text())
            graph.activate_peptide_contact(0)
            self.pump()
            self.assertFalse(window.overview_button.isHidden())
            self.assertIn("选取区域 B", window.region_legend.text())
            window.overview_button.click()
            self.pump()
            self.assertIsNone(graph._peptide_detail_index)
        window.close()

    def test_manual_strict_disjoint_regions_and_blank_chain_are_identified(self):
        cmd.alter('model "region_model"', "chain=''")
        a = 'model "region_model" and resi 1-2'
        b = 'model "region_model" and resi 4-6'
        result, graph = self.run_region(a=a, b=b, mode="strict")
        self.assertFalse(result["selection_resolution"]["active"])
        self.assertTrue(self.assert_roles(graph, result)["diagram_regions"])
        self.assertEqual({entry["fragment"]["chain"] for entry in graph._peptide_plan["fragments"]}, {""})

    def test_filtered_alternate_target_ids_do_not_disable_region_identity(self):
        cmd.alter('model "region_model" and resi 3 and name OD1', "q=0;alt='B'")
        result, graph = self.run_region()
        raw = result["chemical_structure"]
        active_ids = {atom["id"] for atom in graph._structure["atoms"]}
        self.assertTrue(set(raw["ids_b"]) - active_ids)
        self.assert_roles(graph, result, range(len(result["interactions"])))
        self.assertTrue(any(atom["alt"] == "B" and atom["occupancy"] == 0 for atom in raw["atoms"]))

    def test_workspace_filter_and_manual_contour_preserve_region_identity(self):
        first, graph = self.run_region(self.a + " and resi 3-4")
        receptor_index = next(i for i, c in enumerate(graph._candidates) if c.get("side") == "A")
        graph.ligand_selector.setCurrentIndex(receptor_index)
        self.pump()
        first_key = graph._ligand_key
        self.owner._remember_workspace()
        second, graph = self.run_region(self.a + " and resi 3")
        self.assertTrue(self.owner.switch_workspace(first["name"]))
        self.pump()
        self.assertEqual(graph._ligand_key, first_key)
        self.assertEqual(self.assert_roles(graph, first)["trace_side"], "A")
        self.assertTrue(self.owner.switch_workspace(second["name"]))
        self.pump()
        shown = [0, len(second["interactions"])-1]
        graph.set_rows(second, shown)
        self.pump()
        self.assert_roles(graph, second, shown)

    def test_cross_chain_diagram_shows_ligand_and_receptor_identity(self):
        cmd.create("other_chain", 'model "region_model" and resi 3-4')
        cmd.alter('model "other_chain"', "chain='B'")
        result, graph = self.run_region(b='model "other_chain"', mode="strict")
        self.assertTrue(graph._peptide_plan.get("diagram_regions"))
        self.assertFalse(graph._peptide_plan.get("same_chain_regions"))
        self.assertIn("受体 A", graph.region_legend_html())
        self.assertIn("配体 B", graph.region_legend_html())
        for entry in graph._peptide_plan["fragments"]:
            side = entry["analysis_side"]
            self.assertTrue(entry["title"]["text"].startswith("A受体" if side == "A" else "B配体"))
            title = graph.node_items[entry["occurrence"]]
            self.assertEqual(title.color, "side_"+side.lower())


if __name__ == "__main__":
    unittest.main()
