"""Native acceptance for peripheral titles and A/B identity in every diagram."""
from copy import deepcopy
import os
from pathlib import Path
import re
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


def overlap(a, b):
    return a[0] < b[0]+b[2] and a[0]+a[2] > b[0] and a[1] < b[1]+b[3] and a[1]+a[3] > b[1]


def _on_pill_border(point, node, tol=1e-3):
    bx, by, bw, bh = node.get("pill_rect") or node["bounds"]
    px, py = point
    return (bx - tol <= px <= bx + bw + tol and by - tol <= py <= by + bh + tol
            and min(abs(px - bx), abs(px - (bx + bw)), abs(py - by), abs(py - (by + bh))) <= tol)


def _endpoint_matches(point, expected, node):
    if node.get("display_mode") in ("pill", "spine_chip"):
        return _on_pill_border(point, node)
    return all(abs(a - b) < 1e-5 for a, b in zip(point, expected))


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class Diagram2100Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_type = QtCore.QSettings

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.fab("AVDKLY", "test_receptor", chain="A")
        self.a = 'model "test_receptor" and polymer.protein'
        self.temp = TemporaryDirectory()
        settings = self.settings_type(str(Path(self.temp.name)/"settings.ini"), self.settings_type.IniFormat)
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

    def run_pair(self, a, b):
        result = bridge.run_analysis(a, b)
        self.assertTrue(result["interactions"], "Synthetic source must produce actual contacts")
        self.owner._commit_result(result)
        graph = self.owner.ligand_diagram
        self.owner.tabs.setCurrentWidget(graph)
        self.pump()
        return result, graph

    def small_molecule_pair(self, reverse=False):
        cmd.fragment("benzene", "test_ligand")
        cmd.alter('model "test_ligand"', "resn='LIG';chain='L';resi='1'")
        center = cmd.get_atom_coords(self.a + " and resi 3 and name CA")
        cmd.translate([center[0], center[1], center[2]+3.5], 'model "test_ligand"')
        ligand = 'model "test_ligand"'
        return self.run_pair(ligand, self.a) if reverse else self.run_pair(self.a, ligand)

    def protein_pair(self):
        cmd.create("test_peptide", self.a + " and resi 3-4")
        cmd.alter('model "test_peptide"', "chain='P'")
        cmd.translate([0, 0, 3.2], 'model "test_peptide"')
        return self.run_pair(self.a, 'model "test_peptide"')

    def assert_identity(self, graph, result, expected=None):
        plan = graph._peptide_plan
        self.assertIsNotNone(plan, graph.hint.text())
        self.assertTrue(plan.get("diagram_regions"))
        source = result["chemical_structure"]
        by_id = {a["id"]: a for a in source["atoms"]}
        roles = {residue_key(by_id[aid]): side for side in ("A", "B")
                 for aid in source["ids_"+side.lower()]}
        titles = {item.data(1): item for item in graph.scene.items()
                  if item.data(0) == "peptide_residue_title"}
        self.assertFalse(any(item.data(0) == "peptide_region_accent" for item in graph.scene.items()))
        for node in plan["fragments"]:
            side = roles[node["key"]]
            self.assertEqual(node["analysis_side"], side)
            compact = re.sub(r"\s+", "", node["title"]["text"])
            self.assertTrue(compact.startswith("A受体") if side == "A" else
                            compact.startswith(("B配体", "B选取")))
            self.assertNotIn("_", node["title"]["text"].split(" · ")[0])
            self.assertEqual(titles[node["occurrence"]].color, "side_"+side.lower())
            self.assertEqual(titles[node["occurrence"]].data(2), side)
        if expected is None:
            expected = range(len(result["interactions"]))
        self.assertEqual({c["index"] for c in plan["contacts"]}, set(expected))
        for contact in plan["contacts"]:
            row = contact["row"]
            pairs = [(left, right) for left in plan["fragments"] for right in plan["fragments"]
                     if left["role"] == "ligand" and right["role"] == "receptor"
                     and left["key"] == row["ligandFragment"] and right["key"] == row["receptorFragment"]]
            self.assertTrue(any(
                _endpoint_matches(contact["points"][0], exp_s, left)
                and _endpoint_matches(contact["points"][-1], exp_e, right)
                for left, right in pairs
                for exp_s, exp_e in (_endpoints(row, left, right),)
            ))
        return plan

    def test_cross_chain_protein_and_small_molecule_share_clear_a_b_identity(self):
        for maker in (self.protein_pair, self.small_molecule_pair):
            result, graph = maker()
            plan = self.assert_identity(graph, result)
            self.assertEqual({n["analysis_side"] for n in plan["fragments"]}, {"A", "B"})
            self.assertTrue(all(plan["region_labels"][s] in graph.legend.text() for s in ("A", "B")))

    def test_reversed_small_molecule_target_keeps_analytical_roles(self):
        result, graph = self.small_molecule_pair(reverse=True)
        plan = self.assert_identity(graph, result)
        central = next(n for n in plan["fragments"] if n["role"] == "ligand")
        self.assertEqual(central["analysis_side"], "A")
        self.assertEqual(central["fragment"]["resn"], "LIG")
        self.assertEqual({n["analysis_side"] for n in plan["fragments"] if n["role"] == "receptor"}, {"B"})

    def test_titles_face_inward_for_inner_ligand_and_outward_for_receptor(self):
        from interaction_inspector.diagram_titles import title_is_adjacent, title_is_inward, title_is_outward
        result, graph = self.protein_pair()
        plan = self.assert_identity(graph, result)
        self.assertTrue(plan["fragments"])
        for node in plan["fragments"]:
            title = node["title"]
            inward = node["role"] == "ligand"
            self.assertEqual(title.get("placement"), "inward" if inward else "outward")
            body, caption = node["bounds"], title["bounds"]
            self.assertFalse(overlap(body, caption))
            center = title["layout_center"]
            if node.get("display_mode") in ("pill", "spine_chip"):
                pbox = node.get("pill_rect") or node["bounds"]
                self.assertGreaterEqual(pbox[0], 0)
                self.assertGreaterEqual(pbox[1], 0)
                self.assertLessEqual(pbox[0]+pbox[2], plan["width"])
                self.assertLessEqual(pbox[1]+pbox[3], plan["height"])
                continue
            predicate = title_is_inward if inward else title_is_outward
            self.assertTrue(predicate(body, caption, center), node["title"])
            self.assertTrue(title_is_adjacent(body, caption,
                [other["bounds"] for other in plan["fragments"] if other is not node]))
            self.assertNotIn("leader", title)
            self.assertGreaterEqual(caption[0], 0)
            self.assertGreaterEqual(caption[1], 0)
            self.assertLessEqual(caption[0]+caption[2], plan["width"])
            self.assertLessEqual(caption[1]+caption[3], plan["height"])
        self.assertFalse(any(item.data(0) == "peptide_title_leader" for item in graph.scene.items()))

    def test_detail_window_themes_and_filter_keep_roles_without_decorative_strokes(self):
        result, graph = self.small_molecule_pair()
        before = deepcopy(result)
        graph.enlarge_diagram()
        self.pump()
        window = graph._expanded_dialog
        for base in ("#333333", "#f0f0f0"):
            graph.set_theme(PluginTheme(base))
            self.pump()
            self.assert_identity(graph, result)
            self.assertFalse(window.region_legend.isHidden())
            graph.activate_peptide_contact(0)
            self.pump()
            detail = self.assert_identity(graph, result, [0])
            self.assertEqual(len(detail["fragments"]), 2)
            graph.show_peptide_overview()
            self.pump()
        graph.set_rows(result, [0])
        self.assert_identity(graph, result, [0])
        self.assertEqual(result, before)
        window.close()

    def test_native_png_svg_exports_keep_both_roles_and_all_source_contacts(self):
        if QtGui.QGuiApplication.platformName() == "offscreen":
            environment = dict(os.environ, QT_QPA_PLATFORM="windows")
            tested = subprocess.run([sys.executable, "-m", "unittest",
                "tests.test_diagram2100.Diagram2100Tests."
                "test_native_png_svg_exports_keep_both_roles_and_all_source_contacts"],
                cwd=Path(__file__).resolve().parents[1], env=environment,
                capture_output=True, text=True, errors="replace", timeout=60)
            self.assertEqual(tested.returncode, 0, tested.stdout+tested.stderr)
            return
        result, graph = self.small_molecule_pair()
        self.assert_identity(graph, result)
        graph.activate_peptide_contact(0)
        self.pump()
        plan = self.assert_identity(graph, result, [0])
        png, svg = Path(self.temp.name)/"diagram.png", Path(self.temp.name)/"diagram.svg"
        graph.export_image(png)
        graph.export_image(svg)
        image = QtGui.QImage(str(png))
        self.assertFalse(image.isNull())
        for side in ("A", "B"):
            self.assertEqual(image.text("Region "+side), plan["region_labels"][side])
        text = re.sub(r"\s+", "", " ".join(ElementTree.fromstring(svg.read_bytes()).itertext()))
        for label in ("A 受体", "B 配体", *plan["region_labels"].values()):
            self.assertIn(re.sub(r"\s+", "", label), text)


if __name__ == "__main__":
    unittest.main()
