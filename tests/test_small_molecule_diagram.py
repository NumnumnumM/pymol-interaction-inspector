"""Native regressions for source-linked small-molecule chemical interaction maps."""

from copy import deepcopy
from importlib import import_module
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
except ImportError:
    QtWidgets = None

if QtWidgets is not None:
    from interaction_inspector.ligand_diagram import LigandDiagram, _ResidueItem
    from interaction_inspector.theme import PluginTheme
    QtTest = import_module(QtCore.__name__.split(".")[0] + ".QtTest")


def _fixture(reverse=False, isolated=False):
    """A complete ligand and two residues, with two contacts sharing a pair."""
    source, bonds = [], []

    def atom(key, name, elem, resn, resi, chain, charge=0):
        source.append(dict(id=key, name=name, elem=elem, object="demo", segi="", chain=chain,
                           resn=resn, resi=resi, coord=[len(source), 1., 0.], occupancy=1.,
                           formal_charge=charge, is_protein=chain == "A"))
        return key

    for i in range(6):
        atom("l" + str(i), "C" + str(i + 1), "C", "LIG", "1", "L")
        bonds.append(("l" + str(i), "l" + str((i + 1) % 6), 1 if i % 2 == 0 else 2))
    atom("lo", "O1", "O", "LIG", "1", "L", -1)
    bonds.append(("l0", "lo", 1))
    asp_names = ("N", "CA", "C", "O", "CB", "CG", "OD1", "OD2")
    arg_names = ("N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2")
    for prefix, resn, resi, names in (("d", "ASP", "9", asp_names), ("r", "ARG", "12", arg_names)):
        for name in names:
            elem = "N" if name.startswith("N") else "O" if name.startswith("O") else "C"
            atom(prefix + name, name, elem, resn, resi, "A", -1 if name == "OD2" else 1 if name == "NH1" else 0)
        local = [("N", "CA", 1), ("CA", "C", 1), ("C", "O", 2), ("CA", "CB", 1), ("CB", "CG", 1)]
        local += [("CG", "OD1", 2), ("CG", "OD2", 1)] if prefix == "d" else [
            ("CG", "CD", 1), ("CD", "NE", 1), ("NE", "CZ", 1), ("CZ", "NH1", 2), ("CZ", "NH2", 1)]
        bonds.extend((prefix + a, prefix + b, order) for a, b, order in local)
    if isolated:
        atom("lx", "O2", "O", "LIG", "1", "L")
    ligand = "demo/-/L/LIG 1"
    rows = []
    for receptor, aid, bid, kind, status, distance in (
            ("ASP 9", "dOD1", "lo", "hbond", "candidate", 3.21),
            ("ASP 9", "dOD2", "lo", "hbond", "matched", 3.24),
            ("ARG 12", "rCB", "l3", "hydrophobic", "matched", 3.9),
            ("ARG 12", "rNH1", "lo", "salt_bridge", "matched", 4.1)):
        if isolated:
            bid = "lx" if len(rows) == 0 else bid
        row = dict(a_residue="demo/-/A/" + receptor, b_residue=ligand,
                   a_ids=[aid], b_ids=[bid], type=kind, status=status, distance=distance,
                   atom_pairs=[[aid, bid, distance]])
        if reverse:
            row["a_residue"], row["b_residue"] = row["b_residue"], row["a_residue"]
            row["a_ids"], row["b_ids"] = row["b_ids"], row["a_ids"]
            row["atom_pairs"] = [[bid, aid, distance]]
        rows.append(row)
    ligand_ids = [a["id"] for a in source if a["chain"] == "L"]
    receptor_ids = [a["id"] for a in source if a["chain"] == "A"]
    structure = dict(atoms=source, bonds=bonds,
                     ids_a=ligand_ids if reverse else receptor_ids,
                     ids_b=receptor_ids if reverse else ligand_ids)
    return dict(name="small-molecule-test", selection_a="demo and chain A", selection_b="demo and chain L",
                interactions=rows, parameters={}, chemical_structure=structure,
                atoms={a["id"]: a for a in source})


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class SmallMoleculeDiagramTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.owner = LigandDiagram()
        self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(1000, 900)
        self.owner.set_theme(PluginTheme("#333333"))
        self.owner.show()
        self.result = _fixture()
        self.owner.set_rows(self.result, range(len(self.result["interactions"])))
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

    def plan(self):
        self.assertTrue(self.owner._small_molecule_mode)
        self.assertFalse(self.owner._peptide_mode)
        self.assertIsNotNone(self.owner._small_molecule_plan, self.owner.hint.text())
        return self.owner._small_molecule_plan

    def click_contact(self, index, view=None):
        item = self.owner.number_items[index][0]
        view = view or self.owner.view
        view.ensureVisible(item)
        self.pump()
        point = view.mapFromScene(item.sceneBoundingRect().center())
        QtTest.QTest.mouseClick(view.viewport(), QtCore.Qt.LeftButton, pos=point)
        self.pump()

    def test_overview_replaces_residue_boxes_with_complete_source_chemical_graphs(self):
        plan = self.plan()
        self.assertEqual({contact["index"] for contact in plan["contacts"]}, {0, 1, 2, 3})
        self.assertEqual(len(plan["fragments"]), 3)
        self.assertFalse(any(isinstance(item, _ResidueItem) for item in self.owner.scene.items()))
        self.assertEqual({item.atom["id"] for item in self.owner.atom_items.values()}, set(self.result["atoms"]))
        source = {frozenset((a, b)): order for a, b, order in self.result["chemical_structure"]["bonds"]}
        seen = set()
        for node in plan["fragments"]:
            for a, b, order in node["fragment"]["bonds"]:
                self.assertEqual(source[frozenset((a, b))], order)
                seen.add(frozenset((a, b)))
        self.assertEqual(seen, set(source))
        atoms = {item.atom["id"]: item.atom for item in self.owner.atom_items.values()}
        self.assertEqual(atoms["lo"]["formal_charge"], -1)
        self.assertEqual(atoms["rNH1"]["formal_charge"], 1)
        self.assertTrue(self.owner.has_diagram())

    def test_source_rows_are_individual_and_candidate_semantics_survive(self):
        self.plan()
        pair = ("demo/-/A/ASP 9", "demo/-/L/LIG 1")
        edges = {edge.index: edge for edge in self.owner.pair_edges[pair]}
        self.assertEqual({edge.indices for edge in edges.values()}, {(0,), (1,)})
        self.assertEqual(edges[0].pen().style(), QtCore.Qt.DotLine)
        self.assertEqual(edges[1].pen().style(), QtCore.Qt.DashLine)
        self.assertIn("候选", edges[0].toolTip())
        self.assertIn("3.21", edges[0].toolTip())

    def test_filter_keeps_source_numbers_and_no_hidden_contact_rows(self):
        numbering = {c["index"]: c["number"] for c in self.plan()["contacts"]}
        self.owner.set_rows(self.result, [1, 3])
        self.pump()
        filtered = self.plan()
        self.assertEqual({c["index"]: c["number"] for c in filtered["contacts"]}, {i: numbering[i] for i in (1, 3)})
        self.assertEqual(set(self.owner.number_items), {1, 3})
        self.assertEqual({i for members in self.owner.pair_indices.values() for i in members}, {1, 3})
        self.assertFalse(self.owner.select_source(0))

    def test_exact_contact_click_opens_two_structure_detail_and_repeat_returns_overview(self):
        emissions, returns = [], []
        self.owner.picked.connect(lambda *args: emissions.append(args))
        self.owner.overview_requested.connect(lambda: returns.append(True))
        self.click_contact(1)
        detail = self.plan()
        self.assertEqual([c["index"] for c in detail["contacts"]], [1])
        self.assertEqual(len(detail["fragments"]), 2)
        self.assertEqual(emissions[-1], ([1], 1, False, True))
        self.assertEqual(self.owner.current_target(), ([1], 1, False))
        self.assertEqual({item.atom["id"] for item in self.owner.atom_items.values()},
                         {key for key in self.result["atoms"] if not key.startswith("r")})
        self.click_contact(1)
        self.assertEqual(len(self.plan()["contacts"]), 4)
        self.assertEqual(returns, [True])

    def test_table_source_selection_opens_detail_and_saved_state_restores_it(self):
        self.assertTrue(self.owner.select_source(2))
        self.pump()
        self.assertEqual([c["index"] for c in self.plan()["contacts"]], [2])
        state = self.owner.view_state()
        self.owner.show_peptide_overview()
        self.pump()
        self.assertEqual(len(self.plan()["contacts"]), 4)
        self.owner.restore_view_state(state)
        self.pump()
        self.assertEqual([c["index"] for c in self.plan()["contacts"]], [2])
        self.assertTrue(self.owner.select_source(0, as_pair=True))
        self.assertEqual(len(self.plan()["contacts"]), 4)

    def test_independent_window_uses_same_scene_and_picks_exact_source(self):
        emissions = []
        self.owner.picked.connect(lambda *args: emissions.append(args))
        self.owner.enlarge_diagram()
        self.pump()
        window = self.owner._expanded_dialog
        self.assertIsNotNone(window)
        self.assertIs(window.diagram_view.scene(), self.owner.scene)
        self.click_contact(3, window.diagram_view)
        self.assertEqual([c["index"] for c in self.plan()["contacts"]], [3])
        self.assertEqual(emissions[-1], ([3], 3, False, True))
        window.overview_button.click()
        self.pump()
        self.assertEqual(len(self.plan()["contacts"]), 4)
        self.assertIs(window.diagram_view.scene(), self.owner.scene)

    def test_png_svg_exports_preserve_all_source_records_and_detail_filename(self):
        original = deepcopy(self.result)
        with TemporaryDirectory() as directory:
            png, svg = Path(directory) / "overview.png", Path(directory) / "overview.svg"
            self.assertTrue(self.owner.export_image(png))
            self.assertTrue(self.owner.export_image(svg))
            image = QtGui.QImage(str(png))
            self.assertFalse(image.isNull())
            self.assertEqual(set(map(int, image.text("Contact source indices").split(","))), {0, 1, 2, 3})
            self.assertEqual(image.pixelColor(0, 0).name(), "#333333")
            text = " ".join(ElementTree.fromstring(svg.read_text(encoding="utf-8")).itertext())
            for label in ("ASP 9", "ARG 12", "LIG 1"):
                self.assertIn("".join(label.split()), "".join(text.split()))
            self.owner.select_source(1)
            self.pump()
            self.assertTrue(self.owner.export_image(png))
            detail = QtGui.QImage(str(png))
            self.assertEqual(detail.text("Contact source indices"), "1")
            self.assertIn("ASP9", self.owner.export_stem())
            self.assertIn("LIG1", self.owner.export_stem())
        self.assertEqual(self.result, original)

    def test_ligand_as_target_a_and_isolated_contact_atom_are_retained_without_false_bonds(self):
        result = _fixture(reverse=True, isolated=True)
        self.owner.set_rows(result, range(4))
        self.pump()
        plan = self.plan()
        self.assertEqual(len(plan["contacts"]), 4)
        ligand = next(f["fragment"] for f in plan["fragments"] if f["fragment"]["resn"] == "LIG")
        self.assertIn("lx", ligand["isolated"])
        self.assertFalse(any("lx" in bond[:2] for bond in ligand["bonds"]))
        self.assertTrue(self.owner.select_source(0))
        self.pump()
        self.assertEqual([c["index"] for c in self.plan()["contacts"]], [0])
        isolated = next(item for item in self.owner.atom_items.values() if item.atom["id"] == "lx")
        self.assertTrue(isolated.isolated)


if __name__ == "__main__":
    unittest.main()
