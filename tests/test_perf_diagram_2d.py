"""Regression, parity, isolation, and performance invariants for 2D diagram optimizations."""

from copy import deepcopy
import os
import tempfile
import time
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

from interaction_inspector.diagram_arrange import arrange_local, layout_cost
from interaction_inspector.diagram_edit import DiagramEditor, layout_snapshot, occurrence
from interaction_inspector.diagram_regions import annotate_region_model
from interaction_inspector.ligand_layout import residue_key
from interaction_inspector.peptide_layout import layout_peptide
from interaction_inspector.peptide_model import build_peptide_model, peptide_candidates
from interaction_inspector.small_molecule import (
    _build_slot_context,
    build_small_molecule_model,
    layout_small_molecule,
)
from tests.test_diagram_compact_layout import _assert_clean_plan, _imatinib_like_fixture
from tests.test_local_arrange2120 import crossed
from tests.test_peptide_layout import model as peptide_model_fixture
from tests.test_small_molecule import fixture as small_molecule_fixture

try:
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets
    from interaction_inspector.diagram_export import (
        DiagramRenderer,
        DiagramSnapshot,
        ExportOptions,
        _Preview,
    )
except ImportError:
    QtCore = QtGui = QtWidgets = None


def _large_protein_context(residue_count=8500):
    """Build a ~59,500-atom multi-chain protein + ligand context for snapshot slicing tests."""
    atoms = []
    bonds = []
    ligand_atoms = [
        dict(id="lig:C0", name="C0", elem="C", object="cx", segi="", chain="L",
             resn="LIG", resi="1", formal_charge=0, occupancy=1.0, alt="",
             coord=[0.0, 0.0, 0.0], is_protein=False, index=0),
        dict(id="lig:N1", name="N1", elem="N", object="cx", segi="", chain="L",
             resn="LIG", resi="1", formal_charge=0, occupancy=1.0, alt="",
             coord=[1.4, 0.0, 0.0], is_protein=False, index=1),
    ]
    atoms.extend(ligand_atoms)
    bonds.append(("lig:C0", "lig:N1", 1))
    idx = 2
    ids_a = []
    prev_c_by_chain = {}
    for r in range(1, residue_count + 1):
        chain = "A" if r <= residue_count - 10 else "B"
        res_atoms = []
        for name, elem in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C"), ("CG", "C"), ("OD1", "O")):
            aid = f"{chain}:{r}:{name}"
            atom = dict(
                id=aid, name=name, elem=elem, object="cx", segi="", chain=chain,
                resn="ASP", resi=str(r), formal_charge=-1 if name == "OD1" else 0,
                occupancy=1.0, alt="", coord=[float(r), float(idx % 7), 0.0],
                is_protein=True, index=idx,
            )
            atoms.append(atom)
            res_atoms.append(aid)
            if chain == "A" or r > residue_count - 5:
                ids_a.append(aid)
            idx += 1
        bonds.extend([
            (res_atoms[0], res_atoms[1], 1),
            (res_atoms[1], res_atoms[2], 1),
            (res_atoms[2], res_atoms[3], 2),
            (res_atoms[1], res_atoms[4], 1),
            (res_atoms[4], res_atoms[5], 1),
            (res_atoms[5], res_atoms[6], 2),
        ])
        if chain in prev_c_by_chain:
            bonds.append((prev_c_by_chain[chain], res_atoms[0], 1))
        prev_c_by_chain[chain] = res_atoms[2]
    # Contact residue 500 on chain A (bonded to 499 and 501).
    rec_atom = next(a for a in atoms if a["id"] == "A:500:OD1")
    lig_atom = ligand_atoms[1]
    rows = [
        dict(
            index=0, id=0, type="hbond", status="matched", distance=2.85,
            a_residue=residue_key(rec_atom), b_residue=residue_key(lig_atom),
            a_ids=[rec_atom["id"]], b_ids=[lig_atom["id"]],
            atom_pairs=[[rec_atom["id"], lig_atom["id"], 2.85]],
            donor_side="A",
        )
    ]
    structure = dict(atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=[a["id"] for a in ligand_atoms])
    candidate = dict(key=residue_key(lig_atom), atoms=list(ligand_atoms))
    return structure, rows, candidate, dict(structure)


class Diagram2DPerformanceTests(unittest.TestCase):
    def test_cached_fragment_and_slot_copies_isolate_mutations_and_stay_deterministic(self):
        structure, rows, _ = _imatinib_like_fixture()
        model = build_small_molecule_model(
            structure, rows,
            dict(key="iep/-/L/STI 1", atoms=[a for a in structure["atoms"] if a["chain"] == "L"]),
        )
        ctx = _build_slot_context(model, 1000.0, 700.0, compact_receptors=True, extra_radius=0.0)
        key = ctx["keys"][0]
        node_a = ctx["cache"].get_copy(key, 0)
        node_b = ctx["cache"].get_copy(key, 0)
        self.assertIsNot(node_a, node_b)
        self.assertIsNot(node_a["title"], node_b["title"])
        node_a["title"]["text"] = "MUTATED"
        node_a["positions"][next(iter(node_a["positions"]))] = (9999.0, 9999.0)
        self.assertNotEqual(node_b["title"]["text"], "MUTATED")
        self.assertNotEqual(node_b["positions"], node_a["positions"])

        plan1 = layout_small_molecule(model, 1000, compact_receptors=True, show_index=False)
        plan2 = layout_small_molecule(model, 1000, compact_receptors=True, show_index=False)
        self.assertEqual(plan1, plan2)
        _assert_clean_plan(self, plan1)

        pep = peptide_model_fixture(20)
        pep_a = layout_peptide(pep, 1000)
        pep_b = layout_peptide(pep, 1000)
        self.assertEqual(pep_a, pep_b)
        _assert_clean_plan(self, pep_a)

    def test_dense_small_molecule_succeeds_cleanly_without_7x_failure_stall(self):
        structure, rows, candidate = small_molecule_fixture(30)
        model = build_small_molecule_model(structure, rows, candidate)
        start = time.perf_counter()
        plan = layout_small_molecule(model, 1000)
        elapsed = time.perf_counter() - start
        self.assertEqual(len(plan["contacts"]), 30)
        _assert_clean_plan(self, plan)
        self.assertLess(elapsed, 4.0)

    def test_medium_and_dense_layout_budgets(self):
        st, rw, cd = small_molecule_fixture(20)
        sm_model = build_small_molecule_model(st, rw, cd)
        t0 = time.perf_counter()
        sm_plan = layout_small_molecule(sm_model, 1000)
        sm_elapsed = time.perf_counter() - t0
        _assert_clean_plan(self, sm_plan)
        self.assertLess(sm_elapsed, 2.0)

        pep_model = peptide_model_fixture(45)
        t1 = time.perf_counter()
        pep_plan = layout_peptide(pep_model, 1000)
        pep_elapsed = time.perf_counter() - t1
        _assert_clean_plan(self, pep_plan)
        self.assertLess(pep_elapsed, 2.5)

    def test_scoped_layout_snapshot_matches_full_deepcopy_models_on_60k_protein(self):
        structure, rows, candidate, roles = _large_protein_context(8500)
        self.assertGreater(len(structure["atoms"]), 59000)
        t0 = time.perf_counter()
        s_struct, s_rows, s_cand, s_roles = layout_snapshot(structure, rows, candidate, roles)
        elapsed = time.perf_counter() - t0
        self.assertLess(elapsed, 0.5)
        self.assertLess(len(s_struct["atoms"]), 100)

        full_struct, full_rows, full_cand, full_roles = deepcopy((structure, rows, candidate, roles))
        raw_scoped = build_small_molecule_model(s_struct, s_rows, s_cand)
        raw_full = build_small_molecule_model(full_struct, full_rows, full_cand)
        self.assertEqual(raw_scoped, raw_full)

        scoped_model = annotate_region_model(raw_scoped, s_roles)
        full_model = annotate_region_model(raw_full, full_roles)
        for field in (
            "fragments", "rows", "candidate", "diagram_regions",
            "region_labels", "region_prefixes", "same_chain_regions", "trace_side",
        ):
            self.assertEqual(scoped_model[field], full_model[field], field)
        self.assertEqual(
            layout_small_molecule(scoped_model, 1000),
            layout_small_molecule(full_model, 1000),
        )
        # Neighboring peptide ports (499 and 501) must remain intact on receptor 500.
        rec_frag = scoped_model["fragments"]["cx/-/A/ASP 500"]
        self.assertEqual(len(rec_frag["ports"]), 2)
        # Unselected chain B in ids_a keeps same_chain_regions == False.
        self.assertFalse(scoped_model["same_chain_regions"])

        # Also verify peptide candidate slicing with empty rows preserves full CA outline.
        pep_cand = peptide_candidates(structure)[0]
        ps_struct, ps_rows, ps_cand, ps_roles = layout_snapshot(structure, [], pep_cand, roles)
        pf_struct, pf_rows, pf_cand, pf_roles = deepcopy((structure, [], pep_cand, roles))
        self.assertEqual(
            len(build_peptide_model(ps_struct, ps_rows, ps_cand)["outline"]),
            len(build_peptide_model(pf_struct, pf_rows, pf_cand)["outline"]),
        )

    def test_arrange_local_matches_layout_cost_and_is_reversible(self):
        editor = DiagramEditor(crossed())
        before = layout_cost(editor.plan)
        report = editor.arrange(["receptor:R", "receptor:R2"])
        self.assertEqual(report["before"], before)
        self.assertEqual(report["after"], layout_cost(editor.plan))
        self.assertLess(report["after"], before)
        editor.undo()
        self.assertEqual(layout_cost(editor.plan), before)


@unittest.skipIf(QtWidgets is None, "Qt required")
class Diagram2DExportPerformanceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def test_opaque_png_rgb32_pixel_parity_and_transparent_alpha(self):
        plan = layout_peptide(peptide_model_fixture(10), 1000)
        snap = DiagramSnapshot(deepcopy(plan))

        opaque_renderer = DiagramRenderer(snap, ExportOptions(width=900, background="white"))
        opaque_img = opaque_renderer.image()
        self.assertEqual(opaque_img.format(), QtGui.QImage.Format_RGB32)
        with tempfile.TemporaryDirectory() as directory:
            png_path = os.path.join(directory, "opaque.png")
            self.assertTrue(opaque_renderer.export(png_path))
            loaded = QtGui.QImage(png_path)
            self.assertEqual(
                loaded.convertToFormat(QtGui.QImage.Format_ARGB32),
                opaque_img.convertToFormat(QtGui.QImage.Format_ARGB32),
            )
            self.assertEqual(loaded.pixelColor(0, 0), QtGui.QColor("#ffffff"))

        trans_renderer = DiagramRenderer(snap, ExportOptions(width=900, background="transparent"))
        trans_img = trans_renderer.image()
        self.assertEqual(trans_img.format(), QtGui.QImage.Format_ARGB32_Premultiplied)
        self.assertEqual(trans_img.pixelColor(0, 0).alpha(), 0)

    def test_preview_cached_checkerboard_matches_14px_tiles(self):
        widget = _Preview()
        widget.resize(84, 56)
        rendered = QtGui.QImage(84, 56, QtGui.QImage.Format_RGB32)
        widget.render(rendered)
        for y in (0, 7, 14, 21, 28, 42):
            for x in (0, 7, 14, 21, 28, 42):
                expected = QtGui.QColor("#f4f4f4" if ((x // 14 + y // 14) % 2) else "#dedede")
                self.assertEqual(rendered.pixelColor(x, y), expected, (x, y))
        widget.deleteLater()


if __name__ == "__main__":
    unittest.main()
