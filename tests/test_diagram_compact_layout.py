"""Regression and benchmark tests for compact 2D interaction diagram layout and routing."""

from copy import deepcopy
import math
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

from interaction_inspector import i18n
from interaction_inspector.diagram_edit import DiagramEditor
from interaction_inspector.diagram_routes import path_bends, route_metrics
from interaction_inspector.ligand_layout import layout_molecule, ligand_candidates
from interaction_inspector.peptide_layout import layout_peptide
from interaction_inspector.peptide_model import build_peptide_model, peptide_candidates
from interaction_inspector.small_molecule import build_small_molecule_model, layout_small_molecule

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")
try:
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets
    from interaction_inspector.diagram_export import (
        DiagramExportDialog, DiagramRenderer, ExportOptions, capture_diagram,
    )
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.peptide_drawing import _smooth_contact_geometry
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtCore = QtGui = QtWidgets = None

_ZH_RE = re.compile(r"[\u4e00-\u9fff]")


def _imatinib_like_fixture():
    """Elongated 5-ring diagonal ligand (Imatinib-like) with end clusters, waist H-bonds, and dual pairs."""
    atoms, bonds = [], []
    angle = math.radians(42.0)
    ca, sa = math.cos(angle), math.sin(angle)

    def rot(x, y):
        return [x * ca - y * sa, x * sa + y * ca, 0.0]

    def add_atom(aid, name, elem, resn, resi, chain, xyz, charge=0, protein=False):
        atoms.append(dict(
            id=aid, name=name, elem=elem, object="iep", segi="", chain=chain,
            resn=resn, resi=str(resi), coord=list(xyz), occupancy=1.0,
            formal_charge=charge, is_protein=protein,
        ))
        return aid

    def add_ring6(prefix, cx, cy, hetero=None):
        hetero = hetero or {}
        ids = []
        for i in range(6):
            th = math.radians(60.0 * i)
            x, y = cx + 1.4 * math.cos(th), cy + 1.4 * math.sin(th)
            elem = hetero.get(i, "C")
            aid = add_atom(f"{prefix}_{i}", f"{elem}{prefix}{i}", elem, "STI", 1, "L", rot(x, y))
            ids.append(aid)
        for i in range(6):
            bonds.append((ids[i], ids[(i + 1) % 6], 2 if i % 2 == 0 else 1))
        return ids

    # Five linearly linked rings with rotatable linkers (pyridine-pyrimidine-phenyl-benzamide-piperazine).
    r1 = add_ring6("r1", -10.5, 0.2, hetero={2: "N"})
    r2 = add_ring6("r2", -6.3, 0.0, hetero={1: "N", 5: "N"})
    n_link = add_atom("ln1", "N13", "N", "STI", 1, "L", rot(-4.1, 0.4))
    r3 = add_ring6("r3", -1.4, 0.0)
    n_am = add_atom("ln2", "N21", "N", "STI", 1, "L", rot(1.1, -0.3))
    c_am = add_atom("lc2", "C22", "C", "STI", 1, "L", rot(2.3, 0.3))
    o_am = add_atom("lo2", "O22", "O", "STI", 1, "L", rot(2.3, 1.5))
    r4 = add_ring6("r4", 5.0, 0.0)
    c_br = add_atom("lc3", "C30", "C", "STI", 1, "L", rot(7.4, -0.2))
    r5 = add_ring6("r5", 9.8, 0.0, hetero={0: "N", 3: "N"})
    # Mark terminal piperazine nitrogen +1 protonated.
    for a in atoms:
        if a["id"] == r5[0]:
            a["formal_charge"] = 1

    bonds.extend([
        (r1[0], r2[3], 1),
        (r2[0], n_link, 1),
        (n_link, r3[3], 1),
        (r3[0], n_am, 1),
        (n_am, c_am, 1),
        (c_am, o_am, 2),
        (c_am, r4[3], 1),
        (r4[0], c_br, 1),
        (c_br, r5[3], 1),
    ])

    def add_residue(prefix, resn, resi, base_x, base_y, side_specs):
        # Standard backbone N-CA-C=O plus residue sidechain.
        bb = [
            ("N", "N", 0.0, 0.0, 0),
            ("CA", "C", 1.4, 0.0, 0),
            ("C", "C", 2.4, -1.0, 0),
            ("O", "O", 3.5, -0.8, 0),
        ]
        bb_bonds = [("N", "CA", 1), ("CA", "C", 1), ("C", "O", 2)]
        for name, elem, dx, dy, chg in bb:
            add_atom(f"{prefix}_{name}", name, elem, resn, resi, "A",
                     rot(base_x + dx, base_y + dy), charge=chg, protein=True)
        for u, v, order in bb_bonds:
            bonds.append((f"{prefix}_{u}", f"{prefix}_{v}", order))
        for name, elem, dx, dy, chg, parent, order in side_specs:
            add_atom(f"{prefix}_{name}", name, elem, resn, resi, "A",
                     rot(base_x + dx, base_y + dy), charge=chg, protein=True)
            bonds.append((f"{prefix}_{parent}", f"{prefix}_{name}", order))
        return f"iep/-/A/{resn} {resi}"

    # Left cluster (3 residues around rings 1-2; MET 318 contacts via backbone N and O).
    met318 = add_residue("met", "MET", 318, -11.0, 4.2, [
        ("CB", "C", 1.4, 1.4, 0, "CA", 1),
        ("CG", "C", 2.4, 2.2, 0, "CB", 1),
        ("SD", "S", 3.6, 1.8, 0, "CG", 1),
        ("CE", "C", 4.6, 2.6, 0, "SD", 1),
    ])
    val256 = add_residue("val", "VAL", 256, -12.5, -3.8, [
        ("CB", "C", 1.4, 1.4, 0, "CA", 1),
        ("CG1", "C", 0.5, 2.5, 0, "CB", 1),
        ("CG2", "C", 2.6, 2.2, 0, "CB", 1),
    ])
    ala269 = add_residue("ala", "ALA", 269, -7.0, -4.2, [
        ("CB", "C", 1.4, 1.4, 0, "CA", 1),
    ])
    # Waist residues (sidechain-only contacts).
    thr315 = add_residue("thr", "THR", 315, -4.0, 4.2, [
        ("CB", "C", 1.4, 1.4, 0, "CA", 1),
        ("OG1", "O", 0.4, 2.4, 0, "CB", 1),
        ("CG2", "C", 2.6, 2.2, 0, "CB", 1),
    ])
    glu286 = add_residue("glu", "GLU", 286, 1.2, -4.4, [
        ("CB", "C", 1.4, 1.4, 0, "CA", 1),
        ("CG", "C", 2.4, 2.2, 0, "CB", 1),
        ("CD", "C", 3.6, 1.6, 0, "CG", 1),
        ("OE1", "O", 4.4, 2.5, 0, "CD", 2),
        ("OE2", "O", 4.0, 0.4, -1, "CD", 1),
    ])
    # Right cluster (ASP 381 dual same-pair contacts, ILE 360, GLY 383).
    asp381 = add_residue("asp", "ASP", 381, 6.2, 4.5, [
        ("CB", "C", 1.4, 1.4, 0, "CA", 1),
        ("CG", "C", 2.4, 2.2, 0, "CB", 1),
        ("OD1", "O", 3.6, 1.8, 0, "CG", 2),
        ("OD2", "O", 2.2, 3.5, -1, "CG", 1),
    ])
    ile360 = add_residue("ile", "ILE", 360, 11.5, 3.6, [
        ("CB", "C", 1.4, 1.4, 0, "CA", 1),
        ("CG1", "C", 2.6, 2.0, 0, "CB", 1),
        ("CG2", "C", 0.6, 2.4, 0, "CB", 1),
        ("CD1", "C", 3.6, 2.8, 0, "CG1", 1),
    ])
    gly383 = add_residue("gly", "GLY", 383, 10.2, -4.0, [])

    lig_key = "iep/-/L/STI 1"
    raw_contacts = [
        # Dual same-pair contacts on MET 318 (backbone N & O -> pyridine N & C)
        (met318, "met_N", r1[2], "hbond", "matched", 2.92),
        (met318, "met_O", r1[1], "hbond", "candidate", 3.31),
        (val256, "val_CG1", r1[4], "hydrophobic", "matched", 3.74),
        (ala269, "ala_CB", r2[4], "hydrophobic", "matched", 3.86),
        (thr315, "thr_OG1", n_link, "hbond", "matched", 2.84),
        (glu286, "glu_OE1", n_am, "hbond", "matched", 2.95),
        # Dual same-pair bidentate contacts on ASP 381 (sidechain OD1 H-bond + OD2 salt bridge to piperazine N)
        (asp381, "asp_OD1", r5[0], "hbond", "candidate", 3.12),
        (asp381, "asp_OD2", r5[0], "salt_bridge", "matched", 3.68),
        (ile360, "ile_CD1", r5[1], "hydrophobic", "matched", 3.81),
        (gly383, "gly_O", r5[4], "hbond", "matched", 3.05),
    ]
    rows = []
    for idx, (rec_res, aid, bid, kind, status, dist) in enumerate(raw_contacts):
        rows.append(dict(
            index=idx, id=idx, a_residue=rec_res, b_residue=lig_key,
            a_ids=[aid], b_ids=[bid], type=kind, status=status, distance=dist,
            atom_pairs=[[aid, bid, dist]], donor_side="A" if kind == "hbond" else "",
        ))
    ids_a = [a["id"] for a in atoms if a["chain"] == "A"]
    ids_b = [a["id"] for a in atoms if a["chain"] == "L"]
    structure = dict(atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=ids_b)
    result = dict(
        name="imatinib-like",
        selection_a="iep and chain A",
        selection_b="iep and chain L",
        interactions=rows,
        parameters={},
        chemical_structure=structure,
        atoms={a["id"]: a for a in atoms},
    )
    return structure, rows, result


def _shared_receptor_peptide_fixture():
    """4HHB-like peptide-receptor complex where one receptor contacts adjacent sites and another contacts opposite ends."""
    atoms, bonds = [], []

    def add_atom(aid, name, elem, resn, resi, chain, xyz, charge=0):
        atoms.append(dict(
            id=aid, name=name, elem=elem, object="hhb", segi="", chain=chain,
            resn=resn, resi=str(resi), coord=list(xyz), occupancy=1.0,
            formal_charge=charge, is_protein=True,
        ))
        return aid

    # 10-residue peptide chain P in a gentle arc.
    prev_c = None
    pep_keys = []
    for i in range(1, 11):
        th = math.radians(-110.0 + (i - 1) * 24.0)
        bx, by = 8.0 * math.cos(th), 8.0 * math.sin(th)
        resn = "GLU" if i in (2, 3, 4) else ("LYS" if i in (6, 7) else "SER")
        n_id = add_atom(f"p{i}_N", "N", "N", resn, i, "P", [bx - 0.6, by, 0.0])
        ca_id = add_atom(f"p{i}_CA", "CA", "C", resn, i, "P", [bx, by, 0.0])
        c_id = add_atom(f"p{i}_C", "C", "C", resn, i, "P", [bx + 0.6, by, 0.0])
        o_id = add_atom(f"p{i}_O", "O", "O", resn, i, "P", [bx + 0.6, by + 1.0, 0.0])
        cb_id = add_atom(f"p{i}_CB", "CB", "C", resn, i, "P", [bx, by - 1.2, 0.0])
        cg_id = add_atom(f"p{i}_OG", "OG", "O", resn, i, "P", [bx, by - 2.4, 0.0],
                         charge=(-1 if resn == "GLU" else 0))
        bonds.extend([
            (n_id, ca_id, 1), (ca_id, c_id, 1), (c_id, o_id, 2),
            (ca_id, cb_id, 1), (cb_id, cg_id, 1),
        ])
        if prev_c is not None:
            bonds.append((prev_c, n_id, 1))
        prev_c = c_id
        pep_keys.append(f"hhb/-/P/{resn} {i}")

    def add_receptor(prefix, resn, resi, x, y, extra):
        add_atom(f"{prefix}_N", "N", "N", resn, resi, "A", [x - 1.0, y, 0.0])
        add_atom(f"{prefix}_CA", "CA", "C", resn, resi, "A", [x, y, 0.0])
        add_atom(f"{prefix}_C", "C", "C", resn, resi, "A", [x + 1.0, y, 0.0])
        add_atom(f"{prefix}_O", "O", "O", resn, resi, "A", [x + 1.0, y + 1.0, 0.0])
        bonds.extend([
            (f"{prefix}_N", f"{prefix}_CA", 1),
            (f"{prefix}_CA", f"{prefix}_C", 1),
            (f"{prefix}_C", f"{prefix}_O", 2),
        ])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"{prefix}_{name}", name, elem, resn, resi, "A", [x + dx, y + dy, 0.0], charge=chg)
            bonds.append((f"{prefix}_{parent}", f"{prefix}_{name}", order))
        return f"hhb/-/A/{resn} {resi}"

    # ARG 92 contacts adjacent peptide sites 2, 3, 4 -> must consolidate into 1 outer node.
    arg92 = add_receptor("r92", "ARG", 92, -6.0, 12.0, [
        ("CB", "C", 0.0, -1.3, 0, "CA", 1),
        ("CG", "C", 0.5, -2.5, 0, "CB", 1),
        ("NH1", "N", 1.2, -3.5, 1, "CG", 1),
        ("NH2", "N", -0.4, -3.6, 0, "CG", 1),
    ])
    # ASP 94 contacts adjacent peptide sites 6, 7 -> must consolidate into 1 outer node.
    asp94 = add_receptor("d94", "ASP", 94, 6.0, 12.0, [
        ("CB", "C", 0.0, -1.3, 0, "CA", 1),
        ("CG", "C", 0.6, -2.4, 0, "CB", 1),
        ("OD1", "O", 1.5, -3.1, 0, "CG", 2),
        ("OD2", "O", -0.3, -3.3, -1, "CG", 1),
    ])
    # TYR 42 contacts genuinely opposite ring sides (site 1 and site 5, 180 deg across core) -> must stay split.
    tyr42 = add_receptor("y42", "TYR", 42, 0.0, -14.0, [
        ("CB", "C", 0.0, 1.3, 0, "CA", 1),
        ("OH", "O", 0.5, 2.6, 0, "CB", 1),
    ])
    # Unique single-site receptor SER 80 at site 10.
    ser80 = add_receptor("s80", "SER", 80, 0.0, 14.0, [
        ("CB", "C", 0.0, -1.3, 0, "CA", 1),
        ("OG", "O", 0.4, -2.5, 0, "CB", 1),
    ])

    raw_rows = [
        (arg92, "r92_NH1", pep_keys[1], "p2_OG", "salt_bridge", "matched", 3.10),
        (arg92, "r92_NH2", pep_keys[2], "p3_OG", "hbond", "matched", 2.88),
        (arg92, "r92_NH1", pep_keys[3], "p4_OG", "hbond", "candidate", 3.25),
        (tyr42, "y42_OH", pep_keys[4], "p5_OG", "hbond", "matched", 3.04),
        (asp94, "d94_OD1", pep_keys[5], "p6_OG", "hbond", "matched", 2.79),
        (asp94, "d94_OD2", pep_keys[6], "p7_OG", "salt_bridge", "matched", 3.35),
        (ser80, "s80_OG", pep_keys[9], "p10_OG", "hbond", "matched", 2.91),
        (tyr42, "y42_OH", pep_keys[0], "p1_OG", "hbond", "matched", 2.96),
    ]
    rows = []
    for idx, (rec_res, aid, pep_res, bid, kind, status, dist) in enumerate(raw_rows):
        rows.append(dict(
            index=idx, id=idx, a_residue=rec_res, b_residue=pep_res,
            a_ids=[aid], b_ids=[bid], type=kind, status=status, distance=dist,
            atom_pairs=[[aid, bid, dist]],
        ))
    ids_a = [a["id"] for a in atoms if a["chain"] == "A"]
    ids_b = [a["id"] for a in atoms if a["chain"] == "P"]
    structure = dict(atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=ids_b)
    result = dict(
        name="hhb-shared-receptor",
        selection_a="hhb and chain A",
        selection_b="hhb and chain P",
        interactions=rows,
        parameters={},
        chemical_structure=structure,
        atoms={a["id"]: a for a in atoms},
    )
    return structure, rows, result


def _avg_contact_length(plan):
    lengths = [
        sum(math.dist(a, b) for a, b in zip(c["points"], c["points"][1:]))
        for c in plan["contacts"]
    ]
    return sum(lengths) / len(lengths) if lengths else 0.0


def _assert_clean_plan(case, plan):
    diag = plan["diagnostics"]
    case.assertEqual(diag["node_overlaps"], 0, diag)
    case.assertEqual(diag["label_overlaps"], 0, diag)
    case.assertEqual(diag["route_obstacles_after"], 0, diag)
    case.assertLessEqual(diag["crossings_after"], diag["crossings_before"])
    metrics = route_metrics(plan["contacts"])
    case.assertEqual(diag["crossings_after"], metrics["crossings"])
    case.assertEqual(diag["shared_segments_after"], metrics["shared_segments"])
    case.assertAlmostEqual(diag["shared_length_after"], metrics["shared_length"], places=6)
    for node in plan["fragments"]:
        expected_ids = {str(a["id"]) for a in node["fragment"]["atoms"]}
        case.assertEqual(set(node["positions"]), expected_ids)
        for pt in node["positions"].values():
            case.assertTrue(all(math.isfinite(float(v)) for v in pt))


class CompactLayoutAlgorithmTests(unittest.TestCase):
    def test_pca_major_axis_alignment_and_elongated_ligand_compactness(self):
        structure, rows, _ = _imatinib_like_fixture()
        cand = ligand_candidates(structure)[0]
        model = build_small_molecule_model(structure, rows, cand)
        plan = layout_small_molecule(model, width=1000, compact_receptors=True, show_index=False)
        _assert_clean_plan(self, plan)

        ligand = next(n for n in plan["fragments"] if n["role"] == "ligand")
        lig_w, lig_h = ligand["bounds"][2], ligand["bounds"][3]
        self.assertGreater(lig_w, lig_h * 2.0, "PCA major-axis alignment must lay elongated ligand horizontally")

        # Compact contour layout dramatically beats legacy fixed-ellipse proportions (old ~868k px², avg ~199 px).
        area = plan["width"] * plan["height"]
        avg_len = _avg_contact_length(plan)
        self.assertLess(area, 720000.0, f"Expected compact canvas area, got {plan['width']}x{plan['height']}")
        self.assertLess(avg_len, 135.0, f"Expected tight chemical contact length, got {avg_len:.1f} px")
        self.assertEqual(plan["index_entries"], [])

    def test_unobstructed_straight_lines_and_symmetric_micro_arcs(self):
        structure, rows, _ = _imatinib_like_fixture()
        cand = ligand_candidates(structure)[0]
        model = build_small_molecule_model(structure, rows, cand)
        plan = layout_small_molecule(model, width=1000, compact_receptors=True, show_index=False)
        _assert_clean_plan(self, plan)

        self.assertEqual(plan["diagnostics"]["crossings_after"], 0)
        self.assertEqual(plan["diagnostics"]["shared_segments_after"], 0)

        by_rec = {}
        for c in plan["contacts"]:
            by_rec.setdefault(c["row"]["receptorFragment"], []).append(c)

        # Single-contact unobstructed pairs must be 2-point zero-bend straight lines.
        single_contacts = [cs[0] for cs in by_rec.values() if len(cs) == 1]
        straight_count = sum(1 for c in single_contacts if len(c["points"]) == 2 and path_bends(c["points"]) == 0)
        self.assertGreaterEqual(straight_count, len(single_contacts) - 1,
                                f"Expected nearly all single contacts straight, got {straight_count}/{len(single_contacts)}")

        # Dual contacts on the same receptor-ligand pair must separate cleanly without crossing or sharing segments.
        dual_groups = [cs for cs in by_rec.values() if len(cs) == 2]
        self.assertEqual(len(dual_groups), 2)
        has_micro_arc = False
        for group in dual_groups:
            metrics = route_metrics(group)
            self.assertEqual(metrics["crossings"], 0)
            self.assertEqual(metrics["shared_segments"], 0)
            for c in group:
                self.assertIn(len(c["points"]), (2, 5))
                if len(c["points"]) == 5:
                    has_micro_arc = True
        self.assertTrue(has_micro_arc, "Bidentate dual contacts sharing an endpoint must emit 5-point symmetric micro-arcs")

    def test_compact_receptors_hides_only_noncontact_sidechain_backbones_and_keeps_all_positions(self):
        structure, rows, _ = _imatinib_like_fixture()
        cand = ligand_candidates(structure)[0]
        model = build_small_molecule_model(structure, rows, cand)
        full = layout_small_molecule(model, width=1000, compact_receptors=False, show_index=False)
        compact = layout_small_molecule(model, width=1000, compact_receptors=True, show_index=False)
        _assert_clean_plan(self, full)
        _assert_clean_plan(self, compact)

        full_by_key = {n["key"]: n for n in full["fragments"] if n["role"] == "receptor"}
        comp_by_key = {n["key"]: n for n in compact["fragments"] if n["role"] == "receptor"}

        # Sidechain-only non-GLY/PRO residues must hide backbone N, C, O while keeping CA and full positions.
        for key in ("iep/-/A/GLU 286", "iep/-/A/ASP 381", "iep/-/A/THR 315", "iep/-/A/VAL 256"):
            node = comp_by_key[key]
            hidden = set(node.get("hidden_atom_ids", ()))
            atom_names = {a["id"]: a["name"] for a in node["fragment"]["atoms"]}
            self.assertEqual({atom_names[aid] for aid in hidden}, {"N", "C", "O"})
            self.assertEqual(set(node["positions"]), set(atom_names))
            full_area = full_by_key[key]["bounds"][2] * full_by_key[key]["bounds"][3]
            comp_area = node["bounds"][2] * node["bounds"][3]
            self.assertLess(comp_area, full_area)

        # Backbone-contacting MET 318 and GLY 383 must NOT hide backbone atoms.
        for key in ("iep/-/A/MET 318", "iep/-/A/GLY 383"):
            self.assertFalse(comp_by_key[key].get("hidden_atom_ids"))

    def test_small_molecule_all_flag_combinations_zero_overlap_deterministic_immutable(self):
        structure, rows, _ = _imatinib_like_fixture()
        cand = ligand_candidates(structure)[0]
        model = build_small_molecule_model(structure, rows, cand)
        before = deepcopy(model)

        heights = {}
        for compact in (False, True):
            for show_index in (True, False):
                plan = layout_small_molecule(model, width=1000, compact_receptors=compact, show_index=show_index)
                self.assertEqual(model, before)
                _assert_clean_plan(self, plan)
                self.assertEqual(len(plan["contacts"]), len(rows))
                self.assertEqual(len(plan["index_entries"]), len(rows) if show_index else 0)
                self.assertEqual(plan, layout_small_molecule(
                    model, width=1000, compact_receptors=compact, show_index=show_index))
                heights[(compact, show_index)] = plan["height"]

        self.assertLess(heights[(False, False)], heights[(False, True)] - 60.0)
        self.assertLess(heights[(True, False)], heights[(True, True)] - 60.0)

    def test_peptide_consolidate_receptors_merges_adjacent_splits_distant_and_keeps_all_contacts(self):
        structure, rows, _ = _shared_receptor_peptide_fixture()
        cand = peptide_candidates(structure)[0]
        model = build_peptide_model(structure, rows, cand)
        before = deepcopy(model)

        split_plan = layout_peptide(model, width=1000, compact_receptors=False,
                                    consolidate_receptors=False, show_index=True)
        merged_plan = layout_peptide(model, width=1000, compact_receptors=True,
                                     consolidate_receptors=True, show_index=False)
        self.assertEqual(model, before)
        _assert_clean_plan(self, split_plan)
        _assert_clean_plan(self, merged_plan)

        # All 8 source contact rows must remain completely independent (never aggregated).
        self.assertEqual({c["index"] for c in split_plan["contacts"]}, set(range(len(rows))))
        self.assertEqual({c["index"] for c in merged_plan["contacts"]}, set(range(len(rows))))

        # Count outer receptor fragment nodes per residue key.
        def rec_counts(plan):
            counts = {}
            for n in plan["fragments"]:
                if n["role"] == "receptor":
                    counts[n["key"]] = counts.get(n["key"], 0) + 1
            return counts

        c_split = rec_counts(split_plan)
        c_merged = rec_counts(merged_plan)
        self.assertEqual(c_split["hhb/-/A/ARG 92"], 3)
        self.assertLess(c_merged["hhb/-/A/ARG 92"], c_split["hhb/-/A/ARG 92"],
                        "Classic consolidate_receptors must reduce shared ARG 92 duplicates")
        self.assertEqual(c_split["hhb/-/A/ASP 94"], 2)
        self.assertEqual(c_merged["hhb/-/A/ASP 94"], 1, "Adjacent peptide sites 6,7 must share one ASP 94 node")
        self.assertEqual(c_merged["hhb/-/A/TYR 42"], 2, "Opposite-end sites 1 & 10 must stay split around core")
        self.assertLess(len(merged_plan["fragments"]), len(split_plan["fragments"]))
        self.assertLess(merged_plan["height"], split_plan["height"])

        # Editorial Interface Strip always guarantees zero receptor duplicates regardless of consolidate_receptors.
        ed_plan = layout_peptide(model, width=1000, compact_receptors=True,
                                 consolidate_receptors=False, show_index=False, style="editorial")
        _assert_clean_plan(self, ed_plan)
        self.assertEqual(ed_plan["diagnostics"].get("receptor_duplicates", 0), 0)
        self.assertTrue(all(count == 1 for count in rec_counts(ed_plan).values()))

        # Determinism across all combinations.
        for compact in (False, True):
            for consolidate in (False, True):
                for show_index in (True, False):
                    p = layout_peptide(model, width=1000, compact_receptors=compact,
                                       consolidate_receptors=consolidate, show_index=show_index)
                    _assert_clean_plan(self, p)
                    self.assertEqual(len(p["contacts"]), len(rows))
                    self.assertEqual(len(p["index_entries"]), len(rows) if show_index else 0)
                    self.assertEqual(p, layout_peptide(model, width=1000, compact_receptors=compact,
                                                       consolidate_receptors=consolidate, show_index=show_index))

    def test_acyclic_bond_relaxation_preserves_exact_bond_lengths_and_rings(self):
        structure, _, _ = _imatinib_like_fixture()
        cand = ligand_candidates(structure)[0]
        lig_atoms = [a for a in structure["atoms"] if a["chain"] == "L"]
        lig_ids = {a["id"] for a in lig_atoms}
        lig_bonds = [b for b in structure["bonds"] if b[0] in lig_ids and b[1] in lig_ids]
        laid = layout_molecule(lig_atoms, lig_bonds)
        pos = laid["positions"]
        self.assertEqual(set(pos), lig_ids)
        # Every covalent bond keeps unit normalized length (~1.0) after acyclic relaxation.
        for u, v, _ in lig_bonds:
            d = math.dist(pos[u], pos[v])
            self.assertAlmostEqual(d, 1.0, places=4, msg=f"Bond {u}-{v} distorted to {d}")
        # Deterministic output.
        self.assertEqual(laid, layout_molecule(lig_atoms, lig_bonds))

    def test_editor_drag_and_local_arrange_work_on_compact_straight_and_microarc_plans(self):
        sm_struct, sm_rows, _ = _imatinib_like_fixture()
        sm_model = build_small_molecule_model(sm_struct, sm_rows, ligand_candidates(sm_struct)[0])
        sm_plan = layout_small_molecule(sm_model, width=1000, compact_receptors=True, show_index=False)

        pep_struct, pep_rows, _ = _shared_receptor_peptide_fixture()
        pep_model = build_peptide_model(pep_struct, pep_rows, peptide_candidates(pep_struct)[0])
        pep_plan = layout_peptide(pep_model, width=1000, compact_receptors=True,
                                  consolidate_receptors=True, show_index=False)

        for plan in (sm_plan, pep_plan):
            editor = DiagramEditor(plan)
            rec = next(n for n in editor.plan["fragments"] if n["role"] == "receptor")
            occ = rec.get("occurrence", rec["key"])
            before_pos = deepcopy(rec["positions"])
            moved = editor.move(occ, 14.0, -10.0)
            after_rec = next(n for n in moved["fragments"] if n.get("occurrence", n["key"]) == occ)
            self.assertGreater(math.dist(next(iter(before_pos.values())),
                                         next(iter(after_rec["positions"].values()))), 1.0)
            # Local arrange runs cleanly on dragged compact/consolidated nodes.
            report = editor.arrange({occ})
            self.assertIsInstance(report, dict)
            # Snapshot + restore round-trip and undo work cleanly.
            snap = editor.snapshot()
            replayed = DiagramEditor(plan, snap)
            self.assertEqual(replayed.plan["contacts"], editor.plan["contacts"])
            editor.undo()
            editor.redo()


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class CompactLayoutQtTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def tearDown(self):
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def _make_widget(self, result):
        w = LigandDiagram()
        w.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        w.resize(1000, 820)
        w.set_theme(PluginTheme("#ffffff"))
        w.show()
        w.set_rows(result, list(range(len(result["interactions"]))))
        for _ in range(4):
            self.app.processEvents()
        self.addCleanup(w.close)
        self.addCleanup(w.deleteLater)
        return w

    def test_smooth_contact_geometry_collapses_collinear_and_bounds_overshoot(self):
        # Near-collinear 3-point path must collapse to a pure straight 2-element path.
        path, *_ = _smooth_contact_geometry([(0.0, 0.0), (100.0, 0.8), (200.0, 0.0)], 10.0, 10.0)
        self.assertEqual(path.elementCount(), 2)
        # Bent 3-point path must clamp control-point overshoot (<= 16 px beyond midpoint).
        cpath, _, ctrl, _, _ = _smooth_contact_geometry([(0.0, 0.0), (100.0, 40.0), (200.0, 0.0)], 10.0, 10.0)
        self.assertGreaterEqual(cpath.elementCount(), 3)
        self.assertLessEqual(math.hypot(ctrl.x() - 100.0, ctrl.y() - 40.0), 16.5)

    def test_ui_defaults_toggles_export_and_english_i18n_roundtrip(self):
        _, _, sm_res = _imatinib_like_fixture()
        _, _, pep_res = _shared_receptor_peptide_fixture()

        # 1. Small molecule defaults, toggles, view_state roundtrip, hidden-atom export exclusion.
        w = self._make_widget(sm_res)
        self.assertTrue(w._compact_receptors)
        self.assertTrue(w._consolidate_receptors)
        self.assertFalse(w._show_index)
        self.assertEqual(w._peptide_plan["index_entries"], [])
        self.assertEqual({it.atom["id"] for it in w.atom_items.values()}, set(sm_res["atoms"]))
        hidden_items = [it for it in w.atom_items.values() if getattr(it, "_hidden", False)]
        self.assertTrue(hidden_items)
        self.assertTrue(all(not it.isVisible() for it in hidden_items))

        # Toggle show_index & compact_receptors and verify view_state roundtrip.
        compact_h = w._peptide_plan["height"]
        w.set_show_index(True)
        self.assertEqual(len(w._peptide_plan["index_entries"]), len(sm_res["interactions"]))
        self.assertGreater(w._peptide_plan["height"], compact_h + 60.0)
        w.set_compact_receptors(False)
        self.assertFalse(any(getattr(it, "_hidden", False) for it in w.atom_items.values()))
        saved = w.view_state()
        self.assertFalse(saved["compact_receptors"])
        self.assertTrue(saved["show_index"])
        w.set_compact_receptors(True)
        w.set_show_index(False)
        w.restore_view_state(saved)
        self.assertFalse(w._compact_receptors)
        self.assertTrue(w._show_index)

        # PNG & SVG export succeed with valid XML and skip hidden backbone atoms.
        w.set_compact_receptors(True)
        w.set_show_index(False)
        snap = capture_diagram(w)
        renderer = DiagramRenderer(snap, ExportOptions(width=1200, background="white"))
        self.assertFalse(any(getattr(it.source, "_hidden", False) for it in renderer.items))
        with TemporaryDirectory() as tmp:
            png = Path(tmp) / "compact.png"
            svg = Path(tmp) / "compact.svg"
            self.assertTrue(renderer.export(png))
            self.assertTrue(renderer.export(svg))
            img = QtGui.QImage(str(png))
            self.assertFalse(img.isNull())
            root = ElementTree.fromstring(svg.read_text(encoding="utf-8"))
            svg_text = " ".join(root.itertext())
            self.assertIn("STI", svg_text)
            self.assertIn("ASP", svg_text)
        renderer.owner.deleteLater()

        # 2. Peptide zero-duplicate editorial default vs classic consolidate_receptors toggle in UI.
        w.set_rows(pep_res, list(range(len(pep_res["interactions"]))))
        for _ in range(4):
            self.app.processEvents()
        self.assertTrue(w._peptide_mode)
        self.assertEqual(w._peptide_plan["diagnostics"].get("receptor_duplicates", 0), 0)
        w.set_diagram_style("classic")
        merged_count = len(w._peptide_plan["fragments"])
        w.set_consolidate_receptors(False)
        split_count = len(w._peptide_plan["fragments"])
        self.assertLess(merged_count, split_count)
        w.set_consolidate_receptors(True)
        w.set_diagram_style("editorial")

        # 3. English i18n zero-CJK leak check on all new menu actions + tooltips & roundtrip to zh_CN.
        i18n.set_language("en_US", persist=False)
        i18n.retranslate_widget_tree(w)
        for act in (w.compact_receptors_action, w.consolidate_receptors_action, w.show_index_action):
            self.assertFalse(_ZH_RE.search(act.text()), f"CJK leaked in action text: {act.text()!r}")
            self.assertFalse(_ZH_RE.search(act.toolTip()), f"CJK leaked in action tip: {act.toolTip()!r}")
        i18n.set_language("zh_CN", persist=False)
        i18n.retranslate_widget_tree(w)
        self.assertEqual(w.compact_receptors_action.text(), "精简残基主链")
        self.assertEqual(w.consolidate_receptors_action.text(), "合并共享受体残基")
        self.assertEqual(w.show_index_action.text(), "底部索引")

    def test_export_dialog_left_settings_panel_is_unobstructed_and_clickable(self):
        _, _, sm_res = _imatinib_like_fixture()
        w = self._make_widget(sm_res)
        dlg = DiagramExportDialog(w)
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(dlg.close)
        self.addCleanup(dlg.deleteLater)
        dlg.show()
        for _ in range(4):
            self.app.processEvents()
        # _SceneOwner must not be a QWidget overlay covering the left settings controls.
        self.assertNotIsInstance(dlg._renderer.owner, QtWidgets.QWidget)
        for ctrl in (dlg.preset, dlg.units, dlg.width_spin, dlg.auto_height,
                     dlg.dpi, dlg.background, dlg.font_scale, dlg.line_scale, dlg.crop):
            pt = ctrl.mapTo(dlg, ctrl.rect().center())
            hit = dlg.childAt(pt)
            self.assertIsNotNone(hit)
            self.assertTrue(hit is ctrl or ctrl.isAncestorOf(hit),
                            f"Control {ctrl} blocked by {hit}")
        # Verify real checkbox toggle via click/interaction updates controls and preview cleanly.
        self.assertTrue(dlg.auto_height.isChecked())
        self.assertFalse(dlg.height_spin.isEnabled())
        dlg.auto_height.click()
        self.app.processEvents()
        self.assertFalse(dlg.auto_height.isChecked())
        self.assertTrue(dlg.height_spin.isEnabled())
        dlg.preset.setCurrentIndex(1)
        self.app.processEvents()
        self.assertEqual(dlg.units.currentIndex(), 1)
        self.assertAlmostEqual(dlg.width_spin.value(), 88.0, places=1)
        dlg.refresh_preview()
        self.assertIsNotNone(dlg._renderer)
        self.assertNotIsInstance(dlg._renderer.owner, QtWidgets.QWidget)


if __name__ == "__main__":
    unittest.main()
