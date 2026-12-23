"""Unit and Qt tests for Editorial PoseView (Style B) & Real-Shape Ribbon (S1) diagrams."""

from copy import deepcopy
import math
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

from interaction_inspector import i18n
from interaction_inspector.diagram_edit import DiagramEditor, FragmentDragPreview
from interaction_inspector.diagram_editorial import poseview_stub_hidden_ids
from interaction_inspector.diagram_routes import route_metrics
from interaction_inspector.diagram_titles import (
    title_is_adjacent,
    title_is_inward,
    title_is_outward,
)
from interaction_inspector.ligand_layout import ligand_candidates
from interaction_inspector.peptide_layout import layout_peptide, _segment_box
from interaction_inspector.peptide_model import build_peptide_model, peptide_candidates
from interaction_inspector.small_molecule import build_small_molecule_model, layout_small_molecule
from tests.test_diagram_compact_layout import (
    _imatinib_like_fixture,
    _shared_receptor_peptide_fixture,
)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")
try:
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets
    from interaction_inspector.diagram_export import DiagramRenderer, ExportOptions, capture_diagram
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.peptide_drawing import (
        _FoldInsetItem,
        _GapBridgeItem,
        _PillNodeItem,
        _SpineItem,
        _StemItem,
    )
    from interaction_inspector.theme import PluginTheme
    from tests.test_small_molecule_diagram import _fixture as _mixed_sm_fixture
except ImportError:
    QtCore = QtGui = QtWidgets = None

_ZH_RE = re.compile(r"[\u4e00-\u9fff]")


def _folded_peptide_fixture():
    """24-residue 3D folded peptide with polar, salt, pi-stacking, and hydrophobic receptors."""
    atoms, bonds = [], []

    def add_atom(aid, name, elem, resn, resi, chain, xyz, charge=0):
        atoms.append(dict(
            id=aid, name=name, elem=elem, object="fold24", segi="", chain=chain,
            resn=resn, resi=str(resi), coord=list(xyz), occupancy=1.0,
            formal_charge=charge, is_protein=True, index=len(atoms) + 1,
        ))
        return aid

    specs = {
        3: ("SER", [("CB", "C", 0.0, 1.3, 0, "CA", 1), ("OG", "O", 0.6, 2.3, 0, "CB", 1)]),
        6: ("VAL", [("CB", "C", 0.0, 1.3, 0, "CA", 1), ("CG1", "C", -0.8, 2.3, 0, "CB", 1), ("CG2", "C", 0.8, 2.3, 0, "CB", 1)]),
        10: ("ARG", [("CB", "C", 0.0, -1.3, 0, "CA", 1), ("CG", "C", 0.3, -2.5, 0, "CB", 1),
                     ("CZ", "C", 0.0, -3.7, 0, "CG", 1), ("NH1", "N", -0.8, -4.6, 1, "CZ", 2),
                     ("NH2", "N", 0.8, -4.6, 0, "CZ", 1)]),
        14: ("LEU", [("CB", "C", 0.0, 1.3, 0, "CA", 1), ("CG", "C", 0.3, 2.5, 0, "CB", 1),
                     ("CD1", "C", -0.6, 3.4, 0, "CG", 1), ("CD2", "C", 1.1, 3.4, 0, "CG", 1)]),
        18: ("TYR", [("CB", "C", 0.0, -1.3, 0, "CA", 1), ("CG", "C", 0.0, -2.6, 0, "CB", 1),
                     ("CD1", "C", -1.1, -3.3, 0, "CG", 2), ("CE1", "C", -1.1, -4.6, 0, "CD1", 1),
                     ("CZ", "C", 0.0, -5.3, 0, "CE1", 2), ("CE2", "C", 1.1, -4.6, 0, "CZ", 1),
                     ("CD2", "C", 1.1, -3.3, 0, "CE2", 2), ("OH", "O", 0.0, -6.6, 0, "CZ", 1)]),
    }
    prev_c = None
    pep_keys = {}
    for i in range(1, 25):
        t = (i - 1) / 23.0
        bx = -18.0 + t * 36.0
        by = 5.4 * math.sin(t * math.pi * 2.4 + 0.3)
        bz = 1.6 * math.cos(t * math.pi * 2.0)
        resn, extra = specs.get(i, ("ALA", []))
        n_id = add_atom(f"p{i}_N", "N", "N", resn, i, "P", [bx - 0.55, by, bz])
        ca_id = add_atom(f"p{i}_CA", "CA", "C", resn, i, "P", [bx, by, bz])
        c_id = add_atom(f"p{i}_C", "C", "C", resn, i, "P", [bx + 0.55, by, bz])
        o_id = add_atom(f"p{i}_O", "O", "O", resn, i, "P", [bx + 0.55, by + 0.9, bz])
        bonds.extend([(n_id, ca_id, 1), (ca_id, c_id, 1), (c_id, o_id, 2)])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"p{i}_{name}", name, elem, resn, i, "P", [bx + dx, by + dy, bz], charge=chg)
            bonds.append((f"p{i}_{parent}", f"p{i}_{name}", order))
        if resn == "TYR":
            bonds.append((f"p{i}_CG", f"p{i}_CD2", 1))
        if prev_c is not None:
            bonds.append((prev_c, n_id, 1))
        prev_c = c_id
        pep_keys[i] = f"fold24/-/P/{resn} {i}"

    def add_rec(prefix, resn, resi, x, y, extra, ring_close=None):
        add_atom(f"{prefix}_N", "N", "N", resn, resi, "A", [x - 0.9, y, 0.0])
        add_atom(f"{prefix}_CA", "CA", "C", resn, resi, "A", [x, y, 0.0])
        add_atom(f"{prefix}_C", "C", "C", resn, resi, "A", [x + 0.9, y, 0.0])
        add_atom(f"{prefix}_O", "O", "O", resn, resi, "A", [x + 0.9, y + 0.9, 0.0])
        bonds.extend([(f"{prefix}_N", f"{prefix}_CA", 1), (f"{prefix}_CA", f"{prefix}_C", 1), (f"{prefix}_C", f"{prefix}_O", 2)])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"{prefix}_{name}", name, elem, resn, resi, "A", [x + dx, y + dy, 0.0], charge=chg)
            bonds.append((f"{prefix}_{parent}", f"{prefix}_{name}", order))
        if ring_close:
            for u, v, o in ring_close:
                bonds.append((f"{prefix}_{u}", f"{prefix}_{v}", o))
        return f"fold24/-/A/{resn} {resi}"

    tyr102 = add_rec("y102", "TYR", 102, -14.0, 9.0, [
        ("CB", "C", 0.0, -1.3, 0, "CA", 1), ("CG", "C", 0.0, -2.6, 0, "CB", 1),
        ("CD1", "C", -1.1, -3.3, 0, "CG", 2), ("CE1", "C", -1.1, -4.6, 0, "CD1", 1),
        ("CZ", "C", 0.0, -5.3, 0, "CE1", 2), ("CE2", "C", 1.1, -4.6, 0, "CZ", 1),
        ("CD2", "C", 1.1, -3.3, 0, "CE2", 2), ("OH", "O", 0.0, -6.6, 0, "CZ", 1),
    ], ring_close=[("CG", "CD2", 1)])
    leu189 = add_rec("l189", "LEU", 189, -9.0, 10.0, [("CB", "C", 0.0, -1.3, 0, "CA", 1), ("CD1", "C", 0.4, -2.5, 0, "CB", 1)])
    asp231 = add_rec("d231", "ASP", 231, -2.0, -11.0, [
        ("CB", "C", 0.0, 1.3, 0, "CA", 1), ("CG", "C", 0.0, 2.5, 0, "CB", 1),
        ("OD1", "O", -0.9, 3.4, 0, "CG", 2), ("OD2", "O", 0.9, 3.4, -1, "CG", 1),
    ])
    ile233 = add_rec("i233", "ILE", 233, 4.0, 10.0, [("CB", "C", 0.0, -1.3, 0, "CA", 1), ("CD1", "C", 0.4, -2.5, 0, "CB", 1)])
    phe88 = add_rec("f88", "PHE", 88, 10.0, -12.0, [
        ("CB", "C", 0.0, 1.3, 0, "CA", 1), ("CG", "C", 0.0, 2.6, 0, "CB", 1),
        ("CD1", "C", -1.1, 3.3, 0, "CG", 2), ("CE1", "C", -1.1, 4.6, 0, "CD1", 1),
        ("CZ", "C", 0.0, 5.3, 0, "CE1", 2), ("CE2", "C", 1.1, 4.6, 0, "CZ", 1),
        ("CD2", "C", 1.1, 3.3, 0, "CE2", 2),
    ], ring_close=[("CG", "CD2", 1)])

    raw = [
        (tyr102, ["y102_OH"], pep_keys[3], ["p3_OG"], "hbond", "matched", 2.86, "B"),
        (leu189, ["l189_CD1"], pep_keys[6], ["p6_CG1"], "hydrophobic", "matched", 3.74, ""),
        (asp231, ["d231_OD1"], pep_keys[10], ["p10_NH2"], "hbond", "matched", 3.01, "B"),
        (asp231, ["d231_OD2"], pep_keys[10], ["p10_NH1"], "salt_bridge", "matched", 3.58, ""),
        (ile233, ["i233_CD1"], pep_keys[14], ["p14_CD1"], "hydrophobic", "matched", 3.81, ""),
        (phe88, ["f88_CG", "f88_CD1", "f88_CE1", "f88_CZ", "f88_CE2", "f88_CD2"],
         pep_keys[18], ["p18_CG", "p18_CD1", "p18_CE1", "p18_CZ", "p18_CE2", "p18_CD2"],
         "pi_stacking", "matched", 3.85, ""),
    ]
    rows = [
        dict(index=idx, id=idx, a_residue=rec, b_residue=pep, a_ids=aids, b_ids=bids,
             type=kind, status=status, distance=dist, atom_pairs=[[aids[0], bids[0], dist]], donor_side=donor)
        for idx, (rec, aids, pep, bids, kind, status, dist, donor) in enumerate(raw)
    ]
    structure = dict(
        atoms=atoms, bonds=bonds,
        ids_a=[a["id"] for a in atoms if a["chain"] == "A"],
        ids_b=[a["id"] for a in atoms if a["chain"] == "P"],
    )
    result = dict(
        name="fold24", selection_a="fold24 and chain A", selection_b="fold24 and chain P",
        interactions=rows, parameters={}, chemical_structure=structure,
        atoms={a["id"]: a for a in atoms},
    )
    return structure, rows, result


class EditorialLayoutAlgorithmTests(unittest.TestCase):
    def test_poseview_stub_retains_complete_sidechains_and_bicyclic_rings(self):
        structure, rows, _ = _folded_peptide_fixture()
        cand = peptide_candidates(structure)[0]
        model = build_peptide_model(structure, rows, cand)
        tyr_frag = model["fragments"]["fold24/-/A/TYR 102"]
        hidden = set(poseview_stub_hidden_ids(tyr_frag, ["y102_OH"], ["hbond"]))
        kept = {str(a["id"]) for a in tyr_frag["atoms"]} - hidden
        # TYR OH H-bond retains complete phenol ring + OH + CB, hiding only non-contacting backbone.
        self.assertEqual(hidden, {"y102_N", "y102_CA", "y102_C", "y102_O"})
        self.assertTrue({"y102_CB", "y102_CG", "y102_CD1", "y102_CE1", "y102_CZ",
                         "y102_CE2", "y102_CD2", "y102_OH"} <= kept)

        phe_frag = model["fragments"]["fold24/-/A/PHE 88"]
        phe_ring = ["f88_CG", "f88_CD1", "f88_CE1", "f88_CZ", "f88_CE2", "f88_CD2"]
        phe_hidden = set(poseview_stub_hidden_ids(phe_frag, phe_ring, ["pi_stacking"]))
        phe_kept = {str(a["id"]) for a in phe_frag["atoms"]} - phe_hidden
        # Pi-stacking retains the full 6-membered aromatic ring + CB attachment.
        self.assertTrue(set(phe_ring) <= phe_kept)
        self.assertIn("f88_CB", phe_kept)
        self.assertIn("f88_N", phe_hidden)

        # Synthetic bicyclic TRP indole forming an H-bond on NE1 MUST retain BOTH fused rings!
        trp_atoms = [
            dict(id=f"w_{nm}", name=nm, elem=el, resn="TRP", resi="33", chain="A")
            for nm, el in (
                ("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C"),
                ("CG", "C"), ("CD1", "C"), ("NE1", "N"), ("CE2", "C"), ("CD2", "C"),
                ("CE3", "C"), ("CZ3", "C"), ("CH2", "C"), ("CZ2", "C"),
            )
        ]
        trp_frag = dict(
            resn="TRP", resi="33", chain="A", atoms=trp_atoms,
            bonds=[("w_N", "w_CA", 1), ("w_CA", "w_C", 1), ("w_C", "w_O", 2), ("w_CA", "w_CB", 1),
                   ("w_CB", "w_CG", 1), ("w_CG", "w_CD1", 2), ("w_CD1", "w_NE1", 1),
                   ("w_NE1", "w_CE2", 1), ("w_CE2", "w_CD2", 2), ("w_CD2", "w_CG", 1),
                   ("w_CD2", "w_CE3", 1), ("w_CE3", "w_CZ3", 2), ("w_CZ3", "w_CH2", 1),
                   ("w_CH2", "w_CZ2", 2), ("w_CZ2", "w_CE2", 1)],
            rings=[["w_CG", "w_CD1", "w_NE1", "w_CE2", "w_CD2"],
                   ["w_CD2", "w_CE2", "w_CZ2", "w_CH2", "w_CZ3", "w_CE3"]],
        )
        trp_hidden = set(poseview_stub_hidden_ids(trp_frag, ["w_NE1"], ["hbond"]))
        self.assertEqual(trp_hidden, {"w_N", "w_CA", "w_C", "w_O"})

    def test_small_molecule_editorial_poseview_layout_invariants(self):
        structure, rows, _ = _imatinib_like_fixture()
        cand = ligand_candidates(structure)[0]
        model = build_small_molecule_model(structure, rows, cand)
        before = deepcopy(model)

        plan = layout_small_molecule(model, width=1000, compact_receptors=True, show_index=False, style="editorial")
        classic = layout_small_molecule(model, width=1000, compact_receptors=False, show_index=False, style="classic")
        self.assertEqual(model, before)
        self.assertEqual(plan["diagram_style"], "editorial")
        self.assertEqual(len(plan["contacts"]), len(rows))
        self.assertEqual(plan["diagnostics"]["node_overlaps"], 0)
        self.assertEqual(plan["diagnostics"]["label_overlaps"], 0)
        self.assertEqual(plan["diagnostics"]["route_obstacles_after"], 0)
        self.assertEqual(plan["diagnostics"]["crossings_after"], 0)
        self.assertLess(plan["width"] * plan["height"], classic["width"] * classic["height"])

        # Hydrophobic-only receptors become compact typed pills (L1 functional); directional receptors become active stubs.
        by_key = {n["key"]: n for n in plan["fragments"]}
        for hkey in ("iep/-/A/VAL 256", "iep/-/A/ALA 269", "iep/-/A/ILE 360"):
            node = by_key[hkey]
            self.assertEqual(node["display_mode"], "pill")
            self.assertEqual(node["poseview_mode"], "pill")
            self.assertEqual(set(node["positions"]), {str(a["id"]) for a in node["fragment"]["atoms"]})
            self.assertEqual(set(node["hidden_atom_ids"]), {str(a["id"]) for a in node["fragment"]["atoms"]})
        for dkey in ("iep/-/A/ASP 381", "iep/-/A/GLU 286", "iep/-/A/THR 315"):
            node = by_key[dkey]
            self.assertEqual(node["poseview_mode"], "stub")
            vis_count = len(node["positions"]) - len(node["hidden_atom_ids"])
            self.assertGreaterEqual(vis_count, 3)
            self.assertLess(vis_count, len(node["positions"]))
            self.assertTrue(any(p.get("backbone_cut") for p in node["ports"]))

        hyd_contacts = [c for c in plan["contacts"] if c["row"]["type"] == "hydrophobic"]
        self.assertEqual(len(hyd_contacts), 3)
        for hc in hyd_contacts:
            self.assertTrue(hc.get("hydrophobic_connected"))
            self.assertEqual(len(hc.get("hydrophobic_arc", ())), 0)

        # Determinism & full-atom override when compact_receptors=False.
        self.assertEqual(plan, layout_small_molecule(
            model, width=1000, compact_receptors=True, show_index=False, style="editorial"))
        full_ed = layout_small_molecule(model, width=1000, compact_receptors=False, show_index=False, style="editorial")
        self.assertTrue(all(not n.get("hidden_atom_ids") for n in full_ed["fragments"]))

    def test_peptide_editorial_real_shape_ribbon_invariants_and_drag(self):
        for maker in (_folded_peptide_fixture, _shared_receptor_peptide_fixture):
            structure, rows, _ = maker()
            cand = peptide_candidates(structure)[0]
            model = build_peptide_model(structure, rows, cand)
            before = deepcopy(model)

            plan = layout_peptide(
                model, width=1000, compact_receptors=True,
                consolidate_receptors=True, show_index=False, style="editorial",
            )
            self.assertEqual(model, before)
            self.assertEqual(plan["diagram_style"], "editorial")
            self.assertEqual(plan["ribbon_style"], "strip_neutral")
            self.assertEqual(plan["layout_engine"], "interface_strip")
            self.assertTrue(plan.get("spine") and plan["spine"].get("segments"))
            self.assertTrue(plan.get("fold_inset") and len(plan["fold_inset"].get("bounds", ())) == 4)
            self.assertEqual(len(plan["contacts"]), len(rows))
            self.assertGreaterEqual(len(plan["trace"]), 2)
            self.assertEqual([t["text"] for t in plan["trace_labels"]], ["N", "C"])
            self.assertEqual(plan["diagnostics"]["node_overlaps"], 0, plan["diagnostics"])
            self.assertEqual(plan["diagnostics"]["label_overlaps"], 0, plan["diagnostics"])
            self.assertEqual(plan["diagnostics"]["route_obstacles_after"], 0, plan["diagnostics"])
            self.assertEqual(plan["diagnostics"].get("receptor_duplicates", 0), 0, plan["diagnostics"])
            self.assertEqual(plan["diagnostics"].get("spine_crossings", 0), 0, plan["diagnostics"])
            self.assertEqual(plan["diagnostics"].get("detached_arcs", 0), 0, plan["diagnostics"])
            metrics = route_metrics(plan["contacts"])
            self.assertEqual(plan["diagnostics"]["crossings_after"], metrics["crossings"])
            for hc in [c for c in plan["contacts"] if c["row"]["type"] == "hydrophobic"]:
                self.assertTrue(hc.get("hydrophobic_connected"))
                self.assertEqual(len(hc.get("hydrophobic_arc", ())), 0)

            # In L1 functional strip mode: peptide CA side chains anchor to the sequence spine,
            # directional receptors place outward adjacent titles, hydrophobic receptors render as pills,
            # and non-straddling peptide chemical side chains stay clear of spine wire segments.
            spine_edges = [
                (a, b)
                for seg in plan["spine"]["segments"]
                for a, b in zip(seg, seg[1:])
            ]
            for node in plan["fragments"]:
                title = node["title"]
                body, caption = node["bounds"], title["bounds"]
                center = title["layout_center"]
                other_bodies = [o["bounds"] for o in plan["fragments"] if o is not node]
                if node["role"] == "ligand":
                    self.assertEqual(node["poseview_mode"], "ribbon_ca")
                    self.assertIn("ribbon_stem", node)
                    ca_id = node.get("ribbon_ca_atom_id")
                    self.assertIsNotNone(ca_id)
                    ca_atom = next(a for a in node["fragment"]["atoms"] if str(a["id"]) == ca_id)
                    self.assertEqual(str(ca_atom["name"]).upper(), "CA")
                    self.assertEqual(node["ribbon_stem"][1], node["positions"][ca_id])
                    self.assertEqual(title["placement"], "inward")
                    self.assertTrue(title_is_inward(body, caption, center), node["key"])
                    if not node.get("straddle"):
                        padded = (body[0] - 4.0, body[1] - 4.0, body[2] + 8.0, body[3] + 8.0)
                        self.assertFalse(
                            any(_segment_box(a, b, padded) for a, b in spine_edges),
                            f"Peptide side chain overlaps spine: {node['key']}",
                        )
                elif node.get("display_mode") == "pill":
                    self.assertEqual(node["poseview_mode"], "pill")
                    self.assertEqual(title["placement"], "outward")
                    pbox = node.get("pill_rect") or body
                    self.assertFalse(any(
                        pbox[0] < ob[0] + ob[2] and pbox[0] + pbox[2] > ob[0]
                        and pbox[1] < ob[1] + ob[3] and pbox[1] + pbox[3] > ob[1]
                        for ob in other_bodies
                    ), node["key"])
                    continue
                else:
                    self.assertEqual(title["placement"], "outward")
                    self.assertTrue(title_is_outward(body, caption, center), node["key"])
                self.assertTrue(title_is_adjacent(body, caption, other_bodies), node["key"])

            # L0 overview mode also works cleanly with spine_chip + pill nodes and 0 duplicates.
            ov_plan = layout_peptide(
                model, width=1000, compact_receptors=True,
                consolidate_receptors=True, show_index=False, style="editorial",
                detail_level="overview",
            )
            self.assertEqual(ov_plan["resolved_detail_level"], "overview")
            self.assertEqual(ov_plan["diagnostics"]["node_overlaps"], 0)
            self.assertEqual(ov_plan["diagnostics"]["receptor_duplicates"], 0)
            self.assertTrue(all(n["display_mode"] in ("spine_chip", "pill") for n in ov_plan["fragments"]))

            # Determinism.
            self.assertEqual(plan, layout_peptide(
                model, width=1000, compact_receptors=True,
                consolidate_receptors=True, show_index=False, style="editorial",
            ))

            # Dragging both stub and hydrophobic-arc receptors updates geometry cleanly.
            editor = DiagramEditor(plan)
            for node in editor.plan["fragments"]:
                if node["role"] != "receptor":
                    continue
                occ = node["occurrence"]
                preview = FragmentDragPreview(editor.plan, occ)
                moved_geom = preview.geometry(12.0, -8.0)
                self.assertTrue(moved_geom["valid"])
                moved_plan = editor.move(occ, 12.0, -8.0)
                after = next(n for n in moved_plan["fragments"] if n["occurrence"] == occ)
                if node.get("poseview_mode") == "hydrophobic_arc":
                    self.assertNotEqual(after["arc_points"], node["arc_points"])
                editor.undo()

    def test_antibody_long_chain_auto_segments_and_supports_bipartite_track(self):
        # Build a 120-residue globular Ig-like chain with 2 distant epitope loops (30..32 and 95..96).
        atoms, bonds = [], []
        prev_c = None
        keys = {}
        for i in range(1, 121):
            strand = (i - 1) // 20
            pos_in = (i - 1) % 20
            d = 1 if strand % 2 == 0 else -1
            bx = d * (-10.0 + pos_in * 1.1)
            by = (strand - 3) * 2.4 + math.sin(pos_in * 0.5) * 1.4
            bz = (strand % 2) * 3.0
            resn = "GLU" if i in (30, 95) else ("VAL" if i in (32, 96) else "ALA")
            n_id = f"f{i}_N"; ca_id = f"f{i}_CA"; c_id = f"f{i}_C"; o_id = f"f{i}_O"; cb_id = f"f{i}_CB"
            for aid, nm, el, dx, dy, chg in (
                (n_id, "N", "N", -0.5, 0, 0), (ca_id, "CA", "C", 0, 0, 0),
                (c_id, "C", "C", 0.5, 0, 0), (o_id, "O", "O", 0.5, 0.9, 0),
                (cb_id, "CB", "C", 0, 1.3, 0),
            ):
                atoms.append(dict(id=aid, name=nm, elem=el, object="ab", segi="", chain="A",
                                  resn=resn, resi=str(i), coord=[bx + dx, by + dy, bz],
                                  occupancy=1.0, formal_charge=chg, is_protein=True, index=len(atoms) + 1))
            bonds.extend([(n_id, ca_id, 1), (ca_id, c_id, 1), (c_id, o_id, 2), (ca_id, cb_id, 1)])
            if resn == "GLU":
                oe_id = f"f{i}_OE1"
                atoms.append(dict(id=oe_id, name="OE1", elem="O", object="ab", segi="", chain="A",
                                  resn=resn, resi=str(i), coord=[bx, by + 2.5, bz],
                                  occupancy=1.0, formal_charge=-1, is_protein=True, index=len(atoms) + 1))
                bonds.append((cb_id, oe_id, 1))
            if prev_c:
                bonds.append((prev_c, n_id, 1))
            prev_c = c_id
            keys[i] = f"ab/-/A/{resn} {i}"

        for pref, resn, resi, x, y, extra_nm, extra_el, chg in (
            ("r1", "ARG", 52, 0.0, 12.0, "NH1", "N", 1),
            ("r2", "TRP", 93, 4.0, 12.0, "CG", "C", 0),
        ):
            for nm, el, dx, dy, c0 in (("N", "N", -0.8, 0, 0), ("CA", "C", 0, 0, 0), ("C", "C", 0.8, 0, 0),
                                       ("O", "O", 0.8, 0.9, 0), ("CB", "C", 0, -1.2, 0), (extra_nm, extra_el, 0, -2.4, chg)):
                atoms.append(dict(id=f"{pref}_{nm}", name=nm, elem=el, object="ab", segi="", chain="B",
                                  resn=resn, resi=str(resi), coord=[x + dx, y + dy, 0.0],
                                  occupancy=1.0, formal_charge=c0, is_protein=True, index=len(atoms) + 1))
            bonds.extend([(f"{pref}_N", f"{pref}_CA", 1), (f"{pref}_CA", f"{pref}_C", 1),
                          (f"{pref}_C", f"{pref}_O", 2), (f"{pref}_CA", f"{pref}_CB", 1),
                          (f"{pref}_CB", f"{pref}_{extra_nm}", 1)])

        rows = [
            dict(index=0, id=0, a_residue="ab/-/B/ARG 52", b_residue=keys[30], a_ids=["r1_NH1"], b_ids=["f30_OE1"],
                 type="salt_bridge", status="matched", distance=3.2, atom_pairs=[["r1_NH1", "f30_OE1", 3.2]]),
            dict(index=1, id=1, a_residue="ab/-/B/TRP 93", b_residue=keys[32], a_ids=["r2_CG"], b_ids=["f32_CB"],
                 type="hydrophobic", status="matched", distance=3.7, atom_pairs=[["r2_CG", "f32_CB", 3.7]]),
            dict(index=2, id=2, a_residue="ab/-/B/ARG 52", b_residue=keys[95], a_ids=["r1_NH1"], b_ids=["f95_OE1"],
                 type="hbond", status="matched", distance=2.9, atom_pairs=[["r1_NH1", "f95_OE1", 2.9]], donor_side="A"),
            dict(index=3, id=3, a_residue="ab/-/B/TRP 93", b_residue=keys[96], a_ids=["r2_CG"], b_ids=["f96_CB"],
                 type="hydrophobic", status="matched", distance=3.8, atom_pairs=[["r2_CG", "f96_CB", 3.8]]),
        ]
        structure = dict(
            atoms=atoms, bonds=bonds,
            ids_a=[a["id"] for a in atoms if a["chain"] == "B"],
            ids_b=[a["id"] for a in atoms if a["chain"] == "A"],
        )
        cand = next(c for c in peptide_candidates(structure) if c["chain"] == "A")
        model = build_peptide_model(structure, rows, cand)

        # Auto-editorial detects long 120-aa chain -> Segmented Interface Strip!
        auto_plan = layout_peptide(model, width=1000, compact_receptors=True,
                                   consolidate_receptors=True, show_index=False, style="editorial")
        self.assertEqual(auto_plan["editorial_variant"], "strip_segments")
        self.assertGreaterEqual(len(auto_plan["trace_gaps"]), 2)
        self.assertGreaterEqual(len(auto_plan["spine"]["gaps"]), 2)
        self.assertLess(len(auto_plan["trace"]), 30, "Must omit the ~100 non-contacting background residues")
        self.assertEqual(auto_plan["diagnostics"]["node_overlaps"], 0)
        self.assertEqual(auto_plan["diagnostics"]["label_overlaps"], 0)
        self.assertEqual(auto_plan["diagnostics"].get("receptor_duplicates", 0), 0)
        self.assertEqual(len(auto_plan["contacts"]), 4)

        # Explicit overview alias (editorial_bipartite) forces L0 overview Interface Strip!
        bi_plan = layout_peptide(model, width=1000, compact_receptors=True,
                                 consolidate_receptors=True, show_index=False, style="editorial_bipartite")
        self.assertIn(bi_plan["editorial_variant"], ("strip", "strip_segments"))
        self.assertEqual(bi_plan["resolved_detail_level"], "overview")
        self.assertTrue(all(n["display_mode"] in ("spine_chip", "pill") for n in bi_plan["fragments"]))
        self.assertTrue(bi_plan["trace_gaps"])
        self.assertEqual(bi_plan["diagnostics"]["node_overlaps"], 0)
        self.assertEqual(bi_plan["diagnostics"]["label_overlaps"], 0)
        self.assertEqual(len(bi_plan["contacts"]), 4)

    def test_dense_large_small_molecule_auto_expands_without_no_space_error(self):
        # Stress-test PoseView B+ with 18 dense contacts (10 polar + 8 hydrophobic clustered on same rings).
        structure, rows, _ = _imatinib_like_fixture()
        st = deepcopy(structure)
        extra_rows = deepcopy(rows)
        atoms, bonds = st["atoms"], st["bonds"]
        lig_atoms = [a["id"] for a in atoms if a["chain"] == "L"]
        for k in range(8):
            pref = f"hx{k}"
            resi = 500 + k
            resn = "VAL" if k % 2 == 0 else "LEU"
            for nm, el, dx, dy in (("N", "N", -0.8, 0), ("CA", "C", 0, 0), ("C", "C", 0.8, 0),
                                   ("O", "O", 0.8, 0.9), ("CB", "C", 0, 1.3)):
                aid = f"{pref}_{nm}"
                atoms.append(dict(id=aid, name=nm, elem=el, object="iep", segi="", chain="A",
                                  resn=resn, resi=str(resi), coord=[k * 2.0 + dx, 5.0 + dy, 0.0],
                                  occupancy=1.0, formal_charge=0, is_protein=True))
                st["ids_a"].append(aid)
            bonds.extend([(f"{pref}_N", f"{pref}_CA", 1), (f"{pref}_CA", f"{pref}_C", 1),
                          (f"{pref}_C", f"{pref}_O", 2), (f"{pref}_CA", f"{pref}_CB", 1)])
            idx = len(extra_rows)
            l_id = lig_atoms[(k * 3) % len(lig_atoms)]
            extra_rows.append(dict(
                index=idx, id=idx, a_residue=f"iep/-/A/{resn} {resi}", b_residue="iep/-/L/STI 1",
                a_ids=[f"{pref}_CB"], b_ids=[l_id], type="hydrophobic", status="matched",
                distance=3.8, atom_pairs=[[f"{pref}_CB", l_id, 3.8]], donor_side="",
            ))
        cand = ligand_candidates(st)[0]
        model = build_small_molecule_model(st, extra_rows, cand)
        plan = layout_small_molecule(model, width=1000, compact_receptors=True, show_index=False, style="editorial")
        self.assertEqual(len(plan["contacts"]), len(extra_rows))
        self.assertEqual(plan["diagnostics"]["node_overlaps"], 0)
        self.assertEqual(plan["diagnostics"]["label_overlaps"], 0)


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class EditorialDiagramQtTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def tearDown(self):
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def _make(self, result, bg="#ffffff"):
        w = LigandDiagram()
        w.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        w.resize(1040, 820)
        w.set_theme(PluginTheme(bg))
        w.show()
        w.set_rows(result, list(range(len(result["interactions"]))))
        for _ in range(4):
            self.app.processEvents()
        self.addCleanup(w.close)
        self.addCleanup(w.deleteLater)
        return w

    def test_ui_style_defaults_switching_export_and_i18n(self):
        _, _, sm_res = _imatinib_like_fixture()
        _, _, fold_res = _folded_peptide_fixture()
        mixed_res = _mixed_sm_fixture()

        # 1. Default style is editorial (PoseView for small molecule) + roundtrip with classic.
        w = self._make(sm_res)
        self.assertEqual(w._diagram_style, "editorial")
        self.assertTrue(w.style_editorial_action.isChecked())
        self.assertFalse(w.style_classic_action.isChecked())
        self.assertEqual(w._peptide_plan["diagram_style"], "editorial")

        saved = w.view_state()
        self.assertEqual(saved["diagram_style"], "editorial")
        w.set_diagram_style("classic")
        self.assertEqual(w._diagram_style, "classic")
        self.assertTrue(w.style_classic_action.isChecked())
        self.assertNotIn("diagram_style", w._peptide_plan)
        w.restore_view_state(saved)
        self.assertEqual(w._diagram_style, "editorial")
        self.assertTrue(w.style_editorial_action.isChecked())

        # 2. Mixed receptor (ARG 12 with salt_bridge + hydrophobic) connects hydrophobic dock cleanly.
        w.set_rows(mixed_res, list(range(len(mixed_res["interactions"]))))
        for _ in range(4):
            self.app.processEvents()
        hyd_contact = next(c for c in w._peptide_plan["contacts"] if c["row"]["type"] == "hydrophobic")
        self.assertTrue(hyd_contact.get("hydrophobic_connected"))
        self.assertEqual(len(hyd_contact.get("hydrophobic_arc", ())), 0)
        self.assertTrue(w.select_source(hyd_contact["index"]))
        self.assertEqual(len(w._peptide_plan["contacts"]), 1)
        w.show_peptide_overview()

        # 3. Folded peptide renders neutral _SpineItem + _FoldInsetItem + trimmed _StemItem
        #    + explicit Cα _AtomItem + _GapBridgeItem and switches modes cleanly.
        w.set_rows(fold_res, list(range(len(fold_res["interactions"]))))
        for _ in range(4):
            self.app.processEvents()
        self.assertTrue(any(isinstance(it, _SpineItem) for it in w.scene.items()))
        self.assertTrue(any(isinstance(it, _FoldInsetItem) for it in w.scene.items()))
        stems = [it for it in w.scene.items() if isinstance(it, _StemItem)]
        self.assertTrue(stems)
        self.assertTrue(all(st.trim_start > 0.0 and st.trim_end > 0.0 for st in stems))
        ca_atoms = [it for it in w.atom_items.values() if getattr(it, "ca_label", False)]
        self.assertTrue(ca_atoms)
        self.assertTrue(all(it.label == "Cα" for it in ca_atoms))
        # Typographic heteroatom formulas (OH/HO/NH/NH2) are active in editorial functional overview!
        formula_atoms = [it for it in w.atom_items.values() if getattr(it, "_tokens", None)]
        self.assertTrue(formula_atoms)
        self.assertTrue(any(it.label in ("OH", "HO", "NH", "HN", "NH2", "H2N") for it in formula_atoms))
        self.assertTrue(any(isinstance(it, _GapBridgeItem) for it in w.scene.items()))
        # Entering contact detail hides the ribbon Cα overlay so full residue chemistry renders normally.
        self.assertTrue(w.select_source(0))
        self.assertFalse(any(getattr(it, "ca_label", False) for it in w.atom_items.values()))
        self.assertFalse(any(getattr(it, "_tokens", None) for it in w.atom_items.values()))
        self.assertFalse(any(isinstance(it, _StemItem) for it in w.scene.items()))
        w.show_peptide_overview()

        # Switch across editorial_loops and editorial_bipartite (overview) modes cleanly.
        w.set_diagram_style("editorial_loops")
        self.assertEqual(w._peptide_plan["editorial_variant"], "strip_segments")
        self.assertTrue(any(isinstance(it, _GapBridgeItem) for it in w.scene.items()))
        w.set_diagram_style("editorial_bipartite")
        self.assertEqual(w._peptide_plan["resolved_detail_level"], "overview")
        self.assertTrue(any(isinstance(it, _PillNodeItem) for it in w.scene.items()))
        w.set_diagram_style("editorial")

        snap = capture_diagram(w)
        for bg in ("white", "transparent", "current"):
            renderer = DiagramRenderer(snap, ExportOptions(width=1200, background=bg))
            with TemporaryDirectory() as tmp:
                png = Path(tmp) / f"fold_{bg}.png"
                svg = Path(tmp) / f"fold_{bg}.svg"
                self.assertTrue(renderer.export(png))
                self.assertTrue(renderer.export(svg))
                self.assertFalse(QtGui.QImage(str(png)).isNull())
                root = ElementTree.fromstring(svg.read_text(encoding="utf-8"))
                svg_text = " ".join(root.itertext())
                self.assertIn("ASP", svg_text)
                self.assertIn("PHE", svg_text)
                self.assertIn("Cα", svg_text)
            renderer.owner.deleteLater()

        # 4. English i18n zero CJK leaks on all 4 style actions, tooltips, stem tooltips, and legend.
        i18n.set_language("en_US", persist=False)
        i18n.retranslate_widget_tree(w)
        w.set_rows(fold_res, list(range(len(fold_res["interactions"]))))
        for _ in range(4):
            self.app.processEvents()
        for act in (w.style_editorial_action, w.style_loops_action,
                    w.style_bipartite_action, w.style_classic_action):
            self.assertFalse(_ZH_RE.search(act.text()), f"CJK leaked: {act.text()!r}")
            self.assertFalse(_ZH_RE.search(act.toolTip()), f"CJK leaked: {act.toolTip()!r}")
        for st in [it for it in w.scene.items() if isinstance(it, _StemItem)]:
            self.assertFalse(_ZH_RE.search(st.toolTip()), f"CJK leaked in stem tooltip: {st.toolTip()!r}")
        self.assertFalse(_ZH_RE.search(w.legend.text()), f"CJK leaked in legend: {w.legend.text()!r}")
        i18n.set_language("zh_CN", persist=False)
        i18n.retranslate_widget_tree(w)
        self.assertEqual(w.style_editorial_action.text(), "界面条带（自动）")


if __name__ == "__main__":
    unittest.main()
