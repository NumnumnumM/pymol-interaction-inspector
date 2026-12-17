"""Comprehensive regression tests for v2.17.0 bug fixes, chemistry hardening, and engineering polish."""

from copy import deepcopy
import csv
import io
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import patch
from xml.etree import ElementTree as ET

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

from interaction_inspector import i18n, report
from interaction_inspector.analysis_report import render_report, report_page, safe_svg
from interaction_inspector.comparison_details import build_pair_details
from interaction_inspector.engine import analyze
from interaction_inspector.ensemble import aggregate_ensemble, topology_signature
from interaction_inspector.fingerprint import build_fingerprint
from interaction_inspector.residue_mapping import plan_mapping
from interaction_inspector.svg_xml import apply_svg_metadata
from tests.fixtures import atom
from tests.test_cross_comparison import record

try:
    from interaction_inspector.qt_compat import QtCore, QtWidgets
    from interaction_inspector.diagnostics import AtomFilterDialog
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.fingerprint_matrix import TypedFingerprintTable
    from interaction_inspector.theme import PluginTheme
    HAS_QT = True
except ImportError:
    QtCore = None
    QtWidgets = None
    HAS_QT = False

try:
    from pymol import cmd
    from interaction_inspector import bridge
    from interaction_inspector.batch_dialog import BatchScreeningDialog
    from interaction_inspector.stage_controls import (
        EnsembleHotspotController,
        PocketSurfaceController,
    )
    from interaction_inspector.targets import _private_objects, available_targets, target_options
    from interaction_inspector.ui import Inspector
    HAS_PYMOL = HAS_QT
except ImportError:
    cmd = None
    HAS_PYMOL = False


def _rows(result, kind):
    return [row for row in result["interactions"] if row["type"] == kind]


class PurePythonBoostFixesTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(i18n.set_language, i18n.DEFAULT_LANGUAGE, persist=False)
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    # --- Task 2: SVG XML normalization ---
    def test_apply_svg_metadata_escapes_special_xml_without_double_escaping(self):
        base = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100">\n'
            '<title>Qt SVG Document</title>\n'
            '<desc>old</desc>\n'
            '<rect width="10" height="10"/>\n'
            '</svg>\n'
        )
        title = 'Complex A & B <C> "1"\x00'
        desc = 'hydrogens & stereochemistry omitted </title><script>alert(1)</script>'
        out = apply_svg_metadata(base, title=title, description=desc)
        self.assertNotIn("&amp;amp;", out)
        self.assertNotIn("<script>", out)
        root = ET.fromstring(out)
        ns = "{http://www.w3.org/2000/svg}"
        self.assertEqual(root.find(ns + "title").text, 'Complex A & B <C> "1"')
        self.assertEqual(root.find(ns + "desc").text, desc)
        # Must pass offline HTML report SVG sanitizer as well.
        self.assertTrue(safe_svg(out))
        with self.assertRaises(ValueError):
            apply_svg_metadata("<not-svg/>", title="x")

        # Self-closing <title/> / <desc/> (e.g. Qt6 empty metadata) must be replaced without duplicates.
        self_closing = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 50 50">\n'
            '<!-- comment --><title/><desc />\n'
            '<rect width="10" height="10"/>\n'
            '</svg>\n'
        )
        out2 = apply_svg_metadata(self_closing, title="A & B", description="C < D")
        root2 = ET.fromstring(out2)
        self.assertEqual(len(root2.findall(ns + "title")), 1)
        self.assertEqual(len(root2.findall(ns + "desc")), 1)
        self.assertEqual(root2.find(ns + "title").text, "A & B")
        self.assertEqual(root2.find(ns + "desc").text, "C < D")

    # --- Task 3B: Ensemble statistics with pure single-atom metal target ---
    def test_ensemble_topology_signature_and_aggregation_support_single_metal_target(self):
        def make_frame(state, zn_x):
            atoms = [
                atom(1, "NE2", "N", (0.0, 0.0, 0.0), resn="HIS", resi="94", chain="A", obj="cpx"),
                atom(2, "CE1", "C", (-1.3, 0.4, 0.0), resn="HIS", resi="94", chain="A", obj="cpx"),
                atom(3, "ZN", "ZN", (zn_x, 0.0, 0.0), resn="ZN", resi="500", chain="Z", obj="cpx", formal_charge=2),
            ]
            bonds = [(atoms[0]["id"], atoms[1]["id"], 1)]
            ids_a = [atoms[0]["id"], atoms[1]["id"]]
            ids_b = [atoms[2]["id"]]
            res = analyze(atoms, bonds, ids_a, ids_b)
            res.update(
                state=state,
                status="complete",
                rules_version="1.1.0",
                chemical_structure=dict(atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=ids_b, nonzero_scopes=[]),
            )
            return res

        f1 = make_frame(1, 2.1)
        f2 = make_frame(2, 2.2)
        sig1 = topology_signature(f1["chemical_structure"], f1["parameters"])
        sig2 = topology_signature(f2["chemical_structure"], f2["parameters"])
        self.assertEqual(sig1, sig2)

        stats = aggregate_ensemble([f1, f2])
        self.assertEqual(stats["valid_frames"], 2)
        self.assertEqual(stats["invalid_frames"], 0)
        self.assertEqual(len(stats["rows"]), 1)
        self.assertEqual(stats["rows"][0]["type"], "metal_coordination")
        self.assertAlmostEqual(stats["rows"][0]["frequency"], 1.0)

        # Side with only water (no heavy atoms and no metals) must still fail topology check.
        water_only = dict(
            atoms=[
                atom(1, "NE2", "N", (0.0, 0.0, 0.0), resn="HIS", resi="94", chain="A", obj="cpx"),
                atom(2, "O", "O", (2.5, 0.0, 0.0), resn="HOH", resi="600", chain="W", obj="cpx"),
            ],
            bonds=[],
            ids_a=["cpx:1"],
            ids_b=["cpx:2"],
            nonzero_scopes=[],
        )
        with self.assertRaises(ValueError):
            topology_signature(water_only)

    # --- Task 3C: Fingerprint & pair details with receptor metal ions and cofactors ---
    def test_fingerprint_and_pair_details_support_receptor_metals_and_cofactors(self):
        def add_metal(rec, resi="301", resn="ZN", elem="ZN", chain=None, formal_charge=2):
            ch = chain if chain is not None else rec["chemical_structure"]["atoms"][0]["chain"]
            aid = rec["name"] + ":" + resn + resi
            m = dict(
                id=aid, object=rec["name"], segi="", chain=ch, resn=resn, resi=resi,
                name=elem, elem=elem, coord=[1.0, 1.0, 1.0], is_protein=False,
                occupancy=1.0, formal_charge=formal_charge,
            )
            rec["chemical_structure"]["atoms"].append(m)
            rec["chemical_structure"]["ids_a"].append(aid)
            return m

        def add_metal_contact(rec, metal_atom, distance=2.15):
            lig = rec["chemical_structure"]["ids_b"][0]
            rec["interactions"].append(dict(
                type="metal_coordination", status="matched",
                a_ids=[metal_atom["id"]], b_ids=[lig], distance=distance,
                a_residue=metal_atom["resn"] + " " + metal_atom["resi"],
                b_residue="LIG 1", atom_pairs=[[metal_atom["id"], lig, distance]],
            ))

        ref = record("ref", "A")
        zn_ref = add_metal(ref, "301", "ZN", "ZN", chain="A", formal_charge=2)
        add_metal_contact(ref, zn_ref, 2.10)

        # Target 1: renamed protein chain X with matching ZN 301 (+2) + extra MG 302
        tgt_ok = record("tgt_ok", "X", start=101)
        zn_ok = add_metal(tgt_ok, "301", "ZN", "ZN", chain="X", formal_charge=2)
        mg_extra = add_metal(tgt_ok, "302", "MG", "MG", chain="X", formal_charge=2)
        add_metal_contact(tgt_ok, zn_ok, 2.20)
        add_metal_contact(tgt_ok, mg_extra, 2.30)

        # Target 2: missing ZN 301
        tgt_missing = record("tgt_missing", "Y")

        # Target 3: ZN 301 with mismatched formal charge (0 vs +2)
        tgt_bad_q = record("tgt_bad_q", "Z")
        zn_bad_q = add_metal(tgt_bad_q, "301", "ZN", "ZN", chain="Z", formal_charge=0)
        add_metal_contact(tgt_bad_q, zn_bad_q, 2.18)

        matrix = build_fingerprint([ref, tgt_ok, tgt_missing, tgt_bad_q])
        zn_row = next(r for r in matrix["rows"] if r["reference_residue"][4] == "ZN")
        self.assertEqual(zn_row["cells"][0]["state"], "comparable")
        self.assertEqual(zn_row["cells"][1]["state"], "comparable")
        self.assertEqual(zn_row["cells"][1]["target_residue"], ["tgt_ok", "", "X", "301", "ZN"])
        self.assertEqual(zn_row["cells"][1]["features"][0]["type"], "metal_coordination")
        self.assertEqual(zn_row["cells"][2]["state"], "unavailable")
        self.assertEqual(zn_row["cells"][2]["mapping_status"], "missing_target")
        self.assertEqual(zn_row["cells"][3]["state"], "unavailable")
        self.assertEqual(zn_row["cells"][3]["mapping_status"], "chemistry")
        self.assertEqual(len(zn_row["cells"][3]["observed_features"]), 1)

        # Extra target-only MG 302 goes into unmapped_contacts
        unmapped = matrix["columns"][1]["unmapped_contacts"]
        self.assertEqual(len(unmapped), 1)
        self.assertEqual(unmapped[0]["target_residue"][4], "MG")

        # Pair details (ref vs tgt_ok) shows shared ZN metal_coordination and unmapped MG
        details = build_pair_details(matrix, 0, 1)
        shared_mc = [f for f in details["features"] if f["type"] == "metal_coordination" and f["change"] == "shared"]
        unmapped_mc = [f for f in details["features"] if f["type"] == "metal_coordination" and f["change"] == "unavailable"]
        self.assertEqual(len(shared_mc), 1)
        self.assertEqual(len(unmapped_mc), 1)

        # Non-water organic cofactor (HEM) with FE + C/N atoms
        hem_ref = record("hem_ref", "A")
        hem_tgt = record("hem_tgt", "A")
        for rec, fe_q in ((hem_ref, 2), (hem_tgt, 3)):
            fe = add_metal(rec, "401", "HEM", "FE", chain="A", formal_charge=fe_q)
            na_id = rec["name"] + ":HEM_NA"
            rec["chemical_structure"]["atoms"].append(dict(
                id=na_id, object=rec["name"], segi="", chain="A", resn="HEM", resi="401",
                name="NA", elem="N", coord=[2.5, 1.0, 1.0], is_protein=False, occupancy=1.0, formal_charge=0,
            ))
            rec["chemical_structure"]["ids_a"].append(na_id)
            rec["chemical_structure"]["bonds"].append([fe["id"], na_id, 1])
            add_metal_contact(rec, fe, 2.05)
        hem_matrix = build_fingerprint([hem_ref, hem_tgt])
        hem_row = next(r for r in hem_matrix["rows"] if r["reference_residue"][4] == "HEM")
        self.assertEqual(hem_row["cells"][1]["state"], "unavailable")
        self.assertEqual(hem_row["cells"][1]["mapping_status"], "chemistry")

        # Ambiguous standalone target non-protein sites -> status='ambiguous' (not missing_reference)
        amb_ref = record("amb_ref", "A")
        add_metal(amb_ref, "500", "ZN", "ZN", chain="Z", formal_charge=2)
        amb_tgt = record("amb_tgt", "A")
        for idx_obj in ("zn_copy1", "zn_copy2"):
            aid = idx_obj + ":ZN500"
            amb_tgt["chemical_structure"]["atoms"].append(dict(
                id=aid, object=idx_obj, segi="", chain="Z", resn="ZN", resi="500",
                name="ZN", elem="ZN", coord=[1.0, 1.0, 1.0], is_protein=False,
                occupancy=1.0, formal_charge=2,
            ))
            amb_tgt["chemical_structure"]["ids_a"].append(aid)
        amb_map = plan_mapping(amb_ref, amb_tgt)
        tgt_zn_missing = [m for m in amb_map["missing"] if m["target_residue"] and m["target_residue"][4] == "ZN"]
        self.assertEqual(len(tgt_zn_missing), 2)
        self.assertTrue(all(m["status"] == "ambiguous" for m in tgt_zn_missing))

        # Non-protein site on an unmapped target protein chain -> status='unmapped_chain'
        unm_ref = record("unm_ref", "A")
        unm_tgt = record("unm_tgt", "A")
        extra_chain = record("unm_tgt", "B", sequence=["GLY"] * 20)
        for a in extra_chain["chemical_structure"]["atoms"][:-1]:
            a["id"] = "extra:" + a["id"]
            unm_tgt["chemical_structure"]["atoms"].append(a)
            unm_tgt["chemical_structure"]["ids_a"].append(a["id"])
        add_metal(unm_tgt, "601", "MG", "MG", chain="B", formal_charge=2)
        unm_map = plan_mapping(unm_ref, unm_tgt)
        mg_missing = next(m for m in unm_map["missing"] if m["target_residue"] and m["target_residue"][4] == "MG")
        self.assertEqual(mg_missing["status"], "unmapped_chain")

        # Cofactor protonation changing Lewis-base N from 3 to 4 neighbors -> chemistry mismatch
        cof_ref = record("cof_ref", "A")
        cof_tgt = record("cof_tgt", "A")
        for rec, with_h in ((cof_ref, False), (cof_tgt, True)):
            st = rec["chemical_structure"]
            n_id = rec["name"] + ":CF_N"
            st["atoms"].append(dict(
                id=n_id, object=rec["name"], segi="", chain="A", resn="COF", resi="700",
                name="N1", elem="N", coord=[1.0, 1.0, 1.0], is_protein=False,
                occupancy=1.0, formal_charge=0, donor=True, acceptor=False,
            ))
            st["ids_a"].append(n_id)
            for k in range(3):
                c_id = f"{rec['name']}:CF_C{k}"
                st["atoms"].append(dict(
                    id=c_id, object=rec["name"], segi="", chain="A", resn="COF", resi="700",
                    name=f"C{k}", elem="C", coord=[2.0 + k, 1.0, 1.0], is_protein=False,
                    occupancy=1.0, formal_charge=0,
                ))
                st["ids_a"].append(c_id)
                st["bonds"].append([n_id, c_id, 1])
            if with_h:
                h_id = rec["name"] + ":CF_H"
                st["atoms"].append(dict(
                    id=h_id, object=rec["name"], segi="", chain="A", resn="COF", resi="700",
                    name="HN1", elem="H", coord=[0.5, 1.0, 1.0], is_protein=False,
                    occupancy=1.0, formal_charge=0,
                ))
                st["bonds"].append([n_id, h_id, 1])
        cof_map = plan_mapping(cof_ref, cof_tgt)
        cof_pair = next(p for p in cof_map["pairs"] if p["reference_residue"][4] == "COF")
        self.assertEqual(cof_pair["status"], "chemistry")

    # --- Task 4: Halogen bond & metal coordination valence + short-path + atom_filter + applicability ---
    def test_halogen_bond_excludes_cationic_quaternary_nitro_and_sulfone_acceptors(self):
        def run_xb(acceptor_atoms, acceptor_bonds, acceptor_ids):
            c = atom(1, "C1", "C", (-1.7, 0.0, 0.0), resn="LIG", resi="1", chain="B", obj="lig")
            cl = atom(2, "CL1", "CL", (0.0, 0.0, 0.0), resn="LIG", resi="1", chain="B", obj="lig")
            atoms = [c, cl] + acceptor_atoms
            bonds = [(c["id"], cl["id"], 1)] + acceptor_bonds
            return _rows(analyze(atoms, bonds, acceptor_ids, {c["id"], cl["id"]}), "halogen_bond")

        # 1. Formal positive charge N+ -> rejected
        n_pos = atom(3, "N1", "N", (3.2, 0.0, 0.0), resn="REC", resi="1", chain="A", obj="rec", formal_charge=1)
        self.assertEqual(run_xb([n_pos], [], {n_pos["id"]}), [])

        # 2. Protonated protein side-chain LYS NZ (even without formal_charge) -> rejected
        lys_nz = atom(3, "NZ", "N", (3.2, 0.0, 0.0), resn="LYS", resi="10", chain="A", obj="rec")
        lys_ce = atom(4, "CE", "C", (4.7, 0.0, 0.0), resn="LYS", resi="10", chain="A", obj="rec")
        self.assertEqual(run_xb([lys_nz, lys_ce], [(lys_nz["id"], lys_ce["id"], 1)], {lys_nz["id"], lys_ce["id"]}), [])

        # 3. Neutral deprotonated LYN NZ -> allowed
        lyn_nz = atom(3, "NZ", "N", (3.2, 0.0, 0.0), resn="LYN", resi="10", chain="A", obj="rec")
        lyn_ce = atom(4, "CE", "C", (4.7, 0.0, 0.0), resn="LYN", resi="10", chain="A", obj="rec")
        self.assertEqual(len(run_xb([lyn_nz, lyn_ce], [(lyn_nz["id"], lyn_ce["id"], 1)], {lyn_nz["id"], lyn_ce["id"]})), 1)

        # 4. ARG guanidinium NH1 -> rejected
        arg_nh1 = atom(3, "NH1", "N", (3.2, 0.0, 0.0), resn="ARG", resi="11", chain="A", obj="rec")
        arg_cz = atom(4, "CZ", "C", (4.5, 0.0, 0.0), resn="ARG", resi="11", chain="A", obj="rec")
        self.assertEqual(run_xb([arg_nh1, arg_cz], [(arg_nh1["id"], arg_cz["id"], 1)], {arg_nh1["id"], arg_cz["id"]}), [])

        # 5. HIP doubly protonated imidazole NE2 -> rejected
        hip_ne2 = atom(3, "NE2", "N", (3.2, 0.0, 0.0), resn="HIP", resi="12", chain="A", obj="rec")
        hip_ce1 = atom(4, "CE1", "C", (4.5, 0.5, 0.0), resn="HIP", resi="12", chain="A", obj="rec")
        self.assertEqual(run_xb([hip_ne2, hip_ce1], [(hip_ne2["id"], hip_ce1["id"], 1)], {hip_ne2["id"], hip_ce1["id"]}), [])

        # 6. Quaternary ammonium R4N (4 heavy neighbors, formal_charge=0) -> rejected
        qn = atom(3, "N1", "N", (3.2, 0.0, 0.0), resn="QAT", resi="1", chain="A", obj="rec")
        qcs = [atom(4 + k, f"C{k}", "C", (4.5, k * 0.5, 0.0), resn="QAT", resi="1", chain="A", obj="rec") for k in range(4)]
        qb = [(qn["id"], qc["id"], 1) for qc in qcs]
        self.assertEqual(run_xb([qn] + qcs, qb, {qn["id"]}), [])

        # 7. Nitro group N (R-N(=O)=O, formal_charge=0) -> rejected; nitrite NO2- N (2 oxygens only) -> allowed
        nn = atom(3, "N1", "N", (3.2, 0.0, 0.0), resn="NTR", resi="1", chain="A", obj="rec")
        nc = atom(4, "C1", "C", (4.6, 0.0, 0.0), resn="NTR", resi="1", chain="A", obj="rec")
        no1 = atom(5, "O1", "O", (3.8, 1.1, 0.0), resn="NTR", resi="1", chain="A", obj="rec")
        no2 = atom(6, "O2", "O", (3.8, -1.1, 0.0), resn="NTR", resi="1", chain="A", obj="rec")
        nb = [(nn["id"], nc["id"], 1), (nn["id"], no1["id"], 2), (nn["id"], no2["id"], 2)]
        self.assertEqual(run_xb([nn, nc, no1, no2], nb, {nn["id"]}), [])

        no2_n = atom(3, "N1", "N", (3.2, 0.0, 0.0), resn="NO2", resi="1", chain="A", obj="rec")
        no2_o1 = atom(4, "O1", "O", (3.9, 1.0, 0.0), resn="NO2", resi="1", chain="A", obj="rec")
        no2_o2 = atom(5, "O2", "O", (3.9, -1.0, 0.0), resn="NO2", resi="1", chain="A", obj="rec", formal_charge=-1)
        self.assertEqual(len(run_xb([no2_n, no2_o1, no2_o2], [(no2_n["id"], no2_o1["id"], 2), (no2_n["id"], no2_o2["id"], 1)], {no2_n["id"]})), 1)

        # 8. Sulfone S (-SO2-, 4 heavy neighbors) -> rejected; thioether S (2 C neighbors) -> allowed
        s_so2 = atom(3, "S1", "S", (3.2, 0.0, 0.0), resn="SLF", resi="1", chain="A", obj="rec")
        s_o1 = atom(4, "O1", "O", (4.0, 1.2, 0.0), resn="SLF", resi="1", chain="A", obj="rec")
        s_o2 = atom(5, "O2", "O", (4.0, -1.2, 0.0), resn="SLF", resi="1", chain="A", obj="rec")
        s_c1 = atom(6, "C1", "C", (4.8, 0.0, 0.5), resn="SLF", resi="1", chain="A", obj="rec")
        s_c2 = atom(7, "C2", "C", (4.8, 0.0, -0.5), resn="SLF", resi="1", chain="A", obj="rec")
        sb = [(s_so2["id"], x["id"], 2 if x["elem"] == "O" else 1) for x in (s_o1, s_o2, s_c1, s_c2)]
        self.assertEqual(run_xb([s_so2, s_o1, s_o2, s_c1, s_c2], sb, {s_so2["id"]}), [])

        s_met = atom(3, "SD", "S", (3.2, 0.0, 0.0), resn="MET", resi="1", chain="A", obj="rec")
        c_g = atom(4, "CG", "C", (4.6, 0.8, 0.0), resn="MET", resi="1", chain="A", obj="rec")
        c_e = atom(5, "CE", "C", (4.6, -0.8, 0.0), resn="MET", resi="1", chain="A", obj="rec")
        self.assertEqual(len(run_xb([s_met, c_g, c_e], [(s_met["id"], c_g["id"], 1), (s_met["id"], c_e["id"], 1)], {s_met["id"]})), 1)

        # 9. Aromatic pyridine N with PyMOL bond order 4 -> allowed!
        pyr_n = atom(3, "N1", "N", (3.2, 0.0, 0.0), resn="PYR", resi="1", chain="A", obj="rec")
        pyr_c1 = atom(4, "C1", "C", (4.3, 0.8, 0.0), resn="PYR", resi="1", chain="A", obj="rec")
        pyr_c2 = atom(5, "C2", "C", (4.3, -0.8, 0.0), resn="PYR", resi="1", chain="A", obj="rec")
        self.assertEqual(len(run_xb([pyr_n, pyr_c1, pyr_c2], [(pyr_n["id"], pyr_c1["id"], 4), (pyr_n["id"], pyr_c2["id"], 4)], {pyr_n["id"]})), 1)

    def test_metal_coordination_valence_short_path_atom_filter_and_applicability(self):
        # Sulfonamide O coordinates ZN, while adjacent high-valent S (-SO2-) and cationic LYS NZ must NOT
        zn = atom(1, "ZN", "ZN", (0.0, 0.0, 0.0), resn="ZN", resi="500", chain="A", obj="cpx", formal_charge=2)
        so2_o1 = atom(2, "O1", "O", (2.1, 0.0, 0.0), resn="SLF", resi="1", chain="B", obj="cpx")
        so2_s = atom(3, "S1", "S", (2.6, 0.5, 0.0), resn="SLF", resi="1", chain="B", obj="cpx")
        so2_o2 = atom(4, "O2", "O", (3.8, 1.0, 0.0), resn="SLF", resi="1", chain="B", obj="cpx")
        so2_c = atom(5, "C1", "C", (3.9, -0.4, 0.0), resn="SLF", resi="1", chain="B", obj="cpx")
        lys_nz = atom(6, "NZ", "N", (0.0, 2.2, 0.0), resn="LYS", resi="20", chain="B", obj="cpx")
        bonds = [
            (zn["id"], so2_o1["id"], 1),  # Direct 1-2 CONECT coordination bond across A/B -> MUST BE ALLOWED
            (so2_s["id"], so2_o1["id"], 2),
            (so2_s["id"], so2_o2["id"], 2),
            (so2_s["id"], so2_c["id"], 1),
        ]
        res = analyze([zn, so2_o1, so2_s, so2_o2, so2_c, lys_nz], bonds, {zn["id"]},
                      {so2_o1["id"], so2_s["id"], so2_o2["id"], so2_c["id"], lys_nz["id"]})
        mc = _rows(res, "metal_coordination")
        self.assertEqual(len(mc), 1)
        self.assertEqual(mc[0]["b_ids"], [so2_o1["id"]])

        # Atom filter: ZN must be in analyzable_metal, NOT excluded_element!
        self.assertEqual(res["atom_filter"]["A"]["analyzable_metal"], 1)
        self.assertEqual(res["atom_filter"]["A"]["excluded_element"], 0)
        self.assertEqual(res["atom_filter"]["A"]["analyzable_heavy"], 0)

        # Organometallic same-object 1-3 and 1-4 neighbors must be excluded, while 1-2 CONECT is allowed
        fe = atom(10, "FE", "FE", (0.0, 0.0, 0.0), resn="ORG", resi="1", chain="A", obj="cpx", formal_charge=2)
        c1 = atom(11, "C1", "C", (1.8, 0.0, 0.0), resn="ORG", resi="1", chain="B", obj="cpx")
        n13 = atom(12, "N13", "N", (2.2, 0.9, 0.0), resn="ORG", resi="1", chain="B", obj="cpx")  # 1-3 via C1
        c2 = atom(13, "C2", "C", (2.8, -0.8, 0.0), resn="ORG", resi="1", chain="B", obj="cpx")
        o14 = atom(14, "O14", "O", (2.3, -1.2, 0.0), resn="ORG", resi="1", chain="B", obj="cpx")  # 1-4 via C1-C2
        n12 = atom(15, "N12", "N", (-2.0, 0.0, 0.0), resn="ORG", resi="1", chain="B", obj="cpx")  # direct 1-2 CONECT
        org_bonds = [
            (fe["id"], c1["id"], 1),
            (c1["id"], n13["id"], 1),
            (c1["id"], c2["id"], 1),
            (c2["id"], o14["id"], 1),
            (fe["id"], n12["id"], 1),
        ]
        org_res = analyze([fe, c1, n13, c2, o14, n12], org_bonds, {fe["id"]},
                          {c1["id"], n13["id"], c2["id"], o14["id"], n12["id"]})
        org_mc = _rows(org_res, "metal_coordination")
        self.assertEqual([r["b_ids"][0] for r in org_mc], [n12["id"]])

        # Applicability: side A has ZN, side B has only water (0 heavy, 0 metal) -> metal_coordination unavailable!
        hoh = atom(20, "O", "O", (2.1, 0.0, 0.0), resn="HOH", resi="99", chain="W", obj="cpx")
        app_res = analyze([zn, hoh], [], {zn["id"]}, {hoh["id"]})
        self.assertEqual(app_res["applicability"]["metal_coordination"]["status"], "unavailable")

    # --- Task 5A: CSV export for halogen bond & metal coordination ---
    def test_csv_exports_include_halogen_angle_and_donor_side_for_halogen_and_metal(self):
        atoms = [
            atom(1, "C1", "C", (-1.7, 0.0, 0.0), resn="LIG", resi="1", chain="B", obj="cpx"),
            atom(2, "CL1", "CL", (0.0, 0.0, 0.0), resn="LIG", resi="1", chain="B", obj="cpx"),
            atom(3, "O", "O", (3.2, 0.0, 0.0), resn="ALA", resi="10", chain="A", obj="cpx"),
            atom(4, "ZN", "ZN", (10.0, 0.0, 0.0), resn="ZN", resi="500", chain="A", obj="cpx", formal_charge=2),
            atom(5, "N1", "N", (12.1, 0.0, 0.0), resn="LIG", resi="1", chain="B", obj="cpx"),
        ]
        bonds = [(atoms[0]["id"], atoms[1]["id"], 1)]
        res = analyze(atoms, bonds, {atoms[2]["id"], atoms[3]["id"]}, {atoms[0]["id"], atoms[1]["id"], atoms[4]["id"]})
        res.update(
            selection_a="chain A", selection_b="chain B", state=1, rules_version="1.1.0",
            atoms={a["id"]: a for a in atoms},
        )

        # Concise CSV with halogen_bond + metal_coordination (no hbond)
        buf = io.StringIO(newline="")
        report._write_csv(res, buf)
        rows = list(csv.DictReader(io.StringIO(buf.getvalue(), newline="")))
        self.assertEqual(len(rows), 2)
        self.assertIn("C_X_Y_deg", rows[0])
        self.assertIn("donor_side", rows[0])
        self.assertNotIn("D_H_A_deg", rows[0])
        xb = next(r for r in rows if r["type"] == "halogen_bond")
        mc = next(r for r in rows if r["type"] == "metal_coordination")
        self.assertEqual(xb["C_X_Y_deg"], "180.0")
        self.assertEqual(xb["donor_side"], "B")
        self.assertEqual(mc["C_X_Y_deg"], "")
        self.assertEqual(mc["donor_side"], "A")

        # Concise CSV with metal_coordination alone still includes donor_side
        mc_only = deepcopy(res)
        mc_only["interactions"] = [r for r in res["interactions"] if r["type"] == "metal_coordination"]
        buf2 = io.StringIO(newline="")
        report._write_csv(mc_only, buf2)
        rows2 = list(csv.DictReader(io.StringIO(buf2.getvalue(), newline="")))
        self.assertIn("donor_side", rows2[0])
        self.assertNotIn("C_X_Y_deg", rows2[0])
        self.assertEqual(rows2[0]["donor_side"], "A")

        # Detailed CSV always includes C_X_Y_deg and D_H_A_deg
        buf3 = io.StringIO(newline="")
        report._write_detailed_csv(res, buf3)
        rows3 = list(csv.DictReader(io.StringIO(buf3.getvalue(), newline="")))
        xb3 = next(r for r in rows3 if r["type"] == "halogen_bond")
        mc3 = next(r for r in rows3 if r["type"] == "metal_coordination")
        self.assertEqual(xb3["C_X_Y_deg"], "180.000")
        self.assertEqual(xb3["D_H_A_deg"], "")
        self.assertEqual(mc3["C_X_Y_deg"], "")

    # --- Task 9: Blank chain label and structured I18N JSON in offline HTML report ---
    def test_offline_html_report_blank_chain_and_structured_i18n_json(self):
        svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100"><text x="10" y="20">A</text></svg>'
        mock_res = {
            "interactions": [
                {"type": "hbond", "status": "matched", "a_residue": "c/-/-/ASP 9",
                 "b_residue": "c/-/B/LIG 1", "distance": 2.9, "angle": 165.0,
                 "donor_side": "A", "notes": "", "geometry": {}},
            ],
            "clashes": [], "parameters": {}, "warnings": [], "state": 1, "plugin_version": "2.17.0",
        }
        page_zh = report_page(mock_res, "体系", svg, [])
        self.assertEqual(page_zh["rows"][0]["a"], "ASP 9 · 空链")
        self.assertNotIn("空链链", page_zh["rows"][0]["a"])
        html_zh = render_report([page_zh])
        m_zh = re.search(r'<script id="report-i18n" type="application/json">(.*?)</script>', html_zh)
        self.assertIsNotNone(m_zh)
        self.assertEqual(json.loads(m_zh.group(1))["names"]["hbond"], "氢键")

        i18n.set_language("en_US", persist=False)
        page_en = report_page(mock_res, "System 1", svg, [])
        self.assertEqual(page_en["rows"][0]["a"], "ASP 9 · Blank Chain")
        html_en = render_report([page_en])
        self.assertIn('<html lang="en-US">', html_en)
        self.assertEqual(re.findall(r"[\u4e00-\u9fff]+", html_en), [])
        m_en = re.search(r'<script id="report-i18n" type="application/json">(.*?)</script>', html_en)
        self.assertIsNotNone(m_en)
        self.assertEqual(json.loads(m_en.group(1))["names"]["metal_coordination"], "Metal Coord.")
        self.assertEqual(json.loads(m_en.group(1))["angle_pi_plane"], "Ring plane angle")
        self.assertIn("row.kind==='water_bridge'?'∠A–Ow–B '", html_en)

        # Placeholder tokens inside user title must never be substituted by render_report.
        html_tok = render_report([page_en], title="System __REPORT_DATA__ & __REPORT_I18N__")
        self.assertIn("System __REPORT_DATA__ &amp; __REPORT_I18N__", html_tok)
        self.assertEqual(len(re.findall(r'<script id="report-data"', html_tok)), 1)

    def test_en_us_multi_sentence_interaction_notes_have_zero_cjk_leaks(self):
        i18n.set_language("en_US", persist=False)
        compound_notes = [
            "同一水氧连接两端；主距离为两目标重原子间距，主角度为 A–Ow–B。至少一段缺少供体氢坐标或供受体化学角色未定。",
            "同一水氧连接两端；主距离为两目标重原子间距，主角度为 A–Ow–B。存在多种可行供受方向；明细给出显式角度证据优先的一种。",
            "同一水氧连接两端；主距离为两目标重原子间距，主角度为 A–Ow–B。水氧所在对象占有率全零，已按自动模式使用其坐标。",
            "D–H···A 角使用结构中的氢 cpx:6。受体 HIS 的互变异构状态未定。",
            "供体无已连接的显式氢，无法验证 D–H···A 角。两种供受方向均可能。",
        ]
        for note in compound_notes:
            translated = i18n.tr(note)
            self.assertEqual(re.findall(r"[\u4e00-\u9fff]+", translated), [], f"CJK leak in {note!r} -> {translated!r}")


@unittest.skipIf(not HAS_QT, "Qt runtime required")
class PureQtBoostFixesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.addCleanup(i18n.set_language, i18n.DEFAULT_LANGUAGE, persist=False)
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def _cleanup_widget(self, w):
        try:
            w.close()
            w.deleteLater()
        except Exception:
            pass
        for _ in range(4):
            self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    # --- Task 4 & Task 7: AtomFilterDialog works in pure Qt without PyMOL ---
    def test_atom_filter_dialog_shows_metal_row_and_translates_cleanly(self):
        zn = atom(1, "ZN", "ZN", (0.0, 0.0, 0.0), resn="ZN", resi="500", chain="A", obj="cpx", formal_charge=2)
        ne2 = atom(2, "NE2", "N", (2.1, 0.0, 0.0), resn="HIS", resi="94", chain="B", obj="cpx")
        res = analyze([zn, ne2], [], {zn["id"]}, {ne2["id"]})
        res.update(state=1, selection_a="ZN", selection_b="HIS")

        dlg = AtomFilterDialog()
        self.addCleanup(self._cleanup_widget, dlg)
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        dlg.set_result(res)
        labels = [dlg.table.item(r, 0).text() for r in range(dlg.table.rowCount())]
        self.assertIn("可作金属配位中心的金属离子", labels)
        metal_row = labels.index("可作金属配位中心的金属离子")
        excl_row = labels.index("排除 · 不支持的元素")
        self.assertEqual(dlg.table.item(metal_row, 1).text(), "1")
        self.assertEqual(dlg.table.item(excl_row, 1).text(), "0")

        i18n.set_language("en_US", persist=False)
        i18n.retranslate_widget_tree(dlg)
        self.assertFalse(re.search(r"[\u4e00-\u9fff]", dlg.table.item(metal_row, 0).text()))
        self.assertFalse(re.search(r"[\u4e00-\u9fff]", dlg.note.text()))

    # --- Task 3C & Task 7: FingerprintDialog matrix/details with receptor metals in pure Qt ---
    def test_fingerprint_dialog_renders_receptor_metal_column_without_cjk_leaks(self):
        def add_metal(rec, resi="301", resn="ZN", elem="ZN", chain=None, formal_charge=2):
            ch = chain if chain is not None else rec["chemical_structure"]["atoms"][0]["chain"]
            aid = rec["name"] + ":" + resn + resi
            m = dict(id=aid, object=rec["name"], segi="", chain=ch, resn=resn, resi=resi,
                     name=elem, elem=elem, coord=[1.0, 1.0, 1.0], is_protein=False,
                     occupancy=1.0, formal_charge=formal_charge)
            rec["chemical_structure"]["atoms"].append(m)
            rec["chemical_structure"]["ids_a"].append(aid)
            return m

        def add_mc(rec, m, dist=2.1):
            lig = rec["chemical_structure"]["ids_b"][0]
            rec["interactions"].append(dict(
                type="metal_coordination", status="matched",
                a_ids=[m["id"]], b_ids=[lig], distance=dist,
                a_residue=f"{rec['name']}/-/{m['chain']}/{m['resn']} {m['resi']}",
                b_residue=f"{rec['name']}/-/B/LIG 1", atom_pairs=[[m["id"], lig, dist]],
            ))

        r1 = record("ref", "A")
        r2 = record("tgt", "X", start=101)
        add_mc(r1, add_metal(r1, "301", "ZN", "ZN", "A", 2), 2.1)
        add_mc(r2, add_metal(r2, "301", "ZN", "ZN", "X", 2), 2.2)

        dlg = FingerprintDialog(records=[r1, r2], theme=PluginTheme("#2b2e34"))
        self.addCleanup(self._cleanup_widget, dlg)
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        dlg.show()
        for _ in range(4):
            self.app.processEvents()
        tbl = dlg.findChildren(TypedFingerprintTable)[0]
        self.assertEqual(tbl.rowCount(), 2)
        self.assertIn("ZN 301", tbl.item(0, 0).text())
        self.assertIn("金属配位", tbl.item(0, 9).toolTip())

        i18n.set_language("en_US", persist=False)
        i18n.retranslate_widget_tree(dlg)
        dlg.set_view("details")
        for _ in range(4):
            self.app.processEvents()
        i18n.retranslate_widget_tree(dlg)
        self.assertFalse(re.search(r"[\u4e00-\u9fff]", tbl.item(0, 9).toolTip()))


@unittest.skipIf(not HAS_PYMOL, "Native PyMOL/Qt runtime required")
class PyMOLBoostFixesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        self.addCleanup(cmd.reinitialize)
        self.addCleanup(i18n.set_language, i18n.DEFAULT_LANGUAGE, persist=False)
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def _pump(self, n=6):
        for _ in range(n):
            self.app.processEvents()
            time.sleep(0.01)

    def _cleanup_widget(self, w):
        try:
            if hasattr(w, "cancel_and_release"):
                w.cancel_and_release()
            if hasattr(w, "ligand_diagram"):
                w.ligand_diagram.cancel_layout()
            w.close()
            w.deleteLater()
        except Exception:
            pass
        self._pump(4)
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    # --- Task 1: End-to-end BatchScreeningDialog -> Inspector -> FingerprintDialog ---
    def test_batch_screening_publishes_to_inspector_and_opens_fingerprint_and_reports_failures(self):
        cmd.fragment("ala", "batch_rec")
        cmd.alter("batch_rec", "chain='A'")
        cmd.pseudoatom("batch_lig1", name="O1", elem="O", resn="LG1", resi="1", chain="L", pos=[2.2, 0.0, 0.0])
        cmd.pseudoatom("batch_lig1", name="C1", elem="C", resn="LG1", resi="1", chain="L", pos=[3.5, 0.0, 0.0])
        cmd.bond("batch_lig1 and name O1", "batch_lig1 and name C1")
        cmd.pseudoatom("batch_lig2", name="N1", elem="N", resn="LG2", resi="2", chain="M", pos=[2.4, 0.3, 0.0])
        cmd.pseudoatom("batch_lig2", name="C1", elem="C", resn="LG2", resi="2", chain="M", pos=[3.7, 0.3, 0.0])
        cmd.bond("batch_lig2 and name N1", "batch_lig2 and name C1")

        insp = Inspector()
        self.addCleanup(self._cleanup_widget, insp)
        self.addCleanup(insp.clear_all_workspaces)
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen)

        dlg = insp.open_batch_screening()
        self.assertIsNotNone(dlg)
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self._pump()
        self.assertGreaterEqual(len(dlg.checked_entries()), 2)

        dlg.run_batch()
        t0 = time.monotonic()
        while (dlg._busy or len(insp._workspaces) < 2) and time.monotonic() - t0 < 10.0:
            self.app.processEvents()
            time.sleep(0.02)
        self._pump(8)

        self.assertEqual(len(insp._workspaces), 2)
        fp = insp._tool_dialogs.get("fingerprint")
        self.assertIsNotNone(fp)
        self.assertEqual(len(fp.records), 2)
        self.assertIsNotNone(fp.matrix)
        self.assertIn("2", insp._notice_message)

        # Partial failure must NOT be silently swallowed and must release its guard.
        prep_ok = bridge.prepare_analysis("batch_rec and chain A", "batch_lig1", state=1)
        comp_ok = bridge.compute_analysis(prep_ok)
        prep_stale = bridge.prepare_analysis("batch_rec and chain A", "batch_lig2", state=1)
        comp_stale = bridge.compute_analysis(prep_stale)
        cmd.translate([0.5, 0.0, 0.0], "batch_lig2")  # Invalidates prep_stale's source guard!
        insp._on_batch_screening_completed(dict(
            items=[(prep_ok, comp_ok, "OK_Lig"), (prep_stale, comp_stale, "Stale_Lig")],
            open_comparison=False,
        ))
        self.assertIn("失败", insp._notice_message)
        self.assertIn("Stale_Lig", insp._notice_message)
        # Stale guard must have been closed cleanly (no orphaned private selection).
        self.assertFalse(prep_stale.get("finalized"))

        # English mode batch failure notice with >3 failures and Chinese labels/errors must have 0 CJK leaks.
        i18n.set_language("en_US", persist=False)
        bad_items = []
        for k in range(4):
            p = bridge.prepare_analysis("batch_rec and chain A", "batch_lig2", state=1)
            c = bridge.compute_analysis(p)
            bad_items.append((p, c, f"金属 · cpx / A链 / ZN {500 + k}"))
        cmd.translate([0.5, 0.0, 0.0], "batch_lig2")
        insp._on_batch_screening_completed(dict(items=bad_items, open_comparison=False))
        self.assertEqual(re.findall(r"[\u4e00-\u9fff]+", i18n.tr(insp._notice_message)), [])

    # --- Task 3A: Single-atom metal ions in target discovery and BatchScreeningDialog ---
    def test_single_atom_metal_ions_appear_in_targets_and_batch_screening(self):
        cmd.fragment("ala", "metal_cpx")
        cmd.alter("metal_cpx", "chain='A'")
        cmd.pseudoatom("metal_cpx", name="ZN", elem="ZN", resn="ZN", resi="500", chain="A", pos=[2.1, 0.0, 0.0])
        cmd.pseudoatom("metal_cpx", name="MG", elem="MG", resn="MG", resi="501", chain="B", pos=[5.0, 0.0, 0.0])
        cmd.pseudoatom("metal_cpx", name="O", elem="O", resn="HOH", resi="600", chain="W", pos=[8.0, 0.0, 0.0])

        _receptors, ligands, _unresolved = available_targets(1)
        labels = [t.label for t in ligands]
        self.assertTrue(any("ZN 500" in lbl for lbl in labels))
        self.assertTrue(any("MG 501" in lbl for lbl in labels))
        self.assertFalse(any("HOH 600" in lbl for lbl in labels))

        opts = target_options(1, role="B")
        self.assertTrue(any("ZN 500" in o["label"] for o in opts))
        self.assertTrue(any("MG 501" in o["label"] for o in opts))

        dlg = BatchScreeningDialog()
        self.addCleanup(self._cleanup_widget, dlg)
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        batch_labels = [e["label"] for e in dlg._candidates]
        self.assertTrue(any("ZN 500" in lbl for lbl in batch_labels))
        self.assertTrue(any("MG 501" in lbl for lbl in batch_labels))

    # --- Task 5B: CLI inter_analyze forwards halogen and metal cutoffs ---
    def test_inter_analyze_forwards_halogen_and_metal_cutoffs(self):
        fake = dict(name="cli_res", interactions=[], state=1, warnings=[])
        with patch.object(bridge, "run_analysis", return_value=fake) as run:
            bridge.inter_analyze(
                "chain A", "chain B",
                halogen_distance=3.3, halogen_angle=155.0, metal_distance=2.4,
            )
            settings = run.call_args.kwargs["settings"]
            self.assertAlmostEqual(settings["halogen_distance"], 3.3)
            self.assertAlmostEqual(settings["halogen_angle"], 155.0)
            self.assertAlmostEqual(settings["metal_distance"], 2.4)

    # --- Task 6: Private object isolation, hotspot blank chain & multi-object, pocket altloc ---
    def test_private_objects_hide_stage_and_cgo_objects_without_filtering_user_prefix(self):
        cmd.fragment("ala", "rec_iso")
        cmd.alter("rec_iso", "chain='A'")
        cmd.pseudoatom("lig_iso", name="O1", elem="O", resn="LIG", resi="1", chain="L", pos=[2.8, 0.0, 0.0])
        cmd.pseudoatom("lig_iso", name="C1", elem="C", resn="LIG", resi="1", chain="L", pos=[4.0, 0.0, 0.0])
        cmd.bond("lig_iso and name O1", "lig_iso and name C1")
        # User object with _ia_ prefix must NEVER be hidden by prefix matching
        cmd.fragment("gly", "_ia_pocket_user_obj")

        result = bridge.run_analysis("rec_iso", "lig_iso", state=1)
        self.addCleanup(bridge.clear_result, result)
        pocket = PocketSurfaceController()
        self.addCleanup(pocket.disable)
        pocket_name, _ = pocket.enable(result)
        bridge.focus_clash(result, {"a_point": [0, 0, 0], "b_point": [1, 0, 0]}, lock_camera=True)
        bridge.focus_covalent_bond(result, {"a_point": [0, 0, 0], "b_point": [1, 0, 0]}, lock_camera=True)
        hotspot = EnsembleHotspotController()
        self.addCleanup(hotspot.clear)
        hs_name, _ = hotspot.map_hotspots(
            [{"a_residue": ("rec_iso", "", "A", "1", "ALA"), "frequency": 0.8}],
            "rec_iso", state=1, zoom=False,
        )
        from interaction_inspector import interface_area_dialog as iad
        iad._SURFACE_LEASES["_ia_fake_surface"] = ("_ia_fake_lease", 1)
        self.addCleanup(iad._SURFACE_LEASES.pop, "_ia_fake_surface", None)

        priv = _private_objects()
        self.assertIn(pocket_name, priv)
        self.assertIn(hs_name, priv)
        self.assertIn("_ia_fake_surface", priv)
        self.assertIn(bridge._CLASH_CGO[result["name"]], priv)
        self.assertIn(bridge._COVALENT_CGO[result["name"]], priv)
        self.assertNotIn("_ia_pocket_user_obj", priv)
        opts = target_options(1, advanced=True)
        models = {o["target"].model for o in opts if o.get("target")}
        self.assertNotIn(pocket_name, models)
        self.assertNotIn(hs_name, models)
        self.assertIn("_ia_pocket_user_obj", models)

    def test_hotspot_blank_chain_and_multi_object_receptors_do_not_overwrite_bfactors(self):
        # Single object with BOTH blank chain and chain A sharing resi 10
        cmd.pseudoatom("rec_mix", name="CA", elem="C", resn="ALA", resi="10", chain="", segi="", pos=[0, 0, 0])
        cmd.pseudoatom("rec_mix", name="CA", elem="C", resn="ALA", resi="10", chain="A", segi="", pos=[4, 0, 0])
        ctrl = EnsembleHotspotController()
        self.addCleanup(ctrl.clear)
        rows = [
            {"a_residue": ("rec_mix", "", "A", "10", "ALA"), "frequency": 0.90},
            {"a_residue": ("rec_mix", "", "", "10", "ALA"), "frequency": 0.20},
        ]
        copy_name, _ = ctrl.map_hotspots(rows, "rec_mix", state=1, zoom=False)
        b_a, b_blank = [], []
        cmd.iterate(f'model "{copy_name}" and chain "A" and resi "10"', "b_a.append(b)", space={"b_a": b_a})
        cmd.iterate(f'model "{copy_name}" and chain "" and resi "10"', "b_blank.append(b)", space={"b_blank": b_blank})
        self.assertAlmostEqual(b_a[0], 90.0, places=1)
        self.assertAlmostEqual(b_blank[0], 20.0, places=1)
        ctrl.clear()

        # Two separate receptor objects sharing chain A resi 10
        cmd.pseudoatom("rec1", name="CA", elem="C", resn="ALA", resi="10", chain="A", segi="", pos=[0, 0, 0])
        cmd.pseudoatom("rec2", name="CA", elem="C", resn="ALA", resi="10", chain="A", segi="", pos=[5, 0, 0])
        rows2 = [
            {"a_residue": ("rec1", "", "A", "10", "ALA"), "frequency": 0.90},
            {"a_residue": ("rec2", "", "A", "10", "ALA"), "frequency": 0.30},
        ]
        ctrl.map_hotspots(rows2, "rec1 or rec2", state=1, zoom=False)
        self.assertEqual(len(ctrl._objects), 2)
        b_vals = []
        for obj_copy in ctrl._objects:
            vals = []
            cmd.iterate(f'model "{obj_copy}" and chain "A" and resi "10"', "vals.append(b)", space={"vals": vals})
            b_vals.append(round(vals[0], 1))
        self.assertEqual(sorted(b_vals), [30.0, 90.0])
        ctrl.clear()

        # Detached ligand copy only duplicates shared objects, not separate ligand objects, and handles state=1
        cmd.pseudoatom("shared_cpx", name="CA", elem="C", resn="ALA", resi="10", chain="A", pos=[0, 0, 0])
        cmd.pseudoatom("shared_cpx", name="O1", elem="O", resn="LG1", resi="1", chain="L", pos=[2.8, 0, 0])
        cmd.pseudoatom("sep_lig", name="O2", elem="O", resn="LG2", resi="2", chain="M", pos=[3.5, 0, 0])
        ctrl.map_hotspots(
            [{"a_residue": ("shared_cpx", "", "A", "10", "ALA"), "frequency": 0.75}],
            "shared_cpx and chain A", selection_b="(shared_cpx and chain L) or sep_lig",
            state=2, zoom=False,
        )
        lig_copies = [o for o in ctrl._objects if "_lig_" in o]
        self.assertEqual(len(lig_copies), 1)
        self.assertEqual(cmd.count_atoms(f'model "{lig_copies[0]}"'), 1)
        ctrl.clear()

    def test_pocket_surface_filters_altloc_to_single_conformer_and_preserves_alt(self):
        pdb = (
            "ATOM      1  CA  SER A  10       0.000   0.000   0.000  1.00 10.00           C\n"
            "ATOM      2  OG ASER A  10       1.500   0.000   0.000  0.70 10.00           O\n"
            "ATOM      3  OG BSER A  10       1.500   1.200   0.000  0.30 10.00           O\n"
            "HETATM    4  O1  LIG B   1       4.200   0.000   0.000  1.00 10.00           O\n"
            "HETATM    5  C1  LIG B   1       5.500   0.000   0.000  1.00 10.00           C\n"
            "CONECT    4    5\n"
            "END\n"
        )
        cmd.read_pdbstr(pdb, "alt_cpx")
        result = bridge.run_analysis("alt_cpx and chain A", "alt_cpx and chain B", state=1)
        self.addCleanup(bridge.clear_result, result)
        pocket = PocketSurfaceController()
        self.addCleanup(pocket.disable)
        pocket_name, _ = pocket.enable(result)
        model = cmd.get_model(pocket_name)
        og_atoms = [a for a in model.atom if a.name == "OG"]
        self.assertEqual(len(og_atoms), 1)
        self.assertEqual(og_atoms[0].alt, "A")

    # --- Task 2: Real Qt SVG exports in English mode with special XML chars ---
    def test_native_svg_exports_in_english_with_xml_special_chars_are_valid_and_cjk_free(self):
        from interaction_inspector.ensemble_chart_data import build_chart_data
        from interaction_inspector.ensemble_charts import EnsembleReportCanvas
        from interaction_inspector.interaction_map import InteractionMap
        from interaction_inspector.theme import PluginTheme
        from tests.test_ensemble_redesign import _sample_statistics

        i18n.set_language("en_US", persist=False)
        cmd.fragment("ala", "xml_rec")
        cmd.alter("xml_rec", "chain='A'")
        cmd.pseudoatom("xml_lig", name="O1", elem="O", resn="LIG", resi="1", chain="L", pos=[2.6, 0.0, 0.0])
        cmd.pseudoatom("xml_lig", name="C1", elem="C", resn="LIG", resi="1", chain="L", pos=[3.9, 0.0, 0.0])
        cmd.bond("xml_lig and name O1", "xml_lig and name C1")
        res = bridge.run_analysis("xml_rec", "xml_lig", state=1)
        self.addCleanup(bridge.clear_result, res)

        imap = InteractionMap()
        self.addCleanup(self._cleanup_widget, imap)
        imap.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        imap.set_theme(PluginTheme("#2b2e34"))
        imap.set_rows(res, list(range(len(res["interactions"]))))

        canvas = EnsembleReportCanvas()
        self.addCleanup(self._cleanup_widget, canvas)
        canvas.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        canvas.set_theme(PluginTheme("#2b2e34"))
        model = build_chart_data(_sample_statistics())
        model["title"] = "A & B <Trajectory> Contacts"
        canvas.set_data(model)

        with TemporaryDirectory() as td:
            map_svg = Path(td) / "map_en.svg"
            self.assertTrue(imap.export_image(map_svg))
            map_txt = map_svg.read_text(encoding="utf-8")
            ET.fromstring(map_txt)
            self.assertEqual(re.findall(r"[\u4e00-\u9fff]+", map_txt), [])

            chart_svg = Path(td) / "chart_en.svg"
            canvas.export(chart_svg)
            chart_txt = chart_svg.read_text(encoding="utf-8")
            root = ET.fromstring(chart_txt)
            ns = "{http://www.w3.org/2000/svg}"
            self.assertEqual(root.find(ns + "title").text, "A & B <Trajectory> Contacts")
            self.assertEqual(re.findall(r"[\u4e00-\u9fff]+", chart_txt), [])


if __name__ == "__main__":
    unittest.main()
