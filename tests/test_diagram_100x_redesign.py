"""Permanent regression suite for the 100x 2D interaction diagram redesign.

Covers:
1. 12-chemistry ``ligand_layout`` invariants (bridged cages, macrocycles, PO4/SO2/sp, PROTAC-100).
2. Real-scale workload invariants (SM-10, E859 macro-ligand 24c, 10116 peptide 32c, FAB 220aa 16c,
   and cyclic disulfide octapeptide) with zero duplicates, zero spine crossings, zero detached arcs,
   zero overlaps, >=90% inline labels, 100% contact preservation, and deterministic SHA-256 hashes.
3. Qt scene integration (when PyMOL/Qt is available): hover focus dim+restore, layer filter pills,
   L0/L1/L2 detail-level switching, PNG/SVG export, and zero CJK leaks in ``en_US``.
"""
from collections import Counter
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import time
import unittest
from xml.etree import ElementTree

from interaction_inspector import i18n
from interaction_inspector.diagram_regions import annotate_region_model
from interaction_inspector.diagram_routes import pair_metrics, route_metrics
from interaction_inspector.ligand_layout import layout_molecule, ligand_candidates
from interaction_inspector.peptide_layout import layout_peptide
from interaction_inspector.peptide_model import build_peptide_model, peptide_candidates
from interaction_inspector.small_molecule import build_small_molecule_model, layout_small_molecule
from tests.test_diagram_compact_layout import _imatinib_like_fixture

try:
    from interaction_inspector.diagram_export import DiagramRenderer, ExportOptions, capture_diagram
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.peptide_drawing import _PillNodeItem
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtCore = QtGui = QtWidgets = None

_ZH_RE = re.compile(r"[\u4e00-\u9fff]")


# ---------------------------------------------------------------------------
# Gate 1: 12-chemistry ligand_layout fixtures
# ---------------------------------------------------------------------------
def _mk_atoms(n, prefix="a"):
    return [
        dict(
            id=f"{prefix}{i}", name=f"C{i}", elem="C", object="g1", segi="", chain="L",
            resn="LIG", resi="1", coord=[0.0, 0.0, 0.0], formal_charge=0,
        )
        for i in range(n)
    ]


def _gate1_chemistries():
    cases = []

    a = _mk_atoms(6)
    b = [(f"a{i}", f"a{(i + 1) % 6}", 1.5) for i in range(6)]
    cases.append(("benzene_6", a, b, {}))

    a = _mk_atoms(10)
    b = [(f"a{i}", f"a{(i + 1) % 6}", 1.5) for i in range(6)] + [
        ("a0", "a6", 1.5), ("a6", "a7", 1.5), ("a7", "a8", 1.5), ("a8", "a9", 1.5), ("a9", "a1", 1.5),
    ]
    cases.append(("naphthalene_10", a, b, {}))

    a = _mk_atoms(9)
    a[7]["elem"] = "N"
    b = [(f"a{i}", f"a{(i + 1) % 6}", 1.5) for i in range(6)] + [
        ("a0", "a6", 1.5), ("a6", "a7", 1.0), ("a7", "a8", 1.5), ("a8", "a1", 1.0),
    ]
    cases.append(("indole_9", a, b, {}))

    a = _mk_atoms(17)
    b = [(f"a{i}", f"a{(i + 1) % 6}", 1.5) for i in range(6)] + [
        ("a0", "a6", 1), ("a6", "a7", 1), ("a7", "a8", 1), ("a8", "a9", 1), ("a9", "a0", 1),
        ("a3", "a10", 1), ("a10", "a11", 1),
    ] + [(f"a{11 + i}", f"a{11 + (i + 1) % 5}", 1) for i in range(5)]
    cases.append(("spiro_chain_17", a, b, {}))

    a = _mk_atoms(7)
    b = [
        ("a0", "a1", 1), ("a1", "a2", 1), ("a2", "a3", 1), ("a3", "a4", 1),
        ("a4", "a5", 1), ("a5", "a0", 1), ("a0", "a6", 1), ("a3", "a6", 1),
    ]
    cases.append(("norbornane_7", a, b, {"bridged": True}))

    a = _mk_atoms(8)
    b = [
        ("a0", "a1", 1), ("a1", "a2", 1), ("a2", "a3", 1), ("a3", "a4", 1),
        ("a4", "a5", 1), ("a5", "a0", 1), ("a0", "a6", 1), ("a6", "a7", 1), ("a7", "a3", 1),
    ]
    cases.append(("bicyclo222_8", a, b, {"bridged": True}))

    a = _mk_atoms(10)
    b = [
        ("a0", "a1", 1), ("a1", "a2", 1), ("a2", "a3", 1), ("a3", "a4", 1),
        ("a4", "a5", 1), ("a5", "a0", 1), ("a0", "a6", 1), ("a6", "a9", 1),
        ("a2", "a7", 1), ("a7", "a9", 1), ("a4", "a8", 1), ("a8", "a9", 1),
    ]
    cases.append(("adamantane_10", a, b, {"bridged": True}))

    a = _mk_atoms(8)
    b = [
        ("a0", "a1", 1), ("a1", "a2", 1), ("a2", "a3", 1), ("a3", "a0", 1),
        ("a4", "a5", 1), ("a5", "a6", 1), ("a6", "a7", 1), ("a7", "a4", 1),
        ("a0", "a4", 1), ("a1", "a5", 1), ("a2", "a6", 1), ("a3", "a7", 1),
    ]
    cases.append(("cubane_8", a, b, {"cage": True}))

    a = _mk_atoms(17)
    a[14]["elem"] = "O"
    a[16]["elem"] = "N"
    b = [
        ("a0", "a1", 1.5), ("a1", "a2", 1.5), ("a2", "a3", 1.5), ("a3", "a4", 1.5),
        ("a4", "a5", 1.5), ("a5", "a0", 1.5), ("a5", "a6", 1), ("a6", "a7", 1),
        ("a7", "a8", 1), ("a8", "a9", 1), ("a9", "a4", 1), ("a9", "a10", 1),
        ("a10", "a11", 1), ("a11", "a12", 1), ("a12", "a13", 1), ("a13", "a8", 1),
        ("a3", "a14", 1), ("a14", "a6", 1), ("a9", "a15", 1), ("a15", "a16", 1), ("a16", "a12", 1),
    ]
    cases.append(("morphine_17", a, b, {"bridged": True}))

    a = _mk_atoms(36)
    b = [(f"a{i}", f"a{(i + 1) % 24}", 1) for i in range(24)] + [
        ("a4", "a24", 1), ("a24", "a25", 1), ("a25", "a26", 1), ("a26", "a27", 1),
        ("a27", "a28", 1), ("a28", "a29", 1), ("a29", "a12", 1),
        ("a18", "a30", 1), ("a30", "a31", 1), ("a31", "a32", 1), ("a32", "a33", 1),
        ("a33", "a34", 1), ("a34", "a35", 1), ("a35", "a6", 1),
    ]
    cases.append(("macrocycle_36", a, b, {"bridged": True}))

    a = _mk_atoms(14)
    a[0]["elem"] = "P"
    for idx in (1, 2, 3, 4):
        a[idx]["elem"] = "O"
    a[5]["elem"] = "S"
    a[6]["elem"] = "O"
    a[7]["elem"] = "O"
    a[12]["elem"] = "N"
    b = [
        ("a0", "a1", 2), ("a0", "a2", 1), ("a0", "a3", 1), ("a0", "a4", 1),
        ("a4", "a5", 1), ("a5", "a6", 2), ("a5", "a7", 2), ("a5", "a8", 1),
        ("a8", "a9", 1), ("a9", "a10", 1), ("a9", "a11", 1), ("a9", "a13", 1),
        ("a11", "a12", 3),
    ]
    cases.append(("po4_so2_nitrile_14", a, b, {"deg4_center": "a0", "sp_center": "a11"}))

    a = _mk_atoms(100)
    b = []
    for k in range(6):
        off = k * 16
        b.extend([(f"a{off + i}", f"a{off + (i + 1) % 6}", 1.5) for i in range(6)])
        for j in range(6, 16):
            prev = off if j == 6 else off + j - 1
            b.append((f"a{prev}", f"a{off + j}", 1))
        if k < 5:
            b.append((f"a{off + 15}", f"a{(k + 1) * 16 + 3}", 1))
    b.extend([("a95", "a96", 1), ("a96", "a97", 1), ("a97", "a98", 1), ("a98", "a99", 1)])
    cases.append(("protac_100", a, b, {}))

    return cases


# ---------------------------------------------------------------------------
# Gate 2 & 3: Realistic stress-case fixtures
# ---------------------------------------------------------------------------
def _dense_macro_ligand_fixture():
    """E859-0797-scale 6-ring macromolecule with 24 dense contacts."""
    atoms, bonds = [], []

    def add_atom(aid, name, elem, resn, resi, chain, xyz, charge=0, prot=False):
        atoms.append(dict(
            id=aid, name=name, elem=elem, object="mac", segi="", chain=chain,
            resn=resn, resi=str(resi), coord=list(xyz), occupancy=1.0,
            formal_charge=charge, is_protein=prot, index=len(atoms) + 1,
        ))
        return aid

    def add_ring6(prefix, cx, cy, hetero=None):
        hetero = hetero or {}
        ids = []
        for i in range(6):
            th = math.radians(60.0 * i)
            elem = hetero.get(i, "C")
            ids.append(add_atom(
                f"{prefix}_{i}", f"{elem}{prefix}{i}", elem, "E85", 1, "L",
                [cx + 1.4 * math.cos(th), cy + 1.4 * math.sin(th), 0.0],
            ))
        for i in range(6):
            bonds.append((ids[i], ids[(i + 1) % 6], 2 if i % 2 == 0 else 1))
        return ids

    r1 = add_ring6("r1", -12.0, 0.0, {2: "N"})
    r2 = add_ring6("r2", -7.5, 0.2, {1: "N", 5: "N"})
    n1 = add_atom("n1", "N1", "N", "E85", 1, "L", [-5.0, 0.4, 0.0])
    r3 = add_ring6("r3", -2.2, 0.0)
    c_am = add_atom("cam", "C20", "C", "E85", 1, "L", [0.4, 0.1, 0.0])
    o_am = add_atom("oam", "O20", "O", "E85", 1, "L", [0.4, 1.4, 0.0])
    n_am = add_atom("nam", "N21", "N", "E85", 1, "L", [1.7, 0.0, 0.0])
    r4 = add_ring6("r4", 4.5, 0.0, {1: "N", 4: "O"})
    r5 = add_ring6("r5", 9.0, 0.2)
    r6 = add_ring6("r6", 13.5, -0.3, {0: "N", 3: "N"})
    for a in atoms:
        if a["id"] == r6[0]:
            a["formal_charge"] = 1
    bonds.extend([
        (r1[0], r2[3], 1), (r2[0], n1, 1), (n1, r3[3], 1),
        (r3[0], c_am, 1), (c_am, o_am, 2), (c_am, n_am, 1),
        (n_am, r4[3], 1), (r4[0], r5[3], 1), (r5[0], r6[3], 1),
    ])

    def add_rec(prefix, resn, resi, x, y, extra):
        add_atom(f"{prefix}_N", "N", "N", resn, resi, "A", [x - 0.9, y, 0.0], prot=True)
        add_atom(f"{prefix}_CA", "CA", "C", resn, resi, "A", [x, y, 0.0], prot=True)
        add_atom(f"{prefix}_C", "C", "C", resn, resi, "A", [x + 0.9, y, 0.0], prot=True)
        add_atom(f"{prefix}_O", "O", "O", resn, resi, "A", [x + 0.9, y + 0.9, 0.0], prot=True)
        bonds.extend([
            (f"{prefix}_N", f"{prefix}_CA", 1), (f"{prefix}_CA", f"{prefix}_C", 1),
            (f"{prefix}_C", f"{prefix}_O", 2),
        ])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"{prefix}_{name}", name, elem, resn, resi, "A", [x + dx, y + dy, 0.0], charge=chg, prot=True)
            bonds.append((f"{prefix}_{parent}", f"{prefix}_{name}", order))
        return f"mac/-/A/{resn} {resi}"

    lig_key = "mac/-/L/E85 1"
    rows = []

    def add_c(rec_key, aid, bid, kind, dist, donor=""):
        idx = len(rows)
        rows.append(dict(
            index=idx, id=idx, a_residue=rec_key, b_residue=lig_key,
            a_ids=[aid], b_ids=[bid], type=kind, status="matched",
            distance=dist, atom_pairs=[[aid, bid, dist]], donor_side=donor,
        ))

    m318 = add_rec("m318", "MET", 318, -14, 4, [("CB", "C", 0, -1.2, 0, "CA", 1)])
    add_c(m318, "m318_N", r1[2], "hbond", 2.91, "A")
    add_c(m318, "m318_O", r1[3], "hbond", 3.18, "B")
    t315 = add_rec("t315", "THR", 315, -6, 4.5, [("CB", "C", 0, -1.2, 0, "CA", 1), ("OG1", "O", 0.5, -2.3, 0, "CB", 1)])
    add_c(t315, "t315_OG1", n1, "hbond", 2.84, "B")
    s319 = add_rec("s319", "SER", 319, -8, -4.5, [("CB", "C", 0, 1.2, 0, "CA", 1), ("OG", "O", 0.5, 2.3, 0, "CB", 1)])
    add_c(s319, "s319_OG", r2[5], "hbond", 2.96, "A")
    q252 = add_rec("q252", "GLN", 252, -7.5, 4.8, [
        ("CB", "C", 0, -1.2, 0, "CA", 1), ("CG", "C", 0, -2.4, 0, "CB", 1),
        ("OE1", "O", -0.8, -3.2, 0, "CG", 2), ("NE2", "N", 0.8, -3.2, 0, "CG", 1),
    ])
    add_c(q252, "q252_NE2", r2[1], "hbond", 3.05, "A")
    d381 = add_rec("d381", "ASP", 381, 0.5, 4.8, [
        ("CB", "C", 0, -1.2, 0, "CA", 1), ("CG", "C", 0, -2.4, 0, "CB", 1),
        ("OD1", "O", -0.8, -3.2, 0, "CG", 2), ("OD2", "O", 0.8, -3.2, -1, "CG", 1),
    ])
    add_c(d381, "d381_N", o_am, "hbond", 2.95, "A")
    e286 = add_rec("e286", "GLU", 286, 2.0, -4.8, [
        ("CB", "C", 0, 1.2, 0, "CA", 1), ("CG", "C", 0, 2.4, 0, "CB", 1),
        ("OE1", "O", -0.8, 3.2, 0, "CG", 2), ("OE2", "O", 0.8, 3.2, -1, "CG", 1),
    ])
    add_c(e286, "e286_OE1", n_am, "hbond", 2.88, "B")
    add_c(e286, "e286_OE2", r4[4], "hbond", 3.22, "B")
    k271 = add_rec("k271", "LYS", 271, 4.8, 4.8, [("CB", "C", 0, -1.2, 0, "CA", 1), ("NZ", "N", 0, -2.4, 1, "CB", 1)])
    add_c(k271, "k271_NZ", r4[1], "hbond", 2.90, "A")
    d363 = add_rec("d363", "ASP", 363, 16.5, 0.5, [
        ("CB", "C", -1.2, 0, 0, "CA", 1), ("CG", "C", -2.4, 0, 0, "CB", 1),
        ("OD1", "O", -3.2, 0.8, 0, "CG", 2), ("OD2", "O", -3.2, -0.8, -1, "CG", 1),
    ])
    add_c(d363, "d363_OD1", r6[0], "hbond", 3.04, "B")
    add_c(d363, "d363_OD2", r6[0], "salt_bridge", 3.62, "")
    h361 = add_rec("h361", "HIS", 361, 13.5, -4.8, [("CB", "C", 0, 1.2, 0, "CA", 1), ("ND1", "N", 0, 2.4, 0, "CB", 1)])
    add_c(h361, "h361_O", r6[1], "hbond", 3.12, "B")
    y253 = add_rec("y253", "TYR", 253, 11.5, 4.8, [("CB", "C", 0, -1.2, 0, "CA", 1), ("OH", "O", 0, -2.4, 0, "CB", 1)])
    add_c(y253, "y253_OH", r6[3], "hbond", 3.08, "A")
    g383 = add_rec("g383", "GLY", 383, 15.0, -4.0, [])
    add_c(g383, "g383_O", r6[5], "hbond", 3.19, "B")

    for pref, resn, resi, x, y, l_atom in (
        ("v256", "VAL", 256, -12, -4.5, r1[4]),
        ("a269", "ALA", 269, -11, -4.8, r1[5]),
        ("l370", "LEU", 370, -13, -4.2, r1[4]),
        ("f317", "PHE", 317, -11, 4.5, r1[1]),
        ("l248", "LEU", 248, -2.5, -4.5, r3[4]),
        ("i313", "ILE", 313, -1.5, -4.8, r3[5]),
        ("v299", "VAL", 299, -2.0, 4.5, r3[1]),
        ("i360", "ILE", 360, 8.8, -4.5, r5[4]),
        ("v289", "VAL", 289, 9.6, -4.8, r5[5]),
        ("f382", "PHE", 382, 9.2, 4.5, r5[1]),
    ):
        rk = add_rec(pref, resn, resi, x, y, [("CB", "C", 0, 1.2, 0, "CA", 1)])
        add_c(rk, f"{pref}_CB", l_atom, "hydrophobic", 3.78)

    structure = dict(
        atoms=atoms, bonds=bonds,
        ids_a=[a["id"] for a in atoms if a["chain"] == "A"],
        ids_b=[a["id"] for a in atoms if a["chain"] == "L"],
    )
    return dict(
        name="E859-0797-24contacts", selection_a="mac and chain A", selection_b="mac and chain L",
        interactions=rows, parameters={}, chemical_structure=structure,
        atoms={a["id"]: a for a in atoms},
    )


def _10116_pep_32c_realistic_3d():
    """35-aa hairpin peptide 10116_A61I_K65A with 32 realistic 3D contacts (nonzero z-depths)."""
    atoms, bonds = [], []

    def add_atom(aid, name, elem, resn, resi, chain, xyz, charge=0):
        atoms.append(dict(
            id=aid, name=name, elem=elem, object="10116_A61I_K65A", segi="", chain=chain,
            resn=resn, resi=str(resi), coord=list(xyz), occupancy=1.0,
            formal_charge=charge, is_protein=True, index=len(atoms) + 1,
        ))
        return aid

    ca_3d = [
        (-16.0, -9.0, 0.2), (-11.5, -5.8, 0.6), (-14.0, -2.0, 1.1), (-11.2, 3.2, 1.4),
        (-8.8, 5.4, 0.8), (-7.4, 2.2, 0.2), (-7.6, -0.2, -0.3), (-3.6, 2.4, -0.6),
        (-1.4, 3.5, 0.0), (-0.8, -0.5, 0.4), (0.2, -2.2, 0.7), (3.2, 0.0, 0.2),
        (3.6, 1.6, -0.2), (4.0, -2.6, 0.4), (6.2, -4.6, 0.8), (8.2, -0.2, 0.3),
        (11.6, 0.2, -0.2),
    ]
    for i in range(18, 36):
        t = (i - 17) / 18.0
        ca_3d.append((12.0 + t * 14.0, -4.5 + math.sin(t * 3.0) * 1.6, 0.5 * math.cos(t * 2.0)))

    pep_specs = {
        2: ("CYS", [("CB", "C", 0, -1.3, 0.4, "CA", 1), ("SG", "S", 0.5, -2.5, 0.6, "CB", 1)]),
        3: ("ASP", [("CB", "C", -1.2, 0, 0.3, "CA", 1), ("CG", "C", -2.4, 0.2, 0.5, "CB", 1),
                    ("OD1", "O", -3.2, 1.0, 0.6, "CG", 2), ("OD2", "O", -3.2, -0.8, 0.4, "CG", 1, -1)]),
        7: ("CYS", [("CB", "C", 0.3, 1.3, -0.3, "CA", 1), ("SG", "S", 0.9, 2.4, -0.5, "CB", 1)]),
        8: ("VAL", [("CB", "C", 0, 1.3, 0.4, "CA", 1), ("CG1", "C", -0.8, 2.3, 0.6, "CB", 1), ("CG2", "C", 0.8, 2.3, 0.6, "CB", 1)]),
        9: ("THR", [("CB", "C", 0, 1.3, 0.4, "CA", 1), ("OG1", "O", 0.6, 2.3, 0.7, "CB", 1)]),
        11: ("ARG", [("CB", "C", 0, -1.3, 0.4, "CA", 1), ("CG", "C", 0.3, -2.5, 0.6, "CB", 1),
                     ("CD", "C", 0, -3.7, 0.8, "CG", 1), ("NE", "N", 0.4, -4.9, 1.0, "CD", 1),
                     ("CZ", "C", 0.2, -6.1, 1.1, "NE", 1), ("NH1", "N", -0.7, -7.0, 1.2, "CZ", 2, 1),
                     ("NH2", "N", 1.1, -7.0, 1.2, "CZ", 1)]),
        12: ("LEU", [("CB", "C", 0, 1.3, 0.3, "CA", 1), ("CG", "C", -0.3, 2.5, 0.5, "CB", 1),
                     ("CD1", "C", -1.1, 3.4, 0.6, "CG", 1), ("CD2", "C", 0.6, 3.4, 0.6, "CG", 1)]),
        15: ("LEU", [("CB", "C", 0, -1.3, 0.4, "CA", 1), ("CG", "C", 0.3, -2.5, 0.6, "CB", 1),
                     ("CD1", "C", -0.5, -3.5, 0.8, "CG", 1), ("CD2", "C", 1.1, -3.5, 0.8, "CG", 1)]),
        16: ("LEU", [("CB", "C", 0, 1.3, 0.4, "CA", 1), ("CG", "C", 0.3, 2.5, 0.6, "CB", 1),
                     ("CD1", "C", -0.6, 3.4, 0.8, "CG", 1), ("CD2", "C", 1.1, 3.4, 0.8, "CG", 1)]),
        17: ("SER", [("CB", "C", 0.3, 1.3, 0.3, "CA", 1), ("OG", "O", 0.9, 2.4, 0.5, "CB", 1)]),
        19: ("SER", [("CB", "C", 0, 1.3, 0.4, "CA", 1), ("OG", "O", 0.6, 2.3, 0.6, "CB", 1)]),
        21: ("GLY", []),
        22: ("VAL", [("CB", "C", 0, 1.3, 0.4, "CA", 1), ("CG1", "C", -0.8, 2.2, 0.6, "CB", 1)]),
        23: ("VAL", [("CB", "C", 0, -1.3, 0.4, "CA", 1), ("CG1", "C", 0.8, -2.2, 0.6, "CB", 1)]),
        25: ("ASN", [("CB", "C", 0, -1.3, 0.4, "CA", 1), ("CG", "C", 0.4, -2.4, 0.6, "CB", 1),
                     ("OD1", "O", -0.5, -3.2, 0.7, "CG", 2), ("ND2", "N", 1.3, -2.6, 0.7, "CG", 1)]),
        26: ("ASN", [("CB", "C", 0, -1.3, 0.4, "CA", 1), ("CG", "C", 0.4, -2.4, 0.6, "CB", 1),
                     ("OD1", "O", -0.5, -3.2, 0.7, "CG", 2), ("ND2", "N", 1.3, -2.6, 0.7, "CG", 1)]),
    }
    prev_c = None
    pkeys = {}
    for i, (bx, by, bz) in enumerate(ca_3d, 1):
        resn, extra = pep_specs.get(i, ("ALA", []))
        n_id = add_atom(f"p{i}_N", "N", "N", resn, i, "B", [bx - 0.5, by, bz])
        ca_id = add_atom(f"p{i}_CA", "CA", "C", resn, i, "B", [bx, by, bz])
        c_id = add_atom(f"p{i}_C", "C", "C", resn, i, "B", [bx + 0.5, by, bz])
        o_id = add_atom(f"p{i}_O", "O", "O", resn, i, "B", [bx + 0.5, by + 0.9, bz])
        bonds.extend([(n_id, ca_id, 1), (ca_id, c_id, 1), (c_id, o_id, 2)])
        for spec in extra:
            name, elem, dx, dy, dz, parent, order = spec[:7]
            chg = spec[7] if len(spec) > 7 else 0
            add_atom(f"p{i}_{name}", name, elem, resn, i, "B", [bx + dx, by + dy, bz + dz], charge=chg)
            bonds.append((f"p{i}_{parent}", f"p{i}_{name}", order))
        if prev_c is not None:
            bonds.append((prev_c, n_id, 1))
        prev_c = c_id
        pkeys[i] = f"10116_A61I_K65A/-/B/{resn} {i}"
    bonds.append(("p2_SG", "p7_SG", 1))

    def add_rec(prefix, resn, resi, x, y, z, extra, ring_close=None):
        add_atom(f"{prefix}_N", "N", "N", resn, resi, "A", [x - 0.9, y, z])
        add_atom(f"{prefix}_CA", "CA", "C", resn, resi, "A", [x, y, z])
        add_atom(f"{prefix}_C", "C", "C", resn, resi, "A", [x + 0.9, y, z])
        add_atom(f"{prefix}_O", "O", "O", resn, resi, "A", [x + 0.9, y + 0.9, z])
        bonds.extend([
            (f"{prefix}_N", f"{prefix}_CA", 1), (f"{prefix}_CA", f"{prefix}_C", 1),
            (f"{prefix}_C", f"{prefix}_O", 2),
        ])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"{prefix}_{name}", name, elem, resn, resi, "A", [x + dx, y + dy, z + 0.3], charge=chg)
            bonds.append((f"{prefix}_{parent}", f"{prefix}_{name}", order))
        if ring_close:
            for u, v, o in ring_close:
                bonds.append((f"{prefix}_{u}", f"{prefix}_{v}", o))
        return f"10116_A61I_K65A/-/A/{resn} {resi}"

    tyr189 = add_rec("y189", "TYR", 189, -8, -6, 3.2, [
        ("CB", "C", 0, 1.3, 0, "CA", 1), ("CG", "C", 0, 2.6, 0, "CB", 1),
        ("CD1", "C", -1.1, 3.3, 0, "CG", 2), ("CE1", "C", -1.1, 4.6, 0, "CD1", 1),
        ("CZ", "C", 0, 5.3, 0, "CE1", 2), ("CE2", "C", 1.1, 4.6, 0, "CZ", 1),
        ("CD2", "C", 1.1, 3.3, 0, "CE2", 2), ("OH", "O", 0, 6.6, 0, "CZ", 1),
    ], [("CG", "CD2", 1)])
    tyr102 = add_rec("y102", "TYR", 102, -6, 6, 3.0, [("CB", "C", 0, -1.3, 0, "CA", 1), ("OH", "O", 0, -2.6, 0, "CB", 1)])
    asp231 = add_rec("d231", "ASP", 231, 0, -9, 3.4, [
        ("CB", "C", 0, 1.3, 0, "CA", 1), ("CG", "C", 0, 2.5, 0, "CB", 1),
        ("OD1", "O", -0.9, 3.4, 0, "CG", 2), ("OD2", "O", 0.9, 3.4, -1, "CG", 1),
    ])
    tyr171 = add_rec("y171", "TYR", 171, 2, 7, 3.1, [("CB", "C", 0, -1.3, 0, "CA", 1), ("OH", "O", 0, -2.6, 0, "CB", 1)])
    phe106 = add_rec("f106", "PHE", 106, 4, -7, 3.3, [("CB", "C", 0, 1.3, 0, "CA", 1)])
    leu233 = add_rec("l233", "LEU", 233, 7, 6, 3.5, [("CB", "C", 0, -1.3, 0, "CA", 1)])
    trp47 = add_rec("w47", "TRP", 47, 8, 7, 3.6, [("CB", "C", 0, -1.3, 0, "CA", 1)])
    trp33 = add_rec("w33", "TRP", 33, 12, 8, 3.2, [
        ("CB", "C", 0, -1.3, 0, "CA", 1), ("CG", "C", 0, -2.6, 0, "CB", 1),
        ("CD1", "C", -1.1, -3.4, 0, "CG", 2), ("NE1", "N", -0.7, -4.6, 0, "CD1", 1),
        ("CE2", "C", 0.6, -4.6, 0, "NE1", 1), ("CD2", "C", 1.0, -3.4, 0, "CE2", 2),
        ("CE3", "C", 2.3, -3.0, 0, "CD2", 1), ("CZ3", "C", 3.2, -3.9, 0, "CE3", 2),
        ("CH2", "C", 2.8, -5.2, 0, "CZ3", 1), ("CZ2", "C", 1.5, -5.5, 0, "CH2", 2),
    ], [("CG", "CD2", 1), ("CE2", "CZ2", 1)])
    val59 = add_rec("v59", "VAL", 59, 10, 8, 3.5, [("CB", "C", 0, -1.3, 0, "CA", 1)])
    lys57 = add_rec("k57", "LYS", 57, 10, 5, 2.9, [("CB", "C", 0, -1.3, 0, "CA", 1), ("NZ", "N", 0, -2.6, 1, "CB", 1)])
    tyr60 = add_rec("y60", "TYR", 60, 14, 7, 3.1, [("CB", "C", 0, -1.3, 0, "CA", 1), ("OH", "O", 0, -2.6, 0, "CB", 1)])
    asp62 = add_rec("d62", "ASP", 62, 16, -6, 3.4, [("CB", "C", 0, 1.3, 0, "CA", 1), ("OD1", "O", -0.8, 2.4, 0, "CB", 2), ("OD2", "O", 0.8, 2.4, -1, "CB", 1)])
    pro234 = add_rec("p234", "PRO", 234, 15, 2, 3.7, [("CB", "C", 0, -1.3, 0, "CA", 1)])
    ser63 = add_rec("s63", "SER", 63, 14, -9, 3.2, [("CB", "C", 0, 1.3, 0, "CA", 1), ("OG", "O", 0.5, 2.4, 0, "CB", 1)])
    glu46 = add_rec("e46", "GLU", 46, 17, -9, 3.3, [("CB", "C", 0, 1.3, 0, "CA", 1), ("OE1", "O", -0.8, 2.4, 0, "CB", 2), ("OE2", "O", 0.8, 2.4, -1, "CB", 1)])
    ser139 = add_rec("s139", "SER", 139, 20, -4, 3.1, [("CB", "C", 0, 1.3, 0, "CA", 1), ("OG", "O", 0.5, 2.4, 0, "CB", 1)])

    raw = [
        (tyr189, ["y189_OH"], pkeys[2], ["p2_O"], "hbond", "matched", 2.89, "A"),
        (tyr189, ["y189_CB"], pkeys[8], ["p8_CG1"], "hydrophobic", "matched", 3.74, ""),
        (tyr102, ["y102_OH"], pkeys[9], ["p9_OG1"], "hbond", "matched", 2.79, "A"),
        (asp231, ["d231_OD1"], pkeys[11], ["p11_NH1"], "hbond", "matched", 3.02, "B"),
        (asp231, ["d231_OD1"], pkeys[11], ["p11_NH2"], "hbond", "matched", 3.05, "B"),
        (asp231, ["d231_OD2"], pkeys[11], ["p11_NH2"], "salt_bridge", "matched", 4.54, ""),
        (tyr171, ["y171_CB"], pkeys[12], ["p12_CD1"], "hydrophobic", "matched", 3.76, ""),
        (phe106, ["f106_CB"], pkeys[12], ["p12_CD2"], "hydrophobic", "matched", 3.82, ""),
        (leu233, ["l233_CB"], pkeys[15], ["p15_CD1"], "hydrophobic", "matched", 3.81, ""),
        (trp47, ["w47_CB"], pkeys[15], ["p15_CD2"], "hydrophobic", "matched", 3.79, ""),
        (leu233, ["l233_CB"], pkeys[16], ["p16_CD1"], "hydrophobic", "matched", 3.88, ""),
        (trp47, ["w47_CB"], pkeys[16], ["p16_CD2"], "hydrophobic", "matched", 3.85, ""),
        (trp33, ["w33_CB"], pkeys[16], ["p16_CG"], "hydrophobic", "matched", 3.77, ""),
        (val59, ["v59_CB"], pkeys[16], ["p16_CG"], "hydrophobic", "matched", 3.84, ""),
        (trp33, ["w33_NE1"], pkeys[17], ["p17_OG"], "hbond", "matched", 3.47, "A"),
        (lys57, ["k57_NZ"], pkeys[17], ["p17_O"], "hbond", "matched", 2.73, "A"),
        (lys57, ["k57_NZ"], pkeys[19], ["p19_O"], "hbond", "matched", 2.93, "A"),
        (tyr60, ["y60_N"], pkeys[21], ["p21_O"], "hbond", "matched", 2.93, "A"),
        (asp62, ["d62_CB"], pkeys[22], ["p22_CG1"], "hydrophobic", "matched", 3.81, ""),
        (tyr60, ["y60_O"], pkeys[23], ["p23_N"], "hbond", "matched", 2.83, "B"),
        (asp62, ["d62_OD1"], pkeys[23], ["p23_N"], "hbond", "matched", 2.89, "B"),
        (leu233, ["l233_CB"], pkeys[23], ["p23_CG1"], "hydrophobic", "matched", 3.75, ""),
        (pro234, ["p234_CB"], pkeys[23], ["p23_CG1"], "hydrophobic", "matched", 3.83, ""),
        (asp62, ["d62_OD1"], pkeys[25], ["p25_N"], "hbond", "matched", 3.10, "B"),
        (asp62, ["d62_N"], pkeys[25], ["p25_OD1"], "hbond", "matched", 3.15, "A"),
        (ser63, ["s63_N"], pkeys[25], ["p25_OD1"], "hbond", "matched", 3.22, "A"),
        (ser63, ["s63_OG"], pkeys[25], ["p25_OD1"], "hbond", "matched", 3.38, "A"),
        (ser63, ["s63_OG"], pkeys[25], ["p25_ND2"], "hbond", "matched", 3.18, "B"),
        (glu46, ["e46_OE1"], pkeys[25], ["p25_ND2"], "hbond", "matched", 3.32, "B"),
        (glu46, ["e46_OE2"], pkeys[25], ["p25_ND2"], "hbond", "matched", 3.39, "B"),
        (ser139, ["s139_OG"], pkeys[26], ["p26_O"], "hbond", "matched", 3.50, "A"),
        (asp62, ["d62_OD2"], pkeys[26], ["p26_OD1"], "hbond", "matched", 2.87, "A"),
    ]
    rows = [
        dict(index=i, id=i, a_residue=rec, b_residue=pep, a_ids=aids, b_ids=bids,
             type=k, status=st, distance=d, atom_pairs=[[aids[0], bids[0], d]], donor_side=don)
        for i, (rec, aids, pep, bids, k, st, d, don) in enumerate(raw)
    ]
    st = dict(
        atoms=atoms, bonds=bonds,
        ids_a=[a["id"] for a in atoms if a["chain"] == "A"],
        ids_b=[a["id"] for a in atoms if a["chain"] == "B"],
    )
    return dict(
        name="10116_A61I_K65A", selection_a="10116 and chain A", selection_b="10116 and chain B",
        interactions=rows, parameters={}, chemical_structure=st, atoms={a["id"]: a for a in atoms},
    )


def _fab_220aa_16c():
    """220-aa multi-strand antibody beta-sandwich with distant binding loops and 16 contacts."""
    atoms, bonds = [], []

    def add_atom(aid, name, elem, resn, resi, chain, xyz, charge=0):
        atoms.append(dict(
            id=aid, name=name, elem=elem, object="fab", segi="", chain=chain,
            resn=resn, resi=str(resi), coord=list(xyz), occupancy=1.0,
            formal_charge=charge, is_protein=True, index=len(atoms) + 1,
        ))
        return aid

    contact_specs = {
        145: ("GLU", [("CB", "C", 0, 1.3, 0, "CA", 1), ("CG", "C", 0.3, 2.5, 0, "CB", 1),
                      ("CD", "C", 0, 3.7, 0, "CG", 1), ("OE1", "O", -0.8, 4.6, 0, "CD", 2),
                      ("OE2", "O", 0.8, 4.6, -1, "CD", 1)]),
        157: ("GLU", [("CB", "C", 0, -1.3, 0, "CA", 1), ("CG", "C", 0.3, -2.5, 0, "CB", 1),
                      ("CD", "C", 0, -3.7, 0, "CG", 1), ("OE1", "O", -0.8, -4.6, 0, "CD", 2),
                      ("OE2", "O", 0.8, -4.6, -1, "CD", 1)]),
        158: ("ILE", [("CB", "C", 0, -1.3, 0, "CA", 1), ("CG1", "C", 0.9, -2.3, 0, "CB", 1),
                      ("CG2", "C", -0.9, -2.2, 0, "CB", 1), ("CD1", "C", 1.1, -3.5, 0, "CG1", 1)]),
        160: ("PHE", [("CB", "C", 0, 1.3, 0, "CA", 1), ("CG", "C", 0, 2.6, 0, "CB", 1),
                      ("CD1", "C", -1.1, 3.3, 0, "CG", 2), ("CE1", "C", -1.1, 4.6, 0, "CD1", 1),
                      ("CZ", "C", 0, 5.3, 0, "CE1", 2), ("CE2", "C", 1.1, 4.6, 0, "CZ", 1),
                      ("CD2", "C", 1.1, 3.3, 0, "CE2", 2)]),
        171: ("SER", [("CB", "C", 0, 1.3, 0, "CA", 1), ("OG", "O", 0.6, 2.3, 0, "CB", 1)]),
    }
    prev_c = None
    keys = {}
    for i in range(1, 221):
        strand = (i - 1) // 22
        pos_in = (i - 1) % 22
        direction = 1 if strand % 2 == 0 else -1
        bx = direction * (-14.0 + pos_in * 1.35) + (strand % 3) * 2.1
        by = (strand - 5) * 2.6 + math.sin(pos_in * 0.45) * 1.6
        bz = (strand % 2) * 3.8 + math.cos(i * 0.25) * 1.4
        resn, extra = contact_specs.get(i, ("ALA", []))
        n_id = add_atom(f"a{i}_N", "N", "N", resn, i, "A", [bx - 0.5, by, bz])
        ca_id = add_atom(f"a{i}_CA", "CA", "C", resn, i, "A", [bx, by, bz])
        c_id = add_atom(f"a{i}_C", "C", "C", resn, i, "A", [bx + 0.5, by, bz])
        o_id = add_atom(f"a{i}_O", "O", "O", resn, i, "A", [bx + 0.5, by + 0.9, bz])
        bonds.extend([(n_id, ca_id, 1), (ca_id, c_id, 1), (c_id, o_id, 2)])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"a{i}_{name}", name, elem, resn, i, "A", [bx + dx, by + dy, bz], charge=chg)
            bonds.append((f"a{i}_{parent}", f"a{i}_{name}", order))
        if resn == "PHE":
            bonds.append((f"a{i}_CG", f"a{i}_CD2", 1))
        if prev_c is not None:
            bonds.append((prev_c, n_id, 1))
        prev_c = c_id
        keys[i] = f"fab/-/A/{resn} {i}"

    def add_rec(prefix, resn, resi, x, y, extra, ring_close=None):
        add_atom(f"{prefix}_N", "N", "N", resn, resi, "B", [x - 0.9, y, 0.0])
        add_atom(f"{prefix}_CA", "CA", "C", resn, resi, "B", [x, y, 0.0])
        add_atom(f"{prefix}_C", "C", "C", resn, resi, "B", [x + 0.9, y, 0.0])
        add_atom(f"{prefix}_O", "O", "O", resn, resi, "B", [x + 0.9, y + 0.9, 0.0])
        bonds.extend([(f"{prefix}_N", f"{prefix}_CA", 1), (f"{prefix}_CA", f"{prefix}_C", 1), (f"{prefix}_C", f"{prefix}_O", 2)])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"{prefix}_{name}", name, elem, resn, resi, "B", [x + dx, y + dy, 0.0], charge=chg)
            bonds.append((f"{prefix}_{parent}", f"{prefix}_{name}", order))
        if ring_close:
            for u, v, o in ring_close:
                bonds.append((f"{prefix}_{u}", f"{prefix}_{v}", o))
        return f"fab/-/B/{resn} {resi}"

    tyr33 = add_rec("y33", "TYR", 33, 2, 14, [
        ("CB", "C", 0, -1.3, 0, "CA", 1), ("CG", "C", 0, -2.6, 0, "CB", 1),
        ("CD1", "C", -1.1, -3.3, 0, "CG", 2), ("CE1", "C", -1.1, -4.6, 0, "CD1", 1),
        ("CZ", "C", 0, -5.3, 0, "CE1", 2), ("CE2", "C", 1.1, -4.6, 0, "CZ", 1),
        ("CD2", "C", 1.1, -3.3, 0, "CE2", 2), ("OH", "O", 0, -6.6, 0, "CZ", 1),
    ], [("CG", "CD2", 1)])
    trp93 = add_rec("w93", "TRP", 93, 6, 15, [("CB", "C", 0, -1.3, 0, "CA", 1), ("CG", "C", 0, -2.5, 0, "CB", 1)])
    val34 = add_rec("v34", "VAL", 34, 4, -12, [("CB", "C", 0, 1.3, 0, "CA", 1), ("CG1", "C", 0.5, 2.5, 0, "CB", 1)])
    arg52 = add_rec("r52", "ARG", 52, 8, -14, [
        ("CB", "C", 0, 1.3, 0, "CA", 1), ("CG", "C", 0, 2.5, 0, "CB", 1),
        ("CZ", "C", 0, 3.7, 0, "CG", 1), ("NH1", "N", -0.8, 4.6, 1, "CZ", 2),
        ("NH2", "N", 0.8, 4.6, 0, "CZ", 1),
    ])
    tyr51 = add_rec("y51", "TYR", 51, 14, 13, [
        ("CB", "C", 0, -1.3, 0, "CA", 1), ("CG", "C", 0, -2.6, 0, "CB", 1),
        ("CD1", "C", -1.1, -3.3, 0, "CG", 2), ("CE1", "C", -1.1, -4.6, 0, "CD1", 1),
        ("CZ", "C", 0, -5.3, 0, "CE1", 2), ("CE2", "C", 1.1, -4.6, 0, "CZ", 1),
        ("CD2", "C", 1.1, -3.3, 0, "CE2", 2), ("OH", "O", 0, -6.6, 0, "CZ", 1),
    ], [("CG", "CD2", 1)])

    raw = [
        (tyr33, ["y33_OH"], keys[145], ["a145_OE1"], "hbond", "matched", 2.46, "A"),
        (tyr33, ["y33_OH"], keys[145], ["a145_OE2"], "hbond", "matched", 3.26, "A"),
        (arg52, ["r52_NH2"], keys[157], ["a157_OE1"], "hbond", "matched", 2.60, "A"),
        (arg52, ["r52_NH1"], keys[157], ["a157_OE2"], "salt_bridge", "matched", 3.89, ""),
        (val34, ["v34_CG1"], keys[158], ["a158_CD1"], "hydrophobic", "matched", 3.74, ""),
        (tyr33, ["y33_N"], keys[158], ["a158_O"], "hbond", "matched", 3.38, "A"),
        (trp93, ["w93_CG"], keys[160], ["a160_CE1"], "hydrophobic", "matched", 3.68, ""),
        (arg52, ["r52_NH1"], keys[171], ["a171_OG"], "hbond", "matched", 2.67, "A"),
        (tyr51, ["y51_OH"], keys[171], ["a171_OG"], "hbond", "matched", 2.70, "B"),
        (tyr33, ["y33_OH"], keys[145], ["a145_N"], "hbond", "matched", 3.01, "A"),
        (arg52, ["r52_NH1"], keys[157], ["a157_O"], "hbond", "matched", 2.88, "A"),
        (val34, ["v34_CB"], keys[158], ["a158_CB"], "hydrophobic", "matched", 3.82, ""),
        (trp93, ["w93_CB"], keys[160], ["a160_CD1"], "hydrophobic", "matched", 3.79, ""),
        (tyr51, ["y51_OH"], keys[171], ["a171_N"], "hbond", "matched", 2.95, "A"),
        (tyr33, ["y33_CB"], keys[160], ["a160_CZ"], "pi_stacking", "matched", 3.86, ""),
        (tyr51, ["y51_CB"], keys[158], ["a158_CD1"], "hydrophobic", "matched", 3.91, ""),
    ]
    rows = [
        dict(index=i, id=i, a_residue=rec, b_residue=pep, a_ids=aids, b_ids=bids,
             type=k, status=st, distance=d, atom_pairs=[[aids[0], bids[0], d]], donor_side=don)
        for i, (rec, aids, pep, bids, k, st, d, don) in enumerate(raw)
    ]
    structure = dict(
        atoms=atoms, bonds=bonds,
        ids_a=[a["id"] for a in atoms if a["chain"] == "B"],
        ids_b=[a["id"] for a in atoms if a["chain"] == "A"],
    )
    return dict(
        name="PRLR-115-FAB-220aa", selection_a="fab and chain B", selection_b="fab and chain A",
        interactions=rows, parameters={}, chemical_structure=structure,
        atoms={a["id"]: a for a in atoms},
    )


def _cyclic_disulfide_octa_fixture():
    """Head-to-tail cyclic octapeptide with internal Cys2-Cys6 disulfide bond and 7 contacts."""
    atoms, bonds = [], []

    def add_atom(aid, name, elem, resn, resi, chain, xyz, charge=0):
        atoms.append(dict(
            id=aid, name=name, elem=elem, object="cyc8", segi="", chain=chain,
            resn=resn, resi=str(resi), coord=list(xyz), occupancy=1.0,
            formal_charge=charge, is_protein=True, index=len(atoms) + 1,
        ))
        return aid

    specs = {
        1: ("GLU", [("CB", "C", 0, -1.3, "CA", 1), ("OE1", "O", 0, -2.5, "CB", 2, -1)]),
        2: ("CYS", [("CB", "C", 0, 1.3, "CA", 1), ("SG", "S", 0.5, 2.5, "CB", 1)]),
        4: ("TRP", [("CB", "C", 0, 1.3, "CA", 1), ("CG", "C", 0, 2.5, "CB", 1)]),
        6: ("CYS", [("CB", "C", 0, 1.3, "CA", 1), ("SG", "S", -0.5, 2.5, "CB", 1)]),
        7: ("ASP", [("CB", "C", 0, -1.3, "CA", 1), ("OD1", "O", 0, -2.5, "CB", 2, -1)]),
    }
    prev_c = None
    pkeys = {}
    for i in range(1, 9):
        th = math.radians(45.0 * (i - 1))
        bx, by, bz = 5.0 * math.cos(th), 5.0 * math.sin(th), 0.3 * math.sin(2 * th)
        resn, extra = specs.get(i, ("ALA", []))
        n_id = add_atom(f"c{i}_N", "N", "N", resn, i, "P", [bx - 0.5, by, bz])
        ca_id = add_atom(f"c{i}_CA", "CA", "C", resn, i, "P", [bx, by, bz])
        c_id = add_atom(f"c{i}_C", "C", "C", resn, i, "P", [bx + 0.5, by, bz])
        o_id = add_atom(f"c{i}_O", "O", "O", resn, i, "P", [bx + 0.5, by + 0.9, bz])
        bonds.extend([(n_id, ca_id, 1), (ca_id, c_id, 1), (c_id, o_id, 2)])
        for item in extra:
            name, elem, dx, dy, parent, order = item[:6]
            chg = item[6] if len(item) > 6 else 0
            add_atom(f"c{i}_{name}", name, elem, resn, i, "P", [bx + dx, by + dy, bz], charge=chg)
            bonds.append((f"c{i}_{parent}", f"c{i}_{name}", order))
        if prev_c is not None:
            bonds.append((prev_c, n_id, 1))
        prev_c = c_id
        pkeys[i] = f"cyc8/-/P/{resn} {i}"
    bonds.append(("c8_C", "c1_N", 1))
    bonds.append(("c2_SG", "c6_SG", 1))

    def add_rec(pref, resn, resi, x, y, extra):
        add_atom(f"{pref}_N", "N", "N", resn, resi, "A", [x - 0.8, y, 0.0])
        add_atom(f"{pref}_CA", "CA", "C", resn, resi, "A", [x, y, 0.0])
        add_atom(f"{pref}_C", "C", "C", resn, resi, "A", [x + 0.8, y, 0.0])
        add_atom(f"{pref}_O", "O", "O", resn, resi, "A", [x + 0.8, y + 0.9, 0.0])
        bonds.extend([(f"{pref}_N", f"{pref}_CA", 1), (f"{pref}_CA", f"{pref}_C", 1), (f"{pref}_C", f"{pref}_O", 2)])
        for name, elem, dx, dy, chg, parent, order in extra:
            add_atom(f"{pref}_{name}", name, elem, resn, resi, "A", [x + dx, y + dy, 0.0], charge=chg)
            bonds.append((f"{pref}_{parent}", f"{pref}_{name}", order))
        return f"cyc8/-/A/{resn} {resi}"

    k10 = add_rec("rk10", "LYS", 10, -4, -10, [("CB", "C", 0, 1.3, 0, "CA", 1), ("NZ", "N", 0, 2.5, 1, "CB", 1)])
    f20 = add_rec("rf20", "PHE", 20, 0, -10, [("CB", "C", 0, 1.3, 0, "CA", 1)])
    r30 = add_rec("rr30", "ARG", 30, 5, -10, [("CB", "C", 0, 1.3, 0, "CA", 1), ("NH1", "N", 0, 2.5, 1, "CB", 1)])
    raw = [
        (k10, ["rk10_NZ"], pkeys[1], ["c1_OE1"], "salt_bridge", "matched", 3.20, ""),
        (k10, ["rk10_NZ"], pkeys[1], ["c1_O"], "hbond", "matched", 2.91, "A"),
        (f20, ["rf20_CB"], pkeys[4], ["c4_CG"], "hydrophobic", "matched", 3.74, ""),
        (f20, ["rf20_O"], pkeys[4], ["c4_N"], "hbond", "matched", 2.96, "B"),
        (r30, ["rr30_NH1"], pkeys[7], ["c7_OD1"], "salt_bridge", "matched", 3.12, ""),
        (r30, ["rr30_NH1"], pkeys[7], ["c7_O"], "hbond", "matched", 2.84, "A"),
        (f20, ["rf20_CB"], pkeys[2], ["c2_CB"], "hydrophobic", "matched", 3.85, ""),
    ]
    rows = [
        dict(index=i, id=i, a_residue=rec, b_residue=pep, a_ids=aids, b_ids=bids,
             type=k, status=st, distance=d, atom_pairs=[[aids[0], bids[0], d]], donor_side=don)
        for i, (rec, aids, pep, bids, k, st, d, don) in enumerate(raw)
    ]
    st = dict(
        atoms=atoms, bonds=bonds,
        ids_a=[a["id"] for a in atoms if a["chain"] == "A"],
        ids_b=[a["id"] for a in atoms if a["chain"] == "P"],
    )
    return dict(
        name="Cyclic_Disulfide_Octa_7c", selection_a="cyc8 and chain A", selection_b="cyc8 and chain P",
        interactions=rows, parameters={}, chemical_structure=st, atoms={a["id"]: a for a in atoms},
    )


def _measure_plan(plan, expected_indices):
    contacts = plan.get("contacts", [])
    spine_segs = []
    if plan.get("spine") and plan["spine"].get("segments"):
        spine_segs.extend([[tuple(p) for p in seg] for seg in plan["spine"]["segments"] if len(seg) >= 2])
    else:
        cur = []
        for pt in plan.get("trace", []):
            if not cur or pt.get("break_before") or pt.get("segment") != cur[-1].get("segment"):
                if len(cur) >= 2:
                    spine_segs.append([tuple(p["point"]) for p in cur])
                cur = [pt]
            else:
                cur.append(pt)
        if len(cur) >= 2:
            spine_segs.append([tuple(p["point"]) for p in cur])

    c_x_spine = 0
    for c in contacts:
        if c.get("hydrophobic_arc"):
            continue
        pts = c.get("points") or []
        for seg in spine_segs:
            c_x_spine += pair_metrics(pts, seg)[0]

    rec_counts = Counter(e["key"] for e in plan.get("fragments", []) if e.get("role") == "receptor")
    receptor_duplicates = sum(1 for v in rec_counts.values() if v >= 2)
    detached_arcs = sum(1 for e in plan.get("fragments", []) if e.get("poseview_mode") == "hydrophobic_arc")
    dir_contacts = [c for c in contacts if not c.get("hydrophobic_arc")]
    leaders = sum(1 for c in dir_contacts if c.get("number_offset") or c.get("number_leader"))
    inline_rate = 1.0 - (leaders / max(1, len(dir_contacts)))
    diag = plan.get("diagnostics", {})
    return dict(
        c_x_c=route_metrics(contacts)["crossings"],
        c_x_spine=c_x_spine,
        receptor_duplicates=receptor_duplicates,
        detached_arcs=detached_arcs,
        inline_rate=inline_rate,
        node_overlaps=diag.get("node_overlaps", 0),
        label_overlaps=diag.get("label_overlaps", 0),
        route_obstacles_after=diag.get("route_obstacles_after", diag.get("route_obstacles", 0)),
        preserved=({c["index"] for c in contacts} == set(expected_indices)),
    )


def _plan_hash(plan):
    return hashlib.sha256(json.dumps(plan, sort_keys=True, default=str).encode("utf-8")).hexdigest()


# ---------------------------------------------------------------------------
# Gate 1 & 2 pure-stdlib unit tests
# ---------------------------------------------------------------------------
class Gate1ChemistryLayoutTests(unittest.TestCase):
    def test_twelve_chemistries_geometry_determinism_and_speed(self):
        for name, atoms, bonds, meta in _gate1_chemistries():
            t0 = time.perf_counter()
            out = layout_molecule(atoms, bonds)
            elapsed_ms = (time.perf_counter() - t0) * 1000.0
            pos = out["positions"]
            ids = sorted(pos)
            nbrs = {i: set() for i in ids}
            for u, v, _o in bonds:
                nbrs[u].add(v)
                nbrs[v].add(u)

            min_nb = float("inf")
            for idx, u in enumerate(ids):
                for v in ids[idx + 1:]:
                    if v not in nbrs[u]:
                        min_nb = min(min_nb, math.dist(pos[u], pos[v]))
            if name != "cubane_8":
                self.assertGreaterEqual(min_nb, 0.28, f"{name} min_nb={min_nb:.3f}")

            bls = [math.dist(pos[u], pos[v]) for u, v, _o in bonds]
            self.assertGreaterEqual(min(bls), 0.80, f"{name} min bond={min(bls):.3f}")
            self.assertLessEqual(max(bls), 1.25, f"{name} max bond={max(bls):.3f}")

            if "deg4_center" in meta:
                c = meta["deg4_center"]
                vecs = [(pos[n][0] - pos[c][0], pos[n][1] - pos[c][1]) for n in sorted(nbrs[c])]
                angs = []
                for i in range(len(vecs)):
                    for j in range(i + 1, len(vecs)):
                        dot = vecs[i][0] * vecs[j][0] + vecs[i][1] * vecs[j][1]
                        ca = max(-1.0, min(1.0, dot / ((math.hypot(*vecs[i]) * math.hypot(*vecs[j])) or 1.0)))
                        angs.append(math.degrees(math.acos(ca)))
                self.assertGreaterEqual(min(angs), 82.0, f"{name} deg4={min(angs):.1f}")

            if "sp_center" in meta:
                c = meta["sp_center"]
                ns = sorted(nbrs[c])
                v1 = (pos[ns[0]][0] - pos[c][0], pos[ns[0]][1] - pos[c][1])
                v2 = (pos[ns[1]][0] - pos[c][0], pos[ns[1]][1] - pos[c][1])
                ca = max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / ((math.hypot(*v1) * math.hypot(*v2)) or 1.0)))
                self.assertGreaterEqual(math.degrees(math.acos(ca)), 170.0, f"{name} sp")

            noisy = deepcopy(atoms)
            for k, at in enumerate(noisy):
                at["coord"] = [k * 17.0, -k * 9.0, k * 5.0]
            self.assertEqual(out, layout_molecule(list(reversed(noisy)), bonds), f"{name} non-deterministic")
            if name == "protac_100":
                self.assertLess(elapsed_ms, 200.0, f"protac_100 too slow: {elapsed_ms:.1f}ms")


class Gate2RealScaleWorkloadsTests(unittest.TestCase):
    def _build_model(self, is_pep, res):
        st = res["chemical_structure"]
        rows = res["interactions"]
        cand = (peptide_candidates(st) if is_pep else ligand_candidates(st))[0]
        raw = (build_peptide_model if is_pep else build_small_molecule_model)(st, rows, cand)
        return annotate_region_model(raw, st), rows

    def test_real_scale_workloads_invariants_and_determinism(self):
        _, _, r_sm = _imatinib_like_fixture()
        workloads = [
            ("1IEP_SM_10c", False, r_sm, ("auto", "functional")),
            ("E859_Macro_24c", False, _dense_macro_ligand_fixture(), ("auto", "functional")),
            ("10116_Pep_32c", True, _10116_pep_32c_realistic_3d(), ("auto", "functional")),
            ("FAB_220aa_16c", True, _fab_220aa_16c(), ("auto", "functional")),
            ("Cyclic_Octa_7c", True, _cyclic_disulfide_octa_fixture(), ("auto", "overview", "functional", "chemical")),
        ]
        for name, is_pep, res, levels in workloads:
            model, rows = self._build_model(is_pep, res)
            expected = [r["index"] for r in rows]
            for lvl in levels:
                if is_pep:
                    plan = layout_peptide(model, width=1000, compact_receptors=True,
                                          consolidate_receptors=True, show_index=False,
                                          style="editorial", detail_level=lvl)
                    plan2 = layout_peptide(model, width=1000, compact_receptors=True,
                                           consolidate_receptors=True, show_index=False,
                                           style="editorial", detail_level=lvl)
                else:
                    plan = layout_small_molecule(model, width=1000, compact_receptors=True,
                                                 show_index=False, style="editorial", detail_level=lvl)
                    plan2 = layout_small_molecule(model, width=1000, compact_receptors=True,
                                                  show_index=False, style="editorial", detail_level=lvl)
                self.assertEqual(_plan_hash(plan), _plan_hash(plan2), f"{name}/{lvl} nondeterministic")
                m = _measure_plan(plan, expected)
                tag = f"{name}/{lvl}"
                self.assertTrue(m["preserved"], tag)
                self.assertEqual(m["receptor_duplicates"], 0, tag)
                self.assertEqual(m["c_x_spine"], 0, tag)
                self.assertEqual(m["detached_arcs"], 0, tag)
                self.assertEqual(m["node_overlaps"], 0, tag)
                self.assertEqual(m["label_overlaps"], 0, tag)
                self.assertEqual(m["route_obstacles_after"], 0, tag)
                self.assertGreaterEqual(m["inline_rate"], 0.90, f"{tag} inline={m['inline_rate']:.2%}")
                if name == "Cyclic_Disulfide_Octa_7c":
                    self.assertEqual(plan["editorial_variant"], "strip_closed")
                    self.assertTrue(plan["spine"]["closed"])
                    self.assertTrue(any(a["kind"] == "disulfide" for a in plan["topology_arcs"]))
                    self.assertTrue(plan.get("fold_inset"))


# ---------------------------------------------------------------------------
# Gate 3: Qt Scene, Interaction, Export & i18n Regression Tests
# ---------------------------------------------------------------------------
def _all_widget_strings(widget):
    out = []
    for lbl in widget.findChildren(QtWidgets.QLabel):
        out.extend((lbl.text(), lbl.toolTip()))
    for btn in widget.findChildren(QtWidgets.QAbstractButton):
        out.extend((btn.text(), btn.toolTip(), btn.accessibleName()))
    for cb in widget.findChildren(QtWidgets.QComboBox):
        out.append(cb.toolTip())
        out.extend(cb.itemText(i) for i in range(cb.count()))
    for act in widget.findChildren(QtWidgets.QAction):
        out.extend((act.text(), act.toolTip()))
    return [s for s in out if s]


def _all_scene_strings(scene):
    out = []
    for item in scene.items():
        for getter in (lambda it: it.toolTip(), lambda it: getattr(it, "label", ""), lambda it: getattr(it, "_text", "")):
            val = getter(item)
            if val:
                out.append(val)
        if hasattr(item, "toPlainText"):
            val = item.toPlainText()
            if val:
                out.append(val)
    return out


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class Gate3RedesignQtSceneTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def _make_widget(self, result):
        w = LigandDiagram()
        w.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        w.set_async_layout(False)
        w.resize(1280, 900)
        w.set_theme(PluginTheme("#ffffff"))
        w.set_diagram_style("editorial")
        w.show()
        w.set_rows(result, list(range(len(result["interactions"]))))
        self.app.processEvents()
        self.addCleanup(w.deleteLater)
        self.addCleanup(w.close)
        return w

    def test_hover_focus_dim_and_restore(self):
        res = _fab_220aa_16c()
        w = self._make_widget(res)
        reg = w._focus_registry
        self.assertIsNotNone(reg)
        edges = reg["edges"]
        self.assertEqual(len(edges), len(res["interactions"]))

        w.focus_contacts([0])
        self.assertAlmostEqual(edges[0].opacity(), 1.0, places=3)
        dimmed_edges = [e.opacity() for idx, e in edges.items() if idx != 0]
        self.assertTrue(any(op < 0.5 for op in dimmed_edges))
        focused_occ = set(reg["contact_occ"][0])
        dimmed_groups = [g.opacity() for occ, g in reg["groups"].items() if occ not in focused_occ]
        self.assertTrue(any(op < 0.5 for op in dimmed_groups))

        w.focus_contacts(None)
        self.assertTrue(all(abs(e.opacity() - 1.0) < 1e-4 for e in edges.values()))
        self.assertTrue(all(abs(g.opacity() - 1.0) < 1e-4 for g in reg["groups"].values()))

        any_occ = next(iter(reg["occ_contacts"]))
        self.assertTrue(w.activate_peptide_fragment(any_occ))

    def test_layer_filter_pills_dim_without_dropping_contacts(self):
        res = _10116_pep_32c_realistic_3d()
        w = self._make_widget(res)
        total = len(res["interactions"])

        w.set_layer("hydrophobic")
        self.assertEqual(len(w._peptide_plan["contacts"]), total)
        edges = w._focus_registry["edges"]
        self.assertEqual(len(edges), total)
        hyd_dim = [e.layer_dim for e in edges.values() if e.kind == "hydrophobic"]
        pol_dim = [e.layer_dim for e in edges.values() if e.kind == "hbond"]
        self.assertTrue(hyd_dim and not any(hyd_dim))
        self.assertTrue(pol_dim and all(pol_dim))
        self.assertTrue(any(e.opacity() < 0.5 for e in edges.values() if e.kind == "hbond"))

        w.set_layer("polar")
        edges = w._focus_registry["edges"]
        self.assertEqual(len(edges), total)
        self.assertTrue(all(not e.layer_dim for e in edges.values() if e.kind == "hbond"))
        self.assertTrue(all(e.layer_dim for e in edges.values() if e.kind == "hydrophobic"))

        w.set_layer("ionic_pi")
        edges = w._focus_registry["edges"]
        self.assertTrue(all(not e.layer_dim for e in edges.values() if e.kind == "salt_bridge"))

        w.set_layer("all")
        edges = w._focus_registry["edges"]
        self.assertTrue(all(not e.layer_dim and abs(e.opacity() - 1.0) < 1e-4 for e in edges.values()))

    def test_detail_level_switching_across_peptide_and_small_molecule(self):
        pep_res = _10116_pep_32c_realistic_3d()
        w = self._make_widget(pep_res)
        self.assertEqual(w._peptide_plan["resolved_detail_level"], "overview")
        self.assertTrue(any(isinstance(it, _PillNodeItem) for it in w.scene.items()))

        w.set_detail_level("functional")
        self.assertEqual(w._peptide_plan["resolved_detail_level"], "functional")
        self.assertEqual(len(w._peptide_plan["contacts"]), len(pep_res["interactions"]))

        w.set_detail_level("chemical")
        self.assertEqual(w._peptide_plan["resolved_detail_level"], "chemical")
        self.assertTrue(all(not n.get("hidden_atom_ids") for n in w._peptide_plan["fragments"]))

        _, _, sm_res = _imatinib_like_fixture()
        w_sm = self._make_widget(sm_res)
        w_sm.set_detail_level("overview")
        self.assertEqual(w_sm._peptide_plan["resolved_detail_level"], "overview")
        self.assertTrue(all(n.get("display_mode") == "pill"
                            for n in w_sm._peptide_plan["fragments"] if n["role"] == "receptor"))
        w_sm.set_detail_level("functional")
        self.assertEqual(w_sm._peptide_plan["resolved_detail_level"], "functional")
        self.assertTrue(any(n.get("display_mode") == "pill"
                            for n in w_sm._peptide_plan["fragments"] if n["role"] == "receptor"))
        w_sm.set_detail_level("chemical")
        self.assertEqual(w_sm._peptide_plan["resolved_detail_level"], "chemical")
        self.assertTrue(all(n.get("display_mode") == "chemical"
                            for n in w_sm._peptide_plan["fragments"]))
        w_sm.set_compact_receptors(False)
        self.assertTrue(all(not n.get("hidden_atom_ids") for n in w_sm._peptide_plan["fragments"]))

    def test_renderer_exports_and_english_i18n_zero_cjk_leaks(self):
        _, _, sm_res = _imatinib_like_fixture()
        workloads = [
            ("sm10", sm_res),
            ("e859", _dense_macro_ligand_fixture()),
            ("pep32", _10116_pep_32c_realistic_3d()),
            ("fab16", _fab_220aa_16c()),
        ]
        self.addCleanup(lambda: i18n.set_language("zh_CN", persist=False))
        i18n.set_language("en_US", persist=False)

        with TemporaryDirectory() as tmp:
            for name, res in workloads:
                w = self._make_widget(res)
                i18n.retranslate_widget_tree(w)
                w.set_rows(res, list(range(len(res["interactions"]))))
                self.app.processEvents()
                for s in _all_widget_strings(w):
                    self.assertFalse(_ZH_RE.search(s), f"Widget CJK leak in {name}: {s!r}")
                for s in _all_scene_strings(w.scene):
                    self.assertFalse(_ZH_RE.search(s), f"Scene CJK leak in {name}: {s!r}")

                snap = capture_diagram(w)
                renderer = DiagramRenderer(snap, ExportOptions(width=1600, background="white"))
                png = Path(tmp) / f"{name}.png"
                svg = Path(tmp) / f"{name}.svg"
                try:
                    self.assertTrue(renderer.export(png))
                    self.assertTrue(renderer.export(svg))
                finally:
                    renderer.owner.deleteLater()
                self.assertFalse(QtGui.QImage(str(png)).isNull(), name)
                svg_text = " ".join(ElementTree.fromstring(svg.read_text(encoding="utf-8")).itertext())
                self.assertTrue(svg_text.strip(), name)
                self.assertFalse(_ZH_RE.search(svg_text), f"SVG CJK leak in {name}: {svg_text!r}")

        i18n.set_language("zh_CN", persist=False)


if __name__ == "__main__":
    unittest.main()
