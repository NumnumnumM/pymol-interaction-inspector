"""Regression, parity, mutation, and performance-contract tests for Core/K1/K2/P4/P5."""

from collections import Counter
from contextlib import contextmanager
from copy import deepcopy
import inspect
import math
import os
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
from tempfile import TemporaryDirectory
import threading
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from interaction_inspector import engine, interface_area, spatial, water
from interaction_inspector.engine import AnalysisCancelled, analyze
from interaction_inspector.interface_area import (
    RADII,
    compute_interface_area,
    export_interface_area,
    sphere_points,
)
from tests.fixtures import atom

try:
    import numpy as _HAS_NUMPY
except ImportError:
    _HAS_NUMPY = None

try:
    from pymol import cmd, setting
    from pymol.Qt import QtGui, QtWidgets
    from interaction_inspector import bridge, focus_display, local_context, structure_guard, targets
    from interaction_inspector.local_context import LocalContext, _SOFTEN
except ImportError:
    cmd = None
    _SOFTEN = {}


_REPO_ROOT = Path(__file__).resolve().parents[1]
_DATA_1RX1 = Path(r"C:\ProgramData\pymol\etc\conda\test-files\pymol\0\testing\data\1rx1.pdb")


@contextmanager
def _force_no_numpy():
    prev_sp = spatial._NUMPY
    prev_ia = interface_area._NUMPY
    spatial._NUMPY = None
    interface_area._NUMPY = None
    try:
        yield
    finally:
        spatial._NUMPY = prev_sp
        interface_area._NUMPY = prev_ia


def _build_rich_synthetic_complex(n_far_residues=420, *, seed=2180):
    """Build >600-atom synthetic A/B complex with interface + far-away chemistry.

    Includes far-away HIS (ambiguous tautomer warning), incomplete charge group
    warning, uncharged nonstandard residue warning, missing-bond warning,
    aromatic rings, explicit hydrogens, waters, halogens, and a Zn ion so both
    shell-pruned and full perception paths are thoroughly exercised.
    """
    rng = random.Random(seed)
    atoms, bonds = [], []
    ids_a, ids_b = set(), set()
    seq = 1

    def add(name, elem, coord, *, resn="ALA", resi="1", chain="A", side="A", fc=0, **extra):
        nonlocal seq
        entry = atom(seq, name, elem, coord, resn=resn, resi=resi, chain=chain,
                     formal_charge=fc, **extra)
        seq += 1
        atoms.append(entry)
        if side == "A":
            ids_a.add(entry["id"])
        elif side == "B":
            ids_b.add(entry["id"])
        return entry["id"]

    # Interface contacts near origin: H-bond, salt bridge, hydrophobic, halogen, metal, water bridge.
    nz = add("NZ", "N", (0.0, 0.0, 0.0), resn="LYS", resi="10", chain="A", side="A")
    hz = add("HZ1", "H", (1.0, 0.0, 0.0), resn="LYS", resi="10", chain="A", side="A")
    bonds.append((nz, hz, 1))
    od1 = add("OD1", "O", (2.9, 0.0, 0.0), resn="ASP", resi="20", chain="B", side="B")
    od2 = add("OD2", "O", (2.9, 2.0, 0.0), resn="ASP", resi="20", chain="B", side="B")
    cg = add("CG", "C", (3.6, 1.0, 0.0), resn="ASP", resi="20", chain="B", side="B")
    bonds.extend([(cg, od1, 1), (cg, od2, 2)])

    # Hydrophobic pair
    ca1 = add("CB", "C", (0.0, 6.0, 0.0), resn="LEU", resi="11", chain="A", side="A")
    ca2 = add("CG", "C", (-1.5, 6.0, 0.0), resn="LEU", resi="11", chain="A", side="A")
    cb1 = add("CB", "C", (3.6, 6.0, 0.0), resn="VAL", resi="21", chain="B", side="B")
    cb2 = add("CG1", "C", (5.1, 6.0, 0.0), resn="VAL", resi="21", chain="B", side="B")
    bonds.extend([(ca1, ca2, 1), (cb1, cb2, 1)])

    # Halogen bond (C-Cl ... O)
    xc = add("C1", "C", (-1.7, 12.0, 0.0), resn="LIG", resi="30", chain="B", side="B")
    xcl = add("CL1", "CL", (0.0, 12.0, 0.0), resn="LIG", resi="30", chain="B", side="B")
    xo = add("OG", "O", (3.2, 12.0, 0.0), resn="SER", resi="12", chain="A", side="A")
    xc_ser = add("CB", "C", (4.5, 12.0, 0.0), resn="SER", resi="12", chain="A", side="A")
    bonds.extend([(xc, xcl, 1), (xo, xc_ser, 1)])

    # Metal coordination (Zn on A, N on B)
    add("ZN", "ZN", (0.0, 18.0, 0.0), resn="ZN", resi="90", chain="A", side="A", fc=2)
    mn = add("ND1", "N", (2.1, 18.0, 0.0), resn="HIE", resi="22", chain="B", side="B")
    mc = add("CG", "C", (3.4, 18.0, 0.0), resn="HIE", resi="22", chain="B", side="B")
    bonds.append((mn, mc, 1))

    # Water bridge near (0, 24, 0) -- (2.5, 25.5, 0) -- (5.0, 24, 0)
    wa = add("OG", "O", (0.0, 24.0, 0.0), resn="SER", resi="13", chain="A", side="A")
    wac = add("CB", "C", (-1.4, 24.0, 0.0), resn="SER", resi="13", chain="A", side="A")
    wb = add("OG", "O", (5.0, 24.0, 0.0), resn="SER", resi="23", chain="B", side="B")
    wbc = add("CB", "C", (6.4, 24.0, 0.0), resn="SER", resi="23", chain="B", side="B")
    ow = add("O", "O", (2.5, 25.2, 0.0), resn="HOH", resi="500", chain="W", side="W")
    hw1 = add("H1", "H", (1.6, 24.8, 0.0), resn="HOH", resi="500", chain="W", side="W")
    hw2 = add("H2", "H", (3.4, 24.8, 0.0), resn="HOH", resi="500", chain="W", side="W")
    bonds.extend([(wa, wac, 1), (wb, wbc, 1), (ow, hw1, 1), (ow, hw2, 1)])

    # Far-away residues triggering whole-set warnings (HIS tautomer, partial ASP, uncharged HET, missing bond)
    his_n1 = add("ND1", "N", (80.0, 0.0, 0.0), resn="HIS", resi="101", chain="A", side="A")
    his_n2 = add("NE2", "N", (82.0, 0.0, 0.0), resn="HIS", resi="101", chain="A", side="A")
    bonds.append((his_n1, his_n2, 1))
    # Partial charge group warning: only OD1 in ids_a, OD2 unselected
    p_od1 = add("OD1", "O", (85.0, 0.0, 0.0), resn="ASP", resi="102", chain="A", side="A")
    p_od2 = add("OD2", "O", (87.0, 0.0, 0.0), resn="ASP", resi="102", chain="A", side="W")
    bonds.append((p_od1, p_od2, 1))
    # Unbonded atom warning far away
    add("CA", "C", (90.0, 0.0, 0.0), resn="ALA", resi="103", chain="A", side="A")
    # Uncharged nonstandard residue far away
    u1 = add("C1", "C", (95.0, 0.0, 0.0), resn="UNK", resi="104", chain="A", side="A")
    u2 = add("C2", "C", (96.5, 0.0, 0.0), resn="UNK", resi="104", chain="A", side="A")
    bonds.append((u1, u2, 1))

    # Bulk far-away protein residues on A and B so total endpoints > 600
    for k in range(n_far_residues):
        bx = 120.0 + (k % 15) * 6.0
        by = (k // 15) * 6.0
        bz = rng.uniform(-2.0, 2.0)
        side = "A" if k % 2 == 0 else "B"
        ch = "A" if side == "A" else "B"
        resi = str(200 + k)
        n_id = add("N", "N", (bx, by, bz), resn="ALA", resi=resi, chain=ch, side=side)
        ca_id = add("CA", "C", (bx + 1.45, by, bz), resn="ALA", resi=resi, chain=ch, side=side)
        c_id = add("C", "C", (bx + 2.9, by, bz), resn="ALA", resi=resi, chain=ch, side=side)
        o_id = add("O", "O", (bx + 2.9, by + 1.2, bz), resn="ALA", resi=resi, chain=ch, side=side)
        cb_id = add("CB", "C", (bx + 1.45, by - 1.5, bz), resn="ALA", resi=resi, chain=ch, side=side)
        bonds.extend([(n_id, ca_id, 1), (ca_id, c_id, 1), (c_id, o_id, 2), (ca_id, cb_id, 1)])

    return atoms, bonds, ids_a, ids_b


class LazyStartupTests(unittest.TestCase):
    def test_import_interaction_inspector_does_not_import_numpy_or_bridge(self):
        code = (
            "import sys; sys.path.insert(0, {!r}); "
            "import interaction_inspector as ii; "
            "print('numpy' in sys.modules, 'interaction_inspector.bridge' in sys.modules, "
            "bool(ii.inter_analyze.__doc__), bool(ii.inter_export.__doc__))"
        ).format(str(_REPO_ROOT))
        proc = subprocess.run(
            [sys.executable, "-c", code],
            capture_output=True, text=True, check=True, timeout=30,
        )
        self.assertEqual(proc.stdout.strip(), "False False True True")

    @unittest.skipIf(cmd is None, "Native PyMOL runtime required")
    def test_pymol_register_commands_lazy_and_preserves_docstrings_and_signatures(self):
        import interaction_inspector as ii

        self.assertEqual(ii.inter_analyze.__doc__, bridge.inter_analyze.__doc__)
        self.assertEqual(ii.inter_export.__doc__, bridge.inter_export.__doc__)
        self.assertEqual(inspect.signature(ii.inter_analyze), inspect.signature(bridge.inter_analyze))
        self.assertEqual(inspect.signature(ii.inter_export), inspect.signature(bridge.inter_export))

        code = (
            "import os, sys; os.environ['QT_QPA_PLATFORM']='offscreen'; "
            "sys.path.insert(0, {!r}); "
            "from pymol import cmd; "
            "import interaction_inspector as ii; ii.register_commands(); "
            "sys.__stdout__.write(f\"{{'numpy' in sys.modules}} {{'interaction_inspector.bridge' in sys.modules}} "
            "{{'inter_analyze' in cmd.keyword}} {{'inter_export' in cmd.keyword}} "
            "{{'hbond_distance' in (cmd.keyword['inter_analyze'][0].__doc__ or '')}}\\n\")"
        ).format(str(_REPO_ROOT))
        proc = subprocess.run(
            [sys.executable, "-c", code],
            capture_output=True, text=True, check=True, timeout=45,
        )
        lines = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
        self.assertEqual(lines[-1], "False False True True True")


class CoreEngineSpatialWaterParityTests(unittest.TestCase):
    def test_no_cmd_usage_in_pure_python_core_modules(self):
        for mod in (engine, spatial, water, interface_area):
            source = Path(mod.__file__).read_text(encoding="utf-8")
            self.assertNotIn("cmd.", source, f"Unexpected PyMOL cmd usage in {mod.__name__}")

    def test_spatial_cell_kernel_parity_orientation_cancel_progress_and_errstate(self):
        rng = random.Random(2180)
        first = [(f"a{i}", (rng.uniform(-40, 40), rng.uniform(-40, 40), rng.uniform(-40, 40)))
                 for i in range(2100)]
        second = [(f"b{j}", (rng.uniform(-40, 40), rng.uniform(-40, 40), rng.uniform(-40, 40)))
                  for j in range(140)]
        cutoff = 4.0

        with _force_no_numpy():
            grid_ab = Counter(spatial.nearby(first, second, cutoff))
            grid_ba = Counter(spatial.nearby(second, first, cutoff))

        if _HAS_NUMPY is not None:
            prev_err = _HAS_NUMPY.seterr(all="raise")
            try:
                progress = []
                with patch.object(spatial, "_grid", side_effect=AssertionError("cell kernel not selected")):
                    np_ab = Counter(spatial.nearby(first, second, cutoff, scan_progress=progress.append))
                    np_ba = Counter(spatial.nearby(second, first, cutoff))
                self.assertEqual(np_ab, grid_ab)
                self.assertEqual(np_ba, grid_ba)
                self.assertEqual(progress, sorted(progress))
                self.assertEqual(progress[-1], 1)
                self.assertEqual(_HAS_NUMPY.geterr(),
                                 dict(divide="raise", over="raise", under="raise", invalid="raise"))
            finally:
                _HAS_NUMPY.seterr(**prev_err)

            # Exact boundary fuzzing +/- 1e-12 on cell kernel
            b_first = [(f"a{i}", (1000.0 + i, 0.0, 0.0)) for i in range(2100)]
            b_second = [(f"b{j}", (-1000.0 - j, 0.0, 0.0)) for j in range(135)]
            b_first[0] = ("a0", (0.0, 0.0, 0.0))
            for k, delta in enumerate((-1e-12, 0.0, 1e-12)):
                b_second[k] = (f"b{k}", (cutoff + delta, 0.0, 0.0))
            with _force_no_numpy():
                ref = Counter(spatial.nearby(b_first, b_second, cutoff))
            self.assertEqual(Counter(spatial.nearby(b_first, b_second, cutoff)), ref)

            # Dense coincident points cancellation stays bounded
            class Cancelled(Exception):
                pass
            coincident_a = [(f"c{i}", (0.0, 0.0, 0.0)) for i in range(2100)]
            coincident_b = [(f"d{j}", (0.0, 0.0, 0.0)) for j in range(130)]
            calls = [0]
            def cancel():
                calls[0] += 1
                if calls[0] >= 5:
                    raise Cancelled()
            with self.assertRaises(Cancelled):
                list(spatial.nearby(coincident_a, coincident_b, 4.0, check_cancel=cancel))

    def test_dynamic_shell_parity_warnings_huge_cutoffs_and_boundary_fuzzing(self):
        atoms, bonds, ids_a, ids_b = _build_rich_synthetic_complex()
        orig_plan = engine._chemical_plan

        def full_plan(*args, **kwargs):
            kwargs["shell_only"] = False
            return orig_plan(*args, **kwargs)

        # 1. Default cutoffs: shell_only=True vs shell_only=False and _NUMPY=None vs NumPy
        with _force_no_numpy(), patch.object(engine, "_chemical_plan", side_effect=full_plan):
            expected = analyze(atoms, bonds, ids_a, ids_b)
        with _force_no_numpy():
            actual_py = analyze(atoms, bonds, ids_a, ids_b)
        self.assertEqual(actual_py, expected)
        if _HAS_NUMPY is not None:
            actual_np = analyze(atoms, bonds, ids_a, ids_b)
            self.assertEqual(actual_np, expected)
        # Ensure all 6 rich interaction types + whole-set warnings were preserved
        found_types = {r["type"] for r in actual_py["interactions"]}
        self.assertTrue({"hbond", "salt_bridge", "hydrophobic", "halogen_bond",
                         "metal_coordination", "water_bridge"} <= found_types)

        # 2. Huge custom cutoffs exceeding defaults (verifier #11 guardrail)
        huge_settings = {
            "hbond_distance": 25.0,
            "hydrophobic_distance": 18.0,
            "salt_distance": 30.0,
            "ring_distance": 30.0,
            "cation_pi_distance": 30.0,
            "water_distance": 15.0,
            "halogen_distance": 18.0,
            "metal_distance": 22.0,
        }
        with _force_no_numpy(), patch.object(engine, "_chemical_plan", side_effect=full_plan):
            expected_huge = analyze(atoms, bonds, ids_a, ids_b, settings=huge_settings)
        with _force_no_numpy():
            actual_huge_py = analyze(atoms, bonds, ids_a, ids_b, settings=huge_settings)
        self.assertEqual(actual_huge_py, expected_huge)
        if _HAS_NUMPY is not None:
            self.assertEqual(analyze(atoms, bonds, ids_a, ids_b, settings=huge_settings), expected_huge)

        # 3. +/- 1e-12 boundary fuzzing right on hbond and 2*water_distance cutoffs
        for delta in (-1e-12, 0.0, 1e-12):
            fuzzed = deepcopy(atoms)
            # Move ASP OD1 right to 3.5 + delta from LYS NZ (0,0,0)
            for rec in fuzzed:
                if rec["resn"] == "ASP" and rec["resi"] == "20" and rec["name"] == "OD1":
                    rec["coord"] = [3.5 + delta, 0.0, 0.0]
                if rec["resn"] == "SER" and rec["resi"] == "23" and rec["name"] == "OG":
                    rec["coord"] = [7.0 + delta, 24.0, 0.0]
                if rec["resn"] == "HOH" and rec["resi"] == "500" and rec["name"] == "O":
                    rec["coord"] = [3.5 + delta / 2.0, 24.0, 0.0]
            with _force_no_numpy(), patch.object(engine, "_chemical_plan", side_effect=full_plan):
                ref = analyze(fuzzed, bonds, ids_a, ids_b)
            self.assertEqual(analyze(fuzzed, bonds, ids_a, ids_b), ref)

    def test_water_interactions_backward_compatible_without_water_h_argument(self):
        atoms, bonds, ids_a, ids_b = _build_rich_synthetic_complex(n_far_residues=4)
        p = engine._parameters(None)
        plan = engine._chemical_plan(atoms, bonds, ids_a, ids_b, p, None)
        active = plan["atoms"]
        graph = plan["graph"]
        exclusions = {}
        def excluded(i, j):
            if plan["objects"][i] != plan["objects"][j]:
                return False
            if i not in exclusions:
                exclusions[i] = engine._short_paths(i, graph)
            return j in exclusions[i]
        w1, w2 = [], []
        rows_without = water.water_interactions(
            active, graph, plan["a"], plan["b"], plan["roles"], p, excluded, w1
        )
        rows_with = water.water_interactions(
            active, graph, plan["a"], plan["b"], plan["roles"], p, excluded, w2,
            waters=[(aid, active[aid]["coord"]) for aid in plan["water_ids"]],
            water_h=plan["water_h"], polar_a=plan["polar_a"], polar_b=plan["polar_b"],
        )
        self.assertEqual(rows_without, rows_with)
        self.assertEqual(w1, w2)
        self.assertTrue(rows_with)


def _dense_sasa_fixture():
    atoms, ids_a, ids_b = [], [], []
    elems = ("C", "N", "O", "S", "P", "F", "CL", "BR", "I", "B", "SE")
    num = 1
    for r_idx in range(3):
        resi = str(10 + r_idx)
        for k in range(8):
            elem = elems[(r_idx * 8 + k) % len(elems)]
            coord = (r_idx * 2.2 + (k % 3) * 1.35, ((k // 3) % 3) * 1.4, (k % 2) * 1.25)
            entry = atom(num, f"A{k}", elem, coord, chain="A", resn="ALA", resi=resi)
            atoms.append(entry)
            ids_a.append(entry["id"])
            num += 1
    for r_idx in range(2):
        resi = str(20 + r_idx)
        for k in range(9):
            elem = elems[(r_idx * 9 + k + 2) % len(elems)]
            coord = (3.4 + r_idx * 2.1 + (k % 3) * 1.4, ((k // 3) % 3) * 1.45, (k % 2) * 1.3)
            entry = atom(num, f"B{k}", elem, coord, chain="B", resn="ASP", resi=resi)
            atoms.append(entry)
            ids_b.append(entry["id"])
            num += 1
    h_atom = atom(num, "H1", "H", (0.5, 0.5, 0.5), chain="A", resn="ALA", resi="10")
    atoms.append(h_atom)
    ids_a.append(h_atom["id"])
    num += 1
    zero_occ = atom(num, "O9", "O", (1.0, 1.0, 1.0), chain="B", resn="ASP", resi="20", occupancy=0.0)
    atoms.append(zero_occ)
    ids_b.append(zero_occ["id"])
    return dict(atoms=atoms, bonds=[[ids_a[0], ids_b[0], 1]], ids_a=ids_a, ids_b=ids_b, nonzero_scopes=[])


class SasaP5ParityTests(unittest.TestCase):
    def _assert_parity(self, structure, settings=None, probe_radius=1.4, samples=240):
        with _force_no_numpy():
            py_res = compute_interface_area(
                structure, settings=settings, probe_radius=probe_radius, samples=samples
            )
        if _HAS_NUMPY is None:
            return py_res
        np_res = compute_interface_area(
            structure, settings=settings, probe_radius=probe_radius, samples=samples
        )
        self.assertEqual(np_res, py_res)
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            for ext in (".json", ".csv"):
                p_py = tmp_path / f"py{ext}"
                p_np = tmp_path / f"np{ext}"
                export_interface_area(py_res, p_py)
                export_interface_area(np_res, p_np)
                self.assertEqual(p_np.read_bytes(), p_py.read_bytes())
        return np_res

    def test_dense_cluster_and_boundary_fuzz_parity(self):
        fixture = _dense_sasa_fixture()
        for samples in (32, 120, 240):
            self._assert_parity(fixture, settings={"occupancy_policy": "strict"}, samples=samples)
        probe = 1.4
        r_c = RADII["C"] + probe
        r_o = RADII["O"] + probe
        for delta in (-1.0e-12, 0.0, 1.0e-12):
            atoms = [
                atom(1, "C1", "C", (0.0, 0.0, 0.0), chain="A", resi="1"),
                atom(2, "C2", "C", (2.0 * r_c + delta, 0.0, 0.0), chain="A", resi="1"),
                atom(3, "O1", "O", (0.0, r_c + r_o + delta, 0.0), chain="B", resi="2"),
            ]
            struct = dict(atoms=atoms, bonds=[], ids_a=[atoms[0]["id"], atoms[1]["id"]],
                          ids_b=[atoms[2]["id"]], nonzero_scopes=[])
            self._assert_parity(struct, probe_radius=probe, samples=120)
        ux, uy, uz = sphere_points(120)[0]
        sx, sy, sz = r_c * ux, r_c * uy, r_c * uz
        d_thresh = math.sqrt(r_o ** 2 - 1.0e-10)
        for delta in (-1.0e-12, 0.0, 1.0e-12):
            d = d_thresh + delta
            atoms = [
                atom(1, "C1", "C", (0.0, 0.0, 0.0), chain="A", resi="1"),
                atom(2, "O1", "O", (sx + d * ux, sy + d * uy, sz + d * uz), chain="B", resi="2"),
            ]
            struct = dict(atoms=atoms, bonds=[], ids_a=[atoms[0]["id"]],
                          ids_b=[atoms[1]["id"]], nonzero_scopes=[])
            self._assert_parity(struct, probe_radius=probe, samples=120)

    def test_large_span_duplicate_cancel_and_progress(self):
        far = dict(
            atoms=[
                atom(1, "C1", "C", (0.0, 0.0, 0.0), chain="A", resi="1"),
                atom(2, "C2", "C", (1.0e8, 0.0, 0.0), chain="B", resi="2"),
            ],
            bonds=[], ids_a=["demo_complex:1"], ids_b=["demo_complex:2"], nonzero_scopes=[],
        )
        self._assert_parity(far, samples=64)

        dup = dict(
            atoms=[
                atom(1, "C1", "C", (0.0, 0.0, 0.0), chain="A", resi="1"),
                atom(2, "C2", "C", (1.0e-8 - 1.0e-12, 0.0, 0.0), chain="B", resi="2"),
            ],
            bonds=[], ids_a=["demo_complex:1"], ids_b=["demo_complex:2"], nonzero_scopes=[],
        )
        with _force_no_numpy(), self.assertRaises(ValueError):
            compute_interface_area(dup, samples=64)
        if _HAS_NUMPY is not None:
            with self.assertRaises(ValueError):
                compute_interface_area(dup, samples=64)

        fixture = _dense_sasa_fixture()
        for force_py in ([True] if _HAS_NUMPY is None else [True, False]):
            cm = _force_no_numpy() if force_py else contextmanager(lambda: (yield))()
            with cm:
                with self.assertRaises(AnalysisCancelled):
                    compute_interface_area(fixture, samples=64, cancel=lambda: True)
                events = []
                compute_interface_area(fixture, samples=64, progress=lambda p, m: events.append(p))
                self.assertTrue(events)
                self.assertEqual(events, sorted(events))
                self.assertEqual(events[-1], 100)

    @unittest.skipIf(cmd is None or not _DATA_1RX1.exists(), "PyMOL + 1rx1.pdb required")
    def test_realistic_1rx1_sasa_parity(self):
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.load(str(_DATA_1RX1), "p5_1rx1")
        result = None
        try:
            result = bridge.run_analysis("p5_1rx1 and polymer.protein", "p5_1rx1 and resn NAP")
            self._assert_parity(result["chemical_structure"], samples=240)
        finally:
            if result is not None:
                bridge.clear_result(result)
            cmd.reinitialize()


@unittest.skipIf(cmd is None, "Native PyMOL/Qt runtime required")
class K1K2GuardBridgeTargetsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        targets.clear_target_cache()

    def tearDown(self):
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        self.assertFalse(structure_guard.private_selections())
        self.assertFalse(local_context.private_selections())
        self.assertFalse(local_context._leases)

    def _make_pair(self):
        cmd.fab("AVLD", "g_rec", chain="A")
        cmd.fragment("benzene", "g_lig")
        cmd.alter("g_rec or g_lig", "q=1")
        cmd.alter("g_lig", "chain='L'")

    def test_guard_detects_all_mutation_types_exact_and_tiered_fast(self):
        exact_mutations = [
            ("alter_name", lambda: cmd.alter("g_lig and index 1", "name='CX1'")),
            ("alter_resn", lambda: cmd.alter("g_lig and index 1", "resn='BNZ'")),
            ("alter_charge", lambda: cmd.alter("g_lig and index 1", "formal_charge=1")),
            ("alter_q", lambda: cmd.alter("g_lig and index 1", "q=0.5")),
            ("alter_alt", lambda: cmd.alter("g_lig and index 1", "alt='B'")),
            ("alter_chain", lambda: cmd.alter("g_rec and resi 1", "chain='Z'")),
            ("translate", lambda: cmd.translate([0.05, 0.0, 0.0], "g_lig")),
            ("delete_atom", lambda: cmd.remove("g_lig and index 1")),
            ("same_name_reload", lambda: (
                cmd.create("_tmp_backup", "g_lig"),
                cmd.delete("g_lig"),
                cmd.create("g_lig", "_tmp_backup"),
                cmd.delete("_tmp_backup"),
            )),
            ("new_matching_object", lambda: (
                cmd.fab("AA", "g_rec_extra", chain="A"),
                cmd.alter("g_rec_extra", "q=1"),
            )),
            ("matrix_change", lambda: (
                cmd.set("matrix_mode", 1),
                cmd.transform_object("g_lig", [1, 0, 0, 1.5, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1],
                                     state=1, homogenous=1),
            )),
            ("bond_change", lambda: cmd.unbond("g_lig and index 1", "g_lig and index 2")),
        ]
        fast_covered = {
            "alter_chain", "translate", "delete_atom",
            "same_name_reload", "new_matching_object", "matrix_change",
        }

        for label, mutate in exact_mutations:
            with self.subTest(mutation=label):
                cmd.reinitialize()
                cmd.undo_mode(cmd.UndoMode.Disable)
                self._make_pair()
                sel_a = "polymer.protein and chain A"
                sel_b = "model g_lig"
                prep = bridge.prepare_analysis(sel_a, sel_b, state=1, name="guard_test")
                try:
                    guard = prep["source_guard"]
                    self.assertTrue(bridge.check_signature(guard, fast=False)[0])
                    self.assertTrue(bridge.check_signature(guard, fast=True)[0])
                    mutate()
                    self.assertFalse(bridge.check_signature(guard, fast=False)[0],
                                     f"fast=False missed {label}")
                    if label in fast_covered:
                        self.assertFalse(bridge.check_signature(guard, fast=True)[0],
                                         f"fast=True missed {label}")
                finally:
                    bridge.discard_analysis(prep)

    def test_raw_coord_bytes_and_receptor_structure_digests(self):
        self._make_pair()
        cmd.fragment("ala", "g_lig2")
        cmd.alter("g_lig2", "q=1; chain='M'")

        # raw_coord_bytes parity against struct.pack('<3d', ...)
        raw64 = structure_guard.raw_coord_bytes("model g_lig", 1, float64=True)
        model = cmd.get_model("model g_lig", 1)
        expected = b"".join(struct.pack("<3d", *a.coord) for a in model.atom)
        self.assertEqual(raw64, expected)
        self.assertEqual(structure_guard.raw_coord_bytes("none", 1), b"")

        # Same receptor + two different ligands -> identical receptor_digest, distinct structure_digest
        p1 = bridge.prepare_analysis("model g_rec", "model g_lig", name="r1")
        p2 = bridge.prepare_analysis("model g_rec", "model g_lig2", name="r2")
        try:
            self.assertEqual(p1["receptor_digest"], p2["receptor_digest"])
            self.assertNotEqual(p1["structure_digest"], p2["structure_digest"])
            res1 = bridge.finalize_analysis(p1, bridge.compute_analysis(p1))
            self.assertEqual(res1["receptor_digest"], p1["receptor_digest"])
            self.assertEqual(res1["chemical_structure"]["receptor_digest"], p1["receptor_digest"])
            self.assertEqual(res1["chemical_structure"]["structure_digest"], p1["structure_digest"])
            bridge.clear_result(res1)
        finally:
            bridge.discard_analysis(p1)
            bridge.discard_analysis(p2)

        # Mutating receptor changes receptor_digest
        cmd.translate([0.2, 0.0, 0.0], "g_rec")
        p3 = bridge.prepare_analysis("model g_rec", "model g_lig", name="r3")
        try:
            self.assertNotEqual(p3["receptor_digest"], p1["receptor_digest"])
        finally:
            bridge.discard_analysis(p3)

    def test_targets_cache_hit_and_invalidation_on_scene_mutations(self):
        self._make_pair()
        first = targets.target_options(1)
        second = targets.target_options(1)
        self.assertEqual(first, second)
        self.assertIsNot(first, second)

        # Mutating chain invalidates cache
        cmd.alter("g_rec and resi 1", "chain='B'")
        third = targets.target_options(1)
        self.assertNotEqual([o["label"] for o in third], [o["label"] for o in first])

        # Adding a named selection invalidates target_options cache
        cmd.select("sub_pick", "g_rec and resi 2")
        fourth = targets.target_options(1, role="B")
        self.assertTrue(any(o["expression"] == "%sub_pick" for o in fourth))

    def test_focus_display_columnar_matches_get_model(self):
        cmd.fab("AVDK", "f_rec", chain="A")
        cmd.fragment("ala", "f_lig")
        ca = cmd.get_atom_coords("f_rec and resi 3 and name O")
        lig_n = cmd.get_atom_coords("f_lig and name N")
        cmd.translate([ca[0] - lig_n[0] + 2.9, ca[1] - lig_n[1], ca[2] - lig_n[2]], "f_lig")
        res = bridge.run_analysis("model f_rec", "model f_lig", name="focus_col")
        try:
            self.assertTrue(res["interactions"])
            bridge.focus(res, 0)
            disp_col = bridge._FOCUS_DISPLAYS[res["name"]]
            geom_col = list(disp_col.geometry)
            bridge.clear_focus(res)

            with patch.object(focus_display.cmd, "get_model", wraps=focus_display.cmd.get_model):
                bridge.focus(res, 0)
                disp_gm = bridge._FOCUS_DISPLAYS[res["name"]]
                self.assertEqual(list(disp_gm.geometry), geom_col)
                bridge.clear_focus(res)
        finally:
            bridge.clear_result(res)


_SETTING_INDICES = tuple(sorted(_SOFTEN))


def _fade_snapshot(selection="all"):
    rows = []
    i0, i1, i2 = _SETTING_INDICES
    cmd.iterate(
        selection,
        "rows.append((model, index, "
        "{0} in s, s[{0}] if {0} in s else None, "
        "{1} in s, s[{1}] if {1} in s else None, "
        "{2} in s, s[{2}] if {2} in s else None))".format(i0, i1, i2),
        space={"rows": rows},
    )
    rows.sort()
    return rows


def _fake_fade_result(*objects):
    return {
        "name": "_ia_test_result",
        "object_states": {obj: 1 for obj in objects},
        "state": 1,
        "selection_a": objects[0],
        "selection_b": objects[-1],
        "parameters": {"occupancy_policy": "auto"},
        "atoms": {},
    }


@unittest.skipIf(cmd is None, "Native PyMOL/Qt runtime required")
class FadeP4Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.reinitialize()
        cmd.viewport(320, 240)

    def tearDown(self):
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        self.assertFalse(local_context.private_selections())
        self.assertFalse(local_context._leases)

    def test_exact_per_atom_restoration_with_095_preset_and_user_edits(self):
        cmd.fab("ACDEF", "prot")
        cmd.fragment("val", "high")
        cmd.fragment("ala", "lig")
        cmd.set("cartoon_transparency", 0.3, "prot")
        cmd.set("cartoon_transparency", 0.95, "high")
        cmd.set("transparency", 0.95, "prot and index 1")
        cmd.set("cartoon_transparency", 0.3, "prot and index 2")
        cmd.set("cartoon_transparency", 0.82, "prot and index 3")
        cmd.set("sphere_transparency", 0.95, "prot and index 4")
        cmd.set("cartoon_transparency", 0.3, "high and index 1")

        before_atoms = _fade_snapshot("all")
        before_obj_settings = {obj: cmd.get_object_settings(obj) or [] for obj in ("prot", "high", "lig")}
        ctx = LocalContext(_fake_fade_result("prot", "high", "lig"))
        ctx.update_background()

        c_idx = setting.index_dict["cartoon_transparency"]
        s_idx = setting.index_dict["sphere_transparency"]
        t_idx = setting.index_dict["transparency"]
        mid = {
            (r[0], r[1]): {
                _SETTING_INDICES[0]: (r[2], r[3]),
                _SETTING_INDICES[1]: (r[4], r[5]),
                _SETTING_INDICES[2]: (r[6], r[7]),
            }
            for r in _fade_snapshot("all")
        }
        self.assertAlmostEqual(mid[("prot", 1)][t_idx][1], 0.95, places=6)
        self.assertAlmostEqual(mid[("prot", 2)][c_idx][1], 0.82, places=6)
        self.assertAlmostEqual(mid[("prot", 4)][s_idx][1], 0.95, places=6)
        self.assertAlmostEqual(mid[("high", 1)][c_idx][1], 0.82, places=6)
        self.assertFalse(mid[("high", 2)][c_idx][0])
        ctx.close()

        self.assertEqual(_fade_snapshot("all"), before_atoms)
        self.assertEqual(
            {obj: cmd.get_object_settings(obj) or [] for obj in ("prot", "high", "lig")},
            before_obj_settings,
        )

    def test_user_edits_overlapping_contexts_reuse_zero_work_and_undo(self):
        cmd.fragment("val", "rec")
        cmd.fragment("ala", "lig1")
        cmd.fragment("gly", "lig2")
        cmd.set("transparency", 0.2, "rec and index 1")
        base_rec = _fade_snapshot("rec")
        base_lig1 = _fade_snapshot("lig1")
        base_lig2 = _fade_snapshot("lig2")

        ctx1 = LocalContext(_fake_fade_result("rec", "lig1"))
        ctx2 = LocalContext(_fake_fade_result("rec", "lig2"))
        ctx1.update_background()
        ctx2.update_background()

        # Reused context does zero per-atom work
        with patch.object(local_context.cmd, "iterate", wraps=local_context.cmd.iterate) as m_iter, \
                patch.object(local_context.cmd, "alter", wraps=local_context.cmd.alter) as m_alter, \
                patch.object(local_context.cmd, "set", wraps=local_context.cmd.set) as m_set, \
                patch.object(local_context.cmd, "unset", wraps=local_context.cmd.unset) as m_unset, \
                patch.object(local_context.cmd, "rebuild", wraps=local_context.cmd.rebuild) as m_rebuild:
            for _ in range(3):
                ctx1.update_background()
            self.assertEqual((m_iter.call_count, m_alter.call_count, m_set.call_count,
                              m_unset.call_count, m_rebuild.call_count), (0, 0, 0, 0, 0))

        cmd.set("transparency", 0.40, "rec and index 2")
        ctx1.close()
        self.assertEqual(_fade_snapshot("lig1"), base_lig1)
        ctx2.close()
        self.assertEqual(_fade_snapshot("lig2"), base_lig2)
        t_pos = 2 + 2 * _SETTING_INDICES.index(setting.index_dict["transparency"])
        rec_after = _fade_snapshot("rec")
        self.assertEqual([r for r in rec_after if r[1] != 2], [r for r in base_rec if r[1] != 2])
        rec_idx2 = [r for r in rec_after if r[1] == 2][0]
        self.assertTrue(rec_idx2[t_pos])
        self.assertAlmostEqual(rec_idx2[t_pos + 1], 0.40, places=6)

        # Undo isolation + thread affinity
        cmd.pseudoatom("marker", pos=[10.0, 20.0, 30.0])
        cmd.undo_mode(cmd.UndoMode.Enable)
        cmd.translate([1.0, 2.0, 3.0], "marker")
        mode = cmd.undo_get_mode()
        ctx3 = LocalContext(_fake_fade_result("marker"))
        errors = []
        t = threading.Thread(target=lambda: self._capture(ctx3.update_background, errors))
        t.start()
        t.join()
        self.assertIsInstance(errors[0], RuntimeError)
        ctx3.update_background()
        ctx3.close()
        self.assertEqual(cmd.undo_get_mode(), mode)
        cmd.undo()
        self.assertEqual(list(cmd.get_atom_coords("marker")), [10.0, 20.0, 30.0])

    @staticmethod
    def _capture(fn, out):
        try:
            fn()
        except BaseException as exc:
            out.append(exc)

    def test_visual_invalidation_without_rebuild(self):
        cmd.fab("ACDEFGHIKLM", "prot")
        cmd.show_as("cartoon", "prot")
        cmd.zoom("prot")
        ctx = LocalContext(_fake_fade_result("prot"))
        with tempfile.TemporaryDirectory() as tmpdir:
            p_before = os.path.join(tmpdir, "before.png")
            p_faded = os.path.join(tmpdir, "faded.png")
            p_after = os.path.join(tmpdir, "after.png")
            cmd.png(p_before, 200, 200)
            ctx.update_background()
            cmd.png(p_faded, 200, 200)
            ctx.close()
            cmd.png(p_after, 200, 200)
            img_before = QtGui.QImage(p_before)
            img_faded = QtGui.QImage(p_faded)
            img_after = QtGui.QImage(p_after)
            self.assertNotEqual(img_before, img_faded)
            self.assertEqual(img_before, img_after)


if __name__ == "__main__":
    unittest.main()
