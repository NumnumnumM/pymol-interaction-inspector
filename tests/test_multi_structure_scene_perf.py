"""Regression, parity, and call-count tests for multi-structure scene/bridge/stage perf."""

from contextlib import ExitStack
import os
from time import monotonic
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

from interaction_inspector.workspaces import SourceVisibility

try:
    from pymol import cgo, cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge, residue_scene, structure_guard
    from interaction_inspector.interface_area_dialog import InterfaceAreaDialog
    from interaction_inspector.stage_controls import EnsembleHotspotController
    from interaction_inspector.theme import PluginTheme
    HAS_PYMOL = True
except ImportError:
    cmd = None
    QtWidgets = None
    HAS_PYMOL = False


class _FakeCmd:
    def __init__(self, types, enabled=None, with_get_names_of_type=False):
        self._types = dict(types)
        self._enabled = set(enabled or ())
        self.get_names_calls = 0
        self.get_type_calls = 0
        self.get_names_of_type_calls = 0
        if with_get_names_of_type:
            self.get_names_of_type = self._get_names_of_type

    def get_names(self, kind="all", enabled_only=0):
        self.get_names_calls += 1
        names = list(self._types)
        if enabled_only:
            return [n for n in names if n in self._enabled]
        return names

    def get_type(self, name):
        self.get_type_calls += 1
        return self._types.get(name, "")

    def _get_names_of_type(self, kind, public=1):
        self.get_names_of_type_calls += 1
        return [
            n for n, t in self._types.items()
            if t == kind and (not public or not n.startswith("_"))
        ]


class PureMultiStructureScenePerfTests(unittest.TestCase):
    def test_source_visibility_fallback_with_mock_cmd(self):
        types = {
            "rec_a": "object:molecule",
            "_user_mol": "object:molecule",
            "ia_result": "object:group",
            "ia_result_hbond": "object:cgo",
        }
        for with_helper in (False, True):
            with self.subTest(with_helper=with_helper):
                fake = _FakeCmd(types, enabled={"rec_a"}, with_get_names_of_type=with_helper)
                vis = SourceVisibility(fake)
                self.assertEqual(vis.molecular_objects(), {"rec_a", "_user_mol"})
                # Non-native get_names always uses the safe get_names + get_type fallback.
                self.assertEqual(fake.get_names_calls, 1)
                self.assertEqual(fake.get_type_calls, len(types))
                self.assertEqual(fake.get_names_of_type_calls, 0)


@unittest.skipIf(not HAS_PYMOL, "Native PyMOL/Qt runtime required")
class NativeMultiStructureScenePerfTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.viewport(640, 480)
        self._dialogs = []

    def tearDown(self):
        for dlg in self._dialogs:
            try:
                dlg.close()
                dlg.deleteLater()
            except Exception:
                pass
        for _ in range(4):
            self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        self.assertFalse(structure_guard.private_selections())
        self.assertFalse(residue_scene.private_selections())
        self.assertFalse([n for n in cmd.get_names("selections")
                          if n.startswith(("_ia_context", "_ia_water"))])
        cmd.reinitialize()

    def test_static_objects_and_selection_snapshot_fast_paths_and_parity(self):
        for idx in range(8):
            cmd.fab("AA", f"static_{idx:02d}", chain="A")
        cmd.fab("AA", "cpx-hyphen", chain="A")
        cmd.fab("AA", "cpx.dot", chain="A")
        cmd.fab("AA", "_user_hidden", chain="A")
        cmd.fab("AA", "empty_removed", chain="A")
        cmd.remove("empty_removed")
        cmd.fab("AA", "traj_obj", chain="A")
        cmd.create("traj_obj", "traj_obj", 1, 2)
        cmd.fragment("val", "d_s1")
        cmd.fragment("ala", "d_s2")
        cmd.create("disc_obj", "d_s1", 1, 1, discrete=1)
        cmd.create("disc_obj", "d_s2", 1, 2, discrete=1)
        cmd.delete("d_s1 or d_s2")
        cmd.load_cgo([cgo.STOP], "marker_cgo")
        cmd.group("marker_grp", "marker_cgo")

        self.assertEqual(bridge._static_objects(1), "")

        with patch.object(bridge.cmd, "get_names_of_type", wraps=bridge.cmd.get_names_of_type) as m_type, \
                patch.object(bridge.cmd, "get_object_list", wraps=bridge.cmd.get_object_list) as m_list, \
                patch.object(bridge.cmd, "count_states", wraps=bridge.cmd.count_states) as m_cnt:
            # Patching get_object_list forces fallback; test native path separately first.
            fallback_static = bridge._static_objects(2)
            self.assertEqual(m_type.call_count, 0)
            self.assertEqual(m_list.call_count, 1)
            self.assertGreater(m_cnt.call_count, 0)

        with patch.object(bridge.cmd, "get_names_of_type", wraps=bridge.cmd.get_names_of_type) as m_type, \
                patch.object(bridge.cmd, "count_states", wraps=bridge.cmd.count_states) as m_cnt:
            fast_static = bridge._static_objects(2)
            self.assertEqual(m_type.call_count, 1)
            self.assertEqual(m_type.call_args.args, ("object:molecule",))
            self.assertEqual(m_type.call_args.kwargs, {"public": 0})
            for call in m_cnt.call_args_list:
                self.assertNotIn("model ", call.args[0])
            # All real static molecules (including hyphen, dot, _user_hidden) are present;
            # 2-state trajectory/discrete objects and CGO/group are excluded.
            self.assertIn('model "cpx-hyphen"', fast_static)
            self.assertIn('model "cpx.dot"', fast_static)
            self.assertIn('model "_user_hidden"', fast_static)
            self.assertNotIn('model "traj_obj"', fast_static)
            self.assertNotIn('model "disc_obj"', fast_static)
            self.assertNotIn("marker_cgo", fast_static)
            self.assertNotIn("marker_grp", fast_static)

        # Even with empty_removed present in fast_static, _selection_snapshot recovers cleanly
        # and returns exact atom sets for static, _-prefixed, and discrete objects at state 2.
        for expr in ('model "_user_hidden"', 'model "cpx-hyphen"', 'model "disc_obj"'):
            with ExitStack() as stack:
                _, ids_fast = bridge._selection_snapshot(expr, 2, fast_static, stack)
            with ExitStack() as stack:
                _, ids_fallback = bridge._selection_snapshot(expr, 2, fallback_static, stack)
            self.assertEqual(ids_fast, ids_fallback)
            self.assertTrue(ids_fast)

        # Non-plain names fall back to model "..." in _safe_count_states.
        with patch.object(bridge.cmd, "count_states", return_value=2) as m_cnt:
            self.assertEqual(bridge._safe_count_states("weird name+1"), 2)
            self.assertEqual(m_cnt.call_args.args[0], 'model "weird name+1"')

    def test_fast_state_digest_uses_bare_count_states_and_detects_edits(self):
        cmd.fab("AVLD", "rec-01", chain="A")
        cmd.fragment("benzene", "lig.01")
        cmd.alter("rec-01 or lig.01", "q=1")
        cmd.create("lig.01", "lig.01", 1, 2)
        cmd.translate([0.5, 0.0, 0.0], "lig.01", state=2)
        for idx in range(5):
            cmd.fab("AA", f"extra_{idx}", chain="A")

        prep = bridge.prepare_analysis('model "rec-01"', 'model "lig.01"', state=2, name="fast_guard")
        try:
            guard = prep["source_guard"]
            with patch.object(structure_guard.cmd, "count_states", wraps=structure_guard.cmd.count_states) as m_cnt:
                ok, reason = structure_guard.check_signature(guard, fast=True)
                self.assertTrue(ok, reason)
                self.assertGreater(m_cnt.call_count, 0)
                for call in m_cnt.call_args_list:
                    self.assertNotIn("model ", call.args[0])
            cmd.translate([0.2, 0.0, 0.0], "lig.01", state=2)
            self.assertFalse(structure_guard.check_signature(guard, fast=True)[0])
        finally:
            bridge.discard_analysis(prep)

    def test_water_context_single_pass_single_object_unwrapped_and_undo_hygiene(self):
        # 1. Single-object complex with waters (plus bystander objects).
        cmd.fab("AVDK", "cpx_w", chain="A")
        cmd.pseudoatom("cpx_w", name="O1", elem="O", resn="LIG", resi="1", chain="B", pos=[2.8, 0.0, 0.0])
        cmd.pseudoatom("cpx_w", name="C1", elem="C", resn="LIG", resi="1", chain="B", pos=[4.1, 0.0, 0.0])
        cmd.bond("cpx_w and chain B and name O1", "cpx_w and chain B and name C1")
        cmd.pseudoatom("cpx_w", name="O", elem="O", resn="HOH", resi="501", chain="W", pos=[1.4, 2.0, 0.0])
        cmd.pseudoatom("cpx_w", name="H1", elem="H", resn="HOH", resi="501", chain="W", pos=[0.9, 1.3, 0.0])
        cmd.bond("cpx_w and resi 501 and name O", "cpx_w and resi 501 and name H1")
        cmd.alter("cpx_w", "q=1")
        for idx in range(5):
            cmd.fab("AA", f"bystander_{idx}", chain="A")

        # Verify Undo preservation around _read_structure + _live_binary_digest.
        cmd.pseudoatom("undo_marker", pos=[10.0, 20.0, 30.0])
        cmd.undo_mode(cmd.UndoMode.Enable)
        cmd.translate([1.0, 2.0, 3.0], "undo_marker")
        mode_before = cmd.undo_get_mode()
        sels_before = set(cmd.get_names("selections"))

        sel_a = 'model "cpx_w" and chain "A"'
        sel_b = 'model "cpx_w" and chain "B"'
        with patch.object(bridge.cmd, "select", wraps=bridge.cmd.select) as m_sel, \
                patch.object(bridge.cmd, "index", wraps=bridge.cmd.index) as m_idx, \
                patch.object(bridge, "_NATIVE_GET_COORDS", wraps=bridge._NATIVE_GET_COORDS) as m_coords:
            structure = bridge._read_structure(sel_a, sel_b, 1)
            # Water byres is evaluated once (into _ia_water), never re-parsed in cmd.index.
            water_byres_selects = [
                call.args[1] for call in m_sel.call_args_list
                if str(call.args[0]).startswith("_ia_water") and "byres" in str(call.args[1])
            ]
            self.assertEqual(len(water_byres_selects), 1)
            for call in m_idx.call_args_list:
                self.assertNotIn("byres", str(call.args[0]))
            # Single context object skips redundant 'model "cpx_w" and' wrapper.
            self.assertEqual(m_coords.call_count, 1)
            self.assertTrue(str(m_coords.call_args.args[0]).startswith("%_ia_context"))
            self.assertNotIn("model ", str(m_coords.call_args.args[0]))

        self.assertEqual(set(cmd.get_names("selections")), sels_before)
        self.assertEqual(
            bridge._live_binary_digest(sel_a, sel_b, 1),
            structure_guard._binary_digest(structure),
        )
        self.assertEqual(set(cmd.get_names("selections")), sels_before)
        self.assertEqual(cmd.undo_get_mode(), mode_before)
        cmd.undo()
        self.assertEqual(list(cmd.get_atom_coords("undo_marker")), [10.0, 20.0, 30.0])
        cmd.undo_mode(cmd.UndoMode.Disable)

        # 2. Zero-water complex skips _ia_water selection completely.
        cmd.fab("AVD", "dry_cpx", chain="A")
        cmd.pseudoatom("dry_cpx", name="O1", elem="O", resn="LIG", resi="1", chain="B", pos=[2.8, 0.0, 0.0])
        cmd.alter("dry_cpx", "q=1")
        with patch.object(bridge.cmd, "select", wraps=bridge.cmd.select) as m_sel:
            dry_struct = bridge._read_structure('model "dry_cpx" and chain "A"', 'model "dry_cpx" and chain "B"', 1)
            self.assertFalse([
                call for call in m_sel.call_args_list
                if str(call.args[0]).startswith("_ia_water") and not str(call.args[0]).startswith("_ia_water_seed")
            ])
        self.assertEqual(
            bridge._live_binary_digest('model "dry_cpx" and chain "A"', 'model "dry_cpx" and chain "B"', 1),
            structure_guard._binary_digest(dry_struct),
        )

        # 3. Multi-object complex with explicit water_selection keeps model wrapper and exact flags.
        cmd.fab("AVD", "rec_m", chain="A")
        cmd.fragment("benzene", "lig_m")
        cmd.pseudoatom("wat_m", name="O", elem="O", resn="HOH", resi="701", pos=[0.0, 0.0, 0.0])
        cmd.pseudoatom("lig_m", name="OW", elem="O", resn="HOH", resi="702", pos=[1.0, 0.0, 0.0])
        cmd.bond("lig_m and index 1", "lig_m and resi 702")
        cmd.alter("rec_m or lig_m or wat_m", "q=1")
        with patch.object(bridge, "_NATIVE_GET_COORDS", wraps=bridge._NATIVE_GET_COORDS) as m_coords:
            multi = bridge._read_structure("rec_m", "lig_m and index 1", 1, water_selection="wat_m and resi 701")
            self.assertGreaterEqual(m_coords.call_count, 2)
            for call in m_coords.call_args_list:
                self.assertIn("model ", str(call.args[0]))
        waters_by_resi = {a["resi"]: a for a in multi[0] if a["resn"] == "HOH"}
        self.assertTrue(waters_by_resi["701"]["bridge_water"])
        self.assertTrue(waters_by_resi["701"]["water_scope_selected"])
        self.assertFalse(waters_by_resi["702"]["bridge_water"])
        self.assertEqual(
            bridge._live_binary_digest("rec_m", "lig_m and index 1", 1, water_selection="wat_m and resi 701"),
            structure_guard._binary_digest(multi),
        )

    def test_source_visibility_native_fast_path_and_patched_fallback(self):
        cmd.fab("AA", "mol_a", chain="A")
        cmd.fab("AA", "_mol_private_user", chain="A")
        cmd.load_cgo([cgo.STOP], "cgo_item")
        cmd.group("grp_item", "cgo_item")

        vis = SourceVisibility(cmd)
        expected = {"mol_a", "_mol_private_user"}

        with patch.object(cmd, "get_names_of_type", wraps=cmd.get_names_of_type) as m_by_type:
            found = vis.molecular_objects()
            self.assertEqual(found, expected)
            self.assertEqual(m_by_type.call_count, 1)
            self.assertEqual(m_by_type.call_args.args, ("object:molecule",))
            self.assertEqual(m_by_type.call_args.kwargs, {"public": 0})

        with patch.object(cmd, "get_names", wraps=cmd.get_names) as m_names, \
                patch.object(cmd, "get_names_of_type", wraps=cmd.get_names_of_type) as m_by_type:
            found_fb = vis.molecular_objects()
            self.assertEqual(found_fb, expected)
            self.assertEqual(m_by_type.call_count, 0)
            self.assertEqual(m_names.call_count, 1)

    def test_ensemble_hotspot_batched_alter_single_and_multi_object_isolation(self):
        # 1. Single receptor with 16 residues + blank chain vs chain A + blank segi vs S1 + uncontacted.
        for resi in range(1, 13):
            cmd.pseudoatom("hs_rec", name="CA", elem="C", resn="ALA", resi=str(resi),
                           chain="A", segi="", pos=[resi * 2.0, 0.0, 0.0])
        cmd.pseudoatom("hs_rec", name="CA", elem="C", resn="ALA", resi="10",
                       chain="", segi="", pos=[20.0, 4.0, 0.0])
        cmd.pseudoatom("hs_rec", name="CA", elem="C", resn="ALA", resi="10",
                       chain="A", segi="S1", pos=[20.0, 8.0, 0.0])
        cmd.pseudoatom("hs_rec", name="CA", elem="C", resn="GLY", resi="99",
                       chain="A", segi="", pos=[40.0, 0.0, 0.0])
        cmd.alter("hs_rec", "b=5.5")

        rows = [
            {"a_residue": ("hs_rec", "-", "A", str(resi), "ALA"), "frequency": resi / 12.0}
            for resi in range(1, 13)
        ] + [
            {"a_residue": ("hs_rec", "", "", "10", "ALA"), "frequency": 0.15},
            {"a_residue": ("hs_rec", "S1", "A", "10", "ALA"), "frequency": 0.65},
        ]
        ctrl = EnsembleHotspotController()
        self.addCleanup(ctrl.clear)

        with patch.object(cmd, "alter", wraps=cmd.alter) as m_alter:
            copy_name, n_mapped = ctrl.map_hotspots(rows, "hs_rec", state=1, zoom=False)
            self.assertEqual(n_mapped, 14)
            # Single batched B-factor cmd.alter for the entire copy object (not 1 + 14 calls).
            bfactor_alters = [c for c in m_alter.call_args_list if "b =" in str(c.args[1])]
            self.assertEqual(len(bfactor_alters), 1)

        got = {}
        cmd.iterate(f'model "{copy_name}"', "got[(segi, chain, resi, resn)] = round(b, 2)", space={"got": got})
        self.assertAlmostEqual(got[("", "A", "10", "ALA")], round(10 / 12.0 * 100.0, 2), places=2)
        self.assertAlmostEqual(got[("", "", "10", "ALA")], 15.0, places=2)
        self.assertAlmostEqual(got[("S1", "A", "10", "ALA")], 65.0, places=2)
        self.assertAlmostEqual(got[("", "A", "99", "GLY")], 0.0, places=2)
        # Original receptor B-factors strictly untouched.
        orig_b = []
        cmd.iterate("hs_rec", "orig_b.append(b)", space={"orig_b": orig_b})
        self.assertTrue(all(abs(val - 5.5) < 1e-4 for val in orig_b))
        ctrl.clear()

        # 2. Multi-object receptor (2 objects sharing chain A resi 10) + empty-resn fallback.
        cmd.pseudoatom("hs_r1", name="CA", elem="C", resn="ALA", resi="10", chain="A", segi="", pos=[0, 0, 0])
        cmd.pseudoatom("hs_r1", name="CA", elem="C", resn="VAL", resi="11", chain="A", segi="", pos=[3, 0, 0])
        cmd.pseudoatom("hs_r2", name="CA", elem="C", resn="ALA", resi="10", chain="A", segi="", pos=[6, 0, 0])
        rows_multi = [
            {"a_residue": ("hs_r1", "", "A", "10", "ALA"), "frequency": 0.90},
            {"a_residue": ("hs_r1", "", "A", "11", ""), "frequency": 0.45},
            {"a_residue": ("hs_r2", "", "A", "10", "ALA"), "frequency": 0.30},
        ]
        with patch.object(cmd, "alter", wraps=cmd.alter) as m_alter:
            ctrl.map_hotspots(rows_multi, "hs_r1 or hs_r2", state=1, zoom=False)
            # Exactly one batched B-factor cmd.alter per receptor copy object.
            bfactor_alters = [c for c in m_alter.call_args_list if "b =" in str(c.args[1])]
            self.assertEqual(len(bfactor_alters), 2)
        self.assertEqual(len(ctrl._objects), 2)
        mapped = {}
        for copy_obj in ctrl._objects:
            vals = {}
            cmd.iterate(f'model "{copy_obj}"', "vals[(resi, resn)] = round(b, 2)", space={"vals": vals})
            mapped[copy_obj] = vals
        b_resi10 = sorted(v[("10", "ALA")] for v in mapped.values())
        self.assertEqual(b_resi10, [30.0, 90.0])
        val11 = [v[("11", "VAL")] for v in mapped.values() if ("11", "VAL") in v]
        self.assertEqual(val11, [45.0])
        ctrl.clear()

    def test_interface_area_map_surface_batches_color_buckets_with_exact_parity(self):
        # Build a 14-residue receptor + parallel 12-residue partner so >12 residues are buried.
        cmd.fab("AVDKLYFGHISTNP", "sasa_rec", chain="A")
        cmd.fab("AVDKLYFGHIST", "sasa_lig", chain="B")
        cmd.translate([0.0, 0.0, 3.6], "sasa_lig")
        cmd.alter("sasa_rec or sasa_lig", "q=1.0; b=12.0")

        res = bridge.run_analysis('model "sasa_rec"', 'model "sasa_lig"', name="sasa_batch_test")
        dlg = InterfaceAreaDialog(result=res, theme=PluginTheme("#333333"))
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self._dialogs.append(dlg)
        dlg.show()
        dlg.samples.setCurrentIndex(0)
        dlg.run()
        deadline = monotonic() + 15.0
        while dlg._job is not None and monotonic() < deadline:
            self.app.processEvents()
        self.assertIsNone(dlg._job)
        self.assertIsNotNone(dlg.area_result, dlg.message.text())

        buried_rows = [r for r in dlg._rows if r["buried_sasa"] > 0]
        self.assertGreater(len(buried_rows), 5)

        cmd.pseudoatom("sasa_undo_marker", pos=[50.0, 50.0, 50.0])
        cmd.undo_mode(cmd.UndoMode.Enable)
        cmd.translate([1.0, 0.0, 0.0], "sasa_undo_marker")
        mode_before = cmd.undo_get_mode()

        with patch.object(cmd, "color", wraps=cmd.color) as m_color:
            dlg.map_surface()
            # 1 base 'gray70' + at most 5 color bucket calls (strictly fewer than 1 + N_buried).
            self.assertLessEqual(m_color.call_count, 6)
            self.assertLess(m_color.call_count, 1 + len(buried_rows))

        self.assertEqual(len(dlg._mapped), 1)
        copy_name = dlg._mapped[0]
        actual_colors = {}
        cmd.iterate(f'model "{copy_name}"', "actual_colors[index] = color", space={"actual_colors": actual_colors})

        colors = ("marine", "cyan", "yellow", "orange", "red")
        peak = max((r["buried_sasa"] for r in dlg._rows), default=1.0) or 1.0
        expected_color_idx = {name: cmd.get_color_index(name) for name in ("gray70",) + colors}
        for row in dlg._rows:
            atom_indices = dlg._mapped_atoms[(row["side"], tuple(row["residue"]))]
            expected_name = (
                colors[min(4, int(row["buried_sasa"] / peak * 4.999))]
                if row["buried_sasa"] > 0 else "gray70"
            )
            for idx in atom_indices:
                self.assertEqual(actual_colors[idx], expected_color_idx[expected_name])

        dlg.clear_surface()
        self.assertNotIn(copy_name, cmd.get_names("objects"))
        self.assertEqual(cmd.undo_get_mode(), mode_before)
        cmd.undo()
        self.assertEqual(list(cmd.get_atom_coords("sasa_undo_marker")), [50.0, 50.0, 50.0])
        cmd.undo_mode(cmd.UndoMode.Disable)

    def test_residue_scene_init_single_sync_and_preserves_orphan_pruning(self):
        def make_pair():
            cmd.fragment("val", "rs_rec")
            cmd.fragment("val", "rs_lig")
            cmd.alter("rs_lig", "resn='LIG'")
            cmd.translate([3.6, 0.0, 0.0], "rs_lig")
            cmd.hide("everything", "rs_rec or rs_lig")
            cmd.show("lines", "rs_rec or rs_lig")

        make_pair()
        with patch.object(residue_scene, "_sync", wraps=residue_scene._sync) as m_sync:
            first = bridge.run_analysis("rs_rec", "rs_lig", label_mode="all", name="rs_first")
            self.assertTrue(first["interactions"])
            # Clean init calls _sync once via self.update(), not twice back-to-back.
            self.assertEqual(m_sync.call_count, 1)

        # Simulate user deleting/reloading same-name objects WITHOUT clearing the first result.
        cmd.delete("rs_rec or rs_lig")
        make_pair()
        second = bridge.run_analysis("rs_rec", "rs_lig", label_mode="all", name="rs_second")
        self.assertTrue(second["interactions"])
        # Orphaned ownership from first must have been pruned so reloaded atoms receive labels & sticks.
        labels = []
        sticks = []
        cmd.iterate("rs_rec or rs_lig", "labels.append(label); sticks.append(reps)",
                    space={"labels": labels, "sticks": sticks})
        self.assertTrue(any(lbl for lbl in labels))
        self.assertTrue(any(r & 1 for r in sticks))

    def test_finalize_publish_and_workspace_switch_isolate_native_undo_and_avoid_redundant_scans(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        import time
        from interaction_inspector import ui

        def make_pair(prefix, offset):
            cmd.fragment("val", prefix + "_rec")
            cmd.fragment("val", prefix + "_lig")
            cmd.alter(prefix + "_lig", "resn='LIG'")
            cmd.translate([offset, 0.0, 0.0], prefix + "_rec")
            cmd.translate([offset + 3.6, 0.0, 0.0], prefix + "_lig")
            cmd.hide("everything", prefix + "_rec or " + prefix + "_lig")
            cmd.show("lines", prefix + "_rec or " + prefix + "_lig")

        make_pair("u1", 0.0)
        make_pair("u2", 25.0)
        cmd.pseudoatom("undo_sentinel", pos=[10.0, 20.0, 30.0])

        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        settings = QtCore.QSettings(str(Path(temp.name) / "settings.ini"), QtCore.QSettings.IniFormat)
        sp = patch.object(QtCore, "QSettings", return_value=settings)
        sp.start()
        self.addCleanup(sp.stop)

        insp = ui.Inspector()
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        insp.display_timer.stop()
        insp.source_timer.stop()
        insp.resize(440, 780)
        insp.show()
        self.app.processEvents()

        def cleanup_insp():
            for timer in (insp.display_timer, insp.source_timer, insp.debounce, insp.reflow):
                timer.stop()
            insp.close()
            insp.deleteLater()
            for _ in range(3):
                self.app.processEvents()
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.addCleanup(cleanup_insp)

        cmd.undo_mode(cmd.UndoMode.Enable)
        cmd.translate([1.0, 2.0, 3.0], "undo_sentinel")
        mode_before = cmd.undo_get_mode()

        mutating_names = (
            "set", "unset", "group", "load_cgo", "delete", "select",
            "alter", "show", "hide", "enable", "disable", "set_view",
        )
        unpaused_mutations = []
        patches = []
        for fn_name in mutating_names:
            if not hasattr(cmd, fn_name):
                continue
            orig = getattr(cmd, fn_name)
            def _make_guard(name, f):
                def _guarded(*args, **kwargs):
                    if cmd.undo_get_mode() == cmd.UndoMode.Enable:
                        unpaused_mutations.append((name, args[:2]))
                    return f(*args, **kwargs)
                return _guarded
            p = patch.object(cmd, fn_name, side_effect=_make_guard(fn_name, orig))
            p.start()
            patches.append(p)

        try:
            # 1. Direct bridge publish_analysis + resume_result + clear_result under UndoMode.Enable.
            prep = bridge.prepare_analysis('model "u1_rec"', 'model "u1_lig"', state=1, name="u_pub")
            comp = bridge.compute_analysis(prep)
            pub = bridge.publish_analysis(prep, comp, label_mode="all")
            self.assertTrue(pub["interactions"])
            bridge.suspend_result(pub)
            with patch.object(bridge, "_draw_category", wraps=bridge._draw_category) as m_draw_cat:
                bridge.resume_result(pub)
                # Each present kind is drawn ONCE (not twice via _draw + loop).
                present_kinds = {r["type"] for r in pub["interactions"]}
                self.assertEqual(m_draw_cat.call_count, len(present_kinds))
            bridge.clear_result(pub)

            # 2. Full UI analyze #1 -> analyze #2 -> switch_workspace -> locate -> return -> clear_all.
            def run_ui(sel_a, sel_b):
                insp.selectors[0].setCurrentText(sel_a)
                insp.selectors[1].setCurrentText(sel_b)
                insp.debounce.stop()
                self.app.processEvents()
                insp.analyze()
                deadline = time.perf_counter() + 10.0
                while (insp._busy or insp._analysis_start_timer.isActive()) and time.perf_counter() < deadline:
                    self.app.processEvents()
                    time.sleep(0.002)
                self.app.processEvents()
                self.assertFalse(insp._busy)

            with patch.object(insp, "_check_structure", wraps=insp._check_structure) as m_chk, \
                    patch.object(bridge, "resolve_analysis_targets", wraps=bridge.resolve_analysis_targets) as m_res:
                run_ui('model "u1_rec"', 'model "u1_lig"')
                # Freshly committed analysis skips redundant post-commit full _check_structure & resolve_analysis_targets.
                self.assertEqual(m_chk.call_count, 0)
                self.assertEqual(m_res.call_count, 0)
            ws1 = insp.result["name"]
            self.assertTrue(insp.result["interactions"])

            run_ui('model "u2_rec"', 'model "u2_lig"')
            self.assertNotEqual(insp.result["name"], ws1)

            with patch.object(insp, "refresh_results", wraps=insp.refresh_results) as m_ref:
                self.assertTrue(insp.switch_workspace(ws1))
                self.app.processEvents()
                # switch_workspace refreshes results ONCE (inside _restore_workspace_ui), not twice.
                self.assertEqual(m_ref.call_count, 1)

            insp._set_evidence([0], 0)
            insp._locate(toggle=False)
            self.app.processEvents()
            insp._return_to_overview()
            self.app.processEvents()

            insp.clear_all_workspaces()
            self.app.processEvents()
        finally:
            for p in reversed(patches):
                p.stop()

        self.assertEqual(unpaused_mutations, [], f"Unpaused Undo=Enable mutations: {unpaused_mutations}")
        self.assertEqual(cmd.undo_get_mode(), mode_before)
        cmd.undo()
        self.assertEqual(list(cmd.get_atom_coords("undo_sentinel")), [10.0, 20.0, 30.0])
        cmd.undo_mode(cmd.UndoMode.Disable)


if __name__ == "__main__":
    unittest.main()
