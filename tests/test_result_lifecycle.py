"""Retained-result lifecycle checks in a separate native PyMOL process."""

import os
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd, cgo
    from pymol.Qt import QtWidgets
    from interaction_inspector import bridge
    from interaction_inspector import residue_scene, local_context, structure_guard
except ImportError:
    cmd = None


@unittest.skipIf(cmd is None, "Native PyMOL/Qt runtime required")
class ResultLifecycleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        # No tests attach to a running GUI or the user's molecular session.
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.reinitialize()
        cmd.viewport(800, 600)
        self.make_pair()

    def tearDown(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        self.assertFalse(bridge._RESULTS_GUARDS)
        self.assertFalse(bridge._SCENES)
        self.assertFalse(bridge._PRESENTATIONS)
        self.assertFalse(bridge._SUSPENDED)
        self.assertFalse(residue_scene.private_selections())
        self.assertFalse(local_context.private_selections())
        self.assertFalse(structure_guard.private_selections())

    def make_pair(self, prefix="", offset=0, separation=3.6):
        for suffix in ("receptor", "ligand"):
            cmd.fragment("val", prefix + suffix)
        cmd.alter(prefix + "ligand", "resn='LIG'")
        cmd.translate([offset, 0, 0], prefix + "receptor")
        cmd.translate([offset + separation, 0, 0], prefix + "ligand")
        cmd.hide("everything", prefix + "receptor or " + prefix + "ligand")
        cmd.show("lines", prefix + "receptor or " + prefix + "ligand")

    def analyze(self, prefix="", **options):
        return bridge.run_analysis(prefix + "receptor", prefix + "ligand", **options)

    def styles(self, selection=None):
        if selection is None:
            selection = " or ".join(obj for obj in ("receptor", "ligand")
                                      if obj in cmd.get_names("objects")) or "none"
        atoms = []
        cmd.iterate(selection, "atoms.append((model,index,reps,label,color,list(s)))", space={"atoms": atoms})
        return atoms, {obj: cmd.get_object_settings(obj) or [] for obj in cmd.get_object_list(selection)}

    def test_two_structures_switch_without_losing_either_guard(self):
        self.make_pair("second_", offset=20)
        result = self.analyze()
        first_name = result["name"]
        first_guard = bridge.result_guard(result)
        self.assertTrue(result["interactions"])
        self.assertTrue(bridge.suspend_result(result))
        self.assertFalse(bridge.suspend_result(result))
        second = self.analyze("second_")
        second_guard = bridge.result_guard(second)
        for _ in range(3):
            bridge.suspend_result(second)
            self.assertIs(bridge.resume_result(result), result)
            self.assertIs(bridge.resume_result(result), result)
            self.assertTrue(bridge.is_active(result))
            self.assertEqual(result["name"], first_name)
            self.assertIs(bridge.result_guard(result), first_guard)
            self.assertIs(bridge.result_guard(second), second_guard)
            self.assertFalse(first_guard.closed)
            self.assertFalse(second_guard.closed)
            self.assertFalse(any(name in cmd.get_names("all") for name in second["scene_objects"].values()))
            bridge.suspend_result(result)
            bridge.resume_result(second)
        self.assertEqual(len(bridge._RESULTS), 2)

    def test_style_leases_release_and_full_residues_return(self):
        cmd.label("receptor and name CA", "'user label'")
        cmd.show("sticks", "ligand and name CA")
        cmd.set("stick_color", "magenta", "receptor")
        baseline = self.styles()
        result = self.analyze(label_mode="all")
        self.assertNotEqual(self.styles(), baseline)
        bridge.focus(result, 0)
        view = tuple(cmd.get_view())
        bridge.suspend_result(result)
        self.assertEqual(self.styles(), baseline)
        self.assertEqual(tuple(cmd.get_view()), view)
        bridge.resume_result(result)
        scene = bridge._SCENES[result["name"]]
        self.assertIsNone(scene.focus_index)
        self.assertNotIn(result["name"], bridge._FOCUS_DISPLAYS)
        heavy = {a["id"] for a in result["chemical_structure"]["atoms"] if a["elem"] not in ("H", "D")}
        self.assertTrue(heavy.issuperset({"{}`{}".format(*key) for key in scene.heavy_indices}))
        self.assertGreater(len(scene.heavy_indices), 2)
        bridge.suspend_result(result)
        self.assertEqual(self.styles(), baseline)

    def test_cached_presentation_and_suspended_setters(self):
        result = self.analyze()
        kind = result["interactions"][0]["type"]
        bridge.set_row_filter(result, [0])
        bridge.set_visible(result, kind, False)
        bridge.set_line_width(result, .12)
        bridge.set_label_mode(result, "focus")
        bridge.configure_focus(result, mode="contact", radius=7, lock_camera=True, atom_labels=False)
        bridge.suspend_result(result)
        bridge.resume_result(result)
        scene = bridge._SCENES[result["name"]]
        self.assertEqual(scene.radius, .12)
        self.assertEqual(scene.label_mode, "focus")
        self.assertEqual(scene.row_indices[kind], [0])
        self.assertNotIn(kind, scene.visible)
        self.assertEqual(bridge.focus_options(result), dict(mode="contact", radius=7, lock_camera=True, atom_labels=False))
        bridge.suspend_result(result)
        before = set(cmd.get_names("all"))
        bridge.set_line_width(result, .15)
        bridge.set_label_mode(result, "all")
        bridge.set_row_filter(result, [])
        bridge.set_visible(result, kind, True)
        bridge.configure_focus(result, mode="local", radius=8, lock_camera=False, atom_labels=True)
        bridge.refresh_overview_labels(result)
        self.assertFalse(bridge.refresh_focus_labels(result))
        bridge.clear_focus(result)
        self.assertEqual(set(cmd.get_names("all")), before)
        self.assertEqual(bridge.focus_options(result), dict(mode="local", radius=8, lock_camera=False, atom_labels=True))
        bridge.resume_result(result)
        scene = bridge._SCENES[result["name"]]
        self.assertEqual(scene.radius, .15)
        self.assertEqual(scene.label_mode, "all")
        self.assertFalse(any(scene.row_indices.values()))
        self.assertIn(kind, scene.visible)
        enabled = set(cmd.get_names("objects", enabled_only=1))
        self.assertFalse(enabled.intersection(result["scene_objects"].values()))
        self.assertEqual(bridge.focus_options(result)["radius"], 8)

    def test_same_source_shared_leases_preserve_other_active_result(self):
        baseline = self.styles()
        first = self.analyze(label_mode="all")
        second = self.analyze(label_mode="all")
        expected = self.styles()
        bridge.suspend_result(first)
        self.assertEqual(self.styles(), expected)
        bridge.suspend_result(second)
        self.assertEqual(self.styles(), baseline)
        bridge.resume_result(first)
        bridge.resume_result(second)
        bridge.clear_result(first)
        self.assertEqual(self.styles(), expected)
        bridge.clear_result(second)
        self.assertEqual(self.styles(), baseline)

    def test_zero_contact_result_roundtrips(self):
        cmd.translate([100, 0, 0], "ligand")
        baseline = self.styles()
        result = self.analyze()
        self.assertFalse(result["interactions"])
        self.assertTrue(result["chemical_structure"]["atoms"])
        for _ in range(2):
            bridge.suspend_result(result)
            self.assertEqual(self.styles(), baseline)
            bridge.resume_result(result)
            self.assertTrue(bridge.is_active(result))
            self.assertEqual(cmd.get_type(result["name"]), "object:group")
            self.assertFalse(result["scene_objects"])

    def test_edited_deleted_and_identically_reloaded_sources_reject_resume(self):
        for action in ("edit", "delete", "reload"):
            with self.subTest(action=action):
                result = self.analyze()
                bridge.suspend_result(result)
                if action == "edit":
                    cmd.translate([.2, 0, 0], "ligand")
                else:
                    cmd.delete("ligand")
                    if action == "reload":
                        cmd.fragment("val", "ligand")
                        cmd.alter("ligand", "resn='LIG'")
                        cmd.translate([3.6, 0, 0], "ligand")
                before = set(cmd.get_names("all")), self.styles()
                with self.assertRaises(bridge.SourceChangedError):
                    bridge.resume_result(result)
                self.assertEqual((set(cmd.get_names("all")), self.styles()), before)
                self.assertTrue(bridge.is_suspended(result))
                self.assertEqual(result["source_validation"]["status"], "changed")
                bridge.clear_result(result)
                cmd.delete("ligand")
                cmd.fragment("val", "ligand")
                cmd.alter("ligand", "resn='LIG'")
                cmd.translate([3.6, 0, 0], "ligand")

    def test_old_names_can_be_claimed_without_overwriting_user_objects(self):
        result = self.analyze()
        old_group = result["name"]
        old_child = next(iter(result["scene_objects"].values()))
        guard = bridge.result_guard(result)
        bridge.suspend_result(result)
        cmd.fragment("ala", old_group)
        cmd.load_cgo([cgo.STOP], old_child)
        user_model = cmd.get_model(old_group)
        bridge.resume_result(result)
        self.assertNotEqual(result["name"], old_group)
        self.assertNotIn(old_group, bridge._RESULTS)
        self.assertIs(bridge.result_guard(result), guard)
        self.assertEqual(cmd.count_atoms(old_group), len(user_model.atom))
        self.assertEqual(cmd.get_type(old_child), "object:cgo")
        cmd.pseudoatom("user_in_group")
        cmd.group(result["name"], "user_in_group")
        bridge.clear_result(result)
        self.assertIn("user_in_group", cmd.get_names("objects"))
        self.assertIn(old_group, cmd.get_names("objects"))
        self.assertIn(old_child, cmd.get_names("objects"))

    def test_clear_suspended_does_not_touch_reused_group_or_graphics_names(self):
        result = self.analyze()
        name, children = result["name"], list(result["scene_objects"].values())
        guard = bridge.result_guard(result)
        bridge.suspend_result(result)
        cmd.group(name)
        for child in children:
            cmd.load_cgo([cgo.STOP], child)
            cmd.group(name, child)
        before = set(cmd.get_names("all"))
        bridge.clear_result(result)
        self.assertEqual(set(cmd.get_names("all")), before - {guard.scope})
        self.assertTrue(guard.closed)
        self.assertIsNone(bridge.result_guard(result))

    def test_failed_resume_is_atomic(self):
        result = self.analyze()
        bridge.suspend_result(result)
        cmd.fragment("ala", result["name"])
        old_name = result["name"]
        before = set(cmd.get_names("all")), self.styles()
        with patch.object(bridge, "_draw_category", side_effect=RuntimeError("drawing failed")):
            with self.assertRaisesRegex(RuntimeError, "drawing failed"):
                bridge.resume_result(result)
        self.assertEqual(result["name"], old_name)
        self.assertIs(bridge._RESULTS[old_name], result)
        self.assertTrue(bridge.is_suspended(result))
        self.assertEqual((set(cmd.get_names("all")), self.styles()), before)
        bridge.resume_result(result)

    def test_lifecycle_preserves_native_undo_and_mode(self):
        result = self.analyze()
        cmd.pseudoatom("user_marker", pos=[100, 100, 100])
        cmd.undo_mode(cmd.UndoMode.Enable)
        cmd.translate([1, 2, 3], "user_marker")
        mode = cmd.undo_get_mode()
        bridge.focus(result, 0)
        bridge.suspend_result(result)
        bridge.set_line_width(result, .11)
        bridge.set_label_mode(result, "focus")
        bridge.resume_result(result)
        bridge.set_row_filter(result, [0])
        bridge.set_label_mode(result, "all")
        bridge.configure_focus(result, mode="contact")
        bridge.clear_result(result)
        self.assertEqual(cmd.undo_get_mode(), mode)
        cmd.undo()
        self.assertEqual(list(cmd.get_atom_coords("user_marker")), [100, 100, 100])

    def test_stale_resume_and_retirement_preserve_source_edit_undo(self):
        result = self.analyze()
        bridge.suspend_result(result)
        original = list(cmd.get_atom_coords("ligand and name CA"))
        cmd.undo_mode(cmd.UndoMode.Enable)
        cmd.translate([1, 2, 3], "ligand")
        with self.assertRaises(bridge.SourceChangedError):
            bridge.resume_result(result)
        bridge.retire_stale_result(result)
        self.assertIsNone(bridge.result_guard(result))
        self.assertTrue(result["interactions"], "Retirement keeps historical measurements viewable")
        cmd.undo()
        restored = list(cmd.get_atom_coords("ligand and name CA"))
        for before, after in zip(original, restored):
            self.assertAlmostEqual(before, after, places=5)


if __name__ == "__main__":
    unittest.main()
