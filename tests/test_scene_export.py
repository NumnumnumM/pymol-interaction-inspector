"""Native export regression checks; skipped outside the PyMOL Python runtime."""

import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd, setting
    from pymol.Qt import QtGui, QtWidgets
    from interaction_inspector.bridge import run_analysis, focus, clear_result, SourceChangedError
    from interaction_inspector.scene_export import export_scene, export_dimensions, SceneExportDialog
except ImportError:
    cmd = None


@unittest.skipIf(cmd is None, "PyMOL/Qt runtime required")
class SceneExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        # These tests run in their own command process, never a user session.
        cmd.reinitialize()
        cmd.viewport(800, 600)
        cmd.fragment("val", "receptor")
        cmd.fragment("val", "ligand")
        cmd.alter("ligand", "resn='LIG'")
        cmd.translate([3.6, 0, 0], "ligand")
        cmd.hide("everything")
        cmd.show("sticks")
        cmd.bg_color("0x182332")
        cmd.set("stick_radius", .19, "receptor")
        cmd.set("sphere_scale", .7, "ligand")
        cmd.select("user_selection", "receptor and name CA", enable=0)
        self.result = run_analysis("receptor", "ligand")
        self.assertTrue(self.result["interactions"])
        cmd.orient("receptor or ligand")
        self.temp = tempfile.TemporaryDirectory()

    def tearDown(self):
        clear_result(self.result)
        self.temp.cleanup()

    def snapshot(self):
        style = []
        cmd.iterate("receptor or ligand", "style.append((model,index,reps,label,list(s)))", space={"style": style})
        return (cmd.get_names("all"), cmd.get_vis(), tuple(cmd.get_view()), cmd.get_state(),
                {name: cmd.get_setting_tuple(name) for name in setting.get_name_list()}, style,
                {obj: cmd.get_object_settings(obj) for obj in cmd.get_names("objects")}, cmd.undo_get_mode())

    def test_dimensions_are_bounded_and_preserve_aspect(self):
        self.assertEqual(export_dimensions((800, 600), 2048), (2048, 1536))
        self.assertEqual(export_dimensions((600, 800), 4096), (3072, 4096))
        for invalid in (0, 511, 6145, 1024.5, True):
            with self.assertRaises(ValueError):
                export_dimensions((800, 600), invalid)

    def test_actual_ray_png_alpha_and_scene_roundtrip(self):
        focus(self.result, 0)
        before = self.snapshot()
        path = Path(self.temp.name) / "detail.png"
        self.assertEqual(export_scene(self.result, path, 512, "transparent", legend=False), (512, 384))
        image = QtGui.QImage(str(path))
        self.assertFalse(image.isNull())
        self.assertEqual(image.pixelColor(0, 0).alpha(), 0)
        self.assertTrue(any(image.pixelColor(x, y).alpha() > 0 for x in range(0, 512, 4) for y in range(0, 384, 4)))
        self.assertEqual(self.snapshot(), before)

    def test_overview_white_and_cancel_preserve_scene(self):
        before = self.snapshot()
        dialog = SceneExportDialog(self.result)
        dialog.reject()
        self.assertEqual(self.snapshot(), before)
        path = Path(self.temp.name) / "overview.png"
        export_scene(self.result, path, 512, "white", title="Example interactions")
        image = QtGui.QImage(str(path))
        self.assertEqual(image.pixelColor(0, 0), QtGui.QColor("white"))
        self.assertEqual(self.snapshot(), before)

    def test_ray_failure_preserves_destination_and_scene(self):
        focus(self.result, 0)
        before = self.snapshot()
        path = Path(self.temp.name) / "existing.png"
        path.write_bytes(b"existing output")
        with patch("interaction_inspector.scene_export.cmd.png", side_effect=RuntimeError("ray failed")):
            with self.assertRaisesRegex(RuntimeError, "ray failed"):
                export_scene(self.result, path, 512, "white")
        self.assertEqual(path.read_bytes(), b"existing output")
        self.assertEqual(self.snapshot(), before)

    def test_edited_source_rejected_without_recreating_graphics(self):
        cmd.translate([.25, 0, 0], "ligand")
        before = self.snapshot()
        path = Path(self.temp.name) / "stale.png"
        with self.assertRaises(SourceChangedError):
            export_scene(self.result, path, 512)
        self.assertFalse(path.exists())
        self.assertEqual(self.snapshot(), before)

    def test_focus_reads_endpoint_residues_without_whole_object_neighbours(self):
        clear_result(self.result)
        # Put remote context into the same source object, so an unnecessary
        # whole-object neighbour read is distinguishable from endpoint reads.
        for i in range(110):
            cmd.pseudoatom("receptor", pos=[100+i, 0, 0], resn="GLY", resi=str(1000+i), name="CA", chain="Z")
        self.result = run_analysis("receptor and not chain Z", "ligand")
        read_counts = []
        native_get_model = cmd.get_model
        def record(*args, **kwargs):
            model = native_get_model(*args, **kwargs)
            read_counts.append(len(model.atom))
            return model
        with patch("pymol.cmd.get_model", side_effect=record):
            focus(self.result, 0)
        self.assertTrue(read_counts)
        self.assertLess(max(read_counts), 100, "Focus must not read the whole source object for discarded neighbour CGO")

    def test_export_preserves_enabled_undo_and_the_next_user_edit(self):
        cmd.pseudoatom("user_marker", pos=[100, 100, 100])
        cmd.disable("user_marker")
        cmd.undo_mode(cmd.UndoMode.Enable)
        cmd.translate([1, 2, 3], "user_marker")
        before = self.snapshot()
        export_scene(self.result, Path(self.temp.name) / "undo.png", 512, "current", legend=False)
        self.assertEqual(self.snapshot(), before)
        cmd.undo()
        for coordinate in cmd.get_atom_coords("user_marker"):
            self.assertAlmostEqual(coordinate, 100., places=4)


if __name__ == "__main__":
    unittest.main()
