"""End-to-end tests for the 5 flagship upgrades:
1. Multi-ligand / multi-pose batch screening wizard
2. Multi-state 3D contact hotspot B-factor mapping + ensemble chart clipboard copy
3. Cross-selection covalent bond & disulfide detection + 3D focus banner
4. Reversible 3D pocket surface & white publication stage controls
5. Clipboard HD image copy, 2D InteractionMap SVG + sort + floating zoom pill,
   and 2D DiagramExport PDF + clipboard copy.
"""
from copy import deepcopy
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtGui, QtWidgets
except ImportError:
    QtWidgets = None

if QtWidgets is not None:
    from interaction_inspector import bridge, engine
    from interaction_inspector.batch_dialog import BatchScreeningDialog
    from interaction_inspector.diagram_export import (
        DiagramExportDialog, DiagramRenderer, DiagramSnapshot, ExportOptions,
    )
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.interaction_map import InteractionMap
    from interaction_inspector.stage_controls import (
        EnsembleHotspotController, PocketSurfaceController, WhiteStageController,
        private_stage_selections,
    )
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.ui import Inspector
    from tests.test_ensemble_redesign import _sample_statistics
    from tests.test_peptide_drawing import _regional_fixture


_COMPLEX_PDB = """
ATOM      1  N   GLU A  20       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  GLU A  20       1.458   0.000   0.000  1.00  0.00           C
ATOM      3  C   GLU A  20       2.009   1.420   0.000  1.00  0.00           C
ATOM      4  O   GLU A  20       1.251   2.390   0.000  1.00  0.00           O
ATOM      5  CB  GLU A  20       1.988  -0.770   1.210  1.00  0.00           C
ATOM      6  CG  GLU A  20       3.500  -0.770   1.210  1.00  0.00           C
ATOM      7  CD  GLU A  20       4.000  -0.770   2.640  1.00  0.00           C
ATOM      8  OE1 GLU A  20       3.200  -0.770   3.600  1.00  0.00           O
ATOM      9  OE2 GLU A  20       5.240  -0.770   2.800  1.00  0.00           O
ATOM     10  N   LYS A 100       6.000   2.000   0.000  1.00  0.00           N
ATOM     11  CA  LYS A 100       7.458   2.000   0.000  1.00  0.00           C
ATOM     12  C   LYS A 100       8.009   3.420   0.000  1.00  0.00           C
ATOM     13  O   LYS A 100       7.251   4.390   0.000  1.00  0.00           O
ATOM     14  NZ  LYS A 100       6.000   2.000   2.500  1.00  0.00           N
END
"""

_LIG1_STATE1 = """
HETATM    1  N1  LIG B   1       3.200  -0.770   6.450  1.00  0.00           N
HETATM    2  C1  LIG B   1       4.500  -0.770   6.450  1.00  0.00           C
HETATM    3  O1  LIG B   1       5.500   0.000   5.800  1.00  0.00           O
CONECT    1    2
CONECT    2    3
END
"""

_LIG1_STATE2 = """
HETATM    1  N1  LIG B   1       5.240  -0.770   5.650  1.00  0.00           N
HETATM    2  C1  LIG B   1       6.400  -0.770   5.650  1.00  0.00           C
HETATM    3  O1  LIG B   1       6.200   1.200   5.000  1.00  0.00           O
CONECT    1    2
CONECT    2    3
END
"""

_LIG2_PDB = """
HETATM    1  O1  DRG C   1       5.240  -0.770   5.600  1.00  0.00           O
HETATM    2  C1  DRG C   1       6.500  -0.770   5.600  1.00  0.00           C
CONECT    1    2
END
"""


def _destroy_widget(app, widget):
    if widget is None:
        return
    for attr in ("display_timer", "source_timer", "reflow", "timer"):
        t = getattr(widget, attr, None)
        if t is not None and hasattr(t, "stop"):
            t.stop()
    if hasattr(widget, "cancel_and_release"):
        try:
            widget.cancel_and_release()
        except Exception:
            pass
    try:
        widget.close()
    except Exception:
        pass
    try:
        widget.deleteLater()
    except Exception:
        pass
    app.processEvents()
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
    app.processEvents()


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt required")
class FlagshipFeaturesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        cmd.reinitialize()

    def tearDown(self):
        for res in list(bridge._RESULTS.values()):
            try:
                bridge.clear_result(res)
            except Exception:
                pass
        for group in list(bridge._FOCUS_DISPLAYS):
            bridge._close_focus(group)
        for group, name in list(bridge._COVALENT_CGO.items()):
            bridge._COVALENT_CGO.pop(group, None)
            if name in cmd.get_names("objects"):
                cmd.delete(name)
        bridge._RESULTS.clear()
        cmd.reinitialize()

    def test_covalent_and_disulfide_detection_and_inspector_banner(self):
        atoms = [
            # Disulfide pair (SG - SG, 2.04 A)
            dict(id=("m", 1), object="m", segi="", chain="A", resi="10", resn="CYS",
                 name="SG", elem="S", coord=(0.0, 0.0, 0.0), is_donor=False, is_acceptor=False,
                 is_water=False, is_protein=True, occupancy=1.0, alt="", formal_charge=0),
            dict(id=("m", 2), object="m", segi="", chain="B", resi="20", resn="CYS",
                 name="SG", elem="S", coord=(2.04, 0.0, 0.0), is_donor=False, is_acceptor=False,
                 is_water=False, is_protein=True, occupancy=1.0, alt="", formal_charge=0),
            # Covalent inhibitor bond (OG - C1, 1.43 A)
            dict(id=("m", 3), object="m", segi="", chain="A", resi="15", resn="SER",
                 name="OG", elem="O", coord=(0.0, 10.0, 0.0), is_donor=True, is_acceptor=True,
                 is_water=False, is_protein=True, occupancy=1.0, alt="", formal_charge=0),
            dict(id=("m", 4), object="m", segi="", chain="B", resi="1", resn="LIG",
                 name="C1", elem="C", coord=(1.43, 10.0, 0.0), is_donor=False, is_acceptor=False,
                 is_water=False, is_protein=False, occupancy=1.0, alt="", formal_charge=0),
            # Non-covalent H-bond (ND2-H ... O1, 2.90 A, 180 deg)
            dict(id=("m", 5), object="m", segi="", chain="A", resi="30", resn="ASN",
                 name="ND2", elem="N", coord=(0.0, 20.0, 0.0), is_donor=True, is_acceptor=False,
                 is_water=False, is_protein=True, occupancy=1.0, alt="", formal_charge=0),
            dict(id=("m", 7), object="m", segi="", chain="A", resi="30", resn="ASN",
                 name="HD21", elem="H", coord=(1.0, 20.0, 0.0), is_donor=False, is_acceptor=False,
                 is_water=False, is_protein=True, occupancy=1.0, alt="", formal_charge=0),
            dict(id=("m", 6), object="m", segi="", chain="B", resi="1", resn="LIG",
                 name="O1", elem="O", coord=(2.90, 20.0, 0.0), is_donor=False, is_acceptor=True,
                 is_water=False, is_protein=False, occupancy=1.0, alt="", formal_charge=0),
            dict(id=("m", 8), object="m", segi="", chain="B", resi="1", resn="LIG",
                 name="C2", elem="C", coord=(4.15, 20.0, 0.0), is_donor=False, is_acceptor=False,
                 is_water=False, is_protein=False, occupancy=1.0, alt="", formal_charge=0),
        ]
        bonds = [
            (("m", 1), ("m", 2), 1),
            (("m", 3), ("m", 4), 1),
            (("m", 5), ("m", 7), 1),
            (("m", 6), ("m", 8), 2),
        ]
        result = engine.analyze(
            atoms, bonds, [("m", 1), ("m", 3), ("m", 5), ("m", 7)], [("m", 2), ("m", 4), ("m", 6), ("m", 8)]
        )
        cov = result.get("covalent_bonds") or []
        self.assertEqual(len(cov), 2)
        self.assertAlmostEqual(cov[0]["distance"], 1.43, places=2)
        self.assertEqual(cov[0]["kind"], "共价键")
        self.assertAlmostEqual(cov[1]["distance"], 2.04, places=2)
        self.assertEqual(cov[1]["kind"], "二硫键")
        # Non-covalent contact detection remains completely unaffected
        self.assertEqual([r["type"] for r in result["interactions"]], ["hbond"])

        # Focus CGO creation & cleanup
        result["name"] = "ia_cov_test"
        result["state"] = 1
        bridge._RESULTS["ia_cov_test"] = result
        self.assertTrue(bridge.focus_covalent_bond(result, cov[1], lock_camera=True))
        cgo_name = bridge._COVALENT_CGO.get("ia_cov_test")
        self.assertIsNotNone(cgo_name)
        self.assertIn(cgo_name, cmd.get_names("objects"))
        bridge._close_focus("ia_cov_test")
        self.assertNotIn("ia_cov_test", bridge._COVALENT_CGO)
        self.assertNotIn(cgo_name, cmd.get_names("objects"))

        # Inspector banner visibility
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy_widget, self.app, panel)
        panel.result = result
        panel._populate_covalent(cov)
        self.assertFalse(panel.covalent_banner.isHidden())
        self.assertIn("共 2 条", panel.covalent_banner.text())
        self.assertIn("1.43 Å", panel.covalent_banner.text())
        panel._focus_next_covalent()
        self.assertIn(bridge._COVALENT_CGO.get("ia_cov_test"), cmd.get_names("objects"))
        panel._focus_next_covalent()
        self.assertIn(bridge._COVALENT_CGO.get("ia_cov_test"), cmd.get_names("objects"))

    def test_reversible_pocket_surface_and_white_stage_preserve_scene(self):
        cmd.read_pdbstr(_COMPLEX_PDB, "rec")
        cmd.read_pdbstr(_LIG1_STATE1, "lig")
        res = bridge.run_analysis("rec", "lig", state=1)
        self.addCleanup(bridge.clear_result, res)
        self.assertTrue(res["interactions"])

        orig_objs = set(cmd.get_names("objects"))
        orig_bg = cmd.get("bg_rgb")
        orig_depth = cmd.get("depth_cue")
        orig_ambient = cmd.get("ambient")

        pocket = PocketSurfaceController()
        self.addCleanup(pocket.disable)
        obj_name, n_res = pocket.enable(res, transparency=0.65, radius=5.0)
        self.assertTrue(pocket.active)
        self.assertGreaterEqual(n_res, 1)
        self.assertIn(obj_name, cmd.get_names("objects"))
        self.assertTrue(private_stage_selections())
        pocket.disable()
        self.assertFalse(pocket.active)
        self.assertNotIn(obj_name, cmd.get_names("objects"))
        self.assertEqual(set(cmd.get_names("objects")), orig_objs)

        white = WhiteStageController()
        self.addCleanup(white.disable)
        white.enable()
        self.assertTrue(white.active)
        self.assertIn(str(cmd.get("depth_cue")).lower(), ("0", "off"))
        white.disable()
        self.assertFalse(white.active)
        self.assertEqual(cmd.get("bg_rgb"), orig_bg)
        self.assertEqual(cmd.get("depth_cue"), orig_depth)
        self.assertEqual(cmd.get("ambient"), orig_ambient)

    def test_ensemble_3d_hotspot_mapping_and_chart_clipboard_copy(self):
        cmd.read_pdbstr(_COMPLEX_PDB, "rec")
        orig_b = []
        cmd.iterate("rec", "orig_b.append(b)", space={"orig_b": orig_b})
        self.assertTrue(all(val == 0.0 for val in orig_b))

        rows = [
            {"a_residue": ("rec", "", "A", "20", "GLU"), "frequency": 0.85},
            {"a_residue": ("rec", "", "A", "20", "GLU"), "frequency": 0.40},
            {"a_residue": ("rec", "", "A", "100", "LYS"), "frequency": 0.25},
        ]
        ctrl = EnsembleHotspotController()
        self.addCleanup(ctrl.clear)
        obj_name, n_mapped = ctrl.map_hotspots(rows, "rec", state=1)
        self.assertTrue(ctrl.active)
        self.assertEqual(n_mapped, 2)
        self.assertIn(obj_name, cmd.get_names("objects"))

        # Check mapped B-factors on copy object (max occupancy 85.0 on resi 20, 25.0 on resi 100)
        b_20, b_100 = [], []
        cmd.iterate('model "{}" and resi 20'.format(obj_name), "b_20.append(b)", space={"b_20": b_20})
        cmd.iterate('model "{}" and resi 100'.format(obj_name), "b_100.append(b)", space={"b_100": b_100})
        self.assertTrue(b_20 and all(abs(x - 85.0) < 0.05 for x in b_20))
        self.assertTrue(b_100 and all(abs(x - 25.0) < 0.05 for x in b_100))

        # Original object B-factors strictly untouched
        after_b = []
        cmd.iterate("rec", "after_b.append(b)", space={"after_b": after_b})
        self.assertEqual(after_b, orig_b)

        ctrl.clear()
        self.assertFalse(ctrl.active)
        self.assertNotIn(obj_name, cmd.get_names("objects"))

        # EnsembleDialog chart clipboard copy
        dlg = EnsembleDialog(theme=PluginTheme("#333333"))
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy_widget, self.app, dlg)
        dlg.statistics = _sample_statistics()
        dlg._render()
        self.assertTrue(dlg.hotspot_map_button.isEnabled())
        self.assertTrue(dlg.copy_chart_button.isEnabled())
        self.assertTrue(dlg.copy_chart_image())
        clip_img = QtWidgets.QApplication.clipboard().image()
        self.assertFalse(clip_img.isNull())
        self.assertGreater(clip_img.width(), 200)

    def test_batch_screening_discovers_multi_pose_and_executes_queue(self):
        cmd.read_pdbstr(_COMPLEX_PDB, "rec")
        cmd.read_pdbstr(_LIG1_STATE1, "dock_lig", state=1)
        cmd.read_pdbstr(_LIG1_STATE2, "dock_lig", state=2)
        cmd.read_pdbstr(_LIG2_PDB, "lig2", state=1)

        dlg = BatchScreeningDialog(theme=PluginTheme("#333333"))
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy_widget, self.app, dlg)
        self.assertGreaterEqual(dlg.receptor_combo.count(), 1)
        # Should have 2 poses for dock_lig + 1 for lig2 = 3 candidates
        entries = dlg.checked_entries()
        self.assertEqual(len(entries), 3)
        labels = [e["label"] for e in entries]
        self.assertTrue(any("Pose #1" in s for s in labels))
        self.assertTrue(any("Pose #2" in s for s in labels))

        payloads = []
        dlg.batch_completed.connect(payloads.append)
        dlg.run_batch()
        deadline = QtCore.QElapsedTimer()
        deadline.start()
        while not payloads and deadline.elapsed() < 15000:
            self.app.processEvents()
            QtCore.QThread.msleep(15)
        self.assertEqual(len(payloads), 1)
        items = payloads[0]["items"]
        self.assertEqual(len(items), 3)
        for prepared, computed, _label in items:
            self.assertIn("interactions", computed)
            bridge.discard_analysis(prepared)

    def test_interaction_map_svg_sort_clipboard_and_diagram_pdf_clipboard(self):
        # 1. InteractionMap: sort modes, SVG export, clipboard copy, floating zoom pill
        imap = InteractionMap()
        imap.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        imap.resize(460, 440)
        imap.set_theme(PluginTheme("#333333"))
        imap.show()
        self.app.processEvents()
        self.addCleanup(_destroy_widget, self.app, imap)
        result = {
            "selection_a": "rec",
            "selection_b": "lig",
            "interactions": [
                {"a_residue": "rec/-/A/ARG 100", "b_residue": "lig/-/B/LIG 1",
                 "type": "hbond", "status": "matched", "distance": 2.9},
                {"a_residue": "rec/-/A/GLU 20", "b_residue": "lig/-/B/LIG 1",
                 "type": "hbond", "status": "matched", "distance": 2.7},
                {"a_residue": "rec/-/A/GLU 20", "b_residue": "lig/-/B/LIG 1",
                 "type": "salt_bridge", "status": "matched", "distance": 3.1},
                {"a_residue": "rec/-/A/GLU 20", "b_residue": "lig/-/B/LIG 1",
                 "type": "hydrophobic", "status": "matched", "distance": 3.8},
            ],
        }
        imap.set_rows(result, [0, 1, 2, 3])
        self.assertFalse(imap.zoom_pill.isHidden())
        imap.set_sort_mode("residue")
        y_glu20 = imap.node_items[("A", "rec/-/A/GLU 20")].pos().y()
        y_arg100 = imap.node_items[("A", "rec/-/A/ARG 100")].pos().y()
        self.assertLess(y_glu20, y_arg100)

        imap.set_sort_mode("contacts")
        y_glu20_c = imap.node_items[("A", "rec/-/A/GLU 20")].pos().y()
        y_arg100_c = imap.node_items[("A", "rec/-/A/ARG 100")].pos().y()
        self.assertLess(y_glu20_c, y_arg100_c)

        imap.zoom(1.2)
        self.assertEqual(imap.zoom_label.text(), "120%")
        imap.fit_width()
        self.assertEqual(imap.zoom_label.text(), "100%")

        self.assertTrue(imap.copy_image_to_clipboard())
        img = QtWidgets.QApplication.clipboard().image()
        self.assertFalse(img.isNull())
        self.assertGreater(img.width(), 200)

        with TemporaryDirectory() as directory:
            svg_path = Path(directory) / "contact_map.svg"
            self.assertTrue(imap.export_image(svg_path))
            xml = ElementTree.fromstring(svg_path.read_bytes())
            text = " ".join(" ".join(xml.itertext()).split())
            self.assertIn("GLU20", text)
            self.assertIn("ARG100", text)

        # 2. DiagramRenderer PDF export & DiagramExportDialog clipboard copy
        snapshot = DiagramSnapshot(
            deepcopy(_regional_fixture()), "#333333", "synthetic complex",
            "总览 · 2 / 2 条", "二维拓扑示意；不表示三维距离。",
        )
        renderer = DiagramRenderer(snapshot, ExportOptions(width=900, dpi=300))
        self.addCleanup(renderer.owner.deleteLater)
        with TemporaryDirectory() as directory:
            pdf_path = Path(directory) / "diagram.pdf"
            self.assertTrue(renderer.export(pdf_path))
            raw = pdf_path.read_bytes()
            self.assertTrue(raw.startswith(b"%PDF-"))
            self.assertGreater(len(raw), 1000)

        graph = QtWidgets.QWidget()
        graph.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        graph.theme = PluginTheme("#333333")
        graph.result = {"name": "src", "target_objects": {"A": ["rec"], "B": ["lig"]}}
        graph._peptide_plan = _regional_fixture()
        graph.atom_items = {"a": object()}
        graph._layout_job_key = None
        graph._rendered_result = graph.result
        graph.visible_indices = [5, 7]
        graph._rendered_indices = (5, 7)
        graph.count_label = QtWidgets.QLabel("总览 · 2 / 2 条")
        graph.disclaimer = QtWidgets.QLabel("二维示意")
        graph.has_active_drag = lambda: False
        graph.export_stem = lambda: "flagship-diagram"
        self.addCleanup(_destroy_widget, self.app, graph)

        export_dlg = DiagramExportDialog(graph, theme=graph.theme)
        export_dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy_widget, self.app, export_dlg)
        self.assertTrue(export_dlg.copy_image())
        copied = QtWidgets.QApplication.clipboard().image()
        self.assertFalse(copied.isNull())
        self.assertEqual(copied.width(), export_dlg._renderer.pixel_size.width())


if __name__ == "__main__":
    unittest.main()
