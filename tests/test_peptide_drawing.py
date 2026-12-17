"""Native scene checks for individual peptide contacts and source chemistry."""

from copy import deepcopy
from importlib import import_module
import os
from pathlib import Path
import subprocess
import sys
import unittest
from xml.etree import ElementTree

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.peptide_drawing import render_peptide_scene, PeptideContactLabel
    from interaction_inspector.theme import PluginTheme, _contrast
except ImportError:
    QtWidgets = None


def _fixture(detail=False):
    first = dict(residueKey="obj/-/P/ARG 11", resn="ARG", resi="11", chain="P",
                 atoms=[dict(id="n", elem="N", name="NH1", formal_charge=1),
                        dict(id="c", elem="C", name="CZ", formal_charge=0),
                        dict(id="o", elem="O", name="O", formal_charge=0)],
                 bonds=[("n", "c", 2)], isolated=["o"])
    second = dict(residueKey="obj/-/A/ASP 231", resn="ASP", resi="231", chain="A",
                  atoms=[dict(id="a", elem="O", name="OD1", formal_charge=-1),
                         dict(id="b", elem="C", name="CG", formal_charge=0)],
                  bonds=[("a", "b", 1)], isolated=[])
    rows = [dict(index=i, id=i, a_residue=second["residueKey"], b_residue=first["residueKey"],
                 a_ids=["a"], b_ids=["n"], type="hbond", status="candidate", distance=distance,
                 atom_pairs=[("a", "n", distance)]) for i, distance in ((5, 3.21), (7, 3.24))]
    if detail:
        rows = rows[:1]
    return dict(width=500, height=360, view="detail" if detail else "overview", detail_index=5 if detail else None,
                fragments=[dict(key=first["residueKey"], occurrence="p11", fragment=first,
                                positions={"n": (100, 100), "c": (100, 130), "o": (140, 160)}, ports=[],
                                title=dict(text="ARG 11 · P链", point=(100, 65))),
                           dict(key=second["residueKey"], occurrence="p11~a231", fragment=second,
                                positions={"a": (400, 100), "b": (400, 130)}, ports=[],
                                title=dict(text="ASP 231 · A链", point=(400, 65)))],
                trace=[dict(point=(40, 260), segment=0), dict(point=(80, 270), segment=0),
                       dict(point=(420, 260), segment=1, break_before=True), dict(point=(460, 270), segment=1)],
                trace_labels=[],
                contacts=[dict(index=row["index"], number=str(row["index"]+1).zfill(2), row=row,
                               points=[(100, 100), (250, 100+slot*70), (400, 100)], label=(250, 100+slot*70))
                          for slot, row in enumerate(rows)],
                index_entries=[] if detail else [dict(index=row["index"], number=str(row["index"]+1).zfill(2), row=row,
                                                      position=(170, 270+slot*22), width=160, height=22)
                                                for slot, row in enumerate(rows)], notes=[])


def _regional_fixture(detail=False, trace_side="B"):
    plan = _fixture(detail)
    plan.update(diagram_regions=True, trace_side=trace_side,
                region_labels=dict(A="受体区域 A", B="选取区域 B"))
    for entry, side in zip(plan["fragments"], ("B", "A")):
        fragment = entry["fragment"]
        fragment.update(chain="A", analysis_side=side)
        fragment["residueKey"] = "obj/-/A/{} {}".format(fragment["resn"], fragment["resi"])
        entry.update(key=fragment["residueKey"], analysis_side=side,
                     role="receptor" if side == "B" else "ligand")
        text = "{} {} · {} {} · A链".format(side, "选取" if side == "B" else "受体",
                                          fragment["resn"], fragment["resi"])
        x, y = entry["title"]["point"]
        entry["title"].update(text=text, bounds=(x-95, y-15, 190, 20))
    for contact in plan["contacts"]:
        contact["row"]["b_residue"] = plan["fragments"][0]["key"]
    plan["trace_labels"] = [dict(text="11", point=(70, 245), **{"from": (60, 265)})]
    return plan


@unittest.skipIf(QtWidgets is None, "PyMOL/Qt runtime required")
class PeptideDrawingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        class Owner(QtWidgets.QWidget):
            def __init__(self):
                super().__init__()
                self.scene = QtWidgets.QGraphicsScene(self)
                self.theme = PluginTheme("#333333")
                self._selected_index = self._selected_pair = None
                self.activated = []

            def kind_color(self, kind):
                return QtGui.QColor("#67cedd")

            def activate_peptide_contact(self, index):
                self.activated.append(index)

        self.owner = Owner()

    def tearDown(self):
        self.owner.scene.clear()
        self.owner.deleteLater()

    def test_two_contacts_in_one_pair_stay_individual_and_clickable(self):
        plan = _fixture()
        result = render_peptide_scene(self.owner, plan)
        pair = ("obj/-/A/ASP 231", "obj/-/P/ARG 11")
        self.assertEqual(result["pair_indices"][pair], [5, 7])
        self.assertEqual([edge.indices for edge in result["pair_edges"][pair]], [(5,), (7,)])
        self.assertEqual(set(result["number_items"]), {5, 7})
        self.assertEqual([len(items) for items in result["number_items"].values()], [2, 2])
        for items in result["number_items"].values():
            for item in items:
                item.edge.activate()
        self.assertEqual(self.owner.activated, [5, 5, 7, 7])
        self.owner._selected_index = 5
        for edge in result["pair_edges"][pair]:
            edge.refresh()
            self.assertEqual(edge.pen().color().alpha(), 255, "Selecting one record must not hide other overview contacts")

    def test_detail_contains_exactly_one_source_record_and_two_fragments(self):
        result = render_peptide_scene(self.owner, _fixture(detail=True))
        self.assertEqual(sum(len(v) for v in result["pair_edges"].values()), 1)
        self.assertEqual(result["fragments"], 2)
        self.assertEqual(set(result["number_items"]), {5})
        self.assertEqual(result["number_items"][5][0].mode, "detail")
        self.assertEqual({item.atom["id"] for item in result["atom_items"].values() if item.selected}, {"a", "n"})

    def test_source_bonds_charges_and_isolated_atoms_are_not_repaired(self):
        plan = _fixture()
        before = deepcopy(plan)
        result = render_peptide_scene(self.owner, plan)
        atoms = {item.atom["id"]: item for item in result["atom_items"].values()}
        self.assertTrue(atoms["o"].isolated)
        self.assertIn("未补造化学键", atoms["o"].toolTip())
        self.assertEqual(atoms["n"].atom["formal_charge"], 1)
        self.assertEqual(atoms["a"].atom["formal_charge"], -1)
        bonds = [item for item in self.owner.scene.items() if item.data(0) == "peptide_bond"]
        self.assertEqual(sorted(item.order for item in bonds), [1, 2])
        self.assertEqual(plan, before)

    def test_trace_breaks_are_separate_paths_and_scene_exports_all_numbers(self):
        if os.name == "nt" and QtWidgets.QApplication.platformName() != "windows":
            env = dict(os.environ, QT_QPA_PLATFORM="windows")
            child = subprocess.run(
                [sys.executable, "-m", "unittest", "tests.test_peptide_drawing.PeptideDrawingTests."
                 "test_trace_breaks_are_separate_paths_and_scene_exports_all_numbers"],
                cwd=Path(__file__).resolve().parents[1], env=env, capture_output=True,
                text=True, encoding="utf-8", errors="replace", timeout=30)
            self.assertEqual(child.returncode, 0, child.stdout + child.stderr)
            return
        plan = _fixture()
        render_peptide_scene(self.owner, plan)
        traces = [item for item in self.owner.scene.items() if item.data(0) == "peptide_contour"]
        self.assertEqual(len(traces), 2)
        image = QtGui.QImage(500, 360, QtGui.QImage.Format_ARGB32_Premultiplied)
        image.fill(QtGui.QColor("#333333"))
        painter = QtGui.QPainter(image)
        painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        self.owner.scene.render(painter)
        painter.end()
        self.assertEqual(image.pixelColor(0, 0), QtGui.QColor("#333333"))
        self.assertTrue(any(image.pixelColor(x, y) != QtGui.QColor("#333333")
                            for x in range(235, 265, 2) for y in range(85, 115, 2)))
        QtSvg = import_module(QtCore.__name__.split(".")[0] + ".QtSvg")
        buffer = QtCore.QBuffer()
        self.assertTrue(buffer.open(QtCore.QIODevice.WriteOnly))
        generator = QtSvg.QSvgGenerator()
        generator.setOutputDevice(buffer)
        generator.setSize(QtCore.QSize(500, 360))
        generator.setViewBox(QtCore.QRect(0, 0, 500, 360))
        painter = QtGui.QPainter(generator)
        self.owner.scene.render(painter)
        painter.end()
        xml = ElementTree.fromstring(bytes(buffer.data()))
        buffer.close()
        text = " ".join(xml.itertext())
        self.assertIn("06", text)
        self.assertIn("08", text)

    def test_duplicate_source_record_fails_instead_of_silent_overwrite(self):
        plan = _fixture()
        plan["contacts"][1]["index"] = 5
        with self.assertRaisesRegex(ValueError, "重复"):
            render_peptide_scene(self.owner, plan)

    def test_real_mouse_release_can_queue_a_scene_rebuild(self):
        result = render_peptide_scene(self.owner, _fixture())
        label = result["number_items"][7][0]
        view = QtWidgets.QGraphicsView(self.owner.scene)
        view.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        view.resize(600, 440)
        view.show()
        self.app.processEvents()
        target = view.mapFromScene(label.sceneBoundingRect().center())
        activated = []
        def rebuild(index):
            activated.append(index)
            self.owner.scene.clear()
        self.owner.activate_peptide_contact = rebuild
        QtTest = import_module(QtCore.__name__.split(".")[0] + ".QtTest")
        QtTest.QTest.mouseClick(view.viewport(), QtCore.Qt.LeftButton, pos=target)
        self.app.processEvents()
        self.assertEqual(activated, [7])
        self.assertFalse(self.owner.scene.items())
        view.close()
        view.deleteLater()

    def test_water_index_and_detail_use_both_legs_not_endpoint_distance(self):
        plan = _fixture(detail=True)
        row = plan["contacts"][0]["row"]
        row.update(type="water_bridge", distance=4.8, water_residue="obj/-/W/HOH 18", water_id="w18",
                   geometry=dict(leg_a=dict(distance=2.9), leg_b=dict(distance=3.1), water_angle=110))
        result = render_peptide_scene(self.owner, plan)
        item = result["number_items"][5][0]
        self.assertIn("经水", item.toolTip())
        self.assertIn("HOH 18", item.toolTip())
        self.assertIn("A–水 2.90 Å / 水–B 3.10 Å", item.toolTip())
        self.assertIn("两端原子间距 4.80 Å", item.toolTip())
        QtSvg = import_module(QtCore.__name__.split(".")[0] + ".QtSvg")
        buffer = QtCore.QBuffer()
        self.assertTrue(buffer.open(QtCore.QIODevice.WriteOnly))
        generator = QtSvg.QSvgGenerator()
        generator.setOutputDevice(buffer)
        generator.setSize(QtCore.QSize(500, 360))
        painter = QtGui.QPainter(generator)
        self.owner.scene.render(painter)
        painter.end()
        text = " ".join(ElementTree.fromstring(bytes(buffer.data())).itertext())
        buffer.close()
        self.assertIn("2.90 / 3.10 Å", text)
        self.assertNotIn("4.80", text)

    def test_long_number_uses_layout_radius_and_survives_vector_export(self):
        plan = _fixture()
        plan["contacts"][0].update(number="1000", radius=26)
        result = render_peptide_scene(self.owner, plan)
        label = result["number_items"][5][0]
        self.assertGreaterEqual(label.radius, 26)
        self.assertGreaterEqual(label.boundingRect().width(), 52)
        self.assertEqual(label.edge.number, "1000")

    def test_same_chain_region_titles_have_explicit_roles_and_legible_distinct_colors(self):
        for base in ("#333333", "#f0f0f0"):
            with self.subTest(base=base):
                self.owner.scene.clear()
                self.owner.theme = PluginTheme(base)
                plan = _regional_fixture()
                before = deepcopy(plan)
                rendered = render_peptide_scene(self.owner, plan)
                titles = rendered["node_items"]
                colors = set()
                for entry in plan["fragments"]:
                    side = entry["analysis_side"]
                    item = titles[entry["occurrence"]]
                    self.assertIn(side + (" 选取" if side == "B" else " 受体"), item.text)
                    self.assertIn("A链", item.text, "The original chain must remain visible on both sides")
                    self.assertIn("选取区域 B" if side == "B" else "受体区域 A", item.toolTip())
                    self.assertIn(entry["key"], item.toolTip())
                    self.assertEqual(item.data(2), side)
                    color = self.owner.theme.values[item.color]
                    colors.add(color)
                    self.assertGreaterEqual(_contrast(color, base), 4.5)
                    self.assertFalse(item.background)
                self.assertEqual(len(colors), 2)
                self.assertEqual(plan, before, "Rendering must not rewrite target, contact or chemistry metadata")
                for items in rendered["pair_edges"].values():
                    for edge in items:
                        self.assertEqual(edge.pen().color(), self.owner.kind_color("hbond"))
                        self.assertIn("受体区域 A", edge.toolTip())
                        self.assertIn("选取区域 B", edge.toolTip())
                self.assertEqual({item.atom["id"]: item.data(2) for item in rendered["atom_items"].values()},
                                 dict(n="B", c="B", o="B", a="A", b="A"))

    def test_regional_trace_follows_analysis_side_without_decorative_strokes(self):
        for side in ("A", "B"):
            with self.subTest(side=side):
                self.owner.scene.clear()
                plan = _regional_fixture(trace_side=side)
                render_peptide_scene(self.owner, plan)
                color = QtGui.QColor(self.owner.theme.values["side_" + side.lower()])
                traces = [item for item in self.owner.scene.items() if item.data(0) == "peptide_contour"]
                self.assertTrue(traces)
                for trace in traces:
                    self.assertEqual(trace.pen().color(), color)
                    self.assertEqual(trace.data(1), side)
                markers = [item for item in self.owner.scene.items() if item.data(0) == "peptide_region_trace_marker"]
                self.assertEqual(len(markers), 1)
                self.assertEqual(markers[0].brush().color(), color)
                accents = [item for item in self.owner.scene.items() if item.data(0) == "peptide_region_accent"]
                self.assertEqual(accents, [])

    def test_regional_detail_vector_export_retains_both_roles_chain_identity_and_contact(self):
        if os.name == "nt" and QtWidgets.QApplication.platformName() != "windows":
            # Windows' offscreen Helvetica font engine reports text bounds
            # around (100000,100000), so Qt culls baseline text before SVG
            # painting. Check actual export in a native isolated interpreter;
            # no widget is shown and no existing PyMOL process is involved.
            env = dict(os.environ, QT_QPA_PLATFORM="windows")
            child = subprocess.run(
                [sys.executable, "-m", "unittest", "tests.test_peptide_drawing.PeptideDrawingTests."
                 "test_regional_detail_vector_export_retains_both_roles_chain_identity_and_contact"],
                cwd=Path(__file__).resolve().parents[1], env=env, capture_output=True,
                text=True, encoding="utf-8", errors="replace", timeout=30)
            self.assertEqual(child.returncode, 0, child.stdout + child.stderr)
            return
        rendered = render_peptide_scene(self.owner, _regional_fixture(detail=True))
        self.assertEqual(set(rendered["number_items"]), {5})
        self.assertEqual(rendered["fragments"], 2)
        QtSvg = import_module(QtCore.__name__.split(".")[0] + ".QtSvg")
        buffer = QtCore.QBuffer()
        self.assertTrue(buffer.open(QtCore.QIODevice.WriteOnly))
        generator = QtSvg.QSvgGenerator()
        generator.setOutputDevice(buffer)
        generator.setSize(QtCore.QSize(500, 360))
        generator.setViewBox(QtCore.QRect(0, 0, 500, 360))
        painter = QtGui.QPainter(generator)
        self.owner.scene.render(painter)
        painter.end()
        text = " ".join(" ".join(ElementTree.fromstring(bytes(buffer.data())).itertext()).split())
        text_compact = text.replace(" ", "")
        buffer.close()
        for label in ("B 选取", "A 受体", "ARG 11", "ASP 231", "A链", "3.21"):
            self.assertIn(label.replace(" ", ""), text_compact)

    def test_nonregional_titles_and_trace_keep_existing_appearance(self):
        plan = _regional_fixture()
        plan["diagram_regions"] = False
        rendered = render_peptide_scene(self.owner, plan)
        self.assertFalse(any(item.data(0) == "peptide_region_accent" for item in self.owner.scene.items()))
        self.assertTrue(all(item.color == "text" for item in rendered["node_items"].values()))
        self.assertTrue(all(item.data(2) is None for item in rendered["atom_items"].values()))
        for trace in self.owner.scene.items():
            if trace.data(0) == "peptide_contour":
                self.assertEqual(trace.pen().color(), QtGui.QColor(self.owner.theme.values["side_b"]))


if __name__ == "__main__":
    unittest.main()
