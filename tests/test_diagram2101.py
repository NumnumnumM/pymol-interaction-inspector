"""The inner chemistry ring has inward names without changing target identity."""
from copy import deepcopy
import math
import unittest

from interaction_inspector.diagram_regions import annotate_region_model, annotate_region_plan
from interaction_inspector.diagram_placement import refine_contact_labels
from interaction_inspector.peptide_layout import layout_peptide, _endpoints, _route, _segment_box
from interaction_inspector.peptide_model import build_peptide_model, peptide_candidates
from tests.test_peptide_model import fixture


def overlap(a, b):
    return (a[0] < b[0]+b[2] and a[0]+a[2] > b[0]
            and a[1] < b[1]+b[3] and a[1]+a[3] > b[1])


def center(box):
    return box[0]+box[2]/2, box[1]+box[3]/2


class Diagram2101Tests(unittest.TestCase):
    def plan(self, central_side="B", visible=None, detail=None):
        structure, rows = fixture()
        candidate = next(c for c in peptide_candidates(structure) if c["side"] == central_side)
        original = deepcopy((structure, rows, candidate))
        model = annotate_region_model(build_peptide_model(structure, rows, candidate, visible), structure)
        plan = annotate_region_plan(layout_peptide(model, detail_index=detail), model)
        self.assertEqual((structure, rows, candidate), original)
        return structure, rows, plan

    def assert_source_identity(self, plan, rows, expected):
        self.assertEqual({c["index"] for c in plan["contacts"]}, set(expected))
        self.assertEqual(len(plan["contacts"]), len(expected))
        for contact in plan["contacts"]:
            source = rows[contact["index"]]
            self.assertEqual(contact["row"]["a_ids"], source["a_ids"])
            self.assertEqual(contact["row"]["b_ids"], source["b_ids"])
            self.assertEqual(contact["row"]["atom_pairs"], source["atom_pairs"])
            row = contact["row"]
            possible = [(left, right) for left in plan["fragments"] for right in plan["fragments"]
                        if left["role"] == "ligand" and left["key"] == row["ligandFragment"]
                        and right["role"] == "receptor" and right["key"] == row["receptorFragment"]]
            self.assertTrue(any(all(math.dist(p, q) < 1.e-5 for p, q in zip(
                _endpoints(row, left, right), (contact["points"][0], contact["points"][-1])))
                for left, right in possible))

    def test_caption_direction_follows_depiction_role_even_after_manual_a_contour(self):
        for central_side in ("B", "A"):
            with self.subTest(central_side=central_side):
                structure, rows, plan = self.plan(central_side)
                self.assert_source_identity(plan, rows, range(len(rows)))
                analytical = {atom_id: side for side in ("A", "B")
                              for atom_id in structure["ids_"+side.lower()]}
                for node in plan["fragments"]:
                    title, body = node["title"], node["bounds"]
                    caption, core = center(title["bounds"]), title["layout_center"]
                    origin = center(body)
                    outward = (origin[0]-core[0], origin[1]-core[1])
                    projection = sum((caption[k]-origin[k])*outward[k] for k in (0, 1))
                    radial_gain = math.dist(caption, core)-math.dist(origin, core)
                    inward = node["role"] == "ligand"
                    self.assertLess(projection, 0) if inward else self.assertGreater(projection, 0)
                    self.assertLess(radial_gain, 0) if inward else self.assertGreater(radial_gain, 0)
                    self.assertEqual(title["placement"], "inward" if inward else "outward")
                    self.assertFalse(overlap(body, title["bounds"]))
                    gap = lambda a,b: math.hypot(max(a[0]-b[0]-b[2],b[0]-a[0]-a[2],0.),
                                                max(a[1]-b[1]-b[3],b[1]-a[1]-a[3],0.))
                    own_gap = gap(body,title["bounds"])
                    self.assertLessEqual(own_gap,24.+1.e-5)
                    self.assertFalse(title.get("leader"))
                    self.assertTrue(all(gap(other["bounds"],title["bounds"])+1.e-5>=own_gap
                                        for other in plan["fragments"] if other is not node))
                    side = analytical[node["fragment"]["atoms"][0]["id"]]
                    self.assertEqual(node["analysis_side"], side)
                    if inward:
                        self.assertEqual(side, central_side)
                    for protected in plan["diagnostics"].get("protected_bounds", []):
                        self.assertFalse(overlap(title["bounds"], protected))

    def test_filter_and_detail_preserve_source_numbering_and_exact_atom_endpoints(self):
        _, rows, overview = self.plan()
        original_numbers = {c["index"]: c["number"] for c in overview["contacts"]}
        for visible, detail in (([0, 2, 4], None), (None, 2)):
            with self.subTest(visible=visible, detail=detail):
                _, source, plan = self.plan(visible=visible, detail=detail)
                expected = [detail] if detail is not None else visible
                self.assert_source_identity(plan, source, expected)
                for contact in plan["contacts"]:
                    self.assertEqual(contact["number"], original_numbers[contact["index"]])
                if detail is not None:
                    self.assertEqual(len(plan["fragments"]), 2)
                self.assertEqual(source, rows)

    def test_number_paths_have_no_collinear_backtracking(self):
        _, _, plan = self.plan()
        for contact in plan["contacts"]:
            for a, b, c in zip(contact["points"], contact["points"][1:], contact["points"][2:]):
                u, v = (b[0]-a[0], b[1]-a[1]), (c[0]-b[0], c[1]-b[1])
                product = math.hypot(*u)*math.hypot(*v)
                if product and abs(u[0]*v[1]-u[1]*v[0]) < product*1.e-6:
                    self.assertGreaterEqual(u[0]*v[0]+u[1]*v[1], 0)

    def test_short_chemical_gap_keeps_true_interaction_straight_with_an_adjacent_number(self):
        # The exact atom-to-atom gap is open, but no full 32px number disc
        # can fit on it. Its annotation must not turn chemistry into a V.
        bodies = [(80.,80.,35.,40.), (125.,80.,35.,40.)]
        source = dict(index=19, number="20", label=(120.,160.),
                      label_bounds=(104.,144.,32.,32.),
                      points=[(100.,100.),(120.,160.),(140.,100.)],
                      row=dict(source_id="original-record",type="hbond",status="candidate",
                               a_ids=["left:OD1"],b_ids=["right:NZ"]))
        contact = deepcopy(source)
        refine_contact_labels([contact], [[]], bodies, 300, 260, _segment_box, route=_route)
        self.assertEqual(contact["row"], source["row"])
        self.assertEqual((contact["index"],contact["number"]),(19,"20"))
        self.assertEqual((contact["points"][0],contact["points"][-1]),((100.,100.),(140.,100.)))
        self.assertAlmostEqual(sum(math.dist(a,b) for a,b in zip(contact["points"],contact["points"][1:])),40.)
        self.assertTrue(contact["number_offset"])
        leader = contact["number_leader"]
        self.assertEqual(leader[-1],contact["label"])
        self.assertLessEqual(sum(math.dist(a,b) for a,b in zip(leader,leader[1:])),72.)
        self.assertFalse(any(overlap(contact["label_bounds"],body) for body in bodies))
        self.assertFalse(any(_segment_box(a,b,body) for a,b in zip(leader,leader[1:]) for body in bodies))


if __name__ == "__main__":
    unittest.main()
