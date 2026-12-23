"""Assignments move whole drawings and are selected by actual contact paths."""

from copy import deepcopy
import math
import unittest
from unittest.mock import patch

from interaction_inspector.diagram_placement import (
    port_objective,
    swapped_orders,
    search_assignments,
    routed_objective,
    choose_routed_assignment,
    optimize_cyclic_order_2opt,
    procrustes_align_2d,
)
from interaction_inspector.peptide_layout import (
    _open_short_contact_gaps,
    _endpoints,
    layout_peptide,
    _NoSpace,
)


def plan(paths):
    return dict(contacts=[dict(index=i, number=str(i+1), points=points,
                               row=dict(source_id="row-"+str(i)))
                          for i, points in enumerate(paths)],
                diagnostics=dict(node_overlaps=0, label_overlaps=0, route_obstacles=0))


class DiagramPlacementTests(unittest.TestCase):
    def test_full_pair_exchanges_can_reorder_nonadjacent_receptor_slots(self):
        order = ("left", "middle", "right", "far")
        self.assertIn(("far", "middle", "right", "left"), list(swapped_orders(order)))
        source = [(0., 0.), (0., 20.), (0., 40.), (0., 60.)]
        slots = {"left": (50., 0.), "middle": (50., 20.),
                 "right": (50., 40.), "far": (50., 60.)}
        initial = ("far", "right", "middle", "left")
        score = lambda value: port_objective([(point, slots[key]) for point, key in zip(source, value)])
        candidates = search_assignments(initial, swapped_orders, score)
        self.assertEqual(candidates[0], initial)
        self.assertEqual(min(score(candidate)[0] for candidate in candidates), 0)
        self.assertEqual(candidates, search_assignments(initial, swapped_orders, score))
        self.assertTrue(all(set(candidate) == set(initial) for candidate in candidates))

    def test_routed_comparison_rejects_a_cheap_candidate_with_more_crossings(self):
        clear = plan([[(10., 10.), (90., 10.)], [(10., 90.), (90., 90.)]])
        crossed = plan([[(10., 10.), (90., 90.)], [(10., 90.), (90., 10.)]])
        source = deepcopy((clear, crossed))
        selected = choose_routed_assignment("original", ["cheap"],
                    lambda state: deepcopy(clear if state == "original" else crossed))
        self.assertFalse(selected["diagnostics"]["placement_changed"])
        self.assertEqual(routed_objective(selected)[1], 0)
        self.assertEqual((clear, crossed), source)

    def test_actual_assignment_improves_crossing_and_length_without_dropping_rows(self):
        crossed = plan([[(10., 10.), (90., 90.)], [(10., 90.), (90., 10.)]])
        clear = plan([[(10., 10.), (90., 10.)], [(10., 90.), (90., 90.)]])
        selected = choose_routed_assignment("old", ["swapped"],
                    lambda state: deepcopy(crossed if state == "old" else clear))
        diagnostic = selected["diagnostics"]
        self.assertTrue(diagnostic["placement_changed"])
        self.assertEqual((diagnostic["placement_crossings_before"], diagnostic["placement_crossings_after"]), (1, 0))
        self.assertLess(diagnostic["placement_length_after"], diagnostic["placement_length_before"])
        self.assertEqual([c["row"] for c in selected["contacts"]], [c["row"] for c in crossed["contacts"]])

    def test_less_crossing_cannot_buy_excessive_loop_length_or_obstacle_hits(self):
        crossed = plan([[(10., 10.), (90., 90.)], [(10., 90.), (90., 10.)]])
        distant = plan([[(10., 10.), (10., -1000.), (90., 10.)],
                        [(10., 90.), (90., 90.)]])
        blocked = plan([[(10., 10.), (90., 10.)], [(10., 90.), (90., 90.)]])
        blocked["diagnostics"]["route_obstacles"] = 1
        choices = {"original": crossed, "distant": distant, "blocked": blocked}
        selected = choose_routed_assignment("original", ["distant", "blocked"],
                    lambda state: deepcopy(choices[state]))
        self.assertFalse(selected["diagnostics"]["placement_changed"])
        self.assertEqual(selected["diagnostics"]["placement_evaluations"], 3)

    def test_routed_search_has_a_deterministic_candidate_budget(self):
        fixture = plan([[(0., 0.), (40., 0.)]])
        calls = []
        def build(state):
            calls.append(state)
            if state == "no-space":
                raise ValueError("outward title has no room")
            return deepcopy(fixture)
        selected = choose_routed_assignment("original", ["no-space", "one", "two", "three"],
                                            build, max_extra=2)
        self.assertEqual(calls, ["original", "no-space", "one", "two"])
        self.assertEqual(selected["diagnostics"]["placement_evaluations"], 3)

    def test_alternative_feasible_assignment_is_tried_before_growing_canvas(self):
        fixture = plan([[(0., 0.), (40., 0.)]])
        def build(state):
            if state == "original":
                raise ValueError("outward title has no room")
            return deepcopy(fixture)
        selected = choose_routed_assignment("original", ["original", "swapped"], build)
        self.assertFalse(selected["diagnostics"]["placement_baseline_feasible"])
        self.assertIsNone(selected["diagnostics"]["placement_crossings_before"])
        self.assertIsNone(selected["diagnostics"]["placement_length_before"])
        self.assertEqual(selected["diagnostics"]["placement_crossings_after"], 0)
        self.assertTrue(selected["diagnostics"]["placement_changed"])

    def test_cyclic_2opt_eliminates_crossings_and_procrustes_aligns_targets(self):
        anchors = {"a": [(0., 0.)], "b": [(0., 20.)], "c": [(0., 40.)], "d": [(0., 60.)]}
        slots = [(50., 0.), (50., 20.), (50., 40.), (50., 60.)]
        ordered = optimize_cyclic_order_2opt(["d", "c", "b", "a"], anchors, slots)
        self.assertEqual(
            port_objective([(anchors[k][0], s) for k, s in zip(ordered, slots)])[0],
            0,
        )
        poses = procrustes_align_2d([(-1., 0.), (1., 0.)], [(0., -1.), (0., 1.)])
        self.assertEqual(len(poses), 2)
        flip, angle = poses[0]
        self.assertIn(flip, (1.0, -1.0))
        self.assertAlmostEqual(abs(angle), math.pi / 2, places=5)

    def test_one_crossing_does_not_buy_many_meaningless_bends(self):
        crossed = plan([[(0., 0.), (80., 80.)], [(0., 80.), (80., 0.)]])
        zigzag = [(float(x), 20. if x % 20 else 0.) for x in range(0, 81, 10)]
        clear = plan([zigzag, [(0., 80.), (80., 80.)]])
        selected = choose_routed_assignment("straight", ["zigzag"],
            lambda state: deepcopy(crossed if state == "straight" else clear))
        self.assertFalse(selected["diagnostics"]["placement_changed"])
        self.assertEqual(selected["contacts"], crossed["contacts"])

    def test_gap_preflight_moves_only_a_bounded_complete_drawing(self):
        def node(key, point, bounds, role):
            return dict(key=key, occurrence=key, fragment=dict(source_atom=(1., 2., 3.)),
                        positions={key: point, key+"2": (point[0]+4., point[1]+3.)}, ports=[],
                        center=point, bounds=bounds, role=role,
                        title=dict(point=(point[0], bounds[1]-8.),
                                   bounds=(point[0]-20., bounds[1]-24., 40., 20.)))
        ligand = node("L", (200., 230.), (180., 210., 80., 50.), "ligand")
        receptor = node("R", (140., 160.), (100., 100., 70., 100.), "receptor")
        original = deepcopy((ligand, receptor))
        row = dict(index=3, ligand_ids=["L"], receptor_ids=["R"], type="hbond")
        count = _open_short_contact_gaps([ligand, receptor], [(row, ligand, receptor)],
                                        (285., 100., 40., 200.), 400., 400.)
        self.assertEqual(count, 1)
        for before, after in zip(original, (ligand, receptor)):
            delta = tuple(after["center"][i]-before["center"][i] for i in (0, 1))
            self.assertLessEqual(math.hypot(*delta), 40.+1.e-6)
            for atom_id, p in before["positions"].items():
                self.assertEqual(after["positions"][atom_id], (p[0]+delta[0], p[1]+delta[1]))
            self.assertEqual(after["fragment"], before["fragment"])
        self.assertGreater(math.dist(*_endpoints(row, ligand, receptor)),
                           math.dist(*_endpoints(row, *original)))

    def test_dense_inner_contour_tries_width_when_height_cannot_open_side_strips(self):
        model = dict(rows=[dict(index=i, ligandFragment="inner"+str(i),
                               receptorFragment="outer"+str(i)) for i in range(19)])
        original = deepcopy(model)
        calls = []
        def build(_model, width, height, _state):
            calls.append((width, height))
            if width < 1600.:
                raise _NoSpace("local captions need horizontal strips")
            return dict(width=width, height=height, contacts=[], diagnostics={})
        with patch("interaction_inspector.peptide_layout._peptide_assignments", return_value=["original"]), \
             patch("interaction_inspector.peptide_layout._peptide_orders", return_value="original"), \
             patch("interaction_inspector.peptide_layout._overview", side_effect=build):
            result = layout_peptide(model)
        self.assertEqual(len(calls), 4)
        self.assertEqual(calls[0][0], 1000.)
        self.assertTrue(all(width == 1000. for width, _height in calls[:3]))
        self.assertGreater(result["width"], 1600.)
        self.assertTrue(result["diagnostics"]["aspect_fallback"])
        self.assertEqual(model, original)

    def test_successful_compact_plan_is_not_changed_by_dense_aspect_fallback(self):
        model = dict(rows=[dict(index=i, ligandFragment="inner"+str(i),
                               receptorFragment="outer"+str(i)) for i in range(19)])
        compact = dict(width=1000., height=1102., contacts=[], diagnostics={})
        with patch("interaction_inspector.peptide_layout._peptide_assignments", return_value=["original"]), \
             patch("interaction_inspector.peptide_layout._overview", return_value=compact) as build:
            result = layout_peptide(model)
        self.assertEqual(build.call_count, 1)
        self.assertEqual(result["width"], 1000.)
        self.assertNotIn("aspect_fallback", result["diagnostics"])

    def test_third_compact_height_wins_before_a_wider_dense_contour(self):
        model = dict(rows=[dict(index=i, ligandFragment="inner"+str(i),
                               receptorFragment="outer"+str(i)) for i in range(19)])
        calls = []
        def build(_model, width, height, _state):
            calls.append((width, height))
            if len(calls) < 3:
                raise _NoSpace("needs one more compact height")
            return dict(width=width, height=height, contacts=[], diagnostics={})
        with patch("interaction_inspector.peptide_layout._peptide_assignments", return_value=["original"]), \
             patch("interaction_inspector.peptide_layout._overview", side_effect=build):
            result = layout_peptide(model)
        self.assertEqual(len(calls), 3)
        self.assertTrue(all(width == 1000. for width, _height in calls))
        self.assertEqual(result["width"], 1000.)
        self.assertNotIn("aspect_fallback", result["diagnostics"])


if __name__ == "__main__":
    unittest.main()
