"""Assignments move whole drawings and are selected by actual contact paths."""

from copy import deepcopy
import math
import unittest
from unittest.mock import patch

from interaction_inspector.diagram_placement import (port_objective,
    swapped_orders, search_assignments, routed_objective, choose_routed_assignment,
    refine_contact_labels)
from interaction_inspector.peptide_layout import (_segment_box, _route,
    _open_short_contact_gaps, _endpoints, layout_peptide, _NoSpace)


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

    def test_number_relocation_never_covers_a_foreign_contact_path(self):
        contacts = [dict(index=5, number="06", label=(90., 120.), label_bounds=(74., 104., 32., 32.),
                         points=[(20., 35.), (90., 120.), (160., 35.)], row=dict(source="six")),
                    dict(index=8, number="09", label=(200., 50.), label_bounds=(184., 34., 32., 32.),
                         points=[(0., 50.), (200., 50.), (220., 50.)], row=dict(source="nine"))]
        before = deepcopy(contacts)
        obstacles = [[contacts[1]["label_bounds"]], [contacts[0]["label_bounds"]]]
        metrics = refine_contact_labels(contacts, obstacles, [], 240., 180., _segment_box)
        for i, contact in enumerate(contacts):
            self.assertEqual((contact["index"], contact["number"], contact["row"]),
                             (before[i]["index"], before[i]["number"], before[i]["row"]))
            self.assertEqual((contact["points"][0], contact["points"][-1]),
                             (before[i]["points"][0], before[i]["points"][-1]))
            for other in contacts[:i]+contacts[i+1:]:
                self.assertFalse(any(_segment_box(a, b, contact["label_bounds"])
                                     for a, b in zip(other["points"], other["points"][1:])))
        self.assertEqual(metrics["route_obstacles_after"], 0)

    def test_number_relocation_can_remove_a_bad_anchor_without_losing_contact(self):
        contacts = [dict(index=1, number="02", label=(90., 130.), label_bounds=(74., 114., 32., 32.),
                         points=[(20., 30.), (90., 130.), (160., 30.)], row=dict(type="hbond")),
                    dict(index=4, number="05", label=(200., 90.), label_bounds=(184., 74., 32., 32.),
                         points=[(0., 90.), (200., 90.), (220., 90.)], row=dict(type="salt_bridge"))]
        original = deepcopy(contacts)
        obstacles = [[contacts[1]["label_bounds"]], [contacts[0]["label_bounds"]]]
        metrics = refine_contact_labels(contacts, obstacles, [], 240., 180., _segment_box)
        self.assertGreater(metrics["number_anchors_improved"], 0)
        self.assertLess(routed_objective(plan([c["points"] for c in contacts]))[1],
                        routed_objective(plan([c["points"] for c in original]))[1])
        self.assertEqual([c["row"] for c in contacts], [c["row"] for c in original])

    def test_joint_number_exchange_retains_identity_and_clears_a_crossed_fan(self):
        contacts = [dict(index=6, number="12", label=(160., 100.), label_bounds=(144., 84., 32., 32.),
                         points=[(20., 40.), (160., 100.), (210., 40.)], row=dict(source="twelve")),
                    dict(index=12, number="15", label=(60., 40.), label_bounds=(44., 24., 32., 32.),
                         points=[(20., 100.), (60., 40.), (210., 100.)], row=dict(source="fifteen"))]
        obstacles = [[contacts[1]["label_bounds"]], [contacts[0]["label_bounds"]]]
        for contact, avoid in zip(contacts, obstacles):
            a, p, b = contact["points"]
            contact["points"] = _route(a, p, avoid, 240., 160.)+_route(p, b, avoid, 240., 160.)[1:]
        original = deepcopy(contacts)
        before = routed_objective(plan([c["points"] for c in contacts]))
        result = refine_contact_labels(contacts, obstacles, [], 240., 160., _segment_box, route=_route)
        self.assertEqual(result["route_obstacles_after"], 0)
        self.assertLess(routed_objective(plan([c["points"] for c in contacts]))[1], before[1])
        for source, contact in zip(original, contacts):
            self.assertEqual((contact["index"], contact["number"], contact["row"]),
                             (source["index"], source["number"], source["row"]))
            self.assertEqual((contact["points"][0], contact["points"][-1]),
                             (source["points"][0], source["points"][-1]))

    def test_final_foreign_number_hit_is_repaired_against_final_rectangles(self):
        contacts = [dict(index=0, number="01", label=(170., 50.), label_bounds=(154., 34., 32., 32.),
                         points=[(10., 50.), (170., 50.), (210., 50.)], row=dict(source="one")),
                    dict(index=2, number="03", label=(80., 50.), label_bounds=(64., 34., 32., 32.),
                         points=[(80., 10.), (80., 50.), (80., 90.)], row=dict(source="three"))]
        originals = deepcopy(contacts)
        obstacles = [[contacts[1]["label_bounds"]], [contacts[0]["label_bounds"]]]
        result = refine_contact_labels(contacts, obstacles, [], 240., 140., _segment_box, route=_route)
        self.assertEqual(result["route_obstacles_after"], 0)
        self.assertGreater(result["final_routes_repaired"]+result["number_anchors_improved"], 0)
        self.assertEqual([c["row"] for c in contacts], [c["row"] for c in originals])

    def test_straight_number_can_use_a_narrow_proximal_free_interval(self):
        contact = dict(index=15, number="16", label=(100., 120.),
                       label_bounds=(84., 104., 32., 32.),
                       points=[(20., 35.), (100., 120.), (190., 35.)],
                       row=dict(source_id="immutable", type="hydrophobic"))
        original = deepcopy(contact)
        # Endpoint structures are legal for the line, but never for its number.
        reserves = [(0., 0., 140., 70.), (212., 0., 25., 70.)]
        result = refine_contact_labels([contact], [[]], reserves, 240., 180., _segment_box)
        self.assertEqual(contact["label"][1], 35.)
        self.assertGreater(contact["label"][0], 159.)
        self.assertEqual(result["route_obstacles_after"], 0)
        self.assertGreater(result["straight_number_anchors"], 0)
        self.assertEqual((contact["index"], contact["number"], contact["row"]),
                         (original["index"], original["number"], original["row"]))
        self.assertEqual((contact["points"][0], contact["points"][-1]),
                         (original["points"][0], original["points"][-1]))

    def test_one_crossing_does_not_buy_many_meaningless_bends(self):
        crossed = plan([[(0., 0.), (80., 80.)], [(0., 80.), (80., 0.)]])
        zigzag = [(float(x), 20. if x % 20 else 0.) for x in range(0, 81, 10)]
        clear = plan([zigzag, [(0., 80.), (80., 80.)]])
        selected = choose_routed_assignment("straight", ["zigzag"],
            lambda state: deepcopy(crossed if state == "straight" else clear))
        self.assertFalse(selected["diagnostics"]["placement_changed"])
        self.assertEqual(selected["contacts"], crossed["contacts"])

    def test_short_gap_keeps_interaction_straight_with_a_nearby_number(self):
        contact = dict(index=0, number="01", label=(160., 90.),
                       label_bounds=(144., 74., 32., 32.),
                       points=[(100., 140.), (160., 90.), (50., 70.)],
                       row=dict(source_id="same-source"))
        original = deepcopy(contact)
        bodies = [(80., 120., 80., 50.), (10., 10., 70., 100.)]
        result = refine_contact_labels([contact], [[]], bodies, 200., 200., _segment_box, route=_route)
        from interaction_inspector.diagram_routes import path_bends
        self.assertEqual(path_bends(contact["points"]), 0)
        self.assertTrue(contact["number_offset"])
        self.assertLessEqual(sum(math.dist(a, b) for a, b in
            zip(contact["number_leader"], contact["number_leader"][1:])), 72.)
        self.assertFalse(any(_segment_box(a, b, body) for a, b in
            zip(contact["number_leader"], contact["number_leader"][1:]) for body in bodies))
        self.assertEqual(contact["row"], original["row"])
        self.assertEqual(result["route_obstacles_after"], 0)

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
