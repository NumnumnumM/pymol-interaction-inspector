"""Actual line geometry, bounded rerouting and immutable chemical anchors."""

from copy import deepcopy
import unittest

from interaction_inspector.diagram_routes import (pair_metrics, route_metrics,
    optimize_contact_routes, simplify_contact_routes, path_bends)
from interaction_inspector.peptide_layout import _route, _segment_box


class DiagramRouteTests(unittest.TestCase):
    def test_crossings_are_measured_and_shared_atom_is_legitimate(self):
        self.assertEqual(pair_metrics([(0, 0), (10, 10)], [(0, 10), (10, 0)]), (1, 0, 0.))
        self.assertEqual(pair_metrics([(0, 0), (10, 10)], [(0, 0), (10, 0)]), (0, 0, 0.))
        # An intersection on a bend is still an intersection, counted once.
        self.assertEqual(pair_metrics([(0, 0), (5, 5), (10, 10)],
                                      [(0, 10), (10, 0)])[0], 1)
        self.assertEqual(pair_metrics([(0, 0), (0, 0), (10, 0)],
                                      [(0, 3), (10, 3)]), (0, 0, 0.))

    def test_coincident_stems_report_real_length_separately(self):
        self.assertEqual(pair_metrics([(0, 0), (10, 0)], [(5, 0), (15, 0)]), (0, 1, 5.))
        self.assertEqual(pair_metrics([(0, 0), (10, 0)], [(15, 0), (5, 0)]), (0, 1, 5.))
        self.assertEqual(pair_metrics([(0, 0), (10, 0)], [(10, 0), (20, 0)]), (0, 0, 0.))

    def test_optimizer_removes_crossing_without_moving_endpoint_or_number(self):
        contacts = [dict(index=7, number="8", label=(70, 70),
                         points=[(30, 30), (70, 70), (150, 150)],
                         row=dict(type="water_bridge", water_id="original:water")),
                    dict(index=19, number="20", label=(60, 120),
                         points=[(30, 150), (60, 120), (150, 30)], row=dict(type="hbond"))]
        original = deepcopy(contacts)
        metrics = optimize_contact_routes(contacts, [[], []], 220, 220, _route, _segment_box)
        self.assertEqual(metrics["crossings_before"], 1)
        self.assertEqual(metrics["crossings_after"], 0)
        self.assertEqual(route_metrics(contacts)["crossings"], 0)
        self.assertEqual(metrics["route_obstacles"], 0)
        for source, contact in zip(original, contacts):
            self.assertEqual(contact["points"][0], source["points"][0])
            self.assertEqual(contact["points"][-1], source["points"][-1])
            self.assertIn(source["label"], contact["points"])
            self.assertEqual({k: v for k, v in contact.items() if k != "points"},
                             {k: v for k, v in source.items() if k != "points"})
        repeated = deepcopy(original)
        self.assertEqual(metrics, optimize_contact_routes(repeated, [[], []], 220, 220, _route, _segment_box))
        self.assertEqual(contacts, repeated)

    def test_a_clear_path_never_buys_an_obstacle_hit_to_avoid_a_crossing(self):
        contacts = [dict(index=0, label=(70, 70), points=[(30, 30), (70, 70), (150, 150)]),
                    dict(index=1, label=(60, 120), points=[(30, 150), (60, 120), (150, 30)])]
        obstacles = [[(155, 5, 55, 70), (5, 155, 100, 55)], [(155, 5, 55, 70)]]
        metrics = optimize_contact_routes(contacts, obstacles, 220, 220, _route, _segment_box)
        self.assertEqual(metrics["route_obstacles"], 0)
        self.assertLessEqual(metrics["crossings_after"], metrics["crossings_before"])
        for contact, boxes in zip(contacts, obstacles):
            self.assertFalse(any(_segment_box(a, b, box)
                                 for a, b in zip(contact["points"], contact["points"][1:]) for box in boxes))

    def test_contacts_at_one_atom_fan_out_without_coincident_stems(self):
        contacts = [dict(index=0, label=(70, 70), points=[(20, 20), (70, 70), (180, 180)]),
                    dict(index=1, label=(100, 100), points=[(20, 20), (100, 100), (180, 40)])]
        metrics = optimize_contact_routes(contacts, [[], []], 220, 220, _route, _segment_box)
        self.assertGreater(metrics["shared_segments_before"], 0)
        self.assertEqual(metrics["shared_segments_after"], 0)
        self.assertEqual(metrics["crossings_after"], 0)
        self.assertEqual(contacts[0]["points"][0], contacts[1]["points"][0])

    def test_no_contacts_has_computed_empty_metrics(self):
        metrics = optimize_contact_routes([], [], 220, 220, _route, _segment_box)
        self.assertEqual(metrics["crossings_before"], metrics["crossings_after"])
        self.assertEqual(metrics["shared_segments_after"], 0)
        self.assertEqual(metrics["routes_improved"], 0)

    def test_shortcuts_remove_redundant_bends_but_keep_number_and_endpoints(self):
        contact = dict(index=4, number="05", label=(120., 40.),
                       points=[(20., 40.), (40., 80.), (80., 80.), (120., 40.), (160., 40.)],
                       row=dict(source_id="row-five"))
        original = deepcopy(contact)
        self.assertEqual(simplify_contact_routes([contact], [[]], _segment_box), 1)
        self.assertEqual(contact["points"], [(20., 40.), (120., 40.), (160., 40.)])
        self.assertEqual(path_bends(contact["points"]), 0)
        self.assertEqual({k: v for k, v in contact.items() if k != "points"},
                         {k: v for k, v in original.items() if k != "points"})

    def test_shortcut_keeps_a_real_obstacle_detour(self):
        contact = dict(index=0, label=(120., 40.),
                       points=[(20., 40.), (35., 85.), (95., 85.), (120., 40.), (160., 40.)])
        obstacles = [[(50., 20., 30., 50.)]]
        simplify_contact_routes([contact], obstacles, _segment_box)
        self.assertGreater(path_bends(contact["points"]), 0)
        self.assertFalse(any(_segment_box(a, b, box) for a, b in zip(contact["points"], contact["points"][1:])
                             for box in obstacles[0]))


if __name__ == "__main__":
    unittest.main()
