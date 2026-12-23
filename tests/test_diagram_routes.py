"""Actual line geometry, bounded rerouting and immutable chemical anchors."""

from copy import deepcopy
import unittest

from interaction_inspector.diagram_routes import (
    pair_metrics,
    route_metrics,
    path_bends,
    quadratic_bezier_polyline,
    deflect_bezier_around_obstacles,
    place_labels_1d,
)
from interaction_inspector.peptide_layout import _segment_box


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

    def test_bezier_deflection_clears_obstacle_while_preserving_exact_endpoints(self):
        start, end = (20., 80.), (200., 80.)
        obstacle = (90., 60., 40., 40.)
        curve = deflect_bezier_around_obstacles(start, end, [obstacle], 240., 180., _segment_box)
        self.assertIsNotNone(curve)
        self.assertEqual(curve[0], start)
        self.assertEqual(curve[-1], end)
        self.assertGreater(path_bends(curve), 0)
        self.assertFalse(any(_segment_box(a, b, obstacle) for a, b in zip(curve, curve[1:])))
        # Straight unobstructed chord returns exact endpoints.
        straight = quadratic_bezier_polyline(start, (110., 80.), end, steps=4)
        self.assertEqual(straight[0], start)
        self.assertEqual(straight[-1], end)

    def test_place_labels_1d_places_inline_pills_without_overlap(self):
        paths = [[(20., 50.), (180., 50.)], [(20., 85.), (180., 85.)]]
        reserves = [(0., 30., 22., 75.), (178., 30., 22., 75.)]
        placed = place_labels_1d(paths, [(34., 14.), (34., 14.)], [0.5, 0.5],
                                 reserves, 220., 140., _segment_box)
        self.assertEqual(len(placed), 2)
        for pt, box, leader in placed:
            self.assertIsNone(leader)
            self.assertEqual(len(pt), 2)
            self.assertEqual(len(box), 4)
        b0, b1 = placed[0][1], placed[1][1]
        self.assertFalse(b0[0] < b1[0] + b1[2] and b0[0] + b0[2] > b1[0]
                         and b0[1] < b1[1] + b1[3] and b0[1] + b0[3] > b1[1])


if __name__ == "__main__":
    unittest.main()
