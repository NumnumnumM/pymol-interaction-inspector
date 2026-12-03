"""Radius search keeps exact scientific boundaries when A/B sizes differ."""

from collections import Counter, defaultdict
from copy import deepcopy
from itertools import product
import math
import random
import unittest
from unittest.mock import patch

from interaction_inspector import engine
from interaction_inspector.spatial import nearby
from tests.fixtures import hydrophobic_fixture, polar_fixture


def original_nearby(first, second, cutoff, scan_progress=None):
    """The previous one-sided implementation, retained only as an oracle."""
    def cell(point):
        return tuple(math.floor(x / cutoff) for x in point)
    grid = defaultdict(list)
    for endpoint, coords in second:
        grid[cell(coords)].append((endpoint, coords))
    for n, (endpoint, coords) in enumerate(first):
        if scan_progress is not None:
            scan_progress(n / max(1, len(first)))
        x, y, z = cell(coords)
        for dx, dy, dz in product((-1, 0, 1), repeat=3):
            for other_id, other in grid.get((x + dx, y + dy, z + dz), ()):
                distance = math.dist(coords, other)
                if distance <= cutoff:
                    yield endpoint, other_id, distance
    if scan_progress is not None:
        scan_progress(1)


class SpatialSearchTests(unittest.TestCase):
    def assert_exact_pairs(self, first, second, cutoff):
        original = Counter(original_nearby(first, second, cutoff))
        expected = Counter((i, j, math.dist(a, b))
                           for i, a in first for j, b in second
                           if math.dist(a, b) <= cutoff)
        self.assertEqual(Counter(nearby(first, second, cutoff)), expected)
        self.assertEqual(original, expected)

    def test_random_asymmetric_and_symmetric_sets_match_exhaustive_search(self):
        randomizer = random.Random(2131)
        for size_a, size_b in ((0, 20), (20, 0), (1, 1), (2, 71),
                               (71, 2), (40, 40), (101, 11), (11, 101)):
            for cutoff in (0.5, 3.5, 4., 5.5, 6.):
                with self.subTest(size_a=size_a, size_b=size_b, cutoff=cutoff):
                    first = [(('A', i), tuple(randomizer.uniform(-10, 10)
                                            for _ in range(3))) for i in range(size_a)]
                    second = [(('B', i), tuple(randomizer.uniform(-10, 10)
                                             for _ in range(3))) for i in range(size_b)]
                    self.assert_exact_pairs(first, second, cutoff)

    def test_inclusive_cutoff_and_adjacent_negative_cells(self):
        for cutoff in (0.5, 3.5, 4., 5.5, 6.):
            first = [(('A', i), point) for i, point in enumerate(
                product((-cutoff, 0., cutoff), repeat=3))]
            second = [(('B', i), (x, 0., 0.)) for i, x in enumerate(
                (-cutoff, math.nextafter(-cutoff, -math.inf), 0.,
                 math.nextafter(cutoff, 0.), cutoff,
                 math.nextafter(cutoff, math.inf)))]
            self.assert_exact_pairs(first, second, cutoff)
            self.assert_exact_pairs(second, first, cutoff)

    def test_repeated_identifiers_coordinates_and_arbitrary_ids_preserved(self):
        first = [('same', (0., 0., 0.)), ('same', (0., 0., 0.)),
                 (('residue', 3), (3., 0., 0.))]
        second = [(('charge', 1), (0., 0., 0.))]
        before = deepcopy((first, second))
        self.assert_exact_pairs(first, second, 3.)
        self.assertEqual((first, second), before)

    def test_original_candidate_order_preserved_without_reversal(self):
        first = [('a', (-1., 0., 0.))]
        second = [(str(i), (i / 10., 0., 0.)) for i in range(20)]
        self.assertEqual(list(nearby(first, second, 4.)),
                         list(original_nearby(first, second, 4.)))

    def test_empty_side_does_not_read_or_index_the_large_side(self):
        class UnreadableCoordinates:
            def __getitem__(self, key):
                raise AssertionError('Empty searches should not access coordinates')
        first = [(i, UnreadableCoordinates()) for i in range(3000)]
        self.assertEqual(list(nearby(first, [], 4.)), [])
        self.assertEqual(list(nearby([], first, 4.)), [])

    def test_progress_is_monotonic_and_finishes_for_both_orientations(self):
        for first_count, second_count in ((3, 21), (21, 3), (0, 3), (3, 0)):
            progress = []
            first = [(i, (i * 10., 0., 0.)) for i in range(first_count)]
            second = [(i, (i * 10., 0., 0.)) for i in range(second_count)]
            list(nearby(first, second, 4., progress.append))
            self.assertEqual(progress, sorted(progress))
            self.assertEqual(progress[-1], 1)
            self.assertEqual(len(progress), min(first_count, second_count) + 1)

    def test_cancellation_interrupts_grid_build_and_dense_scan(self):
        class Cancelled(Exception):
            pass
        def immediate():
            raise Cancelled()
        points = [(i, (0., 0., 0.)) for i in range(1024)]
        with self.assertRaises(Cancelled):
            list(nearby(points, points[:1], 4., check_cancel=immediate))
        calls = []
        def dense_cancel():
            calls.append(1)
            # 4 indexed-set checks + 1 query check + 1 dense-scan check.
            if len(calls) == 6:
                raise Cancelled()
        output = nearby(points, points[:1], 4., check_cancel=dense_cancel)
        count = 0
        with self.assertRaises(Cancelled):
            for _ in output:
                count += 1
        self.assertEqual(count, 255)

    def test_complete_analysis_is_identical_when_swapping_query_side(self):
        for fixture in (hydrophobic_fixture, polar_fixture):
            for reverse in (False, True):
                atoms, bonds, first, second = fixture()
                if reverse:
                    first, second = second, first
                # A far residue makes the asymmetric path run even for a
                # one-residue fixture, without changing chemistry or contacts.
                far = deepcopy(atoms[0])
                far.update(id='far', coord=[90., 90., 90.], resi='999')
                atoms.append(far)
                first = set(first) | {'far'}
                with patch.object(engine, '_nearby', original_nearby):
                    expected = engine.analyze(atoms, bonds, first, second)
                with patch.object(engine, '_nearby', nearby):
                    actual = engine.analyze(atoms, bonds, first, second)
                self.assertEqual(actual, expected)


if __name__ == '__main__':
    unittest.main()
