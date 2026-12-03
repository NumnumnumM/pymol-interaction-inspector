"""Conservative pocket domains prune work without pruning accepted distances."""
from collections import Counter
import math
import random
import unittest
from unittest.mock import patch

from interaction_inspector import spatial


def oracle(first, second, cutoff):
    return Counter((i, j, math.dist(a, b)) for i, a in first for j, b in second
                   if math.dist(a, b) <= cutoff)


def sparse(seed=2134):
    rng = random.Random(seed)
    first = [('a'+str(i), tuple(rng.uniform(-50, 50) for _ in range(3))) for i in range(2048)]
    second = [('b'+str(i), tuple(rng.uniform(-3, 3) for _ in range(3))) for i in range(16)]
    return first, second


class PocketPruningTests(unittest.TestCase):
    def test_sparse_sets_preserve_both_sides_and_all_distances(self):
        for seed in (1, 2134, 131):
            first, second = sparse(seed)
            for cutoff in (.5, 3.5, 4., 5.5, 6.):
                with self.subTest(seed=seed, cutoff=cutoff):
                    expected = oracle(first, second, cutoff)
                    self.assertIsNotNone(spatial._query_box(second, first, cutoff))
                    self.assertEqual(Counter(spatial._grid(first, second, cutoff)), expected)
                    reverse = Counter((j, i, distance) for (i, j, distance), n in expected.items() for _ in range(n))
                    self.assertEqual(Counter(spatial._grid(second, first, cutoff)), reverse)

    def test_outward_bounds_keep_rounded_inclusive_cutoff_pairs(self):
        for cutoff in (1e-6, .5, 3.5, 4., 5.5, 6., 1e6):
            for origin in (0., -cutoff*1e-17, 1e9, -1e9):
                query = [('q', (origin, origin, origin))]
                first = [('far'+str(i), (origin+cutoff*10, origin+cutoff*10, origin+cutoff*10))
                         for i in range(1024)]
                for axis in range(3):
                    for delta in (cutoff, math.nextafter(cutoff, 0.), math.nextafter(cutoff, math.inf)):
                        for sign in (-1, 1):
                            xyz = [origin]*3
                            xyz[axis] += sign*delta
                            first.append(((axis, sign, delta), tuple(xyz)))
                with self.subTest(cutoff=cutoff, origin=origin):
                    self.assertEqual(Counter(spatial._grid(first, query, cutoff)), oracle(first, query, cutoff))

    def test_extreme_ranges_keep_existing_exact_fallback(self):
        for radius in (math.ulp(0.), 1e-300, 1e100, 1e308):
            first = [('far'+str(i), (1e300, -1e300, 0.)) for i in range(512)]
            second = [('b', (1e300, -1e300, 0.)), ('c', (0., 0., 0.))]
            self.assertIsNone(spatial._query_box(second, first, radius))
            self.assertEqual(Counter(spatial._grid(first, second, radius)), oracle(first, second, radius))

    def test_dense_sample_bypasses_pruning_and_interfaces_keep_full_grid(self):
        first = [(str(i), (i/1000., 0., 0.)) for i in range(2048)]
        second = [('b', (0., 0., 0.))]
        self.assertIsNone(spatial._query_box(second, first, 4.))
        interface = [('b'+str(i), (i*.01, 0., 0.)) for i in range(65)]
        self.assertIsNone(spatial._query_box(interface, first, 4.))
        self.assertEqual(Counter(spatial._grid(first, interface, 4.)), oracle(first, interface, 4.))

    def test_bad_density_prediction_changes_work_only(self):
        first, second = sparse()
        with patch.object(spatial, '_query_box', return_value=None):
            unpruned = Counter(spatial._grid(first, second, 4.))
        self.assertEqual(Counter(spatial._grid(first, second, 4.)), unpruned)
        # Sampled positions look dense, but every unobserved point is far.
        stride = len(first)//32
        for i in range(0, len(first), stride):
            first[i] = (first[i][0], (0., 0., 0.))
        self.assertIsNone(spatial._query_box(second, first, 4.))
        self.assertEqual(Counter(spatial._grid(first, second, 4.)), oracle(first, second, 4.))

    def test_cancellation_is_checked_while_most_points_are_rejected(self):
        first = [(str(i), (100.+i, 0., 0.)) for i in range(4096)]
        second = [('q', (0., 0., 0.))]
        calls = []
        def check():
            calls.append(True)
            if len(calls) == 3:
                raise RuntimeError('cancel')
        with self.assertRaisesRegex(RuntimeError, 'cancel'):
            list(spatial._grid(first, second, 4., check_cancel=check))
        self.assertEqual(len(calls), 3)

    def test_progress_keeps_query_count_and_finishes_even_when_grid_empty(self):
        first = [(str(i), (1000.+i, 0., 0.)) for i in range(512)]
        second = [('q'+str(i), (i*.1, 0., 0.)) for i in range(20)]
        progress = []
        self.assertEqual(list(spatial._grid(first, second, 4., progress.append)), [])
        self.assertEqual(progress, sorted(progress))
        self.assertEqual(len(progress), len(second)+1)
        self.assertEqual(progress[-1], 1)


if __name__ == '__main__':
    unittest.main()
