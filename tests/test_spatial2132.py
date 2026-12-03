"""Optional vector candidates retain exact radius, cancellation and fallback."""
import builtins
from collections import Counter
from copy import deepcopy
import math
import random
import unittest
from unittest.mock import patch

from interaction_inspector import spatial

try:
    import numpy as np
except ImportError:
    np = None


def oracle(first, second, radius):
    return Counter((i, j, math.dist(a, b)) for i, a in first for j, b in second
                   if math.dist(a, b) <= radius)


def points(n, seed=2132, prefix='a'):
    rng = random.Random(seed)
    return [(prefix+str(i), tuple(rng.uniform(-20, 20) for _ in range(3))) for i in range(n)]


class AdaptiveSpatialTests(unittest.TestCase):
    def test_small_and_interface_searches_do_not_import_numpy(self):
        with patch.object(spatial, '_numpy', side_effect=AssertionError('unexpected optional import')):
            for n, m in ((1, 1), (3, 20), (700, 90), (2048, 100)):
                first, second = points(n), points(m, 27, 'b')
                self.assertEqual(Counter(spatial.nearby(first, second, 4.)), oracle(first, second, 4.))

    def test_missing_numpy_is_cached_and_uses_complete_grid_fallback(self):
        original = builtins.__import__
        attempts = []
        def importing(name, *args, **kwargs):
            if name == 'numpy':
                attempts.append(name)
                raise ImportError('optional dependency absent')
            return original(name, *args, **kwargs)
        first, second = points(100), points(12, 27, 'b')
        expected = oracle(first, second, 4.)
        with patch.object(spatial, '_NUMPY', spatial._NUMPY_UNKNOWN), \
                patch.object(builtins, '__import__', side_effect=importing):
            self.assertEqual(Counter(spatial.nearby(first, second, 4.)), expected)
            self.assertEqual(Counter(spatial.nearby(first, second, 4.)), expected)
        self.assertEqual(attempts, ['numpy'])

    def test_grid_boundary_rounding_uses_original_inclusive_distance(self):
        for radius in (.5, 3.5, 4., 5.5, 6., 1e100):
            first = [('a', (-radius*1e-17, 0., 0.))]
            second = [('at', (radius, 0., 0.)),
                      ('above', (math.nextafter(radius, math.inf), 0., 0.)),
                      ('below', (math.nextafter(radius, 0.), 0., 0.))]
            for left, right in ((first, second), (second, first)):
                with patch.object(spatial, '_NUMPY', None):
                    self.assertEqual(Counter(spatial.nearby(left, right, radius)), oracle(left, right, radius))

    def test_extreme_finite_coordinate_ratios_use_exact_fallback(self):
        for radius in (math.ulp(0.), 1e-300, 4., 1e100, 1e308):
            first = [('same', (1e300, -1e300, 13.)), ('near', (0., 0., 0.))]
            second = [('b', (1e300, -1e300, 13.)), ('c', (4., 0., 0.))]
            progress = []
            with patch.object(spatial, '_NUMPY', None):
                actual = Counter(spatial.nearby(first, second, radius, progress.append))
            self.assertEqual(actual, oracle(first, second, radius))
            self.assertEqual(progress, sorted(progress))
            self.assertEqual(progress[-1], 1)

    def test_fallback_can_cancel_before_dense_result_is_consumed(self):
        class Cancelled(Exception):
            pass
        source = [(str(i), (1e300, 0., 0.)) for i in range(1024)]
        def stop():
            raise Cancelled()
        with patch.object(spatial, '_NUMPY', None), self.assertRaises(Cancelled):
            list(spatial.nearby(source, source[:1], 4., check_cancel=stop))


@unittest.skipIf(np is None, 'Optional NumPy unavailable')
class VectorSpatialTests(unittest.TestCase):
    def test_qualified_shapes_match_exhaustive_both_orientations(self):
        for n, m in ((100, 12), (512, 64), (2048, 3), (4000, 30)):
            first, second = points(n), points(m, 27, 'b')
            expected = oracle(first, second, 4.)
            before = deepcopy((first, second))
            with patch.object(spatial, '_NUMPY', np), \
                    patch.object(spatial, '_grid', side_effect=AssertionError('vector path not selected')):
                self.assertEqual(Counter(spatial.nearby(first, second, 4.)), expected)
                reversed_expected = Counter((j, i, d) for (i, j, d), count in expected.items() for _ in range(count))
                self.assertEqual(Counter(spatial.nearby(second, first, 4.)), reversed_expected)
            self.assertEqual((first, second), before)

    def test_vector_cutoffs_and_large_small_magnitudes_match_exact_norm(self):
        for radius in (math.ulp(0.), 1e-300, .5, 4., 1e100, 1e308):
            for base in (0., -13., 1e300):
                first = [(str(i), (base, base, base)) for i in range(100)]
                second = [(f'b{i}', (base+offset, base, base))
                          for i, offset in enumerate((0., math.nextafter(radius, 0.), radius,
                              math.nextafter(radius, math.inf))*3) if math.isfinite(base+offset)]
                with patch.object(spatial, '_NUMPY', np):
                    self.assertEqual(Counter(spatial.nearby(first, second, radius)), oracle(first, second, radius))

    def test_query_blocks_keep_progress_complete_and_duplicate_ids(self):
        first = [('same', (i/1000., 0., 0.)) for i in range(9000)]
        second = [('b', (0., 0., 0.)), ('b', (4., 0., 0.))]
        progress = []
        with patch.object(spatial, '_NUMPY', np):
            actual = Counter(spatial.nearby(first, second, 4., progress.append))
        self.assertEqual(actual, oracle(first, second, 4.))
        self.assertEqual(progress, sorted(progress))
        self.assertEqual(len(progress), 3)
        self.assertEqual(progress[-1], 1)

    def test_vector_dense_scan_cancellation_is_bounded_and_no_partial_success(self):
        class Cancelled(Exception):
            pass
        cancelled = False
        def check():
            if cancelled:
                raise Cancelled()
        first = [(str(i), (0., 0., 0.)) for i in range(9000)]
        with patch.object(spatial, '_NUMPY', np):
            iterator = spatial.nearby(first, first[:1], 4., check_cancel=check)
            for _ in range(10):
                next(iterator)
            cancelled = True
            more = 0
            with self.assertRaises(Cancelled):
                for _ in iterator:
                    more += 1
            self.assertLess(more, 256)

    def test_numpy_error_mode_restored_after_overflow_filter(self):
        previous = np.seterr(all='raise')
        try:
            first = [(str(i), (1e308, 1e308, 1e308)) for i in range(2048)]
            second = [('b', (-1e308, -1e308, -1e308))]
            with patch.object(spatial, '_NUMPY', np):
                self.assertEqual(list(spatial.nearby(first, second, 4.)), [])
            self.assertEqual(np.geterr(), dict(divide='raise', over='raise', under='raise', invalid='raise'))
        finally:
            np.seterr(**previous)


if __name__ == '__main__':
    unittest.main()
