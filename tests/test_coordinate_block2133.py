"""Packed coordinates retain finite rows, original byte protocol and immutable ownership."""
from copy import deepcopy
import hashlib
import math
import struct
import unittest
from unittest.mock import patch

from interaction_inspector import coordinate_block as cb
from interaction_inspector.trajectory_data import SealedAtoms, capture_topology
from tests.test_ensemble_compact2130 import inputs

try:
    import numpy as np
except ImportError:
    np = None


class PackedCoordinateTests(unittest.TestCase):
    def test_sequence_and_signature_bytes_equal_original_double_protocol(self):
        rows = [(0., -0., math.ulp(0.)), (1e300, -1e-300, 1.25), (1, 2, 3)]
        points = cb.Coordinates(rows)
        expected = b''.join(struct.pack('<3d', *row) for row in rows)
        self.assertEqual(points.packed, expected)
        self.assertEqual(tuple(points), tuple(tuple(map(float, row)) for row in rows))
        self.assertEqual(points[-1], (1., 2., 3.))
        self.assertEqual(points[1:], tuple(points)[1:])
        self.assertEqual(hashlib.sha256(points.packed).digest(), hashlib.sha256(expected).digest())
        for invalid in (-4, 3):
            with self.assertRaises(IndexError):
                points[invalid]

    def test_generic_constructor_detaches_and_rejects_bad_rows(self):
        raw = [[1., 2., 3.]]
        points = cb.Coordinates(raw)
        raw[0][0] = 99
        self.assertEqual(points[0], (1., 2., 3.))
        self.assertIs(deepcopy(points), points)
        with self.assertRaises((TypeError, AttributeError)):
            points.packed = b''
        for bad in ((float('nan'), 0, 0), (float('inf'), 0, 0), (1, 2), (1, 2, 3, 4)):
            with self.assertRaises(ValueError):
                cb.Coordinates([bad])

    def test_layout_requires_complete_unique_integer_positions(self):
        for count, groups in ((3, [(0, 1)]), (2, [(0,), (0,)]),
                              (1, [(True,)]), (1, [(-1,)]), (-1, [])):
            with self.assertRaises(ValueError):
                cb.CoordinateLayout(count, groups)

    def test_standard_library_layout_preserves_noncontiguous_order(self):
        with patch.object(cb, '_NUMPY', None):
            layout = cb.CoordinateLayout(4, [(2, 0), (3, 1)])
            result = layout.pack([[(1, 2, 3), (4, 5, 6)], [(7, 8, 9), (10, 11, 12)]])
            self.assertEqual(tuple(result), ((4., 5., 6.), (10., 11., 12.), (1., 2., 3.), (7., 8., 9.)))
            self.assertIsNone(result.array)
            with self.assertRaises(ValueError):
                layout.pack([[(0, 0, 0)]])

    def test_sealed_atoms_keep_proven_block_without_materializing_rows(self):
        source, _ = inputs()
        topology = capture_topology(source)
        points = cb.Coordinates(atom['coord'] for atom in source['atoms'])
        with patch.object(cb.Coordinates, '__iter__', side_effect=AssertionError('rows revalidated')):
            sealed = SealedAtoms(topology, points)
        self.assertIs(sealed.coordinates, points)
        self.assertEqual(sealed[0]['coord'], points[0])


@unittest.skipIf(np is None, 'Optional NumPy unavailable')
class VectorCoordinateTests(unittest.TestCase):
    def test_native_float32_big_endian_and_strided_arrays_keep_exact_double_bytes(self):
        base = np.asarray([[1., -0., 3.], [math.ulp(0.), 2., 0.], [1e20, 3, -4]], dtype=np.float64)
        for values in (base, base.astype(np.float32), base.astype('>f8'), base[::-1]):
            block = cb.Coordinates.from_array(values)
            expected = b''.join(struct.pack('<3d', *map(float, row)) for row in values)
            self.assertEqual(block.packed, expected)
            self.assertEqual(block.array.shape, values.shape)
            self.assertFalse(block.array.flags.writeable)
            with self.assertRaises(ValueError):
                block.array.flags.writeable = True
        raw = base.copy()
        block = cb.Coordinates.from_array(raw)
        expected = block.packed
        raw[:] = 99
        self.assertEqual(block.packed, expected)

    def test_vector_layout_detaches_native_buffers_and_handles_scattered_objects(self):
        raw = np.arange(12, dtype=np.float32).reshape(4, 3)
        layout = cb.CoordinateLayout(4, [(2, 0), (3, 1)])
        block = layout.pack((raw[:2], raw[2:]))
        expected = tuple(tuple(map(float, raw[index])) for index in (1, 3, 0, 2))
        self.assertEqual(tuple(block), expected)
        raw[:] = 0
        self.assertEqual(tuple(block), expected)
        with self.assertRaises((ValueError, TypeError)):
            layout.targets[0].flags.writeable = True

    def test_vector_shape_nonfinite_and_missing_rows_are_not_accepted(self):
        for bad in (np.asarray([1., 2., 3.]), np.zeros((1, 2)),
                    np.asarray([[float('nan'), 0, 0]]), np.asarray([[float('inf'), 0, 0]])):
            with self.assertRaises(ValueError):
                cb.Coordinates.from_array(bad)
        layout = cb.CoordinateLayout(1, [(0,)])
        for bad in (np.zeros((1, 2)), np.zeros((2, 3)), np.asarray([[float('nan'), 0, 0]])):
            with self.assertRaises(ValueError):
                layout.pack([bad])
        complex_points = np.asarray([[1+2j, 0, 0]])
        with self.assertRaises(TypeError):
            cb.Coordinates.from_array(complex_points)
        with self.assertRaises(TypeError):
            layout.pack([complex_points])
        empty = cb.CoordinateLayout(1, [(), (0,)])
        self.assertEqual(tuple(empty.pack([np.empty((0, 3)), np.ones((1, 3))])), ((1., 1., 1.),))
        with patch.object(cb, '_NUMPY', None):
            late = cb.CoordinateLayout(2, [(), (1, 0)])
        self.assertEqual(tuple(late.pack([np.empty((0, 3)), np.asarray([[1, 2, 3], [4, 5, 6]])])),
                         ((4., 5., 6.), (1., 2., 3.)))


if __name__ == '__main__':
    unittest.main()
