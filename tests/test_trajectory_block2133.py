"""Native packed rows preserve exact source signatures under object transforms."""
import unittest
from unittest.mock import patch

try:
    from pymol import cmd
    from interaction_inspector import bridge
    from interaction_inspector.structure_guard import private_selections
    from interaction_inspector.trajectory_reader import TrajectoryReader, prepared_signature
except ImportError:
    cmd = None

from interaction_inspector.coordinate_block import Coordinates


@unittest.skipIf(cmd is None, 'Native PyMOL runtime required')
class PackedTrajectoryTests(unittest.TestCase):
    def setUp(self):
        cmd.reinitialize()
        cmd.fab('ACDKLY', 'block_A', chain='A')
        cmd.fragment('benzene', 'block_B')
        cmd.alter('block_A or block_B', 'q=1.')
        cmd.create('block_B', 'block_B', 1, 2)
        cmd.translate([.1, -.2, .3], 'block_B', state=2)
        self.readers, self.inputs = [], []
        self.guards = private_selections()

    def tearDown(self):
        for item in self.readers:
            item.close()
        for item in self.inputs:
            bridge.discard_analysis(item)
        self.assertEqual(private_selections(), self.guards)

    def reader(self):
        item = TrajectoryReader('model block_A', 'model block_B', sealed=True)
        self.readers.append(item)
        return item

    def exact(self, state):
        item = bridge.prepare_analysis('model block_A', 'model block_B', state=state)
        self.inputs.append(item)
        return item

    def test_matrix_world_coordinates_and_static_dynamic_objects_are_exact(self):
        cmd.set('matrix_mode', 1)
        cmd.transform_object('block_B', [0., -1., 0., 4., 1., 0., 0., -2.,
                                         0., 0., 1., 1., 0., 0., 0., 1.])
        reader = self.reader()
        for state in (1, 2, 1):
            packed, exact = reader.read(state), self.exact(state)
            self.assertTrue(reader.fast)
            self.assertIs(type(packed['atoms'].coordinates), Coordinates)
            self.assertEqual(packed['source_signature'], prepared_signature(exact))
            self.assertEqual(tuple(packed['atoms'].coordinates), tuple(tuple(a['coord']) for a in exact['atoms']))
            self.assertEqual(bridge.compute_analysis(packed), bridge.compute_analysis(exact))
        self.assertEqual(reader.begin_validation(), (True, ''))
        for state in (1, 2):
            packed = reader.read(state)
            self.assertEqual(reader.validate(state, packed['source_signature']), (True, ''))
        self.assertEqual(reader.end_validation(), (True, ''))

    def test_signature_and_later_reads_cannot_mutate_prior_bytes(self):
        reader = self.reader()
        first, second = reader.read(1), reader.read(2)
        expected = first['atoms'].coordinates.packed
        cmd.translate([.5, 0, 0], 'block_B', state=2)
        self.assertFalse(reader.validate(2, second['source_signature'])[0])
        reader.read(2)
        self.assertEqual(first['atoms'].coordinates.packed, expected)
        with self.assertRaises(ValueError):
            first['atoms'].coordinates.array.flags.writeable = True

    def test_single_object_reuses_its_exact_guard_domain_with_world_transforms(self):
        cmd.create('packed_complex', 'block_A or block_B', 1, 1)
        points = cmd.get_coordset('packed_complex', 1).copy()
        ligand = [index-1 for _, index in cmd.index('packed_complex and not polymer.protein')]
        points[ligand, 0] += .3
        cmd.load_coordset(points, 'packed_complex', state=2)
        cmd.delete('block_A or block_B')
        cmd.set('matrix_mode', 1)
        cmd.transform_object('packed_complex', [0., -1., 0., 4., 1., 0., 0., -2.,
                                                0., 0., 1., 1., 0., 0., 0., 1.])
        a = 'model packed_complex and polymer.protein'
        b = 'model packed_complex and not polymer.protein'
        reader = TrajectoryReader(a, b, sealed=True)
        self.readers.append(reader)
        with patch.object(cmd, 'get_coords', wraps=cmd.get_coords) as native:
            for state in (1, 2, 1):
                packed = reader.read(state)
                exact = bridge.prepare_analysis(a, b, state=state)
                self.inputs.append(exact)
                self.assertEqual(packed['source_signature'], prepared_signature(exact))
                self.assertEqual(bridge.compute_analysis(packed), bridge.compute_analysis(exact))
            self.assertTrue(reader.fast)
            self.assertTrue(native.call_args_list)
            self.assertTrue(all(call.args[0] == '%' + reader._guard.scope
                                for call in native.call_args_list))
        self.assertEqual(reader.begin_validation(), (True, ''))
        current = reader.read(2)
        self.assertEqual(reader.validate(2, current['source_signature']), (True, ''))
        cmd.translate([.01, 0, 0], 'packed_complex', state=2)
        self.assertFalse(reader.validate(2, current['source_signature'])[0])


if __name__ == '__main__':
    unittest.main()
