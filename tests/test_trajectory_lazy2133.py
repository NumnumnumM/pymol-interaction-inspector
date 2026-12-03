"""Lazy per-frame geometry preserves all evidence without cloning all atoms."""
from copy import deepcopy
import unittest
from unittest.mock import patch

from interaction_inspector.engine import analyze
from interaction_inspector.trajectory_data import (capture_topology, SealedAtoms,
    FramePointCloud, PositionedAtoms)
from interaction_inspector.trajectory_engine import TrajectoryChemistryCache
from tests.fixtures import atom, hydrophobic_fixture, polar_fixture

try:
    import numpy as np
except ImportError:
    np = None


def prepared(fixture=hydrophobic_fixture):
    atoms, bonds, a, b = fixture()
    return dict(atoms=atoms, bonds=bonds, ids_a=a, ids_b=b, settings={}, nonzero_scopes=set())


def sealed(source, topology=None):
    topology = topology or capture_topology(source)
    return dict(source, atoms=SealedAtoms(topology, (atom['coord'] for atom in source['atoms'])),
                bonds=topology.bonds, ids_a=topology.ids_a, ids_b=topology.ids_b,
                nonzero_scopes=topology.nonzero_scopes)


def compute(source, cache=None):
    def run():
        return analyze(source['atoms'], source['bonds'], source['ids_a'], source['ids_b'],
                       source['settings'], source['nonzero_scopes'])
    if cache is None:
        return run()
    with cache.activate():
        return run()


class LazyTrajectoryTests(unittest.TestCase):
    def test_point_queries_do_not_materialize_atom_rows(self):
        frame = sealed(prepared())
        cache = TrajectoryChemistryCache()
        compute(frame, cache)
        plan, atoms = cache.prepare(frame['atoms'], frame['bonds'], frame['ids_a'], frame['ids_b'],
                                    cache._sealed_parameters, frame['nonzero_scopes'])
        self.assertIsInstance(atoms, PositionedAtoms)
        points = atoms.points(plan['ordered_a'], plan['indices_a'])
        self.assertIsInstance(points, FramePointCloud)
        self.assertEqual(list(points), [(aid, atoms.coordinate(aid)) for aid in plan['ordered_a']])
        self.assertEqual(points[:], list(points))
        self.assertEqual(atoms._rows, {})
        with self.assertRaises(TypeError):
            FramePointCloud((), (), ())
        with self.assertRaises(TypeError):
            PositionedAtoms({}, ())

    def test_remote_atoms_stay_unmaterialized_but_still_enter_spatial_search(self):
        source = prepared()
        for index in range(500):
            extra = atom(100+index, 'CB', 'C', (100+index*10., 0, 0), resi=str(100+index))
            source['atoms'].append(extra)
            source['ids_a'].add(extra['id'])
        frame, cache = sealed(source), TrajectoryChemistryCache()
        expected = compute(source)
        self.assertEqual(compute(frame, cache), expected)
        captured = []
        original = SealedAtoms.positioned
        def positioned(current, templates):
            result = original(current, templates)
            captured.append(result)
            return result
        with patch.object(SealedAtoms, 'positioned', new=positioned):
            self.assertEqual(compute(frame, cache), expected)
        self.assertEqual(len(captured), 1)
        self.assertLess(len(captured[0]._rows), 10)
        self.assertEqual(len(cache._plan['ordered_a']), 502)

    def test_rows_are_read_only_and_later_coordinate_views_are_independent(self):
        from interaction_inspector.coordinate_block import Coordinates
        source, cache = prepared(polar_fixture), TrajectoryChemistryCache()
        first = sealed(source)
        packed = Coordinates(first['atoms'].coordinates)
        first['atoms'] = SealedAtoms(first['atoms'].topology, packed)
        self.assertIs(first['atoms'].coordinates, packed)
        compute(first, cache)
        _, old_atoms = cache.prepare(first['atoms'], first['bonds'], first['ids_a'], first['ids_b'],
                                     cache._sealed_parameters, first['nonzero_scopes'])
        aid = next(iter(first['ids_a']))
        row, point = old_atoms[aid], old_atoms.coordinate(aid)
        with self.assertRaises(TypeError):
            row['coord'] = (9, 9, 9)
        with self.assertRaises(TypeError):
            row.template['name'] = 'MUTATED'
        later_source = deepcopy(source)
        later_source['atoms'][0]['coord'][0] += 5
        later = sealed(later_source, first['atoms'].topology)
        self.assertEqual(compute(later, cache), compute(later_source))
        self.assertEqual(old_atoms.coordinate(aid), point)
        self.assertEqual(row['coord'], point)

    def test_implicit_and_explicit_water_membership_matches_original_per_frame(self):
        source = prepared(polar_fixture)
        source['atoms'].extend((atom(10, 'O', 'O', (2.6, 0, 0), resn='HOH', resi='10', chain='W'),
                               atom(11, 'O', 'O', (20, 0, 0), resn='HOH', resi='11', chain='W', bridge_water=False)))
        cache, topology = TrajectoryChemistryCache(), None
        for offset in (0., 4., -2.):
            current = deepcopy(source)
            current['atoms'][-2]['coord'][0] += offset
            frame = sealed(current, topology)
            topology = frame['atoms'].topology
            self.assertEqual(compute(frame, cache), compute(current))
            self.assertEqual(cache._plan['water_ids'], (current['atoms'][-2]['id'],))

    def test_fallback_and_metadata_rebuild_leave_frame_indices_correct(self):
        source, cache = prepared(), TrajectoryChemistryCache()
        first = sealed(source)
        self.assertEqual(compute(first, cache), compute(source))
        changed = deepcopy(source)
        changed['atoms'].reverse()
        changed['atoms'][0]['name'] = 'CHANGED'
        second = sealed(changed)
        self.assertEqual(compute(second, cache), compute(changed))
        self.assertEqual(compute(source, cache), compute(source))
        self.assertEqual(compute(first, cache), compute(source))

    @unittest.skipIf(np is None, 'Optional NumPy unavailable')
    def test_array_gather_matches_point_order_and_cannot_mutate_original(self):
        source = prepared()
        frame = sealed(source)
        plan_cache = TrajectoryChemistryCache()
        compute(frame, plan_cache)
        _, atoms = plan_cache.prepare(frame['atoms'], frame['bonds'], frame['ids_a'], frame['ids_b'],
                                      plan_cache._sealed_parameters, frame['nonzero_scopes'])
        ids = tuple(reversed(plan_cache._plan['ordered_a']))
        cloud = atoms.points(ids)
        expected = [list(point) for _, point in cloud]
        buffer = cloud.array
        self.assertEqual(buffer.tolist(), expected)
        buffer[0, 0] += 100
        self.assertEqual(cloud.array.tolist(), expected)


if __name__ == '__main__':
    unittest.main()
