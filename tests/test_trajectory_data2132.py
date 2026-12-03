"""Detached topology packets are immutable and cannot be forged by JSON tags."""
from copy import deepcopy
import unittest

from interaction_inspector.engine import analyze
from interaction_inspector.ensemble import aggregate_ensemble, compact_record
from interaction_inspector.trajectory_engine import TrajectoryChemistryCache
from interaction_inspector.trajectory_data import (SealedAtoms, capture_topology, sealed_input,
                                                   sealed_prepared, _Topology)
from tests.test_ensemble_compact2130 import inputs


def packet():
    source, _ = inputs()
    source['settings'] = {}
    topology = capture_topology(source)
    result = dict(source, atoms=SealedAtoms(topology, (atom['coord'] for atom in source['atoms'])),
                  bonds=topology.bonds, ids_a=topology.ids_a, ids_b=topology.ids_b,
                  nonzero_scopes=topology.nonzero_scopes)
    return source, result


def compute(prepared, cache):
    with cache.activate():
        return analyze(prepared['atoms'], prepared['bonds'], prepared['ids_a'], prepared['ids_b'],
                       prepared['settings'], prepared['nonzero_scopes'])


class ImmutableTrajectoryTests(unittest.TestCase):
    def test_original_metadata_bonds_and_coordinates_cannot_change_capture(self):
        source, frame = packet()
        cache = TrajectoryChemistryCache()
        expected = compute(frame, cache)
        source['atoms'][0]['name'] = 'CHANGED'
        source['atoms'][0]['coord'][0] = 500
        source['bonds'].clear()
        source['ids_a'].clear()
        self.assertEqual(compute(frame, cache), expected)
        self.assertEqual(cache.build_count, 1)

    def test_all_public_packet_metadata_and_coordinates_are_read_only(self):
        _, frame = packet()
        atoms, topology = frame['atoms'], frame['atoms'].topology
        for operation in (lambda: atoms[0]['coord'].__setitem__(0, 9),
                          lambda: topology.metadata[0].__setitem__('name', 'BAD'),
                          lambda: topology.positions.__setitem__('fake', 0),
                          lambda: topology.ids_a.add('fake'),
                          lambda: setattr(atoms, 'coordinates', ())):
            with self.assertRaises((TypeError, AttributeError)):
                operation()

    def test_later_frames_and_deepcopy_have_independent_data(self):
        _, first = packet()
        original = deepcopy(first['atoms'])
        coords = [list(point) for point in first['atoms'].coordinates]
        coords[2][0] += 10
        later = SealedAtoms(first['atoms'].topology, coords)
        coords[2][0] = 999
        self.assertEqual(later[2]['coord'][0], original[2]['coord'][0]+10)
        self.assertEqual(deepcopy(first['atoms']), original)
        changed = deepcopy(later)
        changed[0]['coord'][0] += 20
        self.assertNotEqual(changed[0]['coord'], list(later[0]['coord']))

    def test_nonfinite_and_wrong_length_coordinates_are_rejected(self):
        _, frame = packet()
        for value in ((float('nan'), 0, 0), (float('inf'), 0, 0), (1, 2), (1, 2, 3, 4)):
            points = list(frame['atoms'].coordinates)
            points[0] = value
            with self.assertRaises(ValueError):
                SealedAtoms(frame['atoms'].topology, points)
        with self.assertRaises(ValueError):
            SealedAtoms(frame['atoms'].topology, [])

    def test_mutable_metadata_or_direct_topology_construction_cannot_claim_proof(self):
        source, _ = packet()
        source['atoms'][0]['extra'] = ['mutable']
        with self.assertRaises(TypeError):
            capture_topology(source)
        with self.assertRaises(TypeError):
            _Topology((), (), frozenset(), frozenset(), frozenset(), {}, {})
        source['atoms'] = [dict(atom, _sealed=True) for atom in source['atoms']]
        self.assertIsNone(sealed_prepared(source))

    def test_mutated_proof_fields_use_normal_validation_and_keep_na(self):
        _, frame = packet()
        cache = TrajectoryChemistryCache()
        first = compact_record(frame, compute(frame, cache), topology_cache=cache)
        altered = dict(frame, state=2, bonds=list(frame['bonds'])[:-1])
        self.assertIsNone(sealed_prepared(altered))
        ordinary = dict(altered, atoms=deepcopy(altered['atoms']))
        result = compute(altered, cache)
        self.assertEqual(result, compute(ordinary, TrajectoryChemistryCache()))
        second = compact_record(altered, result, topology_cache=cache)
        self.assertEqual(aggregate_ensemble([first, second])['frames'][1]['status'], 'invalid')
        self.assertIsNone(sealed_input(frame['atoms'], list(frame['bonds']), frame['ids_a'],
                                       frame['ids_b'], frame['nonzero_scopes']))


if __name__ == '__main__':
    unittest.main()
