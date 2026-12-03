"""Cached captures keep exact statistics, NA checks and independent frame data."""
from copy import deepcopy
import json
import unittest
from unittest.mock import patch

from interaction_inspector.engine import analyze
from interaction_inspector.ensemble import aggregate_ensemble, compact_record
from interaction_inspector import ensemble
from interaction_inspector.trajectory_engine import TrajectoryChemistryCache
from tests.fixtures import hydrophobic_fixture, polar_fixture


def frame(fixture, state=1):
    atoms, bonds, a, b = fixture()
    return dict(atoms=atoms, bonds=bonds, ids_a=a, ids_b=b, state=state,
                settings={}, nonzero_scopes=set(), selection_a='A', selection_b='B')


def compute(payload):
    return analyze(payload['atoms'], payload['bonds'], payload['ids_a'], payload['ids_b'],
                   payload['settings'], payload['nonzero_scopes'])


class CachedCaptureTests(unittest.TestCase):
    def test_coordinate_frames_capture_same_topology_once_and_exact_summary(self):
        cache = TrajectoryChemistryCache()
        cached, ordinary = [], []
        expected_signature = ensemble.topology_signature
        with patch.object(ensemble, 'topology_signature', wraps=expected_signature) as signatures:
            for state in range(1, 31):
                payload = frame(polar_fixture, state)
                for atom in payload['atoms'][2:]:
                    atom['coord'][0] += (state % 7)*.4
                with cache.activate():
                    result = compute(payload)
                cached.append(compact_record(payload, result, topology_cache=cache))
            self.assertEqual(signatures.call_count, 1)
        for state in range(1, 31):
            payload = frame(polar_fixture, state)
            for atom in payload['atoms'][2:]:
                atom['coord'][0] += (state % 7)*.4
            ordinary.append(compact_record(payload, compute(payload)))
        self.assertEqual(aggregate_ensemble(cached), aggregate_ensemble(ordinary))
        self.assertEqual([dict(item) for item in cached], [dict(item) for item in ordinary])

    def test_capture_rechecks_metadata_even_if_mutated_after_computation(self):
        cache = TrajectoryChemistryCache()
        records, normal = [], []
        for state in (1, 2):
            payload = frame(hydrophobic_fixture, state)
            with cache.activate():
                result = compute(payload)
            if state == 2:
                payload['atoms'][0]['formal_charge'] = 1
            records.append(compact_record(payload, result, topology_cache=cache))
            normal.append(compact_record(payload, result))
        self.assertEqual(aggregate_ensemble(records), aggregate_ensemble(normal))
        self.assertEqual(aggregate_ensemble(records)['frames'][1]['status'], 'invalid')

    def test_bad_available_atoms_and_external_cache_tags_cannot_become_zero(self):
        cache = TrajectoryChemistryCache()
        payload = frame(hydrophobic_fixture)
        with cache.activate():
            result = compute(payload)
        compact_record(payload, result, topology_cache=cache)
        payload['atoms'][0]['occupancy'] = payload['atoms'][1]['occupancy'] = 0
        payload['settings']['occupancy_policy'] = 'strict'
        with cache.activate():
            empty = compute(payload)
        record = compact_record(payload, empty, topology_cache=cache)
        self.assertEqual(aggregate_ensemble([record])['valid_frames'], 0)
        payload = frame(hydrophobic_fixture)
        record = compact_record(payload, compute(payload), topology_cache={
            'topology_signature': 'unverified', '_cache_valid': True})
        self.assertEqual(aggregate_ensemble([record])['valid_frames'], 0)
        external = json.loads(json.dumps(compact_record(payload, compute(payload), topology_cache=cache)))
        external['topology_signature'] = 'unverified'
        self.assertEqual(aggregate_ensemble([external])['valid_frames'], 0)

    def test_old_frame_does_not_change_when_cache_is_rebuilt_or_reused(self):
        cache = TrajectoryChemistryCache()
        payload = frame(polar_fixture)
        with cache.activate():
            result = compute(payload)
        old = compact_record(payload, result, topology_cache=cache)
        snapshot = deepcopy(old)
        for index in range(1, 8):
            later = frame(hydrophobic_fixture, index+1)
            later['atoms'][0]['coord'][0] = 100*index
            with cache.activate():
                result = compute(later)
            compact_record(later, result, topology_cache=cache)
        self.assertEqual(old, snapshot)
        self.assertEqual(aggregate_ensemble([old]), aggregate_ensemble([snapshot]))


if __name__ == '__main__':
    unittest.main()
