"""Independent native audit of immutable trajectory packets and source proof."""
from copy import deepcopy
import unittest

try:
    from pymol import cmd
    from interaction_inspector import bridge
    from interaction_inspector.structure_guard import private_selections
    from interaction_inspector.trajectory_reader import TrajectoryReader, prepared_signature
except ImportError:
    cmd = None

from interaction_inspector.engine import AnalysisCancelled
from interaction_inspector.ensemble import compact_record, aggregate_ensemble, topology_signature
from interaction_inspector.trajectory_engine import TrajectoryChemistryCache


@unittest.skipIf(cmd is None, 'Native PyMOL runtime required')
class SealedTrajectoryAuditTests(unittest.TestCase):
    def setUp(self):
        cmd.reinitialize()
        cmd.fab('ACDKLY', 'sealed_A', chain='A')
        cmd.fragment('benzene', 'sealed_B')
        cmd.alter('sealed_A or sealed_B', 'q=1.;b=31.')
        cmd.create('sealed_B', 'sealed_B', 1, 2)
        cmd.translate([.4, .2, 0], 'sealed_B', state=2)
        cmd.translate([1.2, -.7, .4], 'sealed_A', camera=0)
        self.readers, self.exacts = [], []
        self.guards = private_selections()

    def tearDown(self):
        for reader in self.readers:
            reader.close()
        for exact in self.exacts:
            bridge.discard_analysis(exact)
        self.assertEqual(private_selections(), self.guards)

    def reader(self, a='model sealed_A', b='model sealed_B'):
        result = TrajectoryReader(a, b, sealed=True)
        self.readers.append(result)
        return result

    def exact(self, state, a='model sealed_A', b='model sealed_B'):
        result = bridge.prepare_analysis(a, b, state=state)
        self.exacts.append(result)
        return result

    def plain(self, prepared):
        result = dict(prepared)
        result['atoms'] = [dict(atom, coord=list(atom['coord'])) for atom in prepared['atoms']]
        result['bonds'] = [list(bond) for bond in prepared['bonds']]
        result['ids_a'], result['ids_b'] = set(prepared['ids_a']), set(prepared['ids_b'])
        result['settings'] = dict(prepared['settings'])
        result['nonzero_scopes'] = set(prepared['nonzero_scopes'])
        return result

    def cached(self, prepared, cache):
        with cache.activate():
            return bridge.compute_analysis(prepared)

    def test_sealed_frames_equal_exact_geometry_and_source_digest(self):
        reader, cache = self.reader(), TrajectoryChemistryCache()
        for state in (1, 2, 1):
            packet = reader.read(state)
            self.assertTrue(reader.fast)
            exact = self.exact(state)
            self.assertEqual(packet['source_signature'], prepared_signature(exact))
            self.assertEqual(self.cached(packet, cache), bridge.compute_analysis(exact))
            self.assertEqual(self.cached(packet, cache), bridge.compute_analysis(self.plain(packet)))
        self.assertEqual(reader.begin_validation(), (True, ''))
        for state in (1, 2):
            packet = reader.read(state)
            self.assertEqual(reader.validate(state, packet['source_signature']), (True, ''))
        self.assertEqual(reader.end_validation(), (True, ''))

    def test_accessed_rows_cannot_mutate_packet_or_another_frame(self):
        reader = self.reader()
        first = reader.read(1)
        expected_first = self.plain(first)
        second = reader.read(2)
        expected_second = self.plain(second)
        row = second['atoms'][0]
        # Read-only mappings may reject writes; disposable materializations
        # may accept them. Neither can change the immutable stored packet.
        try:
            row['coord'][0] += 100
        except (TypeError, AttributeError):
            pass
        try:
            row['name'] = 'MUTATED'
        except (TypeError, AttributeError):
            pass
        self.assertEqual(self.plain(first)['atoms'], expected_first['atoms'])
        self.assertEqual(self.plain(second)['atoms'], expected_second['atoms'])
        with self.assertRaises((TypeError, AttributeError)):
            second['atoms'][0] = row

    def test_replaced_inputs_and_raw_selection_duplicates_cannot_reuse_wrong_proof(self):
        reader, cache = self.reader(), TrajectoryChemistryCache()
        packet = reader.read(1)
        computed = self.cached(packet, cache)
        baseline_signature = cache.topology_signature(packet, computed['parameters'])
        duplicate = dict(packet, ids_a=list(packet['ids_a'])+[next(iter(packet['ids_a']))])
        expected = topology_signature(duplicate, computed['parameters'])
        self.assertNotEqual(expected, baseline_signature)
        self.assertEqual(cache.topology_signature(duplicate, computed['parameters']), expected)
        for kind in ('bonds', 'settings', 'selection', 'scopes', 'materialized_metadata'):
            altered = dict(packet)
            if kind == 'bonds':
                altered['bonds'] = list(packet['bonds'])[:-1]
            elif kind == 'settings':
                altered['settings'] = dict(packet['settings'], hydrophobic_distance=7.)
            elif kind == 'selection':
                altered['ids_a'] = set(list(packet['ids_a'])[1:])
            elif kind == 'scopes':
                altered['nonzero_scopes'] = set(packet['nonzero_scopes']) | {('extra',)}
            else:
                altered = self.plain(packet)
                altered['atoms'][0]['name'] = 'RENAMED'
            with self.subTest(kind=kind):
                expected = bridge.compute_analysis(self.plain(altered))
                self.assertEqual(self.cached(altered, cache), expected)
                record = compact_record(altered, expected, topology_cache=cache)
                self.assertEqual(aggregate_ensemble([record])['valid_frames'], 1)

    def test_dynamic_targets_keep_exact_membership_fallback(self):
        a = 'sealed_A within 50 of sealed_B'
        reader, cache = self.reader(a), TrajectoryChemistryCache()
        for state in (1, 2):
            packet = reader.read(state)
            self.assertFalse(reader.fast)
            self.assertEqual(packet['signature_kind'], 'legacy')
            self.assertEqual(self.cached(packet, cache), bridge.compute_analysis(self.exact(state, a)))

    def test_source_mutations_remain_invalid_after_sealed_capture(self):
        reader = self.reader()
        packet = reader.read(2)
        self.assertEqual(reader.begin_validation(), (True, ''))
        cmd.translate([.01, 0, 0], 'sealed_B', state=2)
        self.assertFalse(reader.validate(2, packet['source_signature'])[0])
        cmd.alter('sealed_B and index 1', 'formal_charge=1')
        self.assertFalse(reader.end_validation()[0])

    def test_cancelled_compute_and_later_frames_leave_old_record_independent(self):
        reader, cache = self.reader(), TrajectoryChemistryCache()
        first = reader.read(1)
        record = compact_record(first, self.cached(first, cache), topology_cache=cache)
        saved = deepcopy(record)
        with cache.activate():
            with self.assertRaises(AnalysisCancelled):
                bridge.compute_analysis(reader.read(2), cancel=lambda: True)
        self.cached(reader.read(2), cache)
        self.assertEqual(record, saved)
        self.assertEqual(aggregate_ensemble([record]), aggregate_ensemble([saved]))


if __name__ == '__main__':
    unittest.main()
