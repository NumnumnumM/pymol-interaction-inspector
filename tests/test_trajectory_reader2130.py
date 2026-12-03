"""Native trajectory snapshots keep exact chemistry and auditable sources."""
from copy import deepcopy
import threading
import unittest
from unittest.mock import patch

try:
    from pymol import cmd
    from interaction_inspector import bridge
    from interaction_inspector.structure_guard import private_selections
    from interaction_inspector.trajectory_reader import (TrajectoryReader,
        FAST_SIGNATURE_KIND, prepared_signature, verify_prepared)
except ImportError:
    cmd = None


@unittest.skipIf(cmd is None, 'Native PyMOL runtime required')
class TrajectoryReaderTests(unittest.TestCase):
    def setUp(self):
        cmd.reinitialize()
        cmd.fab('ACDKLY', 'reader_A', chain='A')
        cmd.fragment('benzene', 'reader_B')
        cmd.alter('reader_A or reader_B', 'q=1.;b=31.')
        cmd.create('reader_B', 'reader_B', 1, 2)
        cmd.translate([.4, .2, 0], 'reader_B', state=2)
        self.readers = []
        self.exact_inputs = []
        self.before_guards = private_selections()

    def tearDown(self):
        for reader in self.readers:
            reader.close()
        for prepared in self.exact_inputs:
            bridge.discard_analysis(prepared)
        self.assertEqual(private_selections(), self.before_guards)

    def reader(self, a='model reader_A', b='model reader_B', **kwargs):
        reader = TrajectoryReader(a, b, **kwargs)
        self.readers.append(reader)
        return reader

    def exact(self, state, a='model reader_A', b='model reader_B', **kwargs):
        prepared = bridge.prepare_analysis(a, b, state=state, **kwargs)
        self.exact_inputs.append(prepared)
        return prepared

    def assert_same_input(self, left, right):
        for key in ('atoms', 'bonds', 'ids_a', 'ids_b', 'object_states',
                    'nonzero_scopes', 'selection_a', 'selection_b',
                    'requested_selection_a', 'requested_selection_b',
                    'selection_resolution', 'overlap_mode', 'water_selection', 'settings'):
            self.assertEqual(left[key], right[key], key)

    def test_fast_frames_are_exact_inputs_and_have_independent_coordinate_containers(self):
        reader = self.reader()
        first = reader.read(1)
        first_copy = deepcopy({k: v for k, v in first.items() if k != 'source_guard'})
        second = reader.read(2)
        self.assertTrue(reader.fast)
        self.assertEqual(first['signature_kind'], FAST_SIGNATURE_KIND)
        self.assertEqual({k: v for k, v in first.items() if k != 'source_guard'}, first_copy)
        for state, prepared in ((1, first), (2, second)):
            exact = self.exact(state)
            self.assert_same_input(prepared, exact)
            self.assertEqual(prepared['source_signature'], prepared_signature(exact))
            self.assertEqual(bridge.compute_analysis(prepared), bridge.compute_analysis(exact))
        second['atoms'][0]['coord'][0] += 1
        self.assertEqual(first['atoms'], first_copy['atoms'])

    def test_validation_batch_reads_metadata_twice_not_once_per_frame(self):
        reader = self.reader()
        entries = [reader.read(state) for state in (1, 2)]
        with patch.object(bridge, '_read_structure', wraps=bridge._read_structure) as read:
            self.assertEqual(reader.begin_validation(), (True, ''))
            for entry in entries:
                self.assertEqual(reader.validate(entry['state'], entry['source_signature']), (True, ''))
            self.assertEqual(reader.end_validation(), (True, ''))
            self.assertEqual(read.call_count, 2)
        self.assertLessEqual(len(private_selections() - self.before_guards), len(reader._object_leases) + 1)

    def test_custom_signature_replays_fresh_bridge_input_and_detects_edits(self):
        reader = self.reader()
        entry = reader.read(2)
        exact = self.exact(2)
        self.assertEqual(verify_prepared(exact, entry['source_signature']), (True, ''))
        cmd.translate([.01, 0, 0], 'reader_B', state=2)
        self.assertFalse(verify_prepared(self.exact(2), entry['source_signature'])[0])

    def test_coordinate_change_during_validation_is_not_a_zero_contact_frame(self):
        reader = self.reader()
        entry = reader.read(2)
        self.assertEqual(reader.begin_validation(), (True, ''))
        cmd.translate([.01, 0, 0], 'reader_B', state=2)
        unchanged, reason = reader.validate(2, entry['source_signature'])
        self.assertFalse(unchanged)
        self.assertTrue(reason)

    def test_chemistry_occupancy_and_membership_edits_invalidate_global_metadata(self):
        for change in ('formal_charge=1', 'q=.5', 'name="RENAMED"'):
            with self.subTest(change=change):
                reader = self.reader()
                reader.read(1)
                self.assertTrue(reader.begin_validation()[0])
                cmd.alter('reader_B and index 1', change)
                self.assertFalse(reader.end_validation()[0])
                reader.close()
                # Restore the complete object so each subcase begins with a
                # fresh native identity and a newly captured metadata lease.
                cmd.delete('reader_B')
                cmd.fragment('benzene', 'reader_B')
                cmd.alter('reader_B', 'q=1.')
                cmd.create('reader_B', 'reader_B', 1, 2)

    def test_identical_same_name_replacement_is_not_accepted(self):
        reader = self.reader()
        entry = reader.read(1)
        model = cmd.get_model('reader_B')
        cmd.delete('reader_B')
        cmd.load_model(model, 'reader_B')
        cmd.create('reader_B', 'reader_B', 1, 2)
        self.assertFalse(reader.begin_validation()[0])
        self.assertFalse(reader.validate(1, entry['source_signature'])[0])

    def test_state_count_and_topology_changes_are_checked_after_pass(self):
        reader = self.reader()
        reader.read(1)
        self.assertTrue(reader.begin_validation()[0])
        cmd.create('reader_B', 'reader_B', 1, 3)
        self.assertFalse(reader.end_validation()[0])

    def test_bond_changes_invalidate_chemistry_even_when_coordinates_match(self):
        reader = self.reader()
        reader.read(1)
        self.assertTrue(reader.begin_validation()[0])
        model = cmd.get_model('reader_B')
        bond = model.bond[0]
        first, second = [model.atom[i].index for i in bond.index]
        cmd.unbond('reader_B and index '+str(first), 'reader_B and index '+str(second))
        self.assertFalse(reader.end_validation()[0])

    def test_transformed_objects_match_the_native_world_coordinates(self):
        cmd.set('matrix_mode', 1)
        cmd.transform_object('reader_B', [0., -1., 0., 4., 1., 0., 0., -2.,
                                         0., 0., 1., 1., 0., 0., 0., 1.])
        reader = self.reader()
        for state in (1, 2):
            prepared = reader.read(state)
            self.assert_same_input(prepared, self.exact(state))
            self.assertTrue(reader.validate(state, prepared['source_signature'])[0])

    def test_water_and_zero_occupancy_context_is_not_narrowed(self):
        cmd.pseudoatom('reader_B', resn='HOH', name='O', elem='O', resi='900', pos=[1, 2, 3])
        cmd.alter('reader_B and resn HOH', 'q=0.')
        reader = self.reader(settings={'occupancy_policy': 'auto'})
        prepared = reader.read(1)
        exact = self.exact(1, settings={'occupancy_policy': 'auto'})
        self.assert_same_input(prepared, exact)
        self.assertTrue(any(a['bridge_water'] for a in prepared['atoms']))

    def test_geometry_dependent_and_named_selections_use_exact_fallback(self):
        cmd.select('reader_region', 'reader_A and resi 1-3')
        for a in ('reader_region', 'model reader_A within 100 of model reader_B'):
            with self.subTest(selection=a):
                reader = self.reader(a=a)
                for state in (1, 2):
                    prepared = reader.read(state)
                    self.assertFalse(reader.fast)
                    self.assertEqual(prepared['signature_kind'], 'legacy')
                    self.assert_same_input(prepared, self.exact(state, a=a))
                    self.assertTrue(reader.validate(state, prepared['source_signature'])[0])
                reader.close()

    def test_discrete_object_uses_exact_per_state_membership(self):
        cmd.create('reader_discrete', 'reader_B', 1, 1, discrete=1)
        cmd.create('reader_discrete', 'reader_B', 2, 2, discrete=1)
        reader = self.reader(b='model reader_discrete')
        for state in (1, 2):
            prepared = reader.read(state)
            self.assertFalse(reader.fast)
            self.assert_same_input(prepared, self.exact(state, b='model reader_discrete'))
            self.assertTrue(reader.validate(state, prepared['source_signature'])[0])

    def test_same_chain_normalization_stays_exact_and_protects_excluded_atoms(self):
        reader = self.reader(a='model reader_A', b='model reader_A and resi 2')
        prepared = reader.read(1)
        self.assertFalse(reader.fast)
        self.assert_same_input(prepared, self.exact(1, a='model reader_A', b='model reader_A and resi 2'))
        self.assertTrue(reader.validate(1, prepared['source_signature'])[0])
        cmd.alter('reader_A and resi 2 and name CA', 'q=.5')
        self.assertFalse(reader.validate(1, prepared['source_signature'])[0])

    def test_fallback_leases_are_bounded_by_objects_not_frames(self):
        cmd.select('reader_region', 'reader_A')
        reader = self.reader(a='reader_region')
        entries = [reader.read(1) for _ in range(12)]
        self.assertFalse(reader.fast)
        self.assertLessEqual(len(private_selections()-self.before_guards), len(reader._object_leases))
        self.assertTrue(reader.validate(1, entries[-1]['source_signature'])[0])

    def test_dynamic_later_only_atom_identity_is_leased_before_it_enters_context(self):
        self._moving_region_fixture(include_later=True)
        reader = self.reader(a='reader_dynamic_region')
        first = reader.read(1)
        cmd.select('reader_dynamic_region', 'reader_A and resi 2')
        later = reader.read(2)
        self.assertFalse(reader.fast)
        first_atoms = {a['id'] for a in first['atoms'] if a['object'] == 'reader_A'}
        later_atoms = {a['id'] for a in later['atoms'] if a['object'] == 'reader_A'}
        self.assertTrue(first_atoms.isdisjoint(later_atoms))
        lease, expected = reader._object_leases['reader_A']
        later_index = next(a['index'] for a in later['atoms'] if a['object'] == 'reader_A')
        self.assertTrue(any(entry[2] == later_index for entry in expected))
        self._replace_later_atom()
        cmd.select('reader_dynamic_region', 'reader_A and resi 2')
        exact = self.exact(2, a='reader_dynamic_region')
        self.assertEqual(exact['source_guard'].digest, later['source_signature'])
        # Hash-equivalent chemistry/coordinates cannot authorize a new native
        # atom which replaced the selected atom after its frame was captured.
        self.assertFalse(reader.validate(2, later['source_signature'])[0])

    def test_dynamic_newly_added_atom_extends_only_an_intact_identity_lease(self):
        self._moving_region_fixture(include_later=False)
        reader = self.reader(a='reader_dynamic_region')
        reader.read(1)
        cmd.pseudoatom('reader_A', name='CB', elem='C', resn='ALA', resi='2', chain='A', pos=[100, 0, 0])
        cmd.select('reader_dynamic_region', 'reader_A and resi 2')
        later = reader.read(2)
        lease, expected = reader._object_leases['reader_A']
        self.assertEqual(len(expected), 2)
        self.assertTrue(reader.validate(2, later['source_signature'])[0])
        self._replace_later_atom()
        cmd.select('reader_dynamic_region', 'reader_A and resi 2')
        self.assertEqual(self.exact(2, a='reader_dynamic_region')['source_guard'].digest,
                         later['source_signature'])
        self.assertFalse(reader.validate(2, later['source_signature'])[0])

    def _moving_region_fixture(self, include_later):
        cmd.delete('reader_A or reader_B')
        cmd.pseudoatom('reader_A', name='CA', elem='C', resn='ALA', resi='1', chain='A', pos=[0, 0, 0])
        if include_later:
            cmd.pseudoatom('reader_A', name='CB', elem='C', resn='ALA', resi='2', chain='A', pos=[100, 0, 0])
        cmd.pseudoatom('reader_B', name='C1', elem='C', resn='LIG', resi='1', chain='B', pos=[1, 0, 0])
        cmd.create('reader_B', 'reader_B', 1, 2)
        cmd.translate([100, 0, 0], 'reader_B', state=2)
        cmd.select('reader_dynamic_region', 'reader_A and resi 1')

    def test_failed_new_object_identity_lease_does_not_leak_the_exact_frame_guard(self):
        cmd.select('reader_region', 'reader_A')
        reader = self.reader(a='reader_region')
        reader.read(1)
        before = private_selections()
        cmd.create('reader_new_source', 'reader_A')
        cmd.select('reader_region', 'reader_new_source')
        with patch('interaction_inspector.trajectory_reader.capture_signature', side_effect=RuntimeError('lease failure')):
            with self.assertRaisesRegex(RuntimeError, 'lease failure'):
                reader.read(2)
        self.assertEqual(private_selections(), before)

    def _replace_later_atom(self):
        cmd.remove('reader_A and resi 2')
        cmd.pseudoatom('reader_A', name='CB', elem='C', resn='ALA', resi='2', chain='A', pos=[100, 0, 0])

    def test_requested_frame_10001_is_supported_without_changing_display_state(self):
        cmd.create('reader_B', 'reader_B', 1, 10001)
        before = cmd.get_state(), tuple(cmd.get_view()), cmd.get_pdbstr('reader_A', state=1)
        reader = self.reader()
        prepared = reader.read(10001)
        self.assert_same_input(prepared, self.exact(10001))
        self.assertTrue(reader.validate(10001, prepared['source_signature'])[0])
        self.assertEqual(before, (cmd.get_state(), tuple(cmd.get_view()), cmd.get_pdbstr('reader_A', state=1)))

    def test_reader_rejects_other_thread_and_closes_idempotently(self):
        reader = self.reader()
        reader.read(1)
        errors = []
        def run():
            try:
                reader.read(1)
            except RuntimeError as error:
                errors.append(str(error))
        thread = threading.Thread(target=run)
        thread.start(); thread.join()
        self.assertTrue(errors)
        reader.close(); reader.close()
        with self.assertRaisesRegex(RuntimeError, '关闭'):
            reader.read(1)


if __name__ == '__main__':
    unittest.main()
