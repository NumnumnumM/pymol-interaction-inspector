"""Fast native counts stay tied to whole object names and remain fresh."""
import unittest
from unittest.mock import patch

try:
    from pymol import cmd, CmdException
    from interaction_inspector import bridge
    from interaction_inspector.structure_guard import private_selections
    from interaction_inspector.trajectory_reader import TrajectoryReader, _count_selection, prepared_signature
except ImportError:
    cmd = None


@unittest.skipIf(cmd is None, 'Native PyMOL required')
class NativeObjectCountTests(unittest.TestCase):
    def setUp(self):
        cmd.reinitialize()
        cmd.pseudoatom('count_A', q=1., name='CA', resn='ALA', resi='1', pos=[0., 0., 0.])
        cmd.pseudoatom('count_B', q=1., name='O1', elem='O', resn='LIG', resi='2', pos=[3., 0., 0.])
        self.readers = []
        self.guards = private_selections()

    def tearDown(self):
        for reader in self.readers:
            reader.close()
        self.assertEqual(private_selections(), self.guards)

    def reader(self, sealed=False, a='model count_A'):
        reader = TrajectoryReader(a, 'model count_B', sealed=sealed)
        self.readers.append(reader)
        return reader

    def test_object_count_includes_late_states_outside_the_coordinate_guard(self):
        # State 2 contains a new atom only. The old CA's compiled selection
        # has one state, while its molecular object correctly has two.
        cmd.pseudoatom('count_A', q=1., state=2, name='CB', resn='ALA', resi='2', pos=[5., 0., 0.])
        cmd.select('count_partial_scope', 'count_A and name CA', enable=0)
        self.assertEqual(cmd.count_states('%count_partial_scope'), 1)
        for sealed in (False, True):
            reader = self.reader(sealed, 'model count_A and name CA')
            reader.read(1)
            self.assertTrue(reader.fast)
            self.assertEqual(reader._counts['count_A'], 2)
            self.assertEqual(cmd.count_states(_count_selection('count_A')), 2)

    def test_new_state_with_new_atoms_is_rejected_before_the_next_capture(self):
        for sealed in (False, True):
            reader = self.reader(sealed, 'model count_A and name CA')
            reader.read(1)
            expected = reader._counts['count_A']
            cmd.pseudoatom('count_A', q=1., state=expected+2, name='NEW', resn='ALA', resi='9', pos=[8., 0., 0.])
            self.assertEqual(cmd.count_states(_count_selection('count_A')), expected+2)
            with self.assertRaises(bridge.SourceChangedError):
                reader.read(1)
            reader.close()
            cmd.delete('count_A')
            cmd.pseudoatom('count_A', q=1., name='CA', resn='ALA', resi='1', pos=[0., 0., 0.])

    def test_every_capture_uses_a_fresh_object_range_check(self):
        reader = self.reader(True)
        reader.read(1)
        native = cmd.count_states
        with patch.object(cmd, 'count_states', wraps=native) as count:
            reader.read(1)
            reader.read(1)
        requested = [call.args[0] for call in count.call_args_list]
        self.assertEqual(requested.count(_count_selection('count_A')), 2)
        self.assertEqual(requested.count(_count_selection('count_B')), 2)

    def test_supported_and_complex_names_keep_exact_object_counts(self):
        for name in ('ordinary_name', '1234', 'hyphen-name', 'dot.name'):
            cmd.pseudoatom(name, q=1., state=1, pos=[0., 0., 0.])
            cmd.create(name, name, 1, 2)
            self.assertEqual(cmd.count_states(_count_selection(name)), 2)
            self.assertEqual(cmd.count_states(_count_selection(name)), cmd.count_states(bridge._model_selection(name)))

    def test_rename_and_identical_replacement_cannot_borrow_old_identity(self):
        reader = self.reader(True)
        reader.read(1)
        model = cmd.get_model('count_A')
        cmd.set_name('count_A', 'renamed_A')
        with self.assertRaises((CmdException, bridge.SourceChangedError)):
            reader.read(1)
        cmd.load_model(model, 'count_A')
        self.assertFalse(reader.begin_validation()[0])
        self.assertFalse(reader.end_validation()[0])

    def test_unchanged_range_does_not_bypass_chemical_source_validation(self):
        reader = self.reader(True)
        frame = reader.read(1)
        self.assertEqual(reader.begin_validation(), (True, ''))
        self.assertEqual(reader.validate(1, frame['source_signature']), (True, ''))
        cmd.alter('count_B', 'formal_charge=1')
        self.assertFalse(reader.end_validation()[0])

    def test_full_multiobject_context_reuses_exact_existing_leases(self):
        cmd.create('count_A', 'count_A', 1, 2)
        cmd.translate([.25, -.5, .75], 'count_A', state=2)
        cmd.set('matrix_mode', 1)
        cmd.transform_object('count_A', [0., -1., 0., 2., 1., 0., 0., -3.,
                                         0., 0., 1., .5, 0., 0., 0., 1.])
        reader = self.reader(True)
        for state in (1, 2):
            packet = reader.read(state)
            self.assertTrue(reader.fast)
            for obj in reader._objects:
                self.assertEqual(reader._coordinate_selections[obj], '%'+reader._object_leases[obj][0].scope)
            exact = bridge.prepare_analysis(reader.selection_a, reader.selection_b, state=state)
            try:
                self.assertEqual(packet['source_signature'], prepared_signature(exact))
                self.assertEqual(bridge.compute_analysis(packet), bridge.compute_analysis(exact))
            finally:
                bridge.discard_analysis(exact)
        self.assertEqual(reader.begin_validation(), (True, ''))
        self.assertEqual(reader.end_validation(), (True, ''))

    def test_partial_multiobject_context_keeps_compound_selection_and_exact_input(self):
        cmd.pseudoatom('count_A', q=1., name='REMOTE', resn='GLY', resi='10', pos=[50., 50., 50.])
        cmd.create('count_A', 'count_A', 1, 2)
        cmd.translate([.4, 0., 0.], 'count_A', state=2)
        reader = self.reader(True, 'model count_A and name CA')
        entries = []
        for state in (1, 2):
            packet = reader.read(state)
            entries.append(packet)
            self.assertTrue(reader.fast)
            self.assertIn(' and ', reader._coordinate_selections['count_A'])
            self.assertEqual(reader._coordinate_selections['count_B'], '%'+reader._object_leases['count_B'][0].scope)
            self.assertFalse(any(atom['name'] == 'REMOTE' for atom in packet['atoms']))
            exact = bridge.prepare_analysis(reader.selection_a, reader.selection_b, state=state)
            try:
                self.assertEqual(packet['source_signature'], prepared_signature(exact))
                self.assertEqual(bridge.compute_analysis(packet), bridge.compute_analysis(exact))
            finally:
                bridge.discard_analysis(exact)
        # Unselected, unbonded, different-residue chemistry is outside the
        # original analytical context and must not be widened by the lease.
        cmd.alter('count_A and name REMOTE', 'resn="PHE"')
        self.assertEqual(reader.begin_validation(), (True, ''))
        for packet in entries:
            self.assertEqual(reader.validate(packet['state'], packet['source_signature']), (True, ''))
        self.assertEqual(reader.end_validation(), (True, ''))


if __name__ == '__main__':
    unittest.main()
