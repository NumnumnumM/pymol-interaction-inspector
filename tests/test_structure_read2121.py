"""Native context materialization preserves exact analytical input semantics."""
from contextlib import ExitStack
import os
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol import cmd
    from interaction_inspector import bridge, structure_guard
except ImportError:
    cmd = None


@unittest.skipIf(cmd is None, 'Native PyMOL runtime required')
class StructureReadTests(unittest.TestCase):
    def setUp(self):
        for result in list(bridge._RESULTS.values()): bridge.clear_result(result)
        cmd.reinitialize(); cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.fab('AVLD', 'read_rec', chain='A')
        cmd.fragment('benzene', 'read_lig')
        cmd.alter('read_rec or read_lig', 'q=1')

    def tearDown(self):
        for result in list(bridge._RESULTS.values()): bridge.clear_result(result)
        self.assertFalse(structure_guard.private_selections())
        self.assertFalse([n for n in cmd.get_names('selections') if n.startswith('_ia_context')])

    def inline_read(self, *args, **kwargs):
        """Use inline byres/neighbor expressions, as the unmaterialized reader did.

        This changes only how the context is evaluated by native PyMOL, not
        data classification, normalization, or expected snapshot construction.
        """
        contexts = {}
        select, delete, index = cmd.select, cmd.delete, cmd.index
        objects, model = cmd.get_object_list, cmd.get_model
        def expand(expression):
            for name, raw in contexts.items(): expression = expression.replace('%'+name, raw)
            return expression
        def inline_select(name, expression, *a, **k):
            if str(name).startswith('_ia_context'):
                contexts[name] = expression
                return 1
            return select(name, expression, *a, **k)
        def inline_delete(name, *a, **k):
            return None if name in contexts else delete(name, *a, **k)
        with ExitStack() as stack:
            stack.enter_context(patch.object(cmd, 'select', side_effect=inline_select))
            stack.enter_context(patch.object(cmd, 'delete', side_effect=inline_delete))
            stack.enter_context(patch.object(cmd, 'index', side_effect=lambda s,*a,**k:index(expand(s),*a,**k)))
            stack.enter_context(patch.object(cmd, 'get_object_list', side_effect=lambda s,*a,**k:objects(expand(s),*a,**k)))
            stack.enter_context(patch.object(cmd, 'get_model', side_effect=lambda s,*a,**k:model(expand(s),*a,**k)))
            return bridge._read_structure(*args, **kwargs)

    def compare(self, a='model read_rec', b='model read_lig', state=1, **kwargs):
        names = set(cmd.get_names('selections'))
        native = bridge._read_structure(a, b, state, **kwargs)
        inline = self.inline_read(a, b, state, **kwargs)
        self.assertEqual(native, inline)
        self.assertEqual(set(cmd.get_names('selections')), names)
        return native

    def test_complete_residue_and_neighbor_context_and_explicit_water_scope(self):
        cmd.pseudoatom('read_water', name='O', elem='O', resn='HOH', resi='101', pos=[0, 0, 0])
        cmd.pseudoatom('read_lig', name='OW', elem='O', resn='HOH', resi='102', pos=[1, 0, 0])
        # An out-of-scope water can still be a bonded context neighbor. That
        # does not promote it to the explicitly selected bridge-water scope.
        cmd.bond('read_lig and index 1', 'read_lig and resi 102')
        data = self.compare('read_rec and resi 2 and name CB', 'read_lig and index 1',
                            water_selection='read_water and resi 101')
        atoms, bonds, a, b, states, scopes = data
        self.assertEqual(len(a), 1); self.assertEqual(len(b), 1)
        self.assertTrue(any(atom['resn'] == 'VAL' and atom['name'] != 'CB' for atom in atoms))
        water = {atom['resi']: atom for atom in atoms if atom['resn'] == 'HOH'}
        self.assertTrue(water['101']['bridge_water'])
        self.assertTrue(water['101']['water_scope_selected'])
        self.assertFalse(water['102']['bridge_water'])

    def test_distant_observed_occupancy_keeps_full_object_and_chain_scope(self):
        cmd.alter('read_rec', 'q=0')
        cmd.alter('read_rec and resi 4', 'q=1')
        data = self.compare('read_rec and resi 2 and name CB')
        self.assertIn(('read_rec',), data[-1])
        self.assertIn(('read_rec', '', 'A'), data[-1])
        self.assertFalse(any(atom['object'] == 'read_rec' and atom['resi'] == '4' for atom in data[0]))

    def test_static_receptor_with_discrete_state_two_retains_exact_members(self):
        cmd.fragment('val', 'state_one'); cmd.fragment('ala', 'state_two')
        cmd.create('discrete_lig', 'state_one', 1, 1, discrete=1)
        cmd.create('discrete_lig', 'state_two', 1, 2, discrete=1)
        cmd.delete('state_one or state_two')
        data = self.compare(b='model discrete_lig', state=2)
        self.assertEqual(data[4]['read_rec'], 1)
        self.assertEqual(data[4]['discrete_lig'], 2)
        self.assertEqual(len(data[3]), len(cmd.get_model('discrete_lig', state=2).atom))

    def test_failed_model_read_releases_materialized_context_and_user_selection_survives(self):
        cmd.select('my_atoms', 'read_rec and resi 2')
        names, members = set(cmd.get_names('selections')), set(cmd.index('%my_atoms'))
        with patch.object(cmd, 'get_model', side_effect=RuntimeError('read interrupted')):
            with self.assertRaisesRegex(RuntimeError, 'read interrupted'):
                bridge._read_structure('read_rec', 'read_lig', 1)
        self.assertEqual(set(cmd.get_names('selections')), names)
        self.assertEqual(set(cmd.index('%my_atoms')), members)

    def test_source_guard_still_detects_coordinate_charge_and_occupancy_changes(self):
        changes = (lambda:cmd.translate([.2, 0, 0], 'read_lig'),
                   lambda:cmd.alter('read_lig and index 1', 'formal_charge=1'),
                   lambda:cmd.alter('read_lig and index 1', 'q=0'))
        for change in changes:
            prepared = bridge.prepare_analysis('read_rec', 'read_lig')
            try:
                self.assertTrue(structure_guard.check_signature(prepared['source_guard'])[0])
                change()
                self.assertFalse(structure_guard.check_signature(prepared['source_guard'])[0])
            finally:
                bridge.discard_analysis(prepared)

    def test_normalized_same_chain_guard_includes_the_excluded_residue(self):
        prepared = bridge.prepare_analysis('read_rec', 'read_rec and resi 2')
        try:
            self.assertTrue(prepared['selection_resolution']['active'])
            self.assertTrue(structure_guard.check_signature(prepared['source_guard'])[0])
            cmd.translate([.2, 0, 0], 'read_rec and resi 2 and name CA')
            self.assertFalse(structure_guard.check_signature(prepared['source_guard'])[0])
        finally:
            bridge.discard_analysis(prepared)


if __name__ == '__main__': unittest.main()
