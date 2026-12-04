"""Canonical source hashes and publication copies retain their old semantics."""
from copy import deepcopy
import hashlib
import json
import os
import random
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol import cmd
    from interaction_inspector import bridge, structure_guard
except ImportError:
    cmd = None


def canonical_reference(structure, matrices):
    atoms, bonds, ids_a, ids_b, states, scopes = structure_guard._unpack(structure)
    fields = sorted({field for atom in atoms for field in atom})
    payload = dict(atom_fields=fields,
        atoms=[[atom.get(field) for field in fields]
               for atom in sorted(atoms, key=lambda atom: atom['id'])],
        bonds=sorted((min(i, j), max(i, j), order) for i, j, order in bonds),
        a=sorted(ids_a), b=sorted(ids_b), object_states=sorted(states.items()),
        object_matrices=[(obj, state, tuple(matrices.get((obj, state), ()) or ()))
                         for obj, state in sorted(states.items())],
        nonzero_scopes=sorted(scopes))
    encoded = json.dumps(payload, sort_keys=True, ensure_ascii=False,
                         allow_nan=False, separators=(',', ':')).encode('utf-8')
    return hashlib.sha256(encoded).hexdigest()


class Metadata(dict):
    def get(self, key, default=None):
        return 'custom read' if key == 'extra' else super().get(key, default)


@unittest.skipIf(cmd is None, 'Native PyMOL runtime required')
class SnapshotCompatibilityTests(unittest.TestCase):
    def fingerprint(self, structure):
        matrices = {('object', 1): tuple(range(16)), ('second', 2): ()}
        with patch.object(structure_guard.cmd, 'get_object_matrix',
                          side_effect=lambda obj, state: matrices.get((obj, state), ())):
            result = structure_guard._fingerprint(structure)
        self.assertEqual(result, canonical_reference(structure, matrices))
        return result

    def sample(self):
        atoms = [dict(id='object`'+str(i), object='object', index=i,
                      coord=[float(i), -0., i/7], formal_charge=0,
                      name='Cα'+str(i), metadata=None) for i in range(1, 9)]
        bonds = [(atoms[i]['id'], atoms[i+1]['id'], i%3+1) for i in range(7)]
        return atoms, bonds, {atom['id'] for atom in atoms[:4]}, \
            {atom['id'] for atom in atoms[4:]}, {'object': 1, 'second': 2}, {('object',)}

    def test_canonical_digest_preserves_uniform_and_heterogeneous_schemas(self):
        base = self.sample()
        self.fingerprint(base)
        for field in ('name', 'metadata', 'coord', 'formal_charge'):
            value = deepcopy(base)
            value[0][0].pop(field)
            self.fingerprint(value)
        value = deepcopy(base)
        value[0][3]['nested'] = {'list': [1, {'value': '原子'}]}
        self.fingerprint(value)
        value[0][1] = Metadata(value[0][1], extra='stored value')
        self.fingerprint(value)
        self.fingerprint(([], [], set(), set(), {}, set()))
        self.fingerprint(([{'id': 'only'}], [], {'only'}, set(), {}, set()))

    def test_digest_keeps_order_independence_and_all_source_fields(self):
        base = self.sample()
        expected = self.fingerprint(base)
        rng = random.Random(2160)
        for _ in range(25):
            value = deepcopy(base)
            rng.shuffle(value[0]); rng.shuffle(value[1])
            value[1][:] = [(j, i, order) if rng.randrange(2) else (i, j, order)
                           for i, j, order in value[1]]
            self.assertEqual(self.fingerprint(value), expected)
        for field, replacement in (('coord', [.1, -0., 0.]),
                                    ('formal_charge', 1), ('name', 'Changed')):
            value = deepcopy(base)
            value[0][0][field] = replacement
            self.assertNotEqual(self.fingerprint(value), expected)
        value = deepcopy(base)
        value[1][0] = (*value[1][0][:2], 4)
        self.assertNotEqual(self.fingerprint(value), expected)
        value = deepcopy(base)
        value[2].remove('object`1')
        self.assertNotEqual(self.fingerprint(value), expected)
        value = deepcopy(base)
        value[5].add(('object', '', 'A'))
        self.assertNotEqual(self.fingerprint(value), expected)

    def test_bond_min_max_compatibility_for_equal_mixed_numeric_labels(self):
        self.fingerprint(([], [(1, 1., 1), (2., 1, 2), (1, 2., 3)],
                          set(), set(), {}, set()))

    def test_flat_copy_detaches_dicts_and_mutable_coordinates_both_directions(self):
        atoms = self.sample()[0]
        original = deepcopy(atoms)
        copied = bridge._copy_chemical_atoms(atoms)
        self.assertEqual(copied, original)
        self.assertIsNot(copied, atoms)
        for old, new in zip(atoms, copied):
            self.assertIsNot(new, old)
            self.assertIsNot(new['coord'], old['coord'])
        atoms[0]['coord'][0] = 900
        atoms[0]['name'] = 'SOURCE'
        self.assertEqual(copied[0], original[0])
        copied[1]['coord'][0] = -900
        copied[1]['name'] = 'COPY'
        self.assertEqual(atoms[1], original[1])

    def test_nested_custom_and_shared_containers_keep_deepcopy_alias_semantics(self):
        shared_coord = [1., 2., 3.]
        shared_metadata = {'mutable': [[2, 3]]}
        for atoms in (
            [{'id': 'a', 'coord': shared_coord}, {'id': 'b', 'coord': shared_coord}],
            [dict(id='a', coord=[1., 2., 3.], metadata=shared_metadata),
             dict(id='b', coord=[4., 5., 6.], metadata=shared_metadata)],
            [Metadata(id='a', coord=[1., 2., 3.], extra='stored')],
            [dict(id='a', coord=[1., [2., 3.]])],
        ):
            copied = bridge._copy_chemical_atoms(atoms)
            self.assertEqual(copied, deepcopy(atoms))
            self.assertIsNot(copied, atoms)
            if len(atoms) == 2:
                key = 'metadata' if 'metadata' in atoms[0] else 'coord'
                self.assertIs(copied[0][key], copied[1][key])
                self.assertIsNot(copied[0][key], atoms[0][key])
        atom = {'id': 'a', 'coord': [1., 2., 3.]}
        copied = bridge._copy_chemical_atoms([atom, atom])
        self.assertIs(copied[0], copied[1])
        self.assertIsNot(copied[0], atom)
        copied = bridge._copy_chemical_atoms((atom, atom))
        self.assertIsInstance(copied, tuple)
        self.assertIs(copied[0], copied[1])
        self.assertIsNot(copied[0], atom)

    def test_native_publication_retains_detached_snapshot_and_full_source_check(self):
        cmd.reinitialize(); cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.fragment('val', 'copy_a'); cmd.fragment('ala', 'copy_b')
        prepared = bridge.prepare_analysis('copy_a', 'copy_b', name='copy_result')
        source = deepcopy(prepared['atoms'])
        result = None
        try:
            result = bridge.finalize_analysis(prepared, bridge.compute_analysis(prepared))
            snapshot = result['chemical_structure']['atoms']
            self.assertEqual(snapshot, source)
            prepared['atoms'][0]['coord'][0] += 50
            self.assertEqual(snapshot, source)
            cmd.alter('copy_a and index 1', 'formal_charge=1')
            self.assertFalse(structure_guard.check_signature(bridge.result_guard(result))[0])
        finally:
            if result is not None:
                bridge.clear_result(result)
            bridge.discard_analysis(prepared)
        self.assertFalse(structure_guard.private_selections())


if __name__ == '__main__':
    unittest.main()
