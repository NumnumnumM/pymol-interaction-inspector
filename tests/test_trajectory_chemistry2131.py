"""Cached chemistry must leave every frame's geometry and proof independent."""

from copy import deepcopy
import math
import unittest
from unittest.mock import patch

from interaction_inspector import engine
from interaction_inspector.ensemble import topology_signature
from interaction_inspector.trajectory_engine import TrajectoryChemistryCache
from tests.fixtures import atom, hydrophobic_fixture, polar_fixture


def payload(fixture=polar_fixture):
    atoms, bonds, a, b = fixture()
    return dict(atoms=atoms, bonds=bonds, ids_a=sorted(a), ids_b=sorted(b),
                settings={}, nonzero_scopes=[])


def compute(source, cache=None, **kwargs):
    args = (source['atoms'], source['bonds'], source['ids_a'], source['ids_b'],
            source.get('settings'), source.get('nonzero_scopes'))
    if cache is None:
        return engine.analyze(*args, **kwargs)
    with cache.activate():
        return engine.analyze(*args, **kwargs)


def aromatic_payload(single=False):
    atoms, bonds, selections = [], [], []
    for side, z in enumerate((0., 3.6)):
        ids = []
        for n in range(6):
            theta = n * math.pi / 3
            item = atom(side*10+n, 'C'+str(n), 'C',
                        [1.4*math.cos(theta), 1.4*math.sin(theta), z],
                        resn='LIG', resi=str(side+1), chain='AB'[side])
            atoms.append(item)
            ids.append(item['id'])
        bonds.extend((ids[n], ids[(n+1)%6], 1 if single else 1.5) for n in range(6))
        selections.append(ids)
    return dict(atoms=atoms, bonds=bonds, ids_a=selections[0], ids_b=selections[1],
                settings={}, nonzero_scopes=[])


class TrajectoryChemistryTests(unittest.TestCase):
    def test_all_coordinate_changes_refresh_hydrogens_centers_and_exact_rows(self):
        cache = TrajectoryChemistryCache()
        for n in range(12):
            source = payload()
            source['atoms'][1]['coord'] = [math.cos(n*.5), math.sin(n*.5), 0]
            for item in source['atoms'][2:]:
                item['coord'][0] += n*.2
            expected = compute(source)
            self.assertEqual(compute(source, cache), expected)
        self.assertEqual(cache.build_count, 1)

    def test_coordinate_only_frames_do_not_repeat_invariant_chemistry(self):
        cache = TrajectoryChemistryCache()
        source = payload()
        with patch.object(engine, '_chemical_plan', wraps=engine._chemical_plan) as build:
            compute(source, cache)
            for _ in range(4):
                source['atoms'][-1]['coord'][1] += .1
                compute(source, cache)
        self.assertEqual(build.call_count, 1)

    def test_typing_charge_occupancy_alternates_and_unknown_fields_invalidate(self):
        changes = [dict(formal_charge=1), dict(occupancy=0), dict(alt='B'),
                   dict(name='OXT'), dict(elem='S'), dict(resn='HIS'), dict(resi='99'),
                   dict(donor=True), dict(acceptor=False), dict(bridge_water=False),
                   dict(water_scope_selected=True), dict(is_protein=False),
                   dict(extra_metadata=['x', {'value': 1}])]
        for change in changes:
            with self.subTest(change=change):
                cache = TrajectoryChemistryCache()
                source = payload()
                compute(source, cache)
                source['atoms'][0].update(change)
                self.assertEqual(compute(source, cache), compute(source))
                self.assertEqual(cache.build_count, 2)

    def test_equal_python_scalars_with_different_types_are_not_same_metadata(self):
        for before, after in ((1, 1.), (1, True), (0, False)):
            cache = TrajectoryChemistryCache()
            source = payload()
            source['atoms'][0]['name'] = before
            compute(source, cache)
            source['atoms'][0]['name'] = after
            self.assertEqual(compute(source, cache), compute(source))
            self.assertEqual(cache.build_count, 2)

    def test_nested_metadata_mutation_does_not_mutate_saved_comparison(self):
        cache = TrajectoryChemistryCache()
        source = payload()
        source['atoms'][0]['extra'] = {'items': [1, 2]}
        compute(source, cache)
        source['atoms'][0]['extra']['items'][1] = True
        self.assertEqual(compute(source, cache), compute(source))
        self.assertEqual(cache.build_count, 2)
        source['atoms'][0]['extra'] = {'mixed': {1, 'two'}}
        compute(source, cache)
        self.assertEqual(compute(source, cache), compute(source))

    def test_custom_objects_are_never_trusted_as_reusable_metadata(self):
        class Mutable:
            def __deepcopy__(self, memo):
                return self
        for metadata in (Mutable(), [Mutable()], {'nested': Mutable()}):
            cache = TrajectoryChemistryCache()
            source = payload()
            source['atoms'][0]['extra'] = metadata
            compute(source, cache)
            self.assertEqual(compute(source, cache), compute(source))
            self.assertEqual(cache.build_count, 2)

    def test_nested_mapping_key_types_and_order_remain_exact(self):
        for before, after in (({1: 'x'}, {True: 'x'}),
                              ({'a': 1, 'b': 2}, {'b': 2, 'a': 1})):
            cache = TrajectoryChemistryCache()
            source = payload()
            source['atoms'][0]['name'] = before
            compute(source, cache)
            source['atoms'][0]['name'] = after
            self.assertEqual(compute(source, cache), compute(source))
            self.assertEqual(cache.build_count, 2)

    def test_bond_selection_parameters_and_nonzero_scopes_invalidate(self):
        for change in ('bonds', 'selection', 'settings', 'scopes'):
            with self.subTest(change=change):
                cache = TrajectoryChemistryCache()
                source = payload(hydrophobic_fixture)
                compute(source, cache)
                if change == 'bonds':
                    source['bonds'].append((source['ids_a'][0], source['ids_b'][0], 1))
                elif change == 'selection':
                    source['ids_a'].pop()
                elif change == 'settings':
                    source['settings']['hydrophobic_distance'] = 3.5
                else:
                    source['nonzero_scopes'].append(('other_object',))
                self.assertEqual(compute(source, cache), compute(source))
                self.assertEqual(cache.build_count, 2)

    def test_covalent_exclusions_are_rebuilt_after_bond_change(self):
        cache = TrajectoryChemistryCache()
        source = payload(hydrophobic_fixture)
        self.assertTrue(compute(source, cache)['interactions'])
        source['bonds'].append((source['ids_a'][0], source['ids_b'][0], 1))
        self.assertEqual(compute(source, cache), compute(source))
        self.assertFalse(compute(source, cache)['interactions'])

    def test_ring_normals_centers_and_bad_geometry_warning_are_fresh(self):
        cache = TrajectoryChemistryCache()
        source = aromatic_payload()
        self.assertTrue(any(r['type'] == 'pi_stacking' for r in compute(source, cache)['interactions']))
        source['atoms'][6]['coord'][2] += 1
        distorted = compute(source, cache)
        self.assertEqual(distorted, compute(source))
        self.assertFalse(any(r['type'] == 'pi_stacking' for r in distorted['interactions']))
        self.assertTrue(any('几何异常' in warning for warning in distorted['warnings']))
        source['atoms'][6]['coord'][2] -= 1
        self.assertEqual(compute(source, cache), compute(source))
        self.assertEqual(cache.build_count, 1)

    def test_single_bond_ring_planarity_warning_is_not_cached(self):
        cache = TrajectoryChemistryCache()
        source = aromatic_payload(single=True)
        original = compute(source, cache)
        self.assertTrue(any('只有单键' in warning for warning in original['warnings']))
        source['atoms'][0]['coord'][2] += 1
        source['atoms'][6]['coord'][2] += 1
        changed = compute(source, cache)
        self.assertEqual(changed, compute(source))
        self.assertFalse(any('只有单键' in warning for warning in changed['warnings']))
        self.assertEqual(cache.build_count, 1)

    def test_filtered_atom_coordinates_still_validate_on_cache_hit(self):
        cache = TrajectoryChemistryCache()
        source = payload()
        source['atoms'].append(atom(100, 'X', 'C', [50, 0, 0], occupancy=0))
        compute(source, cache)
        source['atoms'][-1]['coord'][0] = float('nan')
        with self.assertRaisesRegex(ValueError, '坐标无效'):
            compute(source, cache)

    def test_topology_proof_preserves_duplicate_selections_and_scalar_types(self):
        cache = TrajectoryChemistryCache()
        source = payload()
        result = compute(source, cache)
        original = cache.topology_signature(source, result['parameters'])
        source['ids_a'].append(source['ids_a'][0])
        compute(source, cache)
        duplicate = cache.topology_signature(source, result['parameters'])
        self.assertNotEqual(original, duplicate)
        self.assertEqual(duplicate, topology_signature(source, result['parameters']))
        source['atoms'][0]['formal_charge'] = True
        boolean = cache.topology_signature(source, result['parameters'])
        self.assertEqual(boolean, topology_signature(source, result['parameters']))

    def test_topology_proof_rechecks_coordinates_even_after_successful_computation(self):
        cache = TrajectoryChemistryCache()
        source = payload()
        result = compute(source, cache)
        cache.topology_signature(source, result['parameters'])
        source['atoms'][0]['coord'] = [float('nan'), 0, 0]
        with self.assertRaises(ValueError):
            cache.topology_signature(source, result['parameters'])

    def test_output_mutation_does_not_poison_later_cached_results(self):
        cache = TrajectoryChemistryCache()
        source = payload()
        first = compute(source, cache)
        first['parameters']['salt_distance'] = 99
        first['atom_filter']['A']['selected'] = 99
        first['interactions'][0]['a_ids'].clear()
        first['warnings'].append('external change')
        self.assertEqual(compute(source, cache), compute(source))

    def test_activation_is_scoped_and_failed_cancel_does_not_poison_next_frame(self):
        cache = TrajectoryChemistryCache()
        source = payload()
        compute(source, cache)
        with self.assertRaises(engine.AnalysisCancelled):
            compute(source, cache, cancel=lambda: True)
        self.assertIsNone(engine._CHEMISTRY_CACHE.get())
        self.assertEqual(compute(source, cache), compute(source))
        self.assertEqual(cache.build_count, 1)


if __name__ == '__main__':
    unittest.main()
