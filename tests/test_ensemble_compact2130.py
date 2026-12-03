"""Long trajectory summaries preserve source evidence without atom snapshots."""
from copy import deepcopy
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from interaction_inspector.comparison import completed_record
from interaction_inspector.engine import analyze, AnalysisCancelled
from interaction_inspector.ensemble import aggregate_ensemble, compact_record, export_ensemble
from tests.fixtures import atom, hydrophobic_fixture, polar_fixture


def inputs(state=1, distance=3.8, settings=None):
    atoms, bonds, a, b = hydrophobic_fixture(distance)
    prepared = dict(atoms=atoms, bonds=bonds, ids_a=a, ids_b=b, nonzero_scopes=set(),
                    state=state, selection_a='receptor', selection_b='ligand',
                    water_selection=None, source_signature='frame-'+str(state))
    computed = analyze(atoms, bonds, a, b, settings=settings)
    computed['rules_version'] = '1.1.0'
    return prepared, computed


def legacy(prepared, computed):
    record = completed_record(prepared, computed, 'state '+str(prepared['state']))
    record['source_signature'] = prepared['source_signature']
    return record


class CompactEnsembleTests(unittest.TestCase):
    def test_hundred_complete_and_missing_frames_equal_full_snapshots_exactly(self):
        full, small = [], []
        for state in range(1, 101):
            if state % 13 == 0:
                record = dict(state=state, status='error', error='missing coordinates')
                full.append(record)
                small.append(deepcopy(record))
                continue
            prepared, computed = inputs(state, (3.6, 3.8, 30.)[state % 3])
            full.append(legacy(prepared, computed))
            small.append(compact_record(prepared, computed))
        self.assertEqual(aggregate_ensemble(small), aggregate_ensemble(full))

    def test_original_contact_index_and_candidate_status_are_not_collapsed(self):
        prepared, computed = inputs()
        lower = deepcopy(computed['interactions'][0])
        lower['distance'] = 3.5
        candidate = deepcopy(lower)
        candidate['status'] = 'candidate'
        candidate['distance'] = 3.7
        computed['interactions'].extend((lower, candidate))
        summary = aggregate_ensemble([compact_record(prepared, computed)])
        self.assertEqual(summary, aggregate_ensemble([legacy(prepared, computed)]))
        rows = {row['status']: row for row in summary['rows']}
        self.assertEqual(rows['matched']['occurrences'], [dict(state=1, distance=3.5, index=1)])
        self.assertEqual(rows['candidate']['occurrences'], [dict(state=1, distance=3.7, index=2)])

    def test_capture_has_no_source_coordinates_or_bonds_and_keeps_replay_result(self):
        prepared, computed = inputs()
        for index in range(100, 600):
            prepared['atoms'].append(atom(index, 'CX', 'C', (index*3., 0, 0), resi=str(index)))
        # Even an accidental completed input must not copy its atom snapshot.
        completed = legacy(prepared, computed)
        small = compact_record(prepared, completed)
        self.assertNotIn('chemical_structure', small)
        self.assertNotIn('atoms', small)
        self.assertNotIn('bonds', small)
        self.assertLessEqual(len(small._residues), 2)
        for key in ('interactions', 'parameters', 'summary', 'warnings', 'applicability', 'atom_filter'):
            self.assertEqual(small[key], computed[key])
        self.assertEqual(aggregate_ensemble([small]), aggregate_ensemble([completed]))

    def test_capture_is_detached_from_source_and_computation_mutations(self):
        prepared, computed = inputs()
        small = compact_record(prepared, computed)
        expected = aggregate_ensemble([legacy(prepared, computed)])
        prepared['atoms'][0]['resn'] = 'MUT'
        prepared['atoms'][0]['coord'][0] = 999.
        prepared['bonds'].clear()
        computed['interactions'][0]['distance'] = 9.
        computed['parameters']['hydrophobic_distance'] = 99.
        self.assertEqual(aggregate_ensemble([small]), expected)

    def test_deepcopy_preserves_internal_capture_for_on_demand_replay(self):
        prepared, computed = inputs()
        small = compact_record(prepared, computed)
        copied = deepcopy(small)
        copied['source_signature'] = 'checked-current-source'
        self.assertIsNot(copied['interactions'], small['interactions'])
        self.assertEqual(aggregate_ensemble([copied]), aggregate_ensemble([small]))
        self.assertEqual(copied['interactions'], computed['interactions'])

    def test_plain_or_serialized_topology_tags_cannot_bypass_structure_validation(self):
        prepared, computed = inputs()
        small = compact_record(prepared, computed)
        for external in (dict(small), json.loads(json.dumps(small))):
            external['topology_signature'] = small._topology
            external['_ensemble_compact'] = True
            summary = aggregate_ensemble([external])
            self.assertEqual(summary['valid_frames'], 0)
            self.assertEqual(summary['frames'][0]['status'], 'invalid')
            self.assertEqual(summary['rows'], [])

    def test_expanded_scene_record_rechecks_its_full_structure(self):
        records = []
        for state in (1, 2):
            prepared, computed = inputs(state)
            small = compact_record(prepared, computed)
            small['chemical_structure'] = legacy(prepared, computed)['chemical_structure']
            if state == 2:
                small['chemical_structure']['atoms'][0]['formal_charge'] = 1
            records.append(small)
        result = aggregate_ensemble(records)
        self.assertEqual(result['valid_frames'], 1)
        self.assertEqual(result['rows'][0]['state_values'], [1, None])

    def test_editing_internal_capture_state_or_analysis_metadata_invalidates_it(self):
        prepared, computed = inputs()
        for field, value in (('state', 2), ('parameters', {'occupancy_policy': 'strict'}),
                             ('rules_version', 'future')):
            small = compact_record(prepared, computed)
            small[field] = value
            summary = aggregate_ensemble([small])
            self.assertEqual(summary['valid_frames'], 0)
            self.assertIn('元数据', summary['frames'][0]['error'])

    def test_chemistry_and_bond_changes_are_still_na_without_coordinate_rejection(self):
        first, first_result = inputs()
        full, small = [legacy(first, first_result)], [compact_record(first, first_result)]
        for state, edit in ((2, 'coordinate'), (3, 'charge'), (4, 'bond')):
            prepared, computed = inputs(state, 3.6)
            if edit == 'charge':
                prepared['atoms'][0]['formal_charge'] = 1
            elif edit == 'bond':
                a, b, _ = prepared['bonds'][0]
                prepared['bonds'][0] = (a, b, 2)
            full.append(legacy(prepared, computed))
            small.append(compact_record(prepared, computed))
        summary = aggregate_ensemble(small)
        self.assertEqual(summary, aggregate_ensemble(full))
        self.assertEqual(summary['valid_frames'], 2)
        self.assertEqual(summary['rows'][0]['state_values'], [1, 1, None, None])

    def test_parameters_and_rules_are_compared_after_capture(self):
        full, small = [], []
        for state in (1, 2, 3):
            prepared, computed = inputs(state)
            if state == 2:
                computed['parameters']['hbond_distance'] = 3.2
            if state == 3:
                computed['rules_version'] = 'future'
            full.append(legacy(prepared, computed))
            small.append(compact_record(prepared, computed))
        summary = aggregate_ensemble(small)
        self.assertEqual(summary, aggregate_ensemble(full))
        self.assertEqual(summary['valid_frames'], 1)
        self.assertIn('分析参数', summary['frames'][1]['error'])
        self.assertIn('规则版本', summary['frames'][2]['error'])

    def test_filtered_atom_failure_is_retained_as_invalid_not_zero(self):
        full, small = [], []
        for state in (1, 2):
            prepared, computed = inputs(state, settings={'occupancy_policy': 'strict'})
            if state == 2:
                for atom_data in prepared['atoms']:
                    if atom_data['id'] in prepared['ids_a']:
                        atom_data['occupancy'] = 0.
                computed = analyze(prepared['atoms'], prepared['bonds'], prepared['ids_a'],
                                   prepared['ids_b'], settings={'occupancy_policy': 'strict'})
                computed['rules_version'] = '1.1.0'
            full.append(legacy(prepared, computed))
            small.append(compact_record(prepared, computed))
        summary = aggregate_ensemble(small)
        self.assertEqual(summary, aggregate_ensemble(full))
        self.assertEqual(summary['valid_frames'], 1)
        self.assertEqual(summary['rows'][0]['state_values'], [1, None])

    def test_bad_first_capture_does_not_establish_a_false_reference(self):
        prepared, computed = inputs()
        computed['interactions'][0]['distance'] = float('nan')
        bad = compact_record(prepared, computed)
        prepared2, computed2 = inputs(2)
        prepared2['atoms'][0]['formal_charge'] = 1
        summary = aggregate_ensemble([bad, compact_record(prepared2, computed2)])
        self.assertEqual(summary['valid_frames'], 1)
        self.assertEqual(summary['frames'][0]['status'], 'invalid')
        self.assertEqual(summary['frames'][1]['status'], 'complete')

    def test_failed_cancelled_and_pending_frames_keep_status_and_valid_denominator(self):
        prepared, computed = inputs()
        compact = compact_record(prepared, computed)
        frames = [compact, dict(state=2, status='cancelled', error='cancelled'),
                  dict(state=3, status='pending'), dict(state=4, status='error', error='missing')]
        before = deepcopy(frames)
        result = aggregate_ensemble(frames)
        self.assertEqual(result['valid_frames'], 1)
        self.assertEqual(result['rows'][0]['state_values'], [1, None, None, None])
        self.assertEqual(result['rows'][0]['frequency'], 1.)
        self.assertEqual(frames, before)

    def test_cancel_and_progress_callbacks_do_not_publish_partial_statistics(self):
        prepared, computed = inputs()
        records = [compact_record(dict(prepared, state=i), computed) for i in range(1, 1001)]
        progress, flag = [], [False]

        def update(value, message):
            progress.append((value, message))
            if value >= 70:
                flag[0] = True

        with self.assertRaises(AnalysisCancelled):
            aggregate_ensemble(records, progress=update, cancelled=lambda: flag[0])
        self.assertEqual([value for value, _ in progress], sorted(value for value, _ in progress))
        self.assertTrue(all(record['status'] == 'complete' for record in records))
        completed = []
        aggregate_ensemble(records[:1], progress=lambda *item: completed.append(item))
        self.assertEqual(completed[-1], (100, '构象统计完成'))

    def test_iterable_input_and_out_of_order_states_keep_original_frame_order(self):
        records = []
        for state in (10, 3, 21):
            prepared, computed = inputs(state)
            records.append(compact_record(prepared, computed))
        result = aggregate_ensemble(iter(records))
        self.assertEqual(result['states'], [10, 3, 21])
        self.assertEqual([entry['state'] for entry in result['rows'][0]['occurrences']], [10, 3, 21])
        with self.assertRaisesRegex(ValueError, '互不重复'):
            aggregate_ensemble([records[0], records[0]])

    def test_compact_polar_contacts_preserve_centroid_distance_and_evidence_definitions(self):
        atoms, bonds, a, b = polar_fixture()
        prepared = dict(atoms=atoms, bonds=bonds, ids_a=a, ids_b=b, state=1,
                        selection_a='A', selection_b='B', source_signature='polar')
        computed = analyze(atoms, bonds, a, b)
        computed['rules_version'] = '1.1.0'
        summary = aggregate_ensemble([compact_record(prepared, computed)])
        self.assertEqual(summary, aggregate_ensemble([legacy(prepared, computed)]))
        self.assertIn('salt_bridge', {row['type'] for row in summary['rows']})
        self.assertIn('hbond', {row['type'] for row in summary['rows']})

    def test_ten_thousand_and_one_frames_keep_all_states_exact_median_and_exports(self):
        templates = [inputs(1, distance) for distance in (3.8, 30., 3.6)]
        records = [compact_record(dict(templates[i % 3][0], state=i+1), templates[i % 3][1])
                   for i in range(10001)]
        result = aggregate_ensemble(records)
        self.assertEqual(result['total_frames'], 10001)
        self.assertEqual(result['valid_frames'], 10001)
        self.assertEqual(result['states'][-1], 10001)
        row = result['rows'][0]
        self.assertEqual(row['frames_present'], 6667)
        self.assertEqual(row['frequency'], 6667/10001)
        self.assertEqual((row['minimum'], row['median'], row['maximum']), (3.6, 3.8, 3.8))
        self.assertEqual(row['state_values'][:6], [1, 0, 1, 1, 0, 1])
        self.assertEqual(len(row['state_values']), 10001)
        self.assertTrue(all('chemical_structure' not in record for record in records))
        with TemporaryDirectory() as directory:
            path = Path(directory)/'full.json'
            export_ensemble(result, path)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8')), result)
            path = path.with_suffix('.csv')
            export_ensemble(result, path)
            with path.open(encoding='utf-8-sig', newline='') as source:
                exported = list(csv.DictReader(source))
            self.assertEqual(exported[0]['state_10001'], '0')
            self.assertEqual(exported[0]['frames_present'], '6667')
            self.assertEqual(len(path.with_name('full_states.csv').read_text(encoding='utf-8-sig').splitlines()), 10002)


if __name__ == '__main__':
    unittest.main()
