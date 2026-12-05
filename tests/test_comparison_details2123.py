"""Pair detail projection keeps the matrix's evidence and NA authority."""
from copy import deepcopy
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from interaction_inspector.comparison import ComparisonError, DISTANCE_DEFINITIONS
from interaction_inspector.comparison_details import build_pair_details, export_pair_details
from interaction_inspector.cross_comparison import build_cross_comparison
from interaction_inspector.fingerprint import KINDS, build_fingerprint
from tests.test_cross_comparison import record, add_contact, SEQUENCE


LEGACY_KEYS = ('reference_residue', 'target_residue', 'type', 'status', 'change', 'reason',
    'reference_rows', 'target_rows', 'reference_count', 'target_count',
    'reference_distance', 'target_distance', 'distance_definition')


def legacy_features(details):
    return sorted(json.dumps({key: feature[key] for key in LEGACY_KEYS}, sort_keys=True)
                  for feature in details['features'])


class PairDetailTests(unittest.TestCase):
    def build(self, records, anchor=0, first=0, second=1):
        original = deepcopy(records)
        matrix = build_fingerprint(records, reference_index=anchor)
        frozen = deepcopy(matrix)
        self.addCleanup(self.assertEqual, records, original)
        self.addCleanup(self.assertEqual, matrix, frozen)
        return build_pair_details(matrix, first, second), matrix

    def test_valid_projection_matches_existing_pair_details_and_source_rows(self):
        first, second = record(), record('second', 'X', start=101)
        for rec, number in ((first, 3), (second, 103)):
            add_contact(rec, number, status='matched', distance=2.8)
        add_contact(first, 5, 'hydrophobic', 'matched', 3.8)
        add_contact(second, 107, 'salt_bridge', 'matched', 4.4)
        details, _ = self.build([first, second])
        legacy = build_cross_comparison(first, second)
        self.assertEqual(legacy_features(details), legacy_features(legacy))
        self.assertEqual(details['counts'], legacy['counts'])
        shared = next(f for f in details['features'] if f['change'] == 'shared')
        self.assertEqual(shared['matrix_row'], 2)
        self.assertEqual((shared['reference_column'], shared['target_column']), (0, 1))
        self.assertEqual(shared['reference_rows'], [0])
        self.assertEqual(shared['target_rows'], [0])

    def test_all_six_types_retain_their_measurement_definitions(self):
        first, second = record(), record('second', 'X', start=101)
        for i, kind in enumerate(KINDS):
            add_contact(first, 3, kind, 'matched', 3.0 + i / 10)
            add_contact(second, 103, kind, 'matched', 3.2 + i / 10)
        details, _ = self.build([first, second])
        self.assertEqual(details['counts']['shared'], len(KINDS))
        self.assertEqual({f['type'] for f in details['features']}, set(KINDS))
        for feature in details['features']:
            self.assertEqual(feature['distance_definition'], DISTANCE_DEFINITIONS[feature['type']])
            self.assertEqual(feature['reference_rows'], [KINDS.index(feature['type'])])

    def test_counts_and_distances_do_not_define_a_contact_difference(self):
        first, second = record(), record('second', 'X', start=101)
        add_contact(first, 3, status='matched', distance=3.2)
        add_contact(first, 3, status='matched', distance=2.8)
        add_contact(second, 103, status='matched', distance=3.4)
        details, _ = self.build([first, second])
        feature, = details['features']
        self.assertEqual(feature['change'], 'shared')
        self.assertEqual((feature['reference_count'], feature['target_count']), (2, 1))
        self.assertEqual((feature['reference_distance'], feature['target_distance']), (2.8, 3.4))
        self.assertEqual(feature['reference_rows'], [0, 1])

    def test_candidate_and_matched_evidence_are_kept_as_distinct_features(self):
        first, second = record(), record('second', 'X', start=101)
        add_contact(first, 3, status='candidate')
        add_contact(second, 103, status='candidate', distance=3.3)
        add_contact(second, 103, status='matched', distance=2.7)
        details, _ = self.build([first, second])
        candidate, matched = details['features']
        self.assertEqual((candidate['status'], candidate['change']), ('candidate', 'shared'))
        self.assertEqual((matched['status'], matched['change']), ('matched', 'new'))
        self.assertEqual(candidate['target_rows'], [0])
        self.assertEqual(matched['target_rows'], [1])
        self.assertEqual(matched['reference_count'], 0)

    def test_different_evidence_alone_is_not_promoted_to_shared(self):
        first, second = record(), record('second', 'X', start=101)
        add_contact(first, 3, status='candidate')
        add_contact(second, 103, status='matched')
        details, _ = self.build([first, second])
        self.assertEqual(details['counts'], dict(shared=0, new=1, lost=1, unavailable=0))
        self.assertEqual({f['status'] for f in details['features']}, {'candidate', 'matched'})

    def test_parameter_mismatch_stays_na_and_keeps_original_observations(self):
        first, second = record(), record('second', 'X', start=101)
        add_contact(first, 3, status='matched')
        add_contact(second, 103, status='matched', distance=2.9)
        second['parameters']['hbond_distance'] = 4.
        second['source_validation'] = dict(status='changed', message='original snapshot')
        details, _ = self.build([first, second])
        self.assertIsNone(details['parameters'])
        self.assertEqual(details['systems'][1]['parameters']['hbond_distance'], 4.)
        self.assertEqual(details['systems'][1]['source_validation']['status'], 'changed')
        self.assertEqual(details['counts'], dict(shared=0, new=0, lost=0, unavailable=20))
        observed = next(f for f in details['features'] if f['type'] == 'hbond')
        self.assertEqual(observed['change'], 'unavailable')
        self.assertEqual((observed['reference_count'], observed['target_count']), (1, 1))
        self.assertEqual((observed['reference_rows'], observed['target_rows']), ([0], [0]))
        self.assertIn('参数', observed['reason'])
        blank = next(f for f in details['features'] if f['matrix_row'] == 0)
        self.assertEqual((blank['reference_count'], blank['target_count']), (0, None))
        self.assertIsNone(blank['type'])

    def test_mutation_without_contacts_has_a_visible_na_placeholder(self):
        sequence = SEQUENCE.copy()
        sequence[2] = 'GLU'
        first, second = record(), record('mutant', 'X', sequence, start=101)
        details, _ = self.build([first, second])
        feature, = details['features']
        self.assertEqual(feature['matrix_row'], 2)
        self.assertEqual(feature['change'], 'unavailable')
        self.assertEqual(feature['reference_residue'], ['first', '', 'A', '3', 'ASP'])
        self.assertEqual(feature['target_residue'], ['mutant', '', 'X', '103', 'GLU'])
        self.assertEqual(feature['target_mapping_status'], 'mutation')
        self.assertEqual((feature['type'], feature['status']), (None, None))
        self.assertEqual((feature['reference_count'], feature['target_count']), (0, None))

    def test_missing_residue_never_becomes_a_lost_contact(self):
        first = record()
        second = record('deleted', 'X', SEQUENCE[:4] + SEQUENCE[5:], start=101)
        add_contact(first, 5, 'hydrophobic', 'matched', distance=3.6)
        details, _ = self.build([first, second])
        feature, = details['features']
        self.assertEqual(feature['change'], 'unavailable')
        self.assertIsNone(feature['target_residue'])
        self.assertIsNone(feature['target_count'])
        self.assertEqual(feature['reference_rows'], [0])
        self.assertEqual(feature['target_mapping_status'], 'missing_target')
        self.assertEqual(details['counts']['lost'], 0)

    def test_unknown_rules_remain_inspectable_without_claiming_a_change(self):
        first, second = record(), record('second', 'X', start=101)
        add_contact(second, 103)
        second['rules_version'] = 'unknown'
        details, _ = self.build([first, second])
        self.assertIsNone(details['rules_version'])
        feature = next(f for f in details['features'] if f['type'] == 'hbond')
        self.assertEqual(feature['target_rows'], [0])
        self.assertEqual(feature['change'], 'unavailable')
        self.assertIn('规则版本未知', feature['reason'])

    def test_selected_pair_can_use_a_third_systems_numbering(self):
        records = [record(), record('second', 'X', start=101), record('anchor', 'Y', start=201)]
        add_contact(records[0], 3, status='matched')
        add_contact(records[1], 103, status='matched')
        add_contact(records[1], 105, 'hydrophobic', 'matched', 3.6)
        details, _ = self.build(records, anchor=2)
        self.assertEqual(details['mapping']['matrix_reference_index'], 2)
        self.assertEqual(details['systems'][0]['record_index'], 0)
        self.assertEqual(details['systems'][1]['record_index'], 1)
        shared = next(f for f in details['features'] if f['change'] == 'shared')
        self.assertEqual(shared['matrix_residue'], ['anchor', '', 'Y', '203', 'ASP'])
        self.assertEqual(shared['reference_residue'][3], '3')
        self.assertEqual(shared['target_residue'][3], '103')
        self.assertEqual(legacy_features(details), legacy_features(build_cross_comparison(*records[:2])))

    def test_pair_does_not_override_unavailable_matrix_columns(self):
        records = [record(), record('second', 'X', start=101), record('anchor', 'Y', start=201)]
        for rec, number in zip(records[:2], (3, 103)):
            rec['parameters']['hbond_distance'] = 4.
            add_contact(rec, number, status='matched')
        details, _ = self.build(records, anchor=2)
        self.assertEqual(details['parameters']['hbond_distance'], 4.)
        self.assertEqual(details['counts']['shared'], 0)
        self.assertEqual(details['counts']['unavailable'], 20)
        observed = next(f for f in details['features'] if f['type'] == 'hbond')
        self.assertEqual(observed['change'], 'unavailable')
        self.assertEqual((observed['reference_count'], observed['target_count']), (1, 1))

    def test_reversing_selected_columns_reverses_one_sided_labels_and_sources(self):
        first, second = record(), record('second', 'X', start=101)
        add_contact(first, 3, status='matched')
        add_contact(second, 105, 'hydrophobic', 'matched', 3.8)
        forward, matrix = self.build([first, second])
        reverse = build_pair_details(matrix, 1, 0)
        for old in forward['features']:
            opposite = next(f for f in reverse['features'] if f['matrix_row'] == old['matrix_row'])
            self.assertEqual(opposite['change'], {'lost': 'new', 'new': 'lost'}[old['change']])
            self.assertEqual(opposite['reference_rows'], old['target_rows'])
            self.assertEqual(opposite['target_rows'], old['reference_rows'])
            self.assertEqual(opposite['reference_residue'], old['target_residue'])
        self.assertEqual(reverse['systems'][0]['record_index'], 1)

    def test_target_only_contact_keeps_unmapped_identity_original_index_and_na(self):
        first = record()
        second = record('inserted', 'X', SEQUENCE[:5] + ['ALA'] + SEQUENCE[5:], start=101)
        add_contact(second, 106, status='matched')
        details, _ = self.build([first, second])
        feature, = details['features']
        self.assertIsNone(feature['matrix_row'])
        self.assertEqual(feature['target_unmapped'], 0)
        self.assertIsNone(feature['reference_unmapped'])
        self.assertIsNone(feature['reference_residue'])
        self.assertEqual(feature['target_residue'], ['inserted', '', 'X', '106', 'ALA'])
        self.assertEqual(feature['target_rows'], [0])
        self.assertEqual((feature['reference_count'], feature['target_count']), (None, 1))
        self.assertEqual(feature['change'], 'unavailable')

    def test_matching_unmapped_labels_are_never_invented_as_a_shared_pair(self):
        sequence = SEQUENCE[:5] + ['ALA'] + SEQUENCE[5:]
        records = [record('one', 'X', sequence, 101), record('two', 'X', sequence, 101),
                   record('anchor', 'A')]
        add_contact(records[0], 106, status='matched')
        add_contact(records[1], 106, status='matched')
        details, _ = self.build(records, anchor=2)
        self.assertEqual(len(details['features']), 2)
        a, b = details['features']
        self.assertEqual((a['change'], b['change']), ('unavailable', 'unavailable'))
        self.assertEqual(a['reference_residue'][3:], b['target_residue'][3:])
        self.assertIsNone(a['target_residue'])
        self.assertIsNone(b['reference_residue'])
        self.assertEqual(a['reference_unmapped'], 0)
        self.assertEqual(b['target_unmapped'], 0)
        self.assertEqual(details['counts']['shared'], 0)

    def test_csv_columns_original_indices_and_full_json_remain_compatible(self):
        first = record()
        second = record('inserted', 'X', SEQUENCE[:5] + ['ALA'] + SEQUENCE[5:], start=101)
        add_contact(second, 106, status='matched')
        second['parameters']['hbond_distance'] = 4.
        details, _ = self.build([first, second])
        with TemporaryDirectory() as temp:
            path = Path(temp) / 'details.json'
            export_pair_details(details, path)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8')), details)
            path = Path(temp) / 'details.csv'
            export_pair_details(details, path)
            with path.open(encoding='utf-8-sig', newline='') as source:
                rows = list(csv.DictReader(source))
            self.assertEqual(len(rows), 21)
            unmapped = next(row for row in rows if row['target_residue'] == 'ALA 106')
            self.assertEqual(unmapped['target_rows_1based'], '1')
            self.assertEqual(unmapped['reference_rows_1based'], '')
            self.assertEqual(unmapped['reference_count'], '')
            self.assertEqual(unmapped['target_count'], '1')
            self.assertEqual(unmapped['change'], 'unavailable')
            self.assertIn('参数', unmapped['reason'])
            self.assertIn('reference_distance_A', unmapped)
            self.assertIn('target_distance_A', unmapped)

    def test_projection_metadata_and_identities_are_detached_snapshots(self):
        first, second = record(), record('second', 'X', start=101)
        first['source_validation'] = dict(status='unchanged', detail=['original'])
        add_contact(first, 3)
        details, _ = self.build([first, second])
        details['systems'][0]['source_validation']['detail'].append('changed')
        details['systems'][0]['parameters']['occupancy_policy'] = 'strict'
        details['features'][0]['reference_residue'][3] = '999'
        details['features'][0]['reference_rows'].append(99)
        details['mapping']['target_mapping']['pairs'][0]['status'] = 'mutation'

    def test_bad_or_duplicate_system_selection_is_actionable(self):
        matrix = build_fingerprint([record(), record('second', 'X')])
        for first, second in ((0, 0), (-1, 1), (0, 2), (True, 1), (0, '1')):
            with self.subTest(first=first, second=second):
                with self.assertRaisesRegex(ComparisonError, '两个不同'):
                    build_pair_details(matrix, first, second)
        for invalid in (None, {}, dict(columns=[]), dict(columns=[{}])):
            with self.assertRaises(ComparisonError):
                build_pair_details(invalid)


if __name__ == '__main__':
    unittest.main()
