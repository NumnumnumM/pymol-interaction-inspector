"""Multi-ligand mapping, evidence and complete exports remain auditable."""
from copy import deepcopy
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from interaction_inspector.comparison import ComparisonError
from interaction_inspector.fingerprint import build_fingerprint, export_fingerprint, select_rows
from tests.test_cross_comparison import record, add_contact, SEQUENCE
from tests.test_cross_hydrogen_review2111 import lysine, atom


def site(matrix, number):
    return next(row for row in matrix['rows'] if row['reference_residue'][3] == str(number))


class FingerprintTests(unittest.TestCase):
    def test_three_independent_complexes_use_reference_identity_and_source_rows(self):
        records = [record(), record('second', 'X', start=101), record('third', 'Y', start=201)]
        add_contact(records[0], 3, status='candidate')
        add_contact(records[0], 3, status='matched', distance=2.8)
        add_contact(records[1], 103, status='matched', distance=2.9)
        add_contact(records[2], 203, status='matched', distance=3.1)
        add_contact(records[2], 205, 'hydrophobic', 'matched', 3.8)
        original = deepcopy(records)
        matrix = build_fingerprint(records)
        self.assertEqual(len(matrix['rows']), 20)
        row = site(matrix, 3)
        self.assertEqual(row['cells'][1]['target_residue'], ['second', '', 'X', '103', 'ASP'])
        self.assertEqual(row['cells'][0]['features'][0]['source_rows'], [0])
        self.assertEqual(row['cells'][0]['features'][1]['source_rows'], [1])
        self.assertEqual(row['shared_features'], [['hbond', 'matched']])
        self.assertTrue(row['different'])
        self.assertEqual(site(matrix, 5)['cells'][2]['features'][0]['source_rows'], [1])
        self.assertEqual(records, original)

    def test_mutation_and_missing_blank_sites_are_na_even_with_zero_contacts(self):
        first = record()
        sequence = SEQUENCE.copy()
        sequence[2] = 'GLU'
        mutated = record('mutated', 'X', sequence, start=101)
        missing = record('missing', 'Y', SEQUENCE[:4] + SEQUENCE[5:], start=201)
        matrix = build_fingerprint([first, mutated, missing])
        self.assertEqual(site(matrix, 3)['cells'][1]['mapping_status'], 'mutation')
        self.assertEqual(site(matrix, 3)['cells'][1]['state'], 'unavailable')
        self.assertFalse(site(matrix, 3)['shared_features'])
        self.assertFalse(site(matrix, 3)['different'])
        self.assertEqual(site(matrix, 5)['cells'][2]['mapping_status'], 'missing_target')
        self.assertIn(matrix['rows'].index(site(matrix, 3)), select_rows(matrix, 'unavailable'))

    def test_one_parameter_mismatch_does_not_block_other_columns(self):
        records = [record(), record('good', 'X'), record('bad', 'Y')]
        for rec in records:
            add_contact(rec, 3)
        records[2]['parameters']['hbond_distance'] = 4.
        matrix = build_fingerprint(records)
        self.assertEqual(site(matrix, 3)['cells'][1]['state'], 'comparable')
        self.assertTrue(all(row['cells'][2]['state'] == 'unavailable' for row in matrix['rows']))
        self.assertIn('参数', matrix['columns'][2]['reason'])
        self.assertFalse(site(matrix, 3)['shared_features'])
        self.assertEqual(site(matrix, 3)['cells'][2]['features'], [])
        self.assertEqual(site(matrix, 3)['cells'][2]['observed_features'][0]['source_rows'], [0])

    def test_unknown_reference_rules_fail_and_unknown_target_rules_stay_na(self):
        first, second = record(), record('second', 'X')
        first['rules_version'] = 'unknown'
        with self.assertRaisesRegex(ComparisonError, '参考体系'):
            build_fingerprint([first, second])
        first['rules_version'], second['rules_version'] = '1.1.0', 'unknown'
        matrix = build_fingerprint([first, second])
        self.assertTrue(all(row['cells'][1]['state'] == 'unavailable' for row in matrix['rows']))
        self.assertIn('规则版本未知', matrix['columns'][1]['reason'])

    def test_engine_hydrogen_tolerance_preserves_matched_candidate_and_real_chemistry(self):
        first = lysine('first')
        renamed = lysine('renamed', hydrogen_name='HNZ', carbon_hydrogen=False)
        absent = lysine('absent', explicit=False, carbon_hydrogen=False)
        charged = deepcopy(renamed)
        charged['name'] = 'charged'
        atom(charged, 'NZ')['formal_charge'] = 1
        matrix = build_fingerprint([first, renamed, absent, charged])
        row = site(matrix, 2)
        self.assertEqual(row['cells'][1]['features'][0]['status'], 'matched')
        self.assertEqual(row['cells'][2]['features'][0]['status'], 'candidate')
        self.assertEqual(row['cells'][3]['state'], 'unavailable')
        self.assertEqual(row['cells'][3]['mapping_status'], 'chemistry')
        self.assertTrue(row['different'])

    def test_equivalent_chains_require_explicit_mapping_not_automatic_guess(self):
        first, second = record(), record('second', 'X')
        extra = record('second', 'Y')
        for a in extra['chemical_structure']['atoms']:
            a['id'] = 'extra:' + a['id']
        second['chemical_structure']['atoms'] += extra['chemical_structure']['atoms'][:-1]
        second['chemical_structure']['ids_a'] += [a['id'] for a in extra['chemical_structure']['atoms'][:-1]]
        auto = build_fingerprint([first, second])
        self.assertTrue(all(row['cells'][1]['state'] == 'unavailable' for row in auto['rows']))
        explicit = build_fingerprint([first, second], chain_maps={1: {('first', '', 'A'): ('second', '', 'Y')}})
        self.assertTrue(all(row['cells'][1]['state'] == 'comparable' for row in explicit['rows']))
        self.assertEqual(site(explicit, 3)['cells'][1]['target_residue'][2], 'Y')

    def test_reference_selection_and_source_indices_survive_reordering(self):
        first, second, third = record(), record('second', 'X', start=101), record('third', 'Y', start=201)
        add_contact(second, 103)
        add_contact(third, 203)
        matrix = build_fingerprint([first, second, third], reference_index=1)
        row = site(matrix, 103)
        self.assertEqual(row['reference_residue'][0], 'second')
        self.assertEqual(row['cells'][2]['target_residue'][3], '203')
        self.assertTrue(matrix['columns'][1]['is_reference'])
        self.assertEqual(matrix['columns'][2]['record_index'], 2)

    def test_feature_filter_ignores_counts_but_not_candidate_evidence(self):
        first, second = record(), record('second', 'X')
        add_contact(first, 3); add_contact(first, 3)
        add_contact(second, 3)
        add_contact(second, 5, 'hydrophobic', 'matched', 3.8)
        matrix = build_fingerprint([first, second])
        self.assertFalse(site(matrix, 3)['different'])
        self.assertEqual(select_rows(matrix, 'shared', 'ASP3'), [2])
        self.assertEqual(select_rows(matrix, 'different'), [4])
        self.assertEqual(len(select_rows(matrix, 'all')), 20)

    def test_complete_exports_keep_target_only_and_na_observed_contacts(self):
        first = record()
        target = record('target', 'X', SEQUENCE[:5] + ['ALA'] + SEQUENCE[5:], start=101)
        add_contact(target, 106)
        target['parameters']['hbond_distance'] = 4.
        matrix = build_fingerprint([first, target])
        self.assertEqual(matrix['columns'][1]['unmapped_contacts'][0]['target_residue'][3], '106')
        with TemporaryDirectory() as temp:
            path = Path(temp) / 'matrix.json'
            export_fingerprint(matrix, path)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8')), matrix)
            path = Path(temp) / 'matrix.csv'
            export_fingerprint(matrix, path)
            with path.open(encoding='utf-8-sig', newline='') as source:
                rows = list(csv.DictReader(source))
            unmapped = next(row for row in rows if row['mapping_status'] == 'unmapped_reference')
            self.assertEqual(unmapped['target_residue'], 'ALA 106')
            self.assertEqual(unmapped['source_rows_1based'], '1')
            self.assertEqual(unmapped['state'], 'unavailable')
            self.assertIn('参数', unmapped['reason'])
            self.assertEqual(json.loads(unmapped['parameters_json'])['hbond_distance'], 4.)

    def test_incomplete_target_structure_is_na_and_not_a_zero_contact_ligand(self):
        first, second, third = record(), record('second', 'X'), record('third', 'Y')
        del second['chemical_structure']
        matrix = build_fingerprint([first, second, third])
        self.assertTrue(all(row['cells'][1]['state'] == 'unavailable' for row in matrix['rows']))
        self.assertTrue(all(row['cells'][2]['state'] == 'comparable' for row in matrix['rows']))
        with self.assertRaises(ComparisonError):
            build_fingerprint([first])


if __name__ == '__main__':
    unittest.main()
