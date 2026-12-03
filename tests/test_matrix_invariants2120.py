"""Independent matrix checks across multiple differently numbered complexes."""
from copy import deepcopy
import unittest

from interaction_inspector.fingerprint import build_fingerprint
from tests.test_cross_comparison import record, add_contact


class MatrixInvariantsTests(unittest.TestCase):
    def test_four_complexes_preserve_each_source_row_and_evidence_without_mutation(self):
        records = [record('complex_'+str(i), chain=chr(65+i), start=1+i*100,
                          transform=lambda p, i=i: [-p[1]+i*10, p[0]-i*7, p[2]+i*3])
                   for i in range(4)]
        for i, value in enumerate(records):
            add_contact(value, 3+i*100, status='candidate', distance=3.2)
            add_contact(value, 3+i*100, status='matched', distance=2.8)
            add_contact(value, 3+i*100, status='matched', distance=3.1)
            add_contact(value, 5+i*100, kind='hydrophobic', status='matched', distance=3.5)
        original = deepcopy(records)
        matrix = build_fingerprint(records, reference_index=2)
        row = next(r for r in matrix['rows'] if r['reference_residue'][3:] == ['203', 'ASP'])
        self.assertEqual(row['shared_features'], [['hbond', 'candidate'], ['hbond', 'matched']])
        self.assertFalse(row['different'])
        for i, cell in enumerate(row['cells']):
            self.assertEqual(cell['target_residue'][0], 'complex_'+str(i))
            self.assertEqual(cell['target_residue'][3], str(3+i*100))
            evidence = {f['status']: f for f in cell['features']}
            self.assertEqual(evidence['candidate']['source_rows'], [0])
            self.assertEqual(evidence['matched']['source_rows'], [1, 2])
            self.assertEqual(evidence['matched']['nearest_distance'], 2.8)
            self.assertEqual(matrix['columns'][i]['interactions'], original[i]['interactions'])
        self.assertEqual(records, original)

    def test_incompatible_column_never_becomes_absence_or_all_system_shared(self):
        reference = record('reference')
        alternate = record('alternate', 'X', start=101)
        incompatible = record('other_rules', 'Y', start=201)
        for source, number in ((reference, 3), (alternate, 103), (incompatible, 203)):
            add_contact(source, number, status='matched')
        incompatible['parameters']['hbond_distance'] = 4.0
        matrix = build_fingerprint([reference, alternate, incompatible])
        contacted = next(row for row in matrix['rows'] if row['reference_residue'][3] == '3')
        blank = next(row for row in matrix['rows'] if row['reference_residue'][3] == '4')
        self.assertEqual(contacted['shared_features'], [])
        for row in (contacted, blank):
            self.assertEqual(row['cells'][2]['state'], 'unavailable')
            self.assertTrue(row['cells'][2]['reason'])
            self.assertTrue(row['has_unavailable'])
        self.assertEqual(blank['cells'][1]['state'], 'comparable')
        self.assertEqual(blank['cells'][1]['features'], [])
        self.assertEqual(len(matrix['columns'][2]['interactions']), 1)


if __name__ == '__main__':
    unittest.main()
