"""Geometric area and multi-state frequencies preserve scientific provenance."""
from copy import deepcopy
import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from interaction_inspector.engine import analyze, AnalysisCancelled
from interaction_inspector.interface_area import compute_interface_area, export_interface_area, RADII
from interaction_inspector.ensemble import aggregate_ensemble, export_ensemble, topology_signature
from tests.fixtures import atom, hydrophobic_fixture


def structure(distance=3.8, element='C'):
    atoms = [atom(1,'C','C',(0,0,0)),atom(2,'X',element,(distance,0,0),chain='B',resi='2')]
    return dict(atoms=atoms,bonds=[],ids_a=[atoms[0]['id']],ids_b=[atoms[1]['id']],nonzero_scopes=[])


def frame(state=1, distance=3.8):
    atoms,bonds,a,b = hydrophobic_fixture(distance)
    result = analyze(atoms,bonds,a,b)
    result.update(state=state,status='complete',chemical_structure=dict(atoms=atoms,bonds=bonds,ids_a=sorted(a),ids_b=sorted(b)))
    return result


class InterfaceAreaTests(unittest.TestCase):
    def test_far_components_have_zero_burial_and_analytic_isolated_area(self):
        source = structure(30)
        original = deepcopy(source)
        result = compute_interface_area(source,samples=120)
        area = 4*math.pi*(RADII['C']+1.4)**2
        self.assertAlmostEqual(result['totals']['A']['isolated_sasa'],area)
        self.assertAlmostEqual(result['totals']['B']['complex_sasa'],area)
        self.assertEqual(result['total_buried_sasa'],0)
        self.assertEqual(source,original)

    def test_equal_spheres_match_analytic_caps_and_mean_definition(self):
        result = compute_interface_area(structure(3.8),samples=960)
        radius = 1.7+1.4
        cap = 2*math.pi*radius*(radius-3.8/2)
        self.assertAlmostEqual(result['totals']['A']['buried_sasa'],cap,delta=1.5)
        self.assertAlmostEqual(result['totals']['B']['buried_sasa'],cap,delta=1.5)
        self.assertAlmostEqual(result['total_buried_sasa'],2*result['mean_interface_area'])
        self.assertEqual(result,compute_interface_area(structure(3.8),samples=960))
        self.assertTrue(all(0<=a['buried_sasa']<=a['isolated_sasa'] for a in result['atoms']))

    def test_nested_spheres_occlude_inner_atom_without_negative_burial(self):
        result = compute_interface_area(structure(0,element='O'),samples=240)
        self.assertEqual(result['totals']['B']['complex_sasa'],0)
        self.assertEqual(result['totals']['A']['buried_sasa'],0)
        self.assertAlmostEqual(result['totals']['B']['buried_sasa'],4*math.pi*(1.52+1.4)**2)

    def test_filters_follow_original_occupancy_and_element_policy(self):
        source = structure(3.8)
        source['atoms'].append(atom(3,'H','H',(1,0,0)))
        source['ids_a'].append(source['atoms'][-1]['id'])
        source['atoms'].append(atom(4,'O','O',(1,0,0),occupancy=0))
        source['ids_a'].append(source['atoms'][-1]['id'])
        result = compute_interface_area(source,{'occupancy_policy':'strict'},samples=120)
        self.assertEqual(result['atom_counts'],{'A':1,'B':1})
        self.assertEqual(len(result['atoms']),2)

    def test_covalently_connected_regions_are_identified_as_geometric_partition(self):
        source=structure(2.)
        source['bonds']=[[source['ids_a'][0],source['ids_b'][0],1]]
        result=compute_interface_area(source,samples=120)
        self.assertEqual(result['cross_target_covalent_bonds'],1)
        self.assertIn('不代表两个独立分子',result['warnings'][-1])

    def test_cancellation_overlap_invalid_samples_and_ambiguous_coincident_atoms(self):
        with self.assertRaises(AnalysisCancelled):
            compute_interface_area(structure(),cancel=lambda:True)
        for samples in (0,31,4097,32.1):
            with self.assertRaises(ValueError):
                compute_interface_area(structure(),samples=samples)
        bad = structure()
        bad['ids_b']=bad['ids_a']
        with self.assertRaises(ValueError):
            compute_interface_area(bad)
        with self.assertRaises(ValueError):
            compute_interface_area(structure(0))

    def test_exports_retain_probe_area_definition_and_residue_units(self):
        result=compute_interface_area(structure(),samples=120)
        with TemporaryDirectory() as temp:
            path=Path(temp)/'area.json'
            export_interface_area(result,path)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8')),result)
            path=path.with_suffix('.csv')
            export_interface_area(result,path)
            with path.open(encoding='utf-8-sig',newline='') as handle:
                rows=list(csv.DictReader(handle))
            self.assertEqual(len(rows),2)
            self.assertEqual(rows[0]['samples'],'120')

    def test_failed_json_export_preserves_existing_file(self):
        result=compute_interface_area(structure(),samples=120)
        result['probe_radius']=float('nan')
        with TemporaryDirectory() as temp:
            path=Path(temp)/'area.json'
            path.write_text('previous export',encoding='utf-8')
            with self.assertRaises(ValueError):
                export_interface_area(result,path)
            self.assertEqual(path.read_text(encoding='utf-8'),'previous export')
            self.assertEqual(len(list(Path(temp).iterdir())),1)


class EnsembleTests(unittest.TestCase):
    def test_missing_states_are_na_not_zero_or_denominator(self):
        records=[frame(1),dict(state=2,status='error',error='missing'),frame(3,30)]
        original=deepcopy(records)
        result=aggregate_ensemble(records)
        row=next(row for row in result['rows'] if row['type']=='hydrophobic')
        self.assertEqual(result['valid_frames'],2)
        self.assertEqual(row['frequency'],.5)
        self.assertEqual(row['state_values'],[1,None,0])
        self.assertEqual(records,original)

    def test_changed_identity_or_chemistry_is_excluded_without_receptor_coordinate_rejection(self):
        one,two,three=frame(1),frame(2,3.6),frame(3)
        self.assertEqual(topology_signature(one['chemical_structure']),topology_signature(two['chemical_structure']))
        three['chemical_structure']['atoms'][0]['formal_charge']=1
        result=aggregate_ensemble([one,two,three])
        self.assertEqual(result['valid_frames'],2)
        self.assertEqual(result['frames'][2]['status'],'invalid')
        self.assertTrue(all(row['state_values'][2] is None for row in result['rows']))

    def test_first_bad_record_does_not_establish_reference(self):
        bad=frame(1)
        bad['interactions'][0]['distance']=float('nan')
        good=frame(2)
        good['chemical_structure']['atoms'][0]['formal_charge']=1
        result=aggregate_ensemble([bad,good])
        self.assertEqual(result['valid_frames'],1)
        self.assertEqual(result['frames'][1]['status'],'complete')

    def test_candidate_and_matched_and_multiple_atom_contacts_remain_distinct(self):
        one,two=frame(1),frame(2)
        base=deepcopy(one['interactions'][0])
        base['status']='candidate'
        one['interactions'].append(base)
        another=deepcopy(two['interactions'][0])
        another['distance']=3.5
        two['interactions'].append(another)
        result=aggregate_ensemble([one,two])
        matched=next(r for r in result['rows'] if r['status']=='matched')
        candidate=next(r for r in result['rows'] if r['status']=='candidate')
        self.assertEqual(matched['frequency'],1.)
        self.assertEqual(candidate['frequency'],.5)
        self.assertEqual(matched['minimum'],3.5)
        self.assertEqual(len(matched['occurrences']),2)

    def test_empty_valid_state_is_valid_and_invalid_parameter_frame_is_na(self):
        empty=frame(2,30)
        changed=frame(3)
        changed['parameters']['hbond_distance']=3.2
        result=aggregate_ensemble([frame(1),empty,changed])
        self.assertEqual(result['valid_frames'],2)
        self.assertEqual(result['frames'][2]['status'],'invalid')
        with self.assertRaises(ValueError):
            aggregate_ensemble([frame(1),frame(1)])

    def test_filtered_atom_availability_and_rule_version_change_are_na(self):
        first,second=frame(1),frame(2)
        for record in (first,second):
            record['parameters']['occupancy_policy']='strict'
            record['rules_version']='1.1.0'
        second['chemical_structure']['atoms'][0]['occupancy']=0.
        third=frame(3)
        third['parameters']['occupancy_policy']='strict'
        third['rules_version']='other'
        result=aggregate_ensemble([first,second,third])
        self.assertEqual(result['valid_frames'],1)
        self.assertEqual(result['rows'][0]['state_values'],[1,None,None])
        self.assertEqual(result['frames'][1]['status'],'invalid')
        self.assertIn('规则版本',result['frames'][2]['error'])

    def test_csv_and_json_keep_frame_errors_and_full_heatmap(self):
        result=aggregate_ensemble([frame(1),dict(state=2,status='error',error='missing')])
        with TemporaryDirectory() as temp:
            path=Path(temp)/'frequency.json'
            export_ensemble(result,path)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8')),result)
            path=path.with_suffix('.csv')
            export_ensemble(result,path)
            with path.open(encoding='utf-8-sig',newline='') as handle:
                rows=list(csv.DictReader(handle))
            self.assertEqual(rows[0]['state_2'],'NA')
            self.assertIn('missing',path.with_name('frequency_states.csv').read_text(encoding='utf-8-sig'))
