"""Independent complexes need explicit, auditable receptor correspondence."""
from copy import deepcopy
import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from interaction_inspector.comparison import ComparisonError, build_comparison
from interaction_inspector.residue_mapping import align_sequences, receptor_chains, plan_mapping, rigid_fit, _transform
from interaction_inspector.cross_comparison import build_cross_comparison, export_cross_comparison

SEQUENCE='ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split()


def record(obj='first',chain='A',sequence=None,start=1,transform=None):
    atoms=[];ids=[]
    for i,resn in enumerate(sequence or SEQUENCE):
        for name,elem,offset in (('CA','C',0.),('CB','C',.7)):
            p=[i*1.4,math.sin(i*.7)*3+offset,math.cos(i*.3)*2]
            if transform:p=transform(p)
            atom=dict(id=obj+':'+str(len(atoms)),object=obj,segi='',chain=chain,resn=resn,
                      resi=str(start+i),name=name,elem=elem,coord=p,is_protein=True,occupancy=1.,formal_charge=0)
            atoms.append(atom);ids.append(atom['id'])
    lig=dict(id=obj+':lig',object=obj,segi='',chain='L',resn='LIG',resi='1',name='O1',elem='O',
             coord=[0.,0.,3.],is_protein=False,occupancy=1.,formal_charge=0)
    atoms.append(lig)
    return dict(name=obj,state=1,parameters={'occupancy_policy':'auto'},rules_version='1.1.0',
                chemical_structure=dict(atoms=atoms,bonds=[],ids_a=ids,ids_b=[lig['id']]),
                interactions=[])


def add_contact(rec,resi,kind='hbond',status='candidate',distance=3.):
    atom=next(a for a in rec['chemical_structure']['atoms'] if a['resi']==str(resi) and a['name']=='CA')
    lig=rec['chemical_structure']['ids_b'][0]
    rec['interactions'].append(dict(type=kind,status=status,a_ids=[atom['id']],b_ids=[lig],distance=distance,
        a_residue=atom['resn']+' '+atom['resi'],b_residue='LIG 1',atom_pairs=[[atom['id'],lig,distance]]))


class ResidueMappingTests(unittest.TestCase):
    def test_rigid_fit_recovers_rotation_translation_without_changing_coordinates(self):
        reference=[[0.,0.,0.],[1.,0.,0.],[0.,2.,0.],[0.,0.,3.],[1.,2.,3.]]
        target=[[-p[1]+10,p[0]-5,p[2]+8] for p in reference]
        source=deepcopy((reference,target))
        fit=rigid_fit(reference,target)
        self.assertTrue(fit['available']);self.assertLess(fit['rmsd'],1e-8)
        for a,b in zip(reference,target):self.assertLess(math.dist(a,_transform(b,fit['rotation'],fit['translation'])),1e-8)
        r=fit['rotation']
        det=(r[0][0]*(r[1][1]*r[2][2]-r[1][2]*r[2][1])-r[0][1]*(r[1][0]*r[2][2]-r[1][2]*r[2][0])+r[0][2]*(r[1][0]*r[2][1]-r[1][1]*r[2][0]))
        self.assertAlmostEqual(det,1.,places=8)
        self.assertEqual((reference,target),source)

    def test_degenerate_fit_does_not_invent_unique_rotation(self):
        fit=rigid_fit([[0,0,0],[1,0,0],[2,0,0]],[[0,0,0],[0,1,0],[0,2,0]])
        self.assertFalse(fit['available']);self.assertNotIn('rotation',fit)
        with self.assertRaises(ComparisonError):rigid_fit([[float('nan'),0,0]],[[0,0,0]])

    def test_indel_and_numbering_and_insertion_code_keep_exact_source_identity(self):
        reference=record();target=record('second','X',SEQUENCE[:5]+['ALA']+SEQUENCE[5:],start=101)
        # Structural residue numbering is not treated as sequence position.
        for atom in target['chemical_structure']['atoms']:
            if atom['resi']=='105':atom['resi']='104A'
        mapping=plan_mapping(reference,target)
        self.assertEqual(mapping['usable_pairs'],len(SEQUENCE))
        asp=next(p for p in mapping['pairs'] if p['reference_residue'][4]=='ASP')
        self.assertEqual(asp['reference_residue'],['first','','A','3','ASP'])
        self.assertEqual(asp['target_residue'],['second','','X','103','ASP'])
        self.assertEqual(len(mapping['missing']),1)
        self.assertEqual(mapping['missing'][0]['status'],'missing_reference')

    def test_repeated_optimal_residue_alignment_is_not_silently_chosen(self):
        aligned=align_sequences('ACDEFGHIK','ACDDEFGHIK')
        self.assertTrue(aligned['ambiguous_target'])
        first=record(sequence=SEQUENCE)
        second=record('second','B',sequence=SEQUENCE[:3]+['ASP']+SEQUENCE[3:])
        mapping=plan_mapping(first,second)
        self.assertTrue(any(p['status']=='ambiguous' for p in mapping['pairs']))
        self.assertLess(mapping['usable_pairs'],len(SEQUENCE))

    def test_equivalent_chains_require_explicit_one_to_one_review(self):
        first=record();second=record('second','X')
        extra=record('second','Y')
        for atom in extra['chemical_structure']['atoms']:
            atom['id']='copy:'+atom['id']
        second['chemical_structure']['atoms']+=extra['chemical_structure']['atoms'][:-1]
        second['chemical_structure']['ids_a']+=[a['id'] for a in extra['chemical_structure']['atoms'][:-1]]
        auto=plan_mapping(first,second)
        self.assertEqual(auto['usable_pairs'],0)
        self.assertIn('等价',auto['chains'][0]['reason'])
        explicit=plan_mapping(first,second,{('first','','A'):('second','','Y')})
        self.assertEqual(explicit['usable_pairs'],len(SEQUENCE))
        duplicate=deepcopy(first)
        extra=record('first','B')
        for atom in extra['chemical_structure']['atoms']:atom['id']='other:'+atom['id']
        duplicate['chemical_structure']['atoms']+=extra['chemical_structure']['atoms'][:-1]
        duplicate['chemical_structure']['ids_a']+=[a['id'] for a in extra['chemical_structure']['atoms'][:-1]]
        with self.assertRaises(ComparisonError):plan_mapping(duplicate,second,{('first','','A'):('second','','Y'),('first','','B'):('second','','Y')})

    def test_eligible_conformer_policy_matches_input_analysis(self):
        first=record();second=record('second','B')
        atom=second['chemical_structure']['atoms'][0]
        alternate=dict(atom,id='alternate',alt='B',occupancy=.2,coord=[999,999,999])
        atom['alt']='A';atom['occupancy']=.8
        second['chemical_structure']['atoms'].append(alternate)
        second['chemical_structure']['ids_a'].append('alternate')
        mapping=plan_mapping(first,second)
        self.assertEqual(mapping['usable_pairs'],len(SEQUENCE))
        self.assertLess(mapping['fit']['rmsd'],1e-8)


class CrossComparisonTests(unittest.TestCase):
    def test_independent_objects_can_share_gain_lose_contacts_after_mapping(self):
        first=record();second=record('second','X',start=101,transform=lambda p:[-p[1]+10,p[0]-5,p[2]+8])
        add_contact(first,3);add_contact(first,5,'hydrophobic','matched')
        add_contact(second,103,distance=2.8);add_contact(second,108,'salt_bridge','matched',4.2)
        original=deepcopy((first,second))
        # Existing strict batch mode still rejects these different receptors.
        a,b=deepcopy(first),deepcopy(second);a['status']=b['status']='complete'
        self.assertFalse(build_comparison([a,b])['entries'][1]['comparable'])
        comparison=build_cross_comparison(first,second)
        self.assertEqual(comparison['counts'],dict(shared=1,new=1,lost=1,unavailable=0))
        self.assertLess(comparison['mapping']['fit']['rmsd'],1e-8)
        shared=next(f for f in comparison['features'] if f['change']=='shared')
        self.assertEqual(shared['reference_rows'],[0]);self.assertEqual(shared['target_rows'],[0])
        self.assertEqual(shared['target_residue'],['second','','X','103','ASP'])
        self.assertEqual((first,second),original)

    def test_mutation_missing_and_partial_atoms_are_na_not_contact_loss(self):
        first=record();sequence=SEQUENCE.copy();sequence[2]='GLU'
        second=record('second','X',sequence,start=101)
        add_contact(first,3)
        comparison=build_cross_comparison(first,second)
        self.assertEqual(comparison['counts']['lost'],0)
        self.assertEqual(comparison['counts']['unavailable'],1)
        self.assertIn('残基类型',comparison['features'][0]['reason'])
        second=record('second','X',start=101)
        second['chemical_structure']['ids_a'].remove('second:5')
        comparison=build_cross_comparison(first,second)
        self.assertEqual(comparison['counts']['unavailable'],1)
        self.assertIn('原子',comparison['features'][0]['reason'])
        second=record('second','X',SEQUENCE[:2]+SEQUENCE[3:],start=101)
        comparison=build_cross_comparison(first,second)
        self.assertEqual(comparison['counts']['lost'],0)
        self.assertEqual(comparison['counts']['unavailable'],1)

    def test_different_parameters_or_failed_records_refused(self):
        first=record();second=record('second','X')
        second['parameters']['hbond_distance']=3.8
        with self.assertRaisesRegex(ComparisonError,'参数'):build_cross_comparison(first,second)
        second=record('second','X');second['status']='cancelled'
        with self.assertRaises(ComparisonError):build_cross_comparison(first,second)
        second=record('second','X');second['rules_version']='changed'
        with self.assertRaisesRegex(ComparisonError,'规则版本'):build_cross_comparison(first,second)

    def test_candidate_and_matched_remain_distinct(self):
        first=record();second=record('second','X')
        add_contact(first,3,status='candidate');add_contact(second,3,status='matched')
        result=build_cross_comparison(first,second)
        self.assertEqual(result['counts']['shared'],0)
        self.assertEqual(result['counts']['lost'],1);self.assertEqual(result['counts']['new'],1)

    def test_unknown_rules_are_refused_even_when_both_snapshots_agree(self):
        for value in (None,'','   ','unknown',' Unknown '):
            for sides in ((0,),(1,),(0,1)):
                with self.subTest(value=value,sides=sides):
                    records=[record(),record('second','X')]
                    for side in sides:
                        if value is None:records[side].pop('rules_version')
                        else:records[side]['rules_version']=value
                    before=deepcopy(records)
                    with self.assertRaisesRegex(ComparisonError,'规则版本未知'):
                        build_cross_comparison(*records)
                    self.assertEqual(records,before)

    def test_different_ligands_and_unused_source_typing_do_not_block_standard_receptor(self):
        first,second=record(),record('second','X')
        for rec,typing in ((first,False),(second,True)):
            structure=rec['chemical_structure']
            ca=next(a for a in structure['atoms'] if a['resi']=='1' and a['name']=='CA')
            nitrogen=dict(ca,id=rec['name']+':N',name='N',elem='N',donor=typing,acceptor=typing)
            structure['atoms'].append(nitrogen)
            structure['ids_a'].append(nitrogen['id'])
            structure['bonds'].append([ca['id'],nitrogen['id'],1])
        # The second B has a different name, elemental composition, charge,
        # atom count and topology. No ligand atom alignment is required.
        structure=second['chemical_structure'];ligand=structure['atoms'][-2]
        self.assertEqual(ligand['id'],structure['ids_b'][0])
        ligand.update(resn='OTHER',name='N1',elem='N',formal_charge=1)
        carbon=dict(ligand,id='second:extra_ligand',name='C2',elem='C',formal_charge=0)
        structure['atoms'].append(carbon);structure['ids_b'].append(carbon['id'])
        structure['bonds'].append([ligand['id'],carbon['id'],1])
        add_contact(first,1);add_contact(second,1)
        before=deepcopy((first,second))
        comparison=build_cross_comparison(first,second)
        self.assertEqual(comparison['counts'],dict(shared=1,new=0,lost=0,unavailable=0))
        self.assertEqual(comparison['mapping']['usable_pairs'],20)
        self.assertEqual(comparison['mapping']['representation_differences'],1)
        self.assertNotIn('ligand_mapping',comparison)
        self.assertIn('配体 B 可以不同',comparison['notes'][1])
        self.assertEqual((first,second),before)

    def test_changed_receptor_chemistry_is_unavailable_not_a_lost_contact(self):
        first=record();second=record('second','X')
        add_contact(first,3)
        atom=next(a for a in second['chemical_structure']['atoms'] if a['resi']=='3' and a['name']=='CB')
        atom['formal_charge']=-1
        result=build_cross_comparison(first,second)
        self.assertEqual(result['counts']['lost'],0)
        self.assertEqual(result['counts']['unavailable'],1)
        self.assertIn('形式电荷',result['features'][0]['reason'])

    def test_unselected_residue_context_and_boundary_bonds_are_not_ignored(self):
        first=record();second=record('second','X')
        add_contact(first,3)
        for rec,elem in ((first,'C'),(second,'O')):
            source=rec['chemical_structure']
            selected=next(a for a in source['atoms'] if a['name']=='CB' and a['resi']=='3')
            context=dict(selected,id=selected['id']+':context',name='CG',elem=elem)
            source['atoms'].append(context)
            source['bonds'].append([selected['id'],context['id'],1])
        result=build_cross_comparison(first,second)
        self.assertEqual(result['counts']['lost'],0)
        self.assertEqual(result['counts']['unavailable'],1)
        self.assertIn('上下文',result['features'][0]['reason'])

    def test_export_preserves_numbering_na_and_source_objects(self):
        first=record();second=record('second','X',start=101)
        add_contact(first,3);add_contact(second,103)
        result=build_cross_comparison(first,second)
        with TemporaryDirectory() as temp:
            path=Path(temp)/'comparison.json';export_cross_comparison(result,path)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8')),result)
            path=Path(temp)/'comparison.csv';export_cross_comparison(result,path)
            with path.open(encoding='utf-8-sig',newline='') as handle:rows=list(csv.DictReader(handle))
            self.assertEqual(rows[0]['reference_residue'],'ASP 3')
            self.assertEqual(rows[0]['target_residue'],'ASP 103')
            self.assertEqual(rows[0]['target_object'],'second')
            self.assertEqual(rows[0]['reference_rows_1based'],'1')
            self.assertEqual(rows[0]['reference_label'],result['reference_label'])
            self.assertEqual(rows[0]['target_label'],result['target_label'])
            self.assertIn('LIG 1',result['reference_label'])


if __name__=='__main__':unittest.main()
