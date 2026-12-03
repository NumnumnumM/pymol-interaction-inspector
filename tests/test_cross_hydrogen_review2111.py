"""Independent engine-derived checks of hydrogen representation tolerance."""
from copy import deepcopy
import unittest

from interaction_inspector.engine import analyze
from interaction_inspector.residue_mapping import plan_mapping
from interaction_inspector.cross_comparison import build_cross_comparison


def base_record(obj,resn='LYS',ligand_element='O'):
    record=dict(name=obj,state=1,rules_version='1.1.0',chemical_structure=dict(
        atoms=[],bonds=[],ids_a=[],ids_b=[]))
    for number,name,coord in ((1,'ALA',[50,0,0]),(2,resn,[60,10,0]),(3,'VAL',[65,0,10])):
        ca=add_atom(record,'CA','C',coord,resi=number,resn=name)
        cb=add_atom(record,'CB','C',[coord[0]+1,coord[1],coord[2]],resi=number,resn=name)
        bond(record,ca,cb)
    first=add_atom(record,'L1',ligand_element,[3,0,0],resn='LIG',resi=1,side='B')
    second=add_atom(record,'L2','C',[4,0,0],resn='LIG',resi=1,side='B')
    bond(record,first,second)
    return record


def add_atom(record,name,element,coord,*,resi=2,resn=None,side='A',selected=True,charge=0):
    structure=record['chemical_structure']
    if resn is None:
        resn=next(a['resn'] for a in structure['atoms'] if a['chain']=='A' and a['resi']=='2')
    aid=record['name']+':'+side+':'+str(resi)+':'+name
    structure['atoms'].append(dict(id=aid,object=record['name'],segi='',chain=side,
        resn=resn,resi=str(resi),name=name,elem=element,coord=list(coord),is_protein=side=='A',
        occupancy=1.,formal_charge=charge))
    if selected:structure['ids_a' if side=='A' else 'ids_b'].append(aid)
    return aid


def bond(record,first,second,order=1):
    record['chemical_structure']['bonds'].append([first,second,order])


def atom(record,name,resi='2'):
    return next(a for a in record['chemical_structure']['atoms'] if a['chain']=='A' and a['resi']==resi and a['name']==name)


def compute(record):
    structure=record['chemical_structure']
    output=analyze(structure['atoms'],structure['bonds'],set(structure['ids_a']),set(structure['ids_b']))
    record.update(parameters=output['parameters'],interactions=output['interactions'])
    return record


def lysine(obj,explicit=True,carbon_hydrogen=True,hydrogen_name='HZ1'):
    record=base_record(obj)
    nz=add_atom(record,'NZ','N',[0,0,0]);ce=add_atom(record,'CE','C',[-1,0,0])
    bond(record,nz,ce)
    if explicit:bond(record,nz,add_atom(record,hydrogen_name,'H',[1,0,0]))
    if carbon_hydrogen:
        bond(record,atom(record,'CB','1')['id'],add_atom(record,'HB1','H',[51,1,0],resi=1,resn='ALA'))
    return compute(record)


class HydrogenScientificReviewTests(unittest.TestCase):
    def compare_unchanged(self,first,second):
        frozen=deepcopy((first,second))
        result=build_cross_comparison(first,second)
        self.assertEqual((first,second),frozen)
        return result

    def assert_chemical_na(self,first,second):
        mapping=plan_mapping(first,second)
        site=next(pair for pair in mapping['pairs'] if pair['reference_residue'][3]=='2')
        self.assertEqual(site['status'],'chemistry',site)
        compared=self.compare_unchanged(first,second)
        features=[f for f in compared['features'] if f['reference_residue'] and f['reference_residue'][3]=='2']
        self.assertTrue(features,'Fixture must produce an actual source contact')
        self.assertTrue(all(f['change']=='unavailable' for f in features),features)
        self.assertEqual(compared['counts']['lost'],0)
        self.assertEqual(compared['counts']['new'],0)

    def test_renamed_polar_h_and_missing_carbon_h_preserve_real_matched_contact(self):
        first=lysine('first',hydrogen_name='HZ1')
        second=lysine('second',carbon_hydrogen=False,hydrogen_name='HNZ')
        self.assertEqual([r['status'] for r in first['interactions'] if r['type']=='hbond'],['matched'])
        self.assertEqual([r['status'] for r in second['interactions'] if r['type']=='hbond'],['matched'])
        compared=self.compare_unchanged(first,second)
        self.assertEqual(compared['mapping']['usable_pairs'],3)
        self.assertGreater(compared['mapping']['representation_differences'],0)
        self.assertEqual(compared['counts'],dict(shared=1,new=0,lost=0,unavailable=0))

    def test_missing_all_hydrogens_retains_candidate_evidence_without_promotion(self):
        first=lysine('first')
        second=lysine('second',explicit=False,carbon_hydrogen=False)
        self.assertEqual([r['status'] for r in second['interactions'] if r['type']=='hbond'],['candidate'])
        compared=self.compare_unchanged(first,second)
        self.assertEqual(compared['mapping']['usable_pairs'],3)
        self.assertEqual(compared['counts'],dict(shared=0,new=1,lost=1,unavailable=0))
        target_features=[f for f in compared['features'] if f['target_rows']]
        self.assertEqual([f['status'] for f in target_features],['candidate'])
        for feature in target_features:
            self.assertTrue(all(second['interactions'][i]['status']=='candidate' for i in feature['target_rows']))

    def test_acid_hydroxyl_change_is_real_chemistry_and_not_contact_loss(self):
        records=[]
        for obj,protonated in (('first',True),('second',False)):
            record=base_record(obj,'ASP')
            oxygen=add_atom(record,'OD1','O',[0,0,0]);carbon=add_atom(record,'CG','C',[-1,0,0])
            other=add_atom(record,'OD2','O',[-1,-1,0])
            bond(record,oxygen,carbon);bond(record,carbon,other,2)
            if protonated:bond(record,oxygen,add_atom(record,'HD1','H',[1,0,0]))
            records.append(compute(record))
        self.assertTrue(records[0]['interactions'])
        self.assertFalse(records[1]['interactions'])
        self.assert_chemical_na(*records)

    def test_histidine_charge_and_tautomer_changes_remain_na(self):
        for change in ('charge','tautomer'):
            with self.subTest(change=change):
                records=[]
                for obj,target in (('first',False),('second',True)):
                    record=base_record(obj,'HIS')
                    nd=add_atom(record,'ND1','N',[0,0,0])
                    ne=add_atom(record,'NE2','N',[-2,0,0],charge=1 if target and change=='charge' else 0)
                    c=add_atom(record,'CE1','C',[-1,1,0]);bond(record,nd,c);bond(record,ne,c)
                    if target and change=='tautomer':bond(record,ne,add_atom(record,'HE2','H',[-3,0,0]))
                    else:bond(record,nd,add_atom(record,'HD1','H',[1,0,0]))
                    records.append(compute(record))
                self.assert_chemical_na(*records)

    def test_disulfide_boundary_is_not_relaxed_even_when_contact_role_is_unchanged(self):
        records=[]
        for obj,connected in (('first',False),('second',True)):
            record=base_record(obj,'CYS',ligand_element='C')
            atom(record,'CA')['coord']=[0,0,0]
            atom(record,'CB')['coord']=[-1,0,0]
            sulfur=add_atom(record,'SG','S',[-2,0,0]);bond(record,atom(record,'CB')['id'],sulfur)
            outside=add_atom(record,'SG','S',[-4,0,0],resi=9,resn='CYS',selected=False)
            if connected:bond(record,sulfur,outside)
            records.append(compute(record))
        self.assertTrue(all(any(r['type']=='hydrophobic' for r in record['interactions']) for record in records))
        self.assert_chemical_na(*records)

    def test_unselected_context_element_change_is_not_hidden_by_equal_selected_roles(self):
        first,second=lysine('first'),lysine('second')
        for record,element in ((first,'C'),(second,'O')):
            add_atom(record,'EXTRA',element,[30,0,0],selected=False)
            compute(record)
        self.assertEqual([r['status'] for r in first['interactions']],['matched'])
        self.assertEqual([r['status'] for r in second['interactions']],['matched'])
        self.assert_chemical_na(first,second)


if __name__=='__main__':unittest.main()
