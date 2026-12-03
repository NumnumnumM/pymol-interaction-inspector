"""Independent adversarial checks of cross-complex scientific correspondence."""
from copy import deepcopy
import math
import random
import unittest
from interaction_inspector.engine import analyze
from interaction_inspector.residue_mapping import rigid_fit, _transform, plan_mapping
from interaction_inspector.cross_comparison import build_cross_comparison
from tests.test_cross_comparison import record, add_contact


def determinant(r):
    return (r[0][0]*(r[1][1]*r[2][2]-r[1][2]*r[2][1])
           -r[0][1]*(r[1][0]*r[2][2]-r[1][2]*r[2][0])
           +r[0][2]*(r[1][0]*r[2][1]-r[1][1]*r[2][0]))


class CrossScientificReviewTests(unittest.TestCase):
    def test_random_known_proper_rotations_recover_source_coordinates(self):
        rng=random.Random(2110)
        for trial in range(40):
            # Independent axis-angle formula constructs the known motion.
            axis=[rng.uniform(-1,1) for _ in range(3)]
            norm=math.sqrt(sum(v*v for v in axis))
            x,y,z=[v/norm for v in axis]
            angle=rng.uniform(-math.pi,math.pi)
            c,s=math.cos(angle),math.sin(angle)
            rotation=[[c+x*x*(1-c),x*y*(1-c)-z*s,x*z*(1-c)+y*s],
                      [y*x*(1-c)+z*s,c+y*y*(1-c),y*z*(1-c)-x*s],
                      [z*x*(1-c)-y*s,z*y*(1-c)+x*s,c+z*z*(1-c)]]
            translation=[rng.uniform(-100,100) for _ in range(3)]
            ref=[[rng.uniform(-10,10) for _ in range(3)] for _ in range(13)]
            target=[[sum(rotation[i][j]*p[j] for j in range(3))+translation[i] for i in range(3)] for p in ref]
            original=deepcopy((ref,target))
            fit=rigid_fit(ref,target)
            self.assertTrue(fit['available'])
            self.assertLess(fit['rmsd'],1.e-8)
            self.assertAlmostEqual(determinant(fit['rotation']),1.,places=10)
            self.assertEqual((ref,target),original)

    def test_chiral_reflection_cannot_be_hidden_in_zero_rmsd(self):
        reference=[[1.,1.,1.],[1.,-1.,-1.],[-1.,1.,-1.],[-1.,-1.,1.]]
        mirrored=[[-x,y,z] for x,y,z in reference]
        fit=rigid_fit(reference,mirrored)
        self.assertAlmostEqual(fit['rmsd'],2.,places=10)
        self.assertAlmostEqual(determinant(fit['rotation']),1.,places=10)

    def test_repeated_residue_correspondences_are_na_in_both_contact_directions(self):
        reference=record(sequence=['CYS','ALA','ALA','ALA','ASP'])
        target=record('second','X',sequence=['CYS','ALA','ALA','ASP'],start=101)
        for number in (2,3,4):
            add_contact(reference,number)
        for number in (102,103):
            add_contact(target,number)
        result=build_cross_comparison(reference,target)
        self.assertEqual(result['counts']['lost'],0)
        self.assertEqual(result['counts']['new'],0)
        self.assertEqual(result['counts']['shared'],0)
        self.assertTrue(all(f['change']=='unavailable' for f in result['features']))
        self.assertEqual(result['mapping']['usable_pairs'],2)

    def test_unselected_same_residue_context_changes_are_not_ligand_contact_losses(self):
        records=[]
        source_cb_ids=[]
        for name,element in (('first','C'),('second','O')):
            current=record(name,'A')
            structure=current['chemical_structure']
            atoms=structure['atoms']
            by_res={}
            for atom in atoms[:-1]:
                by_res.setdefault(atom['resi'],{})[atom['name']]=atom
            for members in by_res.values():
                structure['bonds'].append([members['CA']['id'],members['CB']['id'],1])
            cb=by_res['3']['CB']
            source_cb_ids.append(cb['id'])
            ligand=atoms[-1]
            ligand.update(elem='C',name='C1',coord=[cb['coord'][0],cb['coord'][1]+3.9,cb['coord'][2]])
            second=deepcopy(ligand)
            second.update(id=name+':lig2',name='C2',coord=[ligand['coord'][0],ligand['coord'][1]+1.,ligand['coord'][2]])
            atoms.append(second)
            structure['ids_b'].append(second['id'])
            structure['bonds'].append([ligand['id'],second['id'],1])
            context=deepcopy(cb)
            context.update(id=name+':context',name='CG',elem=element,
                           coord=[cb['coord'][0]+1.,cb['coord'][1]-1.,cb['coord'][2]])
            atoms.append(context)  # Present chemistry, deliberately not in selected A.
            structure['bonds'].append([cb['id'],context['id'],1])
            computed=analyze(atoms,structure['bonds'],set(structure['ids_a']),set(structure['ids_b']))
            current['interactions']=computed['interactions']
            current['parameters']=computed['parameters']
            records.append(current)
        self.assertTrue(any(source_cb_ids[0] in r['a_ids'] and r['type']=='hydrophobic' for r in records[0]['interactions']))
        self.assertFalse(any(source_cb_ids[1] in r['a_ids'] and r['type']=='hydrophobic' for r in records[1]['interactions']))
        original=deepcopy(records)
        compared=build_cross_comparison(*records)
        changed=next(f for f in compared['features'] if f['reference_residue'][3]=='3')
        self.assertEqual(changed['change'],'unavailable')
        self.assertEqual(records,original)


if __name__=='__main__':
    unittest.main()
