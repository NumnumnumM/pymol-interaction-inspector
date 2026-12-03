"""Independent review: missing analytical atoms are NA and copies are leased."""
from copy import deepcopy
import os
from time import monotonic
import unittest

from interaction_inspector.engine import analyze
from interaction_inspector.ensemble import aggregate_ensemble
from tests.fixtures import hydrophobic_fixture


def strict_frame(state=1,missing_selected=False):
    atoms,bonds,a,b=hydrophobic_fixture(3.8)
    if missing_selected:
        for atom in atoms:
            if atom['id'] in a:atom['occupancy']=0
    result=analyze(atoms,bonds,a,b,settings={'occupancy_policy':'strict'})
    result.update(state=state,status='complete',chemical_structure=dict(
        atoms=atoms,bonds=bonds,ids_a=sorted(a),ids_b=sorted(b)))
    return result


class EnsembleReviewTests(unittest.TestCase):
    def test_filtered_out_selected_atoms_are_not_a_zero_contact_frame(self):
        valid,missing=strict_frame(1),strict_frame(2,True)
        self.assertTrue(valid['interactions'])
        self.assertFalse(missing['interactions'])
        source=deepcopy((valid,missing))
        summary=aggregate_ensemble([valid,missing])
        self.assertEqual(summary['valid_frames'],1)
        self.assertEqual(summary['frames'][1]['status'],'invalid')
        self.assertTrue(all(row['frequency']==1 and row['state_values']==[1,None]
                            for row in summary['rows']))
        self.assertEqual((valid,missing),source)

    def test_rule_version_change_is_not_pooled_as_same_rule(self):
        first,second=strict_frame(1),strict_frame(2)
        first['rules_version']='1.1.0';second['rules_version']='future-rule'
        result=aggregate_ensemble([first,second])
        self.assertEqual(result['valid_frames'],1)
        self.assertEqual(result['frames'][1]['status'],'invalid')


os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol import cmd
    from pymol.Qt import QtCore,QtWidgets
    from interaction_inspector import bridge
    from interaction_inspector.interface_area_dialog import InterfaceAreaDialog
    from interaction_inspector.structure_guard import private_selections
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt runtime required')
class AreaCopyReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def test_same_named_replacement_is_not_deleted_when_surface_is_cleared(self):
        for result in list(bridge._RESULTS.values()):bridge.clear_result(result)
        cmd.reinitialize()
        cmd.pseudoatom('review_A',name='CB',elem='C',pos=[0,0,0],resn='ALA',chain='A',resi='1')
        cmd.pseudoatom('review_B',name='C1',elem='C',pos=[3.8,0,0],resn='LIG',chain='B',resi='2')
        cmd.alter('review_A or review_B','q=1.0')
        result=bridge.run_analysis('review_A','review_B')
        guards=private_selections()
        dialog=InterfaceAreaDialog(result=result)
        dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen);dialog.show()
        try:
            dialog.samples.setCurrentIndex(0);dialog.run()
            deadline=monotonic()+10
            while dialog._job is not None and monotonic()<deadline:self.app.processEvents()
            self.assertIsNone(dialog._job)
            self.assertIsNotNone(dialog.area_result,dialog.message.text())
            dialog.map_surface()
            self.assertEqual(len(dialog._mapped),1,dialog.message.text())
            name=dialog._mapped[0]
            cmd.delete(name)
            cmd.pseudoatom(name,name='USER',elem='N',pos=[50,50,50],resn='USR')
            replaced=[(a.name,tuple(a.coord)) for a in cmd.get_model(name).atom]
            dialog.clear_surface()
            self.assertIn(name,cmd.get_names('objects'))
            self.assertEqual([(a.name,tuple(a.coord)) for a in cmd.get_model(name).atom],replaced)
            self.assertEqual(private_selections(),guards)
            cmd.delete(name)
        finally:
            dialog.close();dialog.deleteLater();self.app.processEvents()
            bridge.clear_result(result)


if __name__=='__main__':unittest.main()
