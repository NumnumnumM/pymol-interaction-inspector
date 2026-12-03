"""Native integration for multi-state analysis and safe area surface copies."""
from copy import deepcopy
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
from unittest.mock import patch
import unittest

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.interface_area_dialog import InterfaceAreaDialog, private_surface_selections
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.structure_guard import private_selections
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt runtime required')
class NativeScienceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.pseudoatom('area_A',name='CB',elem='C',pos=[0,0,0],resn='ALA',resi='1',chain='A')
        cmd.pseudoatom('area_B',name='C1',elem='C',pos=[3.8,0,0],resn='LIG',resi='2',chain='B')
        cmd.alter('area_A or area_B','b=42.5;q=1.0')
        self.dialogs=[]

    def tearDown(self):
        for dialog in self.dialogs:
            dialog.close()
            dialog.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def wait(self,predicate,seconds=12):
        start=monotonic()
        while predicate() and monotonic()-start<seconds:
            self.app.processEvents()
        self.assertFalse(predicate(),'Native calculation did not finish')

    def show(self,dialog):
        dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.dialogs.append(dialog)
        dialog.show()
        self.pump()
        return dialog

    def source(self):
        return [(a.model,a.index,a.name,a.b,a.q,tuple(a.coord))
                for a in cmd.get_model('area_A or area_B').atom]

    def test_interface_job_surface_and_exports_leave_source_and_camera_unchanged(self):
        result=bridge.run_analysis('area_A','area_B')
        original=deepcopy(result)
        before=self.source()
        camera=tuple(cmd.get_view())
        dialog=self.show(InterfaceAreaDialog(result=result,theme=PluginTheme('#333333')))
        dialog.samples.setCurrentIndex(0)
        dialog.run()
        self.wait(lambda:dialog._job is not None)
        self.assertIsNotNone(dialog.area_result,dialog.message.text())
        self.assertGreater(dialog.area_result['total_buried_sasa'],0)
        for base in ('#333333','#f0f0f0'):
            dialog.set_theme(PluginTheme(base))
            dialog.map_surface()
            self.assertEqual(len(dialog._mapped),1,dialog.message.text())
            name=dialog._mapped[0]
            self.assertEqual(cmd.count_atoms(name),2)
            self.assertEqual(self.source(),before)
            self.assertEqual(tuple(cmd.get_view()),camera)
            dialog.clear_surface()
            self.assertNotIn(name,cmd.get_names('objects'))
        with TemporaryDirectory() as temp:
            dest=str(Path(temp)/'area.csv')
            with patch.object(QtWidgets.QFileDialog,'getSaveFileName',return_value=(dest,'CSV (*.csv)')):
                dialog.export()
            self.assertTrue(Path(dest).is_file())
        self.assertEqual(result,original)

    def test_area_mapping_refuses_changed_source_without_touching_original(self):
        result=bridge.run_analysis('area_A','area_B')
        dialog=self.show(InterfaceAreaDialog(result=result))
        dialog.run()
        self.wait(lambda:dialog._job is not None)
        cmd.translate([1,0,0],'area_B')
        before=self.source()
        dialog.map_surface()
        self.assertFalse(dialog._mapped)
        self.assertIn('不能显示三维',dialog.message.text())
        self.assertEqual(self.source(),before)

    def test_area_cleanup_preserves_user_object_recreated_under_same_name(self):
        result=bridge.run_analysis('area_A','area_B')
        dialog=self.show(InterfaceAreaDialog(result=result))
        dialog.run()
        self.wait(lambda:dialog._job is not None)
        dialog.map_surface()
        name=dialog._mapped[0]
        self.assertTrue(private_surface_selections())
        cmd.delete(name)
        cmd.pseudoatom(name,pos=[20,30,40],elem='O')
        replacement=[tuple(a.coord) for a in cmd.get_model(name).atom]
        dialog.clear_surface()
        self.assertIn(name,cmd.get_names('objects'))
        self.assertEqual(replacement,[tuple(a.coord) for a in cmd.get_model(name).atom])
        self.assertFalse(private_surface_selections())

    def test_ensemble_static_A_multiple_B_states_provenance_heatmap_and_click(self):
        cmd.pseudoatom('area_A',name='CG',elem='C',pos=[-1,0,0],resn='ALA',resi='1',chain='A')
        cmd.pseudoatom('area_B',name='C2',elem='C',pos=[4.8,0,0],resn='LIG',resi='2',chain='B')
        cmd.bond('area_A and name CB','area_A and name CG')
        cmd.bond('area_B and name C1','area_B and name C2')
        cmd.alter('area_A or area_B','q=1.0')
        cmd.create('area_B','area_B',1,2)
        cmd.translate([30,0,0],'area_B',state=2)
        before=[(s,[tuple(a.coord) for a in cmd.get_model('area_B',state=s).atom]) for s in (1,2)]
        camera,current=tuple(cmd.get_view()),cmd.get_state()
        guards=private_selections()
        dialog=self.show(EnsembleDialog(selection_a='area_A',selection_b='area_B',theme=PluginTheme('#333333')))
        self.assertEqual(dialog.last_state.value(),2)
        emissions=[]
        dialog.frame_requested.connect(emissions.append)
        dialog.run()
        self.wait(lambda:dialog._busy)
        self.assertEqual(dialog.statistics['valid_frames'],2,dialog.message.text())
        feature=next(r for r in dialog.statistics['rows'] if r['type']=='hydrophobic')
        self.assertEqual(feature['frequency'],.5)
        self.assertEqual(feature['state_values'],[1,0])
        self.assertEqual(private_selections(),guards)
        row=next(i for i,r in enumerate(dialog._display_rows) if r['type']=='hydrophobic')
        dialog._activate_cell(row,2)
        self.assertFalse(emissions,'A zero-contact frame must not activate an unrelated contact')
        dialog._activate_cell(row,1)
        self.assertEqual(emissions[0]['state'],1)
        self.assertTrue(emissions[0]['source_signature'])
        self.assertEqual(emissions[0]['contact_index'],0)
        dialog.minimum_frequency.setValue(60)
        self.assertEqual(dialog.contacts.rowCount(),0)
        dialog.minimum_frequency.setValue(0)
        dialog.set_theme(PluginTheme('#f0f0f0'))
        self.assertTrue(dialog.contacts.rowCount())
        self.assertEqual(before,[(s,[tuple(a.coord) for a in cmd.get_model('area_B',state=s).atom]) for s in (1,2)])
        self.assertEqual(tuple(cmd.get_view()),camera)
        self.assertEqual(cmd.get_state(),current)

    def test_close_cancels_without_leaking_source_guards(self):
        guards=private_selections()
        dialog=self.show(EnsembleDialog(selection_a='area_A',selection_b='area_B'))
        dialog.run()
        self.pump()
        dialog.close()
        self.wait(lambda:dialog._job is not None)
        self.assertEqual(private_selections(),guards)

    def test_static_objects_cannot_be_repeated_as_fictitious_frames(self):
        dialog=self.show(EnsembleDialog(selection_a='area_A',selection_b='area_B'))
        dialog.last_state.setValue(5)
        dialog.run()
        self.assertFalse(dialog._busy)
        self.assertIn('静态对象不能',dialog.message.text())
