"""Native editing, stable filtering and latest-generation background delivery."""
from copy import deepcopy
import os
import time
import unittest
from unittest.mock import patch
import json
from tempfile import TemporaryDirectory
from pathlib import Path

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore,QtWidgets
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.diagram_job import LayoutJob
    from interaction_inspector.theme import PluginTheme
    from tests.test_peptide_model import fixture
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native Qt runtime required')
class LiveDiagramTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def pump(self,predicate=lambda:False,timeout=.25):
        end=time.monotonic()+timeout
        while time.monotonic()<end:
            self.app.processEvents()
            if predicate(): return
            time.sleep(.001)

    def widget(self):
        structure,rows=fixture()
        result=dict(chemical_structure=structure,interactions=rows,parameters={},name='synthetic')
        owner=LigandDiagram(); owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        owner.resize(1000,900); owner.set_theme(PluginTheme('#333333'))
        owner.show();owner.set_rows(result,list(range(len(rows))))
        self.addCleanup(owner.close)
        self.addCleanup(owner.deleteLater)
        return owner,result

    def test_stable_filter_and_detail_keep_positions_and_exact_source(self):
        owner,result=self.widget(); original=deepcopy(result)
        owner.set_stable_layout(True)
        before={n['occurrence']:n['positions'] for n in owner._peptide_plan['fragments']}
        owner.set_rows(result,[0])
        self.assertEqual({n['occurrence']:n['positions'] for n in owner._peptide_plan['fragments']},before)
        self.assertEqual([c['index'] for c in owner._peptide_plan['contacts']],[0])
        self.assertTrue(owner.activate_peptide_contact(0))
        self.assertEqual(len(owner._peptide_plan['fragments']),2)
        owner.show_peptide_overview()
        self.assertEqual({n['occurrence']:n['positions'] for n in owner._peptide_plan['fragments']},before)
        self.assertEqual(result,original)

    def test_edit_groups_locks_and_saved_state_round_trip(self):
        owner,result=self.widget()
        owner.set_stable_layout(True); owner.set_editing(True)
        self.assertTrue(owner.fragment_groups)
        key=next(iter(owner.fragment_groups))
        self.assertTrue(owner.fragment_groups[key].flags() & QtWidgets.QGraphicsItem.ItemIsMovable)
        owner._selected_fragment=key;owner.toggle_fragment_lock()
        self.assertFalse(owner.fragment_groups[key].flags() & QtWidgets.QGraphicsItem.ItemIsMovable)
        state=owner.view_state()
        owner.restore_view_state(state)
        self.assertIn(key,owner._editor.locked)
        owner.undo_layout()
        # State replay intentionally does not persist an undo history.
        self.assertIn(key,owner._editor.locked)

    def test_background_does_not_clear_last_scene_and_filters_latest_result(self):
        owner,result=self.widget()
        owner.set_async_layout(True)
        old_scene_count=len(owner.scene.items())
        old_plan=owner._peptide_plan
        import interaction_inspector.ligand_diagram as module
        layout=module.layout_peptide
        def slow(*args,**kwargs):
            time.sleep(.06);return layout(*args,**kwargs)
        owner._peptide_layouts.clear()
        with patch.object(module,'layout_peptide',slow):
            owner.set_rows(result,[0,1])
            self.assertEqual(len(owner.scene.items()),old_scene_count)
            self.assertIs(owner._peptide_plan,old_plan)
            owner.set_rows(result,[4])
            self.pump(lambda:owner._layout_job_key is None,3.)
        self.assertEqual([c['index'] for c in owner._peptide_plan['contacts']],[4])

    def test_cancelled_job_never_delivers_stale_layout(self):
        job=LayoutJob(); values=[]
        job.finished.connect(lambda key,value:values.append((key,value)))
        job.request('slow',lambda:(time.sleep(.03),'old')[1])
        job.cancel();self.pump(timeout=.12)
        self.assertFalse(values)
        job.request('fresh',lambda:'new');self.pump(lambda:bool(values))
        self.assertEqual(values,[('fresh','new')])

    def test_new_source_supersedes_running_layout_without_mixing_atom_ids(self):
        owner,result=self.widget()
        owner.set_async_layout(True)
        latest=json.loads(json.dumps(result).replace('complex','latest'))
        import interaction_inspector.ligand_diagram as module
        layout=module.layout_peptide
        def slow(*args,**kwargs):
            time.sleep(.05);return layout(*args,**kwargs)
        owner._peptide_layouts.clear()
        with patch.object(module,'layout_peptide',slow):
            owner.set_rows(result,[0,1])
            owner.set_rows(latest,list(range(len(latest['interactions']))))
            self.assertIs(owner._rendered_result,result)
            self.assertFalse(owner.has_diagram())
            self.assertFalse(owner.view.isInteractive())
            with TemporaryDirectory() as temp:
                with self.assertRaises(ValueError): owner.export_image(Path(temp)/'wrong-source.svg')
            self.pump(lambda:owner._rendered_result is latest and owner._layout_job_key is None,3.)
        self.assertIs(owner._rendered_result,latest)
        self.assertTrue(owner.has_diagram())
        self.assertTrue(all('latest' in atom_id for node in owner._peptide_plan['fragments']
                            for atom_id in node['positions']))

    def test_cancel_new_source_retains_old_picture_without_reenabling_wrong_source(self):
        owner,result=self.widget()
        owner.enlarge_diagram()
        self.addCleanup(owner._expanded_dialog.close)
        owner.set_async_layout(True)
        old_plan=owner._peptide_plan
        latest=json.loads(json.dumps(result).replace('complex','cancelled'))
        import interaction_inspector.ligand_diagram as module
        layout=module.layout_peptide
        def slow(*args,**kwargs):
            time.sleep(.05);return layout(*args,**kwargs)
        with patch.object(module,'layout_peptide',slow):
            owner.set_rows(latest,list(range(len(latest['interactions']))))
            self.assertFalse(owner._expanded_dialog.diagram_view.isInteractive())
            owner.cancel_layout()
            self.pump(timeout=.2)
        self.assertIs(owner._peptide_plan,old_plan)
        self.assertIs(owner._rendered_result,result)
        self.assertFalse(owner.has_diagram())
        self.assertFalse(owner.view.isInteractive())
        self.assertIn('已取消',owner.count_label.text())


if __name__=='__main__': unittest.main()
