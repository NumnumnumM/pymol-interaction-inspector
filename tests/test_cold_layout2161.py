"""Cold layout hands off detached state while preserving latest UI choices."""
from copy import deepcopy
import json
import os
from threading import Event, get_ident
from time import perf_counter,sleep
import unittest
from unittest.mock import patch

from interaction_inspector.diagram_edit import layout_snapshot


class Hook:
    def __deepcopy__(self,memo):
        result=type(self)();memo[id(self)]=result
        return result


class LayoutSnapshotTests(unittest.TestCase):
    def sample(self):
        coord=[1.,2.,3.]
        atom=dict(id='one',coord=coord,name='CA',formal_charge=0,alt='',occupancy=1.)
        other=dict(atom,id='two')
        structure=dict(atoms=[atom,other],bonds=[('one','two',1)],ids_a=['one'],ids_b=['two'])
        candidate=dict(atoms=[other],key='region',residue_keys=['R'])
        rows=[dict(id=0,position=coord)]
        return structure,rows,candidate,dict(structure)

    def test_native_snapshot_preserves_cross_input_aliases_and_is_independent(self):
        payload=self.sample();copied=layout_snapshot(*payload)
        self.assertEqual(copied,deepcopy(payload))
        structure,rows,candidate,roles=copied
        self.assertIs(structure['atoms'],roles['atoms'])
        self.assertIs(candidate['atoms'][0],structure['atoms'][1])
        self.assertIs(rows[0]['position'],structure['atoms'][0]['coord'])
        self.assertIs(structure['atoms'][0]['coord'],structure['atoms'][1]['coord'])
        rows[0]['position'][0]=99.
        self.assertEqual(payload[0]['atoms'][0]['coord'],[1.,2.,3.])
        payload[0]['atoms'][1]['name']='changed'
        self.assertEqual(candidate['atoms'][0]['name'],'CA')

    def test_rich_atom_metadata_retains_complete_deepcopy_aliases(self):
        payload=self.sample();nested={'tags':[]}
        payload[0]['atoms'][0]['extra']=nested
        payload[1][0]['nested']=nested
        copied=layout_snapshot(*payload)
        self.assertIs(copied[0]['atoms'][0]['extra'],copied[1][0]['nested'])
        self.assertIsNot(copied[1][0]['nested'],nested)
        copied[1][0]['nested']['tags'].append('edited')
        self.assertEqual(nested,{'tags':[]})

    def test_foreign_hooks_and_non_list_atom_maps_keep_deepcopy_behavior(self):
        payload=self.sample();hook=Hook()
        payload[1][0]['extra']=hook;payload[2]['extra']=hook
        copied=layout_snapshot(*payload)
        self.assertIs(copied[1][0]['extra'],copied[2]['extra'])
        self.assertIsNot(copied[1][0]['extra'],hook)
        payload[0]['atoms']={'one':payload[0]['atoms'][0]}
        copied=layout_snapshot(*payload)
        self.assertEqual(copied[0]['atoms']['one']['coord'],[1.,2.,3.])
        self.assertIsNot(copied[0]['atoms']['one'],payload[0]['atoms']['one'])


os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore,QtWidgets
    from interaction_inspector import ligand_diagram as module
    from interaction_inspector.theme import PluginTheme
    from tests.test_small_molecule_diagram import _fixture
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class ColdLayoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.graph=module.LigandDiagram()
        self.graph.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.graph.set_theme(PluginTheme('#333333'));self.graph.set_async_layout(True)
        self.result=_fixture();self.before=deepcopy(self.result)

    def pump(self,predicate,seconds=5.):
        end=perf_counter()+seconds
        while not predicate() and perf_counter()<end:
            self.app.processEvents();sleep(.001)
        self.assertTrue(predicate(),self.graph.hint.text())

    def tearDown(self):
        self.assertEqual(self.result,self.before)
        self.graph.close();self.graph.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)

    def test_first_overview_editor_and_visible_plan_are_prepared_off_gui_thread(self):
        main=get_ident();threads=[]
        editor,visible=module.DiagramEditor,module.visible_plan
        def create(*args,**kwargs):
            threads.append(('editor',get_ident()));return editor(*args,**kwargs)
        def display(*args,**kwargs):
            threads.append(('visible',get_ident()));return visible(*args,**kwargs)
        with patch.object(module,'DiagramEditor',side_effect=create),patch.object(module,'visible_plan',side_effect=display):
            self.graph.set_rows(self.result,[0,1,2,3])
            self.pump(lambda:self.graph._layout_job_key is None)
        self.assertTrue(self.graph.has_diagram())
        self.assertEqual({name for name,_ in threads},{'editor','visible'})
        self.assertTrue(all(thread!=main for _,thread in threads))

    def test_same_pending_plan_does_not_copy_or_restart_and_latest_filter_wins(self):
        started,release=Event(),Event();layout=module.layout_small_molecule
        def slow(*args,**kwargs):
            started.set();release.wait(4.);return layout(*args,**kwargs)
        self.graph._stable_layout=True
        try:
            with patch.object(module,'layout_small_molecule',side_effect=slow), \
                    patch.object(module,'layout_snapshot',wraps=module.layout_snapshot) as snapshot:
                self.graph.set_rows(self.result,[0,1,2,3]);self.pump(started.is_set)
                self.graph._rebuild();self.graph.set_rows(self.result,[1])
                self.assertEqual(snapshot.call_count,1)
                release.set();self.pump(lambda:self.graph._layout_job_key is None)
            self.assertEqual([c['index'] for c in self.graph._peptide_plan['contacts']],[1])
        finally:
            release.set()

    def test_state_restored_during_pending_job_is_used_on_publication(self):
        started,release=Event(),Event();visible=module.visible_plan;captured={}
        def slow(plan,*args,**kwargs):
            result=visible(plan,*args,**kwargs)
            node=plan['fragments'][0]
            captured['key']=node.get('occurrence',node['key'])
            started.set();release.wait(4.);return result
        try:
            with patch.object(module,'visible_plan',side_effect=slow):
                self.graph.set_rows(self.result,[0,1,2,3]);self.pump(started.is_set)
                cache_key=self.graph._layout_job_key[1][:2]
                context=json.dumps([cache_key[0],list(cache_key[1])],ensure_ascii=False,separators=(',',':'))
                # Locks do not affect geometry, but must not be lost to the
                # editor snapshot that the worker captured before this change.
                state=dict(version=1,offsets={},locked=[captured['key']])
                self.graph._saved_editor_states[context]=state
                release.set();self.pump(lambda:self.graph._layout_job_key is None)
            self.assertEqual(self.graph._editor.snapshot(),state)
            self.assertTrue(self.graph.has_diagram())
        finally:
            release.set()

    def test_pending_start_can_be_cancelled_or_superseded_before_worker_runs(self):
        from interaction_inspector.diagram_job import LayoutJob
        job=LayoutJob(defer_start=True);calls=[];values=[]
        job.finished.connect(lambda key,value:values.append((key,value)))
        job.request('cancelled',lambda:calls.append('cancelled'))
        job.cancel()
        until=perf_counter()+.05
        while perf_counter()<until:
            self.app.processEvents();sleep(.001)
        self.assertEqual(calls,[])
        job.request('old',lambda:calls.append('old'))
        job.request('latest',lambda:(calls.append('latest'),'new')[1])
        self.pump(lambda:bool(values))
        self.assertEqual(calls,['latest'])
        self.assertEqual(values,[('latest','new')])
        job.cancel();job.deleteLater()

    def test_destroying_pending_job_prevents_worker_start(self):
        from interaction_inspector.diagram_job import LayoutJob
        job=LayoutJob(defer_start=True);calls=[]
        job.request('deleted',lambda:calls.append('deleted'))
        job.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        until=perf_counter()+.05
        while perf_counter()<until:
            self.app.processEvents();sleep(.001)
        self.assertEqual(calls,[])

    def test_request_from_finished_callback_keeps_only_one_worker_running(self):
        from interaction_inspector.diagram_job import LayoutJob
        job=LayoutJob(defer_start=True);started,release,next_started=Event(),Event(),Event();values=[]
        def held():
            started.set();release.wait(4.);return 'held'
        def received(key,value):
            values.append((key,value))
            if key=='first':job.request('held',held)
        job.finished.connect(received)
        try:
            job.request('first',lambda:'first')
            self.pump(started.is_set)
            job.request('latest',lambda:(next_started.set(),'latest')[1])
            until=perf_counter()+.06
            while perf_counter()<until:
                self.app.processEvents();sleep(.001)
            self.assertFalse(next_started.is_set())
            release.set();self.pump(lambda:values[-1:]==[('latest','latest')])
            self.assertEqual(values,[('first','first'),('latest','latest')])
        finally:
            release.set();job.cancel();job.deleteLater()


if __name__=='__main__':unittest.main()
