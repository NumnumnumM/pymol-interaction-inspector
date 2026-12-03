"""Actual Inspector timers and refreshes must not cancel layout gestures."""
from copy import deepcopy
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic,sleep
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol import cmd
    from pymol.Qt import QtCore,QtGui,QtWidgets
    from interaction_inspector import bridge,ui
    from interaction_inspector.structure_guard import check_signature
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class InspectorDragTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        class Privacy(QtCore.QObject):
            def eventFilter(self,obj,event):
                if event.type()==QtCore.QEvent.Polish and isinstance(obj,QtWidgets.QWidget) and obj.isWindow():
                    obj.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
                return False
        cls.privacy=Privacy();cls.app.installEventFilter(cls.privacy)

    def native_child(self):
        if os.name!='nt' or self.app.platformName()=='windows':return False
        child=subprocess.run([sys.executable,'-m','unittest',
            'tests.test_drag_inspector2113.InspectorDragTests.'+self._testMethodName],
            cwd=Path(__file__).resolve().parents[1],env=dict(os.environ,QT_QPA_PLATFORM='windows'),
            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=65)
        self.assertEqual(child.returncode,0,child.stdout+child.stderr)
        return True

    def pump(self,seconds=.025):
        until=monotonic()+seconds
        while monotonic()<until:self.app.processEvents();sleep(.002)

    def wait(self,owner):
        until=monotonic()+35
        while owner._busy or owner.ligand_diagram._layout_job_key is not None:
            self.assertLess(monotonic(),until,'Actual Inspector layout timed out')
            self.pump(.005)
        self.pump(.05)

    def inspector(self):
        temporary=TemporaryDirectory();self.addCleanup(temporary.cleanup)
        kind=QtCore.QSettings;settings=kind(str(Path(temporary.name)/'settings.ini'),kind.IniFormat)
        settings_patch=patch.object(QtCore,'QSettings',return_value=settings);settings_patch.start()
        self.addCleanup(settings_patch.stop)
        theme_patch=patch.object(ui,'host_background',return_value='#333333')
        self.host_theme=theme_patch.start()
        self.addCleanup(theme_patch.stop)
        for result in list(bridge._RESULTS.values()):bridge.clear_result(result)
        cmd.reinitialize()
        local_fixture=os.environ.get('II_DRAG_LOCAL_PDB')
        if local_fixture:
            # Optional local QA is explicit; the public suite is self-contained.
            cmd.load(local_fixture,'inspector_drag_source')
            a='model inspector_drag_source and polymer.protein'
            b='model inspector_drag_source and resn '+os.environ.get('II_DRAG_LOCAL_LIGAND','LIG')
        else:
            cmd.fab('AVDKLY','inspector_rec',chain='A');cmd.fragment('benzene','inspector_lig')
            center=cmd.get_atom_coords('inspector_rec and resi 3 and name CA')
            cmd.translate([center[0],center[1],center[2]+3.5],'inspector_lig')
            a,b='model inspector_rec','model inspector_lig'
        owner=ui.Inspector();owner.move(0,0);owner.resize(900,1000);owner.show()
        def cleanup():
            for timer in (owner.display_timer,owner.source_timer,owner.debounce,owner.reflow):timer.stop()
            owner._cancel_on_destroy();owner.close();owner.deleteLater();self.pump(.01)
            QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        self.addCleanup(cleanup)
        result=bridge.run_analysis(a,b);owner._commit_result(result)
        graph=owner.ligand_diagram;owner.tabs.setCurrentWidget(graph);self.wait(owner)
        graph.set_editing(True);self.wait(owner)
        return owner,graph,result

    def mouse(self,view,kind,point,button,buttons):
        viewport=view.viewport()
        event=QtGui.QMouseEvent(kind,QtCore.QPointF(point),
            QtCore.QPointF(viewport.mapTo(view.window(),point)),QtCore.QPointF(viewport.mapToGlobal(point)),
            button,buttons,QtCore.Qt.NoModifier)
        self.app.sendEvent(viewport,event)

    def hold(self,graph,view=None,key=None,delta=(12.,7.),flush=True):
        view=view or graph.view;view.setFocus()
        if flush:self.pump(.01)
        key=key or next(n['occurrence'] for n in graph._peptide_plan['fragments'] if n['role']=='receptor')
        points=[item.scenePos() for (occ,_),item in graph.atom_items.items() if occ==key]
        group=graph.fragment_groups[key]
        point=next((p for p in points if group.shape().contains(group.mapFromScene(p))),points[0])
        start=view.mapFromScene(point);end=view.mapFromScene(point+QtCore.QPointF(*delta))
        self.mouse(view,QtCore.QEvent.MouseMove,start,QtCore.Qt.NoButton,QtCore.Qt.NoButton)
        self.mouse(view,QtCore.QEvent.MouseButtonPress,start,QtCore.Qt.LeftButton,QtCore.Qt.LeftButton)
        self.mouse(view,QtCore.QEvent.MouseMove,end,QtCore.Qt.NoButton,QtCore.Qt.LeftButton)
        self.assertIsNotNone(graph._fragment_drag,'Real Inspector press did not start a gesture')
        self.assertEqual(graph._fragment_drag['group'].occurrence,key)
        return key,end

    def release(self,graph,view,end,pump=True):
        self.mouse(view,QtCore.QEvent.MouseButtonRelease,end,QtCore.Qt.LeftButton,QtCore.Qt.NoButton)
        if pump:self.pump()

    def test_long_hold_survives_actual_display_and_source_timers_in_both_views(self):
        if self.native_child():return
        owner,graph,result=self.inspector()
        frozen=deepcopy({k:result[k] for k in ('chemical_structure','interactions','parameters')})
        ticks={'display':0,'source':0}
        def display():ticks['display']+=1
        def source():ticks['source']+=1
        owner.display_timer.timeout.connect(display);owner.source_timer.timeout.connect(source)
        for expanded in (False,True):
            if expanded:
                graph.enlarge_diagram();graph._expanded_dialog.move(0,0)
                view=graph._expanded_dialog.diagram_view;view.fit_all();self.pump(.05)
            else:view=graph.view
            previous=len(graph._editor.undo_stack);key,end=self.hold(graph,view)
            original_drag=graph._fragment_drag
            before=deepcopy(graph._editor.snapshot())
            # Both real QTimers remain running through a user-like pause.
            self.pump(3.5)
            self.assertIs(graph._fragment_drag,original_drag)
            self.assertEqual(graph._editor.snapshot(),before)
            self.assertGreater(ticks['display'],0);self.assertGreater(ticks['source'],0)
            self.assertTrue(owner.display_timer.isActive());self.assertTrue(owner.source_timer.isActive())
            self.release(graph,view,end)
            self.assertEqual(len(graph._editor.undo_stack),previous+1)
            self.assertIn(key,graph._editor.offsets)
        self.assertEqual({k:result[k] for k in frozen},frozen)
        self.assertTrue(check_signature(bridge.result_guard(result))[0])

    def test_same_source_refresh_reflow_and_sidebar_resize_keep_the_held_gesture(self):
        if self.native_child():return
        owner,graph,result=self.inspector();key,end=self.hold(graph)
        gesture=graph._fragment_drag;history=len(graph._editor.undo_stack)
        for step,height in enumerate((650,1000,720,950)):
            owner.resize(850,height);owner.reflow.start(0)
            if step==1:self.host_theme.return_value='#3a3a3a'
            owner.refresh_results();owner.refresh_theme();owner._remember_workspace()
            graph.layout_finished.emit();self.pump(.04)
            self.assertIs(graph._fragment_drag,gesture)
            self.assertEqual(len(graph._editor.undo_stack),history)
        self.release(graph,graph.view,end)
        self.assertEqual(len(graph._editor.undo_stack),history+1)
        self.assertIs(owner.result,result)

    def test_thirty_immediate_release_press_cycles_commit_every_drop_once(self):
        if self.native_child():return
        owner,graph,result=self.inspector();initial=len(graph._editor.undo_stack);key=None
        for index in range(30):
            key,end=self.hold(graph,key=key,delta=((7. if index%2==0 else -7.),0.),flush=False)
            self.release(graph,graph.view,end,pump=False)
            self.assertEqual(len(graph._editor.undo_stack),initial+index+1)
        self.pump(.1)
        self.assertIsNone(graph._fragment_drag)
        self.assertEqual(len(graph._editor.undo_stack),initial+30)
        self.assertIs(graph.result,result)

    def test_actual_filter_change_and_clear_cancel_the_uncommitted_gesture(self):
        if self.native_child():return
        owner,graph,result=self.inspector();_key,end=self.hold(graph)
        history=len(graph._editor.undo_stack)
        owner.residue_search.setText('ASP');self.wait(owner)
        self.assertIsNone(graph._fragment_drag)
        self.release(graph,graph.view,end)
        self.assertEqual(len(graph._editor.undo_stack),history)
        owner.residue_search.clear();self.wait(owner)
        _key,end=self.hold(graph)
        owner.clear();self.pump()
        self.assertIsNone(graph._fragment_drag);self.assertIsNone(owner.result)
        self.release(graph,graph.view,end)
        self.assertNotIn(result['name'],bridge._RESULTS)

    def test_switching_to_another_completed_workspace_discards_only_uncommitted_delta(self):
        if self.native_child():return
        owner,graph,first=self.inspector()
        cmd.create('inspector_second_rec',first['selection_a'])
        cmd.create('inspector_second_lig',first['selection_b'])
        second=bridge.run_analysis('model inspector_second_rec','model inspector_second_lig')
        old_editor=graph._editor;old_state=deepcopy(old_editor.snapshot())
        _key,end=self.hold(graph)
        owner._commit_result(second);self.wait(owner)
        self.assertIsNone(graph._fragment_drag)
        self.assertIs(owner.result,second);self.assertIs(graph.result,second)
        self.assertEqual(old_editor.snapshot(),old_state)
        self.assertEqual(len(owner._workspaces),2)
        self.release(graph,graph.view,end)
        # A newly committed result starts on the summary page; its drawing
        # and editor are created only when that page is explicitly opened.
        owner.tabs.setCurrentWidget(graph);self.wait(owner)
        self.assertFalse(graph._editor.offsets)
        owner.switch_workspace(first['name']);self.wait(owner)
        self.assertIs(owner.result,first)
        self.assertEqual(graph._editor.snapshot(),old_state)


if __name__=='__main__':unittest.main()
