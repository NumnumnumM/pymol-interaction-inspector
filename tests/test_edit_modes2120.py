"""Both native views expose the same mode, Ctrl selection and reversible tools."""
import os
from pathlib import Path
import subprocess
import sys
import time
import unittest
from copy import deepcopy
from threading import Event
from unittest.mock import patch
try:
    from pymol.Qt import QtCore,QtGui,QtWidgets
    import tests.test_drag_controller2113 as gestures
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class EditModesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def native_child(self):
        if os.name!='nt' or self.app.platformName()=='windows':return False
        r=subprocess.run([sys.executable,'-m','unittest','tests.test_edit_modes2120.EditModesTests.'+self._testMethodName],
                         cwd=Path(__file__).resolve().parents[1],env=dict(os.environ,QT_QPA_PLATFORM='windows'),
                         capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=50)
        self.assertEqual(r.returncode,0,r.stdout+r.stderr);return True

    def widget(self):return gestures.DragControllerTests.widget(self)
    def pump(self):
        for _ in range(5):self.app.processEvents();time.sleep(.001)

    def click_fragment(self,graph,view,key,control=False):
        atom=next(item for (occ,_),item in graph.atom_items.items() if occ==key)
        local=QtCore.QPointF(view.mapFromScene(atom.scenePos()))
        self.assertTrue(view.viewport().rect().contains(local.toPoint()))
        for kind in (QtCore.QEvent.MouseButtonPress,QtCore.QEvent.MouseButtonRelease):
            event=QtGui.QMouseEvent(kind,local,QtCore.QPointF(view.viewport().mapToGlobal(local.toPoint())),
                QtCore.Qt.LeftButton,QtCore.Qt.LeftButton if kind==QtCore.QEvent.MouseButtonPress else QtCore.Qt.NoButton,
                QtCore.Qt.ControlModifier if control else QtCore.Qt.NoModifier)
            self.app.sendEvent(view.viewport(),event)

    def test_modes_and_tools_are_shared_and_cameras_remain_stable(self):
        if self.native_child():return
        graph,_=self.widget();graph.enlarge_diagram();window=graph._expanded_dialog;self.pump()
        transform=QtGui.QTransform(graph.view.transform())
        window.edit_controls.browse.click();self.pump()
        self.assertFalse(graph._editing_enabled);self.assertTrue(graph.edit_controls.browse.isChecked())
        self.assertTrue(window.edit_controls.browse.isChecked());self.assertTrue(graph.edit_controls.tools.isHidden())
        graph.edit_controls.edit.click();self.pump()
        self.assertTrue(graph._editing_enabled);self.assertTrue(window.edit_controls.edit.isChecked())
        self.assertFalse(graph.edit_controls.tools.isHidden());self.assertEqual(graph.view.transform(),transform)

    def test_control_click_multiselect_and_toggle_in_each_real_view(self):
        if self.native_child():return
        graph,_=self.widget();graph.enlarge_diagram();self.pump()
        keys=list(graph.fragment_groups)[:2];self.assertEqual(len(keys),2)
        for view in (graph.view,graph._expanded_dialog.diagram_view):
            graph.clear_fragment_selection();view.resetTransform();view.scale(.7,.7)
            view.centerOn(graph.scene.sceneRect().center());self.pump()
            self.click_fragment(graph,view,keys[0],control=True)
            self.click_fragment(graph,view,keys[1],control=True)
            self.assertEqual(graph._selected_fragments,set(keys));self.assertIsNone(graph._fragment_drag)
            self.assertTrue(all(graph.fragment_groups[key].isSelected() for key in keys))
            self.assertIn('2',graph._expanded_dialog.edit_controls.selection.text())
            self.click_fragment(graph,view,keys[0],control=True)
            self.assertEqual(graph._selected_fragments,{keys[1]})
            self.click_fragment(graph,view,keys[0])
            self.assertEqual(graph._selected_fragments,{keys[0]})

    def test_selected_bulk_lock_and_toolbar_undo_redo(self):
        if self.native_child():return
        graph,_=self.widget();keys=list(graph.fragment_groups)[:2]
        for key in keys:graph.select_fragment(key,additive=True)
        graph.edit_controls.buttons['lock'].click();self.pump()
        self.assertEqual(graph._editor.locked,set(keys));self.assertFalse(graph.arrange_action.isEnabled())
        self.assertEqual(len(graph._editor.undo_stack),1)
        graph.edit_controls.buttons['undo'].click();self.pump()
        self.assertFalse(graph._editor.locked);self.assertTrue(graph.arrange_action.isEnabled())
        graph.edit_controls.buttons['redo'].click();self.pump();self.assertEqual(graph._editor.locked,set(keys))
        graph.arrange_selected_fragments();self.assertIn('均已锁定',graph.hint.text())
        self.assertEqual(len(graph._editor.undo_stack),1)

    def test_export_signal_and_detail_disable_editing_tools_without_source_changes(self):
        if self.native_child():return
        graph,result=self.widget();graph.enlarge_diagram();seen=[]
        graph.export_requested.connect(lambda:seen.append(True))
        graph.export_action.trigger();graph._expanded_dialog.export_button.click()
        self.assertEqual(len(seen),2)
        graph.edit_controls.browse.click();self.pump()
        graph.activate_peptide_contact(graph.visible_indices[0]);self.pump()
        self.assertFalse(graph.edit_controls.edit.isEnabled());self.assertTrue(graph.edit_controls.tools.isHidden())
        graph.show_peptide_overview();self.pump();self.assertTrue(graph.edit_controls.edit.isEnabled())

    def test_local_arrange_button_retains_selection_and_is_one_step(self):
        if self.native_child():return
        graph,_=self.widget();key=next(iter(graph.fragment_groups))
        graph.select_fragment(key);editor=graph._editor;old=len(editor.undo_stack)
        graph.edit_controls.buttons['arrange'].click();self.pump()
        self.assertEqual(graph._selected_fragments,{key})
        self.assertLessEqual(len(editor.undo_stack),old+1)
        self.assertTrue(any(value in graph.hint.text() for value in ('已局部整理','已是本次搜索')))

    def background(self,graph):
        from interaction_inspector.diagram_edit import DiagramEditor
        graph.set_async_layout(True);graph.select_fragment(next(iter(graph.fragment_groups)))
        started,release=Event(),Event();original=DiagramEditor.arrange
        def delayed(editor,keys):
            started.set();release.wait(5.)
            return original(editor,keys)
        patched=patch.object(DiagramEditor,'arrange',new=delayed);patched.start()
        self.addCleanup(patched.stop);self.addCleanup(release.set)
        return started,release

    def wait_background(self,graph):
        end=time.monotonic()+8
        while graph._arrange_job.busy:
            self.assertLess(time.monotonic(),end)
            self.app.processEvents();time.sleep(.003)
        self.pump()

    def test_local_arrange_runs_in_background_and_commits_at_most_once(self):
        if self.native_child():return
        graph,_=self.widget();started,release=self.background(graph);old=len(graph._editor.undo_stack)
        ticks=[];timer=QtCore.QTimer();timer.setInterval(10);timer.timeout.connect(lambda:ticks.append(True));timer.start()
        try:
            begin=time.monotonic();self.assertTrue(graph.arrange_selected_fragments())
            self.assertLess(time.monotonic()-begin,.15);self.assertTrue(started.wait(.3))
            self.assertFalse(graph.arrange_action.isEnabled())
            until=time.monotonic()+.15
            while time.monotonic()<until:self.app.processEvents();time.sleep(.002)
            self.assertGreater(len(ticks),3);self.assertEqual(len(graph._editor.undo_stack),old)
            release.set();self.wait_background(graph)
            self.assertLessEqual(len(graph._editor.undo_stack),old+1)
            self.assertIsNone(graph._arrange_job_key)
        finally:timer.stop();release.set()

    def test_selection_and_lock_changes_discard_old_local_results(self):
        if self.native_child():return
        graph,_=self.widget();started,release=self.background(graph)
        graph.arrange_selected_fragments();self.assertTrue(started.wait(.3))
        other=list(graph.fragment_groups)[-1];graph.select_fragment(other,additive=True)
        graph.toggle_fragment_lock();state=deepcopy(graph._editor.snapshot());history=len(graph._editor.undo_stack)
        release.set();self.wait_background(graph)
        self.assertEqual(graph._editor.snapshot(),state);self.assertEqual(len(graph._editor.undo_stack),history)

    def test_new_source_discards_previous_background_result(self):
        if self.native_child():return
        graph,result=self.widget();started,release=self.background(graph)
        graph.arrange_selected_fragments();self.assertTrue(started.wait(.3))
        replacement=deepcopy(result);replacement['name']='new-system'
        graph.set_async_layout(False);graph.set_rows(replacement,graph.visible_indices)
        state=deepcopy(graph._editor.snapshot());release.set();self.wait_background(graph)
        self.assertEqual(graph._editor.snapshot(),state);self.assertFalse(graph._editor.undo_stack)
        self.assertIs(graph.result,replacement)
