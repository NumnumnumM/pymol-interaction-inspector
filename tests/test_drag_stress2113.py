"""Independent Inspector stress tests: timer holds, small targets and fast pens."""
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
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class InspectorDragStressTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_class=QtCore.QSettings
        class Privacy(QtCore.QObject):
            def eventFilter(self,obj,event):
                if event.type()==QtCore.QEvent.Polish and isinstance(obj,QtWidgets.QWidget) and obj.isWindow():
                    obj.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
                return False
        cls.privacy=Privacy();cls.app.installEventFilter(cls.privacy)

    @classmethod
    def tearDownClass(cls):
        cls.app.removeEventFilter(cls.privacy)

    def setUp(self):
        self.child=os.name=='nt' and self.app.platformName()!='windows'
        if self.child:return
        for result in list(bridge._RESULTS.values()):bridge.clear_result(result)
        cmd.reinitialize();cmd.fab('AVDKLY','stress_rec',chain='A');cmd.fragment('benzene','stress_lig')
        center=cmd.get_atom_coords('stress_rec and resi 3 and name CA')
        cmd.translate([center[0],center[1],center[2]+3.5],'stress_lig')
        self.temp=TemporaryDirectory()
        cfg=self.settings_class(str(Path(self.temp.name)/'settings.ini'),self.settings_class.IniFormat)
        self.settings_patch=patch.object(QtCore,'QSettings',return_value=cfg);self.settings_patch.start()
        self.owner=ui.Inspector();self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(1000,950);self.owner.show()
        self.result=bridge.run_analysis('model stress_rec','model stress_lig')
        self.owner._commit_result(self.result);self.graph=self.owner.ligand_diagram
        self.owner.tabs.setCurrentWidget(self.graph);self.wait()
        self.graph.set_stable_layout(True);self.graph.set_editing(True);self.wait()
        self.source=cmd.get_pdbstr('stress_rec or stress_lig')

    def native_child(self):
        if not self.child:return False
        child=subprocess.run([sys.executable,'-m','unittest',
            'tests.test_drag_stress2113.InspectorDragStressTests.'+self._testMethodName],
            cwd=Path(__file__).resolve().parents[1],env=dict(os.environ,QT_QPA_PLATFORM='windows'),
            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=50)
        self.assertEqual(child.returncode,0,child.stdout+child.stderr)
        return True

    def tearDown(self):
        if self.child:return
        self.assertEqual(cmd.get_pdbstr('stress_rec or stress_lig'),self.source)
        self.owner._cancel_on_destroy();self.owner.clear_all_workspaces()
        self.owner.close();self.owner.deleteLater();self.events(.02)
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        self.settings_patch.stop();self.temp.cleanup()

    def events(self,seconds=0.):
        end=monotonic()+seconds
        while True:
            self.app.processEvents()
            if monotonic()>=end:return
            sleep(.002)

    def wait(self):
        end=monotonic()+20
        while self.graph._layout_job_key is not None:
            self.assertLess(monotonic(),end);self.events(.002)
        self.events(.03)

    def view(self,expanded=False,scale=.35):
        if expanded:
            self.graph.enlarge_diagram();self.events(.04)
            view=self.graph._expanded_dialog.diagram_view;view.mode='manual'
        else:view=self.graph.view;self.graph._manual_zoom=True
        view.resetTransform();view.scale(scale,scale);view.centerOn(self.graph.scene.sceneRect().center())
        return view

    def send(self,view,kind,point):
        point=QtCore.QPointF(point)
        button=QtCore.Qt.NoButton if kind==QtCore.QEvent.MouseMove else QtCore.Qt.LeftButton
        buttons=QtCore.Qt.NoButton if kind==QtCore.QEvent.MouseButtonRelease else QtCore.Qt.LeftButton
        event=QtGui.QMouseEvent(kind,point,QtCore.QPointF(view.viewport().mapToGlobal(point.toPoint())),
                               button,buttons,QtCore.Qt.NoModifier)
        self.app.sendEvent(view.viewport(),event)

    def target(self,view,key=None,offset=(0,0),bond=False):
        node=next(n for n in self.graph._peptide_plan['fragments'] if n['occurrence']==key) if key else next(
            n for n in self.graph._peptide_plan['fragments'] if n['role']=='receptor')
        key=node['occurrence']
        if bond:
            item=next(c for c in self.graph.fragment_groups[key].childItems() if hasattr(c,'start') and hasattr(c,'end'))
            scene=item.mapToScene((item.start+item.end)/2)
        else:scene=self.atom(key).scenePos()
        return key,QtCore.QPointF(view.mapFromScene(scene))+QtCore.QPointF(*offset)

    def atom(self,key):
        return next(item for (occ,_),item in self.graph.atom_items.items() if occ==key)

    def begin(self,view,key=None,offset=(0,0),bond=False,step=(16,9)):
        key,start=self.target(view,key,offset,bond)
        before=QtCore.QPointF(self.atom(key).scenePos())
        self.send(view,QtCore.QEvent.MouseButtonPress,start)
        end=start+QtCore.QPointF(*step);self.send(view,QtCore.QEvent.MouseMove,end)
        self.assertIsNotNone(self.graph._fragment_drag,(offset,bond,self.graph.hint.text()))
        self.assertEqual(self.graph._fragment_drag['group'].occurrence,key)
        self.assertGreater((self.atom(key).scenePos()-before).manhattanLength(),.5)
        return key,end

    def test_active_inspector_timers_cannot_cancel_main_or_expanded_held_pen(self):
        if self.native_child():return
        self.assertTrue(self.owner.display_timer.isActive());self.assertTrue(self.owner.source_timer.isActive())
        for expanded in (False,True):
            view=self.view(expanded)
            ticks=[];display=lambda:ticks.append('display');source=lambda:ticks.append('source')
            self.owner.display_timer.timeout.connect(display);self.owner.source_timer.timeout.connect(source)
            old=len(self.graph._editor.undo_stack)
            key,end=self.begin(view);preview=QtCore.QPointF(self.atom(key).scenePos())
            self.events(3.6)
            self.assertIn('display',ticks);self.assertIn('source',ticks)
            self.assertIsNotNone(self.graph._fragment_drag)
            self.send(view,QtCore.QEvent.MouseButtonRelease,end);self.events(.02)
            self.assertLess((self.atom(key).scenePos()-preview).manhattanLength(),.05)
            self.assertEqual(len(self.graph._editor.undo_stack),old+1)
            self.owner.display_timer.timeout.disconnect(display);self.owner.source_timer.timeout.disconnect(source)

    def test_thirty_rapid_pens_each_preserve_their_last_preview_and_commit_once(self):
        if self.native_child():return
        for expanded in (False,True):
            view=self.view(expanded);editor=self.graph._editor
            expected=[];committed=[];old_history=len(editor.undo_stack);original=editor.move
            key,_=self.target(view);atom_id=self.atom(key).atom['id']
            def observe(*args,**kwargs):
                result=original(*args,**kwargs)
                node=next(n for n in editor.plan['fragments'] if n['occurrence']==key)
                committed.append(tuple(node['positions'][atom_id]));return result
            with patch.object(editor,'move',new=observe):
                for i in range(30):
                    key,end=self.begin(view,key=key,step=(16,9) if i%2==0 else (-16,-9))
                    point=self.atom(key).scenePos();expected.append((point.x(),point.y()))
                    self.send(view,QtCore.QEvent.MouseButtonRelease,end)
                self.events(.04)
            self.assertEqual(len(committed),30)
            self.assertEqual(len(editor.undo_stack),min(40,old_history+30))
            for preview,final in zip(expected,committed):
                self.assertLess(sum(abs(a-b) for a,b in zip(preview,final)),.05)

    def test_low_zoom_offset_atom_and_bond_pick_cannot_open_contact_detail(self):
        if self.native_child():return
        self.graph.set_diagram_style('classic');self.wait()
        for expanded in (False,True):
            for scale in (.2,.35,.5):
                view=self.view(expanded,scale)
                for offset in (3,5,7):
                    for bond in (False,True):
                        key,end=self.begin(view,offset=(offset,0),bond=bond,
                            step=(16,9) if bond else (-16,-9))
                        preview=QtCore.QPointF(self.atom(key).scenePos())
                        self.assertIsNone(self.graph._peptide_detail_index)
                        self.send(view,QtCore.QEvent.MouseButtonRelease,end);self.events(.015)
                        self.assertLess((self.atom(key).scenePos()-preview).manhattanLength(),.05)
                        self.assertIsNone(self.graph._peptide_detail_index)

    def test_echo_resize_outside_release_preserve_edit_but_filter_or_source_cancel(self):
        if self.native_child():return
        view=self.view();self.graph.select_source(0,as_pair=True)
        key,end=self.begin(view)
        self.graph.set_rows(self.result,list(self.graph.visible_indices))
        self.graph.select_source(0,as_pair=True);self.graph.set_theme(self.graph.theme)
        self.assertIsNotNone(self.graph._fragment_drag)
        self.owner.resize(1120,1010);self.events(.04)
        self.assertIsNotNone(self.graph._fragment_drag)
        end=QtCore.QPointF(-25,view.viewport().height()+25)
        self.send(view,QtCore.QEvent.MouseMove,end)
        preview=QtCore.QPointF(self.atom(key).scenePos())
        self.send(view,QtCore.QEvent.MouseButtonRelease,end);self.events(.03)
        self.assertLess((self.atom(key).scenePos()-preview).manhattanLength(),.05)
        saved=deepcopy(self.graph._editor.snapshot())
        self.owner.save_project_file(Path(self.temp.name)/'stress.iiproj')
        self.assertTrue(self.graph.export_image(Path(self.temp.name)/'stress.svg'))
        self.assertEqual(self.graph._editor.snapshot(),saved)
        for action in ('filter','source'):
            key,end=self.begin(view)
            editor=self.graph._editor;before=len(editor.undo_stack)
            if action=='filter':self.graph.set_rows(self.owner.result,[])
            else:
                other=bridge.run_analysis('model stress_rec','model stress_lig',name='ia_new_stress')
                self.owner._commit_result(other)
            self.assertIsNone(self.graph._fragment_drag)
            self.send(view,QtCore.QEvent.MouseButtonRelease,end);self.wait()
            self.assertEqual(len(editor.undo_stack),before)
            if action=='filter':
                self.graph.set_rows(self.owner.result,list(range(len(self.owner.result['interactions']))));self.wait()


if __name__=='__main__':unittest.main()
