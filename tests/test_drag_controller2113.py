"""Screen-space picking and long/rapid real Qt gestures, not atom-center only."""
from copy import deepcopy
from importlib import import_module
import time
import unittest

try:
    from pymol.Qt import QtCore,QtGui,QtWidgets
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.theme import PluginTheme
    from tests.test_peptide_model import fixture
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native Qt runtime required')
class DragControllerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def pump(self):
        for _ in range(5):self.app.processEvents();time.sleep(.001)

    def widget(self):
        structure,rows=fixture()
        result=dict(chemical_structure=structure,interactions=rows,parameters={},name='gestures')
        graph=LigandDiagram();graph.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        graph.resize(1000,900);graph.set_theme(PluginTheme('#333333'));graph.show()
        graph.set_rows(result,list(range(len(rows))));graph.set_stable_layout(True);graph.set_editing(True)
        self.addCleanup(graph.deleteLater);self.addCleanup(graph.close);self.pump()
        return graph,result

    def send(self,view,kind,point,buttons=QtCore.Qt.LeftButton if QtWidgets else 0):
        p=QtCore.QPointF(point);vp=view.viewport()
        global_p=QtCore.QPointF(vp.mapToGlobal(p.toPoint()))
        window_p=QtCore.QPointF(vp.mapTo(vp.window(),p.toPoint()))
        button=QtCore.Qt.NoButton if kind==QtCore.QEvent.MouseMove else QtCore.Qt.LeftButton
        event=QtGui.QMouseEvent(kind,p,window_p,global_p,button,buttons,QtCore.Qt.NoModifier)
        self.app.sendEvent(vp,event)

    def point(self,graph,view=None):
        view=view or graph.view
        node=next(n for n in graph._peptide_plan['fragments'] if n['role']=='receptor')
        key=node['occurrence']
        atom=next(item for (occ,_),item in graph.atom_items.items() if occ==key)
        return key,view.mapFromScene(atom.scenePos())

    def test_state_reads_do_not_cancel_a_held_transaction(self):
        graph,_=self.widget();key,start=self.point(graph)
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,start)
        self.send(graph.view,QtCore.QEvent.MouseMove,start+QtCore.QPoint(12,7))
        self.assertIsNotNone(graph._fragment_drag)
        state=graph.view_state()
        self.assertIsNotNone(graph._fragment_drag,'periodic workspace read cancelled a live gesture')
        self.assertFalse(next(iter(state['layout_editor'].values()))['offsets'])
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,start+QtCore.QPoint(12,7),QtCore.Qt.NoButton)
        self.pump()

    def test_release_is_committed_before_a_second_press_without_pumping(self):
        graph,_=self.widget();key,start=self.point(graph)
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,start)
        self.send(graph.view,QtCore.QEvent.MouseMove,start+QtCore.QPoint(10,4))
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,start+QtCore.QPoint(10,4),QtCore.Qt.NoButton)
        self.assertEqual(len(graph._editor.undo_stack),1,'release left an uncommitted timer transaction')
        second=start+QtCore.QPoint(10,4)
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,second)
        self.send(graph.view,QtCore.QEvent.MouseMove,second+QtCore.QPoint(9,3))
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,second+QtCore.QPoint(9,3),QtCore.Qt.NoButton)
        self.assertEqual(len(graph._editor.undo_stack),2)
        self.pump();self.assertIn(key,graph._editor.offsets)

    def test_low_zoom_pick_accepts_near_ink_but_not_large_empty_corners(self):
        graph,_=self.widget();view=graph.view
        graph._manual_zoom=True;graph._fit_timer.stop();view.resetTransform();view.scale(.2,.2)
        view.centerOn(graph.scene.sceneRect().center());self.pump()
        selected=None
        for key,group in graph.fragment_groups.items():
            shape=group.deviceTransform(view.viewportTransform()).map(group.shape())
            for item in group.childItems():
                center=view.mapFromScene(item.sceneBoundingRect().center())
                for offset in ((0,6),(6,0),(0,-6),(-6,0)):
                    point=center+QtCore.QPoint(*offset)
                    if not view.viewport().rect().contains(point):continue
                    if any(g.deviceTransform(view.viewportTransform()).map(g.shape()).contains(QtCore.QPointF(point))
                           for g in graph.fragment_groups.values()):continue
                    stroke=QtGui.QPainterPathStroker();stroke.setWidth(15.)
                    if stroke.createStroke(shape).contains(QtCore.QPointF(point)):
                        selected=key,point;break
                if selected:break
            if selected:break
        self.assertIsNotNone(selected)
        key,point=selected
        self.send(view,QtCore.QEvent.MouseButtonPress,point)
        self.assertIsNotNone(graph._fragment_drag,'6-DIP near-ink pick missed at 20% zoom')
        self.send(view,QtCore.QEvent.MouseMove,point+QtCore.QPoint(9,4))
        self.send(view,QtCore.QEvent.MouseButtonRelease,point+QtCore.QPoint(9,4),QtCore.Qt.NoButton)
        self.pump()

    def test_resize_same_source_refresh_and_rebuild_do_not_change_drag_anchor(self):
        graph,result=self.widget();key,start=self.point(graph)
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,start)
        end=start+QtCore.QPoint(19,11)
        self.send(graph.view,QtCore.QEvent.MouseMove,end)
        drag=graph._fragment_drag;group=drag['group'];delta=QtCore.QPointF(group.pos())
        scale=graph.view.transform().m11()
        graph.resize(1080,1050);graph.set_rows(result,list(range(len(result['interactions']))));graph._rebuild();self.pump()
        self.assertIs(graph._fragment_drag,drag);self.assertIs(graph.fragment_groups[key],group)
        self.assertAlmostEqual(graph.view.transform().m11(),scale)
        self.send(graph.view,QtCore.QEvent.MouseMove,end)
        self.assertLess((group.pos()-delta).manhattanLength(),1.e-7)
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,end,QtCore.Qt.NoButton)
        self.assertEqual(len(graph._editor.undo_stack),1)
        self.pump()

    def test_contact_number_over_an_atom_does_not_steal_editing_or_open_detail(self):
        graph,_=self.widget();key,start=self.point(graph)
        label=next(item for values in graph.number_items.values() for item in values if item.mode=='number')
        label.setPos(graph.view.mapToScene(start))
        self.assertEqual(graph.view.itemAt(start).data(0),'peptide_number')
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,start)
        self.assertTrue(graph.has_active_drag())
        self.send(graph.view,QtCore.QEvent.MouseMove,start+QtCore.QPoint(3,2))
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,start+QtCore.QPoint(3,2),QtCore.Qt.NoButton)
        self.assertEqual(len(graph._editor.undo_stack),1);self.pump()
        self.assertIsNone(graph._peptide_detail_index);self.assertIsNotNone(graph._editor)

    def test_locked_pick_and_empty_corner_do_not_move_another_fragment(self):
        graph,_=self.widget();key,start=self.point(graph)
        graph._selected_fragment=key;graph.toggle_fragment_lock();self.pump()
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,start)
        self.assertFalse(graph.has_active_drag());self.assertIn('锁定',graph.hint.text())
        self.send(graph.view,QtCore.QEvent.MouseMove,start+QtCore.QPoint(16,7))
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,start+QtCore.QPoint(16,7),QtCore.Qt.NoButton)
        self.assertFalse(graph._editor.offsets)
        self.assertIsNone(graph._pick_drag_fragment(graph.view,QtCore.QPoint(5,5)))

    def test_release_in_another_widget_commits_once(self):
        graph,_=self.widget();key,start=self.point(graph)
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,start)
        self.send(graph.view,QtCore.QEvent.MouseMove,start+QtCore.QPoint(12,5))
        other=QtWidgets.QWidget();other.setAttribute(QtCore.Qt.WA_DontShowOnScreen);other.resize(160,120);other.show()
        self.addCleanup(other.close)
        global_pos=graph.view.viewport().mapToGlobal(start+QtCore.QPoint(23,9))
        pos=QtCore.QPointF(other.mapFromGlobal(global_pos))
        event=QtGui.QMouseEvent(QtCore.QEvent.MouseButtonRelease,pos,pos,QtCore.QPointF(global_pos),
                               QtCore.Qt.LeftButton,QtCore.Qt.NoButton,QtCore.Qt.NoModifier)
        self.app.sendEvent(other,event)
        self.assertFalse(graph.has_active_drag());self.assertEqual(len(graph._editor.undo_stack),1)
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,start+QtCore.QPoint(23,9),QtCore.Qt.NoButton)
        self.pump();self.assertEqual(len(graph._editor.undo_stack),1)

    def test_immediate_snapshot_and_export_match_idle_redraw(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        graph,result=self.widget();original=deepcopy(result);key,start=self.point(graph)
        self.send(graph.view,QtCore.QEvent.MouseButtonPress,start)
        self.send(graph.view,QtCore.QEvent.MouseMove,start+QtCore.QPoint(15,6))
        self.send(graph.view,QtCore.QEvent.MouseButtonRelease,start+QtCore.QPoint(15,6),QtCore.Qt.NoButton)
        state=graph.view_state();self.assertIn(key,next(iter(state['layout_editor'].values()))['offsets'])
        with TemporaryDirectory() as temp:
            before=Path(temp)/'before.png';after=Path(temp)/'after.png'
            graph.export_image(before);self.pump();graph.export_image(after)
            self.assertEqual(QtGui.QImage(str(before)),QtGui.QImage(str(after)))
        self.assertEqual(result,original)

    def test_main_and_independent_drop_keep_both_cameras_after_idle_redraw(self):
        graph,_=self.widget();graph.enlarge_diagram();dialog=graph._expanded_dialog
        self.addCleanup(dialog.close);self.pump()
        for view in (graph.view,dialog.diagram_view):
            with self.subTest(view=type(view).__name__):
                # Simulate a previously panned auto-fit view, including its old
                # false/manual flag. A drop must preserve the actual camera.
                graph._manual_zoom=False;dialog.diagram_view.mode='all'
                view.centerOn(graph.scene.sceneRect().center()+QtCore.QPointF(35.,22.))
                key,start=self.point(graph,view)
                cameras=[(v,QtGui.QTransform(v.transform()),v.mapToScene(v.viewport().rect().center()))
                         for v in (graph.view,dialog.diagram_view)]
                self.send(view,QtCore.QEvent.MouseButtonPress,start)
                self.send(view,QtCore.QEvent.MouseMove,start+QtCore.QPoint(10,4))
                self.send(view,QtCore.QEvent.MouseButtonRelease,start+QtCore.QPoint(10,4),QtCore.Qt.NoButton)
                self.pump()
                for v,transform,center in cameras:
                    self.assertEqual(v.transform(),transform)
                    self.assertLess((v.mapToScene(v.viewport().rect().center())-center).manhattanLength(),2.)

    def test_native_boundary_extents_accept_glyph_padding_but_reject_invalid_renderer_metadata(self):
        from types import SimpleNamespace
        from interaction_inspector.diagram_edit import FragmentDragPreview
        graph,_=self.widget();key,_start=self.point(graph)
        preview=FragmentDragPreview(graph._peptide_plan,key)
        pure=QtCore.QRectF(*preview.bounds[0])
        for box in preview.bounds[1:]:pure=pure.united(QtCore.QRectF(*box))
        padded=pure.adjusted(-2.,-2.,2.,2.)
        path=QtGui.QPainterPath();path.addRect(padded)
        stub=SimpleNamespace(shape=lambda:path,mapToScene=lambda p:p)
        self.assertEqual(graph._native_drag_bounds(stub,preview),padded)
        huge=QtGui.QPainterPath();huge.addRect(pure.adjusted(0.,0.,graph.scene.width()*10.,graph.scene.height()*10.))
        stub.shape=lambda:huge
        self.assertIsNone(graph._native_drag_bounds(stub,preview))
        invalid=SimpleNamespace(boundingRect=lambda:QtCore.QRectF(float('nan'),0.,10.,10.))
        stub.mapToScene=lambda _p:invalid
        self.assertIsNone(graph._native_drag_bounds(stub,preview))


if __name__=='__main__':unittest.main()
