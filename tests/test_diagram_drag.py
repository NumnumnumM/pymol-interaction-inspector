"""A held mouse must move chemical endpoints before release, without edits."""
from copy import deepcopy
from importlib import import_module
import time
import unittest
from unittest.mock import patch

from interaction_inspector.diagram_edit import DiagramEditor, FragmentDragPreview
from tests.test_diagram_edit import drawing


class DragGeometryTests(unittest.TestCase):
    def test_preview_warps_only_connected_paths_without_routing_or_mutation(self):
        editor=DiagramEditor(drawing());before=deepcopy(editor.plan)
        preview=FragmentDragPreview(editor.plan,'receptor:R')
        with patch('interaction_inspector.diagram_edit._reroute',side_effect=AssertionError('routing during drag')):
            for delta in (5.,20.,40.):
                value=preview.geometry(0.,delta)
                contact=value['contacts'][0]
                self.assertEqual(contact['points'][0],(100.,150.))
                self.assertEqual(contact['points'][-1],(400.,150.+delta))
                self.assertEqual(contact['label'],(250.,150.+delta/2))
                self.assertTrue(value['valid'])
        self.assertEqual(editor.plan,before)
        self.assertFalse(editor.offsets);self.assertFalse(editor.undo_stack)

    def test_preview_flags_collision_and_keeps_number_leader_attached(self):
        base=drawing();contact=base['contacts'][0]
        contact.update(number_offset=True,number_leader=[(250.,150.),(250.,180.)],label=(250.,180.))
        preview=FragmentDragPreview(base,'receptor:R')
        value=preview.geometry(-300.,0.)
        self.assertTrue(value['valid'])
        self.assertGreater(value['overlap']['count'],0)
        self.assertIn('仍可放置',value['warning'])
        self.assertEqual(value['contacts'][0]['number_leader'],[(100.,150.),(100.,180.)])
        self.assertEqual(value['contacts'][0]['label'],(100.,180.))
        self.assertEqual(base['contacts'][0]['points'][-1],(400.,150.))


try:
    from pymol.Qt import QtCore,QtGui,QtWidgets
    QtTest=import_module(QtCore.__name__.split('.')[0]+'.QtTest')
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.theme import PluginTheme
    from tests.test_peptide_model import fixture
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native Qt runtime required')
class LiveDragTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def native_child(self):
        import os
        from pathlib import Path
        import subprocess
        import sys
        if os.name!='nt' or self.app.platformName()=='windows':return False
        # Windows' offscreen font engine can return label bounds around the
        # (100000,100000) missing-glyph sentinel. Exercise actual glyph/page
        # constraints in a fresh native Windows interpreter, preserving all
        # held-mouse and boundary assertions instead of changing the product.
        child_code='''
import sys,unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from interaction_inspector.qt_compat import QtCore,QtWidgets
app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
class Privacy(QtCore.QObject):
    def eventFilter(self,obj,event):
        if event.type()==QtCore.QEvent.Polish and isinstance(obj,QtWidgets.QWidget) and obj.isWindow():
            obj.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        return False
privacy=Privacy();app.installEventFilter(privacy)
with TemporaryDirectory() as temp:
    kind=QtCore.QSettings
    settings=kind(str(Path(temp)/'settings.ini'),kind.IniFormat)
    with patch.object(QtCore,'QSettings',return_value=settings):
        suite=unittest.defaultTestLoader.loadTestsFromName(sys.argv[1])
        result=unittest.TextTestRunner(verbosity=2).run(suite)
sys.exit(not result.wasSuccessful())
'''
        name='tests.test_diagram_drag.LiveDragTests.'+self._testMethodName
        child=subprocess.run([sys.executable,'-c',child_code,name],
            cwd=Path(__file__).resolve().parents[1],env=dict(os.environ,QT_QPA_PLATFORM='windows'),
            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=40)
        self.assertEqual(child.returncode,0,child.stdout+child.stderr)
        return True

    def pump(self):
        for _ in range(5):self.app.processEvents();time.sleep(.001)

    def widget(self):
        structure,rows=fixture()
        result=dict(chemical_structure=structure,interactions=rows,parameters={},name='synthetic')
        owner=LigandDiagram();owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        owner.resize(1100,1000);owner.set_theme(PluginTheme('#333333'));owner.show()
        owner.set_rows(result,list(range(len(rows))));owner.set_stable_layout(True);owner.set_editing(True)
        self.addCleanup(owner.deleteLater);self.addCleanup(owner.close);self.pump()
        return owner,result

    def held_drag(self,owner,delta=(0.,6.),view=None):
        view=view or owner.view
        node=next(n for n in owner._peptide_plan['fragments'] if n['role']=='receptor')
        key=node['occurrence'];group=owner.fragment_groups[key]
        atom=next(item for (occ,_),item in owner.atom_items.items() if occ==key)
        start=view.mapFromScene(atom.scenePos())
        end=view.mapFromScene(atom.scenePos()+QtCore.QPointF(*delta))
        QtTest.QTest.mousePress(view.viewport(),QtCore.Qt.LeftButton,pos=start)
        event=QtGui.QMouseEvent(QtCore.QEvent.MouseMove,QtCore.QPointF(end),QtCore.Qt.NoButton,
                               QtCore.Qt.LeftButton,QtCore.Qt.NoModifier)
        self.app.sendEvent(view.viewport(),event)
        self.assertIsNotNone(owner._fragment_drag)
        self.assertIs(owner._fragment_drag['group'],group)
        return key,group,end

    def release(self,view,end):
        QtTest.QTest.mouseRelease(view.viewport(),QtCore.Qt.LeftButton,pos=end);self.pump()

    def test_mouse_held_endpoint_and_number_follow_before_single_commit(self):
        if self.native_child():return
        owner,result=self.widget();original=deepcopy(result)
        before=deepcopy(owner._peptide_plan)
        key,group,end=self.held_drag(owner)
        dx,dy=group.pos().x(),group.pos().y()
        self.assertGreater(abs(dx)+abs(dy),.5)
        affected=owner._fragment_drag['preview'].geometry(dx,dy)['contacts']
        for contact in affected:
            edge=owner._fragment_drag['edges'][contact['index']]
            path=edge.path();first,last=path.pointAtPercent(0),path.pointAtPercent(1)
            self.assertAlmostEqual(first.x(),contact['points'][0][0]);self.assertAlmostEqual(first.y(),contact['points'][0][1])
            self.assertAlmostEqual(last.x(),contact['points'][-1][0]);self.assertAlmostEqual(last.y(),contact['points'][-1][1])
            label=next(label for label in edge.labels if label.mode=='number')
            self.assertEqual((label.pos().x(),label.pos().y()),contact['label'])
        self.assertEqual(owner._peptide_plan,before)
        self.assertFalse(owner._editor.undo_stack);self.assertFalse(owner._editor.offsets)
        self.release(owner.view,end)
        self.assertEqual(len(owner._editor.undo_stack),1,owner.hint.text())
        self.assertIn(key,owner._editor.offsets)
        owner.undo_layout();self.assertFalse(owner._editor.offsets)
        owner.redo_layout();self.assertIn(key,owner._editor.offsets)
        self.assertEqual(result,original)

    def test_escape_and_hide_cancel_without_history_or_detached_paths(self):
        if self.native_child():return
        for cancel in ('escape','hide'):
            with self.subTest(cancel=cancel):
                owner,_=self.widget();before=deepcopy(owner._peptide_plan)
                key,group,end=self.held_drag(owner)
                if cancel=='escape':QtTest.QTest.keyClick(owner.view,QtCore.Qt.Key_Escape)
                else:owner.hide()
                self.assertIsNone(owner._fragment_drag)
                self.assertEqual(group.pos(),QtCore.QPointF())
                self.release(owner.view,end)
                self.assertFalse(owner._editor.undo_stack);self.assertEqual(owner._peptide_plan,before)
                for contact in before['contacts']:
                    edge=next(e for es in owner.pair_edges.values() for e in es if e.index==contact['index'])
                    self.assertEqual(edge.path().pointAtPercent(1),QtCore.QPointF(*contact['points'][-1]))

    def test_independent_view_tracks_held_drag_and_close_cancels(self):
        if self.native_child():return
        owner,_=self.widget();owner.enlarge_diagram();dialog=owner._expanded_dialog
        self.addCleanup(dialog.close);self.pump()
        _key,group,end=self.held_drag(owner,view=dialog.diagram_view)
        contact=owner._fragment_drag['preview'].geometry(group.pos().x(),group.pos().y())['contacts'][0]
        edge=owner._fragment_drag['edges'][contact['index']]
        self.assertEqual(edge.path().pointAtPercent(1),QtCore.QPointF(*contact['points'][-1]))
        dialog.close();self.assertIsNone(owner._fragment_drag)
        self.release(dialog.diagram_view,end)
        self.assertFalse(owner._editor.undo_stack)

    def test_filter_lock_reset_and_export_cancel_preview_cleanly(self):
        if self.native_child():return
        from tempfile import TemporaryDirectory
        from pathlib import Path
        for action in ('filter','lock','reset','export'):
            with self.subTest(action=action):
                owner,result=self.widget();key,group,end=self.held_drag(owner)
                if action=='filter':owner.set_rows(result,[0])
                elif action=='lock':owner.toggle_fragment_lock()
                elif action=='reset':owner.reset_layout()
                else:
                    with TemporaryDirectory() as temp:owner.export_image(Path(temp)/'cancel.svg')
                self.assertIsNone(owner._fragment_drag)
                self.release(owner.view,end)
                self.assertFalse(owner._editor.offsets)
                if action=='lock':self.assertIn(key,owner._editor.locked)
                elif action=='reset':self.assertFalse(owner._editor.locked)

    def test_overlapping_held_position_is_amber_and_commits_without_rebound(self):
        if self.native_child():return
        owner,_=self.widget();before=deepcopy(owner._peptide_plan)
        receptor=next(n for n in before['fragments'] if n['role']=='receptor')
        ligand=next(n for n in before['fragments'] if n['role']=='ligand')
        delta=(ligand['center'][0]-receptor['center'][0],ligand['center'][1]-receptor['center'][1])
        key,group,end=self.held_drag(owner,delta)
        actual=(group.pos().x(),group.pos().y())
        self.assertFalse(group._invalid_preview)
        self.assertTrue(group._overlap_preview)
        self.assertIn('重叠仅提示',owner.hint.text())
        self.release(owner.view,end)
        self.assertIsNone(owner._fragment_drag)
        self.assertEqual(len(owner._editor.undo_stack),1)
        self.assertIn(key,owner._editor.offsets)
        self.assertEqual(tuple(owner._editor.offsets[key]),actual)
        node=next(n for n in owner._peptide_plan['fragments'] if n['occurrence']==key)
        old=next(n for n in before['fragments'] if n['occurrence']==key)
        for atom,point in node['positions'].items():
            self.assertEqual(tuple(point),(old['positions'][atom][0]+actual[0],old['positions'][atom][1]+actual[1]))
        self.assertIn('重叠仅提示',owner.hint.text())

    def test_held_drag_clamps_at_each_page_edge_and_release_keeps_that_position(self):
        if self.native_child():return
        for delta in ((-10000.,0.),(10000.,0.),(0.,-10000.),(0.,10000.)):
            with self.subTest(delta=delta):
                owner,_=self.widget();page=QtCore.QRectF(owner.scene.sceneRect())
                key,group,end=self.held_drag(owner,delta)
                actual=(group.pos().x(),group.pos().y())
                self.assertTrue(owner._fragment_drag['geometry']['clamped'])
                self.assertIn('已到画布边界',owner.hint.text())
                self.assertTrue(page.adjusted(-.01,-.01,.01,.01).contains(group.mapToScene(group.shape()).boundingRect()))
                self.assertFalse(owner._editor.undo_stack)
                for contact in owner._fragment_drag['geometry']['contacts']:
                    if contact.get('number_leader'):
                        edge=owner._fragment_drag['edges'][contact['index']]
                        self.assertTrue(edge.number_leader.isVisible())
                        self.assertEqual(edge.number_leader.path().pointAtPercent(0),QtCore.QPointF(*contact['number_leader'][0]))
                        self.assertEqual(edge.number_leader.path().pointAtPercent(1),QtCore.QPointF(*contact['number_leader'][-1]))
                self.release(owner.view,end)
                self.assertEqual(len(owner._editor.undo_stack),1,owner.hint.text())
                self.assertEqual(tuple(owner._editor.offsets[key]),actual)
                self.assertEqual(owner.scene.sceneRect(),page)

    def test_edit_page_padding_is_view_only_and_group_empty_corners_do_not_capture(self):
        if self.native_child():return
        owner,_=self.widget();page=QtCore.QRectF(owner.scene.sceneRect())
        self.assertTrue(owner.view.sceneRect().contains(page))
        self.assertGreater(owner.view.sceneRect().width(),page.width())
        owner.enlarge_diagram();dialog=owner._expanded_dialog
        self.addCleanup(dialog.close);self.pump()
        self.assertEqual(dialog.diagram_view.sceneRect(),owner.view.sceneRect())
        for group in owner.fragment_groups.values():
            self.assertFalse(group.shape().isEmpty())
            box=group.boundingRect()
            probes=[QtCore.QPointF(box.left()+box.width()*x,box.top()+box.height()*y)
                    for x,y in ((.05,.05),(.95,.05),(.05,.95),(.95,.95),(.5,.5))]
            if any(not group.shape().contains(p) for p in probes):break
        else:self.fail('Every empty fragment corner still captures a mouse hit')
        owner.set_editing(False);self.pump()
        self.assertEqual(owner.view.sceneRect(),page)
        self.assertEqual(dialog.diagram_view.sceneRect(),page)
        self.assertEqual(owner.scene.sceneRect(),page)

    def test_scene_render_omits_selected_fragment_halo(self):
        if self.native_child():return
        owner,_=self.widget();group=next(iter(owner.fragment_groups.values()))
        def image(canonical=False):
            page=owner.scene.sceneRect()
            out=QtGui.QImage(round(page.width()),round(page.height()),QtGui.QImage.Format_ARGB32_Premultiplied)
            out.fill(QtGui.QColor(owner.theme.values['base']))
            painter=QtGui.QPainter(out)
            (owner.render_figure if canonical else owner.scene.render)(painter);painter.end()
            return out
        baseline=image();group.setSelected(True);owner._selected_fragment=group.occurrence
        self.assertEqual(image(),baseline)
        group.setZValue(6)
        edge=next(edge for edges in owner.pair_edges.values() for edge in edges)
        owner._selected_index=edge.index;edge.hovered=True;owner._update_highlights()
        self.assertEqual(image(canonical=True),baseline)
        self.assertEqual(group.zValue(),6)
        self.assertEqual(owner._selected_index,edge.index)
        self.assertTrue(edge.hovered)

    def test_source_switch_discards_held_preview_and_pending_release(self):
        if self.native_child():return
        import json
        owner,result=self.widget();key,group,end=self.held_drag(owner)
        latest=json.loads(json.dumps(result).replace('complex','replacement'))
        owner.set_rows(latest,list(range(len(latest['interactions']))))
        self.release(owner.view,end)
        self.assertIsNone(owner._fragment_drag)
        self.assertIs(owner.result,latest)
        self.assertFalse(owner._editor.undo_stack);self.assertFalse(owner._editor.offsets)
        self.assertTrue(all('replacement' in atom_id for node in owner._peptide_plan['fragments']
                            for atom_id in node['positions']))


if __name__=='__main__':unittest.main()
