"""Independent free-edit persistence, clean export and focus-event regressions."""
from copy import deepcopy
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic,sleep
import unittest
from unittest.mock import patch

from interaction_inspector.diagram_edit import DiagramEditor
from tests.test_diagram_edit import drawing


class FreeEditReplayTests(unittest.TestCase):
    def test_overlapping_residues_survive_json_history_and_do_not_change_evidence(self):
        base=drawing();original=deepcopy(base)
        editor=DiagramEditor(base)
        moved=editor.move('receptor:R',-300.,0.)
        self.assertEqual(moved['fragments'][0]['positions']['L:O'],moved['fragments'][1]['positions']['R:O'])
        editor.toggle_lock('receptor:R')
        replay=DiagramEditor(base,json.loads(json.dumps(editor.snapshot())))
        self.assertEqual(replay.plan,editor.plan)
        self.assertIn('receptor:R',replay.locked)
        editor.undo();editor.undo();self.assertFalse(editor.offsets)
        editor.redo();self.assertEqual(editor.plan['fragments'][1]['positions']['R:O'],(100.,150.))
        self.assertEqual(editor.plan['contacts'][0]['row'],original['contacts'][0]['row'])
        self.assertEqual(base,original)

    def test_outside_pointer_is_constrained_to_canvas_without_reverting_to_origin(self):
        editor=DiagramEditor(drawing())
        moved=editor.move('receptor:R',-10000.,-10000.)
        node=moved['fragments'][1]
        self.assertNotEqual(node['positions']['R:O'],(400.,150.))
        for box in (node['bounds'],node['title']['bounds']):
            x,y,w,h=box
            self.assertGreaterEqual(x,0);self.assertGreaterEqual(y,0)
            self.assertLessEqual(x+w,moved['width']);self.assertLessEqual(y+h,moved['height'])
        replay=DiagramEditor(drawing(),json.loads(json.dumps(editor.snapshot())))
        self.assertEqual(replay.plan,moved)


os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol import cmd
    from interaction_inspector.qt_compat import QtCore,QtGui,QtWidgets,import_qt_submodule
    QtSvg=import_qt_submodule('QtSvg');QtTest=import_qt_submodule('QtTest')
    from interaction_inspector import bridge,ui
    from interaction_inspector.structure_guard import check_signature
except ImportError:
    QtWidgets=None


def positions(plan):
    return sorted((node['role'],tuple(sorted((a['name'],a['elem'],tuple(node['positions'][a['id']]))
                     for a in node['fragment']['atoms']))) for node in plan['fragments'])


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class FreeEditNativeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_class=QtCore.QSettings

    def setUp(self):
        for result in list(bridge._RESULTS.values()):bridge.clear_result(result)
        cmd.reinitialize()
        cmd.fab('AVDKLY','free_rec',chain='A');cmd.fragment('benzene','free_lig')
        center=cmd.get_atom_coords('free_rec and resi 3 and name CA')
        cmd.translate([center[0],center[1],center[2]+3.5],'free_lig')
        self.temp=TemporaryDirectory()
        self.settings=self.settings_class(str(Path(self.temp.name)/'settings.ini'),self.settings_class.IniFormat)
        self.settings_patch=patch.object(QtCore,'QSettings',return_value=self.settings);self.settings_patch.start()
        self.owner=ui.Inspector();self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(900,1000);self.owner.show()
        self.result=bridge.run_analysis('model free_rec','model free_lig')
        self.owner._commit_result(self.result)
        self.graph=self.owner.ligand_diagram;self.owner.tabs.setCurrentWidget(self.graph)
        self.wait()
        self.graph.set_stable_layout(True);self.graph.set_editing(True);self.wait()
        for name in ('display_timer','source_timer','debounce','reflow'):getattr(self.owner,name).stop()

    def wait(self):
        end=monotonic()+20
        while self.graph._layout_job_key is not None:
            self.assertLess(monotonic(),end,'Native drawing timed out')
            self.app.processEvents();sleep(.001)
        for _ in range(5):self.app.processEvents()

    def tearDown(self):
        self.owner._cancel_on_destroy();self.owner.clear_all_workspaces()
        self.owner.close();self.owner.deleteLater();self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        self.settings_patch.stop();self.temp.cleanup()

    def overlap(self):
        first,second=self.graph._peptide_plan['fragments'][:2]
        delta=[second['center'][i]-first['center'][i] for i in (0,1)]
        self.assertTrue(self.graph.move_fragment(first['occurrence'],*delta))
        self.wait()
        moved=next(n for n in self.graph._peptide_plan['fragments'] if n['occurrence']==first['occurrence'])
        x,y,w,h=moved['bounds'];a,b,c,d=second['bounds']
        self.assertGreater(min(x+w,a+c)-max(x,a),0)
        self.assertGreater(min(y+h,b+d)-max(y,b),0)
        self.graph.toggle_fragment_lock();self.wait()
        return first['occurrence']

    def svg_image(self,data):
        renderer=QtSvg.QSvgRenderer(QtCore.QByteArray(data.encode('utf-8') if isinstance(data,str) else data))
        self.assertTrue(renderer.isValid())
        image=QtGui.QImage(renderer.defaultSize(),QtGui.QImage.Format_ARGB32_Premultiplied)
        image.fill(QtCore.Qt.transparent);painter=QtGui.QPainter(image)
        renderer.render(painter);painter.end()
        return image

    def native_child(self,name):
        if os.name!='nt' or QtWidgets.QApplication.platformName()=='windows':return False
        # The existing Windows offscreen font engine can position baseline
        # label bounds near (100000,100000), so its outline clamp legitimately
        # rejects every move. Exercise the native Windows font backend in an
        # isolated hidden interpreter, as the existing SVG regression does.
        child=subprocess.run([sys.executable,'-m','unittest',
            'tests.test_free_edit2112.FreeEditNativeTests.'+name],
            cwd=Path(__file__).resolve().parents[1],env=dict(os.environ,QT_QPA_PLATFORM='windows'),
            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=35)
        self.assertEqual(child.returncode,0,child.stdout+child.stderr)
        return True

    def test_overlap_project_replays_after_sources_are_removed_and_exports_have_no_editor_marks(self):
        if self.native_child('test_overlap_project_replays_after_sources_are_removed_and_exports_have_no_editor_marks'):return
        source=cmd.get_pdbstr('free_rec or free_lig')
        frozen=deepcopy(self.result['chemical_structure'])
        key=self.overlap();expected=positions(self.graph._peptide_plan)
        self.graph.fragment_groups[key].setSelected(True)
        out=Path(self.temp.name)
        self.assertTrue(self.graph.export_image(out/'editing.png'))
        self.assertTrue(self.graph.export_image(out/'editing.svg'))
        self.graph.set_editing(False);self.wait()
        self.assertTrue(self.graph.export_image(out/'clean.png'))
        self.assertTrue(self.graph.export_image(out/'clean.svg'))
        self.assertEqual(QtGui.QImage(str(out/'editing.png')),QtGui.QImage(str(out/'clean.png')))
        self.assertEqual(self.svg_image((out/'editing.svg').read_bytes()),self.svg_image((out/'clean.svg').read_bytes()))
        self.owner.save_project_file(out/'overlap.iiproj')
        pages=self.owner.export_report_file(out/'overlap.html')
        self.assertEqual(len(pages),1)
        clean_svg=self.owner._report_svg(self.graph)
        self.assertEqual(self.svg_image(pages[0]['svg']),self.svg_image(clean_svg))
        self.assertEqual(self.result['chemical_structure'],frozen)
        self.assertEqual(cmd.get_pdbstr('free_rec or free_lig'),source)
        self.owner.clear_all_workspaces();cmd.delete('free_rec');cmd.delete('free_lig')
        loaded=self.owner.load_project_file(out/'overlap.iiproj');self.wait()
        self.assertEqual(len(loaded),1)
        self.assertEqual(positions(self.graph._peptide_plan),expected)
        self.assertTrue(self.graph._editor.locked)
        self.assertTrue(check_signature(bridge.result_guard(loaded[0]))[0])
        self.assertFalse({'free_rec','free_lig'} & set(cmd.get_names('objects')))
        mapping=loaded[0]['project_origin']['atom_map']
        current={a['id']:a for a in loaded[0]['chemical_structure']['atoms']}
        for old in frozen['atoms']:
            self.assertEqual(current[mapping[old['id']]]['coord'],old['coord'])

    def test_window_deactivation_and_unexpected_ungrab_commit_one_last_position(self):
        if self.native_child('test_window_deactivation_and_unexpected_ungrab_commit_one_last_position'):return
        node=self.graph._peptide_plan['fragments'][0]
        key=node['occurrence'];group=self.graph.fragment_groups[key]
        before=positions(self.graph._peptide_plan)
        self.assertTrue(self.graph.begin_fragment_drag(group))
        group._dragging=True;group.setPos(6.,4.)
        self.graph.preview_fragment_move(group,6.,4.)
        self.app.sendEvent(self.graph.view,QtCore.QEvent(QtCore.QEvent.WindowDeactivate))
        self.assertIsNotNone(self.graph._fragment_drag)
        self.graph.scene.sendEvent(group,QtCore.QEvent(QtCore.QEvent.UngrabMouse))
        self.wait()
        self.assertIsNone(self.graph._fragment_drag)
        self.assertNotEqual(positions(self.graph._peptide_plan),before)
        self.assertEqual(len(self.graph._editor.undo_stack),1)
        QtTest.QTest.mouseRelease(self.graph.view.viewport(),QtCore.Qt.LeftButton)
        self.wait()
        self.assertEqual(len(self.graph._editor.undo_stack),1)


if __name__=='__main__':unittest.main()
