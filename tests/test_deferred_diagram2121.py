"""Hidden diagrams retain logical state without preempting analysis results."""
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

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore,QtWidgets
    from interaction_inspector.ligand_diagram import LigandDiagram
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.diagram_export import capture_diagram
    from tests.test_small_molecule_diagram import _fixture
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native Qt runtime required')
class DeferredDiagramTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def native(self):
        if os.name!='nt' or self.app.platformName()=='windows':return False
        child=subprocess.run([sys.executable,'-m','unittest',
            'tests.test_deferred_diagram2121.DeferredDiagramTests.'+self._testMethodName],
            cwd=Path(__file__).resolve().parents[1],env=dict(os.environ,QT_QPA_PLATFORM='windows'),
            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=35)
        self.assertEqual(child.returncode,0,child.stdout+child.stderr)
        return True

    def widget(self):
        graph=LigandDiagram();graph.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        graph.resize(950,850);graph.set_theme(PluginTheme('#333333'))
        self.addCleanup(graph.deleteLater);self.addCleanup(graph.close)
        return graph

    def pump(self,seconds=.04):
        until=monotonic()+seconds
        while monotonic()<until:self.app.processEvents();sleep(.001)

    def test_hidden_updates_restore_and_theme_never_start_a_layout(self):
        if self.native():return
        graph=self.widget();result=_fixture();original=deepcopy(result)
        with (patch.object(graph,'_build_peptide',side_effect=AssertionError('invisible layout')),
              patch.object(graph._layout_job,'request',side_effect=AssertionError('invisible worker'))):
            graph.set_rows(result,[0,1,2,3],defer=True)
            state=graph.view_state()
            graph.restore_view_state(state)
            graph.set_theme(PluginTheme('#444444'))
            if graph.ligand_selector.count()>1:
                graph.ligand_selector.setCurrentIndex((graph.ligand_selector.currentIndex()+1)%graph.ligand_selector.count())
            graph.set_rows(result,[0],defer=True)
            self.pump()
        self.assertTrue(graph._layout_pending);self.assertIsNone(graph._layout_job_key)
        self.assertFalse(graph.has_diagram());self.assertIsNone(graph._peptide_plan)
        self.assertEqual(result,original)

    def test_show_builds_only_latest_filter_once_and_default_stays_eager(self):
        if self.native():return
        graph=self.widget();result=_fixture()
        graph.set_rows(result,[0,1,2,3],defer=True)
        graph.set_rows(result,[1,3],defer=True)
        original=graph._build_peptide
        with patch.object(graph,'_build_peptide',wraps=original) as build:
            graph.show();self.pump();graph.ensure_layout();graph.ensure_layout()
            self.assertEqual(build.call_count,1)
        self.assertEqual([c['index'] for c in graph._peptide_plan['contacts']],[1,3])
        self.assertTrue(graph.has_diagram())
        eager=self.widget();eager.set_rows(result,[0,1,2,3])
        self.assertTrue(eager.has_diagram())

    def test_pending_source_cannot_export_old_scene_and_none_clears_immediately(self):
        if self.native():return
        graph=self.widget();result=_fixture();graph.set_rows(result,[0,1,2,3])
        other=json.loads(json.dumps(result).replace('demo','alternate'))
        graph.set_rows(other,[0,1,2,3],defer=True)
        self.assertTrue(graph.atom_items)  # Retained scene is explicitly unavailable.
        self.assertFalse(graph.has_diagram())
        with self.assertRaises(ValueError):capture_diagram(graph)
        with TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):graph.export_image(Path(directory)/'old.svg')
        graph.ensure_layout();self.assertIs(graph._rendered_result,other)
        graph.set_rows(None,[],defer=True)
        self.assertFalse(graph.atom_items);self.assertIsNone(graph._peptide_plan)
        self.assertFalse(graph._layout_pending);self.assertFalse(graph.has_diagram())

    def test_deferred_editor_and_camera_survive_state_reads_then_activation(self):
        if self.native():return
        graph=self.widget();result=_fixture();graph.set_rows(result,[0,1,2,3]);graph.show();self.pump()
        graph.set_stable_layout(True);graph.set_editing(True)
        key=next(n['occurrence'] for n in graph._editor.plan['fragments'] if n['role']=='receptor')
        self.assertTrue(graph.move_fragment(key,8.,4.));graph.toggle_fragment_lock();graph.zoom(1.3)
        state=graph.view_state();expected=deepcopy(graph._editor.snapshot())
        restored=self.widget();restored.set_rows(result,[0,1,2,3],defer=True);restored.restore_view_state(state)
        before=deepcopy(restored.view_state());self.pump();self.assertEqual(restored.view_state(),before)
        self.assertEqual(before['layout_editor'],state['layout_editor'])
        self.assertEqual(before['center'],state['center']);self.assertEqual(before['scale'],state['scale'])
        restored.show();self.pump()
        self.assertEqual(restored._editor.snapshot(),expected)
        self.assertAlmostEqual(restored.view.transform().m11(),state['scale'])
        self.assertIsNone(restored._pending_restore_camera)

    def test_deferred_single_detail_is_restored_without_building_overview_first(self):
        if self.native():return
        graph=self.widget();result=_fixture();graph.set_rows(result,[0,1,2,3])
        graph.select_source(1,as_pair=False);state=graph.view_state()
        restored=self.widget();restored.set_rows(result,[0,1,2,3],defer=True);restored.restore_view_state(state)
        self.assertEqual(restored.view_state()['detail'],1)
        self.assertIsNone(restored._peptide_plan)
        original=restored._build_peptide
        with patch.object(restored,'_build_peptide',wraps=original) as build:
            restored.ensure_layout();self.assertEqual(build.call_count,1)
        self.assertEqual([c['index'] for c in restored._peptide_plan['contacts']],[1])
        self.assertEqual(restored.current_target()[1],1)

    def test_old_running_layout_cannot_publish_over_new_deferred_source(self):
        if self.native():return
        graph=self.widget();graph.set_async_layout(True);result=_fixture()
        other=json.loads(json.dumps(result).replace('demo','other'))
        import interaction_inspector.ligand_diagram as module
        layout=module.layout_small_molecule
        def slow(*args,**kwargs):sleep(.07);return layout(*args,**kwargs)
        with patch.object(module,'layout_small_molecule',slow):
            graph.set_rows(result,[0,1,2,3])
            self.assertIsNotNone(graph._layout_job_key)
            graph.set_rows(other,[0],defer=True);self.pump(.18)
        self.assertTrue(graph._layout_pending);self.assertIsNone(graph._rendered_result)
        self.assertIsNone(graph._peptide_plan)
        graph.ensure_layout()
        until=monotonic()+3
        while graph._layout_job_key is not None and monotonic()<until:self.pump(.01)
        self.assertIs(graph._rendered_result,other)
        self.assertEqual([c['index'] for c in graph._peptide_plan['contacts']],[0])


if __name__=='__main__':unittest.main()
