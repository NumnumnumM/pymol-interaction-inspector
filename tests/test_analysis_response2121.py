"""Real Inspector click timing and stable export actions across analyses."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic, sleep
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge, structure_guard, ui
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class AnalysisResponseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        class HiddenWindows(QtCore.QObject):
            def eventFilter(self, obj, event):
                if event.type() == QtCore.QEvent.Polish and isinstance(obj, QtWidgets.QWidget) and obj.isWindow():
                    obj.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
                return False
        cls.hidden = HiddenWindows(); cls.app.installEventFilter(cls.hidden)

    @classmethod
    def tearDownClass(cls):
        cls.app.removeEventFilter(cls.hidden)

    def events(self, seconds=.025):
        end = monotonic()+seconds
        while True:
            self.app.processEvents()
            if monotonic() >= end: return
            sleep(.001)

    def wait(self, predicate, timeout=8.):
        end = monotonic()+timeout
        while predicate():
            self.assertLess(monotonic(), end, 'Inspector operation timed out')
            self.events(.002)

    def native(self):
        if not self.child: return False
        result = subprocess.run([sys.executable, '-m', 'unittest',
            'tests.test_analysis_response2121.AnalysisResponseTests.'+self._testMethodName],
            cwd=Path(__file__).resolve().parents[1], env=dict(os.environ, QT_QPA_PLATFORM='windows'),
            capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=40)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        return True

    def setUp(self):
        self.child = os.name == 'nt' and self.app.platformName() != 'windows'
        if self.child: return
        for value in list(bridge._RESULTS.values()): bridge.clear_result(value)
        cmd.reinitialize(); cmd.fab('AVDKLY', 'response_rec', chain='A')
        cmd.fragment('benzene', 'response_lig')
        center = cmd.get_atom_coords('response_rec and resi 3 and name CA')
        cmd.translate([center[0], center[1], center[2]+3.5], 'response_lig')
        self.temporary = TemporaryDirectory()
        kind = QtCore.QSettings
        settings = kind(str(Path(self.temporary.name)/'settings.ini'), kind.IniFormat)
        self.settings = patch.object(QtCore, 'QSettings', return_value=settings); self.settings.start()
        self.theme = patch.object(ui, 'host_background', return_value='#333333'); self.theme.start()
        self.owner = ui.Inspector(); self.owner.resize(800, 900); self.owner.show()
        self.first = bridge.run_analysis('model response_rec', 'model response_lig', name='response_first')
        self.assertTrue(self.first['interactions'])
        self.owner._commit_result(self.first)
        self.events(.05)
        self.owner.debounce.stop()
        self.disposed = False

    def tearDown(self):
        if self.child: return
        if not self.disposed:
            if self.owner._busy:
                self.owner.cancel_analysis(); self.wait(lambda:self.owner._busy)
            self.owner._cancel_on_destroy()
            for name in ('display_timer', 'source_timer', 'debounce', 'reflow'): getattr(self.owner, name).stop()
            self.owner.close(); self.owner.deleteLater(); self.events()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.assertFalse(structure_guard.private_selections())
        self.settings.stop(); self.theme.stop(); self.temporary.cleanup()

    def alternate(self):
        cmd.create('response_second_lig', 'response_lig')
        second = bridge.run_analysis('model response_rec', 'model response_second_lig', name='response_second')
        self.owner._commit_result(second); self.events()
        return second

    def all_actions(self):
        return tuple(self.owner._export_actions.values())+tuple(self.owner._detailed_actions.values())+(
            self.owner._export_map_action, self.owner._export_diagram_action, self.owner._export_scene_action)

    def test_click_paints_busy_before_scanning_and_deferred_prepare_reads_fresh_coordinates(self):
        if self.native(): return
        called = []; snapshots = []; original = bridge.prepare_analysis
        def prepare(**request):
            called.append(monotonic())
            prepared = original(**request)
            try:
                captured = next(a['coord'] for a in prepared['atoms'] if a['id'] == 'response_lig`1')
                snapshots.append((request['selection_b'], captured))
            finally: bridge.discard_analysis(prepared)
            raise ValueError('test stopped after fresh snapshot')
        with patch.object(bridge, 'prepare_analysis', side_effect=prepare) as preparation, \
                patch.object(bridge, 'resolve_analysis_targets', wraps=bridge.resolve_analysis_targets) as resolution, \
                patch.object(ui, 'AnalysisJob') as worker:
            started = monotonic(); self.owner.analyze()
            self.assertTrue(self.owner._busy)
            self.assertTrue(self.owner.progress_bar.isVisible())
            self.assertTrue(self.owner.cancel_button.isEnabled())
            self.assertIn('读取结构', self.owner.progress_label.text())
            self.assertEqual(resolution.call_count, 0)
            self.assertEqual(preparation.call_count, 0)
            cmd.translate([.35, 0, 0], 'response_lig')
            self.wait(lambda:self.owner._busy)
            self.assertEqual(preparation.call_count, 1); self.assertFalse(worker.called)
            self.assertEqual(snapshots, [('model response_lig', list(cmd.get_atom_coords('response_lig and index 1')))])
            self.assertGreaterEqual(called[0]-started, .012)
            self.assertIs(self.owner.result, self.first)

    def test_cancel_before_prepare_preserves_original_result_and_releases_busy_state(self):
        if self.native(): return
        guards = structure_guard.private_selections()
        with patch.object(bridge, 'prepare_analysis') as preparation, patch.object(ui, 'AnalysisJob') as worker:
            self.owner.analyze(); self.assertTrue(self.owner._busy)
            self.owner.cancel_button.click()
            self.wait(lambda:self.owner._busy)
            self.assertFalse(preparation.called); self.assertFalse(worker.called)
            self.assertIsNone(self.owner._job); self.assertIsNone(self.owner._prepared)
            self.assertIs(self.owner.result, self.first)
            self.assertTrue(self.owner.target_editor.isEnabled())
            self.assertTrue(self.owner.run_button.isEnabled())
            self.assertEqual(structure_guard.private_selections(), guards)

    def test_export_actions_survive_filters_clear_and_new_result_without_duplicate_connections(self):
        if self.native(): return
        actions = self.all_actions()
        for query in ('ASP99999', '', 'LYS', ''):
            self.owner.residue_search.setText(query); self.owner.refresh_results()
            self.assertEqual(self.all_actions(), actions)
        self.owner.clear(); self.assertIsNone(self.owner.result)
        self.assertEqual(self.all_actions(), actions)
        current = self.alternate()
        self.assertEqual(self.all_actions(), actions)
        calls = []
        def observe(extension, filtered=False, csv_mode='concise'):
            calls.append((self.owner.result, extension, filtered, csv_mode))
        with patch.object(self.owner, 'export', side_effect=observe):
            for (scope, extension), action in self.owner._export_actions.items():
                before = len(calls); action.trigger()
                self.assertEqual(len(calls), before+1)
                self.assertEqual(calls[-1], (current, extension, scope, 'concise'))
            for scope, action in self.owner._detailed_actions.items():
                before = len(calls); action.trigger()
                self.assertEqual(len(calls), before+1)
                self.assertEqual(calls[-1], (current, 'csv', scope, 'detailed'))

    def test_retained_json_actions_export_current_result_and_current_filter(self):
        if self.native(): return
        all_action, filtered_action = (self.owner._export_actions[scope, 'json'] for scope in (False, True))
        self.owner.clear(); current = self.alternate()
        with patch.object(QtWidgets.QFileDialog, 'exec_', return_value=1), \
                patch.object(ui, 'export_result', wraps=ui.export_result) as written:
            all_path = Path(self.temporary.name)/'all.json'
            with patch.object(QtWidgets.QFileDialog, 'selectedFiles', return_value=[str(all_path)]):
                all_action.trigger()
            self.assertEqual(written.call_count, 1)
            all_data = json.loads(all_path.read_text(encoding='utf-8'))
            self.assertEqual(all_data['name'], current['name'])
            self.assertEqual(all_data['selection_b'], 'model response_second_lig')
            self.assertEqual(len(all_data['interactions']), len(current['interactions']))
            self.owner.residue_search.setText('NO_SUCH_RESIDUE'); self.owner.refresh_results()
            self.assertEqual(self.owner.visible_indices, [])
            filtered_path = Path(self.temporary.name)/'filtered.json'
            with patch.object(QtWidgets.QFileDialog, 'selectedFiles', return_value=[str(filtered_path)]):
                filtered_action.trigger()
            self.assertEqual(written.call_count, 2)
            filtered_data = json.loads(filtered_path.read_text(encoding='utf-8'))
            self.assertEqual(filtered_data['name'], current['name'])
            self.assertEqual(filtered_data['interactions'], [])

    def test_invalid_selection_fails_after_click_and_preserves_old_result(self):
        if self.native(): return
        self.owner.selectors[1].setCurrentText('model response_missing_object')
        self.owner.debounce.stop()
        with patch.object(ui, 'AnalysisJob') as worker:
            self.owner.analyze()
            self.assertTrue(self.owner._busy)
            self.wait(lambda:self.owner._busy)
            self.assertFalse(worker.called)
        self.assertIs(self.owner.result, self.first)
        self.assertIn('分析失败', self.owner.progress_label.text())
        self.assertTrue(self.owner.target_editor.isEnabled())
        self.assertTrue(self.owner.new_workspace_button.isEnabled())
        self.assertFalse(self.owner.cancel_button.isVisible())
        self.assertFalse(self.owner.run_button.isEnabled())
        self.assertIn(self.first['name'], bridge._RESULTS)

    def test_destroying_panel_before_deferred_start_drops_callback_and_releases_guards(self):
        if self.native(): return
        destroyed = []
        self.owner.destroyed.connect(lambda:destroyed.append(True))
        with patch.object(bridge, 'prepare_analysis') as preparation, patch.object(ui, 'AnalysisJob') as worker:
            self.owner.analyze()
            self.assertTrue(self.owner._busy)
            self.assertTrue(self.owner._analysis_start_timer.isActive())
            self.owner._cancel_on_destroy()
            self.assertFalse(self.owner._analysis_start_timer.isActive())
            self.owner.close(); self.owner.deleteLater(); self.disposed = True
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
            self.events(.06)
            self.assertTrue(destroyed)
            self.assertFalse(preparation.called); self.assertFalse(worker.called)
            self.assertFalse(structure_guard.private_selections())


if __name__ == '__main__': unittest.main()
