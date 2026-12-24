"""Real Qt report controls preserve the existing trajectory/statistics contract."""
from copy import deepcopy
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic, sleep
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.structure_guard import private_selections
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.trajectory_reader import TrajectoryReader
except ImportError:
    QtWidgets = None


def semantic_digest(value):
    return sha256(json.dumps(value, ensure_ascii=False, sort_keys=True,
                            allow_nan=False).encode('utf-8')).hexdigest()


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class EnsembleReportDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        cmd.reinitialize()
        for obj, chain, resi, x in (('report_A', 'A', '10', 0.), ('report_B', 'L', '1', 3.6)):
            cmd.pseudoatom(obj, name='CB', elem='C', q=1., pos=[x, 0, 0],
                           resn='ALA', resi=resi, chain=chain)
            cmd.pseudoatom(obj, name='CG', elem='C', q=1.,
                           pos=[x+(-1 if obj == 'report_A' else 1), 0, 0],
                           resn='ALA', resi=resi, chain=chain)
            cmd.bond(obj+' and name CB', obj+' and name CG')
        for state, offset in ((2, 5.), (3, .1)):
            cmd.create('report_B', 'report_B', 1, state)
            cmd.translate([offset, 0., 0.], 'report_B', state=state)
        self.scene = tuple(cmd.get_view()), cmd.get_state()
        self.source = [cmd.get_pdbstr('report_A or report_B', state=state)
                       for state in range(1, 4)]
        self.guards = private_selections()
        self.dialog = EnsembleDialog(selection_a='model report_A', selection_b='model report_B',
                                     theme=PluginTheme('#333333'))
        self.dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.dialog.show()
        self.pump()

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def wait(self, predicate, seconds=15):
        deadline = monotonic()+seconds
        while not predicate() and monotonic() < deadline:
            self.app.processEvents()
            sleep(.001)
        self.assertTrue(predicate(), self.dialog.message.text())
        self.pump()

    def finish(self):
        self.dialog.run()
        self.wait(lambda: not self.dialog._busy and self.dialog._job is None)
        self.assertIsNotNone(self.dialog.statistics, self.dialog.message.text())

    def tearDown(self):
        self.dialog.close()
        self.wait(lambda: self.dialog._job is None)
        self.dialog.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.assertEqual(private_selections(), self.guards)
        self.assertEqual((tuple(cmd.get_view()), cmd.get_state()), self.scene)
        self.assertEqual([cmd.get_pdbstr('report_A or report_B', state=state)
                          for state in range(1, 4)], self.source)

    def test_empty_default_report_keeps_analysis_scope_visible_and_export_unavailable(self):
        dialog = self.dialog
        self.assertEqual(dialog.tabs.tabText(0), '汇报画板')
        self.assertEqual(dialog.tabs.currentIndex(), 0)
        self.assertTrue(dialog.scope_button.isVisible())
        self.assertFalse(dialog.first_state.isVisible())
        dialog.scope_button.click()
        self.pump()
        self.assertTrue(dialog.first_state.isVisible())
        dialog.scope_button.click()
        self.pump()
        self.assertFalse(dialog.progress.isVisible())
        self.assertFalse(dialog.chart_export_button.isEnabled())
        self.assertFalse(dialog.export_button.isEnabled())
        self.assertIsNone(dialog.report_canvas.model)
        self.assertIn('model report_A', dialog.target_label.text())
        self.assertFalse(dialog.target_label.isVisible())
        dialog.target_button.click()
        self.pump()
        self.assertTrue(dialog.target_label.isVisible())
        self.assertIn('model report_B', dialog.target_label.text())

    def test_finished_canvas_reads_exact_statistics_without_changing_native_scene(self):
        self.finish()
        dialog = self.dialog
        self.assertEqual(dialog.statistics['valid_frames'], 3)
        feature = dialog.statistics['rows'][0]
        self.assertEqual(feature['state_values'], [1, 0, 1])
        self.assertAlmostEqual(feature['frequency'], 2/3)
        model = dialog.report_canvas.model
        self.assertIsNotNone(model)
        self.assertEqual(tuple(model['states']), (1, 2, 3))
        self.assertEqual(model['valid_frames'], 3)
        series = next(item for item in model['counts']
                      if item['type'] == 'hydrophobic' and item['status'] == 'matched')
        self.assertEqual(tuple(series['values']), (1, 0, 1))
        self.assertEqual(dialog.contacts.rowCount(), len(dialog._display_rows))
        self.assertEqual(dialog.heatmap.columnCount(), 4)
        self.assertEqual(dialog.frames.rowCount(), 3)
        self.assertFalse(dialog.progress.isVisible())
        self.assertFalse(dialog.first_state.isVisible())
        self.assertTrue(dialog.chart_export_button.isEnabled())
        self.assertTrue(dialog.export_button.isEnabled())

    def test_presentation_controls_do_not_recalculate_or_mutate_statistical_evidence(self):
        self.finish()
        dialog = self.dialog
        before = deepcopy(dialog.statistics)
        digest = semantic_digest(before)
        count_arrays = dialog.report_canvas.model['counts']
        with patch('interaction_inspector.bridge.compute_analysis',
                   side_effect=AssertionError('Presentation ran contact analysis')), \
                patch.object(TrajectoryReader, 'read',
                             side_effect=AssertionError('Presentation read trajectory coordinates')), \
                patch('interaction_inspector.ensemble_dialog.build_chart_data',
                      side_effect=AssertionError('Presentation rescanned complete evidence')):
            dialog.chart_background.setCurrentIndex(1)
            dialog.chart_top_n.setValue(4)
            dialog.chart_count_check.setChecked(False)
            dialog.chart_timeline_check.setChecked(False)
            dialog.chart_ranking_check.setChecked(True)
            self.pump()
            self.assertEqual(dialog.report_canvas.background, 'dark')
            self.assertNotIn('counts', dialog.report_canvas.panels)
            self.assertNotIn('timeline', dialog.report_canvas.panels)
            dialog.chart_ranking_check.setChecked(False)
            self.pump()
            self.assertFalse(dialog.chart_export_button.isEnabled())
            dialog.chart_ranking_check.setChecked(True)
            dialog.chart_count_check.setChecked(True)
            dialog.chart_timeline_check.setChecked(True)
            dialog.set_theme(PluginTheme('#efefef'))
            self.pump()
            self.assertIs(dialog.report_canvas.model['counts'], count_arrays)
        self.assertEqual(semantic_digest(dialog.statistics), digest)
        self.assertEqual(dialog.statistics, before)

    def test_time_axis_requires_explicit_interval_and_obeys_original_state_numbers(self):
        self.finish()
        dialog = self.dialog
        self.assertEqual(dialog.report_canvas.model['axis_label'], '构象编号')
        dialog.frame_interval.setValue(.01)
        dialog.time_origin.setValue(2.)
        dialog.time_axis_check.setChecked(True)
        self.pump()
        self.assertEqual(dialog.report_canvas.model['axis_label'], '时间 / ns')
        self.assertEqual(tuple(dialog.report_canvas.model['x']), (2., 2.01, 2.02))
        dialog.time_axis_check.setChecked(False)
        self.pump()
        self.assertEqual(tuple(dialog.report_canvas.model['x']), (1., 2., 3.))
        self.assertEqual(dialog.statistics['states'], [1, 2, 3])

    def test_missing_frame_remains_na_in_figure_and_old_tail_frame_replay(self):
        original = TrajectoryReader.read
        def read(reader, state):
            if state == 2:
                raise ValueError('synthetic missing coordinates')
            return original(reader, state)
        with patch.object(TrajectoryReader, 'read', new=read):
            self.finish()
        dialog = self.dialog
        self.assertEqual(dialog.statistics['valid_frames'], 2)
        self.assertEqual(dialog.statistics['rows'][0]['state_values'], [1, None, 1])
        series = next(item for item in dialog.report_canvas.model['counts']
                      if item['type'] == 'hydrophobic' and item['status'] == 'matched')
        self.assertEqual(tuple(series['values']), (1, None, 1))
        events = []
        dialog.frame_requested.connect(events.append)
        dialog._activate_cell(0, 2)
        self.assertEqual(events, [])
        dialog._activate_cell(0, 3)
        self.assertEqual(events[-1]['state'], 3)
        self.assertEqual(events[-1]['selection_a'], 'model report_A')
        self.assertTrue(events[-1]['source_signature'])
        events.clear()
        dialog.report_canvas.contact_requested.emit(0, 1)
        self.assertEqual(events, [])
        dialog.report_canvas.contact_requested.emit(0, 2)
        self.assertEqual(events[-1]['state'], 3)
        self.assertEqual(events[-1]['contact_index'], 0)

    def test_report_exports_real_data_in_three_formats_after_local_style_changes(self):
        self.finish()
        dialog = self.dialog
        before = semantic_digest(dialog.statistics)
        with TemporaryDirectory() as directory:
            dialog.minimum_frequency.setValue(100.)
            self.pump()
            self.assertEqual(dialog._display_rows, [])
            self.assertEqual(dialog.report_canvas.model['displayed_groups'], 0)
            complete_csv = Path(directory)/'complete_unfiltered.csv'
            with patch.object(QtWidgets.QFileDialog, 'getSaveFileName',
                              return_value=(str(complete_csv), 'CSV (*.csv)')):
                dialog.export()
            with complete_csv.open(encoding='utf-8-sig', newline='') as stream:
                exported = list(csv.reader(stream))
            self.assertEqual(len(exported), len(dialog.statistics['rows'])+1)
            self.assertTrue(complete_csv.with_name('complete_unfiltered_states.csv').is_file())
            dialog.minimum_frequency.setValue(0.)
            self.pump()
            for suffix in ('png', 'svg', 'pdf'):
                target = Path(directory)/('actual_contact_report.'+suffix)
                self.assertTrue(dialog.report_canvas.export(target, dpi=300))
                data = target.read_bytes()
                self.assertGreater(len(data), 500)
                if suffix == 'png':
                    self.assertTrue(data.startswith(b'\x89PNG\r\n\x1a\n'))
                    image = QtGui.QImage(str(target))
                    self.assertFalse(image.isNull())
                    self.assertGreaterEqual(image.width(), 1200)
                    self.assertAlmostEqual(image.dotsPerMeterX()/39.37007874, 300., delta=1.)
                elif suffix == 'svg':
                    self.assertIn(b'<svg', data)
                    self.assertIn(b'</svg>', data)
                else:
                    self.assertTrue(data.startswith(b'%PDF-'))
        self.assertEqual(semantic_digest(dialog.statistics), before)


if __name__ == '__main__':
    unittest.main()
