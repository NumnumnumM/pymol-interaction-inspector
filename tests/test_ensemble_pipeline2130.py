"""Bounded native trajectory pipeline, source validation and cancellation races."""
from copy import deepcopy
import os
from threading import Event, enumerate as live_threads, get_ident
from time import monotonic, sleep
from types import SimpleNamespace
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge
    from interaction_inspector.advanced_tools import AnalysisToolsMixin
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.ensemble_job import EnsembleJob
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.trajectory_reader import TrajectoryReader, FAST_SIGNATURE_KIND
    from interaction_inspector.structure_guard import private_selections
except ImportError:
    QtWidgets = None

from interaction_inspector.comparison import completed_record
from interaction_inspector.engine import AnalysisCancelled
from interaction_inspector.ensemble import aggregate_ensemble
from tests.test_ensemble_compact2130 import inputs


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class EnsembleWorkerPipelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.jobs = []

    def pump(self):
        for _ in range(3):
            self.app.processEvents()

    def wait(self, predicate, seconds=8):
        deadline = monotonic()+seconds
        while not predicate() and monotonic() < deadline:
            self.app.processEvents()
            sleep(.001)
        self.assertTrue(predicate(), 'Trajectory worker did not reach its expected state')
        self.pump()

    def job(self):
        job = EnsembleJob()
        self.jobs.append(job)
        return job

    def tearDown(self):
        for job in self.jobs:
            job.close()
        self.wait(lambda: all(not job.is_running for job in self.jobs))
        for job in self.jobs:
            job.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def test_two_snapshot_bound_one_worker_and_main_thread_signal_delivery(self):
        main_thread, entered, release = get_ident(), Event(), Event()
        calls, received, done, statistic, signal_threads, payload_keys, failures = [], {}, [], [], [], [], []
        original = bridge.compute_analysis

        def compute(payload, cancel=None):
            payload_keys.append(set(payload))
            calls.append((get_ident(), payload['state']))
            entered.set()
            while not release.wait(.001):
                if cancel():
                    raise AnalysisCancelled()
            return original(payload, cancel=cancel)

        job = self.job()
        def frame(index, record):
            signal_threads.append(get_ident())
            received[index] = record
        job.frame_finished.connect(frame)
        job.frame_failed.connect(lambda *item: failures.append(item))
        job.frames_drained.connect(lambda: job.aggregate([received.get(i,
            dict(state=i+1, status='error', error='missing worker result')) for i in range(2)]))
        job.statistics_ready.connect(statistic.append)
        job.done.connect(lambda: done.append(True))
        prepared, _ = inputs()
        prepared['source_guard'], prepared['reader'] = object(), QtCore.QObject()
        with patch('interaction_inspector.ensemble_job.compute_analysis', side_effect=compute), \
                patch.object(cmd, 'get_model', side_effect=AssertionError('PyMOL in calculation worker')):
            job.start()
            self.assertTrue(job.submit(0, prepared))
            self.assertTrue(job.submit(1, dict(prepared, state=2)))
            self.assertFalse(job.can_submit)
            self.assertFalse(job.submit(2, dict(prepared, state=3)))
            self.assertEqual(job._inflight, 2)
            self.wait(entered.is_set)
            job.finish_input()
            release.set()
            self.wait(lambda: not job.is_running)
        self.assertEqual(len({thread for thread, _ in calls}), 1)
        self.assertTrue(all(thread != main_thread for thread, _ in calls))
        self.assertEqual(signal_threads, [main_thread, main_thread])
        self.assertTrue(all('source_guard' not in keys and 'reader' not in keys for keys in payload_keys))
        self.assertEqual(failures, [])
        self.assertEqual([state for _, state in calls], [1, 2])
        self.assertEqual(len(done), 1)
        self.assertEqual(statistic[0]['valid_frames'], 2)
        with self.assertRaisesRegex(RuntimeError, '重复启动'):
            job.start()

    def test_close_during_calculation_cancels_without_late_statistics(self):
        entered, cancelled = Event(), Event()
        finished, statistics, done = [], [], []
        def compute(_payload, cancel=None):
            entered.set()
            while not cancel():
                sleep(.001)
            cancelled.set()
            raise AnalysisCancelled()
        job = self.job()
        job.frame_finished.connect(lambda *item: finished.append(item))
        job.statistics_ready.connect(statistics.append)
        job.done.connect(lambda: done.append(True))
        with patch('interaction_inspector.ensemble_job.compute_analysis', side_effect=compute):
            job.start()
            self.assertTrue(job.submit(0, inputs()[0]))
            self.wait(entered.is_set)
            job.close()
            self.wait(lambda: not job.is_running)
        self.assertTrue(cancelled.is_set())
        self.assertEqual(finished, [])
        self.assertEqual(statistics, [])
        self.assertEqual(done, [True])

    def test_compute_exception_does_not_discard_another_queued_frame(self):
        original, successes, failures, results = bridge.compute_analysis, {}, [], []
        def compute(payload, cancel=None):
            if payload['state'] == 1:
                raise RuntimeError('synthetic computation failure')
            return original(payload, cancel=cancel)
        job = self.job()
        job.frame_finished.connect(lambda index, record: successes.update({index: record}))
        job.frame_failed.connect(lambda *item: failures.append(item))
        job.frames_drained.connect(lambda: job.aggregate([
            dict(state=1, status='error', error=failures[0][1] if failures else 'no failure signal'),
            successes.get(1, dict(state=2, status='error', error='no success signal'))]))
        job.statistics_ready.connect(results.append)
        with patch('interaction_inspector.ensemble_job.compute_analysis', side_effect=compute):
            job.start()
            self.assertTrue(job.submit(0, inputs(1)[0]))
            self.assertTrue(job.submit(1, inputs(2)[0]))
            job.finish_input()
            self.wait(lambda: not job.is_running)
        self.assertEqual(failures, [(0, 'synthetic computation failure')])
        self.assertEqual(results[0]['valid_frames'], 1)
        self.assertEqual(results[0]['rows'][0]['state_values'], [None, 1])

    def test_close_during_statistics_has_no_partial_publication(self):
        entered, aborted, results = Event(), Event(), []
        def aggregate(_records, cancelled=None):
            entered.set()
            while not cancelled():
                sleep(.001)
            aborted.set()
            raise AnalysisCancelled()
        job = self.job()
        job.statistics_ready.connect(results.append)
        with patch('interaction_inspector.ensemble_job.aggregate_ensemble', side_effect=aggregate):
            job.start()
            job.finish_input()
            job.aggregate([])
            self.wait(entered.is_set)
            job.close()
            self.wait(lambda: not job.is_running)
        self.assertTrue(aborted.is_set())
        self.assertEqual(results, [])

    def test_destroyed_parent_cancels_plain_worker_without_a_qobject_teardown_race(self):
        entered, stopped, destroyed, published = Event(), Event(), [], []
        parent = QtCore.QObject()
        parent.destroyed.connect(lambda *_: destroyed.append(True))
        job = EnsembleJob(parent)
        self.addCleanup(job.close)
        job.frame_finished.connect(lambda *_: published.append('frame'))
        job.statistics_ready.connect(lambda *_: published.append('statistics'))
        def compute(_payload, cancel=None):
            entered.set()
            try:
                while not cancel():
                    sleep(.001)
                raise AnalysisCancelled()
            finally:
                stopped.set()
        with patch('interaction_inspector.ensemble_job.compute_analysis', side_effect=compute):
            job.start()
            self.assertTrue(job.submit(0, inputs()[0]))
            self.wait(entered.is_set)
            parent.deleteLater()
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
            self.wait(stopped.is_set)
            self.wait(lambda: not any(t.is_alive() and t.name == 'InteractionInspectorTrajectory'
                                      for t in live_threads()))
        self.assertEqual(destroyed, [True])
        self.assertEqual(published, [])


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class NativeEnsemblePipelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        for obj, chain, resi, x in (('pipe_A', 'A', '1', 0.), ('pipe_B', 'B', '2', 3.5)):
            cmd.pseudoatom(obj, name='CB', elem='C', pos=[x, 0, 0], resn='ALA', resi=resi, chain=chain)
            cmd.pseudoatom(obj, name='CG', elem='C', pos=[x + (-1 if obj == 'pipe_A' else 1), 0, 0],
                           resn='ALA', resi=resi, chain=chain)
            cmd.bond(obj+' and name CB', obj+' and name CG')
        self.distances = [3.5, 3.6, 8., 3.8, 3.9, 7., 3.6, 3.7]
        for state, distance in enumerate(self.distances, 1):
            if state > 1:
                cmd.create('pipe_B', 'pipe_B', 1, state)
            cmd.translate([distance-3.5, 0, 0], 'pipe_B', state=state)
        cmd.alter('pipe_A or pipe_B', 'q=1.0;b=42.5')
        self.dialogs = []
        self.guards = private_selections()
        self.camera, self.current_state = tuple(cmd.get_view()), cmd.get_state()

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def wait(self, predicate, seconds=12):
        deadline = monotonic()+seconds
        while not predicate() and monotonic() < deadline:
            self.app.processEvents()
            sleep(.001)
        self.assertTrue(predicate(), 'Native ensemble pipeline did not finish')
        self.pump()

    def dialog(self, selection_a='pipe_A'):
        dialog = EnsembleDialog(selection_a=selection_a, selection_b='pipe_B', theme=PluginTheme('#333333'))
        dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        dialog.show()
        self.dialogs.append(dialog)
        self.pump()
        return dialog

    def complete(self, dialog):
        self.wait(lambda: not dialog._busy and dialog._job is None)
        self.assertIsNotNone(dialog.statistics, dialog.message.text())

    def tearDown(self):
        for dialog in self.dialogs:
            dialog.close()
        self.wait(lambda: all(dialog._job is None for dialog in self.dialogs))
        for dialog in self.dialogs:
            dialog.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.assertEqual(private_selections(), self.guards)

    def expected(self, selection_a='pipe_A'):
        records = []
        for state in range(1, 9):
            prepared = bridge.prepare_analysis(selection_a, 'pipe_B', state=state, name='ia_pipeline_expected')
            try:
                computed = bridge.compute_analysis(prepared)
                record = completed_record(prepared, computed, 'state '+str(state))
                record['rules_version'] = '1.1.0'
                records.append(record)
            finally:
                bridge.discard_analysis(prepared)
        return aggregate_ensemble(records)

    def test_eight_native_states_equal_exact_full_record_analysis_and_last_frame_click(self):
        expected = self.expected()
        before = [(state, cmd.get_pdbstr('pipe_A or pipe_B', state=state)) for state in range(1, 9)]
        dialog = self.dialog()
        reader_calls = []
        original_read = TrajectoryReader.read
        def read(reader, state):
            self.assertEqual(get_ident(), reader._thread)
            reader_calls.append(state)
            return original_read(reader, state)
        with patch.object(TrajectoryReader, 'read', new=read):
            dialog.run()
            self.complete(dialog)
        self.assertEqual(dialog.statistics, expected)
        self.assertEqual(reader_calls, list(range(1, 9)))
        self.assertEqual(dialog.statistics['valid_frames'], 8)
        self.assertEqual(dialog.statistics['rows'][0]['frequency'], .75)
        self.assertTrue(all('chemical_structure' not in record for record in dialog.records))
        self.assertTrue(all(record['signature_kind'] == FAST_SIGNATURE_KIND for record in dialog.records))
        events = []
        dialog.frame_requested.connect(events.append)
        row = next(i for i, feature in enumerate(dialog._display_rows) if feature['type'] == 'hydrophobic')
        dialog._activate_cell(row, 8)
        self.assertEqual(events[-1]['state'], 8)
        self.assertEqual(events[-1]['contact_index'], 0)
        emitted = len(events)
        dialog._activate_cell(row, 3)
        self.assertEqual(len(events), emitted)
        self.assertEqual(before, [(state, cmd.get_pdbstr('pipe_A or pipe_B', state=state)) for state in range(1, 9)])
        self.assertEqual(tuple(cmd.get_view()), self.camera)
        self.assertEqual(cmd.get_state(), self.current_state)

    def test_dynamic_expression_uses_exact_fallback_without_changing_statistics(self):
        # The geometric part is deliberately nonrestrictive at every frame;
        # it still requires state-by-state native membership resolution.
        selection = 'pipe_A within 50 of pipe_B'
        expected = self.expected(selection)
        dialog = self.dialog(selection)
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics, expected)
        self.assertTrue(all(record['signature_kind'] == 'legacy' for record in dialog.records))

    def test_compute_and_read_failures_remain_na_and_a_new_run_recovers(self):
        dialog = self.dialog()
        original_compute, original_read = bridge.compute_analysis, TrajectoryReader.read
        def compute(prepared, cancel=None):
            if prepared['state'] == 3:
                raise RuntimeError('synthetic worker failure')
            return original_compute(prepared, cancel=cancel)
        def read(reader, state):
            if state == 4:
                raise ValueError('synthetic frame read failure')
            return original_read(reader, state)
        with patch('interaction_inspector.ensemble_job.compute_analysis', side_effect=compute), \
                patch.object(TrajectoryReader, 'read', new=read):
            dialog.run()
            self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 6)
        self.assertEqual(dialog.records[2]['status'], 'error')
        self.assertEqual(dialog.records[3]['status'], 'error')
        self.assertTrue(all(row['state_values'][2:4] == [None, None] for row in dialog.statistics['rows']))
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics, self.expected())

    def test_cancellation_retains_completed_frames_without_using_pending_as_zero(self):
        dialog = self.dialog()
        original = dialog._completed
        def completed(index, record):
            original(index, record)
            if dialog._processed == 2:
                dialog.cancel()
        dialog._completed = completed
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 2)
        self.assertEqual(sum(record['status'] == 'complete' for record in dialog.records), 2)
        self.assertTrue(all(record['status'] in ('complete', 'cancelled') for record in dialog.records))
        self.assertEqual(dialog.statistics['rows'][0]['frequency'], 1.)
        self.assertEqual(dialog.statistics['rows'][0]['state_values'], [1, 1, None, None, None, None, None, None])

    def test_cancel_during_validation_keeps_only_already_verified_frames(self):
        dialog = self.dialog()
        original, verified = TrajectoryReader.validate, []
        def validate(reader, state, signature):
            answer = original(reader, state, signature)
            verified.append(state)
            if len(verified) == 1:
                # Request a genuine button click at the next GUI turn and
                # consume this validation slice, so that no later state can
                # accidentally be checked before the user request is handled.
                QtCore.QTimer.singleShot(0, dialog.cancel_button.click)
                sleep(.015)
            return answer
        with patch.object(TrajectoryReader, 'validate', new=validate):
            dialog.run()
            self.complete(dialog)
        self.assertEqual(verified, [1])
        self.assertEqual(dialog.statistics['valid_frames'], 1)
        self.assertEqual(dialog.statistics['rows'][0]['frequency'], 1.)
        self.assertEqual(dialog.statistics['rows'][0]['state_values'], [1, None, None, None, None, None, None, None])
        self.assertTrue(all(record['status'] == 'cancelled' for record in dialog.records[1:]))
        self.assertTrue(all('核对' in record['error'] for record in dialog.records[1:]))
        self.assertEqual(private_selections(), self.guards)
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 8)

    def test_cancel_during_aggregation_discards_late_statistics_and_allows_rerun(self):
        dialog = self.dialog()
        expected = self.expected()
        entered, stopped = Event(), Event()
        def aggregate(_records, cancelled=None):
            entered.set()
            while not cancelled():
                sleep(.001)
            stopped.set()
            raise AnalysisCancelled()
        with patch('interaction_inspector.ensemble_job.aggregate_ensemble', side_effect=aggregate):
            dialog.run()
            self.wait(entered.is_set)
            self.assertEqual(dialog._phase, 'aggregate')
            job = dialog._job
            dialog.cancel_button.click()
            # Model a result queued just before the cancellation was handled.
            # The dialog must reject it even if it reaches the signal slot.
            job.statistics_ready.emit(expected)
            self.assertIsNone(dialog.statistics)
            self.wait(lambda: not dialog._busy and dialog._job is None)
        self.assertTrue(stopped.is_set())
        self.assertFalse(dialog.export_button.isEnabled())
        self.assertIn('已取消汇总', dialog.message.text())
        self.assertEqual(private_selections(), self.guards)
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics, expected)

    def test_source_replacement_error_stops_remaining_reads_and_new_run_recovers(self):
        dialog = self.dialog()
        original, read_states = TrajectoryReader.read, []
        def read(reader, state):
            read_states.append(state)
            if state == 3:
                raise bridge.SourceChangedError('synthetic source replacement')
            return original(reader, state)
        with patch.object(TrajectoryReader, 'read', new=read):
            dialog.run()
            self.complete(dialog)
        self.assertEqual(read_states, [1, 2, 3])
        self.assertEqual(dialog.records[2]['status'], 'error')
        self.assertIn('source replacement', dialog.records[2]['error'])
        self.assertTrue(all(record['status'] == 'cancelled' for record in dialog.records[3:]))
        self.assertLess(dialog.statistics['valid_frames'], 8)
        self.assertEqual(private_selections(), self.guards)
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 8)

    def test_edit_before_final_validation_invalidates_only_that_frame(self):
        dialog = self.dialog()
        original, edited = TrajectoryReader.begin_validation, []
        def begin(reader):
            if not edited:
                cmd.translate([30, 0, 0], 'pipe_B', state=2)
                edited.append(True)
            return original(reader)
        with patch.object(TrajectoryReader, 'begin_validation', new=begin):
            dialog.run()
            self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 7)
        self.assertEqual(dialog.records[1]['status'], 'invalid')
        self.assertTrue(all(row['state_values'][1] is None for row in dialog.statistics['rows']))

    def test_metadata_edit_during_run_invalidates_all_captured_frames(self):
        dialog = self.dialog()
        original = dialog._completed
        changed = []
        def completed(index, record):
            original(index, record)
            if not changed:
                cmd.alter('pipe_A and name CB', 'formal_charge=1')
                changed.append(True)
        dialog._completed = completed
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 0)
        self.assertEqual(dialog.statistics['rows'], [])
        self.assertTrue(all(record['status'] == 'invalid' for record in dialog.records))

    def test_fresh_normal_replay_accepts_fast_signature_and_rejects_changed_source(self):
        dialog = self.dialog()
        dialog.run()
        self.complete(dialog)
        events = []
        dialog.frame_requested.connect(events.append)
        dialog._activate_row(0, 0)
        captured, notices = [], []
        owner = SimpleNamespace(_busy=False, _tool_dialogs={'ensemble': dialog},
                                _notice=notices.append, _use_batch_result=captured.append)
        AnalysisToolsMixin._ensemble_frame_requested(owner, events[0])
        self.assertEqual(notices, [])
        self.assertEqual(len(captured), 1)
        self.assertEqual(type(captured[0]['computed']), dict)
        self.assertEqual(captured[0]['computed']['interactions'], dialog.records[0]['interactions'])
        self.assertEqual(private_selections(), self.guards)
        cmd.translate([.5, 0, 0], 'pipe_B', state=events[0]['state'])
        AnalysisToolsMixin._ensemble_frame_requested(owner, events[0])
        self.assertEqual(len(captured), 1)
        self.assertIn('来源已变化', notices[-1])
        self.assertEqual(private_selections(), self.guards)

    def test_immediate_close_before_first_timer_releases_busy_and_can_rerun(self):
        dialog = self.dialog()
        dialog.run()
        dialog.close()
        self.pump()
        self.assertIsNone(dialog._job)
        self.assertFalse(dialog._busy)
        dialog.show()
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 8)

    def test_statistics_exception_disables_old_export_and_rerun_succeeds(self):
        dialog = self.dialog()
        with patch('interaction_inspector.ensemble_job.aggregate_ensemble', side_effect=RuntimeError('aggregate failure')):
            dialog.run()
            self.wait(lambda: not dialog._busy and dialog._job is None)
        self.assertIsNone(dialog.statistics)
        self.assertFalse(dialog.export_button.isEnabled())
        self.assertIn('aggregate failure', dialog.message.text())
        dialog.run()
        self.complete(dialog)
        self.assertEqual(dialog.statistics['valid_frames'], 8)

    def test_ten_thousand_and_one_range_is_accepted_without_computing_it(self):
        class NoComputeJob(QtCore.QObject):
            input_needed = QtCore.Signal()
            frame_finished = QtCore.Signal(int, object)
            frame_failed = QtCore.Signal(int, str)
            frame_cancelled = QtCore.Signal(int)
            frames_drained = QtCore.Signal()
            statistics_ready = QtCore.Signal(object)
            failed = QtCore.Signal(str)
            done = QtCore.Signal()
            def __init__(self, parent=None, *, search_backend='auto'):
                super().__init__(parent)
                self.search_backend = search_backend
                self.is_running = False
                self.can_submit = False
            def start(self):
                self.is_running = True
            def cancel(self):
                pass
            def close(self):
                self.is_running = False
                self.done.emit()
        dialog = self.dialog()
        dialog.last_state.setValue(10001)
        with patch.object(cmd, 'count_states', return_value=10001), \
                patch('interaction_inspector.ensemble_dialog.EnsembleJob', NoComputeJob), \
                patch('interaction_inspector.ensemble_job.compute_analysis', side_effect=AssertionError('must not compute')):
            dialog.run()
            self.pump()
            self.assertTrue(dialog._busy, dialog.message.text())
            self.assertEqual(len(dialog.records), 10001)
            self.assertEqual((dialog.records[0]['state'], dialog.records[-1]['state']), (1, 10001))
            self.assertEqual(dialog._job.search_backend, 'grid')
            self.assertNotIn('最多', dialog.message.text())
            dialog.close()
        self.pump()

    def test_virtual_heatmap_and_frame_status_expose_all_10001_states_without_items(self):
        dialog = self.dialog()
        states = list(range(1, 10002))
        row = dict(a_residue=['pipe_A', '', 'A', '1', 'ALA'],
                   b_residue=['pipe_B', '', 'B', '2', 'ALA'], type='hydrophobic', status='matched',
                   frames_present=10001, valid_frames=10001, frequency=1.,
                   minimum=3.5, median=3.5, maximum=3.5,
                   state_values=[1]*10001,
                   occurrences=[dict(state=state, distance=3.5, index=0) for state in states])
        dialog.records = [dict(state=state, status='complete', source_signature='frame-'+str(state),
                               signature_kind=FAST_SIGNATURE_KIND) for state in states]
        dialog._state_indices = {state: state-1 for state in states}
        dialog.statistics = dict(states=states, rows=[row], valid_frames=10001, total_frames=10001,
                                 frames=[dict(state=state, status='complete', error='') for state in states])
        item_type = QtWidgets.QTableWidgetItem
        with patch.object(QtWidgets, 'QTableWidgetItem', wraps=item_type) as items:
            dialog._render()
            self.assertLess(items.call_count, 20)
        self.assertFalse(isinstance(dialog.heatmap, QtWidgets.QTableWidget))
        self.assertEqual(dialog.heatmap.columnCount(), 10002)
        self.assertEqual(dialog.frames.rowCount(), 10001)
        self.assertEqual(dialog.heatmap.model().headerData(10001, QtCore.Qt.Horizontal), '10001')
        self.assertEqual(dialog.heatmap.model().index(0, 10001).data(), '●')
        events = []
        dialog.frame_requested.connect(events.append)
        dialog._activate_cell(0, 10001)
        self.assertEqual(events[-1]['state'], 10001)
        self.assertEqual(events[-1]['source_signature'], 'frame-10001')
        self.assertEqual(events[-1]['contact_index'], 0)


if __name__ == '__main__':
    unittest.main()
