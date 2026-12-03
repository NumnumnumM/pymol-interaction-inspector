"""Socket readiness wakes a pure-data worker without polling or Qt references."""
from copy import deepcopy
import os
from queue import Empty
import socket
from threading import Event
from time import monotonic, sleep
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import ensemble_job
    from interaction_inspector.ensemble_job import EnsembleJob, _WakeEvents, _wakeup_sockets
except ImportError:
    QtWidgets = None

from interaction_inspector.ensemble import aggregate_ensemble
from tests.test_ensemble_compact2130 import inputs


@unittest.skipIf(QtWidgets is None, 'Native Qt required')
class EnsembleWakeupTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.jobs = []

    def wait(self, predicate, seconds=4):
        deadline = monotonic()+seconds
        while not predicate() and monotonic() < deadline:
            self.app.processEvents()
            sleep(.0005)
        self.assertTrue(predicate(), 'Worker or readiness event did not finish')

    def job(self, **kwargs):
        job = EnsembleJob(**kwargs)
        self.jobs.append(job)
        return job

    def tearDown(self):
        for job in self.jobs:
            job.close()
        self.wait(lambda: all(not job.is_running for job in self.jobs))
        for job in self.jobs:
            job.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def run_frames(self, job, count=40):
        prepared, _ = inputs()
        prepared['settings'] = {}
        submitted, records, results, maximum, finished = [], {}, [], [], []
        def feed():
            if len(submitted) == count:
                job.finish_input()
                return
            index = len(submitted)
            submitted.append(index)
            self.assertTrue(job.submit(index, dict(prepared, state=index+1)))
            maximum.append(job._inflight)
        job.input_needed.connect(feed)
        job.frame_finished.connect(lambda index, record: records.__setitem__(index, record))
        job.frames_drained.connect(lambda: job.aggregate([records[i] for i in range(count)]))
        job.statistics_ready.connect(results.append)
        job.done.connect(lambda: finished.append(True))
        job.start()
        self.wait(lambda: bool(finished))
        self.assertEqual(submitted, list(range(count)))
        self.assertEqual(sorted(records), submitted)
        self.assertLessEqual(max(maximum or [0]), 2)
        self.assertEqual(results, [aggregate_ensemble([records[i] for i in range(count)])])
        self.assertEqual(results[0]['valid_frames'], count)
        return records, results

    def test_event_wakeups_keep_all_frames_and_release_sockets(self):
        job = self.job()
        reader = job._wake_reader
        self.assertIsNotNone(reader)
        self.assertIsInstance(job._events, _WakeEvents)
        for value in vars(job._events).values():
            self.assertNotIsInstance(value, QtCore.QObject)
        self.run_frames(job, 80)
        self.assertEqual(reader.fileno(), -1)
        self.assertIsNone(job._events._writer)
        self.assertIsNone(job._wake_reader)
        self.assertFalse(job._poll_timer.isActive())

    def test_waiting_for_two_computations_stops_the_poll_timer(self):
        job = self.job()
        entered, release = Event(), Event()
        original = ensemble_job.compute_analysis
        def compute(payload, cancel=None):
            entered.set()
            while not release.wait(.001):
                if cancel():
                    raise ensemble_job.AnalysisCancelled()
            return original(payload, cancel=cancel)
        prepared, _ = inputs()
        prepared['settings'] = {}
        records = {}
        job.frame_finished.connect(lambda index, record: records.__setitem__(index, record))
        job.frames_drained.connect(lambda: job.aggregate([records[i] for i in range(2)]))
        with patch.object(ensemble_job, 'compute_analysis', side_effect=compute):
            job.start()
            self.assertTrue(job.submit(0, prepared))
            self.assertTrue(job.submit(1, dict(prepared, state=2)))
            self.wait(lambda: entered.is_set() and not job._poll_timer.isActive())
            job.finish_input()
            release.set()
            self.wait(lambda: not job.is_running)
        self.assertEqual(len(records), 2)

    def test_socket_failure_preserves_complete_timer_fallback(self):
        with patch.object(ensemble_job, '_wakeup_sockets', side_effect=OSError('unavailable')):
            job = self.job()
        self.assertIsNone(job._wake_reader)
        self.run_frames(job, 24)

    def test_disconnected_notification_socket_reverts_to_timer_without_losing_frames(self):
        job = self.job()
        job._events.close_writer()
        self.run_frames(job, 12)

    def test_notifier_failure_closes_both_sockets_and_falls_back(self):
        reader, writer = _wakeup_sockets()
        with patch.object(ensemble_job, '_wakeup_sockets', return_value=(reader, writer)), \
                patch.object(QtCore, 'QSocketNotifier', side_effect=RuntimeError('notifier unavailable')):
            job = self.job()
        self.assertEqual((reader.fileno(), writer.fileno()), (-1, -1))
        self.assertIsNone(job._wake_reader)
        self.run_frames(job, 8)

    def test_empty_input_closed_from_feed_is_drained_without_another_worker_event(self):
        job, results = self.job(), []
        job.input_needed.connect(job.finish_input)
        job.frames_drained.connect(lambda: job.aggregate([]))
        job.statistics_ready.connect(results.append)
        job.start()
        self.wait(lambda: not job.is_running)
        self.assertEqual(results[0]['total_frames'], 0)

    def test_ordinary_qt_exec_delivers_frames_without_manual_process_events(self):
        job = self.job()
        loop, deadline, finished = QtCore.QEventLoop(), QtCore.QTimer(), []
        deadline.setSingleShot(True)
        deadline.timeout.connect(loop.quit)
        prepared, _ = inputs()
        prepared['settings'] = {}
        records = []
        job.frame_finished.connect(lambda index, record: records.append(record))
        job.frames_drained.connect(lambda: job.aggregate(records))
        job.done.connect(lambda: (finished.append(True), loop.quit()))
        job.start()
        job.submit(0, prepared)
        job.finish_input()
        deadline.start(3000)
        loop.exec_()
        deadline.stop()
        self.assertEqual(finished, [True])
        self.assertEqual(len(records), 1)

    def test_close_before_start_and_parent_destruction_release_channel(self):
        job = self.job()
        reader = job._wake_reader
        job.close()
        self.assertEqual(reader.fileno(), -1)
        parent = QtCore.QObject()
        child = EnsembleJob(parent)
        reader = child._wake_reader
        events = child._events
        parent.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.assertEqual(reader.fileno(), -1)
        self.assertIsNone(events._writer)
        child.close()  # A deleted Qt wrapper can still cancel its plain worker.

    def test_full_or_closed_wakeup_does_not_drop_the_queued_result(self):
        class FullWriter:
            def send(self, value):
                raise BlockingIOError()
            def close(self):
                pass
        events = _WakeEvents(FullWriter())
        events.put(('frame', 1))
        self.assertEqual(events.get_nowait(), ('frame', 1))
        events.close_writer()
        events.put(('done', None))
        self.assertEqual(events.get_nowait(), ('done', None))
        with self.assertRaises(Empty):
            events.get_nowait()
        reader, writer = _wakeup_sockets()
        events = _WakeEvents(writer)
        reader.close()
        events.put(('closed_receiver', True))
        self.assertEqual(events.get_nowait(), ('closed_receiver', True))
        events.close_writer()

    def test_parent_deleted_inside_frame_or_statistics_callback_stops_native_access(self):
        from threading import enumerate as threads
        for stage in ('frame', 'statistics'):
            with self.subTest(stage=stage):
                parent, deleted, done = QtCore.QObject(), [], []
                job = EnsembleJob(parent)
                self.addCleanup(job.close)
                prepared, _ = inputs()
                prepared['settings'] = {}
                records = []
                def destroy(*_arguments):
                    parent.deleteLater()
                    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
                    deleted.append(True)
                job.done.connect(lambda: done.append(True))
                if stage == 'frame':
                    job.frame_finished.connect(destroy)
                else:
                    job.frame_finished.connect(lambda index, record: records.append(record))
                    job.frames_drained.connect(lambda: job.aggregate(records))
                    job.statistics_ready.connect(destroy)
                job.start()
                job.submit(0, prepared)
                job.finish_input()
                self.wait(lambda: bool(deleted))
                self.wait(lambda: not any(t.is_alive() and t.name == 'InteractionInspectorTrajectory' for t in threads()))
                self.assertTrue(job._native_gone.is_set())
                self.assertFalse(job.is_running)
                self.assertEqual(done, [])

    def test_search_backend_rejects_nonplain_or_unknown_modes(self):
        class CustomString(str):
            pass
        for value in ('tree', '', None, True, 1, ['grid'], CustomString('grid')):
            with self.assertRaises(ValueError):
                EnsembleJob(search_backend=value)

    def test_worker_search_context_resets_before_capture_and_does_not_change_numpy_cache(self):
        from interaction_inspector import spatial
        original_compute, original_capture = ensemble_job.compute_analysis, ensemble_job.compact_record
        seen, captures = [], []
        previous_numpy = spatial._NUMPY
        first = [(str(i), (i/100., 0., 0.)) for i in range(100)]
        second = [('b'+str(i), (0., i/100., 0.)) for i in range(12)]
        def compute(payload, cancel=None):
            seen.append(spatial._SEARCH_BACKEND.get())
            list(spatial.nearby(first, second, 4.))
            return original_compute(payload, cancel=cancel)
        def capture(*args, **kwargs):
            captures.append(spatial._SEARCH_BACKEND.get())
            return original_capture(*args, **kwargs)
        with patch.object(spatial, '_numpy', side_effect=AssertionError('grid context imported NumPy')), \
                patch.object(ensemble_job, 'compute_analysis', side_effect=compute), \
                patch.object(ensemble_job, 'compact_record', side_effect=capture):
            self.run_frames(self.job(search_backend='grid'), 4)
        self.assertEqual(seen, ['grid']*4)
        self.assertEqual(captures, ['auto']*4)
        self.assertEqual(spatial._SEARCH_BACKEND.get(), 'auto')
        self.assertIs(spatial._NUMPY, previous_numpy)


if __name__ == '__main__':
    unittest.main()
