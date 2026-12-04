"""Real worker stages follow the same cancellation lease as layout results."""
import os
from threading import Event, get_ident
from time import perf_counter, sleep
import unittest

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector.diagram_job import LayoutJob, report_layout_stage
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class LayoutJobProgressTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.job = LayoutJob(defer_start=True)

    def pump(self,predicate):
        end = perf_counter()+5.
        while not predicate() and perf_counter()<end:
            self.app.processEvents(); sleep(.001)
        self.assertTrue(predicate())

    def tearDown(self):
        self.job.cancel()
        self.job.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)

    def test_worker_phase_is_delivered_on_gui_and_result_is_unchanged(self):
        stages=[];results=[];threads=[];release=Event();main=get_ident()
        self.job.progress.connect(lambda key,text:stages.append((key,text,get_ident())))
        self.job.finished.connect(lambda key,value:results.append((key,value)))
        def compute():
            threads.append(get_ident()); report_layout_stage('优化残基布局')
            release.wait(3.); return {'unchanged':[1,2,3]}
        try:
            self.job.request('current',compute)
            self.pump(lambda:bool(stages))
            self.assertEqual(stages,[('current','优化残基布局',main)])
            self.assertTrue(all(thread!=main for thread in threads))
            self.assertTrue(self.job.busy)
            release.set(); self.pump(lambda:bool(results))
            self.assertEqual(results,[('current',{'unchanged':[1,2,3]})])
        finally:
            release.set()

    def test_superseded_worker_cannot_publish_late_phase_or_old_result(self):
        started=Event();release=Event();stages=[];results=[]
        self.job.progress.connect(lambda key,text:stages.append((key,text)))
        self.job.finished.connect(lambda key,value:results.append((key,value)))
        def old():
            started.set(); release.wait(3.)
            report_layout_stage('过期阶段'); return 'old'
        def current():
            report_layout_stage('当前阶段'); return 'latest'
        try:
            self.job.request('old',old); self.pump(started.is_set)
            self.job.request('latest',current); release.set()
            self.pump(lambda:bool(results))
            self.assertEqual(results,[('latest','latest')])
            self.assertEqual(stages,[('latest','当前阶段')])
        finally:
            release.set()

    def test_cancel_from_phase_handler_suppresses_already_queued_completion(self):
        stages=[];results=[]
        def cancel(key,text):
            stages.append(text); self.job.cancel()
        self.job.progress.connect(cancel)
        self.job.finished.connect(lambda *args:results.append(args))
        def compute():
            report_layout_stage('准备图形'); return 'must not publish'
        self.job.request('cancel',compute)
        self.pump(lambda:bool(stages) and not self.job.busy)
        self.assertEqual(stages,['准备图形'])
        self.assertEqual(results,[])

    def test_failure_and_next_request_keep_stage_context_independent(self):
        stages=[];failures=[];results=[]
        self.job.progress.connect(lambda key,text:stages.append((key,text)))
        self.job.failed.connect(lambda key,text:failures.append((key,text)))
        self.job.finished.connect(lambda key,value:results.append((key,value)))
        def fail():
            report_layout_stage('准备结构'); raise ValueError('expected layout failure')
        self.job.request('failed',fail); self.pump(lambda:bool(failures))
        self.assertEqual(failures,[('failed','expected layout failure')])
        self.assertEqual(stages,[('failed','准备结构')])
        report_layout_stage('GUI outside worker')
        self.job.request('next',lambda:42); self.pump(lambda:bool(results))
        self.assertEqual(results,[('next',42)])
        self.assertEqual(stages,[('failed','准备结构')])


if __name__=='__main__':
    unittest.main()
