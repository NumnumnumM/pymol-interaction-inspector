"""Both diagram views expose real activity without retaining stale jobs."""
from copy import deepcopy
import os
from threading import Event
from time import perf_counter,sleep
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore,QtWidgets
    from interaction_inspector import ligand_diagram as module
    from interaction_inspector.diagram_job import report_layout_stage
    from interaction_inspector.theme import PluginTheme
    from tests.test_small_molecule_diagram import _fixture
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class DiagramProgressTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.graph=module.LigandDiagram()
        self.graph.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.graph.set_theme(PluginTheme('#333333'))
        self.graph.set_async_layout(True)
        self.graph.resize(900,700);self.graph.show()
        self.result=_fixture();self.before=deepcopy(self.result)
        self.release=Event()

    def wait(self,predicate,seconds=8):
        end=perf_counter()+seconds
        while not predicate() and perf_counter()<end:
            self.app.processEvents();sleep(.002)
        self.assertTrue(predicate())

    def tearDown(self):
        self.release.set();self.graph.cancel_layout()
        self.wait(lambda:not self.graph._layout_job.busy)
        if self.graph._expanded_dialog is not None:self.graph._expanded_dialog.close()
        self.graph.close();self.graph.deleteLater()
        self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        self.assertEqual(self.result,self.before)

    def held(self,*,fail=False):
        started=Event();original=module.build_small_molecule_model
        def build(*args,**kwargs):
            report_layout_stage('验证化学结构')
            started.set();self.release.wait(6.)
            report_layout_stage('结构已准备')
            if fail:raise ValueError('测试排布失败')
            return original(*args,**kwargs)
        return started,patch.object(module,'build_small_molecule_model',side_effect=build)

    def start(self):
        self.graph.set_rows(self.result,[0,1,2,3])

    def test_initial_progress_is_immediate_and_shared_with_midjob_window(self):
        started,hold=self.held()
        clock=[10.]
        with hold,patch.object(module,'monotonic',side_effect=lambda:clock[0]):
            self.start()
            self.assertTrue(self.graph.layout_progress_state()['active'])
            self.assertFalse(self.graph.progress_widget.isHidden())
            self.assertEqual((self.graph.progress_widget.bar.minimum(),self.graph.progress_widget.bar.maximum()),(0,0))
            text='\n'.join(item.toPlainText() for item in self.graph.scene.items()
                           if hasattr(item,'toPlainText'))
            self.assertNotIn('没有完整化学结构快照',text)
            self.assertNotIn('重新分析',text)
            self.wait(started.is_set)
            self.wait(lambda:self.graph.layout_progress_state()['stage']=='验证化学结构')
            self.graph.enlarge_diagram()
            window=self.graph._expanded_dialog
            self.assertIsNotNone(window)
            self.assertFalse(window.progress_widget.isHidden())
            self.assertFalse(window.export_button.isEnabled())
            clock[0]=12.5;self.graph.progress_changed.emit()
            self.assertEqual(self.graph.progress_widget.stage_label.text(),window.progress_widget.stage_label.text())
            self.assertIn('2.5',window.progress_widget.elapsed_label.text())
            for base in ('#eeeeee','#333333'):
                self.graph.set_theme(PluginTheme(base))
                self.assertEqual(window.progress_widget.palette().window().color().name(),base)
            self.release.set();self.wait(lambda:self.graph._layout_job_key is None)

    def test_success_and_cached_rebuild_hide_bars_without_scene_progress_items(self):
        self.start();self.wait(lambda:self.graph._layout_job_key is None)
        self.assertTrue(self.graph.has_diagram())
        self.assertEqual(self.graph.layout_progress_state()['status'],'complete')
        self.assertTrue(self.graph.progress_widget.isHidden())
        self.assertFalse(self.graph._progress_timer.isActive())
        self.graph.enlarge_diagram()
        self.assertTrue(self.graph._expanded_dialog.progress_widget.isHidden())
        self.graph._rebuild()
        self.assertFalse(self.graph.layout_progress_state()['active'])
        self.assertTrue(self.graph.progress_widget.isHidden())
        self.assertFalse(any('正在生成配体图' in item.toPlainText()
                             for item in self.graph.scene.items() if hasattr(item,'toPlainText')))

    def test_cancel_button_ignores_late_worker_stage_and_failure(self):
        started,hold=self.held(fail=True)
        with hold:
            self.start();self.wait(started.is_set)
            self.graph.progress_widget.cancel_button.click()
            self.assertEqual(self.graph.layout_progress_state()['status'],'cancelled')
            self.assertTrue(self.graph.progress_widget.isHidden())
            self.release.set();self.wait(lambda:not self.graph._layout_job.busy)
        self.assertEqual(self.graph.layout_progress_state()['status'],'cancelled')
        self.assertIn('已取消',self.graph.count_label.text())
        self.assertNotIn('上一张图',self.graph.count_label.text())

    def test_cancelled_first_generation_can_retry_when_returning_to_tab(self):
        started,hold=self.held()
        with hold:
            self.start();self.wait(started.is_set)
            self.assertNotIn('上一张图',self.graph.count_label.text())
            self.graph.cancel_layout()
            self.release.set();self.wait(lambda:not self.graph._layout_job.busy)
        self.graph.ensure_layout()
        self.assertTrue(self.graph.layout_progress_state()['active'])
        self.wait(lambda:self.graph._layout_job_key is None)
        self.assertTrue(self.graph.has_diagram())
        self.assertTrue(self.graph.progress_widget.isHidden())

    def test_failure_hides_both_bars_and_keeps_reason_visible(self):
        started,hold=self.held(fail=True)
        with hold:
            self.start();self.wait(started.is_set);self.graph.enlarge_diagram()
            window=self.graph._expanded_dialog
            self.release.set();self.wait(lambda:self.graph.layout_progress_state()['status']=='failed')
        self.assertTrue(self.graph.progress_widget.isHidden())
        self.assertTrue(window.progress_widget.isHidden())
        self.assertTrue(window.isVisible())
        self.assertIn('失败',window.context_label.text())
        self.assertIn('测试排布失败',window.hint.text())
        self.assertFalse(window.export_button.isEnabled())

    def test_deferred_or_cleared_source_releases_progress_and_timer(self):
        started,hold=self.held()
        with hold:
            self.start();self.wait(started.is_set)
            self.graph.set_rows(self.result,[0,1,2,3],defer=True)
            self.assertFalse(self.graph.layout_progress_state()['active'])
            self.assertTrue(self.graph.progress_widget.isHidden())
            self.assertFalse(self.graph._progress_timer.isActive())
            self.graph.set_rows(None,[])
            self.release.set();self.wait(lambda:not self.graph._layout_job.busy)
        self.assertEqual(self.graph.layout_progress_state()['status'],'idle')


if __name__=='__main__':unittest.main()
