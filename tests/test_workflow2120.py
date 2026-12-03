"""Actual Inspector workflows: frozen exports, gestures and matrix navigation."""
from copy import deepcopy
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
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector import bridge, ui
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class WorkflowTests(unittest.TestCase):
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
            sleep(.002)

    def wait(self):
        end = monotonic()+25
        while self.graph._layout_job_key is not None:
            self.assertLess(monotonic(), end, 'Inspector diagram timed out')
            self.events(.003)
        self.events()

    def setUp(self):
        self.child = os.name == 'nt' and self.app.platformName() != 'windows'
        if self.child: return
        for value in list(bridge._RESULTS.values()): bridge.clear_result(value)
        cmd.reinitialize(); cmd.fab('AVDKLY', 'workflow_rec', chain='A')
        cmd.fragment('benzene', 'workflow_lig')
        center = cmd.get_atom_coords('workflow_rec and resi 3 and name CA')
        cmd.translate([center[0], center[1], center[2]+3.5], 'workflow_lig')
        self.temp = TemporaryDirectory()
        kind = QtCore.QSettings
        settings = kind(str(Path(self.temp.name)/'settings.ini'), kind.IniFormat)
        self.settings = patch.object(QtCore, 'QSettings', return_value=settings); self.settings.start()
        self.theme = patch.object(ui, 'host_background', return_value='#333333'); self.theme.start()
        self.owner = ui.Inspector(); self.owner.resize(850, 1000); self.owner.show()
        self.first = bridge.run_analysis('model workflow_rec', 'model workflow_lig', name='workflow_first')
        self.owner._commit_result(self.first); self.graph = self.owner.ligand_diagram
        self.owner.tabs.setCurrentWidget(self.graph); self.wait()
        self.original = [(a.index, tuple(a.coord), a.b, a.q, a.formal_charge)
                         for a in cmd.get_model('workflow_rec or workflow_lig').atom]

    def native(self):
        if not self.child: return False
        result = subprocess.run([sys.executable, '-m', 'unittest',
            'tests.test_workflow2120.WorkflowTests.'+self._testMethodName],
            cwd=Path(__file__).resolve().parents[1], env=dict(os.environ, QT_QPA_PLATFORM='windows'),
            capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=70)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        return True

    def tearDown(self):
        if self.child: return
        self.assertEqual([(a.index, tuple(a.coord), a.b, a.q, a.formal_charge)
                          for a in cmd.get_model('workflow_rec or workflow_lig').atom], self.original)
        self.owner._cancel_on_destroy()
        for name in ('display_timer', 'source_timer', 'debounce', 'reflow'): getattr(self.owner, name).stop()
        self.owner.close(); self.owner.deleteLater(); self.events()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.settings.stop(); self.theme.stop(); self.temp.cleanup()

    def alternate(self, name, shift=0.):
        cmd.create(name, 'workflow_lig'); cmd.translate([shift, 0, 0], name)
        result = bridge.run_analysis('model workflow_rec', 'model '+name, name='analysis_'+name)
        self.owner._commit_result(result); self.wait()
        return result

    def test_export_keeps_opening_snapshot_when_inspector_changes_system(self):
        if self.native(): return
        original_plan = deepcopy(self.graph._peptide_plan)
        self.graph.export_requested.emit(); self.events()
        dialog = self.owner.diagram_export_dialog
        self.assertIsNotNone(dialog); self.assertFalse(dialog.isModal())
        dialog.background.setCurrentIndex(1); dialog.width_spin.setValue(700)
        dialog.font_scale.setValue(130); dialog.line_scale.setValue(160)
        old_source = dialog.snapshot.source
        self.alternate('workflow_other', .4)
        self.assertEqual(dialog.snapshot.plan, original_plan)
        target = Path(self.temp.name)/'frozen.png'
        self.assertTrue(dialog.export(target))
        image = QtGui.QImage(str(target))
        self.assertFalse(image.isNull()); self.assertEqual(image.width(), 700)
        self.assertEqual(image.pixelColor(0, 0).alpha(), 0)
        self.assertEqual(image.text('Source'), old_source)
        self.assertEqual(image.text('Contact source indices'), ','.join(str(c['index']) for c in original_plan['contacts']))
        self.assertEqual(self.graph.theme.values['base'], '#333333')
        self.assertEqual(self.owner.theme.values['base'], '#333333')

    def test_open_export_during_a_held_gesture_does_not_cancel_or_commit_it(self):
        if self.native(): return
        self.graph.set_editing(True); self.wait()
        group = next(iter(self.graph.fragment_groups.values()))
        self.assertTrue(self.graph.begin_fragment_drag(group))
        self.graph.preview_fragment_move(group, 5., 3.)
        state = deepcopy(self.graph._editor.snapshot())
        self.owner.export_ligand_diagram(); self.events(.7)
        self.assertIsNone(self.owner.diagram_export_dialog)
        self.assertTrue(self.graph.has_active_drag())
        self.assertEqual(self.graph._editor.snapshot(), state)
        self.graph.cancel_fragment_preview()

    def test_three_system_menu_matrix_locates_original_source_contact(self):
        if self.native(): return
        self.alternate('workflow_second', .4); self.alternate('workflow_third', -.4)
        self.owner.fingerprint_action.trigger(); self.events()
        dialog = self.owner._tool_dialogs['fingerprint']; self.events()
        self.assertEqual(len(dialog.matrix['columns']), 2)
        dialog.systems.item(2).setCheckState(QtCore.Qt.Checked); self.events()
        self.assertIsNotNone(dialog.matrix, dialog.status.text())
        self.assertEqual(len(dialog.matrix['columns']), 3)
        matrix_before = deepcopy(dialog.matrix)
        found = False
        for row, row_index in enumerate(dialog._shown_rows):
            for column, cell in enumerate(dialog.matrix['rows'][row_index]['cells']):
                if cell['features']:
                    dialog._show_cell(row * len(dialog.matrix['columns']) + column, 1)
                    source = dialog._matrix_records[column]
                    original_index = dialog._source_rows[0]
                    dialog._locate(); self.events()
                    self.assertIs(self.owner.result, source)
                    self.assertEqual(self.owner.current_index, original_index)
                    found = True; break
            if found: break
        self.assertTrue(found)
        self.assertEqual(dialog.matrix, matrix_before)


if __name__ == '__main__':
    unittest.main()
