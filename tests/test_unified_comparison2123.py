"""One entry shares matrix/details selections and exact source navigation."""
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
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge, ui
    from interaction_inspector.fingerprint import KINDS
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None

from tests.test_cross_comparison import record, add_contact, SEQUENCE


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class UnifiedMenuTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        class HiddenWindows(QtCore.QObject):
            def eventFilter(self, obj, event):
                if event.type() == QtCore.QEvent.Polish and isinstance(obj, QtWidgets.QWidget) and obj.isWindow():
                    obj.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
                return False
        cls.hidden = HiddenWindows()
        cls.app.installEventFilter(cls.hidden)

    @classmethod
    def tearDownClass(cls):
        cls.app.removeEventFilter(cls.hidden)

    def events(self, seconds=.025):
        until = monotonic()+seconds
        while True:
            self.app.processEvents()
            if monotonic() >= until:
                return
            sleep(.002)

    def setUp(self):
        self.child = os.name == 'nt' and self.app.platformName() != 'windows'
        if self.child:
            return
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.fab('AVDKLY', 'unified_rec', chain='A')
        cmd.fragment('benzene', 'unified_lig')
        point = cmd.get_atom_coords('unified_rec and resi 3 and name CA')
        cmd.translate([point[0], point[1], point[2]+3.5], 'unified_lig')
        cmd.create('unified_lig2', 'unified_lig')
        cmd.translate([.4, 0, 0], 'unified_lig2')
        self.original = self.atoms()
        self.temp = TemporaryDirectory()
        kind = QtCore.QSettings
        settings = kind(str(Path(self.temp.name)/'settings.ini'), kind.IniFormat)
        self.settings = patch.object(QtCore, 'QSettings', return_value=settings)
        self.settings.start()
        self.theme = patch.object(ui, 'host_background', return_value='#333333')
        self.theme.start()
        self.owner = ui.Inspector()
        self.owner.resize(850, 1000)
        self.owner.show()
        self.records = []
        for i, ligand in enumerate(('unified_lig', 'unified_lig2')):
            result = bridge.run_analysis('model unified_rec', 'model '+ligand, name='ia_unified_'+str(i))
            self.records.append(result)
            self.owner._commit_result(result)
        self.events()

    def atoms(self):
        return [(a.model if hasattr(a, 'model') else '', a.index, tuple(a.coord), a.b, a.q, a.formal_charge)
                for a in cmd.get_model('unified_rec or unified_lig or unified_lig2').atom]

    def native(self):
        if not self.child:
            return False
        result = subprocess.run([sys.executable, '-m', 'unittest',
            'tests.test_unified_comparison2123.UnifiedMenuTests.'+self._testMethodName],
            cwd=Path(__file__).resolve().parents[1], env=dict(os.environ, QT_QPA_PLATFORM='windows'),
            capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=70)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        return True

    def tearDown(self):
        if self.child:
            return
        self.assertEqual(self.atoms(), self.original)
        self.owner._close_extended_tools()
        self.owner._cancel_on_destroy()
        for name in ('display_timer', 'source_timer', 'debounce', 'reflow'):
            getattr(self.owner, name).stop()
        self.owner.close()
        self.owner.deleteLater()
        self.events()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.settings.stop()
        self.theme.stop()
        self.temp.cleanup()

    def test_menu_contains_three_distinct_tools_and_only_one_comparison_action(self):
        if self.native():
            return
        owner = self.owner
        self.assertNotIn('批量分析与配体对比…', [a.text() for a in owner.options_menu.actions()])
        self.assertFalse(hasattr(owner, 'open_batch_comparison'))
        actions = [action for action in owner.analysis_tools_menu.actions() if not action.isSeparator()]
        self.assertEqual([a.text() for a in actions],
                         ['配体接触对比…', '多构象接触统计…', '界面埋藏面积…'])
        self.assertIs(owner.comparison_action, owner.cross_comparison_action)
        self.assertIs(owner.comparison_action, owner.fingerprint_action)
        self.assertIn('不同配体', owner.comparison_action.toolTip())
        self.assertIn('同一体系', owner.ensemble_action.toolTip())
        owner.comparison_action.trigger()
        self.events()
        self.assertEqual(set(owner._tool_dialogs), {'fingerprint'})
        dialog = owner._tool_dialogs['fingerprint']
        self.assertIsNotNone(dialog.matrix)
        self.assertEqual(dialog.result_views.count(), 2)

    def test_old_entry_routes_reuse_one_window_and_keep_the_current_selections(self):
        if self.native():
            return
        owner = self.owner
        dialog = owner.open_fingerprint(view='matrix')
        self.events()
        dialog.reference.setCurrentIndex(1)
        self.events()
        selected = dialog._selected()
        numbering = dialog.reference.currentData()
        matrix = dialog.matrix
        owner.open_cross_comparison()
        self.events()
        self.assertIs(owner._tool_dialogs['fingerprint'], dialog)
        self.assertEqual(dialog.result_views.currentIndex(), 1)
        self.assertEqual(dialog._selected(), selected)
        self.assertEqual(dialog.reference.currentData(), numbering)
        self.assertIs(dialog.matrix, matrix)
        owner.comparison_action.trigger()
        self.events()
        self.assertEqual(dialog.result_views.currentIndex(), 1)
        owner.open_fingerprint(view='matrix')
        self.events()
        self.assertEqual(dialog.result_views.currentIndex(), 0)
        self.assertEqual(set(owner._tool_dialogs), {'fingerprint'})

    def test_details_view_uses_exact_source_rows_and_switches_back_without_reanalysis(self):
        if self.native():
            return
        dialog = self.owner.open_fingerprint(view='details')
        self.events()
        model = dialog.matrix
        snapshot = deepcopy(model)
        pair = dialog.pair_comparison
        feature_index = next(i for i, feature in enumerate(pair['features']) if feature['target_rows'])
        feature = pair['features'][feature_index]
        row = dialog.details_panel._shown.index(feature_index)
        dialog.details_panel.table.setCurrentCell(row, 0)
        self.events()
        dialog.evidence_system.setCurrentIndex(dialog.evidence_system.findData(feature['target_column']))
        self.events()
        self.assertEqual(dialog._source_rows, feature['target_rows'])
        payloads = []
        dialog.contact_requested.connect(payloads.append)
        dialog.locate_button.click()
        self.events()
        expected_record = dialog._matrix_records[feature['target_column']]
        self.assertIs(payloads[-1]['result'], expected_record)
        self.assertIs(self.owner.result, expected_record)
        self.assertIn(payloads[-1]['contact_index'], feature['target_rows'])
        with patch('interaction_inspector.fingerprint_dialog.build_fingerprint', side_effect=AssertionError('unexpected analysis')):
            dialog.set_view('matrix')
            self.events()
            row, col = dialog.matrix_table.currentRow(), dialog.matrix_table.currentColumn()
            source_row, source_column, kind = dialog.matrix_table.source_at(row, col)
            cell = model['rows'][source_row]['cells'][source_column]
            expected = sorted({i for value in cell['observed_features'] if kind is None or value['type'] == kind
                               for i in value['source_rows']})
            self.assertEqual(dialog._active_column, source_column)
            self.assertEqual(dialog._source_rows, expected)
            dialog.set_view('details')
            self.events()
        self.assertIs(dialog.matrix, model)
        self.assertEqual(model, snapshot)


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class UnifiedEvidenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def pump(self):
        for _ in range(6):
            self.app.processEvents()

    def make(self, records):
        dialog = FingerprintDialog(records=records, theme=PluginTheme('#333333'))
        dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        dialog.show()
        self.addCleanup(self.destroy, dialog)
        self.pump()
        dialog.set_view('details')
        self.pump()
        return dialog

    def destroy(self, dialog):
        dialog.close()
        dialog.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def test_parameter_mismatch_is_na_in_both_views_and_keeps_original_evidence(self):
        records = [record(), record('second', 'X', start=101)]
        add_contact(records[0], 3, status='matched')
        add_contact(records[1], 103, status='candidate')
        records[1]['parameters']['hbond_distance'] = 4.
        before = deepcopy(records)
        dialog = self.make(records)
        self.assertTrue(all(row['cells'][1]['state'] == 'unavailable' for row in dialog.matrix['rows']))
        self.assertTrue(all(f['change'] == 'unavailable' for f in dialog.pair_comparison['features']))
        index = next(i for i, f in enumerate(dialog.pair_comparison['features']) if f['target_rows'])
        feature = dialog.pair_comparison['features'][index]
        dialog.details_panel.table.setCurrentCell(dialog.details_panel._shown.index(index), 0)
        self.pump()
        dialog.evidence_system.setCurrentIndex(dialog.evidence_system.findData(feature['target_column']))
        self.pump()
        self.assertIn('NA', dialog.cell_caption.text())
        self.assertEqual(dialog._source_rows, [0])
        payloads = []
        dialog.contact_requested.connect(payloads.append)
        dialog.locate_button.click()
        self.assertIs(payloads[-1]['result'], records[1])
        self.assertEqual(payloads[-1]['contact_index'], 0)
        self.assertEqual(records, before)

    def test_unmapped_detail_retains_source_and_empty_filter_disables_old_location(self):
        target = record('inserted', 'X', SEQUENCE[:5]+['ALA']+SEQUENCE[5:], start=101)
        add_contact(target, 106, status='matched')
        records = [record(), target]
        before = deepcopy(records)
        dialog = self.make(records)
        index = next(i for i, f in enumerate(dialog.pair_comparison['features']) if f.get('target_unmapped') is not None)
        feature = dialog.pair_comparison['features'][index]
        dialog.details_panel.table.setCurrentCell(dialog.details_panel._shown.index(index), 0)
        self.pump()
        dialog.evidence_system.setCurrentIndex(dialog.evidence_system.findData(feature['target_column']))
        self.pump()
        self.assertEqual(dialog._source_rows, [0])
        self.assertIn('NA', dialog.cell_caption.text())
        payloads = []
        dialog.contact_requested.connect(payloads.append)
        dialog.locate_button.click()
        self.assertIs(payloads[-1]['result'], target)
        self.assertEqual(payloads[-1]['contact_index'], 0)
        dialog.details_panel.search.setText('不存在的残基XYZ')
        self.pump()
        self.assertEqual(dialog.details_panel.table.rowCount(), 0)
        self.assertEqual(dialog._source_rows, [])
        self.assertFalse(dialog.locate_button.isEnabled())
        self.assertEqual(records, before)


if __name__ == '__main__':
    unittest.main()
