"""Shared comparison table helpers and unified FingerprintDialog details-view regressions."""
from copy import deepcopy
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from interaction_inspector.qt_compat import QtCore, QtWidgets
    from interaction_inspector.comparison_widgets import _table, _item, _STATES
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None
from tests.test_cross_comparison import record, add_contact


@unittest.skipIf(QtWidgets is None, 'Qt runtime required')
class ComparisonWidgetsAndDetailsDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.first = record()
        self.second = record('second', 'X', start=101)
        add_contact(self.first, 3)
        add_contact(self.first, 5, 'hydrophobic', 'matched')
        add_contact(self.second, 103)
        add_contact(self.second, 108, 'salt_bridge', 'matched', 4.2)
        self.source = deepcopy((self.first, self.second))
        self.dialog = FingerprintDialog(records=[self.first, self.second], theme=PluginTheme('#333333'))
        self.dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.dialog.set_view('details')
        self.dialog.show()
        self.pump()

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def tearDown(self):
        self.dialog.close()
        self.dialog.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.assertEqual((self.first, self.second), self.source)

    def test_shared_table_item_and_states_helpers(self):
        table = _table(['A', 'B'])
        self.addCleanup(table.deleteLater)
        self.assertEqual(table.columnCount(), 2)
        self.assertEqual(table.selectionBehavior(), QtWidgets.QAbstractItemView.SelectRows)
        self.assertEqual(table.editTriggers(), QtWidgets.QAbstractItemView.NoEditTriggers)
        cell = _item('示例值')
        self.assertEqual(cell.text(), '示例值')
        self.assertEqual(cell.toolTip(), '示例值')
        for key in ('same', 'mutation', 'chemistry', 'missing_target', 'unmapped_chain'):
            self.assertIn(key, _STATES)

    def test_details_view_filter_locate_and_theme(self):
        dialog = self.dialog
        panel = dialog.details_panel
        self.assertIsNotNone(panel.comparison)
        self.assertEqual(panel.comparison['counts'], dict(shared=1, new=1, lost=1, unavailable=0))
        events = []
        dialog.contact_requested.connect(events.append)
        panel.filter.setCurrentIndex(panel.filter.findData('different'))
        self.pump()
        self.assertEqual(panel.table.rowCount(), 2)
        # Select the 'new' feature (only in System 2 / second)
        new_row = next(i for i, idx in enumerate(panel._shown) if panel.comparison['features'][idx]['change'] == 'new')
        panel.table.selectRow(new_row)
        self.pump()
        self.assertTrue(dialog.locate_button.isEnabled())
        dialog.locate_button.click()
        self.assertIs(events[0]['result'], self.second)
        self.assertEqual(events[0]['contact_index'], 1)
        dialog.set_theme(PluginTheme('#f0f0f0'))
        self.pump()
        self.assertEqual(dialog.theme.background, '#f0f0f0')
        self.assertEqual(panel.table.rowCount(), 2)

    def test_json_export_uses_completed_details_snapshot(self):
        dialog = self.dialog
        with TemporaryDirectory() as temp:
            path = str(Path(temp) / 'details.json')
            with patch.object(QtWidgets.QFileDialog, 'getSaveFileName', return_value=(path, 'JSON')):
                dialog._export('json')
            exported = json.loads(Path(path).read_text(encoding='utf-8'))
            self.assertEqual(exported['counts'], dialog.details_panel.comparison['counts'])
            self.assertEqual(exported['reference_label'], dialog.details_panel.comparison['reference_label'])
            self.assertEqual(exported['target_label'], dialog.details_panel.comparison['target_label'])

    def test_unknown_rules_missing_second_record_and_changed_chemistry(self):
        first, second = deepcopy(self.first), deepcopy(self.second)
        first['rules_version'] = second['rules_version'] = 'unknown'
        self.dialog.set_records([first, second])
        self.pump()
        self.assertIsNone(self.dialog.matrix)
        self.assertIn('规则版本未知', self.dialog.status.text())

        self.dialog.set_records([self.first])
        self.pump()
        self.assertIsNone(self.dialog.matrix)

        changed = deepcopy(self.second)
        for atom in changed['chemical_structure']['atoms']:
            if atom['id'] in changed['chemical_structure']['ids_a']:
                atom['formal_charge'] = 1
        self.dialog.set_records([self.first, changed])
        self.pump()
        self.assertIsNotNone(self.dialog.matrix)
        self.assertTrue(all(row['cells'][1]['state'] == 'unavailable' for row in self.dialog.matrix['rows']))
        self.assertTrue(all(row['cells'][1]['mapping_status'] == 'chemistry' for row in self.dialog.matrix['rows']))


if __name__ == '__main__':
    unittest.main()
