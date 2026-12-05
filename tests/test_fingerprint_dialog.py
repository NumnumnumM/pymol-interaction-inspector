"""Typed native comparison: equal sources, provenance and unavailable evidence."""
from copy import deepcopy
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.fingerprint import KINDS
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None

from tests.test_cross_comparison import record, add_contact, SEQUENCE


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class FingerprintDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.records = [record(), record('second', 'X', start=101), record('third', 'Y', start=201)]
        add_contact(self.records[0], 3, status='candidate')
        add_contact(self.records[1], 103, status='matched')
        add_contact(self.records[1], 105, 'hydrophobic', 'matched', 3.8)
        add_contact(self.records[2], 203, status='matched')
        self.before = deepcopy(self.records)
        self.dialog = FingerprintDialog(records=self.records, theme=PluginTheme('#333333'))
        self.dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.dialog.show()
        self.pump()

    def pump(self):
        for _ in range(6):
            self.app.processEvents()

    def tearDown(self):
        self.dialog.close()
        self.dialog.deleteLater()
        self.pump()
        self.assertEqual(self.records, self.before)

    def select(self, number, system, kind=None):
        d = self.dialog
        source = next(i for i, row in enumerate(d.matrix['rows'])
                      if row['reference_residue'][3] == str(number))
        if source not in d._shown_rows:
            d.filter.setCurrentIndex(d.filter.findData('all'))
            self.pump()
        visible = d._shown_rows.index(source) * len(d.matrix['columns']) + system
        column = 1 if kind is None else KINDS.index(kind) + 2
        d.matrix_table.setCurrentCell(visible, column)
        self.pump()
        return visible, column

    def test_initial_pair_automatically_generates_six_explicit_type_columns(self):
        d = self.dialog
        self.assertIsNotNone(d.matrix, d.status.text())
        self.assertEqual(len(d.matrix['columns']), 2)
        self.assertEqual(d.matrix_table.columnCount(), len(KINDS) + 2)
        self.assertEqual(d.matrix_table.rowCount(), 4)
        self.assertEqual(d.mapping_table.rowCount(), 1)
        self.assertFalse(d.mapping_dialog.isVisible())
        self.assertFalse(d.extra_panel.isVisible())
        self.assertTrue(d.csv_button.isEnabled())
        self.assertEqual(d._selected(), [0, 1])

    def test_typed_cell_locates_the_original_system_record_and_contact_index(self):
        d = self.dialog
        events = []
        d.contact_requested.connect(events.append)
        visible, column = self.select(5, 1, 'hydrophobic')
        self.assertEqual(d.matrix_table.source_at(visible, column), (4, 1, 'hydrophobic'))
        self.assertEqual(d._source_rows, [1])
        d.locate_button.click()
        self.assertIs(events[0]['result'], self.records[1])
        self.assertEqual(events[0]['contact_index'], 1)
        self.assertTrue(d.measure.text())

    def test_comparable_empty_type_does_not_show_another_types_evidence(self):
        d = self.dialog
        self.select(3, 1, 'hbond')
        self.assertEqual(d._source_rows, [0])
        self.select(3, 1, 'hydrophobic')
        self.assertEqual(d._source_rows, [])
        self.assertEqual(d.evidence.rowCount(), 0)
        self.assertFalse(d.locate_button.isEnabled())
        self.assertNotIn('NA', d.cell_caption.text())

    def test_extra_system_selection_clears_stale_state_before_automatic_update(self):
        d = self.dialog
        self.select(5, 1, 'hydrophobic')
        d.systems.item(2).setCheckState(QtCore.Qt.Checked)
        self.assertIsNone(d.matrix)
        self.assertEqual(d._source_rows, [])
        self.assertEqual(d._matrix_records, [])
        self.assertFalse(d.csv_button.isEnabled())
        self.assertFalse(d.locate_button.isEnabled())
        self.pump()
        self.assertEqual(len(d.matrix['columns']), 3)
        self.assertEqual(d.matrix_table.rowCount(), 6)
        d.systems.item(2).setCheckState(QtCore.Qt.Unchecked)
        self.pump()
        self.assertEqual(len(d.matrix['columns']), 2)

    def test_four_sources_keep_each_source_contact_and_identity_separate(self):
        records = deepcopy(self.records) + [record('fourth', 'Z', start=301)]
        add_contact(records[3], 303, status='matched')
        before = deepcopy(records)
        d = self.dialog
        d.set_records(records)
        d.systems.item(2).setCheckState(QtCore.Qt.Checked)
        d.systems.item(3).setCheckState(QtCore.Qt.Checked)
        self.pump()
        self.assertEqual(len(d.matrix['columns']), 4)
        self.select(3, 3, 'hbond')
        events = []
        d.contact_requested.connect(events.append)
        d.locate_button.click()
        self.assertIs(events[0]['result'], records[3])
        self.assertEqual(events[0]['contact_index'], 0)
        self.assertEqual(records, before)

    def test_primary_replacement_does_not_retain_old_source_as_an_extra(self):
        d = self.dialog
        d.primary[1].setCurrentIndex(2)
        self.assertIsNone(d.matrix)
        self.pump()
        self.assertEqual(d._selected(), [0, 2])
        self.assertEqual([c['name'] for c in d.matrix['columns']], ['first', 'third'])
        self.assertEqual(d.systems.item(1).checkState(), QtCore.Qt.Unchecked)
        self.assertIs(d._matrix_records[1], self.records[2])

    def test_duplicate_primary_selection_rejects_old_matrix_and_recovers(self):
        d = self.dialog
        d.primary[1].setCurrentIndex(0)
        self.pump()
        self.assertIsNone(d.matrix)
        self.assertFalse(d.csv_button.isEnabled())
        self.assertFalse(d.locate_button.isEnabled())
        self.assertFalse(d.build_button.isEnabled())
        d.primary[1].setCurrentIndex(1)
        self.pump()
        self.assertIsNotNone(d.matrix, d.status.text())
        self.assertEqual(len(d.matrix['columns']), 2)

    def test_chain_change_invalidates_then_uses_explicit_na(self):
        d = self.dialog
        d.mapping_table.cellWidget(0, 2).setCurrentIndex(0)
        self.assertIsNone(d.matrix)
        self.assertFalse(d.json_button.isEnabled())
        self.pump()
        self.assertTrue(all(row['cells'][1]['state'] == 'unavailable' for row in d.matrix['rows']))
        self.assertTrue(d.issues_button.isVisible())
        self.select(3, 1, 'hbond')
        self.assertIn('NA', d.cell_caption.text())
        self.assertFalse(d.locate_button.isEnabled())

    def test_blocked_and_invalid_sources_do_not_hide_valid_original_evidence(self):
        records = deepcopy(self.records)
        records[1]['parameters']['hbond_distance'] = 4.
        del records[2]['chemical_structure']
        before = deepcopy(records)
        d = self.dialog
        d.set_records(records)
        d.systems.item(2).setCheckState(QtCore.Qt.Checked)
        self.pump()
        self.assertIsNotNone(d.matrix, d.status.text())
        self.assertEqual(d.matrix['rows'][2]['cells'][1]['state'], 'unavailable')
        self.assertEqual(d.matrix['rows'][2]['cells'][2]['state'], 'unavailable')
        self.select(3, 1, 'hbond')
        self.assertIn('NA', d.cell_caption.text())
        self.assertEqual(d._source_rows, [0])
        events = []
        d.contact_requested.connect(events.append)
        d.locate_button.click()
        self.assertIs(events[-1]['result'], records[1])
        self.assertEqual(events[-1]['contact_index'], 0)
        self.assertEqual(records, before)

    def test_mutation_with_no_contacts_is_na_and_discoverable(self):
        sequence = SEQUENCE.copy()
        sequence[2] = 'GLU'
        records = [record(), record('mutant', 'X', sequence, start=101)]
        d = self.dialog
        d.set_records(records)
        self.pump()
        d.filter.setCurrentIndex(d.filter.findData('unavailable'))
        self.pump()
        self.assertEqual(len(d._shown_rows), 1)
        self.select(3, 1, 'hbond')
        cell = d.matrix['rows'][2]['cells'][1]
        self.assertEqual(cell['mapping_status'], 'mutation')
        self.assertEqual(cell['features'], [])
        self.assertIn('NA', d.cell_caption.text())
        self.assertFalse(d.locate_button.isEnabled())
        self.assertEqual(d.matrix_table.columnSpan(1, 2), len(KINDS))

    def test_unmapped_insertion_is_inspectable_and_locates_its_original_record(self):
        target = record('target', 'X', SEQUENCE[:5] + ['ALA'] + SEQUENCE[5:], start=101)
        add_contact(target, 106, status='matched')
        # Parameter-incompatible original contacts must remain inspectable too.
        target['parameters']['hbond_distance'] = 4.
        records = [record(), target]
        before = deepcopy(records)
        d = self.dialog
        d.set_records(records)
        self.pump()
        self.assertTrue(d.matrix['columns'][1]['unmapped_contacts'])
        d.issues_button.click()
        self.pump()
        self.assertTrue(d.mapping_dialog.isVisible())
        self.assertEqual(d.tabs.currentIndex(), 2)
        row = next(i for i in range(d.issues.rowCount()) if '106' in d.issues.item(i, 1).text())
        events = []
        d.contact_requested.connect(events.append)
        d.issues.itemDoubleClicked.emit(d.issues.item(row, 1))
        self.pump()
        self.assertFalse(d.mapping_dialog.isVisible())
        self.assertIn('106', d.cell_caption.text())
        self.assertIn('NA', d.cell_caption.text())
        self.assertEqual(d._source_rows, [0])
        d.locate_button.click()
        self.assertIs(events[-1]['result'], target)
        self.assertEqual(events[-1]['contact_index'], 0)
        self.assertEqual(records, before)

    def test_same_type_candidate_and_matched_both_keep_original_contact_rows(self):
        records = deepcopy(self.records[:2])
        add_contact(records[1], 103, status='candidate', distance=3.4)
        add_contact(records[1], 103, 'hydrophobic', 'matched', distance=3.7)
        before = deepcopy(records)
        d = self.dialog
        d.set_records(records)
        self.pump()
        self.select(3, 1, 'hbond')
        self.assertEqual(d._source_rows, [0, 2])
        self.assertEqual(d.evidence.rowCount(), 2)
        self.select(3, 1)
        self.assertEqual(d._source_rows, [0, 2, 3])
        self.select(3, 1, 'hydrophobic')
        self.assertEqual(d._source_rows, [3])
        self.assertEqual(records, before)

    def test_clicking_former_current_cell_restores_source_after_unmapped_contact(self):
        reference = record()
        add_contact(reference, 3, status='candidate')
        target = record('target', 'X', SEQUENCE[:5] + ['ALA'] + SEQUENCE[5:], start=101)
        add_contact(target, 106, status='matched')
        records = [reference, target]
        before = deepcopy(records)
        d = self.dialog
        d.set_records(records)
        self.pump()
        visible, column = self.select(3, 0, 'hbond')
        self.assertEqual(d._active_column, 0)
        self.assertEqual(d._source_rows, [0])
        events = []
        d.contact_requested.connect(events.append)

        d.issues_button.click()
        self.pump()
        issue_row = next(i for i in range(d.issues.rowCount())
                         if '106' in d.issues.item(i, 1).text())
        d.issues.itemDoubleClicked.emit(d.issues.item(issue_row, 1))
        self.pump()
        self.assertEqual(d._active_column, 1)
        d.locate_button.click()
        self.assertIs(events[-1]['result'], target)
        self.assertEqual(events[-1]['contact_index'], 0)

        # A native click at the same coordinates must restore matrix evidence;
        # clearSelection alone leaves Qt's current index unchanged and misses it.
        table = d.matrix_table
        index = table.model().index(visible, column)
        table.scrollTo(index)
        self.pump()
        pos = table.visualRect(index).center()
        self.assertTrue(table.viewport().rect().contains(pos))
        for event_type, buttons in ((QtCore.QEvent.MouseButtonPress, QtCore.Qt.LeftButton),
                                    (QtCore.QEvent.MouseButtonRelease, QtCore.Qt.NoButton)):
            event = QtGui.QMouseEvent(event_type, QtCore.QPointF(pos), QtCore.Qt.LeftButton,
                                     buttons, QtCore.Qt.NoModifier)
            self.app.sendEvent(table.viewport(), event)
        self.pump()
        self.assertEqual(d._active_column, 0)
        self.assertEqual(d._source_rows, [0])
        d.locate_button.click()
        self.assertIs(events[-1]['result'], reference)
        self.assertEqual(events[-1]['contact_index'], 0)
        self.assertEqual(records, before)

    def test_filters_settings_theme_and_full_export_do_not_mutate_matrix_or_sources(self):
        d = self.dialog
        matrix = deepcopy(d.matrix)
        d.filter.setCurrentIndex(d.filter.findData('different'))
        self.pump()
        self.assertEqual(d.matrix_table.rowCount(), 4)
        d.search.setText('PHE5')
        self.pump()
        self.assertEqual(d.matrix_table.rowCount(), 2)
        d.mapping_button.click()
        self.pump()
        self.assertTrue(d.mapping_dialog.isVisible())
        d.mapping_dialog.hide()
        d.set_theme(PluginTheme('#f0f0f0'))
        self.pump()
        self.assertEqual(d.theme.background, '#f0f0f0')
        image = QtGui.QImage(d.size(), QtGui.QImage.Format_ARGB32)
        image.fill(QtCore.Qt.transparent)
        d.render(image)
        self.assertFalse(image.isNull())
        with TemporaryDirectory() as temp:
            path = Path(temp) / 'fingerprint.json'
            with patch.object(QtWidgets.QFileDialog, 'getSaveFileName', return_value=(str(path), 'JSON')):
                d.json_button.trigger()
            exported = json.loads(path.read_text(encoding='utf-8'))
            self.assertEqual(exported, matrix)
            self.assertEqual(len(exported['rows']), 20)
        self.assertEqual(d.matrix, matrix)

    def test_numbering_source_change_invalidates_and_relabels_without_reference_column(self):
        d = self.dialog
        d.reference.setCurrentIndex(1)
        self.assertIsNone(d.matrix)
        self.assertFalse(d.csv_button.isEnabled())
        self.pump()
        self.assertTrue(d.matrix['columns'][1]['is_reference'])
        self.assertEqual(d.matrix['rows'][0]['reference_residue'][3], '101')
        self.assertTrue(all('参考' not in d.matrix_table.horizontalHeaderItem(c).text()
                            for c in range(d.matrix_table.columnCount())))
        self.assertIn('second', d.numbering.text())

    def test_removing_numbering_source_falls_back_to_a_selected_system(self):
        d = self.dialog
        d.reference.setCurrentIndex(1)
        self.pump()
        self.assertEqual(d.reference.currentData(), 1)
        d.primary[1].setCurrentIndex(2)
        self.pump()
        self.assertEqual(d._selected(), [0, 2])
        self.assertIn(d.reference.currentData(), d._selected())
        self.assertEqual(d.reference.currentData(), 0)
        self.assertIsNotNone(d.matrix, d.status.text())

    def test_no_contact_pair_has_truthful_empty_state_and_all_sites_remain_available(self):
        d = self.dialog
        d.set_records([record(), record('second', 'X', start=101)])
        self.pump()
        self.assertIsNotNone(d.matrix, d.status.text())
        self.assertEqual(d.matrix_table.rowCount(), 0)
        self.assertFalse(d.locate_button.isEnabled())
        self.assertTrue(d.csv_button.isEnabled())
        self.assertTrue(d.cell_caption.text())
        d.filter.setCurrentIndex(d.filter.findData('all'))
        self.pump()
        self.assertEqual(d.matrix_table.rowCount(), 40)
        self.assertFalse(d.locate_button.isEnabled())

    def test_missing_second_system_gives_actionable_instruction(self):
        d = self.dialog
        d.set_records(self.records[:1])
        self.pump()
        self.assertIsNone(d.matrix)
        self.assertFalse(d.build_button.isEnabled())
        self.assertIn('分别分析', d.status.text())

    def test_system_list_background_matches_sidebar_in_dark_and_light_themes(self):
        d = self.dialog
        d.more_button.setChecked(True)
        self.pump()
        for base in ('#333333', '#f0f0f0'):
            d.set_theme(PluginTheme(base))
            self.pump()
            viewport = d.systems.viewport()
            self.assertEqual(viewport.palette().color(QtGui.QPalette.Base).name(), base)
            self.assertEqual(d.systems.palette().color(QtGui.QPalette.Text).name(), d.theme.values['text'])
            image = QtGui.QImage(viewport.size(), QtGui.QImage.Format_ARGB32)
            image.fill(QtCore.Qt.transparent)
            viewport.render(image)
            self.assertEqual(image.pixelColor(6, image.height() - 6).name(), base)

    def test_narrow_window_places_evidence_below_matrix_without_overlap(self):
        d = self.dialog
        d.resize(850, 620)
        self.pump()
        self.assertEqual(d.splitter.orientation(), QtCore.Qt.Vertical)
        matrix_area = d.splitter.widget(0).geometry()
        evidence_area = d.splitter.widget(1).geometry()
        self.assertLessEqual(matrix_area.bottom(), evidence_area.top())
        self.assertGreater(d.matrix_table.viewport().height(), 0)
        self.assertGreater(d.evidence.viewport().height(), 0)
        d.resize(1240, 800)
        self.pump()
        self.assertEqual(d.splitter.orientation(), QtCore.Qt.Horizontal)

    def test_compact_evidence_controls_stay_separate_with_more_systems_expanded(self):
        d = self.dialog
        self.select(3, 1, 'hbond')
        controls = [('caption', d.cell_caption), ('evidence', d.evidence),
                    ('measure', d.measure), ('locate', d.locate_button)]
        headings = [label for label in d.evidence_pane.findChildren(QtWidgets.QLabel)
            if label not in (d.cell_caption, d.measure)]
        controls += [('heading_' + str(i), label) for i, label in enumerate(headings)]
        for expanded in (False, True):
            d.more_button.setChecked(expanded)
            for width, height in ((850, 600), (760, 570)):
                with self.subTest(size=(width, height), more_systems=expanded):
                    d.resize(width, height)
                    self.pump()
                    self.assertEqual((d.width(), d.height()), (width, height))
                    self.assertEqual(d.splitter.orientation(), QtCore.Qt.Vertical)
                    rectangles = []
                    for name, widget in controls:
                        self.assertTrue(widget.isVisible(), name)
                        rectangle = QtCore.QRect(widget.mapTo(d.evidence_pane, QtCore.QPoint()),
                                                 widget.size())
                        self.assertGreater(rectangle.width(), 0, name)
                        self.assertGreater(rectangle.height(), 0, name)
                        self.assertTrue(d.evidence_pane.rect().contains(rectangle),
                                        (name, rectangle, d.evidence_pane.rect()))
                        for previous_name, previous_rect in rectangles:
                            self.assertFalse(rectangle.intersects(previous_rect),
                                             (name, previous_name, rectangle, previous_rect))
                        rectangles.append((name, rectangle))
                    self.assertGreater(d.evidence.viewport().height(), 0)
                    for widget in (d.measure, d.locate_button):
                        d.evidence_scroll.ensureWidgetVisible(widget, 0, 0)
                        self.pump()
                        viewport = d.evidence_scroll.viewport()
                        visible = QtCore.QRect(widget.mapTo(viewport, QtCore.QPoint()), widget.size())
                        self.assertTrue(viewport.rect().contains(visible),
                                        (widget.objectName() or widget.text(), visible, viewport.rect()))


if __name__ == '__main__':
    unittest.main()
