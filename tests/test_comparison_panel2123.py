"""Pair detail navigation retains each original source and unavailable state."""
from copy import deepcopy
import os
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.comparison_details_panel import ComparisonDetailsPanel
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None

from interaction_inspector.comparison_details import build_pair_details
from interaction_inspector.fingerprint import build_fingerprint
from tests.test_cross_comparison import record, add_contact, SEQUENCE


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class ComparisonDetailsPanelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.records = [record(), record('second', 'X', start=101)]
        add_contact(self.records[0], 3, 'hbond', 'candidate', 3.2)
        add_contact(self.records[0], 5, 'hydrophobic', 'matched', 3.8)
        add_contact(self.records[1], 103, 'hbond', 'matched', 2.9)
        add_contact(self.records[1], 105, 'hydrophobic', 'matched', 3.5)
        add_contact(self.records[1], 105, 'hydrophobic', 'matched', 3.7)
        self.matrix = build_fingerprint(self.records)
        self.comparison = build_pair_details(self.matrix)
        self.before = deepcopy((self.records, self.matrix, self.comparison))
        self.panel = ComparisonDetailsPanel(PluginTheme('#333333'))
        self.panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.panel.resize(850, 460)
        self.panel.show()
        self.pump()
        self.panel.set_comparison(self.comparison)
        self.pump()

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def tearDown(self):
        self.panel.close()
        self.panel.deleteLater()
        self.pump()
        self.assertEqual((self.records, self.matrix, self.comparison), self.before)

    def click(self, row, column=0):
        table = self.panel.table
        table.scrollToItem(table.item(row, column))
        self.pump()
        point = table.visualItemRect(table.item(row, column)).center()
        for event_type, buttons in ((QtCore.QEvent.MouseButtonPress, QtCore.Qt.LeftButton),
                                    (QtCore.QEvent.MouseButtonRelease, QtCore.Qt.NoButton)):
            self.app.sendEvent(table.viewport(), QtGui.QMouseEvent(event_type,
                QtCore.QPointF(point), QtCore.Qt.LeftButton, buttons, QtCore.Qt.NoModifier))
        self.pump()

    def test_set_comparison_emits_once_with_complete_original_feature(self):
        events = []
        p = self.panel
        p.feature_selected.connect(events.append)
        p.set_comparison(self.comparison)
        self.pump()
        self.assertEqual(len(events), 1)
        self.assertIs(events[0], self.comparison['features'][p._shown[0]])
        self.assertEqual(p.table.columnCount(), 6)
        self.assertEqual(p.table.rowCount(), 3)
        self.assertEqual(p.pair_caption.textFormat(), QtCore.Qt.PlainText)
        self.assertIn('first', p.pair_caption.toolTip())
        self.assertIn('second', p.pair_caption.toolTip())
        self.assertIn('矩阵总览', p.scope_note.text())

    def test_native_mouse_selects_shared_feature_with_both_source_rows_and_counts(self):
        p = self.panel
        events = []
        p.feature_selected.connect(events.append)
        view_row = next(i for i, source in enumerate(p._shown)
                        if p.comparison['features'][source]['change'] == 'shared')
        self.click(view_row)
        self.assertIs(events[-1], self.comparison['features'][p._shown[view_row]])
        self.assertEqual(events[-1]['reference_rows'], [1])
        self.assertEqual(events[-1]['target_rows'], [1, 2])
        self.assertEqual(p.table.item(view_row, 4).text(), '1 / 2')
        self.assertEqual(p.table.item(view_row, 5).text(), '3.80 / 3.50')
        self.assertIn('最近原子间距', p.table.item(view_row, 5).toolTip())
        self.assertIn('原始接触记录：2、3', p.table.item(view_row, 1).toolTip())

    def test_candidate_and_matched_are_distinct_rows_not_a_false_shared_contact(self):
        p = self.panel
        rows = [i for i, source in enumerate(p._shown)
                if p.comparison['features'][source]['type'] == 'hbond']
        self.assertEqual(len(rows), 2)
        self.assertEqual({p.table.item(i, 0).text() for i in rows}, {'仅体系 1', '仅体系 2'})
        self.assertTrue(any('候选' in p.table.item(i, 3).text() for i in rows))
        self.assertTrue(any('符合判据' in p.table.item(i, 3).text() for i in rows))

    def test_local_filters_search_both_numberings_and_empty_search_clears_evidence(self):
        p = self.panel
        events = []
        p.feature_selected.connect(events.append)
        p.filter_rows(mode='different')
        self.assertEqual(p.table.rowCount(), 2)
        self.assertTrue(all(self.comparison['features'][i]['change'] in ('new', 'lost') for i in p._shown))
        p.filter_rows(query='PHE105')
        self.assertEqual(p.table.rowCount(), 1)
        self.assertEqual(events[-1]['change'], 'shared')
        p.search.setText('DOES_NOT_EXIST')
        self.pump()
        self.assertEqual(p.table.rowCount(), 0)
        self.assertIsNone(events[-1])
        self.assertTrue(p.empty.isVisible())
        p.filter_rows(mode='shared')
        self.assertEqual(p.table.rowCount(), 1)
        self.assertEqual(events[-1]['reference_residue'][3], '5')

    def test_na_parameter_mismatch_preserves_source_text_unknown_counts_and_excludes_difference(self):
        target = deepcopy(self.records[1])
        target['parameters']['hbond_distance'] = 4.0
        comparison = build_pair_details(build_fingerprint([self.records[0], target]))
        before = deepcopy(comparison)
        p = self.panel
        p.set_comparison(comparison)
        p.filter_rows(mode='different')
        self.assertEqual(p.table.rowCount(), 0)
        p.filter_rows(query='ASP103', mode='unavailable')
        self.assertGreater(p.table.rowCount(), 0)
        self.assertTrue(all(p.table.item(i, 0).text() == '需核查 · NA' for i in range(p.table.rowCount())))
        self.assertTrue(any('—' in p.table.item(i, 4).text() for i in range(p.table.rowCount())))
        self.assertIn('参数', p.table.item(0, 0).toolTip())
        self.assertEqual(p.comparison, before)

    def test_no_contact_mutation_has_na_placeholder_and_never_zero_filled_unknown_side(self):
        sequence = SEQUENCE.copy()
        sequence[2] = 'GLU'
        comparison = build_pair_details(build_fingerprint([
            record(), record('mutation', 'X', sequence=sequence, start=101)]))
        before = deepcopy(comparison)
        p = self.panel
        p.set_comparison(comparison)
        p.filter_rows(mode='unavailable')
        self.assertEqual(p.table.rowCount(), 1)
        self.assertEqual(p.table.item(0, 4).text(), '0 / —')
        self.assertEqual(p.table.item(0, 5).text(), '— / —')
        self.assertIn('GLU 103', p.table.item(0, 2).text())
        self.assertIn('对应位点', p.table.item(0, 3).text())
        events = []
        p.feature_selected.connect(events.append)
        p.set_comparison(comparison)
        self.assertIsNone(events[-1]['type'])
        self.assertIsNone(events[-1]['status'])
        self.assertEqual(comparison, before)

    def test_clear_comparison_removes_all_previous_sources(self):
        p = self.panel
        events = []
        p.feature_selected.connect(events.append)
        p.clear_comparison()
        self.assertEqual(p.table.rowCount(), 0)
        self.assertEqual(p._shown, [])
        self.assertIsNone(p.comparison)
        self.assertIsNone(events[-1])
        self.assertFalse(p.pair_caption.toolTip())

    def test_embedded_short_pane_shows_the_first_data_row_without_outer_scrolling(self):
        p = self.panel
        events = []
        p.feature_selected.connect(events.append)
        selected = p._shown[p.table.currentRow()]
        p.set_embedded(True)
        p.resize(760, 150)
        self.pump()
        self.assertTrue(p.scope_note.isHidden())
        self.assertTrue(p.pair_caption.isHidden())
        self.assertTrue(p.summary.isHidden())
        self.assertTrue(p.summary.text())
        self.assertTrue(p.search.isVisible())
        self.assertTrue(p.table.isVisible())
        self.assertEqual(p.scroll.verticalScrollBar().value(), 0)
        self.assertEqual(p.scroll.verticalScrollBar().maximum(), 0)
        self.assertGreater(p.table.viewport().height(), 0)
        rectangle = p.table.visualItemRect(p.table.item(0, 0))
        rectangle.moveTopLeft(p.table.viewport().mapTo(p.scroll.viewport(), rectangle.topLeft()))
        self.assertTrue(p.scroll.viewport().rect().contains(rectangle),
                        (rectangle, p.scroll.viewport().rect()))
        p.set_embedded(False)
        self.pump()
        self.assertFalse(p.scope_note.isHidden())
        self.assertFalse(p.pair_caption.isHidden())
        self.assertFalse(p.summary.isHidden())
        self.assertEqual(p._shown[p.table.currentRow()], selected)
        self.assertEqual(events, [])

    def test_theme_and_compact_scroll_keep_controls_separate_and_source_selected(self):
        p = self.panel
        source = p._shown[p.table.currentRow()]
        events = []
        p.feature_selected.connect(events.append)
        for base in ('#333333', '#f0f0f0'):
            p.set_theme(PluginTheme(base))
            for width, height in ((760, 570), (350, 130)):
                p.resize(width, height)
                self.pump()
                self.assertEqual((p.width(), p.height()), (width, height))
                self.assertEqual(p.scroll.viewport().palette().color(QtGui.QPalette.Base).name(), base)
                self.assertEqual(p._shown[p.table.currentRow()], source)
                controls = (p.scope_note, p.pair_caption, p.search, p.filter, p.table, p.summary)
                rectangles = []
                for widget in controls:
                    rectangle = QtCore.QRect(widget.mapTo(p.content, QtCore.QPoint()), widget.size())
                    self.assertTrue(p.content.rect().contains(rectangle), (widget, rectangle, p.content.rect()))
                    self.assertGreater(rectangle.height(), 0)
                    for other, previous in rectangles:
                        self.assertFalse(rectangle.intersects(previous), (widget, other))
                    rectangles.append((widget, rectangle))
                p.scroll.ensureWidgetVisible(p.summary, 0, 0)
                self.pump()
                summary_rect = QtCore.QRect(p.summary.mapTo(p.scroll.viewport(), QtCore.QPoint()), p.summary.size())
                self.assertTrue(p.scroll.viewport().rect().contains(summary_rect))
        self.assertEqual(events, [])


if __name__ == '__main__':
    unittest.main()
