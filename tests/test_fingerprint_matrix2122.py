"""The typed projection preserves source evidence and explicit NA semantics."""
from copy import deepcopy
import os
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.fingerprint_matrix import TypedFingerprintTable, COLORS
    from interaction_inspector.theme import PluginTheme, _contrast
except ImportError:
    QtWidgets = None

from interaction_inspector.fingerprint import KINDS, TYPE_NAMES, build_fingerprint
from tests.test_cross_comparison import record, add_contact, SEQUENCE


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class TypedFingerprintTableTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.records = [record(), record('second', 'X', start=101), record('third', 'Y', start=201)]
        add_contact(self.records[0], 3, 'hbond', 'candidate', 3.1)
        add_contact(self.records[0], 3, 'hbond', 'matched', 2.8)
        add_contact(self.records[1], 103, 'hbond', 'matched', 2.9)
        add_contact(self.records[1], 105, 'hydrophobic', 'matched', 3.8)
        self.matrix = build_fingerprint(self.records)
        self.original_records, self.original_matrix = deepcopy(self.records), deepcopy(self.matrix)
        self.table = TypedFingerprintTable(PluginTheme('#333333'))
        self.table.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.table.resize(1000, 450)
        self.table.show()
        self.pump()

    def pump(self):
        for _ in range(3):
            self.app.processEvents()

    def tearDown(self):
        self.table.close()
        self.table.deleteLater()
        self.pump()
        self.assertEqual(self.records, self.original_records)
        self.assertEqual(self.matrix, self.original_matrix)

    def test_type_axes_group_source_labels_and_reordered_residues(self):
        t = self.table
        t.set_matrix(self.matrix, [4, 2])
        self.assertEqual(t.columnCount(), len(KINDS) + 2)
        self.assertEqual(t.rowCount(), 6)
        self.assertEqual([t.horizontalHeaderItem(c).text() for c in range(2, len(KINDS) + 2)],
                         [TYPE_NAMES[k] for k in KINDS])
        self.assertEqual(t.rowSpan(0, 0), 3)
        self.assertEqual(t.item(0, 0).text(), 'PHE 5')
        self.assertEqual(t.item(3, 0).text(), 'ASP 3')
        self.assertEqual(t.item(4, 1).text(), self.matrix['columns'][1]['label'])
        self.assertIn('ASP 103', t.item(4, 1).toolTip())
        self.assertIn('X链', t.item(4, 1).toolTip())
        self.assertEqual(t.source_at(4, 2), (2, 1, 'hbond'))
        self.assertEqual(t.source_at(2, 7), (4, 2, 'water_bridge'))
        self.assertEqual(t.source_at(4, 1), (2, 1, None))

    def test_user_selection_of_empty_type_retains_type_and_original_source(self):
        t = self.table
        t.set_matrix(self.matrix, [2, 4])
        changes = []
        t.currentCellChanged.connect(lambda r, c, *_: changes.append(t.source_at(r, c)))
        index = t.model().index(1, 3)
        pos = t.visualRect(index).center()
        for event_type, buttons in ((QtCore.QEvent.MouseButtonPress, QtCore.Qt.LeftButton),
                                    (QtCore.QEvent.MouseButtonRelease, QtCore.Qt.NoButton)):
            event = QtGui.QMouseEvent(event_type, QtCore.QPointF(pos), QtCore.Qt.LeftButton,
                                     buttons, QtCore.Qt.NoModifier)
            self.app.sendEvent(t.viewport(), event)
        self.pump()
        self.assertEqual(changes[-1], (2, 1, 'hydrophobic'))
        self.assertEqual(t.item(1, 3).text(), '—')
        self.assertIn('该类型无接触', t.item(1, 3).toolTip())
        self.assertEqual(t.source_at(1, 2), (2, 1, 'hbond'))

    def test_na_spans_six_types_and_preserves_mutation_reason(self):
        sequence = SEQUENCE.copy()
        sequence[2] = 'GLU'
        changed = record('mutated', 'Z', sequence=sequence, start=101)
        add_contact(changed, 103, 'hbond', 'matched')
        matrix = build_fingerprint([self.records[0], changed])
        self.table.set_matrix(matrix, [2])
        self.assertEqual(self.table.columnSpan(1, 2), len(KINDS))
        self.assertEqual(self.table.item(1, 2).text(), 'NA · 不可比较')
        self.assertIn(matrix['rows'][2]['cells'][1]['reason'], self.table.item(1, 2).toolTip())
        self.assertIn('GLU 103', self.table.item(1, 2).toolTip())
        for column in range(2, 8):
            self.assertEqual(self.table.source_at(1, column), (2, 1, None))
        self.assertEqual(self.table.source_at(0, 2), (2, 0, 'hbond'))

    def test_matched_and_candidate_paint_as_distinct_coexisting_marks(self):
        t = self.table
        t.set_matrix(self.matrix, [2])
        self.pump()
        rect = t.visualRect(t.model().index(0, 2))
        image = QtGui.QImage(t.viewport().size(), QtGui.QImage.Format_ARGB32)
        image.fill(QtCore.Qt.transparent)
        t.viewport().render(image)
        # Both marks share one type, but only one has a filled interior.
        color = QtGui.QColor(COLORS['hbond'])
        center_y = rect.center().y()
        near_type_color = []
        for x in range(rect.left() + 4, rect.right() - 3):
            actual = image.pixelColor(x, center_y)
            distance = sum(abs(a - b) for a, b in zip(actual.getRgb()[:3], color.getRgb()[:3]))
            if distance < 50:
                near_type_color.append(x)
        self.assertGreater(len(near_type_color), 12)
        gaps = [b - a for a, b in zip(near_type_color, near_type_color[1:])]
        self.assertTrue(any(gap > 6 for gap in gaps), near_type_color)
        self.assertIn('候选', t.item(0, 2).toolTip())
        self.assertIn('符合判据', t.item(0, 2).toolTip())
        self.assertIn('供受体', t.item(0, 2).toolTip())

    def test_repopulation_removes_old_spans_and_emits_no_partial_selection(self):
        changed = deepcopy(self.matrix)
        changed['rows'][2]['cells'][1]['state'] = 'unavailable'
        changed['rows'][2]['cells'][1]['reason'] = '参数不同'
        t = self.table
        events = []
        t.currentCellChanged.connect(lambda *a: events.append(a))
        t.set_matrix(changed, [2])
        self.assertEqual(t.columnSpan(1, 2), len(KINDS))
        t.setCurrentCell(1, 2)
        self.assertEqual(len(events), 1)
        t.set_matrix(self.matrix, [4])
        self.assertEqual(len(events), 1)
        self.assertEqual(t.columnSpan(1, 2), 1)
        self.assertEqual(t.source_at(1, 3), (4, 1, 'hydrophobic'))
        t.clear_matrix()
        self.assertEqual(t.rowCount(), 0)
        self.assertIsNone(t.source_at(0, 2))
        t.set_matrix(self.matrix, [])
        self.assertEqual(t.columnCount(), len(KINDS) + 2)
        self.assertEqual(t.rowCount(), 0)
        for row, col in ((-1, 0), (0, -1), (0, len(KINDS) + 2), (100, 2)):
            self.assertIsNone(t.source_at(row, col))

    def test_background_follows_sidebar_and_narrow_window_scrolls_locally(self):
        t = self.table
        t.set_matrix(self.matrix, [2, 4])
        t.resize(600, 300)
        for base in ('#333333', '#f0f0f0'):
            t.set_theme(PluginTheme(base))
            self.pump()
            self.assertEqual(t.viewport().palette().color(QtGui.QPalette.Base).name(), base)
            self.assertGreater(t.horizontalScrollBar().maximum(), 0)
            self.assertEqual(t.width(), 600)
            image = QtGui.QImage(t.viewport().size(), QtGui.QImage.Format_ARGB32)
            image.fill(QtCore.Qt.transparent)
            t.viewport().render(image)
            self.assertEqual(image.pixelColor(8, image.height() - 8).name(), base)

    def test_type_colors_remain_legible_on_light_headers_bars_and_selection(self):
        t = self.table
        theme = PluginTheme('#f0f0f0')
        t.set_theme(theme)
        for column, kind in enumerate(KINDS, 2):
            color = t.horizontalHeaderItem(column).foreground().color().name()
            self.assertEqual(color, t.kind_colors[kind])
            for surface in ('base', 'surface', 'raised', 'selected'):
                self.assertGreaterEqual(_contrast(color, theme.values[surface]), 4.5,
                                        (kind, surface, color))
            original_hue = QtGui.QColor(COLORS[kind]).hsvHue()
            rendered_hue = QtGui.QColor(color).hsvHue()
            self.assertLessEqual(abs(original_hue - rendered_hue), 4, (kind, color))


if __name__ == '__main__':
    unittest.main()
