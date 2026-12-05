"""Dense display aliases and native toolbar placement preserve source data."""
from copy import deepcopy
import os
from pathlib import Path
import subprocess
import sys
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.fingerprint_matrix import TypedFingerprintTable
    from interaction_inspector.comparison_details_panel import ComparisonDetailsPanel
    from interaction_inspector.controls import install_control_style
    from interaction_inspector.theme import PluginTheme, PANEL_STYLE
except ImportError:
    QtWidgets = None

from interaction_inspector.fingerprint import build_fingerprint, KINDS
from interaction_inspector.comparison_details import build_pair_details
from tests.test_cross_comparison import record, add_contact, SEQUENCE


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class MatrixPolishTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.theme = PluginTheme('#333333')
        self.records = [record('a_very_long_complex_variant_name'),
                        record('another_long_complex_name', 'X', start=101),
                        record('third_complex', 'Y', start=201)]
        for i, source in enumerate(self.records):
            add_contact(source, 3+i*100, 'hbond', 'candidate', 3.1)
            add_contact(source, 3+i*100, 'hbond', 'matched', 2.8)
            add_contact(source, 5+i*100, 'hydrophobic', 'matched', 3.6+i*.1)
        self.matrix = build_fingerprint(self.records, reference_index=2)
        self.original = deepcopy((self.records, self.matrix))
        self.widgets = []

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def show(self, widget, size=(960, 340)):
        if isinstance(widget, TypedFingerprintTable):
            widget.setStyleSheet(PANEL_STYLE.substitute(self.theme.values))
        widget.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        widget.resize(*size)
        widget.show()
        self.widgets.append(widget)
        self.pump()
        return widget

    def tearDown(self):
        for widget in reversed(self.widgets):
            widget.close()
            widget.deleteLater()
        self.pump()
        self.assertEqual((self.records, self.matrix), self.original)

    def test_compact_labels_keep_column_order_source_tooltips_and_live_selection(self):
        table = self.show(TypedFingerprintTable(self.theme))
        table.set_matrix(self.matrix, [2, 4])
        table.setCurrentCell(4, 3)
        events = []
        table.currentCellChanged.connect(lambda *args: events.append(args))
        table.set_compact_system_labels(True)
        self.pump()
        self.assertEqual(table.columnWidth(1), 96)
        self.assertEqual([table.item(i, 1).text() for i in range(6)],
                         ['体系 1', '体系 2', '体系 3']*2)
        self.assertIn(self.matrix['columns'][1]['label'], table.item(4, 1).toolTip())
        self.assertIn('PHE 105', table.item(4, 1).toolTip())
        self.assertEqual(table.source_at(4, 3), (4, 1, 'hydrophobic'))
        self.assertEqual(events, [])
        table.set_compact_system_labels(False)
        self.assertEqual(table.item(4, 1).text(), self.matrix['columns'][1]['label'])
        self.assertEqual((table.currentRow(), table.currentColumn()), (4, 3))

    def test_aliases_dont_merge_evidence_or_na_when_reordered_and_repopulated(self):
        sequence = SEQUENCE.copy()
        sequence[2] = 'GLU'
        mutant = record('mutant', 'Z', sequence=sequence, start=501)
        add_contact(mutant, 503, 'hbond', 'matched')
        matrix = build_fingerprint([self.records[1], mutant, self.records[0]])
        frozen = deepcopy(matrix)
        table = self.show(TypedFingerprintTable(self.theme))
        table.set_compact_system_labels(True)
        table.set_matrix(matrix, [2])
        self.assertEqual(table.item(0, 1).text(), '体系 1')
        self.assertEqual(table.columnSpan(1, 2), len(KINDS))
        self.assertEqual(table.source_at(1, 7), (2, 1, None))
        self.assertIn('GLU 503', table.item(1, 2).toolTip())
        self.assertIn('候选', table.item(2, 2).toolTip())
        self.assertIn('符合判据', table.item(2, 2).toolTip())
        table.set_matrix(matrix, [4, 2])
        self.assertEqual(table.source_at(5, 2), (2, 2, 'hbond'))
        self.assertEqual(matrix, frozen)

    def test_header_color_keys_and_soft_group_fill_are_rendered_in_both_themes(self):
        table = self.show(TypedFingerprintTable(self.theme), (1000, 340))
        table.set_compact_system_labels(True)
        table.set_matrix(self.matrix, [2, 4])
        for base in ('#333333', '#f0f0f0'):
            table.set_theme(PluginTheme(base))
            self.pump()
            header = table.horizontalHeader()
            picture = QtGui.QImage(header.viewport().size(), QtGui.QImage.Format_ARGB32)
            picture.fill(QtCore.Qt.transparent)
            header.viewport().render(picture)
            for column, kind in enumerate(KINDS, 2):
                x = header.sectionViewportPosition(column)+header.sectionSize(column)//2
                target = QtGui.QColor(table.kind_colors[kind]).getRgb()[:3]
                differences = []
                for y in range(max(0, picture.height()-8), picture.height()):
                    actual = picture.pixelColor(x, y).getRgb()[:3]
                    differences.append(sum(abs(a-b) for a,b in zip(target,actual)))
                self.assertLess(min(differences), 15, (base, kind, differences))
            first = QtGui.QColor(base).getRgb()[:3]
            next_group = QtGui.QColor(table.group_background).getRgb()[:3]
            self.assertLessEqual(max(abs(a-b) for a,b in zip(first,next_group)), 7)
            self.assertNotEqual(first, next_group)

    def test_partial_group_scroll_keeps_visible_residue_name_and_source_order(self):
        if os.name == 'nt' and self.app.platformName() != 'windows':
            # The offscreen platform on this PyMOL build does not load the
            # Windows text engine. Verify visible glyphs in a hidden native
            # process rather than accepting blank offscreen text as evidence.
            result = subprocess.run([sys.executable, '-m', 'unittest',
                'tests.test_matrix_polish2124.MatrixPolishTests.'+self._testMethodName],
                cwd=Path(__file__).resolve().parents[1],
                env=dict(os.environ, QT_QPA_PLATFORM='windows', QT_SCALE_FACTOR='1.25'),
                capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            return
        table = self.show(TypedFingerprintTable(self.theme), (920, 190))
        table.set_compact_system_labels(True)
        table.set_matrix(self.matrix, list(range(12)))
        self.pump()
        table.verticalScrollBar().setValue(64)
        self.pump()
        self.assertEqual(table.verticalScrollBar().value(), 64)
        picture = QtGui.QImage(table.viewport().size(), QtGui.QImage.Format_ARGB32)
        picture.fill(QtCore.Qt.transparent)
        table.viewport().render(picture)
        ink = QtGui.QColor(table.theme.values['text']).getRgb()[:3]
        pixels = 0
        # The remaining part of the first residue group is only 38 px tall.
        # Its original centered name would have scrolled completely away.
        for y in range(2, 36):
            for x in range(8, min(110, table.columnWidth(0)-4)):
                actual = picture.pixelColor(x, y).getRgb()[:3]
                pixels += sum(abs(a-b) for a,b in zip(actual,ink)) < 65
        self.assertGreater(pixels, 20)
        self.assertEqual(table.source_at(2, 2), (0, 2, 'hbond'))

    def test_detached_toolbar_moves_the_real_controls_and_keeps_filtered_provenance(self):
        comparison = build_pair_details(self.matrix)
        panel = ComparisonDetailsPanel(self.theme)
        panel.set_embedded(True)
        tabs = QtWidgets.QTabWidget()
        tabs.setStyleSheet(PANEL_STYLE.substitute(self.theme.values))
        tabs.addTab(panel, '差异明细')
        toolbar = panel.take_toolbar()
        tabs.setCornerWidget(toolbar, QtCore.Qt.TopRightCorner)
        toolbar.show()
        install_control_style(tabs)
        self.show(tabs, (900, 210))
        selected = []
        panel.feature_selected.connect(selected.append)
        panel.set_comparison(comparison)
        panel.search.setText('PHE105')
        self.pump()
        self.assertIs(tabs.cornerWidget(QtCore.Qt.TopRightCorner), panel.toolbar)
        self.assertIs(panel.search.parentWidget(), toolbar)
        self.assertEqual(panel.content.layout().indexOf(toolbar), -1)
        self.assertTrue(panel._shown)
        self.assertTrue(all(comparison['features'][i]['type']=='hydrophobic' for i in panel._shown))
        self.assertIs(selected[-1], comparison['features'][panel._shown[0]])
        self.assertLessEqual(panel.search.height(), 34)
        self.assertLessEqual(panel.filter.height(), 34)
        panel.search.setText('nonexistent')
        self.pump()
        self.assertIsNone(selected[-1])

    def test_mouse_focus_is_quiet_and_keyboard_navigation_remains_visible(self):
        panel = self.show(ComparisonDetailsPanel(self.theme))
        panel.set_comparison(build_pair_details(self.matrix))
        table = panel.table
        point = table.visualRect(table.model().index(0,0)).center()
        event = QtGui.QMouseEvent(QtCore.QEvent.MouseButtonPress, QtCore.QPointF(point),
                                 QtCore.Qt.LeftButton, QtCore.Qt.LeftButton, QtCore.Qt.NoModifier)
        self.app.sendEvent(table.viewport(), event)
        self.assertFalse(panel.delegate.tracker.keyboard)
        self.app.sendEvent(table, QtGui.QKeyEvent(QtCore.QEvent.KeyPress, QtCore.Qt.Key_Down, QtCore.Qt.NoModifier))
        self.assertTrue(panel.delegate.tracker.keyboard)
        self.assertEqual(table.currentRow(), 1)


if __name__ == '__main__':
    unittest.main()
