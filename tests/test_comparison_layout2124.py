"""Native geometry and provenance checks for the compact comparison window."""
from copy import deepcopy
import json
import os
from pathlib import Path
import subprocess
import sys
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

from tests.test_cross_comparison import record, add_contact


def examples():
    records = [record('example_variant_long_name', 'A'),
               record('example_control_long_name', 'X', start=101),
               record('example_third_complex', 'Y', start=201)]
    for i, rec in enumerate(records):
        rec['label'] = ('演示变体_较长体系名称_完整身份保留',
                        '演示对照_较长体系名称_完整身份保留',
                        '演示第三体系_完整身份保留')[i] + ' · A ↔ P'
        add_contact(rec, 3 + i*100, status='candidate' if i == 0 else 'matched', distance=3.12)
        add_contact(rec, 5 + i*100, 'hydrophobic', 'matched', 3.61 if i == 0 else 3.73)
        add_contact(rec, 5 + i*100, 'hbond', 'candidate', 3.18)
        for number in range(1, 21):
            if number not in (3, 5):
                add_contact(rec, number+i*100, 'hydrophobic', 'matched', 3.5+number/100.)
    return records


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class ComparisonLayoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.records = examples()
        self.original = deepcopy(self.records)
        self.dialog = FingerprintDialog(records=self.records, theme=PluginTheme('#333333'))
        self.dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.dialog.show()
        self.dialog.resize(1140, 730)
        self.pump()

    def pump(self):
        for _ in range(6):
            self.app.processEvents()

    def tearDown(self):
        self.dialog.close()
        self.dialog.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.assertEqual(self.records, self.original)

    @staticmethod
    def in_parent(widget, parent):
        return QtCore.QRect(widget.mapTo(parent, QtCore.QPoint()), widget.size())

    def assert_view_tools_fit(self):
        d = self.dialog
        tools = self.in_parent(d.view_tools, d.result_views)
        tabs = self.in_parent(d.result_views.tabBar(), d.result_views)
        self.assertFalse(tools.intersects(tabs), (tools, tabs))
        # Native QTabWidget centers its corner widget across the one-pixel
        # pane boundary. Its controls and arrow still need to remain in view.
        self.assertTrue(d.result_views.rect().adjusted(0, -1, 0, 1).contains(tools), tools)
        details = d.result_views.currentIndex() == 1
        search = d.details_panel.search if details else d.search
        selector = d.details_panel.filter if details else d.filter
        for widget in (search, selector):
            self.assertTrue(widget.isVisible())
            rectangle = self.in_parent(widget, d.result_views)
            self.assertTrue(d.result_views.rect().adjusted(0, -1, 0, 1).contains(rectangle), rectangle)
        arrow = selector.indicator_rect()
        rectangle = QtCore.QRect(selector.mapTo(d.result_views, arrow.topLeft()), arrow.size())
        self.assertFalse(rectangle.isEmpty())
        self.assertTrue(d.result_views.rect().contains(rectangle), rectangle)

    def test_matrix_uses_short_system_keys_with_complete_identity_and_exact_source(self):
        d = self.dialog
        table = d.matrix_table
        self.assertEqual(table.item(0, 1).text(), '体系 1')
        self.assertEqual(table.item(1, 1).text(), '体系 2')
        self.assertIn(self.records[0]['label'], table.item(0, 1).toolTip())
        self.assertIn(self.records[1]['label'], table.item(1, 1).toolTip())
        self.assertLessEqual(table.columnWidth(1), 110)
        self.assertIsNotNone(d.matrix)
        source = 4  # PHE 5, corresponding to PHE 105 in the second system.
        visible = d._shown_rows.index(source)*2+1
        table.setCurrentCell(visible, KINDS.index('hydrophobic')+2)
        self.pump()
        self.assertEqual(d._source_rows, [1])
        self.assertIn('3.73', d.evidence_pane.metric.text())
        selected = []
        d.contact_requested.connect(selected.append)
        d.locate_button.click()
        self.assertIs(selected[-1]['result'], self.records[1])
        self.assertEqual(selected[-1]['contact_index'], 1)

    def test_header_leaves_room_for_data_and_current_view_tools_do_not_cover_tabs(self):
        d = self.dialog
        for view in ('matrix', 'details'):
            with self.subTest(view=view):
                d.set_view(view)
                self.pump()
                views = self.in_parent(d.result_views, d)
                self.assertLessEqual(views.top(), 170, views)
                self.assert_view_tools_fit()
                table = d.details_panel.table if view == 'details' else d.matrix_table
                cell = table.visualRect(table.model().index(0, 1))
                self.assertTrue(table.viewport().rect().intersects(cell), cell)
                search = d.details_panel.search if view == 'details' else d.search
                self.assertTrue(search.isVisible())
                self.assertGreaterEqual(search.width(), 140)
                self.assertTrue(d.export_button.isVisible())

    def test_single_export_menu_preserves_complete_current_view_snapshots(self):
        d = self.dialog
        self.assertIs(d.export_button.menu(), d.export_menu)
        actions = [a for a in d.export_menu.actions() if not a.isSeparator()]
        self.assertEqual(actions, [d.csv_button, d.json_button])
        self.assertTrue(all(isinstance(a, QtWidgets.QAction) for a in actions))
        with TemporaryDirectory() as folder:
            for view in ('matrix', 'details'):
                d.set_view(view)
                self.pump()
                snapshot = deepcopy(d.pair_comparison if view == 'details' else d.matrix)
                search = d.details_panel.search if view == 'details' else d.search
                search.setText('PHE5')
                self.pump()
                path = Path(folder)/(view+'.json')
                with patch.object(QtWidgets.QFileDialog, 'getSaveFileName', return_value=(str(path), 'JSON')):
                    d.json_button.trigger()
                self.assertEqual(json.loads(path.read_text(encoding='utf-8')), snapshot)
        d.primary[1].setCurrentIndex(0)
        self.assertIsNone(d.matrix)
        self.assertFalse(d.csv_button.isEnabled())
        self.assertFalse(d.json_button.isEnabled())
        self.assertFalse(d.locate_button.isEnabled())

    def test_compact_windows_keep_toolbars_and_evidence_reachable(self):
        d = self.dialog
        matrix = d.matrix
        for expanded in (False, True):
            d.more_button.setChecked(expanded)
            for view in ('matrix', 'details'):
                d.set_view(view)
                for width, height in ((1140, 730), (850, 600), (760, 570)):
                    with self.subTest(size=(width, height), more=expanded, view=view):
                        d.resize(width, height)
                        self.pump()
                        self.assertEqual((d.width(), d.height()), (width, height))
                        self.assertIs(d.matrix, matrix)
                        self.assertTrue(d.rect().contains(self.in_parent(d.export_button, d)))
                        self.assertTrue(d.rect().contains(self.in_parent(d.primary[0], d)))
                        self.assertTrue(d.rect().contains(self.in_parent(d.primary[1], d)))
                        self.assert_view_tools_fit()
                        self.assertGreater(d.matrix_table.viewport().height(), 0)
                        self.assertNotEqual(d.locate_button.focusPolicy(), QtCore.Qt.NoFocus)
                        for widget in (d.measure, d.locate_button):
                            if not widget.isVisible():
                                continue
                            d.evidence_scroll.ensureWidgetVisible(widget, 0, 0)
                            self.pump()
                            viewport = d.evidence_scroll.viewport()
                            self.assertTrue(viewport.rect().contains(self.in_parent(widget, viewport)),
                                            (widget.objectName(), self.in_parent(widget, viewport), viewport.rect()))
                        if os.environ.get('II_LAYOUT_QA_CAPTURE') == '1' and not expanded:
                            # Reachability checks deliberately scroll to the
                            # locate button; capture the ordinary initial view.
                            d.evidence_scroll.verticalScrollBar().setValue(0)
                            self.pump()
                            folder = Path(__file__).resolve().parents[2]/'qa/layout2124'
                            folder.mkdir(parents=True, exist_ok=True)
                            scale = os.environ.get('QT_SCALE_FACTOR', '1').replace('.', '_')
                            path = folder/('layout-'+scale+'-'+view+'-'+str(width)+'x'+str(height)+'.png')
                            self.assertTrue(d.grab().save(str(path)))

    def test_theme_changes_and_view_switches_keep_source_navigation_consistent(self):
        d = self.dialog
        matrix = d.matrix
        for base in ('#f0f0f0', '#333333'):
            d.set_theme(PluginTheme(base))
            for view in ('details', 'matrix'):
                d.set_view(view)
                self.pump()
                self.assertIs(d.matrix, matrix)
                self.assertEqual(d.palette().color(QtGui.QPalette.Window).name(), base)
                self.assertEqual(d.evidence_pane.palette().color(QtGui.QPalette.Window).name(), base)
                if view == 'details':
                    index = next(i for i, f in enumerate(d.pair_comparison['features']) if f['target_rows'])
                    feature = d.pair_comparison['features'][index]
                    d.details_panel.table.setCurrentCell(d.details_panel._shown.index(index), 0)
                    d.evidence_system.setCurrentIndex(d.evidence_system.findData(feature['target_column']))
                    self.pump()
                    self.assertEqual(d._source_rows, feature['target_rows'])
                else:
                    row, column = d.matrix_table.currentRow(), d.matrix_table.currentColumn()
                    source_row, system, kind = d.matrix_table.source_at(row, column)
                    cell = matrix['rows'][source_row]['cells'][system]
                    expected = sorted({i for f in cell['observed_features'] if kind is None or f['type'] == kind
                                       for i in f['source_rows']})
                    self.assertEqual(d._source_rows, expected)


@unittest.skipIf(QtWidgets is None or os.name != 'nt', 'Windows PyMOL/Qt required')
class ComparisonHighDPITests(unittest.TestCase):
    def test_native_windows_geometry_at_125_and_200_percent(self):
        for scale in ('1.25', '2'):
            with self.subTest(scale=scale):
                env = dict(os.environ, QT_QPA_PLATFORM='windows', QT_SCALE_FACTOR=scale,
                           II_LAYOUT_QA_CAPTURE='1')
                result = subprocess.run([sys.executable, '-m', 'unittest',
                    'tests.test_comparison_layout2124.ComparisonLayoutTests', '-v'],
                    cwd=Path(__file__).resolve().parents[1], env=env, capture_output=True,
                    text=True, encoding='utf-8', errors='replace', timeout=90)
                self.assertEqual(result.returncode, 0, result.stdout+result.stderr)


if __name__ == '__main__':
    unittest.main()
