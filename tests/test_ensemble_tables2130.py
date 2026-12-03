"""Virtual trajectory tables expose every state without per-cell objects."""
from copy import deepcopy
import os
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.ensemble_tables import VirtualHeatmapTable, FrameStatusTable
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class EnsembleTableTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.states = [1, 4, 17, 10001]
        self.rows = [dict(a_residue=['complex', '', 'A', '3', 'ASP'],
            b_residue=['complex', '', 'L', '1', 'LIG'], type='hbond', status='candidate',
            state_values=[1, 0, None, 1]),
            dict(a_residue=['complex', '', 'A', '8', 'ILE'],
            b_residue=['complex', '', 'L', '1', 'LIG'], type='hydrophobic', status='matched',
            state_values=[0, 1, None, 0])]
        self.frames = [dict(state=state, status='complete' if state != 17 else 'invalid',
                            error='' if state != 17 else '原子连接不同') for state in self.states]
        self.original = deepcopy((self.rows, self.states, self.frames))
        self.tables = []

    def make(self, kind):
        table = kind(PluginTheme('#333333'))
        table.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        table.resize(900, 350)
        self.tables.append(table)
        return table

    def pump(self):
        for _ in range(5):
            self.app.processEvents()

    def tearDown(self):
        for table in self.tables:
            table.close()
            table.deleteLater()
        self.pump()
        self.assertEqual((self.rows, self.states, self.frames), self.original)

    def test_heatmap_roles_preserve_evidence_and_irregular_original_states(self):
        table = self.make(VirtualHeatmapTable)
        table.set_result(self.rows, self.states)
        model = table.model()
        self.assertEqual((table.rowCount(), table.columnCount()), (2, 5))
        self.assertEqual(model.headerData(4, QtCore.Qt.Horizontal), '10001')
        self.assertEqual(model.data(model.index(0, 1)), '●')
        self.assertEqual(model.data(model.index(0, 2)), '')
        self.assertEqual(model.data(model.index(0, 3)), 'NA')
        self.assertIn('构象 10001', model.data(model.index(0, 4), QtCore.Qt.ToolTipRole))
        self.assertIn('ASP 3', model.data(model.index(0, 4), QtCore.Qt.ToolTipRole))
        self.assertIn('候选', model.data(model.index(0, 0)))
        self.assertIn('符合判据', model.data(model.index(1, 0)))
        self.assertEqual(model.rowCount(model.index(0, 0)), 0)
        self.assertEqual(model.columnCount(model.index(0, 0)), 0)

    def test_all_10001_states_and_more_than_200_contacts_are_exposed_lazily(self):
        table = self.make(VirtualHeatmapTable)
        states = list(range(1, 10002))
        values = [0]*10001
        values[-1] = 1
        rows = [dict(self.rows[0], a_residue=['complex', '', 'A', str(i), 'ASP'],
                     state_values=values) for i in range(1, 302)]
        with patch('interaction_inspector.engine.analyze', side_effect=AssertionError('view ran analysis')):
            table.set_result(rows, states)
            model = table.model()
            self.assertEqual((model.rowCount(), model.columnCount()), (301, 10002))
            self.assertIs(model.rows, rows)
            self.assertIs(model.states, states)
            self.assertEqual(model.data(model.index(300, 10001)), '●')
            self.assertIn('构象 10001', model.data(model.index(300, 10001), QtCore.Qt.ToolTipRole))
        self.assertNotIsInstance(table, QtWidgets.QTableWidget)
        self.assertEqual(table.findChildren(QtWidgets.QTableWidget), [])
        self.assertEqual(table.horizontalHeader().defaultSectionSize(), 36)
        self.assertEqual(table.columnWidth(0), 350)
        self.assertEqual(values[-1], 1)

    def test_native_double_click_routes_the_tail_frame_instead_of_truncated_preview(self):
        table = self.make(VirtualHeatmapTable)
        states = list(range(1, 10002))
        values = [0]*10001
        values[-1] = 1
        table.set_result([dict(self.rows[0], state_values=values)], states)
        hits = []
        table.doubleClicked.connect(lambda index: hits.append((index.row(), index.column())))
        table.show()
        index = table.model().index(0, 10001)
        table.setCurrentIndex(index)
        table.scrollTo(index, QtWidgets.QAbstractItemView.PositionAtCenter)
        self.pump()
        pos = table.visualRect(index).center()
        self.assertTrue(table.viewport().rect().contains(pos))
        for event_type, buttons in ((QtCore.QEvent.MouseButtonPress, QtCore.Qt.LeftButton),
                                    (QtCore.QEvent.MouseButtonRelease, QtCore.Qt.NoButton),
                                    (QtCore.QEvent.MouseButtonDblClick, QtCore.Qt.LeftButton),
                                    (QtCore.QEvent.MouseButtonRelease, QtCore.Qt.NoButton)):
            event = QtGui.QMouseEvent(event_type, QtCore.QPointF(pos), QtCore.Qt.LeftButton,
                                     buttons, QtCore.Qt.NoModifier)
            self.app.sendEvent(table.viewport(), event)
        self.pump()
        self.assertEqual(hits[-1], (0, 10001))

    def test_frame_status_table_preserves_all_rows_failure_reason_and_clear(self):
        table = self.make(FrameStatusTable)
        frames = [dict(state=i, status='complete', error='') for i in range(1, 10002)]
        frames[-1] = dict(state=10001, status='cancelled', error='取消后未分析')
        table.set_frames(frames)
        model = table.model()
        self.assertEqual((table.rowCount(), table.columnCount()), (10001, 3))
        self.assertIs(model.frames, frames)
        self.assertEqual(model.data(model.index(10000, 0)), '10001')
        self.assertEqual(model.data(model.index(10000, 1)), 'NA · cancelled')
        self.assertEqual(model.data(model.index(10000, 2)), '取消后未分析')
        table.clear_data()
        self.assertEqual((table.rowCount(), table.columnCount()), (0, 3))
        self.assertIsNone(model.data(model.index(0, 0)))
        self.assertEqual(frames[-1]['status'], 'cancelled')

    def test_theme_change_updates_roles_without_mutating_scientific_values(self):
        table = self.make(VirtualHeatmapTable)
        table.set_result(self.rows, self.states)
        model = table.model()
        for base in ('#333333', '#f0f0f0'):
            theme = PluginTheme(base)
            table.set_theme(theme)
            self.assertEqual(table.viewport().palette().color(QtGui.QPalette.Base).name(), base)
            self.assertEqual(model.data(model.index(0, 1), QtCore.Qt.BackgroundRole).name(), theme.values['selected'])
            self.assertEqual(model.data(model.index(0, 2), QtCore.Qt.BackgroundRole).name(), base)
            self.assertEqual(model.data(model.index(0, 3), QtCore.Qt.BackgroundRole).name(), theme.values['raised'])
            image = QtGui.QImage(table.size(), QtGui.QImage.Format_ARGB32)
            image.fill(QtCore.Qt.transparent)
            table.render(image)
            self.assertFalse(image.isNull())

    def test_reordering_and_clearing_do_not_retain_previous_state_sources(self):
        table = self.make(VirtualHeatmapTable)
        table.set_result(self.rows, self.states)
        table.set_result([self.rows[1], self.rows[0]], self.states)
        model = table.model()
        self.assertIn('ILE 8', model.data(model.index(0, 0)))
        self.assertEqual(model.data(model.index(0, 1)), '')
        self.assertEqual(model.data(model.index(0, 2)), '●')
        table.clear_data()
        self.assertEqual((table.rowCount(), table.columnCount()), (0, 1))
        self.assertIsNone(model.data(model.index(0, 1)))

    def test_invalid_shape_is_rejected_before_replacing_current_model(self):
        table = self.make(VirtualHeatmapTable)
        table.set_result(self.rows, self.states)
        with self.assertRaisesRegex(ValueError, '构象数量'):
            table.set_result(self.rows, [1, 2])
        self.assertIs(table.model().rows, self.rows)
        self.assertEqual(table.model().headerData(4, QtCore.Qt.Horizontal), '10001')


if __name__ == '__main__':
    unittest.main()
