"""Native evidence presentation preserves source identities and measurement."""
from copy import deepcopy
import os
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.comparison_evidence import ComparisonEvidencePane
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None

from tests.test_cross_comparison import record, add_contact


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class ComparisonEvidenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.record = record('source', 'X', start=101)
        add_contact(self.record, 103, 'hbond', 'candidate', 3.21)
        add_contact(self.record, 105, 'hydrophobic', 'matched', 3.73)
        add_contact(self.record, 109, 'salt_bridge', 'matched', 4.31)
        self.before = deepcopy(self.record)
        self.pane = ComparisonEvidencePane(PluginTheme('#333333'))
        self.pane.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.pane.resize(310, 620)
        self.pane.show()
        self.pump()

    def pump(self):
        for _ in range(5):
            self.app.processEvents()

    def tearDown(self):
        self.pane.close()
        self.pane.deleteLater()
        self.pump()
        self.assertEqual(self.record, self.before)

    def fill(self, indices):
        p = self.pane
        p.table.setRowCount(0)
        p.set_context(self.record, self.record['interactions'])
        for row, source in enumerate(indices):
            p.table.insertRow(row)
            evidence = self.record['interactions'][source]
            for col, value in enumerate((p.contact_label(evidence), '{:.2f}'.format(evidence['distance']))):
                item = QtWidgets.QTableWidgetItem(value)
                item.setData(QtCore.Qt.UserRole, source)
                p.table.setItem(row, col, item)
            p.table.setRowHeight(row, 56)
        if indices:
            p.table.selectRow(0)
        p.sync_selection()
        self.pump()

    def test_selected_measurement_uses_original_source_index_not_visible_row(self):
        self.fill([2, 1])
        p = self.pane
        self.assertEqual(p.metric.text(), '4.31 Å')
        self.assertIn('电荷中心间距', p.measure.text())
        self.assertIn('盐桥', p.kind_label.text())
        self.assertIn('LYS 109', p.pair_label.text())
        self.assertIn('原始记录 3', p.metric.toolTip())
        p.table.selectRow(1)
        self.pump()
        self.assertEqual(p.metric.text(), '3.73 Å')
        self.assertEqual(p.measure.text(), '最近原子间距')
        self.assertIn('PHE 105', p.pair_label.text())
        self.assertIn('X链', p.pair_label.text())
        self.assertIn('LIG 1', p.pair_label.text())
        self.assertIn('L链', p.pair_label.text())

    def test_candidate_and_matched_keep_distinct_evidence_and_atom_labels(self):
        self.fill([1, 0])
        p = self.pane
        self.assertIn('符合判据', p.kind_label.text())
        self.assertEqual(p.contact_label(self.record['interactions'][0]), 'CA ↔ O1\n氢键 · 候选')
        p.table.selectRow(1)
        self.pump()
        self.assertEqual(p.metric.text(), '3.21 Å')
        self.assertEqual(p.kind_label.text(), '氢键 · 候选')
        self.assertEqual(p.measure.text(), '供受体间距')
        self.assertIn('ASP 103', p.pair_label.text())

    def test_empty_table_and_context_switch_clear_stale_metric_but_keep_na_reason(self):
        self.fill([1])
        p = self.pane
        p.caption.setText('体系 2\nNA：残基对应不唯一；原始记录仅供核查。')
        p.locate.setEnabled(True)
        p.table.setRowCount(0)
        p.measure.setText('当前没有可核查的原始接触。')
        p.sync_selection()
        self.pump()
        self.assertEqual(p.metric.text(), '—')
        self.assertFalse(p.kind_label.isVisible())
        self.assertFalse(p.pair_label.isVisible())
        self.assertFalse(p.table.isVisible())
        self.assertFalse(p.locate.isEnabled())
        self.assertIn('NA：残基对应不唯一', p.caption.text())
        self.assertEqual(p.measure.text(), '')
        self.fill([0])
        p.set_context(record('new_source'), [])
        self.assertEqual(p.metric.text(), '—')
        self.assertFalse(p.pair_label.isVisible())
        self.assertFalse(p.locate.isEnabled())
        self.assertEqual(p.measure.text(), '')

    def test_invalid_source_index_is_not_replaced_with_visible_row_evidence(self):
        self.fill([0])
        p = self.pane
        p.table.item(0, 0).setData(QtCore.Qt.UserRole, 999)
        p.sync_selection()
        self.assertEqual(p.metric.text(), '—')
        self.assertEqual(p.measure.text(), '')
        self.assertFalse(p.kind_label.isVisible())
        self.assertFalse(p.locate.isEnabled())

    def test_table_is_sized_to_content_instead_of_filling_the_pane(self):
        self.fill([0])
        p = self.pane
        short_height = p.table.height()
        self.assertGreaterEqual(short_height, 85)
        self.assertLess(short_height, 150)
        self.assertLess(p.table.geometry().bottom(), p.locate.geometry().top())
        self.assertLess(p.measure.geometry().bottom(), p.table.geometry().top())
        self.fill([0, 1, 2] * 4)
        self.assertLessEqual(p.table.height(), 210)
        self.assertGreater(p.table.verticalScrollBar().maximum(), 0)
        self.assertLessEqual(p.locate.geometry().bottom(), p.height())

    def test_local_scroll_keeps_all_controls_separate_and_locate_reachable(self):
        self.fill([1, 0])
        p = self.pane
        p.caption.setText('体系 1 · 较长的复合物名称与来源\nNA：该位置的残基对应需要核查。')
        area = QtWidgets.QScrollArea()
        area.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        area.setWidgetResizable(True)
        area.setWidget(p)
        area.resize(320, 240)
        area.show()
        self.pump()
        widgets = [p.heading, p.caption, p.kind_label, p.metric, p.measure,
                   p.pair_label, p.table, p.locate]
        rectangles = []
        for widget in widgets:
            self.assertTrue(widget.isVisible())
            rect = QtCore.QRect(widget.mapTo(p, QtCore.QPoint()), widget.size())
            self.assertTrue(p.rect().contains(rect), (widget.objectName(), rect, p.rect()))
            for previous in rectangles:
                self.assertFalse(rect.intersects(previous), (widget.objectName(), rect, previous))
            rectangles.append(rect)
        for widget in (p.metric, p.measure, p.locate):
            area.ensureWidgetVisible(widget, 0, 0)
            self.pump()
            rect = QtCore.QRect(widget.mapTo(area.viewport(), QtCore.QPoint()), widget.size())
            self.assertTrue(area.viewport().rect().contains(rect), (widget.objectName(), rect))
        area.takeWidget()
        area.close()
        area.deleteLater()
        p.show()
        self.pump()

    def test_dark_and_light_surfaces_keep_host_palette_and_plain_text(self):
        self.fill([0])
        p = self.pane
        p.caption.setText('source<sub>1</sub> / ASP 103')
        self.assertEqual(p.caption.textFormat(), QtCore.Qt.PlainText)
        for base in ('#333333', '#f0f0f0'):
            p.set_theme(PluginTheme(base))
            self.pump()
            self.assertEqual(p.palette().color(QtGui.QPalette.Window).name(), base)
            self.assertEqual(p.table.viewport().palette().color(QtGui.QPalette.Base).name(), base)
            image = QtGui.QImage(p.size(), QtGui.QImage.Format_ARGB32)
            image.fill(QtCore.Qt.transparent)
            p.render(image)
            self.assertFalse(image.isNull())
            self.assertEqual(p.metric.text(), '3.21 Å')

    def test_mouse_focus_has_no_dotted_box_and_keyboard_focus_keeps_a_visible_ring(self):
        self.fill([0])
        p = self.pane
        option = QtWidgets.QStyleOptionViewItem()
        option.state = QtWidgets.QStyle.State_HasFocus | QtWidgets.QStyle.State_Selected | QtWidgets.QStyle.State_Enabled
        option.rect = QtCore.QRect(0, 0, 200, 55)
        option.palette = p.table.palette()
        option.font = p.table.font()
        index = p.table.model().index(0, 0)

        def frame(reason):
            self.app.sendEvent(p.table, QtGui.QFocusEvent(QtCore.QEvent.FocusIn, reason))
            image = QtGui.QImage(200, 55, QtGui.QImage.Format_ARGB32)
            image.fill(QtCore.Qt.transparent)
            painter = QtGui.QPainter(image)
            p.delegate.paint(painter, option, index)
            painter.end()
            return image

        mouse = frame(QtCore.Qt.MouseFocusReason)
        self.assertFalse(p.delegate.focus_visible(option))
        keyboard = frame(QtCore.Qt.TabFocusReason)
        self.assertTrue(p.delegate.focus_visible(option))
        self.assertNotEqual(mouse.pixelColor(0, 0), keyboard.pixelColor(0, 0))
        self.app.sendEvent(p.table.viewport(), QtGui.QMouseEvent(QtCore.QEvent.MouseButtonPress,
            QtCore.QPointF(2, 2), QtCore.Qt.LeftButton, QtCore.Qt.LeftButton, QtCore.Qt.NoModifier))
        self.assertFalse(p.delegate.focus_visible(option))


if __name__ == '__main__':
    unittest.main()
