"""Conformation statistics explains its input without changing valid ranges."""
import os
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class ToolClarityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def make(self, states=1):
        with patch('interaction_inspector.ensemble_dialog.cmd.get_object_list', return_value=['source']), \
                patch('interaction_inspector.ensemble_dialog.cmd.count_states', return_value=states):
            dialog = EnsembleDialog(selection_a='source and name <CA>', selection_b='ligand',
                                    theme=PluginTheme('#333333'))
        dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(self.destroy, dialog)
        return dialog

    def destroy(self, dialog):
        dialog.close()
        dialog.deleteLater()
        self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def test_conformation_tool_distinguishes_same_system_from_ligand_comparison(self):
        dialog = self.make()
        self.assertEqual(dialog.windowTitle(), '多构象接触统计')
        self.assertIn('同一体系', dialog.purpose_label.text())
        self.assertIn('不同构象', dialog.purpose_label.text())
        self.assertIn('已载入 state', dialog.note_label.text())
        self.assertIn('不同配体复合物', dialog.note_label.toolTip())
        self.assertIn('配体接触对比', dialog.note_label.toolTip())
        self.assertEqual(dialog.target_label.textFormat(), QtCore.Qt.PlainText)
        self.assertIn('<CA>', dialog.target_label.text())

    def test_single_state_has_actionable_guidance_and_remains_analyzable(self):
        dialog = self.make(1)
        self.assertIn('1 个 state', dialog.message.text())
        self.assertIn('载入多个构象', dialog.message.text())
        self.assertTrue(dialog.run_button.isEnabled())
        self.assertEqual((dialog.first_state.value(), dialog.last_state.value()), (1, 1))
        with patch('interaction_inspector.ensemble_dialog.cmd.get_object_list', return_value=['source']), \
                patch('interaction_inspector.ensemble_dialog.cmd.count_states', return_value=1), \
                patch.object(dialog, '_next') as next_state:
            dialog.run()
            self.app.processEvents()
            self.assertEqual(dialog.records, [dict(state=1, status='pending')])
            self.assertTrue(dialog._busy)
            next_state.assert_called_once()
        dialog._set_busy(False)

    def test_multi_state_range_and_frequency_definition_use_valid_conformations(self):
        dialog = self.make(100)
        self.assertEqual(dialog.last_state.value(), 100)
        self.assertIn('100 个 state', dialog.message.text())
        explanation = dialog.note_label.toolTip()
        self.assertIn('100 个有效构象', explanation)
        self.assertIn('80%', explanation)
        self.assertIn('不计入分母', explanation)
        self.assertIn('不生成新构象', explanation)
        self.assertIn('未必有时间顺序', explanation)


if __name__ == '__main__':
    unittest.main()
