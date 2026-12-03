"""Native interaction, ambiguity review and export for cross-complex results."""
from copy import deepcopy
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore,QtWidgets
    from interaction_inspector.cross_comparison_dialog import CrossComparisonDialog
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets=None
from tests.test_cross_comparison import record,add_contact


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt runtime required')
class CrossComparisonDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.first=record();self.second=record('second','X',start=101)
        add_contact(self.first,3);add_contact(self.first,5,'hydrophobic','matched')
        add_contact(self.second,103);add_contact(self.second,108,'salt_bridge','matched',4.2)
        self.source=deepcopy((self.first,self.second))
        self.dialog=CrossComparisonDialog(records=[self.first,self.second],theme=PluginTheme('#333333'))
        self.dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen);self.dialog.show();self.pump()

    def pump(self):
        for _ in range(4):self.app.processEvents()

    def tearDown(self):
        self.dialog.close();self.dialog.deleteLater();self.pump()
        self.assertEqual((self.first,self.second),self.source)

    def test_review_confirm_filter_locate_and_theme(self):
        dialog=self.dialog
        self.assertIsNone(dialog.comparison)
        self.assertTrue(dialog.compare_button.isEnabled())
        self.assertEqual(dialog.mapping['usable_pairs'],20)
        dialog.compare_button.click();self.pump()
        self.assertEqual(dialog.comparison['counts'],dict(shared=1,new=1,lost=1,unavailable=0))
        events=[];dialog.contact_requested.connect(events.append)
        dialog.filter.setCurrentIndex(dialog.filter.findData('new'));self.pump()
        self.assertEqual(dialog.differences.rowCount(),1)
        dialog.differences.selectRow(0);self.pump()
        self.assertTrue(dialog.locate_target.isEnabled())
        self.assertFalse(dialog.locate_reference.isEnabled())
        dialog.locate_target.click()
        self.assertIs(events[0]['result'],self.second)
        self.assertEqual(events[0]['contact_index'],1)
        dialog.set_theme(PluginTheme('#f0f0f0'));self.pump()
        self.assertEqual(dialog.theme.background,'#f0f0f0')
        self.assertEqual(dialog.differences.rowCount(),1)
        self.assertFalse(hasattr(dialog,'author_label'))

    def test_chain_change_invalidates_comparison_and_requires_confirmation(self):
        dialog=self.dialog;dialog.compare_button.click()
        box=dialog.mapping_table.cellWidget(0,1)
        box.setCurrentIndex(0);self.pump()
        self.assertIsNone(dialog.comparison)
        self.assertFalse(dialog.compare_button.isEnabled())
        self.assertEqual(dialog.differences.rowCount(),0)
        box.setCurrentIndex(1);self.pump()
        self.assertTrue(dialog.compare_button.isEnabled())
        self.assertIsNone(dialog.comparison)

    def test_json_export_uses_completed_snapshot(self):
        dialog=self.dialog;dialog.compare_button.click()
        with TemporaryDirectory() as temp:
            path=str(Path(temp)/'cross.json')
            with patch.object(QtWidgets.QFileDialog,'getSaveFileName',return_value=(path,'JSON')) as save_dialog:
                dialog.json_button.click()
            self.assertIn('同受体配体',save_dialog.call_args.args[1])
            exported=json.loads(Path(path).read_text(encoding='utf-8'))
            self.assertEqual(exported,dialog.comparison)
            self.assertEqual(exported['features'][0]['reference_rows'],[0])
            self.assertEqual(exported['reference_label'],dialog.reference.currentText())
            self.assertEqual(exported['target_label'],dialog.target.currentText())

    def test_same_record_and_different_settings_do_not_compare(self):
        dialog=self.dialog
        dialog.target.setCurrentIndex(0);self.pump()
        self.assertFalse(dialog.compare_button.isEnabled())
        second=deepcopy(self.second);second['parameters']['hbond_distance']=4.
        dialog.set_records([self.first,second]);dialog.target.setCurrentIndex(1);self.pump()
        self.assertFalse(dialog.compare_button.isEnabled())
        self.assertIn('参数',dialog.mapping_status.text())

    def test_names_identify_complex_and_ligand_and_workflow_explicitly_allows_different_b(self):
        first,second=deepcopy(self.first),deepcopy(self.second)
        first['name']='ia_result';second['name']='ia_result01'
        for rec,source,resn in ((first,'receptor_BEN','BEN'),(second,'receptor_OTHER','OTHER')):
            rec['target_objects']={'A':[source],'B':[source]}
            for atom in rec['chemical_structure']['atoms']:
                if atom['id'] in rec['chemical_structure']['ids_b']:atom['resn']=resn
        dialog=self.dialog;dialog.set_records([first,second]);self.pump()
        self.assertIn('receptor_BEN',dialog.reference.itemText(0))
        self.assertIn('BEN',dialog.reference.itemText(0))
        self.assertIn('receptor_OTHER',dialog.target.itemText(1))
        self.assertNotIn('ia_result',dialog.reference.itemText(0))
        self.assertIn('配体 B 可以不同',dialog.intro.text())
        self.assertIn('分别完成两个复合物的分析',dialog.intro.text())
        self.assertTrue(dialog.compare_button.isEnabled())
        self.assertIn('参考 / 对比',dialog.differences.horizontalHeaderItem(6).text())

    def test_unknown_rules_and_missing_second_record_give_actionable_blockers(self):
        first,second=deepcopy(self.first),deepcopy(self.second)
        first['rules_version']=second['rules_version']='unknown'
        dialog=self.dialog;dialog.set_records([first,second]);self.pump()
        self.assertFalse(dialog.compare_button.isEnabled())
        self.assertIn('规则版本未知',dialog.mapping_status.text())
        dialog.set_records([first]);self.pump()
        self.assertFalse(dialog.compare_button.isEnabled())
        self.assertIn('分别分析两个复合物',dialog.mapping_status.text())
        self.assertIn('仅加载第二个结构',dialog.mapping_status.text())

    def test_no_comparable_chemistry_explains_na_instead_of_only_zero(self):
        second=deepcopy(self.second)
        for atom in second['chemical_structure']['atoms']:
            if atom['id'] in second['chemical_structure']['ids_a']:atom['formal_charge']=1
        dialog=self.dialog;dialog.set_records([self.first,second]);self.pump()
        self.assertEqual(dialog.mapping['usable_pairs'],0)
        self.assertFalse(dialog.compare_button.isEnabled())
        self.assertIn('化学信息不同 20',dialog.mapping_status.text())
        self.assertIn('残基对应明细',dialog.mapping_status.text())


if __name__=='__main__':unittest.main()
