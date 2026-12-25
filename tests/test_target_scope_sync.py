"""Regression tests for context-aware Target B scoping, pinning, and safe Receptor A sync."""

import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from interaction_inspector.qt_compat import QtCore, QtWidgets, import_qt_submodule
    QtTest = import_qt_submodule("QtTest")
    from interaction_inspector import bridge, i18n, ui
    from interaction_inspector.targets import (
        _ROLE_GROUP_START,
        _ROLE_SAME_MODEL,
        choice_models,
    )
except ImportError:
    QtWidgets = None


_CJK_RE = re.compile(r"[\u4e00-\u9fff]")


def _make_protein_chain(name, chain="A", offset=0.0):
    cmd.fragment("ala", name)
    cmd.alter('model "{}"'.format(name), "chain={!r};resi='10';segi=''".format(chain))
    if offset:
        cmd.translate([offset, 0.0, 0.0], 'model "{}"'.format(name), camera=0)


def _make_ligand(name, resn="UNL", resi="1", chain="", offset=0.0):
    cmd.pseudoatom(name, name="C1", resn=resn, resi=resi, chain=chain, elem="C", pos=[offset, 0.0, 0.0])
    cmd.pseudoatom(name, name="N1", resn=resn, resi=resi, chain=chain, elem="N", pos=[offset + 1.4, 0.0, 0.0])
    cmd.bond('model "{}" and name C1'.format(name), 'model "{}" and name N1'.format(name))
    cmd.alter('model "{}"'.format(name), "segi=''")


def _make_complex(name, lig_specs=(("UNL", "1", ""),), chains=("A",), base_x=0.0):
    parts = []
    for idx, ch in enumerate(chains):
        tmp = "_tmp_p_{}_{}".format(name, idx)
        _make_protein_chain(tmp, chain=ch, offset=base_x + idx * 6.0)
        parts.append('model "{}"'.format(tmp))
    for idx, (resn, resi, ch) in enumerate(lig_specs):
        tmp = "_tmp_l_{}_{}".format(name, idx)
        _make_ligand(tmp, resn=resn, resi=resi, chain=ch, offset=base_x + 3.0 + idx * 3.0)
        parts.append('model "{}"'.format(tmp))
    cmd.create(name, " or ".join(parts), zoom=0)
    for part in parts:
        obj = part.split('"')[1]
        cmd.delete(obj)


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class TargetScopeSyncTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_type = QtCore.QSettings

    def setUp(self):
        i18n.set_language("zh_CN", persist=False)
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        self.temp = TemporaryDirectory()
        settings = self.settings_type(str(Path(self.temp.name) / "settings.ini"), self.settings_type.IniFormat)
        self.settings_patch = patch.object(QtCore, "QSettings", return_value=settings)
        self.settings_patch.start()
        self.owner = None

    def tearDown(self):
        if self.owner is not None:
            for timer in (self.owner.display_timer, self.owner.source_timer,
                          self.owner.debounce, self.owner.reflow):
                timer.stop()
            self.owner.close()
            self.owner.deleteLater()
            self.pump()
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        i18n.set_language("zh_CN", persist=False)
        self.settings_patch.stop()
        self.temp.cleanup()
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()

    def pump(self):
        for _ in range(4):
            self.app.processEvents()

    def make_inspector(self):
        self.owner = ui.Inspector()
        self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(440, 780)
        self.owner.show()
        self.pump()
        return self.owner

    def commit_via_popup(self, side, query):
        box = self.owner.selectors[side]
        box.showPopup()
        self.pump()
        box.search_edit.setText(query)
        self.pump()
        self.assertGreater(box.search_list.count(), 0, "Expected popup match for {!r}".format(query))
        QtTest.QTest.keyClick(box.search_edit, QtCore.Qt.Key_Return)
        self.pump()
        return box.currentText()

    def test_single_cocrystal_hides_scope_bar(self):
        _make_complex("single_cpx", lig_specs=(("LIG", "1", ""),))
        self.make_inspector()
        box_b = self.owner.selectors[1]
        box_b.showPopup()
        self.pump()
        self.assertTrue(box_b.scope_bar.isHidden())
        self.assertTrue(box_b.scope_footer_btn.isHidden())
        self.assertEqual(box_b.active_scope_mode(), "all")
        box_b.hidePopup()

    def test_multi_cocrystal_defaults_to_current_scope_pins_and_supports_cross_search_and_safe_sync(self):
        _make_complex("cpx_a", lig_specs=(("LGA", "1", ""),), base_x=0.0)
        _make_complex("cpx_b", lig_specs=(("LGB", "2", ""),), base_x=30.0)
        _make_complex("cpx_multi", lig_specs=(("DRG", "3", ""), ("COF", "4", "")), base_x=60.0)
        self.make_inspector()

        # Multiple structures loaded -> startup does not guess; B starts empty.
        self.assertEqual(self.owner.selectors[0].currentText(), "")
        self.assertEqual(self.owner.selectors[1].currentText(), "")

        # 1. Deliberately selecting cpx_a in A auto-matches cpx_a's unique ligand LGA.
        self.commit_via_popup(0, "cpx_a")
        self.assertIn("LGA 1", self.owner.selectors[1].displayText())
        self.assertTrue(self.owner.run_button.isEnabled())
        self.assertIn("已自动匹配", self.owner.target_selection_hint.text())

        # 2. Target B popup defaults to "当前结构" showing only cpx_a targets (LGA first),
        #    while backing QComboBox still contains all 3 structures' targets.
        box_b = self.owner.selectors[1]
        all_models_in_combo = {
            m for i in range(box_b.count())
            for m in choice_models(box_b.itemData(i))
        }
        self.assertEqual(all_models_in_combo, {"cpx_a", "cpx_b", "cpx_multi"})

        box_b.showPopup()
        self.pump()
        self.assertFalse(box_b.scope_bar.isHidden())
        self.assertEqual(box_b.active_scope_mode(), "current")
        self.assertTrue(box_b.scope_current_btn.isChecked())
        self.assertFalse(box_b.scope_all_btn.isChecked())
        self.assertFalse(box_b.scope_footer_btn.isHidden())
        self.assertEqual(box_b.search_list.count(), 2)  # LGA + cpx_a chain A
        self.assertIn("LGA 1", box_b.search_list.item(0).text())

        # 3. Cross-structure search while in Current mode finds LGB from cpx_b automatically.
        box_b.search_edit.setText("LGB")
        self.pump()
        self.assertEqual(box_b.search_list.count(), 1)
        self.assertIn("LGB 2", box_b.search_list.item(0).text())
        self.assertFalse(box_b.search_message.isHidden())
        self.assertIn("跨结构", box_b.search_message.text())

        # Unmatched query still returns 0 rows and standard no-match message.
        box_b.search_edit.setText("no_such_target_999")
        self.pump()
        self.assertEqual(box_b.search_list.count(), 0)
        self.assertIn("没有匹配目标", box_b.search_message.text())

        # Clear query -> back to current structure with footer link; click footer link -> All mode.
        box_b.search_edit.setText("")
        self.pump()
        self.assertFalse(box_b.scope_footer_btn.isHidden())
        box_b.scope_footer_btn.click()
        self.pump()
        self.assertEqual(box_b.active_scope_mode(), "all")
        self.assertTrue(box_b.scope_all_btn.isChecked())
        self.assertTrue(box_b.scope_footer_btn.isHidden())
        self.assertEqual(box_b.search_list.count(), box_b.count())
        # Same-model items pinned first, and boundary item carries _ROLE_GROUP_START.
        self.assertTrue(box_b.search_list.item(0).data(_ROLE_SAME_MODEL))
        self.assertTrue(box_b.search_list.item(1).data(_ROLE_SAME_MODEL))
        self.assertFalse(box_b.search_list.item(2).data(_ROLE_SAME_MODEL))
        self.assertTrue(box_b.search_list.item(2).data(_ROLE_GROUP_START))
        box_b.hidePopup()

        # 4. Switching A from cpx_a -> cpx_b auto-switches B from LGA -> LGB and resets scope.
        self.commit_via_popup(0, "cpx_b")
        self.assertIn("LGB 2", self.owner.selectors[1].displayText())
        self.assertTrue(self.owner.run_button.isEnabled())
        self.assertIn("已自动切换", self.owner.target_selection_hint.text())
        self.assertEqual(box_b.active_scope_mode(), "current")

        # 5. Switching A from cpx_b -> cpx_multi (2 ligands) clears stale LGB instead of pairing wrong ligand.
        self.commit_via_popup(0, "cpx_multi")
        self.assertEqual(self.owner.selectors[1].currentText(), "")
        self.assertFalse(self.owner.run_button.isEnabled())
        self.assertIn("已清除原结构", self.owner.target_selection_hint.text())
        box_b.showPopup()
        self.pump()
        self.assertEqual(box_b.active_scope_mode(), "current")
        self.assertEqual(box_b.search_list.count(), 3)  # DRG, COF, chain A
        box_b.hidePopup()

    def test_holo_receptor_plus_docked_sdfs_never_hides_external_ligands_or_clobbers_docked_b(self):
        # Holo receptors each carry an internal cofactor/ion, while docked SDFs are standalone ligand-only objects.
        _make_complex("rec_holo_1", lig_specs=(("ATP", "500", "A"),), base_x=0.0)
        _make_complex("rec_holo_2", lig_specs=(("ATP", "500", "A"),), base_x=30.0)
        _make_ligand("docked_sdf_1", resn="DK1", resi="1", chain="", offset=5.0)
        _make_ligand("docked_sdf_2", resn="DK2", resi="1", chain="", offset=8.0)
        self.make_inspector()

        # Pick rec_holo_1 via popup: standalone docked ligands exist -> do NOT auto-fill ATP and do NOT hide docked SDFs!
        self.commit_via_popup(0, "rec_holo_1")
        self.assertEqual(self.owner.selectors[1].currentText(), "")

        box_b = self.owner.selectors[1]
        box_b.showPopup()
        self.pump()
        self.assertFalse(box_b.scope_bar.isHidden())
        self.assertEqual(box_b.active_scope_mode(), "all")
        self.assertTrue(box_b.scope_all_btn.isChecked())
        shown_labels = [box_b.search_list.item(i).text() for i in range(box_b.search_list.count())]
        # rec_holo_1's own ATP is pinned at top, and docked_sdf_1/2 remain immediately visible!
        self.assertIn("rec_holo_1", shown_labels[0])
        self.assertTrue(any("docked_sdf_1" in text for text in shown_labels))
        self.assertTrue(any("docked_sdf_2" in text for text in shown_labels))
        box_b.hidePopup()

        # Commit docked_sdf_1 in B, then switch A to rec_holo_2 -> docked_sdf_1 MUST stay untouched!
        docked_expr = self.commit_via_popup(1, "docked_sdf_1")
        self.assertIn("docked_sdf_1", self.owner.selectors[1].displayText())
        self.commit_via_popup(0, "rec_holo_2")
        self.assertEqual(self.owner.selectors[1].currentText(), docked_expr)
        self.assertTrue(self.owner.run_button.isEnabled())

    def test_apo_receptor_plus_docked_sdfs_hides_useless_scope_bar(self):
        _make_complex("apo_rec", lig_specs=(), chains=("A",), base_x=0.0)
        _make_ligand("dock_a", resn="DKA", resi="1", offset=4.0)
        _make_ligand("dock_b", resn="DKB", resi="2", offset=8.0)
        self.make_inspector()

        self.commit_via_popup(0, "apo_rec")
        box_b = self.owner.selectors[1]
        box_b.showPopup()
        self.pump()
        # Only entry in apo_rec is apo_rec / chain A itself (same as A), so scope bar stays hidden.
        self.assertTrue(box_b.scope_bar.isHidden())
        self.assertEqual(box_b.active_scope_mode(), "all")
        self.assertEqual(box_b.search_list.count(), box_b.count())
        box_b.hidePopup()

    def test_cross_object_ppi_defaults_to_all_so_partner_object_is_visible(self):
        _make_complex("antibody", lig_specs=(), chains=("H", "L"), base_x=0.0)
        _make_complex("antigen", lig_specs=(), chains=("A",), base_x=25.0)
        self.make_inspector()

        self.commit_via_popup(0, "antibody / H")
        box_b = self.owner.selectors[1]
        box_b.showPopup()
        self.pump()
        self.assertFalse(box_b.scope_bar.isHidden())
        self.assertEqual(box_b.active_scope_mode(), "all")
        labels = [box_b.search_list.item(i).text() for i in range(box_b.search_list.count())]
        self.assertIn("antibody", labels[0])
        self.assertTrue(any("antigen" in text for text in labels))
        box_b.hidePopup()

    def test_advanced_mode_disables_scope_bar_and_restores_on_collapse(self):
        _make_complex("cpx_1", lig_specs=(("LG1", "1", ""),), base_x=0.0)
        _make_complex("cpx_2", lig_specs=(("LG2", "2", ""),), base_x=30.0)
        self.make_inspector()
        self.commit_via_popup(0, "cpx_1")
        box_b = self.owner.selectors[1]

        self.owner.advanced_targets.setChecked(True)
        self.pump()
        box_b.showPopup()
        self.pump()
        self.assertTrue(box_b.scope_bar.isHidden())
        self.assertEqual(box_b.active_scope_mode(), "all")
        box_b.hidePopup()

        self.owner.advanced_targets.setChecked(False)
        self.pump()
        box_b.showPopup()
        self.pump()
        self.assertFalse(box_b.scope_bar.isHidden())
        self.assertEqual(box_b.active_scope_mode(), "current")
        box_b.hidePopup()

    def test_en_us_popup_scope_controls_and_sync_hints_have_zero_cjk_leaks(self):
        _make_complex("cpx_1", lig_specs=(("LG1", "1", ""),), base_x=0.0)
        _make_complex("cpx_2", lig_specs=(("LG2", "2", ""),), base_x=30.0)
        self.make_inspector()
        i18n.set_language("en_US", persist=False)
        self.pump()
        self.owner.refresh_targets()
        self.pump()

        self.commit_via_popup(0, "cpx_1")
        self.assertFalse(_CJK_RE.search(self.owner.target_selection_hint.text()),
                         self.owner.target_selection_hint.text())

        box_b = self.owner.selectors[1]
        box_b.showPopup()
        self.pump()
        for text in (
            box_b.scope_current_btn.text(),
            box_b.scope_current_btn.toolTip(),
            box_b.scope_all_btn.text(),
            box_b.scope_all_btn.toolTip(),
            box_b.scope_footer_btn.text(),
            i18n.tr("其他结构"),
        ):
            self.assertTrue(text)
            self.assertFalse(_CJK_RE.search(text), "CJK leak in en_US: {!r}".format(text))

        # Cross-structure fallback message in en_US
        box_b.search_edit.setText("LG2")
        self.pump()
        self.assertFalse(_CJK_RE.search(box_b.search_message.text()), box_b.search_message.text())
        box_b.hidePopup()

        # Roundtrip back to zh_CN
        i18n.set_language("zh_CN", persist=False)
        self.pump()
        box_b.showPopup()
        self.pump()
        self.assertIn("当前结构", box_b.scope_current_btn.text())
        self.assertIn("全部结构", box_b.scope_all_btn.text())
        box_b.hidePopup()


if __name__ == "__main__":
    unittest.main()
