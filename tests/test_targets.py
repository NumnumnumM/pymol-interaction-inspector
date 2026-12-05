"""Native target discovery and paired selection regressions, without user sessions."""

import os
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from interaction_inspector.qt_compat import QtCore, QtWidgets, import_qt_submodule
    QtTest = import_qt_submodule("QtTest")
    from interaction_inspector import bridge
    from interaction_inspector.targets import (Target, available_targets, target_options,
                                               TargetSelectionComboBox, LigandTargetDialog)
except ImportError:
    cmd = None


@unittest.skipIf(cmd is None, "Native PyMOL/Qt runtime required")
class TargetTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        self.widgets = []
        self.make_complex()

    def tearDown(self):
        for widget in self.widgets:
            widget.close()
            widget.deleteLater()
        for _ in range(3):
            self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        cmd.reinitialize()

    def make_complex(self, model="example", protein_chain="A", ligand_chain=""):
        cmd.fragment("ala", "_target_receptor")
        cmd.alter("_target_receptor", "chain=" + repr(protein_chain))
        cmd.pseudoatom("_target_ligand", name="C1", resn="UNL", resi="1", chain=ligand_chain, elem="C", pos=[2, 0, 0])
        cmd.pseudoatom("_target_ligand", name="N1", resn="UNL", resi="1", chain=ligand_chain, elem="N", pos=[3.3, 0, 0])
        cmd.bond("_target_ligand and name C1", "_target_ligand and name N1")
        cmd.alter("_target_ligand", "segi=''")
        cmd.create(model, "_target_receptor or _target_ligand")
        cmd.delete("_target_receptor")
        cmd.delete("_target_ligand")
        return model

    def dialog(self, **kwargs):
        widget = LigandTargetDialog(1, **kwargs)
        widget.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.widgets.append(widget)
        widget.show()
        self.app.processEvents()
        return widget

    def combo(self, choices=None):
        widget = TargetSelectionComboBox()
        self.widgets.append(widget)
        widget.set_options(target_options() if choices is None else choices)
        return widget

    def test_inventory_exposes_blank_chain_ligand_distinct_from_scope_options(self):
        receptors, ligands, unresolved = available_targets()
        self.assertEqual(len(receptors), 1)
        self.assertEqual(len(ligands), 1)
        self.assertFalse(unresolved)
        self.assertIn("UNL 1", ligands[0].label)
        self.assertIn("空链", ligands[0].label)
        options = target_options()
        self.assertEqual({o["kind"] for o in options}, {"protein", "ligand"})
        ligand = next(o for o in options if o["kind"] == "ligand")
        receptor = next(o for o in options if o["kind"] == "protein")
        na, nb, overlap = bridge.selection_counts(receptor["expression"], ligand["expression"], 1)
        self.assertEqual((na, nb, overlap), (10, 2, 0))
        self.assertFalse(any(o["kind"] in {"object", "chain"} for o in options))
        self.assertEqual(cmd.count_atoms(ligand["expression"]), 2)

    def test_named_selections_are_included_except_exact_plugin_private_names(self):
        cmd.select("user_pocket", "example and name CA")
        cmd.select("_ia_user_defined", "example and name N")
        cmd.select("private_display", "example and name C")
        with patch.object(bridge, "display_selections", return_value={"private_display"}):
            choices = target_options(advanced=True)
        labels = {o["expression"] for o in choices if o["kind"] == "selection"}
        self.assertEqual(labels, {"%user_pocket", "%_ia_user_defined"})

    def test_selected_friendly_label_never_becomes_backend_expression(self):
        combo = self.combo()
        choice = next(o for o in target_options() if o["kind"] == "ligand")
        combo.setCurrentText(choice["expression"])
        self.assertEqual(combo.currentText(), choice["expression"])
        self.assertEqual(combo.displayText(), choice["label"])
        self.assertNotEqual(combo.displayText(), combo.currentText())
        self.assertEqual(cmd.count_atoms(combo.currentText()), 2)

    def test_manual_edit_restoration_and_refresh_preserve_exact_expression(self):
        choices = target_options()
        combo = self.combo(choices)
        combo.set_advanced(True)
        original = choices[0]
        combo.setCurrentText(original["expression"])
        previous_index = combo.currentIndex()
        manual = "model example and name CA"
        combo.lineEdit().setText(manual)
        self.assertEqual(combo.currentIndex(), previous_index)
        self.assertEqual(combo.currentText(), manual)
        combo.setCurrentText(original["expression"])
        self.assertEqual(combo.displayText(), original["label"])
        self.assertEqual(combo.currentText(), original["expression"])
        combo.setEditText(manual)
        combo.set_options(list(reversed(choices)))
        self.assertEqual(combo.currentText(), manual)
        combo.setEditText(original["expression"])
        combo.set_options(choices)
        self.assertEqual(combo.currentText(), original["expression"])
        self.assertEqual(combo.displayText(), original["label"])

    def test_backend_accessor_has_no_pymol_queries_even_when_signals_are_blocked(self):
        combo = self.combo()
        choice = next(o for o in target_options() if o["kind"] == "ligand")
        combo.blockSignals(True)
        combo.setCurrentText(choice["expression"])
        combo.blockSignals(False)
        with patch.object(cmd, "iterate_state", side_effect=AssertionError("live query")), \
             patch.object(cmd, "get_model", side_effect=AssertionError("live query")):
            self.assertEqual(combo.currentText(), choice["expression"])
            self.assertEqual(combo.displayText(), choice["label"])

    def test_literal_wildcard_chain_is_not_silently_widened_to_other_chains(self):
        self.make_complex("literal", protein_chain="A*", ligand_chain="L")
        cmd.create("extra", "literal and polymer.protein")
        cmd.alter("extra", "chain='AX'")
        cmd.create("mixed_literal", "literal or extra")
        cmd.delete("literal")
        cmd.set_name("mixed_literal", "literal")
        cmd.delete("extra")
        options = target_options(advanced=True)
        choice = next(o for o in options if o["kind"] == "protein" and "A*" in o["label"])
        atoms = []
        cmd.iterate(choice["expression"], "atoms.append(chain)", space={"atoms": atoms})
        self.assertEqual(set(atoms), {"A*"})

    def test_static_objects_remain_available_when_global_state_is_later(self):
        cmd.create("trajectory", "example", 1, 1)
        cmd.create("trajectory", "example", 1, 2)
        choices = target_options(2)
        static = next(o for o in choices if o["kind"] == "ligand" and o["target"].model == "example")
        moving = next(o for o in choices if o["kind"] == "ligand" and o["target"].model == "trajectory")
        self.assertEqual(static["target"].state, 1)
        self.assertEqual(moving["target"].state, 2)
        self.assertEqual(cmd.count_atoms(static["expression"]), 2)

    def test_default_roles_and_advanced_membership_deduplication(self):
        cmd.select("protein_alias", "example and polymer.protein")
        cmd.select("ligand_alias", "example and resn UNL")
        cmd.select("pocket", "example and name CA")
        self.assertEqual([o["kind"] for o in target_options(role="A")], ["protein"])
        basic = target_options(role="B")
        self.assertEqual({o["kind"] for o in basic}, {"protein", "ligand", "selection"})
        self.assertEqual([o["expression"] for o in basic if o["kind"] == "selection"], ["%pocket"])
        self.assertEqual(len(basic), len({o["membership"] for o in basic}))
        choices = target_options(advanced=True)
        self.assertEqual(len(choices), len({o["membership"] for o in choices}))
        self.assertFalse(any(o["expression"] in {"%protein_alias", "%ligand_alias"} for o in choices))
        self.assertTrue(any(o["expression"] == "%pocket" for o in choices))
        self.assertTrue(any(o["kind"] == "object" for o in choices))
        self.assertFalse(any(o["kind"] == "chain" for o in choices))

    def test_broader_chain_is_retained_when_water_changes_actual_membership(self):
        cmd.pseudoatom("example", name="OW", elem="O", resn="HOH", resi="400", chain="A", pos=[15, 0, 0])
        choices = target_options(advanced=True)
        protein = next(o for o in choices if o["kind"] == "protein")
        broader = next(o for o in choices if o["kind"] == "chain" and "A 链" in o["label"])
        self.assertNotEqual(protein["membership"], broader["membership"])
        self.assertEqual(cmd.count_atoms(broader["expression"]), cmd.count_atoms(protein["expression"])+1)

    def test_same_indices_in_different_models_and_effective_states_remain_distinct(self):
        cmd.create("other", "example", 1, 1)
        cmd.create("other", "example", 1, 2)
        choices = target_options(2, advanced=True)
        proteins = [o for o in choices if o["kind"] == "protein"]
        self.assertEqual({o["target"].model for o in proteins}, {"example", "other"})
        self.assertEqual({o["target"].state for o in proteins}, {1, 2})
        self.assertEqual(len(choices), len({o["membership"] for o in choices}))

    def test_all_protein_aggregate_is_advanced_only(self):
        cmd.create("extra_chain", "example and polymer.protein")
        cmd.alter("extra_chain", "chain='C'")
        cmd.create("combined", "example or extra_chain")
        cmd.delete("example")
        cmd.delete("extra_chain")
        basic = target_options(role="A")
        self.assertEqual(len(basic), 2)
        self.assertFalse(any(o["target"].scope for o in basic))
        self.assertTrue(any(o["target"] and o["target"].scope for o in target_options(advanced=True)))

    def popup(self, combo):
        combo.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        combo.resize(320, 36)
        combo.show()
        combo.showPopup()
        self.app.processEvents()
        return combo.search_edit

    def test_popup_search_is_case_insensitive_and_enter_commits_exact_target(self):
        combo = self.combo()
        search = self.popup(combo)
        QtTest.QTest.keyClicks(search, "unl")
        self.assertEqual(combo.search_list.count(), 1)
        self.assertEqual(combo.currentText(), "")
        QtTest.QTest.keyClick(search, QtCore.Qt.Key_Return)
        expected = next(o for o in target_options() if o["kind"] == "ligand")
        self.assertEqual(combo.currentText(), expected["expression"])
        self.assertEqual(combo.displayText(), expected["label"])
        self.assertFalse(combo._search_popup.isVisible())
        self.assertEqual(cmd.count_atoms(combo.currentText()), 2)

    def test_no_hit_search_never_becomes_expression_and_escape_preserves_selection(self):
        combo = self.combo()
        expected = next(o for o in target_options() if o["kind"] == "protein")
        combo.setCurrentText(expected["expression"])
        search = self.popup(combo)
        QtTest.QTest.keyClicks(search, "missing ligand")
        self.assertEqual(combo.search_list.count(), 0)
        self.assertEqual(combo.currentText(), expected["expression"])
        QtTest.QTest.keyClick(search, QtCore.Qt.Key_Return)
        self.assertEqual(combo.currentText(), expected["expression"])
        QtTest.QTest.keyClick(search, QtCore.Qt.Key_Escape)
        self.assertFalse(combo._search_popup.isVisible())
        self.assertEqual(combo.currentText(), expected["expression"])
        combo.setCurrentText("")
        search = self.popup(combo)
        search.setText("unmatched")
        QtTest.QTest.keyClick(search, QtCore.Qt.Key_Return)
        self.assertEqual(combo.currentText(), "")

    def test_popup_click_commits_choice_and_refresh_resets_only_the_query(self):
        combo = self.combo()
        search = self.popup(combo)
        search.setText("UNL")
        item = combo.search_list.item(0)
        rect = combo.search_list.visualItemRect(item)
        QtTest.QTest.mouseClick(combo.search_list.viewport(), QtCore.Qt.LeftButton, pos=rect.center())
        expected = combo.currentText()
        self.assertEqual(cmd.count_atoms(expected), 2)
        combo.set_options(target_options())
        self.assertEqual(combo.currentText(), expected)
        search = self.popup(combo)
        self.assertEqual(search.text(), "")

    def test_custom_workspace_expression_is_preserved_when_advanced_editor_is_hidden(self):
        combo = self.combo()
        custom = 'model example and name CA'
        combo.setCurrentText(custom)
        self.assertEqual(combo.currentText(), custom)
        self.assertTrue(combo.lineEdit().isReadOnly())
        self.assertIn("高级", combo.displayText())
        combo.set_options(target_options())
        self.assertEqual(combo.currentText(), custom)
        combo.set_advanced(True)
        self.assertFalse(combo.lineEdit().isReadOnly())
        self.assertEqual(combo.displayText(), custom)
        combo.lineEdit().setText(custom + ' or name N')
        edited = combo.currentText()
        combo.set_advanced(False)
        self.assertEqual(combo.currentText(), edited)
        self.assertIn("高级", combo.displayText())

    def test_named_selection_search_commits_membership_verified_advanced_target(self):
        cmd.select("pocket", "example and name CA")
        combo = self.combo(target_options(advanced=True))
        combo.set_advanced(True)
        search = self.popup(combo)
        search.setText("pocket")
        self.assertEqual(combo.search_list.count(), 1)
        QtTest.QTest.keyClick(search, QtCore.Qt.Key_Return)
        self.assertEqual(combo.currentText(), "%pocket")
        self.assertFalse(combo._search_popup.isVisible())

    def test_stale_popup_target_cannot_commit_a_deleted_source(self):
        combo = self.combo()
        search = self.popup(combo)
        search.setText("UNL")
        cmd.delete("example")
        QtTest.QTest.keyClick(search, QtCore.Qt.Key_Return)
        self.assertEqual(combo.currentText(), "")
        self.assertTrue(combo.search_message.isVisible())

    def test_dialog_places_receptor_first_and_keeps_single_ligand_list_compact(self):
        dialog = self.dialog()
        self.assertLess(dialog.protein.mapTo(dialog.scroll.widget(), QtCore.QPoint()).y(),
                        dialog.ligands.mapTo(dialog.scroll.widget(), QtCore.QPoint()).y())
        self.assertLess(dialog.ligands.height(), 120)
        self.assertTrue(dialog.apply_button.isEnabled())
        dialog._apply()
        self.assertEqual(dialog.result(), QtWidgets.QDialog.Accepted)
        a, b = dialog.selections()
        self.assertEqual(bridge.selection_counts(a, b, 1), (10, 2, 0))

    def test_dialog_preselects_equivalent_existing_pair_and_preserves_receptor_choice(self):
        self.make_complex("another")
        dialog = self.dialog(selections=("example and chain A", "example and resn UNL"))
        self.assertEqual(dialog.protein.currentData().model, "example")
        self.assertEqual(dialog.ligands.currentItem().data(QtCore.Qt.UserRole).model, "example")
        other = next(i for i in range(dialog.ligands.count())
                     if dialog.ligands.item(i).data(QtCore.Qt.UserRole).model == "another")
        dialog.ligands.setCurrentRow(other)
        self.assertEqual(dialog.protein.currentData().model, "example")
        self.assertTrue(dialog.apply_button.isEnabled())
        dialog._apply()
        self.assertEqual(dialog.result(), QtWidgets.QDialog.Accepted)
        self.assertIn('model "example"', dialog.selections()[0])
        self.assertIn('model "another"', dialog.selections()[1])

    def test_dialog_requires_both_targets_and_hidden_filtered_ligand_cannot_apply(self):
        dialog = self.dialog()
        dialog.protein.setCurrentIndex(0)
        self.assertFalse(dialog.apply_button.isEnabled())
        self.assertIn("受体 A", dialog.summary.text())
        dialog.protein.setCurrentIndex(1)
        dialog.search.setText("unmatched ligand name")
        self.assertFalse(dialog.apply_button.isEnabled())
        self.assertIn("配体 B", dialog.summary.text())
        dialog.search.clear()
        self.assertTrue(dialog.apply_button.isEnabled())

    def test_clicking_basic_field_opens_search_without_changing_committed_target(self):
        combo = self.combo()
        choice = next(o for o in target_options() if o["kind"] == "ligand")
        combo.setCurrentText(choice["expression"])
        combo.resize(320, 36)
        combo.show()
        self.app.processEvents()
        QtTest.QTest.mouseClick(combo.lineEdit(), QtCore.Qt.LeftButton,
                               pos=combo.lineEdit().rect().center())
        self.app.processEvents()
        self.assertTrue(combo._search_popup.isVisible())
        self.assertEqual(combo.currentText(), choice["expression"])
        QtTest.QTest.keyClick(combo.search_edit, QtCore.Qt.Key_Escape)
        self.app.processEvents()
        self.assertFalse(combo._search_popup.isVisible())
        self.assertEqual(combo.currentText(), choice["expression"])

    def test_changed_or_overlapping_source_is_not_applied(self):
        receptor = available_targets()[0][0]
        overlapping = Target(receptor.model, "overlapping ligand", receptor.expression,
                             receptor.state, receptor.indices)
        with patch("interaction_inspector.targets.available_targets", return_value=([receptor], [overlapping], [])):
            dialog = self.dialog()
        self.assertFalse(dialog.apply_button.isEnabled())
        self.assertIn("重叠", dialog.message.text())
        dialog = self.dialog()
        cmd.delete("example")
        dialog._apply()
        self.assertNotEqual(dialog.result(), QtWidgets.QDialog.Accepted)
        self.assertTrue(dialog.message.isVisible())


if __name__ == "__main__":
    unittest.main()
