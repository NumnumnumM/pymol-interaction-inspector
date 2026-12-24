"""Native integration: one explicit pair of readable, exact target selections."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from interaction_inspector.qt_compat import QtCore, QtWidgets, import_qt_submodule
    QtTest = import_qt_submodule("QtTest")
    from interaction_inspector import bridge, ui
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class TargetEditorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_type = QtCore.QSettings

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        # A normal chain-A protein and a multi-atom UNL ligand with no chain
        # name reproduce the three old scope choices without private inputs.
        # Use exact model scopes, just as production target discovery does.
        # A preceding native session can leave bare object-name resolution
        # ambiguous even though the model exists with the expected atoms.
        cmd.fragment("ala", "target_protein")
        cmd.alter('model "target_protein"', "chain='A';resi='96'")
        cmd.fragment("benzene", "target_compound")
        cmd.alter('model "target_compound"', "resn='UNL';chain='';resi='1'")
        cmd.create("demo_complex", '(model "target_protein") or (model "target_compound")', zoom=0)
        cmd.delete("target_protein")
        cmd.delete("target_compound")
        self.temp = TemporaryDirectory()
        settings = self.settings_type(str(Path(self.temp.name) / "settings.ini"), self.settings_type.IniFormat)
        self.settings_patch = patch.object(QtCore, "QSettings", return_value=settings)
        self.settings_patch.start()
        self.owner = ui.Inspector()
        self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(440, 780)
        self.owner.show()
        self.pump()

    def tearDown(self):
        for timer in (self.owner.display_timer, self.owner.source_timer,
                      self.owner.debounce, self.owner.reflow):
            timer.stop()
        self.owner.close()
        self.owner.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.settings_patch.stop()
        self.temp.cleanup()
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)

    def pump(self):
        for _ in range(3):
            self.app.processEvents()

    def pick(self, side, kind):
        box = self.owner.selectors[side]
        index = next(i for i in range(box.count())
                     if isinstance(box.itemData(i), dict) and box.itemData(i)["kind"] == kind)
        box.setCurrentIndex(index)
        self.pump()
        self.owner.debounce.stop()
        return box.itemData(index)

    def choose_pair(self):
        return self.pick(0, "protein"), self.pick(1, "ligand")

    def test_blank_chain_ligand_is_directly_selectable_with_exact_backend_members(self):
        protein, ligand = self.choose_pair()
        self.assertIn("UNL 1", ligand["label"])
        self.assertIn("空链", ligand["label"])
        for box, choice in zip(self.owner.selectors, (protein, ligand)):
            self.assertEqual(box.displayText(), choice["label"])
            self.assertEqual(box.currentText(), choice["expression"])
            self.assertNotEqual(box.currentText(), box.displayText())
        a, b = (box.currentText() for box in self.owner.selectors)
        na, nb, overlap = bridge.selection_counts(a, b, cmd.get_state())
        self.assertEqual((na, nb, overlap), (10, 12, 0))
        self.assertEqual(cmd.get_model(b).atom[0].resn, "UNL")
        self.assertTrue(self.owner.validate_selections())
        self.assertTrue(self.owner.run_button.isEnabled())

    def test_unique_single_receptor_and_ligand_auto_selected_on_startup(self):
        self.assertTrue(self.owner.selectors[0].currentText().strip())
        self.assertTrue(self.owner.selectors[1].currentText().strip())
        self.assertIn("UNL 1", self.owner.selectors[1].displayText())
        self.assertTrue(self.owner.run_button.isEnabled())

    def test_both_sides_are_required_and_overlapping_targets_cannot_run(self):
        for box in self.owner.selectors:
            box.setCurrentText("")
        self.owner.debounce.stop()
        self.assertFalse(self.owner.validate_selections())
        self.pick(1, "ligand")
        self.assertFalse(self.owner.validate_selections())
        self.assertFalse(self.owner.run_button.isEnabled())
        self.assertIn("受体 A", self.owner.target_selection_hint.text())
        self.pick(0, "protein")
        self.assertTrue(self.owner.validate_selections())
        self.owner.selectors[1].setCurrentText(self.owner.selectors[0].currentText())
        self.assertFalse(self.owner.validate_selections())
        self.assertFalse(self.owner.run_button.isEnabled())
        self.assertIn("重叠", self.owner.preview.text())

    def test_manual_typing_overrides_stale_choice_data_and_refresh_preserves_it(self):
        self.choose_pair()
        self.owner.advanced_targets.setChecked(True)
        self.pump()
        box = self.owner.selectors[1]
        manual = 'model "demo_complex" and resn UNL and name C01'
        box.lineEdit().selectAll()
        QtTest.QTest.keyClicks(box.lineEdit(), manual)
        self.pump()
        self.owner.debounce.stop()
        self.assertEqual(box.currentText(), manual)
        self.assertEqual(cmd.count_atoms(box.currentText()), 1)
        self.assertTrue(self.owner.validate_selections())
        self.owner.refresh_targets()
        self.assertEqual(box.currentText(), manual)
        self.assertEqual(box.displayText(), manual)
        self.assertEqual(cmd.count_atoms(box.currentText()), 1)

    def test_programmatic_workspace_setters_remain_expression_based_when_signals_blocked(self):
        original = self.choose_pair()
        box = self.owner.selectors[1]
        saved = original[1]["expression"]
        box.blockSignals(True)
        box.setCurrentText("model demo_complex and name C01")
        self.assertEqual(box.currentText(), "model demo_complex and name C01")
        box.setCurrentText(saved)
        self.assertEqual(box.currentText(), saved)
        self.assertEqual(box.displayText(), original[1]["label"])
        box.setEditText("")
        self.assertEqual(box.currentText(), "")
        box.setEditText(saved)
        box.blockSignals(False)
        self.assertEqual(box.currentText(), saved)
        self.assertTrue(self.owner.validate_selections())

    def test_analysis_request_contains_expressions_instead_of_friendly_display_labels(self):
        choices = self.choose_pair()
        expressions = tuple(c["expression"] for c in choices)
        # Intercept only this inspector's analysis boundary. Replacing the
        # global Qt timer also intercepts unrelated native/PyMOL callbacks.
        with patch.object(self.owner, "_prepare_and_start") as deferred:
            self.owner.analyze()
            self.pump()
            # Analysis yields a paint frame before reading the fresh request.
            for _ in range(12):
                if deferred.called:
                    break
                QtTest.QTest.qWait(15)
        self.assertTrue(deferred.called)
        self.assertEqual(tuple(self.owner._analysis_request[k] for k in ("selection_a", "selection_b")), expressions)
        self.assertTrue(self.owner._busy)
        self.owner._set_busy(False)
        for expression, choice in zip(expressions, choices):
            self.assertEqual(self.owner._target_labels[expression], choice["label"])

    def test_default_targets_are_unique_meaningful_choices_without_a_pair_assistant(self):
        self.assertFalse(self.owner.advanced_targets.isChecked())
        choices = [[box.itemData(i) for i in range(box.count())] for box in self.owner.selectors]
        self.assertEqual({c["kind"] for c in choices[0]}, {"protein"})
        self.assertEqual({c["kind"] for c in choices[1]}, {"protein", "ligand"})
        self.assertEqual(len(choices[0]), 1)
        self.assertEqual(len(choices[1]), 2)
        for options in choices:
            members = [(c["target"].model, c["target"].state, c["target"].indices) for c in options]
            self.assertEqual(len(members), len(set(members)))
        self.assertFalse(any("配对选择" in button.text() for button in self.owner.findChildren(QtWidgets.QAbstractButton)))
        self.assertFalse(any("配对选择" in label.text() for label in self.owner.findChildren(QtWidgets.QLabel)))

    def test_advanced_targets_remain_exact_and_are_preserved_when_the_mode_closes(self):
        self.choose_pair()
        cmd.select("saved_pocket", "demo_complex and name CA")
        before = tuple(box.currentText() for box in self.owner.selectors)
        self.owner.advanced_targets.setChecked(True)
        self.pump()
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), before)
        options = [self.owner.selectors[0].itemData(i) for i in range(self.owner.selectors[0].count())]
        self.assertTrue(any(c["kind"] == "object" for c in options))
        self.assertTrue(any(c["kind"] == "selection" for c in options))
        custom = (before[0] + " and name CA", before[1] + " and name C01")
        for box, expression in zip(self.owner.selectors, custom):
            box.setCurrentText(expression)
        self.assertTrue(self.owner.validate_selections())
        self.owner.advanced_targets.setChecked(False)
        self.pump()
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), custom)
        self.assertEqual(tuple(cmd.count_atoms(box.currentText()) for box in self.owner.selectors), (1, 1))
        self.assertTrue(self.owner.validate_selections())

    def open_search(self, side, query):
        box = self.owner.selectors[side]
        box.showPopup()
        self.pump()
        box.search_edit.selectAll()
        QtTest.QTest.keyClicks(box.search_edit, query)
        self.pump()
        return box

    def visible_search_items(self, box):
        return [box.search_list.item(i) for i in range(box.search_list.count())
                if not box.search_list.item(i).isHidden()]

    def test_search_query_is_not_an_expression_and_enter_commits_the_ligand_without_running(self):
        self.owner.selectors[1].setCurrentText("")
        self.owner.debounce.stop()
        self.pick(0, "protein")
        box = self.open_search(1, "uNl")
        items = self.visible_search_items(box)
        self.assertEqual(len(items), 1)
        self.assertIn("UNL", items[0].text())
        self.assertEqual(box.currentText(), "")
        self.assertFalse(self.owner.validate_selections())
        QtTest.QTest.keyClick(box.search_edit, QtCore.Qt.Key_Return)
        self.pump()
        # Popup commit validates synchronously (0ms wait — run_button immediately enabled).
        self.assertTrue(self.owner.run_button.isEnabled())
        self.assertTrue(self.owner.validate_selections())
        self.assertEqual(cmd.count_atoms(box.currentText()), 12)
        self.assertIn("UNL 1", box.displayText())
        self.assertFalse(self.owner._busy)
        self.assertNotEqual(box.currentText().casefold(), "unl")

    def test_search_escape_and_no_match_never_replace_the_committed_target(self):
        self.choose_pair()
        before = tuple(box.currentText() for box in self.owner.selectors)
        box = self.open_search(1, "no_such_target_7285")
        self.assertFalse(self.visible_search_items(box))
        self.assertEqual(box.currentText(), before[1])
        QtTest.QTest.keyClick(box.search_edit, QtCore.Qt.Key_Return)
        self.pump()
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), before)
        self.assertFalse(self.owner._busy)
        QtTest.QTest.keyClick(box.search_edit, QtCore.Qt.Key_Escape)
        self.pump()
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), before)
        self.assertTrue(self.owner.validate_selections())

    def test_empty_uncommitted_search_cannot_enable_or_start_analysis(self):
        self.owner.selectors[1].setCurrentText("")
        self.owner.debounce.stop()
        self.pick(0, "protein")
        box = self.open_search(1, "not_a_molecule_846")
        QtTest.QTest.keyClick(box.search_edit, QtCore.Qt.Key_Return)
        self.pump()
        self.assertEqual(box.currentText(), "")
        self.assertFalse(self.owner.validate_selections())
        self.assertFalse(self.owner.run_button.isEnabled())
        with patch.object(self.owner, "_prepare_and_start") as deferred:
            self.owner.analyze()
            self.pump()
        self.assertFalse(deferred.called)
        self.assertFalse(self.owner._busy)

    def test_search_result_click_commits_the_exact_existing_ligand(self):
        self.pick(0, "protein")
        box = self.open_search(1, "1")
        item = next(item for item in self.visible_search_items(box) if "UNL 1" in item.text())
        point = box.search_list.visualItemRect(item).center()
        QtTest.QTest.mouseClick(box.search_list.viewport(), QtCore.Qt.LeftButton, pos=point)
        self.pump()
        self.owner.debounce.stop()
        self.assertTrue(self.owner.validate_selections())
        self.assertEqual(cmd.count_atoms(box.currentText()), 12)
        self.assertEqual({a.resn for a in cmd.get_model(box.currentText()).atom}, {"UNL"})

    def test_refresh_adds_new_ligands_without_replacing_the_chosen_pair(self):
        self.choose_pair()
        initial = tuple(box.currentText() for box in self.owner.selectors)
        cmd.fragment("benzene", "second_ligand")
        cmd.alter("second_ligand", "resn='DRG';resi='7'")
        self.owner.refresh_targets()
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), initial)
        ligand_choices = [self.owner.selectors[1].itemData(i) for i in range(self.owner.selectors[1].count())
                          if self.owner.selectors[1].itemData(i)["kind"] == "ligand"]
        self.assertEqual({choice["target"].model for choice in ligand_choices}, {"demo_complex", "second_ligand"})
        self.assertTrue(self.owner.validate_selections())


if __name__ == "__main__":
    unittest.main()
