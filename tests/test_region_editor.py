"""Native UI integration for exact same-chain region selection and restoration."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from tests.diagram_wait import wait_for_diagram
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge, ui
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class RegionEditorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_type = QtCore.QSettings

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.fab("AVDKLY", "region_model", chain="A")
        self.a = 'model "region_model" and chain "A" and polymer.protein'
        self.b = 'model "region_model" and chain "A" and resi 3-4'
        cmd.select("region_site", self.b)
        cmd.select("whole_chain_alias", self.a)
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
        for timer in (self.owner.display_timer, self.owner.source_timer, self.owner.debounce, self.owner.reflow):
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
        for _ in range(6):
            self.app.processEvents()

        wait_for_diagram(self.app,getattr(self.owner,"ligand_diagram",None))

    def set_pair(self, a=None, b=None):
        for box, selection in zip(self.owner.selectors, (a or self.a, b or self.b)):
            box.setCurrentText(selection)
        self.pump()
        self.owner.debounce.stop()

    def source(self):
        model = cmd.get_model('model "region_model"')
        return ([(a.index, a.name, a.resn, a.resi, a.chain, tuple(a.coord), a.formal_charge) for a in model.atom],
                [(tuple(b.index), b.order) for b in model.bond])

    def test_default_basic_b_selector_exposes_named_region_without_duplicate_chain_alias(self):
        self.assertTrue(self.owner.auto_exclude_region.isChecked())
        self.assertFalse(self.owner.advanced_targets.isChecked())
        box = self.owner.selectors[1]
        choices = [box.itemData(i) for i in range(box.count())]
        region = next(c for c in choices if c.get("expression") == "%region_site")
        self.assertIn("region_site", region["label"])
        self.assertFalse(any(c.get("expression") == "%whole_chain_alias" for c in choices))
        self.owner.selectors[0].setCurrentText(self.a)
        box.setCurrentText(region["expression"])
        self.assertTrue(self.owner.validate_selections(), self.owner.preview.text())
        self.assertTrue(self.owner.run_button.isEnabled())
        self.assertIn("2", self.owner.preview.text())
        self.assertIn("排除", self.owner.preview.text())

    def test_region_runs_with_requested_expressions_and_effective_nonoverlapping_members(self):
        before = self.source()
        self.set_pair()
        self.assertTrue(self.owner.validate_selections(), self.owner.preview.text())
        with patch.object(self.owner, "_prepare_and_start") as deferred:
            self.owner.analyze()
            self.pump()
            # The click deliberately yields one paint frame before reading.
            ready = QtCore.QEventLoop()
            QtCore.QTimer.singleShot(25, ready.quit)
            ready.exec_()
        self.assertTrue(deferred.called)
        request = self.owner._analysis_request
        self.assertEqual(request["overlap_mode"], "auto")
        self.assertEqual((request["selection_a"], request["selection_b"]), (self.a, self.b))
        self.owner._set_busy(False)
        result = bridge.run_analysis(self.a, self.b, name="region_result", overlap_mode="auto")
        self.assertEqual((result["requested_selection_a"], result["requested_selection_b"]), (self.a, self.b))
        resolution = result["selection_resolution"]
        self.assertTrue(resolution["active"])
        self.assertEqual(resolution["excluded_residue_count"], 2)
        self.assertEqual(bridge.selection_counts(result["selection_a"], result["selection_b"])[2], 0)
        self.assertEqual(cmd.count_atoms(result["selection_a"] + " and resi 3-4"), 0)
        self.assertEqual(set(cmd.index(result["selection_b"])), set(cmd.index(self.b)))
        structure = result["chemical_structure"]
        self.assertEqual(set(structure["ids_a"]), {"{}`{}".format(*a) for a in cmd.index(result["selection_a"])})
        self.assertEqual(set(structure["ids_b"]), {"{}`{}".format(*a) for a in cmd.index(self.b)})
        self.assertEqual(before, self.source())

    def test_toggle_off_rejects_overlap_and_toggle_on_reenables_it(self):
        self.set_pair()
        self.assertTrue(self.owner.validate_selections())
        self.owner.auto_exclude_region.setChecked(False)
        self.assertFalse(self.owner.validate_selections())
        self.assertFalse(self.owner.run_button.isEnabled())
        self.assertIn("重叠", self.owner.preview.text())
        self.owner.auto_exclude_region.setChecked(True)
        self.assertTrue(self.owner.validate_selections())

    def test_identical_targets_and_partial_overlap_remain_blocked(self):
        for a, b in ((self.a, self.a),
                     ('model "region_model" and resi 1-4', 'model "region_model" and resi 3-6')):
            with self.subTest(a=a, b=b):
                self.set_pair(a, b)
                self.assertFalse(self.owner.validate_selections())
                self.assertFalse(self.owner.run_button.isEnabled())

    def test_mixed_chain_overlap_is_not_silently_excluded(self):
        cmd.fragment("ala", "foreign_chain")
        cmd.alter('model "foreign_chain"', "chain='B'")
        self.set_pair(self.a + ' or model "foreign_chain"', self.b)
        self.assertFalse(self.owner.validate_selections())
        self.assertFalse(self.owner.run_button.isEnabled())

    def test_one_atom_b_keeps_exact_b_but_excludes_full_residue_from_a(self):
        b = 'model "region_model" and resi 3 and name CA'
        self.set_pair(b=b)
        self.assertTrue(self.owner.validate_selections())
        resolution = bridge.resolve_analysis_targets(self.a, b)
        self.assertEqual(resolution["counts_b"], 1)
        self.assertEqual(resolution["excluded_residue_count"], 1)
        self.assertGreater(resolution["excluded_atoms"], 1)
        self.assertEqual(cmd.count_atoms(resolution["selection_a"] + " and resi 3"), 0)
        self.assertEqual(set(cmd.index(resolution["selection_b"])), set(cmd.index(b)))

    def test_disjoint_targets_are_unchanged_in_auto_and_strict_modes(self):
        a, b = 'model "region_model" and resi 1-2', 'model "region_model" and resi 4-6'
        self.set_pair(a, b)
        for enabled in (True, False):
            self.owner.auto_exclude_region.setChecked(enabled)
            self.assertTrue(self.owner.validate_selections())
            resolution = bridge.resolve_analysis_targets(a, b, mode="auto" if enabled else "strict")
            self.assertFalse(resolution["active"])
            self.assertEqual((resolution["selection_a"], resolution["selection_b"]), (a, b))

    def test_workspace_restores_original_chain_and_region_and_auto_mode(self):
        result = bridge.run_analysis(self.a, self.b, name="saved_region", overlap_mode="auto")
        self.owner._commit_result(result)
        self.owner.auto_exclude_region.setChecked(True)
        self.owner._remember_workspace()
        self.assertEqual(self.owner._workspace_ui_state()["selectors"], [self.a, self.b])
        self.owner.new_workspace()
        self.owner.auto_exclude_region.setChecked(False)
        self.owner.selectors[0].setCurrentText('model "region_model" and resi 1-2')
        self.assertTrue(self.owner.switch_workspace(result["name"]))
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), (self.a, self.b))
        self.assertTrue(self.owner.auto_exclude_region.isChecked())
        self.assertTrue(self.owner.validate_selections())

    def test_workspace_preserves_explicit_strict_mode_for_disjoint_targets(self):
        a, b = 'model "region_model" and resi 1-2', 'model "region_model" and resi 4-6'
        result = bridge.run_analysis(a, b, name="saved_strict", overlap_mode="strict")
        self.owner._commit_result(result)
        self.assertFalse(self.owner.auto_exclude_region.isChecked())
        self.owner.new_workspace()
        self.owner.auto_exclude_region.setChecked(True)
        self.assertTrue(self.owner.switch_workspace(result["name"]))
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), (a, b))
        self.assertFalse(self.owner.auto_exclude_region.isChecked())
        self.assertTrue(self.owner.validate_selections())

    def test_new_region_prefers_its_b_structure_but_workspace_restores_manual_a_contour(self):
        first_b = 'model "region_model" and resi 1-2'
        first = bridge.run_analysis(self.a, first_b, name="first_region", overlap_mode="auto")
        self.owner._commit_result(first)
        graph = self.owner.ligand_diagram
        self.owner.tabs.setCurrentWidget(graph)
        receptor_index = next(i for i, candidate in enumerate(graph._candidates)
                              if candidate.get("side") == "A" and candidate.get("kind") == "peptide")
        graph.ligand_selector.setCurrentIndex(receptor_index)
        self.pump()
        manual_a_key = graph._ligand_key
        self.assertTrue(manual_a_key.startswith("peptide:A:"))
        self.assertTrue(graph._peptide_mode)
        self.owner._remember_workspace()
        self.assertEqual(self.owner._workspace_ui_state()["ligand_diagram"]["candidate"], manual_a_key)

        second_b = 'model "region_model" and resi 3'
        second = bridge.run_analysis(self.a, second_b, name="second_region", overlap_mode="auto")
        # Commit the new analysis while the preceding A contour is selected.
        # Its chain-level candidate key is also valid for the new A remainder.
        self.owner._commit_result(second)
        self.pump()
        selected = graph._candidates[graph.ligand_selector.currentIndex()]
        self.assertEqual((selected["kind"], selected["side"]), ("region", "B"))
        self.assertEqual(selected["key"], "region_model/-/A/ASP 3")
        new_b_key = graph._ligand_key
        self.assertNotEqual(new_b_key, manual_a_key)
        self.assertTrue(graph._small_molecule_mode)
        # Result submission returns to the summary. Open the new B diagram
        # explicitly before checking the geometry it generates on demand.
        self.owner.tabs.setCurrentWidget(graph)
        self.pump()
        self.assertEqual({c["index"] for c in graph._peptide_plan["contacts"]},
                         set(range(len(second["interactions"]))))

        self.assertTrue(self.owner.switch_workspace(first["name"]))
        self.pump()
        self.assertEqual(graph._ligand_key, manual_a_key)
        self.assertTrue(graph._peptide_mode)
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), (self.a, first_b))
        self.assertTrue(self.owner.switch_workspace(second["name"]))
        self.pump()
        self.assertEqual(graph._ligand_key, new_b_key)
        self.assertEqual(tuple(box.currentText() for box in self.owner.selectors), (self.a, second_b))


if __name__ == "__main__":
    unittest.main()
