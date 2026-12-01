"""Readable 3D filenames, including a modeless native Save dialog regression."""

from copy import deepcopy
import os
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from interaction_inspector.export_names import suggested_export_stem, suggested_scene_export_stem


def example():
    def atom(number, resn, resi, chain, name, **extra):
        return dict(id=number, object="HCAR1_CHBA", segi="", chain=chain,
                    resn=resn, resi=resi, name=name, alt="", **extra)
    return {
        "name": "ia_result", "target_objects": {"A": ["HCAR1_CHBA"], "B": ["HCAR1_CHBA"]},
        "atoms": {
            "a1": atom("a1", "ARG", "99", "A", "NH1"),
            "a2": atom("a2", "ARG", "99", "A", "NH2"),
            "b1": atom("b1", "A1D", "1", "L", "O1"),
            "b2": atom("b2", "A1D", "1", "L", "O2"),
            "c1": atom("c1", "TYR", "123", "A", "OH"),
            "w1": atom("w1", "HOH", "501", "W", "O"),
            "w2": atom("w2", "HOH", "502", "W", "O"),
        },
        "interactions": [dict(type="hbond", status="candidate", a_ids=["a1"], b_ids=["b1"],
                              a_residue="stale/WRONG 3", b_residue="stale/WRONG 4")],
    }


class SceneNameTests(unittest.TestCase):
    def test_overview_uses_sources_and_does_not_change_generic_exports(self):
        result = example()
        self.assertEqual(suggested_scene_export_stem(result), "HCAR1_CHBA_overview")
        self.assertEqual(suggested_scene_export_stem(result, [0]), "HCAR1_CHBA_overview")
        self.assertEqual(suggested_export_stem(result), "HCAR1_CHBA")
        self.assertEqual(suggested_export_stem(result, filtered=True), "HCAR1_CHBA_filtered")

    def test_single_candidate_contact_uses_actual_residues_and_ligand(self):
        result = example()
        before = deepcopy(result)
        self.assertEqual(suggested_scene_export_stem(result, [0], detail=True),
                         "HCAR1_CHBA_HBOND_A-ARG99_L-A1D1")
        result["interactions"][0]["status"] = "matched"
        self.assertEqual(suggested_scene_export_stem(result, [0], detail=True),
                         "HCAR1_CHBA_HBOND_A-ARG99_L-A1D1")
        result["interactions"][0]["status"] = "candidate"
        self.assertEqual(result, before)

    def test_blank_chain_negative_number_and_insertion_code_are_preserved(self):
        result = example()
        result["atoms"]["a1"].update(chain="", resi="-99A")
        self.assertEqual(suggested_scene_export_stem(result, [0], detail=True),
                         "HCAR1_CHBA_HBOND_ARG-99A_L-A1D1")

    def test_ligand_name_ending_in_digit_is_separated_from_its_position(self):
        result = example()
        result["atoms"]["b1"].update(resn="A1D7", resi="401", chain="R")
        self.assertEqual(suggested_scene_export_stem(result, [0], detail=True),
                         "HCAR1_CHBA_HBOND_A-ARG99_R-A1D7-401")

    def test_type_abbreviations(self):
        for kind, token in (("hbond", "HBOND"), ("hydrophobic", "HYDROPHOBIC"),
                            ("salt_bridge", "SALT"), ("pi_stacking", "PISTACK"),
                            ("cation_pi", "CATIONPI"), ("water_bridge", "WBRIDGE")):
            with self.subTest(kind=kind):
                result = example()
                result["interactions"][0]["type"] = kind
                self.assertEqual(suggested_scene_export_stem(result, detail=True),
                                 "HCAR1_CHBA_{}_A-ARG99_L-A1D1".format(token))

    def test_pair_with_multiple_types_is_sorted_deduplicated_and_readable(self):
        result = example()
        result["interactions"] += [dict(type="salt_bridge", a_ids=["a2"], b_ids=["b2"]),
                                   dict(type="hbond", a_ids=["a2"], b_ids=["b2"])]
        expected = "HCAR1_CHBA_HBOND+SALT_A-ARG99_L-A1D1_contacts3"
        self.assertEqual(suggested_scene_export_stem(result, [2, 0, 1, 0], detail=True), expected)
        result["interactions"].reverse()
        self.assertEqual(suggested_scene_export_stem(result, detail=True), expected)

    def test_two_atom_contacts_of_same_type_get_distinct_stable_hashes(self):
        result = example()
        result["interactions"].append(dict(type="hbond", status="candidate", a_ids=["a2"], b_ids=["b2"]))
        first = suggested_scene_export_stem(result, [0], detail=True)
        second = suggested_scene_export_stem(result, [1], detail=True)
        self.assertRegex(first, r"^HCAR1_CHBA_HBOND_A-ARG99_L-A1D1_[0-9a-f]{10}$")
        self.assertNotEqual(first, second)
        result["interactions"].reverse()
        self.assertEqual(suggested_scene_export_stem(result, [1], detail=True), first)
        self.assertEqual(suggested_scene_export_stem(result, detail=True),
                         "HCAR1_CHBA_HBOND_A-ARG99_L-A1D1_contacts2")

    def test_water_bridge_has_both_endpoints_and_water_identity(self):
        result = example()
        result["interactions"] = [dict(type="water_bridge", a_ids=["a1"], b_ids=["b1"], water_id="w1"),
                                  dict(type="water_bridge", a_ids=["a1"], b_ids=["b1"], water_id="w2")]
        self.assertEqual(suggested_scene_export_stem(result, [0], detail=True),
                         "HCAR1_CHBA_WBRIDGE_A-ARG99_L-A1D1_via-W-HOH501")
        self.assertEqual(suggested_scene_export_stem(result, [1], detail=True),
                         "HCAR1_CHBA_WBRIDGE_A-ARG99_L-A1D1_via-W-HOH502")

    def test_multi_pair_is_short_stable_and_selection_specific(self):
        result = example()
        result["interactions"].extend([
            dict(type="hbond", a_ids=["c1"], b_ids=["b1"]),
            dict(type="hydrophobic", a_ids=["a2"], b_ids=["b2"])])
        name = suggested_scene_export_stem(result, [1, 0, 1], detail=True)
        self.assertRegex(name, r"^HCAR1_CHBA_contacts_2_[0-9a-f]{10}$")
        self.assertEqual(suggested_scene_export_stem(result, [0, 1], detail=True), name)
        self.assertNotEqual(suggested_scene_export_stem(result, [1, 2], detail=True), name)
        result["interactions"].reverse()
        self.assertEqual(suggested_scene_export_stem(result, [1, 2], detail=True), name)

    def test_missing_or_empty_data_is_safe_without_stale_residue_labels(self):
        self.assertEqual(suggested_scene_export_stem({}), "interactions_overview")
        self.assertEqual(suggested_scene_export_stem({}, detail=True), "interactions_contacts_0")
        self.assertEqual(suggested_scene_export_stem(example(), [], detail=True), "HCAR1_CHBA_contacts_0")
        self.assertEqual(suggested_scene_export_stem(example(), [-1, 99, True, "0"], detail=True),
                         "HCAR1_CHBA_contacts_0")
        result = example()
        result["atoms"] = {}
        self.assertRegex(suggested_scene_export_stem(result, detail=True),
                         r"^HCAR1_CHBA_contacts_1_[0-9a-f]{10}$")

    def test_ownership_and_multiple_source_objects_are_retained(self):
        result = example()
        result["target_objects"] = {"A": ["receptor"], "B": ["ligand"]}
        self.assertEqual(suggested_scene_export_stem(result, detail=True),
                         "receptor__ligand_HBOND_A-ARG99_L-A1D1")
        del result["target_objects"]
        self.assertEqual(suggested_scene_export_stem(result, detail=True),
                         "HCAR1_CHBA_HBOND_A-ARG99_L-A1D1")

    def test_forbidden_unicode_device_names_and_sanitization_collisions(self):
        for source in ("CON", "AUX.txt", "LPT²", 'bad<>:"/\\|?*\x00\u200bname', "表格😀"):
            with self.subTest(source=source):
                result = example()
                result["target_objects"] = {"A": [source]}
                result["atoms"]["a1"].update(chain="A/", resi="99\u202e")
                name = suggested_scene_export_stem(result, detail=True)
                self.assertFalse(any(character in name for character in '<>:"/\\|?*\x00\u200b\u202e'))
                self.assertNotIn(name.split(".", 1)[0].upper(), {"CON", "AUX", "LPT²"})
                self.assertEqual(name, suggested_scene_export_stem(result, detail=True))
        result = example()
        result["target_objects"] = {"A": ["a/b"]}
        slash = suggested_scene_export_stem(result)
        result["target_objects"] = {"A": ["a?b"]}
        self.assertNotEqual(suggested_scene_export_stem(result), slash)

    def test_long_astral_source_retains_detail_and_stays_within_windows_limit(self):
        result = example()
        result["target_objects"] = {"A": ["😀" * 300]}
        name = suggested_scene_export_stem(result, detail=True)
        self.assertLessEqual(len(name.encode("utf-16-le")) // 2, 150)
        self.assertIn("_HBOND_A-ARG99_L-A1D1_", name)
        self.assertEqual(name, suggested_scene_export_stem(result, detail=True))
        result["target_objects"] = {"A": ["😀" * 299 + "Z"]}
        self.assertNotEqual(suggested_scene_export_stem(result, detail=True), name)

    def test_same_visible_residues_in_different_segments_are_disambiguated(self):
        result = example()
        result["atoms"]["a2"]["segi"] = "second"
        result["interactions"].append(dict(type="hbond", a_ids=["a2"], b_ids=["b1"]))
        self.assertNotEqual(suggested_scene_export_stem(result, [0], detail=True),
                            suggested_scene_export_stem(result, [1], detail=True))


os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol.Qt import QtWidgets
    from interaction_inspector import scene_export
except ImportError:
    scene_export = None


@unittest.skipIf(scene_export is None, "PyMOL/Qt runtime required")
class NativeSceneSaveNameTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.result = example()
        self.result["interactions"].append(dict(type="salt_bridge", a_ids=["c1"], b_ids=["b1"]))
        self.viewport = patch.object(scene_export.cmd, "get_viewport", return_value=(800, 600))
        self.viewport.start()
        self.addCleanup(self.viewport.stop)
        self.displays = patch.dict(scene_export.bridge._FOCUS_DISPLAYS, {}, clear=True)
        self.displays.start()
        self.addCleanup(self.displays.stop)
        self.dialog = scene_export.SceneExportDialog(self.result, visible_indices=(0,))
        self.addCleanup(self.dialog.close)

    def test_native_save_suggestion_reads_focus_changed_after_sheet_opened(self):
        scene_export.bridge._FOCUS_DISPLAYS[self.result["name"]] = SimpleNamespace(displayed_indices=(1,))
        with patch.object(scene_export, "validate_scene_source"), patch.object(
                QtWidgets.QFileDialog, "getSaveFileName", return_value=("", "")) as choose:
            self.dialog._save()
        self.assertEqual(choose.call_args.args[2], "HCAR1_CHBA_SALT_A-TYR123_L-A1D1.png")

    def test_return_to_overview_updates_modeless_save_suggestion(self):
        scene_export.bridge._FOCUS_DISPLAYS[self.result["name"]] = SimpleNamespace(displayed_indices=(1,))
        scene_export.bridge._FOCUS_DISPLAYS.pop(self.result["name"])
        with patch.object(scene_export, "validate_scene_source"), patch.object(
                QtWidgets.QFileDialog, "getSaveFileName", return_value=("", "")) as choose:
            self.dialog._save()
        self.assertEqual(choose.call_args.args[2], "HCAR1_CHBA_overview.png")

    def test_user_edited_name_is_honored_and_export_uses_current_focus(self):
        scene_export.bridge._FOCUS_DISPLAYS[self.result["name"]] = SimpleNamespace(displayed_indices=(1,))
        with patch.object(scene_export, "validate_scene_source"), patch.object(
                QtWidgets.QFileDialog, "getSaveFileName", return_value=("chosen_by_user", "PNG")), patch.object(
                    scene_export, "export_scene_png", return_value=(2048, 1536)) as export:
            self.dialog._save()
        self.assertEqual(export.call_args.args[1], "chosen_by_user.png")
        self.assertEqual(export.call_args.kwargs["visible_indices"], (1,))
        self.assertTrue(self.dialog.buttons.isEnabled())

    def test_stale_source_is_rejected_before_native_file_dialog(self):
        with patch.object(scene_export, "validate_scene_source", side_effect=RuntimeError("source changed")), patch.object(
                QtWidgets.QFileDialog, "getSaveFileName") as choose:
            self.dialog._save()
        choose.assert_not_called()
        self.assertEqual(self.dialog.status.text(), "source changed")


if __name__ == "__main__":
    unittest.main()
