"""One-chain region normalization, detached rules and real PyMOL integration."""

import os
import inspect
import unittest
from unittest.mock import patch

from interaction_inspector.region_selection import resolve_membership, rewrite_model_clauses

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol import cmd
    from pymol.Qt import QtWidgets
    from interaction_inspector import bridge, structure_guard
except ImportError:
    cmd = None


def _atom(aid, obj="complex", chain="A", resi="1", resn="ALA", segi=""):
    return dict(id=aid, object=obj, segi=segi, chain=chain, resi=resi, resn=resn)


class MembershipTests(unittest.TestCase):
    def setUp(self):
        self.atoms = {"a": _atom("a"), "b": _atom("b"),
                      "c": _atom("c", resi="2"), "d": _atom("d", resi="3")}

    def test_partial_atom_b_excludes_full_residue_but_keeps_b(self):
        b = {"a"}
        effective, info = resolve_membership(self.atoms, set(self.atoms), b)
        self.assertEqual(effective, {"c", "d"})
        self.assertEqual(b, {"a"})
        self.assertEqual((info["excluded_atoms"], info["counts_b"]), (2, 1))
        self.assertEqual(info["excluded_residues"], [dict(object="complex", segi="",
                                                        chain="A", resi="1", resn="ALA")])

    def test_identical_and_one_residue_remainder_are_not_normalized(self):
        for a, b, code in (({"a", "b"}, {"a", "b"}, "identical_targets"),
                           ({"a", "b"}, {"a"}, "empty_remainder")):
            effective, info = resolve_membership(self.atoms, a, b)
            self.assertEqual(effective, a)
            self.assertFalse(info["active"])
            self.assertEqual(info["reason_code"], code)

    def test_partial_overlap_and_strict_stay_rejected_by_caller(self):
        for a, b, mode, code in (({"a", "c"}, {"a", "d"}, "auto", "partial_overlap"),
                                 (set(self.atoms), {"a"}, "strict", "strict_overlap")):
            effective, info = resolve_membership(self.atoms, a, b, mode)
            self.assertEqual(effective, a)
            self.assertGreater(info["overlap"], 0)
            self.assertEqual(info["reason_code"], code)

    def test_disjoint_targets_from_different_models_are_unchanged(self):
        self.atoms["other`1"] = _atom("other`1", obj="other")
        effective, info = resolve_membership(self.atoms, {"a", "b"}, {"other`1"})
        self.assertEqual(effective, {"a", "b"})
        self.assertEqual(info["reason_code"], "disjoint")

    def test_cross_chain_object_or_segi_overlap_never_normalizes(self):
        for field, value in (("object", "other"), ("chain", "B"), ("segi", "OTHER")):
            with self.subTest(field=field):
                atoms = {key: dict(atom) for key, atom in self.atoms.items()}
                atoms["c"][field] = value
                effective, info = resolve_membership(atoms, set(atoms), {"a"})
                self.assertEqual(effective, set(atoms))
                self.assertEqual(info["reason_code"], "cross_scope_overlap")

    def test_residue_identity_keeps_insertion_codes_and_whitespace(self):
        self.atoms["a"].update(chain=" ", segi=" S ", resi="1A")
        self.atoms["b"].update(chain=" ", segi=" S ", resi="1A")
        for aid in ("c", "d"):
            self.atoms[aid].update(chain=" ", segi=" S ")
        effective, info = resolve_membership(self.atoms, set(self.atoms), {"a"})
        self.assertEqual(effective, {"c", "d"})
        self.assertEqual(info["excluded_residues"][0]["resi"], "1A")
        self.assertEqual(info["excluded_residues"][0]["chain"], " ")

    def test_invalid_mode_is_an_error(self):
        with self.assertRaisesRegex(ValueError, "overlap_mode"):
            resolve_membership(self.atoms, set(self.atoms), {"a"}, "yes")

    def test_model_rewrite_preserves_quoted_literals_and_named_selections(self):
        mapping = {'"complex"': "%lease", "complex": "%lease"}
        expression = '(model "complex" and resn "model complex") or %model complex'
        self.assertEqual(rewrite_model_clauses(expression, mapping.get),
                         '(%lease and resn "model complex") or %model complex')
        # An escaped quote stays inside its literal and cannot expose model
        # text to rewriting. The real operator at the beginning still binds.
        escaped = 'model complex and (resn "text \\" model complex" or resn \'model "complex"\')'
        self.assertEqual(rewrite_model_clauses(escaped, mapping.get),
                         '%lease' + escaped[len("model complex"):])

    def test_model_rewrite_retains_pattern_scopes_and_object_name_case(self):
        mapping = {'"complex"': "%lease", "complex": "%lease"}
        expression = 'model "complex*" or model COMPLEX or %scope.model complex or model complex'
        self.assertEqual(rewrite_model_clauses(expression, mapping.get),
                         'model "complex*" or model COMPLEX or %scope.model complex or %lease')


@unittest.skipIf(cmd is None, "Native PyMOL/Qt runtime required")
class NativeRegionSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.fab("AVLY", "region_chain")
        self.a = 'model "region_chain" and chain "A"'
        cmd.alter('model "region_chain"', "chain='A';segi='SEG'")
        self.b = self.a + " and resi 2"

    def tearDown(self):
        for result in list(bridge._RESULTS.values()):
            bridge.clear_result(result)
        self.assertFalse(structure_guard.private_selections())
        cmd.reinitialize()

    def ids(self, expression, state=1):
        with bridge.ExitStack() as stack:
            return bridge._selection_snapshot(expression, state, bridge._static_objects(state), stack)[1]

    def test_single_residue_and_region_range_exclude_exact_members(self):
        for suffix in ("resi 2", "resi 2-3"):
            with self.subTest(suffix=suffix):
                b = self.a + " and " + suffix
                info = bridge.resolve_analysis_targets(self.a, b, 1)
                self.assertTrue(info["active"])
                self.assertEqual(self.ids(info["selection_a"]), self.ids(self.a) - self.ids(b))
                self.assertEqual(info["selection_b"], b)
                self.assertEqual(info["requested_selection_a"], self.a)
                self.assertEqual(bridge.selection_counts(self.a, b),
                                 (info["requested_counts_a"], info["counts_b"], info["counts_b"]))
                self.assertEqual(info["overlap"], 0)

    def test_partial_atom_region_excludes_entire_residue_without_expanding_b(self):
        b = self.b + " and name CA"
        info = bridge.resolve_analysis_targets(self.a, b)
        self.assertEqual(info["counts_b"], 1)
        self.assertGreater(info["excluded_atoms"], 1)
        self.assertEqual(self.ids(info["selection_a"]), self.ids(self.a) - self.ids(self.b))
        prepared = bridge.prepare_analysis(self.a, b)
        try:
            self.assertEqual(prepared["ids_b"], self.ids(b))
            self.assertFalse(prepared["ids_a"] & self.ids(self.b))
        finally:
            bridge.discard_analysis(prepared)

    def test_preview_preserves_atoms_styles_selections_and_undo_mode(self):
        cmd.select("my_region", self.b)
        cmd.show("lines", self.a)
        cmd.label(self.b + " and name CA", "'my label'")
        names = cmd.get_names("all")
        before = []
        cmd.iterate(self.a, "before.append((model,index,segi,chain,resi,resn,name,alt,q,reps,label,color))",
                    space={"before": before})
        cmd.undo_mode(cmd.UndoMode.Enable)
        mode = cmd.undo_get_mode()
        bridge.resolve_analysis_targets(self.a, "%my_region")
        after = []
        cmd.iterate(self.a, "after.append((model,index,segi,chain,resi,resn,name,alt,q,reps,label,color))",
                    space={"after": after})
        self.assertEqual(before, after)
        self.assertEqual(names, cmd.get_names("all"))
        self.assertEqual(mode, cmd.undo_get_mode())

    def test_same_atom_indices_in_other_model_are_never_excluded(self):
        cmd.create("second_chain", 'model "region_chain"')
        a = '(model "region_chain" or model "second_chain")'
        info = bridge.resolve_analysis_targets(a, self.b)
        self.assertFalse(info["active"])
        self.assertEqual(info["reason_code"], "cross_scope_overlap")
        other_b = 'model "second_chain" and resi 2'
        separate = bridge.resolve_analysis_targets(self.a, other_b)
        self.assertEqual(separate["reason_code"], "disjoint")
        self.assertEqual(self.ids(separate["selection_a"]), self.ids(self.a))

    def test_strict_identical_partial_and_crosschain_overlap_stay_errors(self):
        cmd.alter(self.a + " and resi 4", "chain='B'")
        cases = ((self.a, self.b, "strict", "strict_overlap"),
                 (self.a, self.a, "auto", "identical_targets"),
                 (self.a + " and resi 1-2", self.a + " and resi 2-3", "auto", "partial_overlap"),
                 ('model "region_chain"', self.b, "auto", "cross_scope_overlap"))
        for a, b, mode, reason in cases:
            with self.subTest(reason=reason):
                info = bridge.resolve_analysis_targets(a, b, mode=mode)
                self.assertEqual(info["reason_code"], reason)
                self.assertFalse(info["active"])
                with self.assertRaisesRegex(ValueError, "相同原子"):
                    bridge.prepare_analysis(a, b, overlap_mode=mode)

    def test_alternate_conformers_zero_occupancy_and_insertion_code_stay_exact(self):
        cmd.alter(self.b, "resi='2A';q=0;alt='B'")
        b = self.a + " and resi 2A and name CA"
        info = bridge.resolve_analysis_targets(self.a, b)
        self.assertTrue(info["active"])
        self.assertEqual(info["excluded_residues"][0]["resi"], "2A")
        self.assertFalse(self.ids(info["selection_a"]) & self.ids(self.a + " and resi 2A"))
        self.assertEqual(info["counts_b"], 1)

    def test_static_object_has_state_one_members_when_scene_uses_state_two(self):
        cmd.create("trajectory", 'model "region_chain"', 1, 1)
        cmd.create("trajectory", 'model "region_chain"', 1, 2)
        info = bridge.resolve_analysis_targets(self.a, self.b, 2)
        self.assertTrue(info["active"])
        self.assertEqual(self.ids(info["selection_a"], 2), self.ids(self.a) - self.ids(self.b))
        prepared = bridge.prepare_analysis(self.a, self.b, state=2)
        try:
            self.assertEqual(prepared["object_states"]["region_chain"], 1)
            self.assertTrue(structure_guard.check_signature(prepared["source_guard"])[0])
        finally:
            bridge.discard_analysis(prepared)

    def test_state_two_model_leases_do_not_rewrite_quoted_residue_values(self):
        cmd.create("trajectory", 'model "region_chain"', 1, 1)
        cmd.create("trajectory", 'model "region_chain"', 1, 2)
        a = self.a + ' and (resn "model region_chain" or resi 2-4)'
        info = bridge.resolve_analysis_targets(a, self.b, 2)
        self.assertTrue(info["active"])
        self.assertEqual(self.ids(info["selection_a"], 2), self.ids(self.a + " and resi 3-4"))

    def test_discrete_state_uses_only_members_with_coordinates_in_requested_state(self):
        cmd.create("discrete_chain", 'model "region_chain"', 1, 1, discrete=1)
        cmd.create("discrete_chain", 'model "region_chain"', 1, 2, discrete=1)
        a = 'model "discrete_chain"'
        b = a + " and resi 2 and name CA"
        info = bridge.resolve_analysis_targets(a, b, 2)
        self.assertTrue(info["active"])
        self.assertEqual(info["counts_b"], 1)
        self.assertEqual(self.ids(info["selection_a"], 2),
                         self.ids(a, 2) - self.ids(a + " and resi 2", 2))
        prepared = bridge.prepare_analysis(a, b, state=2)
        try:
            self.assertEqual(prepared["ids_b"], self.ids(b, 2))
            self.assertTrue(structure_guard.check_signature(prepared["source_guard"])[0])
        finally:
            bridge.discard_analysis(prepared)

    def test_source_guard_tracks_requested_chain_and_excluded_residue_edits(self):
        b = self.b + " and name CA"
        prepared = bridge.prepare_analysis(self.a, b)
        try:
            guard = prepared["source_guard"]
            self.assertEqual(guard.selection_a, self.a)
            self.assertEqual(guard.selection_b, b)
            self.assertTrue(structure_guard.check_signature(guard)[0])
            cmd.translate([0.25, 0, 0], self.b + " and name CB")
            self.assertFalse(structure_guard.check_signature(guard)[0])
            with self.assertRaises(bridge.SourceChangedError):
                bridge.finalize_analysis(prepared, bridge.compute_analysis(prepared))
        finally:
            bridge.discard_analysis(prepared)

    def test_source_guard_detects_atom_added_to_excluded_residue(self):
        prepared = bridge.prepare_analysis(self.a, self.b + " and name CA")
        try:
            self.assertTrue(structure_guard.check_signature(prepared["source_guard"])[0])
            cmd.pseudoatom("region_chain", name="XX", chain="A", segi="SEG", resi="2",
                           resn="VAL", elem="C", pos=[0, 0, 0])
            self.assertFalse(structure_guard.check_signature(prepared["source_guard"])[0])
        finally:
            bridge.discard_analysis(prepared)

    def test_end_to_end_restores_requested_inputs_and_never_reports_self_residues(self):
        result = bridge.run_analysis(self.a, self.b, settings={"hydrophobic_distance": 8.0})
        self.assertTrue(result["selection_resolution"]["active"])
        self.assertEqual(result["requested_selection_a"], self.a)
        self.assertEqual(result["requested_selection_b"], self.b)
        self.assertEqual(result["overlap_mode"], "auto")
        self.assertTrue(result["interactions"])
        self.assertTrue(all(row["a_residue"] != row["b_residue"] for row in result["interactions"]))
        self.assertFalse(set(result["chemical_structure"]["ids_a"]) & self.ids(self.b))
        self.assertTrue(structure_guard.check_signature(bridge.result_guard(result))[0])
        again = bridge.resolve_analysis_targets(result["requested_selection_a"],
                                                 result["requested_selection_b"])
        self.assertEqual(again["selection_a"], result["selection_a"])

    def test_cli_retains_old_positional_arguments_and_accepts_trailing_strict_mode(self):
        parameters = list(inspect.signature(bridge.inter_analyze).parameters.values())
        self.assertEqual([p.name for p in parameters[-2:]], ["label_mode", "overlap_mode"])
        old_arguments = [self.a, self.b] + [p.default for p in parameters[2:-1]]
        fake = dict(name="cli_result", interactions=[], state=1, warnings=[])
        with patch.object(bridge, "run_analysis", return_value=fake) as run:
            bridge.inter_analyze(*old_arguments)
            self.assertEqual(run.call_args.kwargs["overlap_mode"], "auto")
            self.assertEqual(run.call_args.kwargs["label_mode"], "auto")
            bridge.inter_analyze(*(old_arguments + ["strict"]))
            self.assertEqual(run.call_args.kwargs["overlap_mode"], "strict")
        with self.assertRaisesRegex(ValueError, "相同原子"):
            bridge.run_analysis(self.a, self.b, None, 1, "ia_cli", None, 0.08, "auto", "strict")


if __name__ == "__main__":
    unittest.main()
