"""Analytical A/B region identity cannot be inferred from a shared chain ID."""

from copy import deepcopy
import unittest

from interaction_inspector.diagram_regions import (same_chain_targets,
    annotate_region_model, annotate_region_plan)
from interaction_inspector.ligand_layout import residue_key
from interaction_inspector.peptide_model import peptide_candidates, build_peptide_model
from interaction_inspector.peptide_layout import layout_peptide
from interaction_inspector.small_molecule import build_small_molecule_model, layout_small_molecule
from tests.test_peptide_model import fixture


def same_chain_fixture():
    structure, rows = fixture()
    # IDs are opaque source identities: retain them and all bonds, while the
    # detached metadata reproduces a single physical chain with two regions.
    for atom in structure["atoms"]:
        atom["chain"] = "A"
    by_id = {atom["id"]: atom for atom in structure["atoms"]}
    for row in rows:
        for side in ("a", "b"):
            row[side+"_residue"] = residue_key(by_id[row[side+"_ids"][0]])
    return structure, rows


def overlap(a, b):
    return (a[0] < b[0]+b[2] and a[0]+a[2] > b[0]
            and a[1] < b[1]+b[3] and a[1]+a[3] > b[1])


class DiagramRegionTests(unittest.TestCase):
    def model(self, side="B", partial=False):
        structure, rows = same_chain_fixture()
        if partial:
            members = {atom["id"] for atom in structure["atoms"] if atom["name"] == "O"}
            structure["ids_b"] = list(set(structure["ids_b"]) & members)
        candidate = next(c for c in peptide_candidates(structure) if c["side"] == side)
        model = build_peptide_model(structure, rows, candidate)
        return structure, model

    def test_scope_requires_actual_object_segment_and_chain_with_all_ids_present(self):
        structure, _ = same_chain_fixture()
        self.assertTrue(same_chain_targets(structure))
        for field in ("object", "segi", "chain"):
            changed = deepcopy(structure)
            changed["atoms"][0][field] = "different"
            self.assertFalse(same_chain_targets(changed), field)
        for atom in structure["atoms"]:
            atom["chain"] = ""
        self.assertTrue(same_chain_targets(structure))
        structure["ids_a"].append("missing-target-record")
        self.assertFalse(same_chain_targets(structure))
        self.assertFalse(same_chain_targets(None))
        self.assertFalse(same_chain_targets(dict(atoms=[], ids_a=[], ids_b=[])))

    def test_small_molecule_sharing_a_chain_receives_ligand_and_receptor_roles(self):
        structure, model = self.model()
        b_ids = set(structure["ids_b"])
        for atom in structure["atoms"]:
            if atom["id"] in b_ids:
                atom.update(is_protein=False, resn="LIG")
        self.assertFalse(same_chain_targets(structure))
        by_id = {atom["id"]: atom for atom in structure["atoms"]}
        rows = deepcopy(model["rows"])
        for row in rows:
            for side in ("a", "b"):
                row[side+"_residue"] = residue_key(by_id[row[side+"_ids"][0]])
        key = residue_key(by_id[structure["ids_b"][0]])
        ligand = build_small_molecule_model(structure, rows, dict(key=key, side="B"))
        annotated = annotate_region_model(ligand, structure)
        self.assertTrue(annotated["diagram_regions"])
        self.assertFalse(annotated["same_chain_regions"])
        self.assertEqual(annotated["region_labels"], {"A": "受体 A", "B": "配体 B"})
        self.assertEqual(annotated["fragments"][key]["analysis_side"], "B")
        self.assertEqual(annotated["fragments"][key]["analysis_prefix"], "B 配体")
        # Water in A does not suppress genuine A-protein/B-protein regions.
        mixed, _ = same_chain_fixture()
        water = dict(mixed["atoms"][0], id="water", resn="HOH", resi="900",
                     is_protein=False, elem="O", name="OW")
        mixed["atoms"].append(water)
        mixed["ids_a"].append(water["id"])
        self.assertTrue(same_chain_targets(mixed))
        mixed["ids_a"] = [water["id"]]
        self.assertFalse(same_chain_targets(mixed))

    def test_region_membership_is_independent_of_contour_orientation_and_source_unchanged(self):
        for side in ("A", "B"):
            with self.subTest(side=side):
                structure, model = self.model(side)
                before = deepcopy((structure, model))
                annotated = annotate_region_model(model, structure)
                self.assertEqual(annotated["trace_side"], side)
                self.assertEqual((structure, model), before)
                self.assertEqual(annotated["rows"], model["rows"])
                self.assertEqual(annotated["outline"], model["outline"])
                self.assertEqual(annotated["sites"], model["sites"])
                by_id = {atom["id"]: atom for atom in structure["atoms"]}
                expected = {label: {residue_key(by_id[aid]) for aid in structure["ids_"+label.lower()]}
                            for label in ("A", "B")}
                for key, fragment in annotated["fragments"].items():
                    label = "B" if key in expected["B"] else "A"
                    self.assertEqual(fragment["analysis_side"], label)
                    for field in ("atoms", "bonds", "positions", "ports", "otherExternalConnections"):
                        self.assertEqual(fragment[field], model["fragments"][key][field])

    def test_partial_atom_b_and_disconnected_residues_keep_their_full_residue_role(self):
        structure, model = self.model(partial=True)
        before = deepcopy(structure)
        annotated = annotate_region_model(model, structure)
        b_keys = {key for key, side in annotated["analysis_roles"].items() if side == "B"}
        self.assertEqual({key.rsplit(" ", 1)[-1] for key in b_keys}, {"10", "10A", "12"})
        for key in b_keys & annotated["fragments"].keys():
            fragment = annotated["fragments"][key]
            self.assertEqual(fragment["analysis_side"], "B")
            self.assertGreater(len(fragment["atoms"]), 1)
        self.assertEqual(structure, before)

    def test_shared_residue_atom_scopes_are_marked_mixed_rather_than_mislabelled(self):
        structure, model = self.model()
        transferred = structure["ids_b"].pop(0)
        structure["ids_a"].append(transferred)
        annotated = annotate_region_model(model, structure)
        mixed = residue_key(next(atom for atom in structure["atoms"] if atom["id"] == transferred))
        self.assertIn(mixed, annotated["region_conflicts"])
        self.assertIsNone(annotated["fragments"][mixed]["analysis_side"])
        plan = annotate_region_plan(layout_peptide(annotated), annotated)
        title = next(entry["title"] for entry in plan["fragments"] if entry["key"] == mixed)
        self.assertTrue(title["text"].startswith("A/B 混合 · "))
        self.assertEqual(title["color"], "muted")

    def test_region_titles_are_reserved_before_routing_for_overview_and_detail(self):
        structure, model = self.model()
        annotated = annotate_region_model(model, structure)
        for index in (None, model["rows"][0]["index"]):
            with self.subTest(index=index):
                plan = annotate_region_plan(layout_peptide(annotated, detail_index=index), annotated)
                self.assertTrue(plan["diagram_regions"])
                self.assertEqual(plan["trace_side"], "B")
                self.assertEqual(plan["trace_color"], "side_b")
                self.assertEqual({label["color"] for label in plan["trace_labels"]},
                                 {"side_b"} if plan["trace_labels"] else set())
                for entry in plan["fragments"]:
                    side, title = entry["analysis_side"], entry["title"]
                    self.assertTrue(title["text"].startswith(side+"受体" if side == "A" else side+"选取"))
                    self.assertIn("A链", title["text"])
                    self.assertEqual(title["color"], "side_"+side.lower())
                    x, y, width, height = title["bounds"]
                    self.assertGreater(width, 0)
                    self.assertGreater(height, 0)
                    self.assertLessEqual(x, title["point"][0])
                    self.assertGreaterEqual(x+width, title["point"][0])
                    self.assertGreaterEqual(y+height, title["point"][1]+3)
                    for other in plan["fragments"]:
                        self.assertFalse(overlap(title["bounds"], other["bounds"]))
                    for contact in plan["contacts"]:
                        self.assertFalse(overlap(title["bounds"], contact["label_bounds"]))
                expected = {r["index"] for r in model["rows"]} if index is None else {index}
                self.assertEqual({c["index"] for c in plan["contacts"]}, expected)

    def test_single_protein_region_small_molecule_path_has_explicit_two_sides(self):
        structure, rows = same_chain_fixture()
        by_id = {atom["id"]: atom for atom in structure["atoms"]}
        key = residue_key(by_id[structure["ids_b"][0]])
        structure["ids_b"] = [aid for aid in structure["ids_b"] if residue_key(by_id[aid]) == key]
        model = build_small_molecule_model(structure, rows, dict(key=key, side="B"))
        annotated = annotate_region_model(model, structure)
        for index in (None, model["rows"][0]["index"]):
            plan = annotate_region_plan(layout_small_molecule(annotated, detail_index=index), annotated)
            self.assertTrue(plan["diagram_regions"])
            self.assertEqual({entry["analysis_side"] for entry in plan["fragments"]}, {"A", "B"})
            for entry in plan["fragments"]:
                side = entry["analysis_side"]
                self.assertTrue(entry["title"]["text"].startswith(side+"受体" if side == "A" else side+"选取"))

    def test_disabled_annotations_preserve_plans_and_cross_chain_roles_are_explicit(self):
        structure, model = self.model()
        unchanged = annotate_region_model(model, structure, enabled=False)
        self.assertEqual(unchanged, model)
        plan = layout_peptide(model)
        original = deepcopy(plan)
        self.assertEqual(annotate_region_plan(plan, unchanged), original)
        # Distinct chains also need A/B identity; chain provenance alone does
        # not replace the analytical ligand/receptor role.
        different, rows = fixture()
        candidate = next(c for c in peptide_candidates(different) if c["side"] == "B")
        previous = build_peptide_model(different, rows, candidate)
        annotated = annotate_region_model(previous, different)
        self.assertTrue(annotated["diagram_regions"])
        self.assertFalse(annotated["same_chain_regions"])
        self.assertEqual(annotated["rows"], previous["rows"])
        self.assertEqual(annotated["region_prefixes"], {"A": "A 受体", "B": "B 配体"})


if __name__ == "__main__":
    unittest.main()
