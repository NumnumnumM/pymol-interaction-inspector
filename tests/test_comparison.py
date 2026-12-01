"""Receptor-centred comparisons retain identity, evidence and missing data."""

from copy import deepcopy
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from interaction_inspector.comparison import (
    ComparisonError, build_comparison, completed_record, contact_fingerprint,
    export_comparison, receptor_scope, write_matrix_csv, write_summary_csv,
    unreferenced_comparison,
)
from tests.fixtures import polar_fixture
from interaction_inspector.engine import analyze


def record(label="one"):
    atoms, bonds, ids_a, ids_b = polar_fixture()
    prepared = dict(atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=ids_b,
                    state=1, selection_a="chain A", selection_b="chain B")
    return completed_record(prepared, analyze(atoms, bonds, ids_a, ids_b), label)


def csv_rows(function, records, comparison, **kwargs):
    stream = io.StringIO(newline="")
    function(records, comparison, stream, **kwargs)
    return list(csv.DictReader(io.StringIO(stream.getvalue(), newline="")))


class ComparisonTests(unittest.TestCase):
    def test_records_detach_all_structure_and_preserve_ligand_atoms(self):
        atoms, bonds, a, b = polar_fixture()
        prepared = dict(atoms=atoms, bonds=bonds, ids_a=a, ids_b=b, state=1,
                        selection_a="A", selection_b="B", nonzero_scopes={("obj", "", "A")})
        computed = analyze(atoms, bonds, a, b)
        saved = completed_record(prepared, computed, "配体 一")
        self.assertEqual(len(saved["chemical_structure"]["atoms"]), 4)
        self.assertEqual(json.loads(json.dumps(saved)), saved)
        atoms[0]["name"] = "changed"
        computed["interactions"].clear()
        self.assertEqual(saved["chemical_structure"]["atoms"][0]["name"], "NZ")
        self.assertTrue(saved["interactions"])
        self.assertEqual(saved["chemical_structure"]["nonzero_scopes"], [["obj", "", "A"]])

    def test_different_ligand_identity_retains_same_receptor_contacts(self):
        first = record()
        other = deepcopy(first)
        other["label"] = "unrelated ligand"
        structure = other["chemical_structure"]
        mapping = {aid: "different:{}".format(i) for i, aid in enumerate(structure["ids_b"])}
        for atom in structure["atoms"]:
            if atom["id"] in mapping:
                atom.update(id=mapping[atom["id"]], object="ligand_object", resi="999A", resn="XXX", chain="Y")
        structure["ids_b"] = list(mapping.values())
        structure["bonds"] = [(mapping.get(a, a), mapping.get(b, b), order) for a, b, order in structure["bonds"]]
        for row in other["interactions"]:
            row["b_ids"] = [mapping[aid] for aid in row["b_ids"]]
            row["b_residue"] = "other/Y/XXX999A"
        comparison = build_comparison([first, other])
        self.assertTrue(comparison["entries"][1]["comparable"])
        self.assertEqual(comparison["entries"][1]["new"], [])
        self.assertEqual(comparison["entries"][1]["lost"], [])
        self.assertEqual(len(comparison["entries"][1]["retained"]), len(contact_fingerprint(first)))

    def test_candidate_and_matched_have_separate_features(self):
        first = record()
        other = deepcopy(first)
        row = other["interactions"][0]
        row["status"] = "candidate"
        comparison = build_comparison([first, other])
        entry = comparison["entries"][1]
        self.assertEqual(len(entry["new"]), 1)
        self.assertEqual(len(entry["lost"]), 1)
        self.assertEqual(entry["new"][0][-1], "candidate")
        self.assertEqual(entry["lost"][0][-1], "matched")
        self.assertEqual(entry["candidate_rows"], 1)

    def test_multiple_records_aggregate_counts_nearest_and_original_indices(self):
        first = record()
        first["interactions"] = [deepcopy(first["interactions"][0]) for _ in range(3)]
        for row, distance in zip(first["interactions"], (3.3, 2.8, 3.1)):
            row["distance"] = distance
        groups = contact_fingerprint(first)
        self.assertEqual(len(groups), 1)
        group = next(iter(groups.values()))
        self.assertEqual(group, {"count": 3, "nearest_distance": 2.8, "rows": [0, 1, 2]})
        second = deepcopy(first)
        second["interactions"] = second["interactions"][:1]
        result = build_comparison([first, second])["entries"][1]
        self.assertEqual((len(result["retained"]), result["new"], result["lost"]), (1, [], []))

    def test_full_chain_segi_residue_identity_and_insertion_codes_survive(self):
        first = record()
        a = first["chemical_structure"]["ids_a"][0]
        atom = next(atom for atom in first["chemical_structure"]["atoms"] if atom["id"] == a)
        atom.update(segi="segA", chain="", resi="-12A", resn="HID")
        keys = contact_fingerprint(first)
        self.assertTrue(all(key[:5] == (atom["object"], "segA", "", "-12A", "HID") for key in keys))

    def test_renumbered_or_reloaded_other_object_refused(self):
        first = record()
        for field, value in (("id", "renumbered:9"), ("object", "copy"), ("chain", "B"),
                             ("segi", "other"), ("resi", "57A"), ("resn", "LYN")):
            other = deepcopy(first)
            original_id = other["chemical_structure"]["ids_a"][0]
            atom = next(a for a in other["chemical_structure"]["atoms"] if a["id"] == original_id)
            atom[field] = value
            if field == "id":
                other["chemical_structure"]["ids_a"] = [value]
            entry = build_comparison([first, other])["entries"][1]
            self.assertFalse(entry["comparable"], field)
            # Individual analysis counts remain available, but no differences
            # are claimed across an unaligned receptor scope.
            self.assertEqual(entry["new"], [])
            self.assertTrue(entry["reason"])

    def test_same_residue_multiple_objects_or_chains_do_not_collapse(self):
        first = record()
        original_id = first["chemical_structure"]["ids_a"][0]
        original = next(a for a in first["chemical_structure"]["atoms"] if a["id"] == original_id)
        for index, (obj, segi, chain) in enumerate((("copy", "", "A"), (original["object"], "S", "A"),
                                                   (original["object"], "", "B"))):
            extra = dict(original, id="extra{}".format(index), object=obj, segi=segi, chain=chain)
            first["chemical_structure"]["atoms"].append(extra)
            first["chemical_structure"]["ids_a"].append(extra["id"])
            row = deepcopy(first["interactions"][0])
            row["a_ids"] = [extra["id"]]
            first["interactions"].append(row)
        self.assertEqual(len(contact_fingerprint(first)), 5)  # two types at original + 3 independent residues

    def test_source_coordinates_states_or_settings_cannot_silently_align(self):
        first = record()
        changed_coordinates = deepcopy(first)
        changed_coordinates["chemical_structure"]["atoms"][0]["coord"][0] += 0.001
        changed_state = dict(first, state=2)
        changed_rules = deepcopy(first)
        changed_rules["parameters"]["hbond_distance"] = 3.4
        for other in (changed_coordinates, changed_state, changed_rules):
            self.assertFalse(build_comparison([first, other])["entries"][1]["comparable"])

    def test_receptor_scope_does_not_depend_on_atom_or_bond_iteration_order(self):
        first = record()
        other = deepcopy(first)
        other["chemical_structure"]["atoms"].reverse()
        other["chemical_structure"]["bonds"] = [(b, a, order) for a, b, order in reversed(other["chemical_structure"]["bonds"])]
        other["chemical_structure"]["ids_a"].reverse()
        self.assertEqual(receptor_scope(first), receptor_scope(other))

    def test_failed_cancelled_and_zero_contact_tasks_are_distinct(self):
        first = record()
        empty = dict(deepcopy(first), label="empty", interactions=[])
        failed = dict(label="failed", status="error", error="bad selection")
        cancelled = dict(label="cancelled", status="cancelled", error="cancelled by user")
        records = [first, empty, failed, cancelled]
        comparison = build_comparison(records)
        self.assertTrue(comparison["entries"][1]["comparable"])
        self.assertEqual(comparison["entries"][1]["matched_rows"], 0)
        summary = csv_rows(write_summary_csv, records, comparison)
        self.assertEqual(summary[1]["matched_records"], "0")
        self.assertEqual(summary[2]["matched_records"], "")
        self.assertEqual(summary[3]["matched_records"], "")
        self.assertEqual(summary[2]["error"], "bad selection")
        matrix = csv_rows(write_matrix_csv, records, comparison, detailed=True)
        self.assertEqual(matrix[0]["task_2_record_count"], "0")
        self.assertEqual(matrix[0]["task_3_record_count"], "")
        self.assertEqual(matrix[0]["task_4_task_status"], "cancelled")

    def test_reference_can_change_and_its_failures_are_explicit(self):
        first = record()
        other = dict(deepcopy(first), interactions=[])
        result = build_comparison([first, other], 1)
        self.assertEqual(result["reference_index"], 1)
        self.assertEqual(len(result["entries"][0]["new"]), 2)
        for records, index in (([], 0), ([first], 2), ([dict(status="error")], 0)):
            with self.assertRaises(ComparisonError):
                build_comparison(records, index)

    def test_summary_export_remains_available_with_no_successful_reference(self):
        records = [dict(label="failed", status="error", error="bad selection"),
                   dict(label="cancelled", status="cancelled", error="user cancelled")]
        comparison = unreferenced_comparison(records)
        rows = csv_rows(write_summary_csv, records, comparison)
        self.assertEqual([row["error"] for row in rows], ["bad selection", "user cancelled"])
        self.assertEqual([row["matched_records"] for row in rows], ["", ""])
        self.assertEqual([row["reference"] for row in rows], ["False", "False"])
        successful = record()
        rows = csv_rows(write_summary_csv, [successful], unreferenced_comparison([successful], "select reference"))
        self.assertEqual(rows[0]["matched_records"], "2")
        self.assertEqual(rows[0]["lost_features"], "")

    def test_missing_atom_metadata_and_invalid_distances_are_rejected(self):
        first = record()
        first["interactions"][0]["a_ids"] = ["missing"]
        with self.assertRaises(ComparisonError):
            contact_fingerprint(first)
        other = record()
        other["interactions"][0]["distance"] = float("nan")
        with self.assertRaises(ComparisonError):
            contact_fingerprint(other)
        missing = record()
        del missing["interactions"]
        with self.assertRaises(ComparisonError):
            contact_fingerprint(missing)

    def test_export_has_correct_distance_definitions_unique_task_headers_and_bom(self):
        first = record("配体, 一")
        records = [first, deepcopy(first)]
        comparison = build_comparison(records)
        matrix = csv_rows(write_matrix_csv, records, comparison, detailed=True)
        salt = next(row for row in matrix if row["interaction_type"] == "salt_bridge")
        self.assertEqual(salt["distance_definition"], "charge_centers")
        self.assertEqual(salt["task_1_label"], salt["task_2_label"])
        self.assertIn("task_2_minimum_reported_distance_A", salt)
        before = deepcopy(records)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "matrix.csv"
            export_comparison(records, comparison, path, matrix=True)
            self.assertTrue(path.read_bytes().startswith(b"\xef\xbb\xbf"))
            self.assertIn("配体", path.read_text(encoding="utf-8-sig"))
        self.assertEqual(before, records)

    def test_default_matrix_has_one_count_column_per_ligand_and_short_residues(self):
        first = record("same label")
        other = deepcopy(first)
        other["interactions"] = []
        records = [first, other]
        comparison = build_comparison(records)
        rows = csv_rows(write_matrix_csv, records, comparison)
        self.assertEqual(list(rows[0]), ["residue", "chain", "interaction_type", "evidence_status",
                                        "1 · same label [reference]", "2 · same label"])
        self.assertEqual(rows[0]["residue"], "LYS 57")
        self.assertEqual(rows[0]["chain"], "A")
        self.assertEqual(rows[0]["1 · same label [reference]"], "1")
        self.assertEqual(rows[0]["2 · same label"], "0")
        self.assertNotIn("demo_complex", ",".join(rows[0]))
        self.assertNotIn("parameters_json", rows[0])

    def test_default_matrix_marks_unavailable_tasks_instead_of_zero(self):
        first = record("good")
        mismatch = deepcopy(first)
        mismatch.update(label="changed receptor", state=2)
        records = [first, dict(label="bad", status="error", error="bad selection"),
                   dict(label="stopped", status="cancelled", error="user cancelled"), mismatch]
        comparison = build_comparison(records)
        rows = csv_rows(write_matrix_csv, records, comparison)
        self.assertEqual(rows[0]["2 · bad"], "ERROR")
        self.assertEqual(rows[0]["3 · stopped"], "CANCELLED")
        self.assertEqual(rows[0]["4 · changed receptor"], "INCOMPARABLE")
        self.assertEqual(rows[0]["1 · good [reference]"], "1")
        summary = csv_rows(write_summary_csv, records, comparison)
        self.assertEqual(summary[1]["error"], "bad selection")
        self.assertEqual(summary[2]["status"], "cancelled")
        self.assertEqual(summary[3]["status"], "incomparable")
        self.assertEqual(summary[3]["retained_features"], "")

    def test_default_matrix_adds_only_scope_columns_needed_to_disambiguate(self):
        first = record()
        receptor_id = first["chemical_structure"]["ids_a"][0]
        receptor = next(atom for atom in first["chemical_structure"]["atoms"] if atom["id"] == receptor_id)

        def add_residue(obj, segi, chain, identity):
            atom = dict(receptor, id=identity, object=obj, segi=segi, chain=chain)
            first["chemical_structure"]["atoms"].append(atom)
            first["chemical_structure"]["ids_a"].append(identity)
            row = deepcopy(first["interactions"][0])
            row["a_ids"] = [identity]
            first["interactions"].append(row)

        add_residue("copy", "S1", "B", "copy:1")
        rows = csv_rows(write_matrix_csv, [first], build_comparison([first]))
        self.assertNotIn("object", rows[0])  # Chain alone distinguishes this copy.
        self.assertNotIn("segi", rows[0])
        add_residue("copy", "S1", "A", "copy:2")
        rows = csv_rows(write_matrix_csv, [first], build_comparison([first]))
        self.assertIn("object", rows[0])
        self.assertNotIn("segi", rows[0])
        add_residue("copy", "S2", "A", "copy:3")
        rows = csv_rows(write_matrix_csv, [first], build_comparison([first]))
        self.assertIn("object", rows[0])
        self.assertIn("segi", rows[0])
        self.assertEqual({(r["object"], r["segi"]) for r in rows},
                         {("demo_complex", ""), ("copy", "S1"), ("copy", "S2")})

    def test_concise_summary_omits_provenance_and_detailed_preserves_it(self):
        first = record()
        comparison = build_comparison([first])
        concise = csv_rows(write_summary_csv, [first], comparison)[0]
        self.assertEqual(list(concise), ["ligand", "status", "reference", "matched_records", "candidate_records",
                                         "retained_features", "new_features", "lost_features", "error"])
        self.assertEqual(concise["matched_records"], "2")
        self.assertEqual(concise["reference"], "True")
        detailed = csv_rows(write_summary_csv, [first], comparison, detailed=True)[0]
        self.assertEqual(detailed["receptor_selection"], first["selection_a"])
        self.assertEqual(detailed["ligand_selection"], first["selection_b"])
        self.assertEqual(json.loads(detailed["parameters_json"]), first["parameters"])
        self.assertEqual(detailed["state"], "1")

    def test_matrix_separates_evidence_statuses_with_insertion_codes(self):
        first = record()
        first["interactions"] = [deepcopy(first["interactions"][0]) for _ in range(2)]
        first["interactions"][1]["status"] = "candidate"
        receptor_id = first["chemical_structure"]["ids_a"][0]
        next(atom for atom in first["chemical_structure"]["atoms"] if atom["id"] == receptor_id)["resi"] = "-12A"
        rows = csv_rows(write_matrix_csv, [first], build_comparison([first]))
        self.assertEqual({row["evidence_status"] for row in rows}, {"matched", "candidate"})
        self.assertEqual({row["residue"] for row in rows}, {"LYS -12A"})
        self.assertTrue(all(row["1 · one [reference]"] == "1" for row in rows))

    def test_atomic_export_preserves_destination_on_partial_write_or_replace_failure(self):
        records = [record()]
        comparison = build_comparison(records)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "existing.csv"
            path.write_bytes(b"previous complete report")

            def failing_writer(records, comparison, stream, detailed=False):
                stream.write("incomplete replacement")
                raise ValueError("simulated serialization failure")

            with patch("interaction_inspector.comparison.write_matrix_csv", side_effect=failing_writer):
                with self.assertRaisesRegex(ValueError, "serialization failure"):
                    export_comparison(records, comparison, path, matrix=True)
            self.assertEqual(path.read_bytes(), b"previous complete report")
            self.assertEqual(list(Path(directory).iterdir()), [path])
            with patch("interaction_inspector.comparison.os.replace", side_effect=PermissionError("locked")):
                with self.assertRaises(PermissionError):
                    export_comparison(records, comparison, path)
            self.assertEqual(path.read_bytes(), b"previous complete report")
            self.assertEqual(list(Path(directory).iterdir()), [path])
            export_comparison(records, comparison, path, matrix=True)
            self.assertTrue(path.read_bytes().startswith(b"\xef\xbb\xbf"))
            self.assertIn("residue,chain,interaction_type,evidence_status", path.read_text(encoding="utf-8-sig"))
            export_comparison(records, comparison, path, matrix=True, detailed=True)
            self.assertIn("task_1_minimum_reported_distance_A", path.read_text(encoding="utf-8-sig"))

    def test_invalid_export_extension_cannot_replace_unrelated_file(self):
        records = [record()]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "previous.txt"
            path.write_text("preserved", encoding="utf-8")
            with self.assertRaises(ValueError):
                export_comparison(records, build_comparison(records), path)
            self.assertEqual(path.read_text(encoding="utf-8"), "preserved")


if __name__ == "__main__":
    unittest.main()
