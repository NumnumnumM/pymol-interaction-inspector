"""Readable exports retain measured geometry and reproducible full results."""

from copy import deepcopy
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from interaction_inspector import report
from tests.fixtures import export_fixture


def concise(result):
    stream = io.StringIO(newline="")
    report._write_csv(result, stream)
    text = stream.getvalue()
    return list(csv.DictReader(io.StringIO(text, newline=""))), text


class ExportTests(unittest.TestCase):
    def test_concise_csv_shortens_identity_and_keeps_meaningful_geometry(self):
        result = export_fixture()
        before = deepcopy(result)
        rows, text = concise(result)
        hydrogen = next(row for row in rows if row["type"] == "hbond")
        self.assertEqual((hydrogen["a_residue"], hydrogen["b_residue"]), ("LYS 57", "ASP 231"))
        self.assertEqual((hydrogen["a_atoms"], hydrogen["b_atoms"]), ("NZ", "OD1"))
        self.assertEqual((hydrogen["a_chain"], hydrogen["b_chain"]), ("A", "B"))
        self.assertEqual((hydrogen["distance_A"], hydrogen["D_H_A_deg"]), ("3.00", "180.0"))
        salt = next(row for row in rows if row["type"] == "salt_bridge")
        self.assertEqual((salt["distance_definition"], salt["distance_A"]), ("charge_centers", "3.16"))
        self.assertEqual(salt["nearest_atom_distance_A"], "3.00")
        self.assertNotIn("demo_complex", text)
        self.assertNotIn("selection_a", hydrogen)
        self.assertEqual(result, before)

    def test_metadata_preserves_insertion_code_and_alternate_identifier(self):
        result = export_fixture()
        row = next(row for row in result["interactions"] if row["type"] == "hbond")
        result["interactions"] = [row]
        result["atoms"][row["a_ids"][0]].update(resn="ALA", resi="-96A", chain="", name="CA", alt="B")
        row["a_residue"] = "stale_object/-/Z/WRONG 1"
        rows, _ = concise(result)
        self.assertEqual((rows[0]["a_residue"], rows[0]["a_chain"], rows[0]["a_atoms"]),
                         ("ALA -96A", "", "CA.B"))

    def test_filtered_export_keeps_original_row_numbers_and_referenced_hydrogen(self):
        result = export_fixture()
        index = next(i for i, row in enumerate(result["interactions"]) if row["type"] == "hbond")
        selected = report.filtered_result(result, [index], "LYS", ["hbond"], {})
        rows, _ = concise(selected)
        self.assertEqual(rows[0]["interaction"], str(index + 1))
        self.assertIn(result["interactions"][index]["hydrogen_id"], selected["atoms"])
        self.assertEqual(selected["parameters"], result["parameters"])
        self.assertEqual(len(result["interactions"]), 2)

    def test_json_preserves_full_data_and_csv_is_excel_compatible(self):
        result = export_fixture()
        before = deepcopy(result)
        with tempfile.TemporaryDirectory() as directory:
            full, table = Path(directory)/"result.json", Path(directory)/"result.csv"
            report.export_result(result, full)
            report.export_result(result, table)
            self.assertEqual(json.loads(full.read_text(encoding="utf-8")), before)
            self.assertTrue(table.read_bytes().startswith(b"\xef\xbb\xbf"))
            with table.open(encoding="utf-8-sig", newline="") as stream:
                self.assertEqual(len(list(csv.DictReader(stream))), len(result["interactions"]))
        self.assertEqual(result, before)

    def test_detailed_csv_keeps_full_identifiers_and_reproducibility_fields(self):
        result = export_fixture()
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory)/"detailed.csv"
            report.export_result(result, target, csv_mode="detailed")
            with target.open(encoding="utf-8-sig", newline="") as stream:
                rows = list(csv.DictReader(stream))
        self.assertEqual(rows[0]["a_residue"], "demo_complex/-/A/LYS 57")
        self.assertIn("demo_complex:", rows[0]["a_atoms"])
        self.assertEqual(rows[0]["selection_a"], result["selection_a"])
        self.assertEqual(rows[0]["occupancy_policy"], "auto")
        self.assertEqual(rows[0]["rules_version"], "2.5.2")

    def test_failed_write_and_invalid_mode_leave_existing_file_intact(self):
        result = export_fixture()
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory)/"previous.csv"
            target.write_text("previous result", encoding="utf-8")
            with self.assertRaises(ValueError):
                report.export_result(result, target, csv_mode="incorrect")
            with patch.object(report, "_write_csv", side_effect=RuntimeError("synthetic failure")):
                with self.assertRaisesRegex(RuntimeError, "synthetic failure"):
                    report.export_result(result, target)
            self.assertEqual(target.read_text(encoding="utf-8"), "previous result")
            self.assertEqual(list(Path(directory).iterdir()), [target])

    def test_unknown_angle_differs_from_zero_and_stale_source_is_explicit(self):
        result = export_fixture()
        row = next(row for row in result["interactions"] if row["type"] == "hbond")
        result["interactions"] = [row]
        result["source_validation"] = {"status": "changed", "reason": "Coordinates changed; analyze again."}
        row["angle"] = 0.0
        rows, _ = concise(result)
        self.assertEqual(rows[0]["D_H_A_deg"], "0.0")
        self.assertEqual(rows[0]["source_status"], "changed")
        self.assertEqual(rows[0]["source_validation_reason"], result["source_validation"]["reason"])
        row["angle"] = None
        self.assertEqual(concise(result)[0][0]["D_H_A_deg"], "")


if __name__ == "__main__":
    unittest.main()
