"""Scientific behavior at a few important geometry and filtering boundaries."""

from copy import deepcopy
import math
import unittest

from interaction_inspector.engine import AnalysisCancelled, analyze
from tests.fixtures import atom, hydrophobic_fixture, polar_fixture


def rows_of(result, kind):
    return [row for row in result["interactions"] if row["type"] == kind]


class GeometryTests(unittest.TestCase):
    def test_hydrophobic_cutoff_and_missing_connectivity(self):
        for distance, count in ((4.0, 1), (4.0001, 0)):
            with self.subTest(distance=distance):
                result = analyze(*hydrophobic_fixture(distance))
                contacts = rows_of(result, "hydrophobic")
                self.assertEqual(len(contacts), count)
                if contacts:
                    self.assertAlmostEqual(contacts[0]["distance"], distance)
                    self.assertEqual(len(contacts[0]["atom_pairs"]), 1)
        atoms, _, a, b = hydrophobic_fixture()
        self.assertFalse(rows_of(analyze(atoms, [], a, b), "hydrophobic"))

    def test_short_covalent_paths_do_not_become_non_covalent_contacts(self):
        atoms, bonds, a, b = hydrophobic_fixture()
        bonds.append((atoms[0]["id"], atoms[2]["id"], 1))
        self.assertFalse(analyze(atoms, bonds, a, b)["interactions"])

    def test_hydrogen_bond_requires_angle_for_matched_status(self):
        atoms, bonds, a, b = polar_fixture()
        hydrogen = rows_of(analyze(atoms, bonds, a, b), "hbond")[0]
        self.assertEqual(hydrogen["status"], "matched")
        self.assertEqual(hydrogen["donor_side"], "A")
        self.assertEqual(hydrogen["hydrogen_id"], atoms[1]["id"])
        self.assertAlmostEqual(hydrogen["angle"], 180.0)
        self.assertAlmostEqual(hydrogen["distance"], 3.0)

        no_hydrogen = [atom for atom in atoms if atom["elem"] != "H"]
        candidate = rows_of(analyze(no_hydrogen, [], a, b), "hbond")[0]
        self.assertEqual(candidate["status"], "candidate")
        self.assertIsNone(candidate["angle"])

        atoms[1]["coord"] = [-1, 0, 0]  # D-H-A is zero degrees, below cutoff.
        self.assertFalse(rows_of(analyze(atoms, bonds, a, b), "hbond"))

    def test_salt_bridge_uses_complete_charge_group_centers(self):
        atoms, bonds, a, b = polar_fixture()
        salt = rows_of(analyze(atoms, bonds, a, b), "salt_bridge")[0]
        self.assertEqual(set(salt["b_ids"]), b)
        self.assertAlmostEqual(salt["distance"], math.sqrt(10))
        self.assertAlmostEqual(min(pair[2] for pair in salt["atom_pairs"]), 3.0)
        partial = analyze(atoms, bonds, a, {atoms[2]["id"]})
        self.assertFalse(rows_of(partial, "salt_bridge"))

    def test_role_swap_preserves_geometry_and_reverses_donor(self):
        atoms, bonds, a, b = polar_fixture()
        original = rows_of(analyze(atoms, bonds, a, b), "hbond")[0]
        swapped = rows_of(analyze(atoms, bonds, b, a), "hbond")[0]
        self.assertEqual(original["a_ids"], swapped["b_ids"])
        self.assertEqual(original["b_ids"], swapped["a_ids"])
        self.assertEqual(swapped["donor_side"], "B")
        self.assertEqual(original["distance"], swapped["distance"])
        self.assertEqual(original["angle"], swapped["angle"])


class FilteringAndControlTests(unittest.TestCase):
    def test_all_zero_occupancy_auto_policy_and_strict_policy(self):
        atoms, bonds, a, b = hydrophobic_fixture()
        for item in atoms:
            item["occupancy"] = 0.0
        before = deepcopy(atoms)
        auto = analyze(atoms, bonds, a, b)
        strict = analyze(atoms, bonds, a, b, {"occupancy_policy": "strict"})
        self.assertEqual(len(rows_of(auto, "hydrophobic")), 1)
        self.assertEqual(auto["atom_filter"]["A"]["auto_recovered"], 2)
        self.assertFalse(strict["interactions"])
        self.assertEqual(strict["atom_filter"]["A"]["excluded_occupancy"], 2)
        self.assertEqual(atoms, before)  # Analysis must not edit the input structure.

    def test_remote_positive_occupancy_prevents_local_zero_recovery(self):
        atoms, bonds, a, b = hydrophobic_fixture()
        for item in atoms[:2]:
            item["occupancy"] = 0.0
        atoms.append(atom(5, "CB", "C", (100, 0, 0), resi="200"))
        result = analyze(atoms, bonds, a, b)
        self.assertFalse(result["interactions"])
        self.assertEqual(result["atom_filter"]["A"]["auto_recovered"], 0)

    def test_alternate_conformers_and_explicit_alternate_selection(self):
        atoms = [
            atom(1, "NZ", "N", (0, 0, 0), resn="LYS", alt="A"),
            atom(2, "NZ", "N", (0.5, 0, 0), resn="LYS", alt="B"),
            atom(3, "OD1", "O", (3, 0, 0), resn="ASP", chain="B"),
            atom(4, "OD2", "O", (3, 2, 0), resn="ASP", chain="B"),
        ]
        a, b = {item["id"] for item in atoms[:2]}, {item["id"] for item in atoms[2:]}
        default = rows_of(analyze(atoms, [], a, b), "hbond")
        explicit = rows_of(analyze(atoms, [], {atoms[1]["id"]}, b), "hbond")
        self.assertTrue(default and explicit)
        self.assertTrue(all(row["a_ids"] == [atoms[0]["id"]] for row in default))
        self.assertTrue(all(row["a_ids"] == [atoms[1]["id"]] for row in explicit))
        self.assertAlmostEqual(min(row["distance"] for row in explicit), 2.5)

    def test_cancellation_does_not_leak_into_the_next_analysis(self):
        cancelled = False
        progress = []

        def update(percent, stage):
            nonlocal cancelled
            progress.append(percent)
            if percent >= 62:
                cancelled = True

        with self.assertRaises(AnalysisCancelled):
            analyze(*polar_fixture(), progress=update, cancel=lambda: cancelled)
        self.assertNotIn(100, progress)
        finished = []
        result = analyze(*polar_fixture(), progress=lambda percent, stage: finished.append(percent))
        self.assertTrue(result["interactions"])
        self.assertEqual(finished, sorted(finished))
        self.assertEqual((finished[0], finished[-1]), (0, 100))

    def test_invalid_selection_coordinates_and_parameters_fail_explicitly(self):
        atoms, bonds, a, b = hydrophobic_fixture()
        with self.assertRaises(ValueError):
            analyze(atoms, bonds, a, a)
        atoms[0]["coord"][0] = math.nan
        with self.assertRaises(ValueError):
            analyze(atoms, bonds, a, b)
        for parameters in ({"hbond_distance": -1}, {"salt_distance": math.inf},
                           {"occupancy_policy": "guess"}, {"unknown_cutoff": 3}):
            with self.subTest(parameters=parameters), self.assertRaises(ValueError):
                analyze(*hydrophobic_fixture(), settings=parameters)


if __name__ == "__main__":
    unittest.main()
