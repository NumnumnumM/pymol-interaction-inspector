"""Tests for halogen bond, metal coordination, and clickable steric clash detection."""
from copy import deepcopy
import unittest

from interaction_inspector.engine import analyze
from tests.fixtures import atom


def _rows(result, kind):
    return [row for row in result["interactions"] if row["type"] == kind]


class ExtendedChemistryTests(unittest.TestCase):
    def test_halogen_bond_matched_angle_rejection_candidate_and_fluorine_excluded(self):
        # Linear C-Cl ... O at 3.2 Å, 180 deg -> matched halogen bond
        atoms = [
            atom(1, "C1", "C", (-1.7, 0.0, 0.0), resn="LIG", resi="1", chain="B"),
            atom(2, "CL1", "CL", (0.0, 0.0, 0.0), resn="LIG", resi="1", chain="B"),
            atom(3, "O", "O", (3.2, 0.0, 0.0), resn="ALA", resi="10", chain="A"),
            atom(4, "C", "C", (4.4, 0.0, 0.0), resn="ALA", resi="10", chain="A"),
        ]
        bonds = [(atoms[0]["id"], atoms[1]["id"], 1), (atoms[2]["id"], atoms[3]["id"], 2)]
        a, b = {atoms[2]["id"], atoms[3]["id"]}, {atoms[0]["id"], atoms[1]["id"]}
        res = analyze(atoms, bonds, a, b)
        xb = _rows(res, "halogen_bond")
        self.assertEqual(len(xb), 1)
        self.assertEqual(xb[0]["status"], "matched")
        self.assertAlmostEqual(xb[0]["distance"], 3.2)
        self.assertAlmostEqual(xb[0]["angle"], 180.0)
        self.assertEqual(xb[0]["donor_side"], "B")
        self.assertEqual(res["summary"][0]["halogen_bond"], 1)

        # Bent C-Cl ... O at 90 deg -> rejected cleanly
        bent = deepcopy(atoms)
        bent[0]["coord"] = [0.0, 1.7, 0.0]
        self.assertEqual(_rows(analyze(bent, bonds, a, b), "halogen_bond"), [])

        # Missing connectivity on Cl -> candidate halogen bond
        cand_res = analyze(atoms, [], a, b)
        cand = _rows(cand_res, "halogen_bond")
        self.assertEqual(len(cand), 1)
        self.assertEqual(cand[0]["status"], "candidate")
        self.assertIsNone(cand[0]["angle"])

        # Fluorine must NOT trigger halogen bond
        fl = deepcopy(atoms)
        fl[1]["elem"] = "F"
        fl[1]["name"] = "F1"
        self.assertEqual(_rows(analyze(fl, bonds, a, b), "halogen_bond"), [])

    def test_metal_coordination_detects_zn_and_mg_and_respects_cutoff(self):
        atoms = [
            atom(1, "ZN", "ZN", (0.0, 0.0, 0.0), resn="ZN", resi="500", chain="A", formal_charge=2),
            atom(2, "NE2", "N", (2.1, 0.0, 0.0), resn="HIS", resi="94", chain="B"),
            atom(3, "CE1", "C", (3.2, 0.8, 0.0), resn="HIS", resi="94", chain="B"),
            atom(4, "OD1", "O", (0.0, 2.5, 0.0), resn="ASP", resi="96", chain="B"),
            atom(5, "OD2", "O", (0.0, 3.6, 0.0), resn="ASP", resi="96", chain="B"),
        ]
        bonds = [(atoms[1]["id"], atoms[2]["id"], 1)]
        a = {atoms[0]["id"]}
        b = {x["id"] for x in atoms[1:]}
        res = analyze(atoms, bonds, a, b)
        mc = _rows(res, "metal_coordination")
        self.assertEqual(len(mc), 2)
        self.assertEqual(sorted(round(r["distance"], 2) for r in mc), [2.1, 2.5])
        self.assertTrue(all(r["status"] == "matched" for r in mc))
        self.assertEqual(res["applicability"]["metal_coordination"]["status"], "available")
        self.assertEqual(res["applicability"]["metal_coordination"]["matched"], 2)

        # Tighter cutoff excludes the 2.5 Å oxygen
        tight = analyze(atoms, bonds, a, b, {"metal_distance": 2.3})
        self.assertEqual(len(_rows(tight, "metal_coordination")), 1)

    def test_steric_clashes_are_recorded_sorted_and_empty_when_clean(self):
        atoms = [
            atom(1, "CA", "C", (0.0, 0.0, 0.0), resn="ALA", resi="10", chain="A"),
            atom(2, "CB", "C", (1.2, 0.0, 0.0), resn="ALA", resi="10", chain="A"),
            atom(3, "C1", "C", (0.9, 0.0, 0.0), resn="LIG", resi="1", chain="B"),
            atom(4, "C2", "C", (2.4, 0.0, 0.0), resn="LIG", resi="1", chain="B"),
        ]
        bonds = [(atoms[0]["id"], atoms[1]["id"], 1), (atoms[2]["id"], atoms[3]["id"], 1)]
        a, b = {atoms[0]["id"], atoms[1]["id"]}, {atoms[2]["id"], atoms[3]["id"]}
        res = analyze(atoms, bonds, a, b)
        clashes = res["clashes"]
        self.assertEqual(len(clashes), 3)  # (CA,C1)=0.9, (CB,C1)=0.3, (CB,C2)=1.2
        self.assertEqual([c["distance"] for c in clashes], sorted(c["distance"] for c in clashes))
        self.assertAlmostEqual(clashes[0]["distance"], 0.3)
        self.assertEqual(clashes[0]["a_atom"], "CB")
        self.assertEqual(clashes[0]["b_atom"], "C1")

        # Separate by 5 Å -> zero clashes
        clean = deepcopy(atoms)
        clean[2]["coord"] = [5.0, 0.0, 0.0]
        clean[3]["coord"] = [6.5, 0.0, 0.0]
        self.assertEqual(analyze(clean, bonds, a, b)["clashes"], [])


if __name__ == "__main__":
    unittest.main()
