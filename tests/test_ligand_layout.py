"""Chemical depiction must retain the source graph without inventing chemistry."""

from copy import deepcopy
import math
import unittest

from interaction_inspector.ligand_layout import (layout_molecule, ligand_candidates,
    prepare_chemical_structure, residue_key, single_region_candidate)


def atoms(count, **extra):
    return [dict(id="a{}".format(i), elem="C", object="demo", segi="", chain="L", resn="LIG", resi="1",
                 coord=[0, 0, 0], name="C{}".format(i), formal_charge=0, **extra) for i in range(count)]


def ring_bonds(size, offset=0):
    return [("a{}".format(i+offset), "a{}".format((i+1)%size+offset), 2 if i%2 else 1) for i in range(size)]


class LigandLayoutTests(unittest.TestCase):
    def test_single_region_draws_complete_residue_without_expanding_target(self):
        source = atoms(4, is_protein=True)
        for atom in source:
            atom.update(chain="A", resn="ASP", resi="189")
        source[-1].update(id="context", resi="190")
        snapshot = dict(atoms=source, ids_b=["a1"], ids_a=["context"])
        before = deepcopy(snapshot)
        candidate = single_region_candidate(snapshot)
        self.assertEqual(candidate["key"], residue_key(source[0]))
        self.assertEqual({atom["id"] for atom in candidate["atoms"]}, {"a0", "a1", "a2"})
        self.assertEqual(candidate["side"], "B")
        self.assertEqual(snapshot, before)
        self.assertFalse(ligand_candidates(snapshot))
        snapshot["ids_b"].append("context")
        self.assertIsNone(single_region_candidate(snapshot))

    def assert_valid(self, drawing, count):
        self.assertEqual(len(drawing["positions"]), count)
        points = list(drawing["positions"].values())
        self.assertTrue(all(math.isfinite(v) for p in points for v in p))
        for i, a in enumerate(points):
            for b in points[i+1:]:
                self.assertGreater(math.dist(a, b), .35)

    def test_benzene_regular_ring_and_exact_source_orders(self):
        source, bonds = atoms(6), ring_bonds(6)
        before = deepcopy((source, bonds))
        drawing = layout_molecule(source, bonds)
        self.assert_valid(drawing, 6)
        self.assertEqual(drawing["bonds"], bonds)
        self.assertEqual((source, bonds), before)
        for a, b, _ in bonds:
            self.assertAlmostEqual(math.dist(drawing["positions"][a], drawing["positions"][b]), 1.)
        self.assertEqual(len(drawing["rings"]), 1)

    def test_fused_rings_share_an_edge_without_overlapping(self):
        bonds = ring_bonds(6)+[("a0", "a6", 1), ("a6", "a7", 2), ("a7", "a8", 1), ("a8", "a9", 2), ("a9", "a1", 1)]
        drawing = layout_molecule(atoms(10), bonds)
        self.assert_valid(drawing, 10)
        self.assertEqual(len(drawing["rings"]), 2)
        for a, b, _ in bonds:
            self.assertAlmostEqual(math.dist(drawing["positions"][a], drawing["positions"][b]), 1., places=5)

    def test_chain_and_branches_have_real_connectivity(self):
        bonds = [("a{}".format(i), "a{}".format(i+1), 1) for i in range(9)] + [("a4", "a10", 2), ("a4", "a11", 1)]
        drawing = layout_molecule(atoms(12), bonds)
        self.assert_valid(drawing, 12)
        self.assertEqual(drawing["bonds"], bonds)
        self.assertFalse(drawing["rings"])

    def test_spiro_and_ring_linked_by_chain(self):
        bonds = ring_bonds(6)+[("a0", "a6", 1), ("a6", "a7", 1), ("a7", "a8", 1), ("a8", "a9", 1), ("a9", "a0", 1)]
        bonds += [("a4", "a10", 1), ("a10", "a11", 1)] + ring_bonds(6, 11)
        drawing = layout_molecule(atoms(17), bonds)
        self.assert_valid(drawing, 17)
        self.assertEqual(len(drawing["rings"]), 3)

    def test_disconnected_and_missing_bonds_are_explicit(self):
        source = atoms(4)
        # Deliberately coincident 3D coordinates must not produce a new bond.
        drawing = layout_molecule(source, [("a0", "a1", 0)])
        self.assert_valid(drawing, 4)
        self.assertEqual(drawing["bonds"], [("a0", "a1", 0)])
        self.assertEqual(drawing["isolated"], ["a2", "a3"])
        self.assertTrue(drawing["warnings"])

    def test_hydrogen_hidden_without_changing_heavy_atom_charges(self):
        source = atoms(2)
        source[0].update(elem="N", formal_charge=1)
        source[1]["elem"] = "H"
        original = deepcopy(source)
        drawing = layout_molecule(source, [("a0", "a1", 1)])
        self.assert_valid(drawing, 1)
        self.assertEqual(drawing["bonds"], [])
        self.assertEqual(source, original)

    def test_deterministic_independent_of_coordinates_and_atom_order(self):
        source, bonds = atoms(7), ring_bonds(6)+[("a0", "a6", 1)]
        first = layout_molecule(source, bonds)
        for i, atom in enumerate(source):
            atom["coord"] = [i*90, -i*27, i*200]
        self.assertEqual(first, layout_molecule(list(reversed(source)), bonds))

    def test_complete_residue_candidate_excludes_protein_and_water(self):
        source = atoms(4)
        source[2].update(resn="ALA", resi="2", is_protein=True)
        source[3].update(resn="HOH", resi="3", is_protein=False)
        structure = dict(atoms=source, ids_a=["a2", "a3"], ids_b=["a0"])
        candidates = ligand_candidates(structure)
        self.assertEqual(len(candidates), 1)
        self.assertEqual([a["id"] for a in candidates[0]["atoms"]], ["a0", "a1"])
        self.assertEqual(candidates[0]["key"], residue_key(source[0]))
        self.assertEqual(ligand_candidates(None), [])

    def test_hydrogen_only_target_still_chooses_complete_ligand(self):
        source = atoms(3)
        source[2]["elem"] = "H"
        candidates = ligand_candidates(dict(atoms=source, ids_a=["a2"], ids_b=[]))
        self.assertEqual([a["id"] for a in candidates[0]["atoms"]], ["a0", "a1"])

    def test_snapshot_uses_same_selected_alternate_as_evidence(self):
        source = atoms(4)
        for atom, alt, occupancy in zip(source, ("", "A", "B", "B"), (1, .9, .4, .4)):
            atom.update(alt=alt, occupancy=occupancy)
        structure = dict(atoms=source, bonds=[("a0", "a1", 1), ("a0", "a2", 1), ("a2", "a3", 2)],
                         ids_a=[], ids_b=["a2"])
        original = deepcopy(structure)
        active = prepare_chemical_structure(structure)
        self.assertEqual([a["id"] for a in active["atoms"]], ["a0", "a2", "a3"])
        drawing = layout_molecule(active["atoms"], active["bonds"])
        self.assertEqual(drawing["bonds"], [("a0", "a2", 1), ("a2", "a3", 2)])
        self.assertEqual(structure, original)

    def test_snapshot_occupancy_policy_and_whole_object_context(self):
        source = atoms(2)
        for atom in source:
            atom["occupancy"] = 0
        structure = dict(atoms=source, bonds=[("a0", "a1", 1)], ids_a=[], ids_b=["a0"])
        self.assertEqual(len(prepare_chemical_structure(structure)["atoms"]), 2)
        self.assertEqual(prepare_chemical_structure(structure, {"occupancy_policy": "strict"})["atoms"], [])
        structure["nonzero_scopes"] = [["demo"]]
        self.assertEqual(prepare_chemical_structure(structure)["atoms"], [])


if __name__ == "__main__":
    unittest.main()
