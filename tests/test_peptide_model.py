"""Source chemistry, complete contacts and shape projection stay independent."""

from copy import deepcopy
import math
import unittest

from interaction_inspector.ligand_layout import prepare_chemical_structure, residue_key
from interaction_inspector.peptide_model import build_peptide_model, peptide_candidates


def residue(resi, x, *, obj="complex", chain="P", segi="", resn="ALA", offset=0,
            ca=True, isolated_o=False):
    atoms = []
    for n, (name, element, delta) in enumerate((
            ("N", "N", (-1., 0., 0.)), ("CA", "C", (0., .4, .3)),
            ("C", "C", (1., 0., 0.)), ("O", "O", (1.5, -.8, 0.)),
            ("CB", "C", (0., 1.4, .5)))):
        if name == "CA" and not ca:
            continue
        atoms.append(dict(id="{}:{}:{}:{}:{}".format(obj, segi, chain, resi, name),
                          object=obj, segi=segi, chain=chain, resi=str(resi), resn=resn,
                          name=name, elem=element, index=offset+n+1,
                          coord=[x+delta[0], delta[1], delta[2]],
                          occupancy=1., alt="", formal_charge=-1 if name == "O" else 0,
                          is_protein=True))
    ids = {a["name"]: a["id"] for a in atoms}
    bonds = [(ids[a], ids[b], order) for a, b, order in
             (("N", "CA", 1), ("CA", "C", 1), ("C", "O", 2), ("CA", "CB", 1))
             if a in ids and b in ids and not (isolated_o and b == "O")]
    return atoms, bonds


def fixture(*, peptide_in_a=False, missing_ca=False):
    p1, b1 = residue("10", 0, offset=10)
    p2, b2 = residue("10A", 3., offset=20, ca=not missing_ca)
    p3, b3 = residue("12", 6., offset=30, isolated_o=True)
    r1, br1 = residue("90", 2., chain="R", offset=100, resn="ASP")
    r2, br2 = residue("91", 5., chain="R", offset=110, resn="LYS")
    ids = lambda members: {a["name"]: a["id"] for a in members}
    bonds = b1+b2+b3+br1+br2+[(ids(p1)["C"], ids(p2)["N"], 1),
                              (ids(p2)["C"], ids(p3)["N"], 1),
                              (ids(r1)["C"], ids(r2)["N"], 1)]
    peptide, receptor = p1+p2+p3, r1+r2
    structure = dict(atoms=peptide+receptor, bonds=bonds,
                     ids_a=[a["id"] for a in (peptide if peptide_in_a else receptor)],
                     ids_b=[a["id"] for a in (receptor if peptide_in_a else peptide)])
    def row(p, r, kind, p_atom="O", distance=3.):
        pa, ra = ids(p)[p_atom], ids(r)["N"]
        a, b = (pa, ra) if peptide_in_a else (ra, pa)
        return dict(type=kind, status="candidate", distance=distance,
                    a_residue=residue_key(p[0] if peptide_in_a else r[0]),
                    b_residue=residue_key(r[0] if peptide_in_a else p[0]),
                    a_ids=[a], b_ids=[b], atom_pairs=[[a, b, distance]],
                    a_point=[0., 0., 0.], b_point=[1., 0., 0.], notes=["source"])
    rows = [row(p3, r2, "hbond"), row(p1, r1, "hbond"),
            row(p1, r1, "hbond", "N", 3.1), row(p1, r1, "salt_bridge"),
            row(p2, r2, "hydrophobic", "CB")]
    return structure, rows


def peptide_candidate(structure, side="B"):
    return next(c for c in peptide_candidates(structure) if c["chain"] == "P" and c["side"] == side)


class PeptideModelTests(unittest.TestCase):
    def test_metadata_candidates_keep_identity_and_build_detached_chemistry(self):
        structure, rows = fixture()
        for atom in structure['atoms']:
            atom['extra'] = {'values': [1, 2]}
        before = deepcopy((structure, rows))
        full = peptide_candidates(structure)
        metadata = peptide_candidates(structure, include_atoms=False)
        self.assertEqual(metadata, [{k: v for k, v in candidate.items() if k != 'atoms'}
                                    for candidate in full])
        for candidate, light in zip(full, metadata):
            expected = build_peptide_model(structure, rows, candidate)
            actual = build_peptide_model(structure, rows, light)
            expected['candidate'].pop('atoms')
            self.assertEqual(actual, expected)
            fragment = next(iter(actual['fragments'].values()))
            fragment['atoms'][0]['coord'][0] += 100
            fragment['atoms'][0]['extra']['values'].append(3)
            self.assertEqual((structure, rows), before)
        metadata[0]['residue_keys'].clear()
        self.assertEqual((structure, rows), before)

    def test_candidates_keep_target_and_complete_residue_identity(self):
        structure, _rows = fixture()
        # Only endpoint O atoms selected: full residue chemistry remains.
        structure["ids_b"] = [a["id"] for a in structure["atoms"]
                              if a["chain"] == "P" and a["name"] == "O"]
        before = deepcopy(structure)
        candidates = peptide_candidates(structure)
        self.assertEqual([c["side"] for c in candidates], ["B", "A"])
        peptide = peptide_candidate(structure)
        self.assertEqual([key.rsplit(" ", 1)[-1] for key in peptide["residue_keys"]], ["10", "10A", "12"])
        self.assertEqual(len(peptide["atoms"]), 15)
        self.assertEqual(structure, before)
        peptide["atoms"][0]["formal_charge"] = 17
        self.assertEqual(structure, before)

    def test_object_segment_chain_and_side_cannot_merge_candidates(self):
        structure, _rows = fixture()
        extra, bonds = residue("10", 100., obj="other", offset=300)
        extra2, bonds2 = residue("11", 103., obj="other", offset=310)
        seg, seg_b = residue("10", 200., segi="other", offset=400)
        seg2, seg_b2 = residue("11", 203., segi="other", offset=410)
        structure["atoms"] += extra+extra2+seg+seg2
        structure["bonds"] += bonds+bonds2+seg_b+seg_b2
        structure["ids_b"] += [a["id"] for a in extra+extra2+seg+seg2]
        candidates = [c for c in peptide_candidates(structure) if c["side"] == "B"]
        self.assertEqual(len(candidates), 3)
        self.assertEqual(len({c["key"] for c in candidates}), 3)
        self.assertEqual(sorted(len(c["residue_keys"]) for c in candidates), [2, 2, 3])

    def test_single_residue_and_unselected_context_do_not_make_polymer(self):
        structure, _rows = fixture()
        structure["ids_b"] = [a["id"] for a in structure["atoms"] if a["chain"] == "P" and a["resi"] == "10"]
        self.assertEqual([c["side"] for c in peptide_candidates(structure)], ["A"])
        self.assertEqual(peptide_candidates(None), [])

    def test_all_source_contacts_are_kept_and_filter_numbers_are_stable(self):
        structure, rows = fixture()
        before = deepcopy((structure, rows))
        candidate = peptide_candidate(structure)
        all_rows = build_peptide_model(structure, rows, candidate)
        filtered = build_peptide_model(structure, rows, candidate, [0, 2])
        self.assertEqual(len(all_rows["rows"]), 5)
        self.assertEqual(len({r["index"] for r in all_rows["rows"]}), 5)
        full_numbers = {r["index"]: r["number"] for r in all_rows["rows"]}
        self.assertEqual({r["index"]: r["number"] for r in filtered["rows"]},
                         {i: full_numbers[i] for i in (0, 2)})
        self.assertEqual(filtered["summary"]["totalInteractions"], 5)
        self.assertEqual(filtered["summary"]["interactions"], 2)
        self.assertEqual(all_rows["summary"]["residuePairs"], 3)
        self.assertEqual(sum(r["ligandFragment"] == candidate["residue_keys"][0]
                             for r in all_rows["rows"]), 3)
        self.assertEqual((structure, rows), before)

    def test_both_target_orientations_keep_original_rows_and_correct_pairs(self):
        for in_a, side in ((False, "B"), (True, "A")):
            structure, rows = fixture(peptide_in_a=in_a)
            model = build_peptide_model(structure, rows, peptide_candidate(structure, side))
            for row in model["rows"]:
                original = rows[row["index"]]
                self.assertEqual(row["a_ids"], original["a_ids"])
                self.assertEqual(row["b_ids"], original["b_ids"])
                self.assertEqual(row["atom_pairs"], original["atom_pairs"])
                self.assertEqual(row["ligand_side"], side)
                self.assertTrue(all(":P:" in pair[0] and ":R:" in pair[1]
                                    for pair in row["ligand_atom_pairs"]))

    def test_source_internal_orders_charges_and_isolated_contact_are_not_repaired(self):
        structure, rows = fixture()
        model = build_peptide_model(structure, rows, peptide_candidate(structure))
        for fragment in model["fragments"].values():
            source = {a["id"]: a for a in structure["atoms"]}
            for atom in fragment["atoms"]:
                self.assertEqual(atom["formal_charge"], source[atom["id"]]["formal_charge"])
            self.assertTrue(all(tuple(b) in structure["bonds"] for b in fragment["bonds"]))
        key = next(k for k in model["fragments"] if k.endswith("ALA 12"))
        fragment = model["fragments"][key]
        oxygen = next(a["id"] for a in fragment["atoms"] if a["name"] == "O")
        self.assertIn(oxygen, fragment["isolated"])
        ref = next(r for r in fragment["isolatedContactReferences"] if r["atomId"] == oxygen)
        self.assertEqual(ref["contactIds"], [0])
        self.assertTrue(any(b[2] == 2 for f in model["fragments"].values() for b in f["bonds"]))
        warned = {row["index"] for row in model["rows"] if row.get("source_warning")}
        self.assertEqual(warned, {0})
        warning = next(w for w in model["warnings"] if w["code"] == "isolated_contact_endpoint")
        self.assertEqual(warning["contactIndices"], [0])
        self.assertIn("未补造化学键", warning["message"])

    def test_isolated_single_atom_ion_is_not_a_missing_connection_warning(self):
        structure, rows = fixture()
        metal = dict(structure["atoms"][-1], id="metal", elem="ZN", resn="ZN", name="ZN", resi="100")
        structure["atoms"].append(metal)
        rows[0].update(a_residue=residue_key(metal), a_ids=["metal"], atom_pairs=[])
        model = build_peptide_model(structure, rows, peptide_candidate(structure))
        self.assertFalse(any(w["code"] == "isolated_contact_endpoint" and w["residueKey"] == residue_key(metal)
                             for w in model["warnings"]))

    def test_source_coordinate_separation_is_reported_without_changing_it(self):
        structure, rows = fixture()
        oxygen = next(a for a in structure["atoms"] if a["id"] == rows[0]["b_ids"][0])
        oxygen["coord"] = [90., 5., 4.]
        original = deepcopy(structure)
        model = build_peptide_model(structure, rows, peptide_candidate(structure))
        warning = next(w for w in model["warnings"] if w["code"] == "isolated_contact_endpoint")
        self.assertGreater(warning["sourceDistances"][0]["distance"], 58.)
        self.assertIn("同残基 C–O 距离", warning["message"])
        self.assertEqual(structure, original)

    def test_insertion_and_numbering_gap_follow_source_bonds_and_order(self):
        structure, rows = fixture()
        model = build_peptide_model(structure, rows, peptide_candidate(structure))
        self.assertEqual([r["resi"] for r in model["outline"]], ["10", "10A", "12"])
        self.assertEqual([r["break_before"] for r in model["outline"]], [True, False, False])
        fragment = model["fragments"][model["outline"][1]["key"]]
        self.assertEqual(len(fragment["ports"]), 2)

    def test_cross_segment_and_cross_chain_bonds_are_not_peptide_ports(self):
        structure, rows = fixture()
        pa = next(a for a in structure["atoms"] if a["chain"] == "P" and a["name"] == "N")
        ra = next(a for a in structure["atoms"] if a["chain"] == "R" and a["name"] == "C")
        structure["bonds"].append((pa["id"], ra["id"], 1))
        segment_atom = dict(ra, chain="P", segi="other", id="segment-C")
        structure["atoms"].append(segment_atom)
        structure["bonds"].append((pa["id"], segment_atom["id"], 1))
        model = build_peptide_model(structure, rows, peptide_candidate(structure))
        fragment = model["fragments"][residue_key(pa)]
        self.assertFalse(any(p["outside"]["chain"] == "R" for p in fragment["ports"]))
        self.assertFalse(any(p["outside"]["segi"] == "other" for p in fragment["ports"]))
        self.assertTrue(any(p["classification"] == "other_external_source_connection"
                            and p["outside"]["chain"] == "R" for p in fragment["otherExternalConnections"]))

    def test_no_source_backbone_bond_and_missing_ca_break_the_contour(self):
        structure, rows = fixture()
        structure["bonds"] = [b for b in structure["bonds"]
                               if not (":P:10:C" in b[0] and ":P:10A:N" in b[1])]
        model = build_peptide_model(structure, rows, peptide_candidate(structure))
        self.assertEqual([r["segment"] for r in model["outline"]], [0, 1, 1])
        self.assertIn("chain_break", {w["code"] for w in model["warnings"]})
        structure, rows = fixture(missing_ca=True)
        model = build_peptide_model(structure, rows, peptide_candidate(structure))
        self.assertEqual([r["resi"] for r in model["outline"]], ["10", "12"])
        self.assertEqual([r["segment"] for r in model["outline"]], [0, 1])
        self.assertIn("missing_ca", {w["code"] for w in model["warnings"]})
        self.assertEqual(model["summary"]["interactions"], 5)
        self.assertEqual(model["summary"]["peptideSites"], 3)

    def test_projection_uses_real_shape_with_uniform_scale_and_translation_invariance(self):
        structure, rows = fixture()
        candidate = peptide_candidate(structure)
        original = build_peptide_model(structure, rows, candidate)
        # A line in 3D projects to its actual length without axis stretching.
        first, last = original["outline"][0], original["outline"][-1]
        self.assertAlmostEqual(math.dist(first["point"], last["point"]),
                               math.dist(first["coord"], last["coord"]), places=9)
        for atom in structure["atoms"]:
            atom["coord"] = [atom["coord"][0]+130., atom["coord"][1]-47., atom["coord"][2]+12.]
        translated = build_peptide_model(structure, rows, candidate)
        for a, b in zip(original["outline"], translated["outline"]):
            for p, q in zip(a["point"], b["point"]):
                self.assertAlmostEqual(p, q, places=9)

    def test_snapshot_preparation_still_controls_zero_occupancy(self):
        structure, rows = fixture()
        for atom in structure["atoms"]:
            atom["occupancy"] = 0
        prepared = prepare_chemical_structure(structure, {"occupancy_policy": "auto"})
        self.assertEqual(len(peptide_candidates(prepared)), 2)
        strict = prepare_chemical_structure(structure, {"occupancy_policy": "strict"})
        self.assertEqual(peptide_candidates(strict), [])

    def test_selected_alternate_ca_drives_contour_and_chemical_fragment(self):
        structure, rows = fixture()
        atom = next(a for a in structure["atoms"] if a["chain"] == "P" and a["resi"] == "10"
                    and a["name"] == "CA")
        atom.update(alt="A", occupancy=.9)
        alternate = dict(atom, id="chosen-CA-B", alt="B", occupancy=.4, coord=[10., 2., 4.])
        structure["atoms"].append(alternate)
        structure["ids_b"].remove(atom["id"])
        structure["ids_b"].append(alternate["id"])
        for a, b, order in list(structure["bonds"]):
            if atom["id"] in (a, b):
                structure["bonds"].append((alternate["id"] if a == atom["id"] else a,
                                            alternate["id"] if b == atom["id"] else b, order))
        prepared = prepare_chemical_structure(structure)
        model = build_peptide_model(prepared, rows, peptide_candidate(prepared))
        outline_atom = next(r for r in model["outline"] if r["resi"] == "10")
        self.assertEqual(outline_atom["atom_id"], alternate["id"])
        self.assertEqual(outline_atom["coord"], alternate["coord"])
        fragment = model["fragments"][outline_atom["key"]]
        self.assertIn(alternate["id"], fragment["positions"])
        self.assertNotIn(atom["id"], fragment["positions"])

    def test_missing_endpoint_fails_instead_of_dropping_or_substituting_contacts(self):
        structure, rows = fixture()
        rows[0]["b_ids"] = ["absent"]
        with self.assertRaisesRegex(ValueError, "原子与来源残基不一致"):
            build_peptide_model(structure, rows, peptide_candidate(structure))
        structure, rows = fixture()
        rows[0]["atom_pairs"][0][1] = "absent"
        with self.assertRaisesRegex(ValueError, "原子对与来源残基不一致"):
            build_peptide_model(structure, rows, peptide_candidate(structure))


if __name__ == "__main__":
    unittest.main()
