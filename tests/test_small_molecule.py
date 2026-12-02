"""Small-molecule drawings keep exact chemistry and each source contact."""

from copy import deepcopy
import math
import unittest

from interaction_inspector.ligand_layout import residue_key
from interaction_inspector.small_molecule import build_small_molecule_model, layout_small_molecule
from interaction_inspector.diagram_routes import route_metrics


def fixture(count=6, ligand_in_a=False):
    def atom(key, name, elem, resn, resi, chain, charge=0):
        return dict(id=key+":"+name, name=name, elem=elem, object="complex", segi="",
                    chain=chain, resn=resn, resi=str(resi), formal_charge=charge,
                    occupancy=1., alt="", coord=[0., 0., 0.], is_protein=chain == "A")
    ligand = [atom("ligand", "C"+str(i), "C", "LIG", 1, "L") for i in range(6)]
    ligand += [atom("ligand", "N", "N", "LIG", 1, "L", 1),
               atom("ligand", "O", "O", "LIG", 1, "L", -1)]
    bonds = [(ligand[i]["id"], ligand[(i+1) % 6]["id"], 1.5) for i in range(6)]
    bonds += [(ligand[0]["id"], ligand[6]["id"], 1), (ligand[3]["id"], ligand[7]["id"], 2)]
    source, rows = list(ligand), []
    for n in range(count):
        key = "receptor"+str(n)
        receptor = [atom(key, name, elem, "ASP", 90+n, "A", -1 if name == "OD1" else 0)
                    for name, elem in (("N", "N"), ("CA", "C"), ("C", "C"),
                                       ("O", "O"), ("CB", "C"), ("CG", "C"), ("OD1", "O"))]
        bonds += [(receptor[a]["id"], receptor[b]["id"], order)
                  for a, b, order in ((0, 1, 1), (1, 2, 1), (2, 3, 2),
                                      (1, 4, 1), (4, 5, 1), (5, 6, 2))]
        source.extend(receptor)
        la, ra = ligand[n % 8]["id"], receptor[n % 7]["id"]
        a, b = (la, ra) if ligand_in_a else (ra, la)
        rows.append(dict(type="hbond", status="candidate", distance=2.7+n*.01,
                         a_residue=residue_key(ligand[0] if ligand_in_a else receptor[0]),
                         b_residue=residue_key(receptor[0] if ligand_in_a else ligand[0]),
                         a_ids=[a], b_ids=[b], atom_pairs=[[a, b, 2.7+n*.01]],
                         a_point=[1., 2., 3.], b_point=[4., 5., 6.], notes=["source note"]))
    structure = dict(atoms=source, bonds=bonds,
                     ids_a=[a["id"] for a in (ligand if ligand_in_a else source[8:])],
                     ids_b=[a["id"] for a in (source[8:] if ligand_in_a else ligand)])
    candidate = dict(key=residue_key(ligand[0]), atoms=deepcopy(ligand))
    return structure, rows, candidate


def overlaps(a, b):
    return a[0] < b[0]+b[2] and a[0]+a[2] > b[0] and a[1] < b[1]+b[3] and a[1]+a[3] > b[1]


class SmallMoleculeTests(unittest.TestCase):
    def build(self, count=6, **kwargs):
        structure, rows, candidate = fixture(count, **kwargs)
        return build_small_molecule_model(structure, rows, candidate)

    def assert_clear(self, plan):
        boxes = [b for node in plan["fragments"] for b in (node["bounds"], node["title"]["bounds"])]
        for i, a in enumerate(boxes):
            for b in boxes[i+1:]:
                self.assertFalse(overlaps(a, b), (a, b))
        labels = [c["label_bounds"] for c in plan["contacts"]]
        for i, a in enumerate(labels):
            for b in labels[i+1:]+boxes:
                self.assertFalse(overlaps(a, b), (a, b))
        for node in plan["fragments"]:
            self.assertEqual(set(node["positions"]), {a["id"] for a in node["fragment"]["atoms"]})
            self.assertTrue(all(math.isfinite(v) for p in node["positions"].values() for v in p))
        for entry in plan["index_entries"]:
            x, y = entry["position"]
            for box in boxes+labels:
                self.assertFalse(overlaps((x, y, entry["width"], entry["height"]), box))

    def test_full_source_graph_orders_charge_and_no_input_mutation(self):
        structure, rows, candidate = fixture()
        before = deepcopy((structure, rows, candidate))
        model = build_small_molecule_model(structure, rows, candidate)
        self.assertEqual((structure, rows, candidate), before)
        for key, fragment in model["fragments"].items():
            ids = {a["id"] for a in structure["atoms"] if residue_key(a) == key}
            self.assertEqual({a["id"] for a in fragment["atoms"]}, ids)
            self.assertEqual({tuple(b) for b in fragment["bonds"]},
                             {tuple(b) for b in structure["bonds"] if b[0] in ids and b[1] in ids})
        ligand = model["fragments"][candidate["key"]]
        self.assertEqual([a["formal_charge"] for a in ligand["atoms"][-2:]], [1, -1])
        self.assertTrue(any(b[2] == 1.5 for b in ligand["bonds"]))

    def test_both_target_orientations_preserve_original_rows(self):
        for in_a in (False, True):
            structure, rows, candidate = fixture(ligand_in_a=in_a)
            model = build_small_molecule_model(structure, rows, candidate)
            for index, row in enumerate(model["rows"]):
                self.assertEqual(row["index"], index)
                self.assertEqual(row["ligand_side"], "A" if in_a else "B")
                self.assertTrue(row["ligand_atom_pairs"][0][0].startswith("ligand:"))
                for field, value in rows[index].items():
                    self.assertEqual(row[field], value)
            # A snapshot with the same molecule represented in either direction
            # remains correct on a per-row basis; no global side is assumed.
            rows[1]["a_residue"], rows[1]["b_residue"] = rows[1]["b_residue"], rows[1]["a_residue"]
            rows[1]["a_ids"], rows[1]["b_ids"] = rows[1]["b_ids"], rows[1]["a_ids"]
            rows[1]["atom_pairs"] = [[b, a, d] for a, b, d in rows[1]["atom_pairs"]]
            mixed = build_small_molecule_model(structure, rows, candidate)
            self.assertNotEqual(mixed["rows"][0]["ligand_side"], mixed["rows"][1]["ligand_side"])

    def test_filter_keeps_numbers_and_full_ligand_and_receptor(self):
        structure, rows, candidate = fixture(8)
        model = build_small_molecule_model(structure, rows, candidate, visible_indices=[6, 2])
        self.assertEqual([(r["index"], r["number"]) for r in model["rows"]], [(2, 3), (6, 7)])
        self.assertEqual(model["all_contact_indices"], list(range(8)))
        self.assertEqual(len(model["fragments"]), 3)
        self.assertEqual(len(model["fragments"][candidate["key"]]["atoms"]), 8)
        self.assertEqual(model["summary"]["totalInteractions"], 8)

    def test_same_residue_internal_rows_are_not_ligand_receptor_contacts(self):
        structure, rows, candidate = fixture(1)
        rows.insert(0, dict(rows[0], a_residue=candidate["key"], b_residue=candidate["key"]))
        model = build_small_molecule_model(structure, rows, candidate)
        self.assertEqual(model["all_contact_indices"], [1])
        self.assertEqual(model["rows"][0]["index"], 1)

    def test_missing_snapshot_or_wrong_endpoint_is_explicit(self):
        structure, rows, candidate = fixture(1)
        for field in ("a_ids", "b_ids"):
            wrong = deepcopy(rows)
            wrong[0][field] = ["unknown"]
            with self.assertRaises(ValueError):
                build_small_molecule_model(structure, wrong, candidate)
        wrong = deepcopy(rows)
        wrong[0]["atom_pairs"][0][0] = "unknown"
        with self.assertRaises(ValueError):
            build_small_molecule_model(structure, wrong, candidate)
        with self.assertRaises(ValueError):
            build_small_molecule_model(dict(structure, atoms=candidate["atoms"]), rows, candidate)

    def test_missing_bonds_stay_missing_and_annotate_contact(self):
        structure, rows, candidate = fixture(1)
        # Remove all ligand bonds without allowing a drawing heuristic to
        # connect its coincident atoms or infer charges/bond orders.
        ids = {a["id"] for a in candidate["atoms"]}
        structure["bonds"] = [b for b in structure["bonds"] if b[0] not in ids and b[1] not in ids]
        model = build_small_molecule_model(structure, rows, candidate)
        self.assertFalse(model["fragments"][candidate["key"]]["bonds"])
        self.assertEqual(set(model["fragments"][candidate["key"]]["isolated"]), ids)
        self.assertTrue(model["rows"][0]["source_warning"])
        self.assertTrue(model["warnings"])
        self.assertEqual(len(layout_small_molecule(model)["contacts"]), 1)

    def test_no_contact_and_single_atom_ligands_remain_visible(self):
        structure, rows, candidate = fixture(3)
        model = build_small_molecule_model(structure, rows, candidate, visible_indices=[])
        plan = layout_small_molecule(model)
        self.assertEqual(len(plan["fragments"]), 1)
        self.assertFalse(plan["contacts"])
        self.assertEqual(len(plan["fragments"][0]["positions"]), 8)
        self.assert_clear(plan)
        first = candidate["atoms"][0]
        structure = dict(atoms=[first], bonds=[], ids_a=[], ids_b=[first["id"]])
        mono = build_small_molecule_model(structure, [], dict(candidate, atoms=[first]))
        plan = layout_small_molecule(mono)
        self.assertEqual(len(plan["fragments"][0]["positions"]), 1)
        self.assertFalse(mono["warnings"])

    def test_overview_keeps_all_rows_structures_clear_and_deterministic(self):
        for count in (1, 6, 20):
            model = self.build(count)
            before = deepcopy(model)
            plan = layout_small_molecule(model)
            self.assertEqual(len(plan["contacts"]), count)
            self.assertEqual(len(plan["index_entries"]), count)
            self.assertEqual(len(plan["fragments"]), count+1)
            self.assertEqual({c["index"] for c in plan["contacts"]}, set(range(count)))
            self.assertEqual(model, before)
            self.assertEqual(plan, layout_small_molecule(model))
            self.assert_clear(plan)

    def test_many_rows_same_pair_are_not_channel_aggregated(self):
        structure, rows, candidate = fixture(1)
        rows = [dict(rows[0], distance=2.7+n*.01) for n in range(24)]
        plan = layout_small_molecule(build_small_molecule_model(structure, rows, candidate))
        self.assertEqual(len(plan["contacts"]), 24)
        self.assertEqual(len(plan["fragments"]), 2)
        self.assert_clear(plan)

    def test_crossing_diagnostics_match_complete_drawn_polylines(self):
        model = self.build(20)
        plan = layout_small_molecule(model)
        actual, reported = route_metrics(plan["contacts"]), plan["diagnostics"]
        for key, value in actual.items():
            self.assertEqual(reported[key+"_after"], value)
        self.assertLessEqual(reported["crossings_after"], reported["crossings_before"])
        self.assertEqual(reported["route_obstacles_after"], 0)
        self.assertEqual(reported["node_overlaps"], 0)
        self.assertEqual(reported["label_overlaps"], 0)
        self.assertEqual([int(c["number"]) for c in plan["contacts"]], list(range(1, 21)))

    def test_details_keep_one_exact_source_contact_and_whole_structures(self):
        model = self.build()
        for row in model["rows"]:
            plan = layout_small_molecule(model, detail_index=row["index"])
            self.assertEqual([c["index"] for c in plan["contacts"]], [row["index"]])
            self.assertEqual(len(plan["fragments"]), 2)
            self.assertEqual(plan["contacts"][0]["row"], row)
            self.assert_clear(plan)
        with self.assertRaises(ValueError):
            layout_small_molecule(model, detail_index=999)

    def test_salt_and_pi_centers_use_full_source_groups(self):
        for kind in ("salt_bridge", "pi_stacking", "cation_pi"):
            structure, rows, candidate = fixture(1)
            rows[0].update(type=kind, b_ids=[a["id"] for a in candidate["atoms"][:3]],
                           a_ids=[a["id"] for a in structure["atoms"][8:11]])
            model = build_small_molecule_model(structure, rows, candidate)
            plan = layout_small_molecule(model)
            contact = plan["contacts"][0]
            for point, node, ids in ((contact["points"][0], plan["fragments"][0], model["rows"][0]["ligand_ids"]),
                                     (contact["points"][-1], plan["fragments"][1], model["rows"][0]["receptor_ids"])):
                expected = tuple(sum(node["positions"][i][axis] for i in ids)/len(ids) for axis in (0, 1))
                self.assertEqual(point, expected)

    def test_water_bridge_keeps_water_identity_and_two_leg_distances(self):
        structure, rows, candidate = fixture(1)
        rows[0].update(type="water_bridge", water_id="water:42", water_residue="complex/-/W/HOH 42",
                       geometry=dict(leg_a=dict(distance=2.7), leg_b=dict(distance=3.1)))
        model = build_small_molecule_model(structure, rows, candidate)
        for detail in (None, 0):
            contact = layout_small_molecule(model, detail_index=detail)["contacts"][0]
            self.assertTrue(contact["water_bridge"])
            self.assertEqual(contact["row"]["geometry"], rows[0]["geometry"])
            self.assertEqual(contact["row"]["water_id"], "water:42")

    def test_narrow_canvas_and_invalid_width(self):
        model = self.build(9)
        plan = layout_small_molecule(model, width=645)
        self.assertGreaterEqual(plan["width"], 740)
        self.assert_clear(plan)
        for value in (float("nan"), float("inf"), -float("inf"), 16001):
            with self.assertRaises(ValueError):
                layout_small_molecule(model, width=value)


if __name__ == "__main__":
    unittest.main()
