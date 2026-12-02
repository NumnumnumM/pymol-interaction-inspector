"""Peptide diagrams must retain every source contact and true chemical graph."""

from copy import deepcopy
import math
import unittest

from interaction_inspector.diagram_routes import route_metrics
from interaction_inspector.diagram_titles import title_is_outward, title_is_adjacent

from interaction_inspector.ligand_layout import layout_molecule
from interaction_inspector.peptide_layout import layout_peptide, _place_titles, _rank_label_routes, _route, _segment_box


def _fragment(key, resi, chain):
    atoms = [dict(id=key+":"+name, name=name, elem=elem, formal_charge=charge,
                  resn="ASP", resi=str(resi), chain=chain)
             for name, elem, charge in (("N", "N", 0), ("CA", "C", 0), ("C", "C", 0),
                                        ("O", "O", 0), ("CB", "C", 0), ("OD1", "O", -1))]
    bonds = [(atoms[a]["id"], atoms[b]["id"], order)
             for a, b, order in ((0, 1, 1), (1, 2, 1), (2, 3, 2), (1, 4, 1), (4, 5, 1))]
    drawing = layout_molecule(atoms, bonds)
    return dict(drawing, atoms=atoms, ports=[], otherExternalConnections=[],
                residueKey=key, resn="ASP", resi=str(resi), chain=chain)


def model(count=20):
    fragments, rows, sites, outline = {}, [], [], []
    receptor_sites = [0, 1, 1, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 6, 6, 6, 7, 8, 8]
    for n in range(9):
        key = "source/P/P/ASP " + str(n+1)
        fragments[key] = _fragment(key, n+1, "P")
        sites.append(dict(key=key, resi=str(n+1)))
        outline.append(dict(key=key, resi=str(n+1), resn="ASP", point=(math.sin(n*.6), n*3.),
                            coord=(math.sin(n*.6), n*3., 0.), segment=0, break_before=n == 0))
    keys = [s["key"] for s in sites]
    for n in range(count):
        site = receptor_sites[n % len(receptor_sites)]
        ligand_key = keys[site]
        receptor_key = "source/A/A/ASP " + str(100+n)
        fragments[receptor_key] = _fragment(receptor_key, 100+n, "A")
        lid, rid = fragments[ligand_key]["atoms"][3]["id"], fragments[receptor_key]["atoms"][0]["id"]
        rows.append(dict(index=n*3+2, id=n*3+2, number=n+1, type="hbond", status="candidate",
                         distance=2.8+n*.01, ligandFragment=ligand_key, receptorFragment=receptor_key,
                         ligand_ids=[lid], receptor_ids=[rid], ligand_atom_pairs=[(lid, rid, 2.8+n*.01)],
                         a_ids=[rid], b_ids=[lid], a_residue=receptor_key, b_residue=ligand_key))
    return dict(fragments=fragments, rows=rows, sites=sites, outline=outline)


def overlaps(a, b):
    return a[0] < b[0]+b[2] and a[0]+a[2] > b[0] and a[1] < b[1]+b[3] and a[1]+a[3] > b[1]


class PeptideLayoutTests(unittest.TestCase):
    def test_narrow_legal_corridor_uses_smaller_corner_clearance(self):
        boxes = [(30., 0., 20., 60.), (53., 40., 20., 60.)]
        path = _route((10., 75.), (90., 25.), boxes, 100., 100.)
        self.assertGreater(len(path), 2)
        self.assertFalse(any(_segment_box(a, b, box)
                             for a, b in zip(path, path[1:]) for box in boxes))
        self.assertEqual((path[0], path[-1]), ((10., 75.), (90., 25.)))

    def test_crossing_diagnostics_match_actual_routes_without_omitting_rows(self):
        source = model(20)
        plan = layout_peptide(source)
        actual, reported = route_metrics(plan["contacts"]), plan["diagnostics"]
        for key, value in actual.items():
            self.assertEqual(reported[key+"_after"], value)
        self.assertLessEqual(reported["crossings_after"], reported["crossings_before"])
        self.assertEqual(reported["route_obstacles_after"], 0)
        self.assertEqual(reported["node_overlaps"], 0)
        self.assertEqual(reported["label_overlaps"], 0)
        self.assertEqual({c["index"] for c in plan["contacts"]}, {r["index"] for r in source["rows"]})

    def assert_clear(self, plan):
        nodes = plan["fragments"]
        boxes = [n["bounds"] for n in nodes]+[n["title"]["bounds"] for n in nodes]
        for i, a in enumerate(boxes):
            for b in boxes[i+1:]:
                self.assertFalse(overlaps(a, b), (a, b))
        labels = [c["label_bounds"] for c in plan["contacts"]]
        for i, a in enumerate(labels):
            for b in labels[i+1:]+boxes+plan["diagnostics"].get("protected_bounds", []):
                self.assertFalse(overlaps(a, b), (a, b))
        for node in nodes:
            self.assertEqual(set(node["positions"]), {a["id"] for a in node["fragment"]["atoms"]})
            self.assertTrue(all(math.isfinite(v) for p in node["positions"].values() for v in p))
        for entry in plan["index_entries"]:
            x, y = entry["position"]
            entry_box = (x, y, entry["width"], entry["height"])
            for box in boxes+labels:
                self.assertFalse(overlaps(entry_box, box), (entry_box, box))

    def test_all_contacts_and_exact_source_ids_are_preserved(self):
        source = model()
        before = deepcopy(source)
        plan = layout_peptide(source)
        self.assertEqual(len(plan["contacts"]), 20)
        self.assertEqual(len(plan["index_entries"]), 20)
        self.assertEqual(len(plan["fragments"]), 29)
        self.assertEqual({c["index"] for c in plan["contacts"]}, {r["index"] for r in source["rows"]})
        self.assertEqual({c["number"] for c in plan["contacts"]}, {str(n).zfill(2) for n in range(1, 21)})
        self.assertEqual(source, before)
        self.assert_clear(plan)

    def test_same_pair_multiple_contacts_detail_is_exact_one(self):
        source = model(1)
        first = source["rows"][0]
        for n in (5, 11):
            source["rows"].append(dict(first, index=n, id=n, number=n+1, distance=3+n*.01))
        for row in source["rows"]:
            detail = layout_peptide(source, detail_index=row["index"])
            self.assertEqual(len(detail["fragments"]), 2)
            self.assertEqual([c["index"] for c in detail["contacts"]], [row["index"]])
            self.assertEqual(detail["contacts"][0]["row"]["distance"], row["distance"])
            self.assertFalse(detail["index_entries"])
        with self.assertRaises(ValueError):
            layout_peptide(source, detail_index=999)

    def test_filter_keeps_original_number_and_complete_graph(self):
        source = model()
        selected = source["rows"][7]
        source["rows"] = [selected]
        plan = layout_peptide(source)
        self.assertEqual(plan["contacts"][0]["number"], "08")
        self.assertEqual(plan["contacts"][0]["index"], selected["index"])
        self.assertEqual(len(plan["fragments"]), 2)
        self.assert_clear(plan)

    def test_no_ca_keeps_all_residues_and_contacts(self):
        source = model(7)
        source["outline"] = []
        plan = layout_peptide(source)
        self.assertFalse(plan["trace"])
        self.assertFalse(plan["trace_labels"])
        self.assertEqual(len(plan["contacts"]), 7)
        self.assertEqual(len(plan["fragments"]), len({r["ligandFragment"] for r in source["rows"]})+7)

    def test_projected_contour_is_uniformly_scaled_and_keeps_breaks(self):
        source = model(4)
        source["outline"][4]["break_before"] = True
        source["outline"][4]["segment"] = 1
        plan = layout_peptide(source)
        scale = math.dist(plan["trace"][0]["point"], plan["trace"][1]["point"])/math.dist(source["outline"][0]["point"], source["outline"][1]["point"])
        for i in range(2, 9):
            self.assertAlmostEqual(math.dist(plan["trace"][i-1]["point"], plan["trace"][i]["point"]),
                scale*math.dist(source["outline"][i-1]["point"], source["outline"][i]["point"]))
        self.assertTrue(plan["trace"][4]["break_before"])
        self.assertEqual(plan["trace"][4]["segment"], 1)

    def test_salt_bridge_uses_group_centers(self):
        source = model(1)
        row = source["rows"][0]
        lf, rf = source["fragments"][row["ligandFragment"]], source["fragments"][row["receptorFragment"]]
        row.update(type="salt_bridge", ligand_ids=[a["id"] for a in lf["atoms"][:2]],
                   receptor_ids=[a["id"] for a in rf["atoms"][2:4]])
        plan = layout_peptide(source, detail_index=row["index"])
        for endpoint, node, ids in zip((plan["contacts"][0]["points"][0], plan["contacts"][0]["points"][-1]),
                                      plan["fragments"], (row["ligand_ids"], row["receptor_ids"])):
            expected = tuple(sum(node["positions"][k][axis] for k in ids)/len(ids) for axis in (0, 1))
            self.assertEqual(endpoint, expected)

    def test_narrow_canvas_expands_spacing_and_stays_complete(self):
        plan = layout_peptide(model(), width=645)
        self.assertEqual(len(plan["contacts"]), 20)
        self.assertEqual(len(plan["index_entries"]), 20)
        self.assert_clear(plan)

    def test_unknown_source_endpoint_is_not_silently_dropped(self):
        source = model(1)
        source["rows"][0]["ligand_ids"] = ["unavailable"]
        source["rows"][0]["ligand_atom_pairs"] = []
        with self.assertRaises(ValueError):
            layout_peptide(source)

    def test_more_than_twenty_contacts_grow_canvas_without_limiting_rows(self):
        source = model(45)
        plan = layout_peptide(source)
        self.assertEqual(len(plan["contacts"]), 45)
        self.assertEqual(len(plan["index_entries"]), 45)
        self.assertGreater(plan["height"], layout_peptide(model())["height"])
        self.assert_clear(plan)

    def test_nonfinite_width_is_rejected_and_source_is_not_mutated(self):
        source = model(1)
        before = deepcopy(source)
        for value in (float("nan"), float("inf"), -float("inf")):
            with self.assertRaises(ValueError):
                layout_peptide(source, width=value)
        self.assertEqual(source, before)

    def test_many_contact_sites_keep_all_contour_labels_without_overlap(self):
        source = model(24)
        source["sites"], source["outline"] = [], []
        for n, row in enumerate(source["rows"]):
            key = "source/P/P/ASP " + str(200+n)
            source["fragments"][key] = _fragment(key, 200+n, "P")
            lid = source["fragments"][key]["atoms"][3]["id"]
            rid = row["receptor_ids"][0]
            row.update(ligandFragment=key, ligand_ids=[lid], ligand_atom_pairs=[(lid, rid, row["distance"])])
            source["sites"].append(dict(key=key, resi=str(200+n)))
            source["outline"].append(dict(key=key, resi=str(200+n), point=(math.sin(n*.2), n*3.)))
        plan = layout_peptide(source)
        labels = [p for p in plan["trace_labels"] if "from" in p]
        self.assertEqual(len(labels), 24)
        self.assertEqual(len(plan["contacts"]), 24)
        boxes = [(p["point"][0]-11, p["point"][1]-13, 22, 17) for p in labels]
        for i, a in enumerate(boxes):
            for b in boxes[i+1:]:
                self.assertFalse(overlaps(a, b))
        self.assert_clear(plan)

    def test_outward_name_in_dense_sector_keeps_a_clear_association_with_own_structure(self):
        # A dense upper sector has a 22.8px chemical gap: atom bodies are clear,
        # yet an unadjusted 20px title with padding would be sent far away.
        def node(body, name):
            center = (body[0]+body[2]/2, body[1]+body[3]/2)
            return dict(bounds=body, center=center, positions={name: center}, ports=[],
                        title=dict(text=name, point=(center[0], body[1]-9),
                                   bounds=(center[0]-50, body[1]-24, 100, 20)))
        target = node((450., 158.8, 108., 128.), "target")
        nodes = [target, node((465., 30., 78., 106.), "upper"),
                 node((310., 55., 92., 105.), "left"), node((594., 59., 117., 98.), "right")]
        core = (330., 296., 340., 423.)
        before = target["bounds"]
        _place_titles(nodes, core, 1000, 1050)
        self.assertLessEqual(math.dist(before[:2], target["bounds"][:2]), 10.)
        self.assertTrue(title_is_outward(target["bounds"], target["title"]["bounds"], (500., 525.)))
        self.assertLess(target["title"]["point"][1], target["bounds"][1])
        self.assertTrue(title_is_adjacent(target["bounds"], target["title"]["bounds"],
                                          [n["bounds"] for n in nodes if n is not target]))
        self.assertNotIn("leader", target["title"], "Names must identify their structure by proximity")
        boxes = [n["bounds"] for n in nodes]+[n["title"]["bounds"] for n in nodes]+[core]
        for i, a in enumerate(boxes):
            for b in boxes[i+1:]:
                self.assertFalse(overlaps(a, b), (a, b))

    def test_fallback_number_stays_near_contact_when_short_detour_is_clear(self):
        # Straight-segment penalties prefer the distant label even though a
        # small detour reaches the nearby label without touching the obstacle.
        start, end, midpoint = (80., 150.), (80., 90.), (80., 120.)
        near, far = (118., 146.), (200., 40.)
        proposals = [(10000., near, (102., 130., 32., 32.)),
                     (0., far, (184., 24., 32., 32.))]
        ranked = _rank_label_routes(proposals, start, end, [(65., 112., 30., 22.)], 400., 400., midpoint)
        score, candidate, route = min(ranked, key=lambda r: r[0])
        self.assertEqual(candidate[1], near)
        self.assertEqual(score[0], 0)
        self.assertLess(math.dist(candidate[1], midpoint), 50.)
        self.assertLess(sum(math.dist(a, b) for a, b in zip(route, route[1:])), 150.)
        self.assertLessEqual(len(ranked), 16)


if __name__ == "__main__":
    unittest.main()
