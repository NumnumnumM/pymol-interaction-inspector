"""Radial captions keep their requested side and clear chemical content."""

from copy import deepcopy
import math
import unittest

from interaction_inspector.diagram_titles import (OutwardTitleSpaceError,
    place_outward_titles, title_is_outward, title_is_inward, title_is_adjacent,
    _segment_hits_box, _clear_candidates)


def node(name, body, title_width=140.):
    x, y, width, height = body
    center = x+width/2, y+height/2
    return dict(key=name, occurrence=name, center=center, bounds=body,
                fragment=dict(atoms=[dict(id=name, coord=(1., 2., 3.))], bonds=[]),
                positions={name: center}, ports=[],
                title=dict(text=name, point=(center[0], y-9.),
                           bounds=(center[0]-title_width/2, y-24., title_width, 20.)))


def move(item, dx, dy):
    item["positions"] = {key: (point[0]+dx, point[1]+dy) for key, point in item["positions"].items()}
    item["center"] = item["center"][0]+dx, item["center"][1]+dy
    x, y, width, height = item["bounds"]
    item["bounds"] = x+dx, y+dy, width, height


def overlaps(a, b):
    return (a[0] < b[0]+b[2] and a[0]+a[2] > b[0]
            and a[1] < b[1]+b[3] and a[1]+a[3] > b[1])


class OutwardTitleTests(unittest.TestCase):
    def check(self, nodes, width=600., height=600., center=(300., 300.)):
        boxes = [n["bounds"] for n in nodes]+[n["title"]["bounds"] for n in nodes]
        for item in nodes:
            title = item["title"]
            self.assertTrue(title_is_outward(item["bounds"], title["bounds"], center))
            self.assertEqual(title["placement"], "outward")
            self.assertEqual(title["layout_center"], center)
            self.assertGreater(title["outward_projection"], 0.)
            self.assertGreater(title["radial_distance_gain"], 0.)
            self.assertTrue(title_is_adjacent(item["bounds"], title["bounds"],
                [other["bounds"] for other in nodes if other is not item]))
            self.assertNotIn("leader", title)
            self.assertGreaterEqual(title["bounds"][0], 3.)
            self.assertGreaterEqual(title["bounds"][1], 3.)
            self.assertLessEqual(title["bounds"][0]+title["bounds"][2], width-3.)
            self.assertLessEqual(title["bounds"][1]+title["bounds"][3], height-3.)
        for index, first in enumerate(boxes):
            for second in boxes[index+1:]:
                self.assertFalse(overlaps(first, second), (first, second))

    def test_top_and_bottom_names_are_beyond_respective_chemical_edges(self):
        nodes = [node("north", (250., 45., 100., 60.)), node("south", (250., 495., 100., 60.))]
        place_outward_titles(nodes, (250., 250., 100., 100.), 600., 600.)
        self.check(nodes)
        self.assertLess(nodes[0]["title"]["bounds"][1]+20., nodes[0]["bounds"][1])
        self.assertGreater(nodes[1]["title"]["bounds"][1], nodes[1]["bounds"][1]+60.)

    def test_side_canvas_edges_allow_clear_outward_diagonals(self):
        nodes = [node("left", (60., 270., 80., 60.)), node("right", (460., 270., 80., 60.))]
        place_outward_titles(nodes, (250., 250., 100., 100.), 600., 600.)
        self.check(nodes)
        self.assertTrue(any(item["title"]["outward_mode"] == "diagonal" for item in nodes))

    def test_extreme_edge_uses_bounded_whole_node_micro_move(self):
        item = node("left", (12., 270., 80., 60.))
        original = deepcopy(item)
        place_outward_titles([item], (250., 250., 100., 100.), 600., 600., move=move)
        self.check([item])
        distance = math.dist(item["center"], original["center"])
        self.assertGreater(distance, 0.)
        self.assertLessEqual(distance, 64.+1.e-6)
        self.assertEqual(item["fragment"], original["fragment"])
        dx = item["center"][0]-original["center"][0]
        dy = item["center"][1]-original["center"][1]
        self.assertEqual(item["positions"]["left"], (original["positions"]["left"][0]+dx,
                                                       original["positions"]["left"][1]+dy))

    def test_lower_side_captions_never_return_above_their_own_fragment(self):
        nodes = [node("lower_left", (70., 420., 80., 55.)), node("lower_right", (450., 420., 80., 55.))]
        place_outward_titles(nodes, (250., 250., 100., 100.), 600., 600., move=move)
        self.check(nodes)
        for item in nodes:
            body = item["bounds"]
            title = item["title"]["bounds"]
            self.assertGreaterEqual(title[1]+title[3]/2, body[1]+body[3]/2)

    def test_conflicting_names_are_packed_without_mutating_chemical_metadata(self):
        nodes = [node("first", (180., 80., 65., 55.), 160.),
                 node("second", (265., 70., 65., 55.), 160.),
                 node("third", (350., 80., 65., 55.), 160.)]
        original = deepcopy(nodes)
        place_outward_titles(nodes, (250., 250., 100., 100.), 600., 600., move=move)
        self.check(nodes)
        for source, actual in zip(original, nodes):
            self.assertEqual(actual["fragment"], source["fragment"])
            self.assertEqual(actual["title"]["text"], source["title"]["text"])
        repeat = deepcopy(original)
        place_outward_titles(repeat, (250., 250., 100., 100.), 600., 600., move=move)
        self.assertEqual(repeat, nodes)

    def test_impossible_outer_caption_raises_instead_of_selecting_inner_space(self):
        item = node("too_wide", (50., 50., 20., 20.), 300.)
        with self.assertRaises(OutwardTitleSpaceError):
            place_outward_titles([item], None, 200., 200.)
        self.assertFalse(title_is_outward((250., 500., 100., 60.), (230., 470., 140., 20.), (300., 300.)))

    def test_protected_content_cannot_force_a_distant_caption_or_leader(self):
        item = node("north", (250., 220., 100., 80.))
        protected = (180., 130., 370., 65.)
        calls = []
        def route(start, end, obstacles, width, height):
            calls.append((start, end, list(obstacles)))
            return [start, (160., start[1]), (160., end[1]), end]
        with self.assertRaises(OutwardTitleSpaceError):
            place_outward_titles([item], protected, 600., 600., center=(300., 400.), route=route)
        self.assertEqual(calls, [])
        self.assertNotIn("leader", item["title"])

    def test_empty_and_explicit_layout_center(self):
        self.assertIsNone(place_outward_titles([], None, 600., 700.))
        item = node("bottom", (250., 495., 100., 60.))
        # The index footer is not part of the ring's radial centre.
        place_outward_titles([item], None, 600., 900., center=(300., 300.))
        self.check([item], height=900.)

    def test_local_whole_node_clearance_precedes_any_distant_caption(self):
        item = node("north", (250., 300., 100., 80.))
        before = deepcopy(item)
        moves = []
        def record_move(actual, dx, dy):
            moves.append((dx, dy))
            move(actual, dx, dy)
        place_outward_titles([item], (180., 160., 370., 120.), 600., 650.,
                             center=(300., 500.), move=record_move)
        self.assertTrue(moves)
        self.assertLessEqual(math.dist(item["center"], before["center"]), 64.+1.e-6)
        self.assertEqual(item["fragment"], before["fragment"])
        self.assertTrue(title_is_outward(item["bounds"], item["title"]["bounds"], (300., 500.)))
        self.assertTrue(title_is_adjacent(item["bounds"], item["title"]["bounds"]))
        self.assertNotIn("leader", item["title"])

    def test_contact_corridor_cannot_push_caption_away_from_its_own_structure(self):
        original = node("north", (250., 220., 100., 80.))
        plain = deepcopy(original)
        corridor = [(300., 220.), (300., 20.)]
        place_outward_titles([plain], None, 600., 600., center=(300., 400.))
        self.assertTrue(_segment_hits_box(*corridor, plain["title"]["bounds"]))
        changed = deepcopy(original)
        paths = [corridor]
        before = deepcopy(paths)
        place_outward_titles([changed], None, 600., 600., center=(300., 400.), soft_paths=paths)
        self.assertEqual(paths, before)
        self.assertEqual(changed["positions"], original["positions"])
        self.assertEqual(changed["bounds"], original["bounds"])
        self.assertTrue(title_is_outward(changed["bounds"], changed["title"]["bounds"], (300., 400.)))
        self.assertEqual(changed["title"]["soft_path_hits"], 1)
        self.assertTrue(title_is_adjacent(changed["bounds"], changed["title"]["bounds"]))
        self.assertNotIn("leader", changed["title"])

    def test_unavoidable_soft_corridors_do_not_remove_an_outward_caption(self):
        item = node("north", (250., 220., 100., 80.))
        paths = [[(float(x), 0.), (float(x), 600.)] for x in range(0, 601, 20)]
        place_outward_titles([item], None, 600., 600., center=(300., 400.), soft_paths=paths)
        self.assertTrue(title_is_outward(item["bounds"], item["title"]["bounds"], (300., 400.)))
        self.assertGreater(item["title"]["soft_path_hits"], 0)
        self.assertEqual(item["title"]["text"], "north")


class InwardTitleTests(unittest.TestCase):
    def check(self, nodes, core, width=600., height=600., center=(300., 300.)):
        for item in nodes:
            body, title = item["bounds"], item["title"]
            box = title["bounds"]
            self.assertTrue(title_is_inward(body, box, center), (body, box, center))
            self.assertEqual(title["placement"], "inward")
            self.assertGreater(title["face_projection"], 0.)
            self.assertLess(title["outward_projection"], 0.)
            self.assertLess(title["radial_distance_gain"], 0.)
            self.assertTrue(title_is_adjacent(body, box,
                [other["bounds"] for other in nodes if other is not item]))
            self.assertNotIn("leader", title)
            # Independently test proximity and clearance, not just metadata.
            body_center = body[0]+body[2]/2, body[1]+body[3]/2
            caption_center = box[0]+box[2]/2, box[1]+box[3]/2
            self.assertLess(math.dist(caption_center, center), math.dist(body_center, center))
            self.assertGreaterEqual(box[0], 3.)
            self.assertGreaterEqual(box[1], 3.)
            self.assertLessEqual(box[0]+box[2], width-3.)
            self.assertLessEqual(box[1]+box[3], height-3.)
            for other in nodes:
                self.assertFalse(overlaps(box, other["bounds"]))
                if other is not item:
                    self.assertFalse(overlaps(box, other["title"]["bounds"]))
            if core:
                self.assertFalse(overlaps(box, core))

    def test_inner_top_and_bottom_captions_clear_the_centre_facing_edge(self):
        nodes = [node("top peptide", (250., 95., 100., 60.)),
                 node("bottom peptide", (250., 445., 100., 60.))]
        for item in nodes:
            item["role"] = "ligand"
        source = deepcopy(nodes)
        core = (250., 250., 100., 100.)
        place_outward_titles(nodes, core, 600., 600., inward_roles=("ligand",))
        self.check(nodes, core)
        self.assertGreater(nodes[0]["title"]["bounds"][1], 155.)
        self.assertLess(nodes[1]["title"]["bounds"][1]+20., 445.)
        for before, actual in zip(source, nodes):
            self.assertEqual(actual["positions"], before["positions"])
            self.assertEqual(actual["bounds"], before["bounds"])

    def test_inner_side_caption_uses_clear_tangent_beside_protected_core(self):
        item = node("right peptide", (450., 260., 80., 80.))
        core = (250., 250., 100., 100.)
        before = deepcopy(item)
        place_outward_titles([item], core, 600., 600., inward_occurrences=("right peptide",))
        self.check([item], core)
        self.assertEqual(item["bounds"], before["bounds"])
        self.assertGreater(abs(item["title"]["bounds"][1]+10.-300.), 50.)
        self.assertEqual(item["title"]["facing_mode"], "diagonal")

    def test_role_policy_preserves_analytical_identity_and_works_with_manual_A_contour(self):
        inner = node("source A selected", (250., 95., 100., 60.))
        inner.update(role="ligand", analysis_side="A")
        inner["title"].update(color="side_a", analysis_side="A", text="A受体 ARG99 · A链")
        inner["title"]["leader"] = [(300., 100.), (300., 250.)]
        outer = node("source B surrounding", (250., 500., 100., 55.))
        outer.update(role="receptor", analysis_side="B")
        outer["title"].update(color="side_b", analysis_side="B", text="B选取 LEU12 · A链")
        nodes = [inner, outer]
        before = deepcopy(nodes)
        place_outward_titles(nodes, (250., 250., 100., 100.), 600., 600., inward_roles=("ligand",))
        self.assertTrue(title_is_inward(inner["bounds"], inner["title"]["bounds"], (300., 300.)))
        self.assertTrue(title_is_outward(outer["bounds"], outer["title"]["bounds"], (300., 300.)))
        self.assertEqual([n["title"]["placement"] for n in nodes], ["inward", "outward"])
        for original, actual in zip(before, nodes):
            for key in ("fragment", "analysis_side", "positions", "bounds"):
                self.assertEqual(actual[key], original[key])
            for key in ("text", "color", "analysis_side"):
                self.assertEqual(actual["title"][key], original["title"][key])
            self.assertNotIn("accent", actual["title"])
            self.assertNotIn("leader", actual["title"])

    def test_occurrence_policy_does_not_relabel_duplicate_source_residue(self):
        nodes = [node("same source", (250., 95., 100., 60.)),
                 node("same source", (250., 500., 100., 55.))]
        nodes[0]["occurrence"] = "ligand:same source"
        nodes[1]["occurrence"] = "receptor:same source"
        place_outward_titles(nodes, None, 600., 600.,
                             inward_occurrences={"ligand:same source"})
        self.assertEqual([n["title"]["placement"] for n in nodes], ["inward", "outward"])
        self.assertEqual([n["key"] for n in nodes], ["same source", "same source"])

    def test_tight_core_uses_bounded_whole_node_clearance_without_outward_fallback(self):
        item = node("tight peptide", (250., 190., 100., 60.))
        before = deepcopy(item)
        core = (220., 265., 160., 100.)
        place_outward_titles([item], core, 600., 600., move=move,
                             inward_occurrences=("tight peptide",))
        self.check([item], core)
        distance = math.dist(item["center"], before["center"])
        self.assertGreater(distance, 0.)
        self.assertLessEqual(distance, 64.+1.e-6)
        self.assertEqual(item["fragment"], before["fragment"])
        dx, dy = item["center"][0]-before["center"][0], item["center"][1]-before["center"][1]
        self.assertEqual(item["positions"]["tight peptide"],
                         (before["positions"]["tight peptide"][0]+dx,
                          before["positions"]["tight peptide"][1]+dy))

    def test_impossible_inner_space_raises_even_when_outward_space_exists(self):
        item = node("no inner room", (250., 260., 100., 80.))
        with self.assertRaises(OutwardTitleSpaceError):
            place_outward_titles([item], None, 600., 600.,
                                 inward_occurrences=("no inner room",))
        self.assertNotIn("placement", item["title"])
        self.assertFalse(title_is_inward(item["bounds"], (230., 220., 140., 20.), (300., 300.)))

    def test_mixed_caption_packing_is_deterministic_and_preserves_source(self):
        nodes = [node("first", (180., 80., 65., 55.), 160.),
                 node("second", (265., 70., 65., 55.), 160.),
                 node("third", (350., 80., 65., 55.), 160.)]
        for item in nodes:
            item["role"] = "ligand"
        before = deepcopy(nodes)
        core = (250., 250., 100., 100.)
        place_outward_titles(nodes, core, 600., 600., move=move, inward_roles=("ligand",))
        self.check(nodes, core)
        repeat = deepcopy(before)
        place_outward_titles(repeat, core, 600., 600., move=move, inward_roles=("ligand",))
        self.assertEqual(repeat, nodes)
        self.assertEqual([n["fragment"] for n in nodes], [n["fragment"] for n in before])
        self.assertEqual([n["title"]["text"] for n in nodes], [n["title"]["text"] for n in before])


class AdjacentTitleTests(unittest.TestCase):
    def test_adjacent_caption_is_aligned_and_closer_to_its_owner(self):
        body = (200., 200., 100., 80.)
        self.assertTrue(title_is_adjacent(body, (180., 176., 140., 20.)))
        self.assertFalse(title_is_adjacent(body, (180., 150., 140., 20.)), "30px gap exceeds locality cap")
        self.assertFalse(title_is_adjacent(body, (250., 176., 140., 20.)), "A corner-aligned label is ambiguous")
        self.assertFalse(title_is_adjacent(body, (180., 176., 140., 20.),
                                          [(200., 150., 100., 24.)]), "A foreign body is nearer")

    def test_mutually_conflicting_local_names_use_bounded_complete_node_shift(self):
        nodes = [node("first", (180., 80., 65., 55.), 160.),
                 node("second", (265., 70., 65., 55.), 160.),
                 node("third", (350., 80., 65., 55.), 160.)]
        original = deepcopy(nodes)
        core = (250., 250., 100., 100.)
        place_outward_titles(nodes, core, 600., 600., move=move,
                             inward_occurrences={n["occurrence"] for n in nodes})
        self.assertTrue(any(n["center"] != old["center"] for n, old in zip(nodes, original)))
        for item, old in zip(nodes, original):
            self.assertLessEqual(math.dist(item["center"], old["center"]), 64.+1.e-6)
            self.assertEqual(item["fragment"], old["fragment"])
            self.assertTrue(title_is_adjacent(item["bounds"], item["title"]["bounds"],
                [other["bounds"] for other in nodes if other is not item]))
            self.assertNotIn("leader", item["title"])


class CaptionCacheTests(unittest.TestCase):
    def test_moving_foreign_chemistry_invalidates_clearance_without_stale_body_index(self):
        owner = node("owner", (250., 220., 100., 80.))
        neighbor = node("neighbor", (220., 180., 160., 30.))
        nodes, cache = [owner, neighbor], {}
        before = deepcopy(owner)
        blocked = _clear_candidates(owner, nodes, None, (300., 400.), 600., 600.,
                                    candidate_cache=cache)
        self.assertEqual(blocked, [])
        move(neighbor, 0., -100.)
        clear = _clear_candidates(owner, nodes, None, (300., 400.), 600., 600.,
                                  candidate_cache=cache)
        fresh = _clear_candidates(owner, nodes, None, (300., 400.), 600., 600.)
        self.assertTrue(clear)
        self.assertEqual(clear, fresh)
        self.assertEqual(owner, before)
        for _score, box, _projection in clear:
            self.assertFalse(overlaps(box, neighbor["bounds"]))
            self.assertTrue(title_is_adjacent(owner["bounds"], box, [neighbor["bounds"]]))


if __name__ == "__main__":
    unittest.main()
