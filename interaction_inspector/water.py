"""Single resolved water as an intermediary between polar atoms in two targets."""

from collections import defaultdict
from itertools import product
from math import dist

from .engine import MIN_WATER_DISTANCE, _H, _WATER, _angle, _check_cancel, _label, _nearby, _reskey, _row


def _compatible_alternates(ids, atoms):
    by_object = {}
    for i in ids:
        atom = atoms[i]
        if atom["alt"]:
            label = by_object.setdefault(atom["object"], atom["alt"])
            if label != atom["alt"]:
                return False
    return True


def _leg_options(endpoint, water, distance, atoms, roles, water_h, min_angle, coordinate=None):
    """Generate admissible directions and H assignments; known bad angles never pass."""
    donor, acceptor, endpoint_h, uncertain = roles[endpoint]
    options = []
    if coordinate is None:
        coordinate = getattr(atoms, "coordinate", None) or (lambda aid: atoms[aid]["coord"])
    for source, target, hs, direction in (
        (endpoint, water, endpoint_h, "endpoint"),
        (water, endpoint, water_h, "water"),
    ):
        if (direction == "endpoint" and not donor) or (direction == "water" and not acceptor):
            continue
        for h in sorted(hs) if hs else (None,):
            angle = None
            if h is not None:
                angle = _angle(coordinate(source), coordinate(h), coordinate(target))
                if angle is None or angle < min_angle:
                    continue
            options.append({"distance": distance, "donor": direction, "hydrogen_id": h,
                            "angle": angle, "status": "matched" if h and not uncertain else "candidate"})
    return options


def _choose_legs(i, j, w, a_options, b_options, atoms):
    # Rank equivalent assignments in stable endpoint order, independent of A/B.
    best = None
    best_score = None
    orientations = set()
    for left, right in product(a_options, b_options):
        _check_cancel()
        hl, hr = left["hydrogen_id"], right["hydrogen_id"]
        if hl is not None and hl == hr:
            continue
        if not _compatible_alternates([k for k in (i, j, w, hl, hr) if k is not None], atoms):
            continue
        legs = (left, right) if i < j else (right, left)
        directions = tuple(leg["donor"] for leg in legs)
        orientations.add(directions)
        score = (sum(leg["status"] == "matched" for leg in legs),
                 sum(leg["angle"] is not None for leg in legs),
                 sum(leg["angle"] or 0 for leg in legs),
                 directions, tuple(leg["hydrogen_id"] or "" for leg in legs))
        if best_score is None or score > best_score:
            best, best_score = (left, right), score
    return best, len(orientations)


def water_oxygens(atoms):
    return [(i, atom["coord"]) for i, atom in atoms.items()
            if atom["resn"] in _WATER and atom["elem"] == "O"
            and atom["formal_charge"] == 0 and atom.get("bridge_water", True)]


def water_interactions(atoms, graph, a, b, roles, p, excluded, warnings, *,
                       waters=None, water_h=None, polar_a=None, polar_b=None):
    _check_cancel()
    if waters is None:
        waters = water_oxygens(atoms)
    if not waters:
        warnings.append("本次结构与指定水分子范围内没有可用的水氧坐标，无法评估单水桥。")
        return []

    coordinate = getattr(atoms, "coordinate", None)
    if coordinate is None:
        coordinate = lambda aid: atoms[aid]["coord"]

    if water_h is None:
        water_h = {w: tuple(h for h in graph[w] if atoms[h]["elem"] in _H
                            and _reskey(atoms[h]) == _reskey(atoms[w])) for w, _ in waters}

    if polar_a is None:
        polar_a = [i for i in sorted(a) if (i in roles and (roles[i][0] or roles[i][1]))]
    if polar_b is None:
        polar_b = [i for i in sorted(b) if (i in roles and (roles[i][0] or roles[i][1]))]
    if not polar_a or not polar_b:
        return []

    def neighbors(polar_ids, candidate_waters):
        points = [(i, coordinate(i)) for i in polar_ids]
        contacts = defaultdict(list)
        for i, w, distance in _nearby(points, candidate_waters, p["water_distance"]):
            if distance < MIN_WATER_DISTANCE or excluded(i, w):
                continue
            options = _leg_options(i, w, distance, atoms, roles, water_h.get(w, ()),
                                   p["hbond_angle"], coordinate=coordinate)
            if options:
                contacts[w].append((i, options))
        return contacts

    # Search the smaller polar target first: only waters that form at least one
    # admissible leg with the smaller side can bridge to the larger side.
    if len(polar_a) <= len(polar_b):
        side_a = neighbors(polar_a, waters)
        if not side_a:
            return []
        shared_waters = [(w, coord) for w, coord in waters if w in side_a]
        side_b = neighbors(polar_b, shared_waters)
    else:
        side_b = neighbors(polar_b, waters)
        if not side_b:
            return []
        shared_waters = [(w, coord) for w, coord in waters if w in side_b]
        side_a = neighbors(polar_a, shared_waters)

    rows = []
    for w in sorted(side_a.keys() & side_b.keys()):
        _check_cancel()
        origin = coordinate(w)
        for (i, a_options), (j, b_options) in product(side_a[w], side_b[w]):
            if excluded(i, j):
                continue
            x, y = coordinate(i), coordinate(j)
            bend = _angle(x, origin, y)
            if bend is None or not p["water_min_angle"] <= bend <= p["water_max_angle"]:
                continue
            legs, possible = _choose_legs(i, j, w, a_options, b_options, atoms)
            if legs is None:
                continue
            left, right = legs
            matched = all(leg["status"] == "matched" for leg in legs)
            note = "同一水氧连接两端；主距离为两目标重原子间距，主角度为 A–Ow–B。"
            if not matched:
                note += "至少一段缺少供体氢坐标或供受体化学角色未定。"
            if possible > 1:
                note += "存在多种可行供受方向；明细给出显式角度证据优先的一种。"
            if atoms[w]["occupancy"] == 0:
                note += "水氧所在对象占有率全零，已按自动模式使用其坐标。"
            row = _row("water_bridge", "matched" if matched else "candidate", [i], [j], atoms,
                       dist(x, y), note, [], angle=bend)
            row.update(water_id=w, water_point=list(origin), water_residue=_label(_reskey(atoms[w])),
                       geometry={"water_angle": bend, "leg_a": left, "leg_b": right,
                                 "possible_directions": possible})
            rows.append(row)
    return rows
