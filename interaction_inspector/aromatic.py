"""Centroid and plane geometry for aromatic contacts, using the supplied topology."""

from collections import defaultdict
from math import acos, degrees, dist, sqrt
from typing import NamedTuple


_PHENYL = ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")
_IMIDAZOLE = ("CG", "ND1", "CE1", "NE2", "CD2")
_TEMPLATES = {
    "PHE": (_PHENYL,), "TYR": (_PHENYL,),
    "TRP": (("CG", "CD1", "NE1", "CE2", "CD2"),
            ("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3")),
}
for _name in ("HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP"):
    _TEMPLATES[_name] = (_IMIDAZOLE,)
_RING_ELEMENTS = {"C", "N", "O", "S"}


class Ring(NamedTuple):
    ids: tuple
    center: list
    normal: tuple


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _dot3(a, b):
    # Keep built-in sum's exact ordering and version-specific float semantics;
    # avoid constructing a zip iterator and generator for fixed 3-D geometry.
    return sum((a[0]*b[0], a[1]*b[1], a[2]*b[2]))


def _plane(ids, atoms):
    """Use the area-weighted polygon normal and check every atom's plane residual."""
    from .engine import _center
    coordinate = getattr(atoms, 'coordinate', None)
    coords = ([coordinate(i) for i in ids] if coordinate is not None
              else [atoms[i]["coord"] for i in ids])
    center = _center(coords)
    cx, cy, cz = center
    points = [(point[0]-cx, point[1]-cy, point[2]-cz) for point in coords]
    nx = ny = nz = 0.0
    for start, end in zip(points, points[1:] + points[:1]):
        if not 1.0 <= dist(start, end) <= 1.95:
            return None
        x, y, z = start
        u, v, w = end
        nx += y*w - z*v
        ny += z*u - x*w
        nz += x*v - y*u
    normal = (nx, ny, nz)
    magnitude = sqrt(_dot3(normal, normal))
    if magnitude < 1.0:
        return None
    unit = tuple(x / magnitude for x in normal)
    if max(abs(_dot3(unit, xyz)) for xyz in points) > 0.20:
        return None
    return Ring(tuple(ids), center, unit)


def _cycles(members, graph):
    """Enumerate each chordless five- or six-membered ring once in cyclic order."""
    from .engine import _check_cancel
    adjacency = {i: set(graph[i]).intersection(members) for i in members}
    for start in sorted(members):
        _check_cancel()
        stack = [(start,)]
        while stack:
            _check_cancel()
            path = stack.pop()
            end = path[-1]
            if len(path) > 2 and start in adjacency[end]:
                if len(path) in (5, 6) and path[1] < end:
                    yield path
                continue
            if len(path) >= 6:
                continue
            for j in sorted(adjacency[end]):
                if j > start and j not in path and not adjacency[j].intersection(path[1:-1]):
                    stack.append(path + (j,))


def _aromatic_bonds(ring, graph, atoms, ring_edges):
    """Recognize explicit aromatic bonds or a conjugated, six-π-electron ring."""
    bonds = [graph[i][j] for i, j in zip(ring, ring[1:] + ring[:1])]
    if all(order in (4, 1.5) for order in bonds):
        return True
    if any(order not in (1, 2) for order in bonds):
        return False
    electrons = 0
    for i in ring:
        # Include a double bond at a fused ring junction but exclude a terminal
        # exocyclic carbonyl from the ring's conjugated electron count.
        doubles = [j for j, order in graph[i].items() if order == 2]
        if len(doubles) == 1 and frozenset((i, doubles[0])) in ring_edges:
            electrons += 1
        elif not doubles and atoms[i]["elem"] in {"N", "O", "S"} and atoms[i]["formal_charge"] <= 0:
            if sum(atoms[j]["elem"] not in {"H", "D", "T"} for j in graph[i]) > 3:
                return False
            electrons += 2
        else:
            return False
    return electrons == 6


def _ring_specs(atoms, graph, selected, residues=None):
    """Discover chemical ring membership without retaining any frame geometry."""
    from .engine import _AA, _check_cancel, _reskey
    wanted = {_reskey(atoms[i]) for i in selected}
    if residues is not None:
        members = {}
        for key in wanted:
            ring_atoms = [i for i in residues.get(key, ()) if atoms[i]["elem"] in _RING_ELEMENTS]
            if ring_atoms:
                members[key] = ring_atoms
    else:
        members = defaultdict(list)
        for n, (i, atom) in enumerate(atoms.items()):
            if n & 255 == 0:
                _check_cancel()
            key = _reskey(atom)
            if key in wanted and atom["elem"] in _RING_ELEMENTS:
                members[key].append(i)
    specifications = []
    for key, ids in sorted(members.items()):
        _check_cancel()
        resn = key[-1]
        messages = set()
        cycles, single_bonded = [], []
        if resn in _TEMPLATES:
            by_name = {atoms[i]["name"]: i for i in ids}
            for names in _TEMPLATES[resn]:
                if all(name in by_name for name in names):
                    cycles.append(tuple(by_name[name] for name in names))
                elif any(by_name.get(name) in selected for name in names):
                    messages.add("芳香侧链缺少环原子，未分析该环。")
        elif resn not in _AA:
            possible = list(_cycles(set(ids), graph))
            ring_edges = {frozenset((i, j)) for cycle in possible
                          for i, j in zip(cycle, cycle[1:] + cycle[:1])}
            for cycle in possible:
                if _aromatic_bonds(cycle, graph, atoms, ring_edges):
                    cycles.append(cycle)
                elif (selected.intersection(cycle)
                      and all(graph[i][j] == 1 for i, j in zip(cycle, cycle[1:] + cycle[:1]))):
                    single_bonded.append(cycle)
        complete = []
        for cycle in cycles:
            _check_cancel()
            if not selected.intersection(cycle):
                continue
            if not selected.issuperset(cycle):
                messages.add("选区只包含芳香环的一部分，已跳过该环。")
                continue
            complete.append(cycle)
        if complete or single_bonded or messages:
            specifications.append((key, tuple(complete), tuple(single_bonded), tuple(messages)))
    return tuple(specifications)


def _rings(atoms, graph, selected, warnings, specs=None):
    from .engine import _check_cancel, _label
    identified = []
    if specs is None:
        specs = _ring_specs(atoms, graph, selected)
    for key, cycles, single_bonded, fixed_messages in specs:
        _check_cancel()
        messages = set(fixed_messages)
        # Even a topology-only single-bond warning depends on this frame's
        # planarity, so neither this decision nor the normal is cached.
        for cycle in single_bonded:
            _check_cancel()
            if _plane(cycle, atoms):
                messages.add("平面五/六元环只有单键记录，未判为芳香环。如需核对，可载入带键级的配体。")
        for cycle in cycles:
            _check_cancel()
            ring = _plane(cycle, atoms)
            if ring:
                identified.append(ring)
            else:
                messages.add("芳香环键长或平面几何异常，未分析该环。")
        if messages:
            warnings.extend(_label(key) + "：" + msg for msg in sorted(messages))
    return identified


def _projection(delta, normal, length):
    height = abs(_dot3(delta, normal))
    return height, sqrt(max(0.0, length*length - height*height))


def _stacking(rings_a, rings_b, atoms, p, excluded):
    from .engine import _nearby, _row
    rows = []
    points_a = [(k, r.center) for k, r in enumerate(rings_a)]
    points_b = [(k, r.center) for k, r in enumerate(rings_b)]
    for i, j, distance in _nearby(points_a, points_b, p["ring_distance"]):
        first, second = rings_a[i], rings_b[j]
        if distance < 2.5 or any(excluded(u, v) for u in first.ids for v in second.ids):
            continue
        angle = degrees(acos(min(1.0, abs(_dot3(first.normal, second.normal)))))
        if angle <= p["ring_angle"]:
            subtype = "parallel"
        elif 90 - angle <= p["ring_angle"]:
            subtype = "t_shaped"
        else:
            continue
        delta = tuple(x - y for x, y in zip(first.center, second.center))
        height_a, offset_a = _projection(delta, first.normal, distance)
        height_b, offset_b = _projection(delta, second.normal, distance)
        offset = min(offset_a, offset_b)
        if max(height_a, height_b) < 2.0 or offset > p["ring_offset"]:
            continue
        label = "平行" if subtype == "parallel" else "T 形"
        note = "{}堆积，环面夹角 {:.1f}°，双向投影的较小横向偏移 {:.2f} Å。".format(label, angle, offset)
        row = _row("pi_stacking", "matched", list(first.ids), list(second.ids), atoms,
                   distance, note, [], angle)
        row.update(subtype=subtype, geometry={"ring_angle_deg": angle, "offset_A": offset,
                                             "offset_on_A_A": offset_a, "offset_on_B_A": offset_b})
        rows.append(row)
    return rows


def _cation_pi(rings, groups, side, atoms, p, excluded):
    from .engine import _nearby, _row
    rows = []
    positive = [g for g in groups if g[1] > 0]
    ring_points = [(k, r.center) for k, r in enumerate(rings)]
    charge_points = [(k, g[2]) for k, g in enumerate(positive)]
    for i, j, distance in _nearby(ring_points, charge_points, p["cation_pi_distance"]):
        ring = rings[i]
        charge_ids, _, center, source = positive[j]
        if distance < 2.5 or any(excluded(u, v) for u in ring.ids for v in charge_ids):
            continue
        delta = tuple(x - y for x, y in zip(center, ring.center))
        height, offset = _projection(delta, ring.normal, distance)
        if offset > p["cation_pi_offset"] or height < 2.0:
            continue
        a_ids, b_ids = (charge_ids, ring.ids) if side == "A" else (ring.ids, charge_ids)
        note = "{} 侧为阳离子（{}），距环面 {:.2f} Å，横向偏移 {:.2f} Å。".format(side, source, height, offset)
        row = _row("cation_pi", "matched", list(a_ids), list(b_ids), atoms, distance, note, [])
        row.update(subtype="cation_pi", cation_side=side,
                   geometry={"height_A": height, "offset_A": offset})
        rows.append(row)
    return rows


def _pi_members(specs, groups, atoms):
    """Coordinate-independent eligibility of complete rings as neutral pi faces."""
    positive_atoms = {i for ids, sign, _, _ in groups if sign > 0 for i in ids}
    return frozenset(cycle for _, cycles, _, _ in specs for cycle in cycles
                     if not positive_atoms.intersection(cycle)
                     and sum(atoms[i]['formal_charge'] for i in cycle) <= 0)


def aromatic_interactions(atoms, graph, a, b, ga, gb, p, excluded, warnings, *, ring_specs=None,
                          pi_members=None):
    """Analyze rings and complete positive charge groups belonging to opposite selections."""
    from .engine import _check_cancel
    _check_cancel()
    specs_a, specs_b = ring_specs if ring_specs is not None else (None, None)
    rings_a = _rings(atoms, graph, a, warnings, specs_a)
    rings_b = _rings(atoms, graph, b, warnings, specs_b)
    rows = _stacking(rings_a, rings_b, atoms, p, excluded)
    # A positively charged aromatic ring cannot supply the neutral π face
    # in this classification (e.g. protonated imidazolium vs lysine).
    def pi_faces(rings, groups):
        positive_atoms = {i for ids, sign, _, _ in groups if sign > 0 for i in ids}
        return [ring for ring in rings if not positive_atoms.intersection(ring.ids)
                and sum(atoms[i]["formal_charge"] for i in ring.ids) <= 0]
    if any(group[1] > 0 for group in gb):
        faces_a = ([ring for ring in rings_a if ring.ids in pi_members[0]]
                   if pi_members is not None else pi_faces(rings_a, ga))
        rows.extend(_cation_pi(faces_a, gb, "B", atoms, p, excluded))
    if any(group[1] > 0 for group in ga):
        faces_b = ([ring for ring in rings_b if ring.ids in pi_members[1]]
                   if pi_members is not None else pi_faces(rings_b, gb))
        rows.extend(_cation_pi(faces_b, ga, "A", atoms, p, excluded))
    return rows
