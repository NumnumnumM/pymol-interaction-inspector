"""Source-linked small-molecule and receptor chemical contact drawings.

Only the detached analysis snapshot is read. Full heavy-atom fragments retain
their source bonds, orders and charges. Drawing coordinates never alter source
coordinates and no missing chemistry is perceived or supplied here.
"""

from collections import Counter, defaultdict
from copy import deepcopy
from functools import lru_cache
import bisect
import math

from .diagram_routes import optimize_contact_routes, pair_metrics, obstacle_counts
from .diagram_placement import (port_objective, swapped_orders, search_assignments,
                                choose_routed_assignment, refine_contact_labels)
from .ligand_layout import residue_key
from .peptide_model import _atoms, _heavy, _group_residues, _order_map, _fragment
from .peptide_layout import (_NoSpace, _box, _mean, _overlap, _inside, _number,
                             _new_fragment, _resolve_nodes, _place_titles,
                             _endpoints, _segment_box, _route, _rank_label_routes,
                             _detail)


def build_small_molecule_model(structure, rows, candidate, visible_indices=None):
    """Return full source fragments and exact independently numbered contacts.

    Side A/B is inferred for each source row. Numbers are assigned before the
    visible filter and are stable while filtering the same ligand. A missing
    endpoint is an explicit error rather than a dropped or substituted contact.
    The central ligand is retained even when no contacts are currently visible.
    """
    if not isinstance(structure, dict) or not candidate.get("key"):
        raise ValueError("小分子化学结构快照或配体身份无效。")
    # The temporary index only normalizes IDs. _fragment detaches all retained
    # atoms and external connections, so unretained context needs no deep copy.
    source = [dict(a) for a in _atoms(structure) if _heavy(a)]
    for atom in source:
        atom["id"] = str(atom["id"])
    by_id = {a["id"]: a for a in source}
    if len(by_id) != len(source):
        raise ValueError("小分子化学结构快照包含重复原子 ID。")
    grouped = _group_residues(source)
    ligand_key = candidate["key"]
    if ligand_key not in grouped:
        raise ValueError("所选配体的完整化学快照已缺失，请重新分析。")
    selected = []
    for index, original in enumerate(rows):
        a, b = original.get("a_residue"), original.get("b_residue")
        if (a == ligand_key) == (b == ligand_key):
            continue
        side, other = ("a", "b") if a == ligand_key else ("b", "a")
        receptor_key = original.get(other+"_residue")
        if receptor_key not in grouped:
            raise ValueError("接触 {} 缺少受体残基化学快照，请重新分析。".format(index+1))
        row = deepcopy(original)
        row.update(index=index, id=index, aFragment=a, bFragment=b,
                   ligandFragment=ligand_key, receptorFragment=receptor_key,
                   ligand_ids=[str(i) for i in row.get(side+"_ids", [])],
                   receptor_ids=[str(i) for i in row.get(other+"_ids", [])],
                   ligand_side=side.upper())
        allowed = {}
        for prefix, key in (("ligand", ligand_key), ("receptor", receptor_key)):
            allowed[prefix] = {a["id"] for a in grouped[key]}
            if not row[prefix+"_ids"] or not set(row[prefix+"_ids"]) <= allowed[prefix]:
                raise ValueError("接触 {} 的原子与来源残基不一致，请重新分析。".format(index+1))
        row["ligand_atom_pairs"] = [[str(pair[0] if side == "a" else pair[1]),
                                     str(pair[1] if side == "a" else pair[0]),
                                     *deepcopy(list(pair[2:]))]
                                    for pair in row.get("atom_pairs", []) if len(pair) >= 2]
        if any(pair[0] not in allowed["ligand"] or pair[1] not in allowed["receptor"]
               for pair in row["ligand_atom_pairs"]):
            raise ValueError("接触 {} 的原子对与来源残基不一致，请重新分析。".format(index+1))
        selected.append(row)
    for number, row in enumerate(selected, 1):
        row["number"] = number
    visible = None if visible_indices is None else set(visible_indices)
    shown = [row for row in selected if visible is None or row["index"] in visible]
    required = {ligand_key} | {row["receptorFragment"] for row in shown}
    bonds = [(str(b[0]), str(b[1]), b[2]) for b in structure.get("bonds", [])
             if len(b) >= 3 and str(b[0]) in by_id and str(b[1]) in by_id and str(b[0]) != str(b[1])]
    sequence = _order_map(grouped)
    fragments = {key: _fragment(key, grouped[key], bonds, by_id, sequence) for key in sorted(required)}
    warnings = []
    for key, fragment in fragments.items():
        warnings.extend(dict(warning, residueKey=key) for warning in fragment["warnings"]
                        if warning.get("message"))
        isolated = set(fragment["isolated"])
        if len(fragment["atoms"]) <= 1 or not isolated:
            continue
        for row in shown:
            ids = row["ligand_ids"] if key == ligand_key else row["receptor_ids"] if key == row["receptorFragment"] else []
            endpoints = sorted(isolated & set(ids))
            if not endpoints:
                continue
            names = "/".join(str(by_id[i].get("name", i)) for i in endpoints)
            message = "{} {} 的 {} 没有残基内源连接；接触已保留，未补造化学键。".format(
                fragment["resn"], fragment["resi"], names)
            row["source_warning"] = True
            row.setdefault("source_warnings", []).append(message)
            warnings.append(dict(code="isolated_contact_endpoint", residueKey=key,
                                 atomIds=endpoints, contactIndices=[row["index"]], message=message))
    return dict(candidate=deepcopy(candidate), ligand_key=ligand_key, fragments=fragments,
                rows=shown, warnings=warnings, outline=[], sites=[],
                all_contact_indices=[r["index"] for r in selected],
                summary=dict(interactions=len(shown), totalInteractions=len(selected),
                             residuePairs=len({(r["a_residue"], r["b_residue"]) for r in shown}),
                             receptorResidues=len(required)-1,
                             types=dict(Counter(r["type"] for r in shown))))


def _union(boxes):
    return _box([(b[0], b[1]) for b in boxes]+[(b[0]+b[2], b[1]+b[3]) for b in boxes])


@lru_cache(maxsize=32)
def _cached_ring_offsets(count, rx, ry):
    angles, lengths, last = [0.], [0.], (0., -ry)
    for i in range(1, 721):
        angle = i*math.tau/720
        point = (rx*math.sin(angle), -ry*math.cos(angle))
        angles.append(angle)
        lengths.append(lengths[-1]+math.dist(last, point))
        last = point
    offsets = []
    for i in range(count):
        # Offset by half a slot: one/two receptor structures sit at the sides,
        # rather than covering the central ligand caption above its structure.
        fraction = (i+.5)/count if count > 1 else .25
        target = fraction*lengths[-1]
        hi = min(720, max(1, bisect.bisect_left(lengths, target)))
        lo = hi-1
        angle = angles[lo]+(angles[hi]-angles[lo])*(target-lengths[lo])/(lengths[hi]-lengths[lo] or 1.)
        offsets.append((rx*math.sin(angle), -ry*math.cos(angle)))
    return tuple(offsets)


def _ring_slots(count, center, rx, ry):
    """Even arc spacing keeps the ellipse's top and bottom from crowding."""
    if not count:
        return []
    cx, cy = center
    if type(rx) is float and type(ry) is float and rx > 0. and ry > 0. and math.isfinite(rx) and math.isfinite(ry):
        return [(cx + ox, cy + oy) for ox, oy in _cached_ring_offsets(count, rx, ry)]
    angles, lengths, last = [0.], [0.], (0., -ry)
    for i in range(1, 721):
        angle = i*math.tau/720
        point = (rx*math.sin(angle), -ry*math.cos(angle))
        angles.append(angle)
        lengths.append(lengths[-1]+math.dist(last, point))
        last = point
    result = []
    for i in range(count):
        fraction = (i+.5)/count if count > 1 else .25
        target = fraction*lengths[-1]
        hi = min(720, max(1, bisect.bisect_left(lengths, target)))
        lo = hi-1
        angle = angles[lo]+(angles[hi]-angles[lo])*(target-lengths[lo])/(lengths[hi]-lengths[lo] or 1.)
        result.append((cx+rx*math.sin(angle), cy-ry*math.cos(angle)))
    return result


def _central_fragment(model, width, height):
    key = model["ligand_key"]
    fragment = deepcopy(model["fragments"][key])
    bounds = _box(list(fragment["positions"].values()))
    # A rigid quarter turn uses the available height for extended molecules.
    if bounds[2] > bounds[3]*1.35:
        fragment["positions"] = {k: (-p[1], p[0]) for k, p in fragment["positions"].items()}
    center = (width/2, height/2)
    rect = (center[0]-min(174., width*.18), center[1]-min(245., height*.29),
            min(348., width*.36), min(490., height*.58))
    node = _new_fragment(key, fragment, center, rect, (1, 0), [], "ligand:"+key, "ligand", max_scale=32.)
    # Keep the name next to the actual chemistry, not the unused layout cell.
    text = node["title"]
    point = (center[0], node["bounds"][1]-13)
    text.update(point=point, bounds=(point[0]-text["bounds"][2]/2, point[1]-15, text["bounds"][2], 20))
    return node


def _receptor_slot_cache(keys, slots, grouped, ligand, fragments, center):
    cache = {}
    for key in keys:
        ids = list(dict.fromkeys(i for row in grouped[key] for i in row["receptor_ids"]))
        for slot, point in enumerate(slots):
            cache[key, slot] = _new_fragment(key, fragments[key], point,
                (point[0]-94, point[1]-75, 188., 150.),
                (center[0]-point[0], center[1]-point[1]), ids,
                "receptor:"+key, "receptor", max_scale=24.)
    return cache


def _receptor_slots(keys, slots, grouped, ligand, fragments, center, order_override=None, cache=None):
    """Match perimeter structures to their actual chemical attachment ports.

    Angular order is a good starting point, but averaging several different
    atoms can hide a crossing. Evaluate the real ports for cyclic matches and
    adjacent exchanges. Only complete residue drawings move between fixed
    slots; molecular geometry and all source contacts remain intact.
    """
    if not keys:
        return {}
    cache = cache or _receptor_slot_cache(keys, slots, grouped, ligand, fragments, center)
    if order_override is not None:
        return {key: cache[key, slot] for slot, key in enumerate(order_override)}
    def score(order):
        paths = [_endpoints(row, ligand, cache[key, slot])
                 for slot, key in enumerate(order) for row in grouped[key]]
        return port_objective(paths)
    orders = [keys[shift:]+keys[:shift] for shift in range(len(keys))]
    order = min(orders, key=score)
    best = score(order)
    for _pass in range(2):
        changed = False
        for i in range(len(order)-1):
            trial = list(order)
            trial[i], trial[i+1] = trial[i+1], trial[i]
            value = score(trial)
            if value < best:
                order, best, changed = trial, value, True
        if not changed:
            break
    return {key: cache[key, slot] for slot, key in enumerate(order)}


def _small_assignments(model, width, height):
    ligand = _central_fragment(model, width, height)
    grouped = defaultdict(list)
    for row in model["rows"]:
        grouped[row["receptorFragment"]].append(row)
    keys = sorted(grouped)
    center = (width/2, height/2)
    anchors = {key: _mean([i for row in grouped[key] for i in row["ligand_ids"]], ligand["positions"])
               for key in keys}
    keys.sort(key=lambda key: (math.atan2(anchors[key][0]-center[0], center[1]-anchors[key][1]) % math.tau, key))
    slots = _ring_slots(len(keys), center, width/2-110., height/2-100.)
    cache = _receptor_slot_cache(keys, slots, grouped, ligand, model["fragments"], center)
    initial = tuple(_receptor_slots(keys, slots, grouped, ligand, model["fragments"], center, cache=cache))
    def score(order):
        paths = [_endpoints(row, ligand, cache[key, slot])
                 for slot, key in enumerate(order) for row in grouped[key]]
        return port_objective(paths)
    return search_assignments(initial, swapped_orders, score, limit=80, rounds=2, keep=5)


def _overview(model, width, height, placement=None):
    rows = model["rows"]
    fragments = model["fragments"]
    ligand = _central_fragment(model, width, height)
    core = _union([ligand["bounds"], ligand["title"]["bounds"]])
    by_receptor = defaultdict(list)
    for row in rows:
        by_receptor[row["receptorFragment"]].append(row)
    receptor_keys = sorted(by_receptor)
    center = (width/2, height/2)
    slots = _ring_slots(len(receptor_keys), center, width/2-110., height/2-100.)
    # Sort by the actual attachment direction, then find the best cyclic match.
    anchors = {key: _mean([i for r in by_receptor[key] for i in r["ligand_ids"]], ligand["positions"])
               for key in receptor_keys}
    receptor_keys.sort(key=lambda k: (math.atan2(anchors[k][0]-center[0], center[1]-anchors[k][1]) % math.tau, k))
    receptors = _receptor_slots(receptor_keys, slots, by_receptor, ligand, fragments, center, placement)
    outer = list(receptors.values())
    _resolve_nodes(outer, core, width, height)
    _place_titles(outer, core, width, height, soft_paths=[
        _endpoints(row, ligand, receptors[row["receptorFragment"]]) for row in rows])
    nodes = [ligand]+outer
    reserves = [b for n in nodes for b in (n["bounds"], n["title"]["bounds"])]
    radius = max(16., 6+len(str(max((r["number"] for r in rows), default=1)))*4.5)
    label_box = lambda p: (p[0]-radius, p[1]-radius, radius*2, radius*2)
    def clear(box):
        return _inside(box, width, height, 4) and not any(_overlap(box, b, 5) for b in reserves)
    work = []
    for row in rows:
        receptor = receptors[row["receptorFragment"]]
        start, end = _endpoints(row, ligand, receptor)
        dx, dy = end[0]-start[0], end[1]-start[1]
        length = math.hypot(dx, dy) or 1.
        nx, ny = -dy/length, dx/length
        avoid = [n["title"]["bounds"] for n in nodes] + [n["bounds"] for n in outer if n is not receptor]
        candidates = []
        for fraction in (.5, .65, .8, .35, .2):
            for offset in (0, 20, -20, 40, -40, 65, -65, 90, -90, 120, -120, 160, -160):
                p = (start[0]+dx*fraction+nx*offset, start[1]+dy*fraction+ny*offset)
                box = label_box(p)
                if clear(box):
                    blocked = sum(_segment_box(start, p, b) or _segment_box(p, end, b) for b in avoid)
                    candidates.append((blocked*10000+abs(offset)+abs(fraction-.5)*60, p, box))
        work.append((len(candidates), row, start, end, avoid, candidates))
    contacts, placed = [], []
    for _count, row, start, end, avoid, candidates in sorted(work, key=lambda e: (e[0], e[1]["index"])):
        options = [c for c in candidates if not any(_overlap(c[2], b, 5) for b in placed)]
        midpoint = ((start[0]+end[0])/2, (start[1]+end[1])/2)
        if not options:
            step = int(radius*2+10)
            for y in range(30, int(height)-30, step):
                for x in range(30, int(width)-30, step):
                    p, box = (float(x), float(y)), label_box((x, y))
                    if clear(box) and not any(_overlap(box, b, 5) for b in placed):
                        blocked = sum(_segment_box(start, p, b) or _segment_box(p, end, b) for b in avoid)
                        options.append((blocked*10000+math.dist(p, midpoint)+150, p, box))
        if not options:
            raise _NoSpace("全部接触编号需要更大的画布。")
        # Preserve short local labels while choosing the least crossed of
        # similarly close anchors. Scarce label space is still allocated first.
        best_local = min(c[0] for c in options)
        local = [c for c in options if c[0] <= best_local+100.]
        def label_score(candidate):
            path = [start, candidate[1], end]
            crossings = sum(pair_metrics(path, c["points"])[0] for c in contacts)
            return (int(candidate[0]//10000), crossings, candidate[0])
        _score, point, box = min(local, key=label_score)
        placed.append(box)
        contacts.append(dict(index=row["index"], number=_number(row), row=row,
                             points=[start, point, end], label=point, label_bounds=box,
                             radius=radius-2, water_bridge=row.get("type") == "water_bridge"))
    route_obstacles = 0
    route_avoid = []
    for contact in contacts:
        row = contact["row"]
        own = receptors[row["receptorFragment"]]
        avoid = [n["title"]["bounds"] for n in nodes]+[n["bounds"] for n in outer if n is not own]
        avoid += [c["label_bounds"] for c in contacts if c is not contact]
        start, point, end = contact["points"]
        route = _route(start, point, avoid, width, height)+_route(point, end, avoid, width, height)[1:]
        route_obstacles += sum(_segment_box(a, b, obstacle) for a, b in zip(route, route[1:]) for obstacle in avoid)
        contact["points"] = route
        route_avoid.append(avoid)
    routing = optimize_contact_routes(contacts, route_avoid, width, height, _route, _segment_box)
    routing.update(refine_contact_labels(contacts, route_avoid, [b for n in nodes for b in (n["bounds"], n["title"]["bounds"])],
                                           width, height, _segment_box, route=_route))
    placed = [c["label_bounds"] for c in contacts]
    route_obstacles = routing["route_obstacles"]
    entries = []
    columns = max(1, min(4, int((width-48)//220)))
    index_rows = max(1, math.ceil(len(rows)/columns))
    col_width = (width-48)/columns
    index_top = height+48
    for i, row in enumerate(sorted(rows, key=lambda r: r["number"])):
        slot, col = divmod(i, columns)
        entries.append(dict(index=row["index"], number=_number(row), row=row,
                            position=(24+col*col_width, index_top+slot*24),
                            width=col_width-10, height=23))
    notes = [dict(text="配体结构与受体残基 · 接触索引 / Å", point=(width/2, height+30), anchor="middle")]
    if not rows:
        notes = [dict(text="当前筛选中没有该配体的接触；完整配体结构仍保留。", point=(width/2, height+30), anchor="middle")]
    return dict(width=width, height=height+index_rows*24+70, view="overview", detail_index=None,
                fragments=nodes, trace=[], trace_labels=[], contacts=sorted(contacts, key=lambda c: int(c["number"])),
                index_entries=entries, notes=notes,
                diagnostics=dict(contact_count=len(contacts), structure_count=len(nodes),
                                 **obstacle_counts(nodes, placed), route_obstacles=route_obstacles,
                                 protected_bounds=[], label_bounds=placed, **{
                                     k: v for k, v in routing.items() if k != "route_obstacles"}))


def layout_small_molecule(model, width=1000, detail_index=None):
    """Lay out every visible contact, or exactly one source-indexed detail.

    The intrinsic canvas grows rather than hiding receptor structures or rows.
    It is independent of display zoom, theme, PNG and SVG export.
    """
    width = float(width)
    if not math.isfinite(width) or width > 16000:
        raise ValueError("二维图宽度无效。")
    width = max(740., width)
    rows = model.get("rows", [])
    if detail_index is not None:
        row = next((r for r in rows if r["index"] == detail_index), None)
        if row is None:
            raise ValueError("所选接触不在当前小分子结果中。")
        return _detail(model, width, row)
    count = len({r["receptorFragment"] for r in rows})
    height = max(680., 430.+count*37., 470.+len(rows)*14.)
    if not rows:
        height = 520.
    for attempt in range(7):
        if height+attempt*150 > 24000:
            raise ValueError("完整接触图超过画布上限；请缩小目标范围，未省略任何接触。")
        try:
            actual_height = height+attempt*150
            assignments = _small_assignments(model, width, actual_height)
            return choose_routed_assignment(assignments[0], assignments,
                lambda state: _overview(model, width, actual_height, state),
                max_extra=1 if len(rows) > 26 else 3)
        except _NoSpace:
            if attempt == 6:
                raise ValueError("无法在完整画布中清晰放置全部结构，请缩小目标范围。")
