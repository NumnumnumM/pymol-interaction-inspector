"""Dependency-free layout for source-linked peptide chemical contact drawings.

The source C-alpha projection is only rotated and uniformly scaled. Residue
drawings are separate chemical diagrams, using supplied bonds and atom IDs.
Nothing here performs chemical perception, drops contacts, or edits coordinates.
All coordinates in a returned plan are drawing pixels; text points are baselines.
"""

from collections import defaultdict
from functools import lru_cache
import bisect
import heapq
import math
import re

from .diagram_routes import optimize_contact_routes, pair_metrics, obstacle_counts, _layout_checkpoint
from .diagram_regions import REGION_PREFIXES
from .diagram_titles import place_outward_titles, OutwardTitleSpaceError
from .diagram_placement import (port_objective, swapped_orders, search_assignments,
                                choose_routed_assignment, refine_contact_labels,
                                _linear_free_fractions)


class _NoSpace(ValueError):
    pass


def _overlap(a, b, pad=0.):
    return (a[0] < b[0]+b[2]+pad and a[0]+a[2] > b[0]-pad
            and a[1] < b[1]+b[3]+pad and a[1]+a[3] > b[1]-pad)


def _inside(rect, width, height, pad=4):
    return (rect[0] >= pad and rect[1] >= pad
            and rect[0]+rect[2] <= width-pad and rect[1]+rect[3] <= height-pad)


def _box(points, pad=0.):
    if not points:
        return (0., 0., 0., 0.)
    xs, ys = zip(*points)
    return (min(xs)-pad, min(ys)-pad, max(xs)-min(xs)+2*pad, max(ys)-min(ys)+2*pad)


def _mean(ids, positions):
    points = [positions[str(i)] for i in ids if str(i) in positions]
    if not points:
        raise ValueError("接触端点不在对应残基的源结构中。")
    return tuple(sum(p[i] for p in points)/len(points) for i in (0, 1))


def _number(row):
    return str(row.get("number", int(row["index"])+1)).zfill(2)


def _sort_fragment(fragment):
    text = str(fragment.get("resi", ""))
    match = re.match(r"^(-?\d+)(.*)$", text)
    return (fragment.get("chain", ""), int(match.group(1)) if match else 0,
            match.group(2) if match else text, fragment.get("residueKey", ""))


def _caption(fragment):
    caption = "{} {} · {}链".format(fragment.get("resn", "?"), fragment.get("resi", "?"),
                                  fragment.get("chain") or "—")
    side = fragment.get("analysis_side")
    if side in REGION_PREFIXES:
        prefix = (fragment.get("analysis_prefix") or REGION_PREFIXES[side]).replace(" ", "")
        return "{} {}{} · {}链".format(prefix, fragment.get("resn", "?"),
                                       fragment.get("resi", "?"), fragment.get("chain") or "—")
    if fragment.get("analysis_conflict"):
        return "A/B 混合 · " + caption
    return caption


def _title_width(text):
    return max(100., sum(13. if ord(c) > 255 else 7.4 for c in text)+12.)


def _geometry(fragment, rect, direction, ids, max_scale=22.):
    raw = {str(k): tuple(map(float, p)) for k, p in fragment.get("positions", {}).items()}
    if not raw:
        raise ValueError("残基 {} 没有可用的二维化学坐标。".format(fragment.get("residueKey", "")))
    center = _mean(raw, raw)
    target = _mean(ids, raw) if ids else center
    angle = math.atan2(-direction[1], direction[0])-math.atan2(target[1]-center[1], target[0]-center[0])
    co, si = math.cos(angle), math.sin(angle)
    raw = {key: (co*(p[0]-center[0])-si*(p[1]-center[1]),
                 si*(p[0]-center[0])+co*(p[1]-center[1])) for key, p in raw.items()}
    bonds = fragment.get("bonds", [])
    external = [dict(p) for p in fragment.get("ports", [])]
    external += [dict(p, disulfide=True) for p in fragment.get("otherExternalConnections", [])
                 if p.get("classification") == "disulfide_source_connection"]
    ports = []
    for port in external:
        inside = str(port["inside"])
        if inside not in raw:
            continue
        x, y = raw[inside]
        neighbors = [raw[str(b if str(a) == inside else a)] for a, b, _ in bonds
                     if inside in (str(a), str(b)) and str(a) in raw and str(b) in raw]
        vx = sum((x-p[0])/(math.dist((x, y), p) or 1.) for p in neighbors)
        vy = sum((y-p[1])/(math.dist((x, y), p) or 1.) for p in neighbors)
        length = math.hypot(vx, vy)
        if length < 1e-8:
            vx, vy, length = 0., -1., 1.
        ports.append(dict(port, end=(x+1.1*vx/length, y+1.1*vy/length)))
    bounds = _box(list(raw.values())+[p["end"] for p in ports])
    scale = min(max_scale, max(8., rect[2]-26)/max(1., bounds[2]),
                max(8., rect[3]-32)/max(1., bounds[3]))
    mx, my = bounds[0]+bounds[2]/2, bounds[1]+bounds[3]/2
    project = lambda p: (rect[0]+rect[2]/2+(p[0]-mx)*scale,
                         rect[1]+rect[3]/2-(p[1]-my)*scale)
    return ({key: project(p) for key, p in raw.items()},
            [dict(p, end=project(p["end"])) for p in ports])


def _new_fragment(key, fragment, center, rect, direction, ids, occurrence, role, max_scale=22.):
    positions, ports = _geometry(fragment, rect, direction, ids, max_scale)
    chemical = _box(list(positions.values())+[p["end"] for p in ports], 13.)
    # Charges extend to the right of atom symbols; S-S external labels below.
    chemical = (chemical[0], chemical[1], chemical[2]+8, chemical[3])
    for port in ports:
        if port.get("disulfide"):
            p = port["end"]
            extra = (p[0]-30, p[1]+5, 60, 22)
            left, top = min(chemical[0], extra[0]), min(chemical[1], extra[1])
            chemical = (left, top, max(chemical[0]+chemical[2], extra[0]+extra[2])-left,
                        max(chemical[1]+chemical[3], extra[1]+extra[3])-top)
    text = _caption(fragment)
    title_width = _title_width(text)
    point = (center[0], rect[1]-10)
    node = dict(key=key, occurrence=occurrence, fragment=fragment, positions=positions,
                ports=ports, title=dict(text=text, point=point,
                    bounds=(point[0]-title_width/2, point[1]-15, title_width, 20)),
                bounds=chemical, center=tuple(center), role=role,
                highlight_ids=list(ids))
    side = fragment.get("analysis_side")
    if side in REGION_PREFIXES or fragment.get("analysis_conflict"):
        node["analysis_side"] = side
        node["analysis_conflict"] = bool(fragment.get("analysis_conflict"))
        node["title"].update(analysis_side=side,
                             color="side_"+side.lower() if side in REGION_PREFIXES else "muted")
    return node


def _move(node, dx, dy):
    node["positions"] = {k: (p[0]+dx, p[1]+dy) for k, p in node["positions"].items()}
    node["ports"] = [dict(p, end=(p["end"][0]+dx, p["end"][1]+dy)) for p in node["ports"]]
    node["center"] = (node["center"][0]+dx, node["center"][1]+dy)
    b = node["bounds"]
    node["bounds"] = (b[0]+dx, b[1]+dy, b[2], b[3])
    title = node["title"]
    p, b = title["point"], title["bounds"]
    title["point"], title["bounds"] = (p[0]+dx, p[1]+dy), (b[0]+dx, b[1]+dy, b[2], b[3])


def _endpoints(row, ligand, receptor):
    lp, rp = ligand["positions"], receptor["positions"]
    if row.get("type") in {"salt_bridge", "pi_stacking", "cation_pi", "water_bridge"}:
        return _mean(row["ligand_ids"], lp), _mean(row["receptor_ids"], rp)
    pairs = row.get("ligand_atom_pairs") or []
    if pairs:
        return lp[str(pairs[0][0])], rp[str(pairs[0][1])]
    return _mean(row["ligand_ids"], lp), _mean(row["receptor_ids"], rp)


def _segment_box(a, b, box):
    ax, ay = a
    bx, by = b
    x0, y0, w, h = box
    x1 = x0 + w
    if (ax < x0 and bx < x0) or (ax > x1 and bx > x1):
        return False
    y1 = y0 + h
    if (ay < y0 and by < y0) or (ay > y1 and by > y1):
        return False
    dx = bx - ax
    dy = by - ay
    lo = 0.0
    hi = 1.0
    if -1e-10 < dx < 1e-10:
        if ax < x0 or ax > x1:
            return False
    elif dx > 0.0:
        t = (x0 - ax) / dx
        if t > lo:
            lo = t
        t = (x1 - ax) / dx
        if t < hi:
            hi = t
        if lo > hi:
            return False
    else:
        t = (x1 - ax) / dx
        if t > lo:
            lo = t
        t = (x0 - ax) / dx
        if t < hi:
            hi = t
        if lo > hi:
            return False
    if -1e-10 < dy < 1e-10:
        if ay < y0 or ay > y1:
            return False
    elif dy > 0.0:
        t = (y0 - ay) / dy
        if t > lo:
            lo = t
        t = (y1 - ay) / dy
        if t < hi:
            hi = t
        if lo > hi:
            return False
    else:
        t = (y1 - ay) / dy
        if t > lo:
            lo = t
        t = (y0 - ay) / dy
        if t < hi:
            hi = t
        if lo > hi:
            return False
    return True


def _route(start, end, avoid, width, height):
    if not any(_segment_box(start, end, b) for b in avoid):
        return [start, end]
    local = [b for b in avoid if b[0] < max(start[0], end[0])+140
             and b[0]+b[2] > min(start[0], end[0])-140
             and b[1] < max(start[1], end[1])+140
             and b[1]+b[3] > min(start[1], end[1])-140]
    def solve(boxes, margin):
        points = [start, end]
        edge = 2. if margin > 1. else .75
        for x, y, w, h in boxes:
            for p in ((x-margin, y-margin), (x+w+margin, y-margin), (x+w+margin, y+h+margin), (x-margin, y+h+margin)):
                if edge < p[0] < width-edge and edge < p[1] < height-edge and not any(
                        b[0] < p[0] < b[0]+b[2] and b[1] < p[1] < b[1]+b[3] for b in avoid):
                    points.append(p)
        distances, previous, done, queue = {0: 0.}, {}, set(), [(0., 0)]
        while queue:
            _layout_checkpoint()
            distance, current = heapq.heappop(queue)
            if current in done:
                continue
            if current == 1:
                path = [end]
                while current:
                    current = previous[current]
                    path.append(points[current])
                return list(reversed(path))
            done.add(current)
            for nxt, p in enumerate(points):
                if nxt in done or nxt == current:
                    continue
                candidate = distance+math.dist(points[current], p)
                if candidate < distances.get(nxt, float("inf")) and not any(
                        _segment_box(points[current], p, b) for b in avoid):
                    distances[nxt], previous[nxt] = candidate, current
                    heapq.heappush(queue, (candidate, nxt))
        return None
    for boxes, margin in ((local, 8.), (local, 1.), (avoid, 1.)):
        path = solve(boxes, margin)
        if path is not None:
            return path
    # A damaged source may have an endpoint inside a foreign structure. Keep
    # the contact explicit; diagnostics report this rather than erasing it.
    return [start, end]


def _rank_label_routes(proposals, start, end, avoid, width, height, midpoint):
    """Evaluate a bounded local/old-best shortlist using actual routed lengths."""
    short = sorted(proposals, key=lambda c: math.dist(c[1], midpoint))[:12]
    short += sorted(proposals, key=lambda c: c[0])[:4]
    seen, ranked = set(), []
    for candidate in short:
        old_score, location, _box_rect = candidate
        if location in seen:
            continue
        seen.add(location)
        route = _route(start, location, avoid, width, height)+_route(location, end, avoid, width, height)[1:]
        blocked = sum(_segment_box(a, b, obstacle) for a, b in zip(route, route[1:]) for obstacle in avoid)
        length = sum(math.dist(a, b) for a, b in zip(route, route[1:]))
        ranked.append(((blocked, length+.35*math.dist(location, midpoint), old_score), candidate, route))
    return ranked


def _project_trace(model, rect):
    source = [p for p in model.get("outline", []) if len(p.get("point", ())) == 2]
    if not source:
        return []
    # Rotate the major PCA axis horizontally, with one common scale.
    raw = [(float(p["point"][1]), -float(p["point"][0])) for p in source]
    b = _box(raw)
    scale = min(rect[2]/max(b[2], 1.), rect[3]/max(b[3], 1.))
    return [dict(item, point=(rect[0]+rect[2]/2+(p[0]-b[0]-b[2]/2)*scale,
                                  rect[1]+rect[3]/2+(p[1]-b[1]-b[3]/2)*scale))
            for item, p in zip(source, raw)]


def _trace_labels(model, trace, cx, trace_y, core_width):
    by_key = {p.get("key", p.get("residueKey")): p for p in trace}
    sites = [s for s in model.get("sites", []) if s["key"] in by_key]
    result = []
    columns = max(3, int((core_width-38)//30))
    for i, site in enumerate(sites):
        band, local = divmod(i, 2*columns)
        row, slot = local % 2, local//2
        # Use extra rows for many sites; avoid merging actual C-alpha dots or
        # reducing residue typography as interface size increases.
        span = max(1, (min(len(sites)-band*2*columns, 2*columns)+1)//2-1)
        x = cx-(core_width-38)/2+slot*(core_width-38)/span
        y = trace_y+(-53-band*22 if row == 0 else 60+band*22)
        result.append(dict(text=str(site["resi"]), point=(x, y), anchor="middle",
                           **{"from": by_key[site["key"]]["point"]}, key=site["key"]))
    if trace:
        result += [dict(text="N", point=(trace[0]["point"][0]-10, trace[0]["point"][1]+4), anchor="end"),
                   dict(text="C", point=(trace[-1]["point"][0]+10, trace[-1]["point"][1]+4), anchor="start")]
    return result


def _resolve_nodes(nodes, core, width, height):
    for _pass in range(90):
        changed = False
        for i, a in enumerate(nodes):
            for b in nodes[i+1:]:
                if not _overlap(a["bounds"], b["bounds"], 7):
                    continue
                ab, bb = a["bounds"], b["bounds"]
                xo = min(ab[0]+ab[2], bb[0]+bb[2])-max(ab[0], bb[0])+7.2
                yo = min(ab[1]+ab[3], bb[1]+bb[3])-max(ab[1], bb[1])+7.2
                axis = 0 if xo < yo else 1
                sign = -1 if a["center"][axis] < b["center"][axis] else 1
                share = .85 if a["role"] == "ligand" and b["role"] != "ligand" else .15 if b["role"] == "ligand" and a["role"] != "ligand" else .5
                delta = (xo if axis == 0 else yo)*sign
                _move(a, delta*share if axis == 0 else 0, delta*share if axis == 1 else 0)
                _move(b, -delta*(1-share) if axis == 0 else 0, -delta*(1-share) if axis == 1 else 0)
                changed = True
        for node in nodes:
            b = node["bounds"]
            if _overlap(b, core, 5):
                xo = min(b[0]+b[2], core[0]+core[2])-max(b[0], core[0])+5.2
                yo = min(b[1]+b[3], core[1]+core[3])-max(b[1], core[1])+5.2
                if xo < yo:
                    _move(node, (-1 if node["center"][0] < core[0]+core[2]/2 else 1)*xo, 0)
                else:
                    _move(node, 0, (-1 if node["center"][1] < core[1]+core[3]/2 else 1)*yo)
                changed = True
            b = node["bounds"]
            dx = max(0, 6-b[0])-max(0, b[0]+b[2]-(width-6))
            dy = max(0, 30-b[1])-max(0, b[1]+b[3]-(height-8))
            if dx or dy:
                _move(node, dx, dy)
                changed = True
        if not changed:
            break
    # Resolve constraint cycles by searching for the nearest empty position,
    # preferentially moving an inner residue rather than an outer neighbour.
    for _pass in range(5):
        moved = False
        for node in sorted(nodes, key=lambda n: n["role"] != "ligand"):
            foreign = [n["bounds"] for n in nodes if n is not node]
            if not any(_overlap(node["bounds"], b, 5) for b in foreign+[core]):
                continue
            best = None
            for radius in range(12, 361, 12):
                choices = []
                for dx in range(-radius, radius+1, 12):
                    for dy in range(-radius, radius+1, 12):
                        if max(abs(dx), abs(dy)) != radius:
                            continue
                        b = node["bounds"]
                        box = (b[0]+dx, b[1]+dy, b[2], b[3])
                        if _inside(box, width, height, 6) and not any(_overlap(box, f, 6) for f in foreign+[core]):
                            choices.append((math.hypot(dx, dy), dx, dy))
                if choices:
                    best = min(choices)
                    break
            if best:
                _move(node, best[1], best[2])
                moved = True
        if not moved:
            break
    if any(_overlap(n["bounds"], core, 1) for n in nodes) or any(
            _overlap(a["bounds"], b["bounds"], 1) for i, a in enumerate(nodes) for b in nodes[i+1:]):
        raise _NoSpace("化学结构需要更大的画布。")


def _place_titles(nodes, core, width, height, soft_paths=None, inward_roles=()):
    try:
        place_outward_titles(nodes, core, width, height, move=_move, route=_route,
                             soft_paths=soft_paths, inward_roles=inward_roles)
    except OutwardTitleSpaceError as error:
        raise _NoSpace(str(error)) from error


def _open_short_contact_gaps(nodes, pairs, core, width, height):
    """Open a small number-disc gap before titles make that gap unavailable.

    A short contact can be perfectly straight yet leave no room for its 32px
    disc between the two rectangular chemical drawings. Only whole drawings
    move, by at most 40px, and only into free body/core space at the same canvas.
    """
    def usable(start, end, bounds):
        for fraction in _linear_free_fractions(start, end, bounds, (18., 18.)):
            point = (start[0]+(end[0]-start[0])*fraction,
                     start[1]+(end[1]-start[1])*fraction)
            box = (point[0]-16., point[1]-16., 32., 32.)
            if _inside(box, width, height, 4) and not any(_overlap(box, b, 2) for b in bounds):
                return True
        return False
    ranked = sorted(pairs, key=lambda p: (math.dist(*_endpoints(*p)), p[0]["index"]))
    origins = {id(node): tuple(node["center"]) for node in nodes}
    changed = set()
    for row, ligand, receptor in ranked:
        if len(changed) >= 6:
            break
        start, end = _endpoints(row, ligand, receptor)
        if math.dist(start, end) > 180.:
            continue
        bounds = [core]+[n["bounds"] for n in nodes]
        if usable(start, end, bounds):
            continue
        foreign = [core]+[n["bounds"] for n in nodes if n is not ligand and n is not receptor]
        if any(_segment_box(start, end, b) for b in foreign):
            continue
        proposals = []
        old_ports = [_endpoints(*pair) for pair in pairs]
        old_port_score = port_objective(old_ports)
        # Outer drawings normally participate in fewer contacts; prefer them
        # on an otherwise equal move, preserving a shared ligand's placement.
        for node_rank, node in enumerate((receptor, ligand)):
            others = [core]+[n["bounds"] for n in nodes if n is not node]
            directions = [(math.cos(a*math.pi/4), math.sin(a*math.pi/4)) for a in range(8)]
            # Intermediate slopes cover narrow free cones between neighbours;
            # axis/diagonal moves alone can miss a valid small displacement.
            directions += [(sx*x, sy*y) for x, y in ((.6, .8), (.8, .6))
                           for sx in (-1., 1.) for sy in (-1., 1.)]
            for amount in (16., 28., 40.):
                for angle, (ux, uy) in enumerate(directions):
                    dx, dy = amount*ux, amount*uy
                    if math.dist((node["center"][0]+dx, node["center"][1]+dy), origins[id(node)]) > 40.+1.e-6:
                        continue
                    b = node["bounds"]
                    moved = (b[0]+dx, b[1]+dy, b[2], b[3])
                    if not _inside(moved, width, height, 6) or any(_overlap(moved, other, 4) for other in others):
                        continue
                    a = (start[0]+dx, start[1]+dy) if node is ligand else start
                    z = (end[0]+dx, end[1]+dy) if node is receptor else end
                    if any(_segment_box(a, z, b) for b in foreign) or not usable(a, z, others+[moved]):
                        continue
                    new_ports = [((p[0][0]+dx, p[0][1]+dy) if node is pair[1] else p[0],
                                  (p[1][0]+dx, p[1][1]+dy) if node is pair[2] else p[1])
                                 for pair, p in zip(pairs, old_ports)]
                    new_port_score = port_objective(new_ports)
                    if new_port_score[0] > old_port_score[0]+1 or new_port_score[1] > old_port_score[1]+40.:
                        continue
                    if any(_segment_box(*p, moved) and not _segment_box(*p, node["bounds"])
                           for pair, p in zip(pairs, old_ports) if node is not pair[1] and node is not pair[2]):
                        continue
                    proposals.append((amount+max(0., new_port_score[1]-old_port_score[1])*.2,
                                      node_rank, angle, node, dx, dy))
        if proposals:
            _cost, _rank, _angle, node, dx, dy = min(proposals, key=lambda p: p[:3])
            _move(node, dx, dy)
            changed.add(id(node))
    return len(changed)


def _make_ellipse_arcs(rx, ry):
    arcs, lengths, previous = [0.], [0.], (0., -ry)
    for i in range(1, 1441):
        a = i*math.tau/1440
        point = (rx*math.sin(a), -ry*math.cos(a))
        arcs.append(a)
        lengths.append(lengths[-1]+math.dist(point, previous))
        previous = point
    return tuple(arcs), tuple(lengths)


@lru_cache(maxsize=16, typed=True)
def _cached_ellipse_arcs(rx, ry):
    # Radii alone determine this table. It contains no source/model data and
    # every entry is immutable; callers cannot modify a later layout's curve.
    return _make_ellipse_arcs(rx, ry)


def _ellipse_arcs(rx, ry):
    if (type(rx) is float and type(ry) is float and rx > 0. and ry > 0.
            and math.isfinite(rx) and math.isfinite(ry)):
        return _cached_ellipse_arcs(rx, ry)
    return _make_ellipse_arcs(rx, ry)


def _peptide_geometry(model, width, height, placement=None):
    fragments, rows = model["fragments"], model["rows"]
    by_site = defaultdict(list)
    for row in rows:
        by_site[row["ligandFragment"]].append(row)
    sites = [s for s in model.get("sites", []) if s["key"] in by_site]
    missing = [key for key in by_site if key not in {s["key"] for s in sites}]
    sites += [dict(key=k, resi=fragments[k].get("resi", "?")) for k in sorted(missing)]
    if placement is not None:
        lookup = {site["key"]: site for site in sites}
        sites = [lookup[key] for key in placement[0]]
    narrow = width < 740
    center = (width/2, height/2)
    core_width = 320. if width >= 900 else 288. if width >= 740 else 200.
    index_columns = 2 if not narrow else max(1, int(width//150))
    index_rows = max(1, math.ceil(len(rows)/index_columns))
    index_height = index_rows*22.
    site_columns = max(3, int((core_width-38)//30))
    site_extra = max(0, math.ceil(len(sites)/(site_columns*2))-1)*22.
    trace_y = center[1]-(index_height/2+27+site_extra if not narrow else 0.)
    # Heading baseline is trace_y-76; a 14px ascent puts its actual top at
    # trace_y-90. Reserve the content, rather than an extra empty 6px strip
    # that can unnecessarily prevent a neighbouring residue's micro-adjustment.
    core = (center[0]-core_width/2-10, trace_y-(90 if not narrow else 108)-site_extra,
            core_width+20, (201+index_height+site_extra*2) if not narrow else 204.+site_extra*2)
    outer_width = 130. if width >= 900 else 120. if width >= 740 else 108.
    inner_width = 128. if width >= 900 else 120. if width >= 740 else 112.
    outer_rx, outer_ry = width/2-outer_width/2-12, height/2-80
    inner_rx, inner_ry = width*.25, height*(.254 if narrow else .28)
    arcs, lengths = _ellipse_arcs(outer_rx, outer_ry)
    def angle_at(fraction):
        target = (fraction % 1)*lengths[-1]
        hi = min(len(lengths)-1, max(1, bisect.bisect_left(lengths, target)))
        lo = hi-1
        return arcs[lo]+(arcs[hi]-arcs[lo])*(target-lengths[lo])/(lengths[hi]-lengths[lo] or 1.)
    targets = {s["key"]: sorted({r["receptorFragment"] for r in by_site[s["key"]]},
                               key=lambda k: _sort_fragment(fragments[k])) for s in sites}
    if placement is not None:
        targets = {key: list(order) for key, order in placement[1]}
    total = sum(map(len, targets.values())) or 1
    nodes, ligands, receptors = [], {}, {}
    cursor = 0
    for site in sites:
        key = site["key"]
        angle = angle_at((cursor+(len(targets[key])-1)/2)/total)
        f = fragments[key]
        nw = inner_width+(12 if f.get("resn") == "ARG" else 17 if f.get("resn") == "PHE" else 0)
        nh = 120 if f.get("resn") in {"ARG", "PHE", "CYS"} else 104
        point = (center[0]+inner_rx*math.sin(angle), center[1]-inner_ry*math.cos(angle))
        node = _new_fragment(key, f, point, (point[0]-nw/2, point[1]-nh/2, nw, nh),
                             (math.sin(angle), -math.cos(angle)),
                             list(dict.fromkeys(i for r in by_site[key] for i in r["ligand_ids"])),
                             "ligand:"+key, "ligand")
        ligands[key] = node
        nodes.append(node)
        for j, target in enumerate(targets[key]):
            angle = angle_at((cursor+j)/total)
            point = (center[0]+outer_rx*math.sin(angle), center[1]-outer_ry*math.cos(angle))
            pairs = [r for r in by_site[key] if r["receptorFragment"] == target]
            node = _new_fragment(target, fragments[target], point,
                                 (point[0]-outer_width/2, point[1]-56, outer_width, 112),
                                 (-math.sin(angle), math.cos(angle)),
                                 list(dict.fromkeys(i for r in pairs for i in r["receptor_ids"])),
                                 "receptor:"+key+"~"+target, "receptor")
            receptors[(key, target)] = node
            nodes.append(node)
        cursor += len(targets[key])
    return (nodes, ligands, receptors, core, center, core_width, index_columns,
            index_rows, index_height, site_extra, trace_y, narrow)


def _peptide_orders(model):
    fragments, rows = model["fragments"], model["rows"]
    by_site = defaultdict(list)
    for row in rows:
        by_site[row["ligandFragment"]].append(row)
    sites = [s["key"] for s in model.get("sites", []) if s["key"] in by_site]
    sites += sorted(key for key in by_site if key not in sites)
    targets = tuple((key, tuple(sorted({r["receptorFragment"] for r in by_site[key]},
                                      key=lambda k: _sort_fragment(fragments[k]))))
                    for key in sorted(by_site))
    return tuple(sites), targets


def _peptide_assignments(model, width, height):
    initial = _peptide_orders(model)
    scores = {}

    @lru_cache(maxsize=8192)
    def crossings(first, second):
        # Assignment trials leave many chemical port pairs unchanged. Keep
        # their ordered exact-float geometry only for this one model/search.
        return pair_metrics(first, second)[0]

    def neighbours(state):
        sites, target_items = state
        # Interleave site and receptor exchanges, rather than spending the
        # whole search on a large group before another group is considered.
        changes = [iter(swapped_orders(sites))]
        changes += [iter(swapped_orders(order)) for key, order in target_items]
        active = list(enumerate(changes))
        while active:
            remaining = []
            for group, iterator in active:
                try:
                    order = next(iterator)
                except StopIteration:
                    continue
                remaining.append((group, iterator))
                if group == 0:
                    yield order, target_items
                else:
                    trial = list(target_items)
                    trial[group-1] = (trial[group-1][0], order)
                    yield sites, tuple(trial)
            active = remaining
    def score(state):
        _layout_checkpoint()
        if state in scores:
            return scores[state]
        _nodes, ligands, receptors, *_ = _peptide_geometry(model, width, height, state)
        paths = [_endpoints(row, ligands[row["ligandFragment"]],
                            receptors[(row["ligandFragment"], row["receptorFragment"])])
                 for row in model["rows"]]
        native_paths = all(type(path) is tuple and len(path) == 2 and
                           all(type(point) is tuple and len(point) == 2 and
                               all(type(v) is float and math.isfinite(v) for v in point)
                               for point in path) for path in paths)
        if native_paths:
            value = (sum(crossings(a, b) for i, a in enumerate(paths) for b in paths[i+1:]),
                     sum(math.dist(a, b) for a, b in paths))
            scores[state] = value
        else:
            value = port_objective(paths)
        return value
    # Several independent receptor fans can each require an exchange. A
    # global one-swap shortlist cannot reach that combined assignment, so
    # establish a coordinate-descent seed before the broader site search.
    current = initial
    current_score = score(current)
    seeds = []
    remaining = 96
    for _pass in range(2):
        changed = False
        for group in range(len(current[1])):
            key, order = current[1][group]
            trials = []
            for trial_order in swapped_orders(order):
                if remaining <= 0:
                    break
                remaining -= 1
                groups = list(current[1])
                groups[group] = key, trial_order
                trial = current[0], tuple(groups)
                trials.append((score(trial), trial))
            if trials:
                value, trial = min(trials, key=lambda item: (item[0], repr(item[1])))
                if value < current_score:
                    current, current_score, changed = trial, value, True
                    seeds.append(current)
        if not changed:
            break
    def seeded_neighbours(state):
        yield from reversed(seeds)
        yield from neighbours(state)
    return search_assignments(initial, seeded_neighbours, score, limit=96, rounds=2, keep=5)



def _overview(model, width, height, placement=None):
    rows = model["rows"]
    (nodes, ligands, receptors, core, center, core_width, index_columns,
     index_rows, index_height, site_extra, trace_y, narrow) = _peptide_geometry(
         model, width, height, placement)
    _resolve_nodes(nodes, core, width, height)
    _open_short_contact_gaps(nodes, [
        (row, ligands[row["ligandFragment"]],
         receptors[(row["ligandFragment"], row["receptorFragment"])]) for row in rows],
        core, width, height)
    _place_titles(nodes, core, width, height, inward_roles=("ligand",), soft_paths=[
        _endpoints(row, ligands[row["ligandFragment"]],
                   receptors[(row["ligandFragment"], row["receptorFragment"])]) for row in rows])
    reserves = [core]+[b for n in nodes for b in (n["bounds"], n["title"]["bounds"])]
    label_radius = max(16., 6+len(str(max((int(r.get("number", r["index"]+1)) for r in rows), default=1)))*4.5)
    label_box = lambda p: (p[0]-label_radius, p[1]-label_radius, label_radius*2, label_radius*2)
    def clear(box):
        return _inside(box, width, height, 3) and not any(_overlap(box, b, 4) for b in reserves)
    work = []
    for row in rows:
        ligand, receptor = ligands[row["ligandFragment"]], receptors[(row["ligandFragment"], row["receptorFragment"])]
        start, end = _endpoints(row, ligand, receptor)
        dx, dy = end[0]-start[0], end[1]-start[1]
        length = math.hypot(dx, dy) or 1.
        nx, ny = -dy/length, dx/length
        avoid = [core]+[b for n in nodes for b in ([n["title"]["bounds"]] if n is ligand or n is receptor else [n["bounds"], n["title"]["bounds"]])]
        candidates = []
        for fraction in (.5, .35, .65, .2, .8):
            for offset in (0, 20, -20, 40, -40, 60, -60, 85, -85, 110, -110, 140, -140, 175, -175):
                point = (start[0]+dx*fraction+nx*offset, start[1]+dy*fraction+ny*offset)
                box = label_box(point)
                if clear(box):
                    obstacles = sum(_segment_box(start, point, b) or _segment_box(point, end, b) for b in avoid)
                    candidates.append((obstacles*10000+abs(offset)+abs(fraction-.5)*70, point, box))
        work.append((len(candidates), row, start, end, avoid, candidates))
    placed, contacts, route_obstacles = [], [], 0
    for _count, row, start, end, avoid, candidates in sorted(work, key=lambda entry: (entry[0], entry[1]["index"])):
        options = [c for c in candidates if not any(_overlap(c[2], b, 5) for b in placed)]
        fallback = not options
        midpoint = ((start[0]+end[0])/2, (start[1]+end[1])/2)
        global_options = None
        def global_fallback():
            result = []
            step = int(label_radius*2+10)
            for y in range(28, int(height)-28, step):
                for x in range(28, int(width)-28, step):
                    point = (float(x), float(y))
                    box = label_box(point)
                    if clear(box) and not any(_overlap(box, b, 5) for b in placed):
                        obstacles = sum(_segment_box(start, point, b) or _segment_box(point, end, b) for b in avoid)
                        result.append((obstacles*10000+math.dist(point, midpoint)+200, point, box))
            return result
        if not options:
            # A coarse global grid can miss a narrow *local* gap by one pixel.
            # Search near the actual endpoints first, without shrinking labels.
            for dy in range(-144, 145, 12):
                for dx in range(-144, 145, 12):
                    point = (midpoint[0]+dx, midpoint[1]+dy)
                    box = label_box(point)
                    if clear(box) and not any(_overlap(box, b, 5) for b in placed):
                        obstacles = sum(_segment_box(start, point, b) or _segment_box(point, end, b) for b in avoid)
                        options.append((obstacles*10000+math.dist(point, midpoint)+200, point, box))
            if not options:
                global_options = global_fallback()
                options = global_options
        if not options:
            raise _NoSpace("全部接触编号需要更大的画布。")
        cached_route = None
        if fallback:
            ranked = _rank_label_routes(options, start, end, avoid, width, height, midpoint)
            best = min(ranked, key=lambda r: r[0])
            if best[0][0] and global_options is None:
                # Keep the original full-canvas escape hatch if no local path
                # can actually avoid obstacles; never hide a difficult contact.
                global_options = global_fallback()
                if global_options:
                    best = min([best]+_rank_label_routes(global_options, start, end, avoid, width, height, midpoint), key=lambda r: r[0])
            _rank, chosen, cached_route = best
            _score, point, box = chosen
        else:
            best_local = min(c[0] for c in options)
            local = [c for c in options if c[0] <= best_local+100.]
            def label_score(candidate):
                path = [start, candidate[1], end]
                crossings = sum(pair_metrics(path, c["points"])[0] for c in contacts)
                return (int(candidate[0]//10000), crossings, candidate[0])
            _score, point, box = min(local, key=label_score)
        placed.append(box)
        route = cached_route or (_route(start, point, avoid, width, height)+_route(point, end, avoid, width, height)[1:])
        route_obstacles += sum(_segment_box(a, b, obstacle) for a, b in zip(route, route[1:]) for obstacle in avoid)
        contacts.append(dict(index=row["index"], number=_number(row), row=row, points=route,
                             label=point, label_bounds=box, radius=label_radius-2,
                             water_bridge=row.get("type") == "water_bridge"))
    route_avoid = []
    for contact in contacts:
        row = contact["row"]
        ligand = ligands[row["ligandFragment"]]
        receptor = receptors[(row["ligandFragment"], row["receptorFragment"])]
        avoid = [core]+[b for n in nodes for b in (
            [n["title"]["bounds"]] if n is ligand or n is receptor
            else [n["bounds"], n["title"]["bounds"]])]
        route_avoid.append(avoid+[c["label_bounds"] for c in contacts if c is not contact])
    routing = optimize_contact_routes(contacts, route_avoid, width, height, _route, _segment_box)
    routing.update(refine_contact_labels(contacts, route_avoid, [core]+[b for n in nodes for b in (n["bounds"], n["title"]["bounds"])],
                                           width, height, _segment_box, route=_route))
    placed = [c["label_bounds"] for c in contacts]
    route_obstacles = routing["route_obstacles"]
    trace = _project_trace(model, (center[0]-(core_width-32)/2, trace_y-50, core_width-32, 100))
    labels = _trace_labels(model, trace, center[0], trace_y, core_width)
    entries, index_width = [], width if narrow else core_width
    column_width = index_width/index_columns
    index_top = height+38 if narrow else trace_y+125+site_extra
    for i, row in enumerate(sorted(rows, key=lambda r: (int(r.get("number", r["index"]+1)), r["index"]))):
        col, slot = divmod(i, index_rows)
        entries.append(dict(index=row["index"], number=_number(row), row=row,
                            position=(center[0]-index_width/2+8+col*column_width, index_top-14+slot*22),
                            width=column_width-14, height=22))
    notes = [dict(text="主链 Cα 投影 · {} 位点".format(len(trace)) if trace else "缺少 Cα 轮廓",
                  point=(center[0], trace_y-76-site_extra), anchor="middle"),
             dict(text="接触索引 · 距离 / Å", point=(center[0], index_top-28), anchor="middle")]
    return dict(width=width, height=height+(index_height+62 if narrow else 0),
                view="overview", detail_index=None, fragments=nodes, trace=trace,
                trace_labels=labels, contacts=sorted(contacts, key=lambda c: int(c["number"])),
                index_entries=entries, notes=notes,
                diagnostics=dict(contact_count=len(contacts), structure_count=len(nodes),
                    **obstacle_counts(nodes, placed, [core]), route_obstacles=route_obstacles,
                    protected_bounds=[core], label_bounds=placed, **{
                        k: v for k, v in routing.items() if k != "route_obstacles"}))


def _detail(model, width, row):
    narrow = width < 700
    height = 850. if narrow else 510.
    if narrow:
        ligand_rect = (width/2-100, 90., 200., 230.)
        receptor_rect = (width/2-100, 520., 200., 230.)
        midpoint = (width/2, 418.)
    else:
        ligand_rect = (40., 90., width*.36, 280.)
        receptor_rect = (width*.64, 90., width*.32-40, 280.)
        midpoint = (width*.52, 235.)
    nodes = []
    for role, key, rect, ids, direction in (
            ("ligand", row["ligandFragment"], ligand_rect, row["ligand_ids"], (0, 1) if narrow else (1, 0)),
            ("receptor", row["receptorFragment"], receptor_rect, row["receptor_ids"], (0, -1) if narrow else (-1, 0))):
        point = (rect[0]+rect[2]/2, rect[1]+rect[3]/2)
        nodes.append(_new_fragment(key, model["fragments"][key], point, rect, direction,
                                   ids, role+":"+key, role, max_scale=42.))
    start, end = _endpoints(row, nodes[0], nodes[1])
    # The detail information box follows the actual atom-to-atom segment when
    # there is space, rather than pulling that segment through a canvas anchor.
    bodies = [b for node in nodes for b in (node["bounds"], node["title"]["bounds"])]
    if not any(_segment_box(start, end, node["title"]["bounds"]) for node in nodes):
        for fraction in (.5, .45, .55, .4, .6, .35, .65):
            candidate = (start[0]+(end[0]-start[0])*fraction,
                         start[1]+(end[1]-start[1])*fraction)
            box = (candidate[0]-68, candidate[1]-26, 136, 52)
            if _inside(box, width, height, 3) and not any(_overlap(box, b, 3) for b in bodies):
                midpoint = candidate
                break
    contact = dict(index=row["index"], number=_number(row), row=row,
                   points=[start, midpoint, end], label=midpoint,
                   label_bounds=(midpoint[0]-68, midpoint[1]-26, 136, 52),
                   radius=0., water_bridge=row.get("type") == "water_bridge")
    atoms = {str(a["id"]): a for n in nodes for a in n["fragment"].get("atoms", [])}
    names = lambda ids: "/".join(str(atoms.get(str(k), {}).get("name", "?")) for k in ids)
    notes = [dict(text="{} ↔ {} · 接触 {}".format(_caption(nodes[0]["fragment"]), _caption(nodes[1]["fragment"]), _number(row)),
                  point=(width/2, 30.), anchor="middle"),
             dict(text="{} ↔ {}".format(names(row["ligand_ids"]), names(row["receptor_ids"])),
                  point=(width/2, height-24), anchor="middle")]
    if row.get("type") == "salt_bridge":
        notes.append(dict(text="带电基团中心间距", point=(width/2, height-46), anchor="middle"))
    return dict(width=width, height=height, view="detail", detail_index=row["index"],
                fragments=nodes, trace=[], trace_labels=[], contacts=[contact], index_entries=[], notes=notes,
                diagnostics=dict(contact_count=1, structure_count=2, node_overlaps=0, label_overlaps=0,
                                 route_obstacles=0, protected_bounds=[], label_bounds=[contact["label_bounds"]]))


def layout_peptide(model, width=1000, detail_index=None):
    """Build a source-index-stable complete overview or exactly one contact.

    Canvas growth is preferred over dropping rows, chemical atoms or labels.
    Widths below 620 use a wider intrinsic canvas for the graphics view's zoom
    and pan rather than squeezing chemical typography into an unreadable column.
    """
    width = float(width)
    if not math.isfinite(width) or width > 16000:
        raise ValueError("二维图宽度无效。")
    width = max(620., width)
    rows = model.get("rows", [])
    if detail_index is not None:
        row = next((r for r in rows if r["index"] == detail_index), None)
        if row is None:
            raise ValueError("所选接触不在当前多肽结果中。")
        return _detail(model, width, row)
    if not rows:
        return dict(width=width, height=260., view="overview", detail_index=None,
                    fragments=[], trace=_project_trace(model, (30, 50, width-60, 130)),
                    trace_labels=[], contacts=[], index_entries=[],
                    notes=[dict(text="当前筛选中没有多肽接触", point=(width/2, 230), anchor="middle")],
                    diagnostics=dict(contact_count=0, structure_count=0, node_overlaps=0,
                                     label_overlaps=0, route_obstacles=0))
    pair_count = len({(r["ligandFragment"], r["receptorFragment"]) for r in rows})
    height = max(1040. if width >= 900 else 1120. if width >= 740 else 1460.,
                 1040.+max(0, pair_count-18)*62., 650.+len(rows)*20.)
    inner_count = len({row["ligandFragment"] for row in rows})
    last = None
    for attempt in range(7):
        _layout_checkpoint()
        if height+attempt*160. > 24000:
            raise ValueError("完整接触图超过画布上限；请增大图宽或缩小目标范围，未省略任何接触。")
        try:
            actual_height = height+attempt*160.
            assignments = _peptide_assignments(model, width, actual_height)
            return choose_routed_assignment(assignments[0], assignments,
                lambda state: _overview(model, width, actual_height, state),
                max_extra=1 if len(rows) > 26 else 3)
        except _NoSpace as error:
            last = error
            if attempt == 2 and inner_count > 12:
                # Many inner structures need horizontal caption strips beside
                # the protected centre. Height alone cannot open those strips.
                # Allow three compact heights first, then try two bounded
                # wider canvases; successful compact plans remain identical.
                wide_width = min(16000., max(width*1.8, inner_count*80.+280.))
                wide_height = max(height+640., inner_count*80.+280.)
                initial = _peptide_orders(model)
                for extra in (0., 160.):
                    retry_width = min(16000., wide_width+extra)
                    retry_height = wide_height+extra
                    if retry_height > 24000.:
                        continue
                    try:
                        plan = choose_routed_assignment(initial, [initial],
                            lambda state: _overview(model, retry_width, retry_height, state), max_extra=0)
                        plan["diagnostics"].update(aspect_fallback=True,
                            requested_width=width, aspect_inner_sites=inner_count)
                        return plan
                    except _NoSpace as wide_error:
                        last = wide_error
    raise ValueError("完整接触图排布空间不足；请增大图宽或选择更小的目标。{}".format(last or ""))
