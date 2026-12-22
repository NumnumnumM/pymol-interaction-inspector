"""Dependency-free layout for source-linked peptide chemical contact drawings.

The source C-alpha projection is only rotated and uniformly scaled. Residue
drawings are separate chemical diagrams, using supplied bonds and atom IDs.
Nothing here performs chemical perception, drops contacts, or edits coordinates.
All coordinates in a returned plan are drawing pixels; text points are baselines.
"""

from collections import defaultdict
from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
import bisect
import heapq
import math
import re

from .diagram_routes import (optimize_contact_routes, pair_metrics, route_metrics,
                             obstacle_counts, path_bends, _clean, _path_aabb,
                             _EPS, _layout_checkpoint)
from .diagram_regions import REGION_PREFIXES
from .diagram_titles import (place_outward_titles, OutwardTitleSpaceError,
                             title_is_outward, title_is_inward, title_is_adjacent)
from .diagram_placement import (port_objective, swapped_orders, search_assignments,
                                choose_routed_assignment, refine_contact_labels,
                                _linear_free_fractions)


_FRAGMENT_MEMO = ContextVar("interaction_inspector_fragment_memo", default=None)
_ROUTE_CACHE = ContextVar("interaction_inspector_route_cache", default=None)


@contextmanager
def _fragment_memo_scope():
    """Scope per-call fragment & static-obstacle route memos without cross-call leaks."""
    t_frag = _FRAGMENT_MEMO.set({}) if _FRAGMENT_MEMO.get() is None else None
    t_route = _ROUTE_CACHE.set({}) if _ROUTE_CACHE.get() is None else None
    try:
        yield
    finally:
        if t_route is not None:
            _ROUTE_CACHE.reset(t_route)
        if t_frag is not None:
            _FRAGMENT_MEMO.reset(t_frag)


def _copy_node(node):
    """Return a mutable node copy sharing only the immutable source fragment dict."""
    copied = dict(node)
    if "positions" in node:
        copied["positions"] = dict(node["positions"])
    if "ports" in node:
        copied["ports"] = [dict(p) for p in node["ports"]]
    if "title" in node:
        copied["title"] = dict(node["title"])
    if "highlight_ids" in node:
        copied["highlight_ids"] = list(node["highlight_ids"])
    if "hidden_atom_ids" in node:
        copied["hidden_atom_ids"] = list(node["hidden_atom_ids"])
    return copied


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


_BACKBONE_REMOVABLE = frozenset({"N", "C", "O", "OXT"})
_NON_COMPACT_RESN = frozenset({"GLY", "PRO"})


def _hidden_backbone_ids(fragment, contact_ids):
    """Return removable backbone atom IDs when all contacts on a receptor are sidechain-only."""
    resn = str(fragment.get("resn", "")).upper()
    if resn in _NON_COMPACT_RESN:
        return []
    atoms = [a for a in fragment.get("atoms", ()) if str(a.get("elem", "")).upper() not in {"H", "D", "T"}]
    if len(atoms) < 5:
        return []
    by_name = {str(a.get("name", "")).upper(): str(a["id"]) for a in atoms}
    if "CA" not in by_name:
        return []
    backbone_ids = {str(a["id"]) for a in atoms if str(a.get("name", "")).upper() in _BACKBONE_REMOVABLE}
    if not backbone_ids:
        return []
    sidechain_ids = {str(a["id"]) for a in atoms} - backbone_ids - {by_name["CA"]}
    if not sidechain_ids:
        return []
    contacts = {str(i) for i in contact_ids}
    if not contacts or not backbone_ids.isdisjoint(contacts):
        return []
    # Only hide backbone atoms that are not bridging two kept visible atoms.
    visible = {str(a["id"]) for a in atoms} - backbone_ids
    if not visible:
        return []
    return sorted(backbone_ids)


def _geometry(fragment, rect, direction, ids, max_scale=22., *,
              visible_ids=None, contact_targets=None, optimize_orientation=True):
    raw_src = {str(k): tuple(map(float, p)) for k, p in fragment.get("positions", {}).items()}
    if not raw_src:
        raise ValueError("残基 {} 没有可用的二维化学坐标。".format(fragment.get("residueKey", "")))
    vis_set = {str(k) for k in visible_ids if str(k) in raw_src} if visible_ids else set(raw_src)
    if not vis_set:
        vis_set = set(raw_src)
    bonds = fragment.get("bonds", [])
    external = [dict(p) for p in fragment.get("ports", []) if str(p.get("inside")) in vis_set]
    external += [dict(p, disulfide=True) for p in fragment.get("otherExternalConnections", [])
                 if p.get("classification") == "disulfide_source_connection"
                 and str(p.get("inside")) in vis_set]
    dir_len = math.hypot(direction[0], direction[1])
    base_dir = (direction[0] / dir_len, -direction[1] / dir_len) if dir_len > 1e-8 else (1.0, 0.0)
    vis_keys = sorted(vis_set)
    contact_keys = [str(i) for i in ids if str(i) in raw_src]

    def build_pose(flip, angle):
        center = _mean(vis_keys, raw_src)
        co, si = math.cos(angle), math.sin(angle)
        transformed = {}
        for key, p in raw_src.items():
            rx = p[0] - center[0]
            ry = flip * (p[1] - center[1])
            transformed[key] = (co * rx - si * ry, si * rx + co * ry)
        ports = []
        for port in external:
            inside = str(port["inside"])
            if inside not in transformed:
                continue
            x, y = transformed[inside]
            neighbors = [transformed[str(b if str(a) == inside else a)] for a, b, _ in bonds
                         if inside in (str(a), str(b)) and str(a) in transformed and str(b) in transformed]
            vx = sum((x - p[0]) / (math.dist((x, y), p) or 1.) for p in neighbors)
            vy = sum((y - p[1]) / (math.dist((x, y), p) or 1.) for p in neighbors)
            length = math.hypot(vx, vy)
            if length < 1e-8:
                vx, vy, length = 0., -1., 1.
            ports.append(dict(port, end=(x + 1.1 * vx / length, y + 1.1 * vy / length)))
        vis_pts = [transformed[k] for k in vis_keys] + [p["end"] for p in ports]
        bounds = _box(vis_pts)
        scale = min(max_scale, max(8., rect[2] - 26) / max(1., bounds[2]),
                    max(8., rect[3] - 32) / max(1., bounds[3]))
        mx, my = bounds[0] + bounds[2] / 2, bounds[1] + bounds[3] / 2
        project = lambda p: (rect[0] + rect[2] / 2 + (p[0] - mx) * scale,
                             rect[1] + rect[3] / 2 - (p[1] - my) * scale)
        projected = {key: project(p) for key, p in transformed.items()}
        proj_ports = [dict(p, end=project(p["end"])) for p in ports]
        return transformed, ports, projected, proj_ports

    if not contact_keys or not optimize_orientation or len(vis_keys) <= 1:
        center = _mean(vis_keys, raw_src)
        target = _mean(contact_keys, raw_src) if contact_keys else center
        angle = (math.atan2(base_dir[1], base_dir[0])
                 - math.atan2(target[1] - center[1], target[0] - center[0]))
        _, _, projected, proj_ports = build_pose(1.0, angle)
        return projected, proj_ports

    # All fourteen candidate poses (two flips x seven angles) share the same
    # centre, neighbour lists and visible-atom order. Only the rotation changes,
    # and only the winning pose needs a full projection; the arithmetic of every
    # retained expression is unchanged so the selected pose is bit-identical.
    target_pairs = [(str(aid), tuple(pt)) for aid, pt in (contact_targets or ()) if str(aid) in raw_src]
    keys = list(raw_src)
    key_index = {k: i for i, k in enumerate(keys)}
    center = _mean(vis_keys, raw_src)
    rel = [(raw_src[k][0] - center[0], raw_src[k][1] - center[1]) for k in keys]
    vis_idx = [key_index[k] for k in vis_keys]
    contact_idx = [key_index[k] for k in contact_keys]
    port_specs = []
    for port in external:
        inside = str(port["inside"])
        if inside not in key_index:
            continue
        neighbours = [key_index[str(b if str(a) == inside else a)] for a, b, _ in bonds
                      if inside in (str(a), str(b)) and str(a) in key_index and str(b) in key_index]
        port_specs.append((port, key_index[inside], neighbours))
    target_idx = [(key_index[aid], pt) for aid, pt in target_pairs]
    base_x, base_y = base_dir
    base_angle = math.atan2(base_y, base_x)
    centre_x, centre_y = rect[0] + rect[2] / 2, rect[1] + rect[3] / 2
    limit_x, limit_y = max(8., rect[2] - 26), max(8., rect[3] - 32)
    visible_count, contact_count = len(vis_idx), len(contact_idx)
    best = None
    for flip_rank, flip in enumerate((1.0, -1.0)):
        tx = sum(rel[k][0] for k in contact_idx) / contact_count
        ty = flip * sum(rel[k][1] for k in contact_idx) / contact_count
        theta0 = (base_angle - math.atan2(ty, tx)) if math.hypot(tx, ty) > 1e-8 else 0.0
        for delta_deg in (0, -10, 10, -20, 20, -30, 30):
            angle = theta0 + math.radians(delta_deg)
            co, si = math.cos(angle), math.sin(angle)
            transformed = [(co * rx - si * (flip * ry), si * rx + co * (flip * ry)) for rx, ry in rel]
            ports = []
            for port, inside_i, neighbours in port_specs:
                x, y = transformed[inside_i]
                vx = sum((x - transformed[j][0]) / (math.dist((x, y), transformed[j]) or 1.) for j in neighbours)
                vy = sum((y - transformed[j][1]) / (math.dist((x, y), transformed[j]) or 1.) for j in neighbours)
                length = math.hypot(vx, vy)
                if length < 1e-8:
                    vx, vy, length = 0., -1., 1.
                ports.append((port, inside_i, (x + 1.1 * vx / length, y + 1.1 * vy / length)))
            xs, ys = zip(*([transformed[k] for k in vis_idx] + [end for _p, _i, end in ports]))
            bounds = (min(xs), min(ys), max(xs) - min(xs), max(ys) - min(ys))
            scale = min(max_scale, limit_x / max(1., bounds[2]), limit_y / max(1., bounds[3]))
            mx, my = bounds[0] + bounds[2] / 2, bounds[1] + bounds[3] / 2
            vc = tuple(sum(transformed[k][i] for k in vis_idx) / visible_count for i in (0, 1))
            max_proj = max((transformed[k][0] - vc[0]) * base_x
                           + (transformed[k][1] - vc[1]) * base_y for k in vis_idx)
            contact_projs = [(transformed[k][0] - vc[0]) * base_x
                             + (transformed[k][1] - vc[1]) * base_y for k in contact_idx]
            mean_contact = sum(contact_projs) / len(contact_projs)
            exposure_penalty = (max_proj - mean_contact) - 0.65 * mean_contact
            port_penalty = 0.0
            for port, inside_i, end in ports:
                if port.get("disulfide"):
                    continue
                ins = transformed[inside_i]
                # Positive projection along base_dir means the backbone cut faces the ligand (undesirable).
                pv_x, pv_y = end[0] - ins[0], end[1] - ins[1]
                pl = math.hypot(pv_x, pv_y) or 1.0
                dir_dot = (pv_x * base_x + pv_y * base_y) / pl
                pos_dot = ((end[0] - vc[0]) * base_x + (end[1] - vc[1]) * base_y)
                port_penalty += 2.2 * max(0.0, dir_dot + 0.15) + 0.85 * max(0.0, pos_dot)
            crossings = 0
            target_len = 0.0
            if len(target_idx) >= 2:
                segs = [(pt, (centre_x + (transformed[k][0] - mx) * scale,
                              rect[1] + rect[3] / 2 - (transformed[k][1] - my) * scale))
                        for k, pt in target_idx]
                crossings = sum(pair_metrics(a, b)[0]
                                for i, a in enumerate(segs) for b in segs[i + 1:])
                target_len = sum(math.dist(a, b) for a, b in segs) * 0.015
            elif len(target_idx) == 1:
                k, pt = target_idx[0]
                target_len = math.dist(pt, (centre_x + (transformed[k][0] - mx) * scale,
                                            rect[1] + rect[3] / 2 - (transformed[k][1] - my) * scale)) * 0.015
            score = (
                crossings,
                round(exposure_penalty + port_penalty + target_len + 0.004 * abs(delta_deg), 6),
                flip_rank,
                abs(delta_deg),
            )
            if best is None or score < best[0]:
                best = (score, transformed, ports, mx, my, scale)
    _score, transformed, ports, mx, my, scale = best
    projected = {key: (centre_x + (p[0] - mx) * scale, rect[1] + rect[3] / 2 - (p[1] - my) * scale)
                 for key, p in zip(keys, transformed)}
    proj_ports = [dict(port, end=(centre_x + (end[0] - mx) * scale,
                                  rect[1] + rect[3] / 2 - (end[1] - my) * scale))
                  for port, _inside, end in ports]
    return projected, proj_ports


def _new_fragment(key, fragment, center, rect, direction, ids, occurrence, role, max_scale=22., *,
                  compact_backbone=False, contact_targets=None, optimize_orientation=True):
    memo = _FRAGMENT_MEMO.get()
    cache_key = None
    if memo is not None:
        try:
            targets_key = (tuple((aid, (pt[0], pt[1])) for aid, pt in contact_targets)
                           if contact_targets else ())
            cache_key = (
                key, id(fragment), tuple(center), tuple(rect), tuple(direction),
                tuple(ids), occurrence, role, max_scale,
                bool(compact_backbone), targets_key, bool(optimize_orientation),
            )
        except TypeError:
            cache_key = None
        if cache_key is not None:
            cached = memo.get(cache_key)
            if cached is not None:
                return _copy_node(cached)
    hidden = _hidden_backbone_ids(fragment, ids) if (compact_backbone and role == "receptor") else []
    hidden_set = set(hidden)
    all_ids = [str(k) for k in fragment.get("positions", ())]
    visible_ids = [aid for aid in all_ids if aid not in hidden_set] if hidden_set else all_ids
    positions, ports = _geometry(fragment, rect, direction, ids, max_scale,
                                 visible_ids=visible_ids, contact_targets=contact_targets,
                                 optimize_orientation=optimize_orientation)
    vis_points = [positions[aid] for aid in visible_ids if aid in positions] + [p["end"] for p in ports]
    chemical = _box(vis_points or list(positions.values()), 13.)
    # Charges extend to the right of atom symbols; S-S external labels below.
    chemical = (chemical[0], chemical[1], chemical[2] + 8, chemical[3])
    for port in ports:
        if port.get("disulfide"):
            p = port["end"]
            extra = (p[0] - 30, p[1] + 5, 60, 22)
            left, top = min(chemical[0], extra[0]), min(chemical[1], extra[1])
            chemical = (left, top, max(chemical[0] + chemical[2], extra[0] + extra[2]) - left,
                        max(chemical[1] + chemical[3], extra[1] + extra[3]) - top)
    text = _caption(fragment)
    title_width = _title_width(text)
    point = (center[0], rect[1] - 10)
    node = dict(key=key, occurrence=occurrence, fragment=fragment, positions=positions,
                ports=ports, title=dict(text=text, point=point,
                    bounds=(point[0] - title_width / 2, point[1] - 15, title_width, 20)),
                bounds=chemical, center=tuple(center), role=role,
                highlight_ids=list(ids))
    if hidden:
        node["hidden_atom_ids"] = hidden
    side = fragment.get("analysis_side")
    if side in REGION_PREFIXES or fragment.get("analysis_conflict"):
        node["analysis_side"] = side
        node["analysis_conflict"] = bool(fragment.get("analysis_conflict"))
        node["title"].update(analysis_side=side,
                             color="side_" + side.lower() if side in REGION_PREFIXES else "muted")
    if cache_key is not None:
        memo[cache_key] = node
        return _copy_node(node)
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
    rc_root = _ROUTE_CACHE.get()
    rc = None
    if rc_root is not None:
        try:
            avoid_key = (tuple(avoid), width, height)
        except TypeError:
            avoid_key = None
        if avoid_key is not None:
            rc = rc_root.get(avoid_key)
            if rc is None:
                if len(rc_root) >= 64:
                    rc_root.clear()
                rc = {"corners": {}, "vis": {}}
                rc_root[avoid_key] = rc

    def solve(boxes, margin):
        points = [start, end]
        edge = 2. if margin > 1. else .75
        if rc is not None:
            cmap = rc["corners"].setdefault(margin, {})
            for b in boxes:
                vc = cmap.get(b)
                if vc is None:
                    x, y, w, h = b
                    near = [ob for ob in avoid if ob[0] < x+w+margin and ob[0]+ob[2] > x-margin
                            and ob[1] < y+h+margin and ob[1]+ob[3] > y-margin]
                    vc = tuple(
                        p for p in ((x-margin, y-margin), (x+w+margin, y-margin),
                                    (x+w+margin, y+h+margin), (x-margin, y+h+margin))
                        if edge < p[0] < width-edge and edge < p[1] < height-edge
                        and not any(ob[0] < p[0] < ob[0]+ob[2] and ob[1] < p[1] < ob[1]+ob[3] for ob in near)
                    )
                    cmap[b] = vc
                points.extend(vc)
            vis_cache = rc["vis"]
        else:
            for x, y, w, h in boxes:
                near = [b for b in avoid if b[0] < x+w+margin and b[0]+b[2] > x-margin
                        and b[1] < y+h+margin and b[1]+b[3] > y-margin]
                for p in ((x-margin, y-margin), (x+w+margin, y-margin),
                          (x+w+margin, y+h+margin), (x-margin, y+h+margin)):
                    if edge < p[0] < width-edge and edge < p[1] < height-edge and not any(
                            b[0] < p[0] < b[0]+b[2] and b[1] < p[1] < b[1]+b[3] for b in near):
                        points.append(p)
            vis_cache = None
        distances, previous, done, queue = {0: 0.}, {}, set(), [(0., 0)]
        dist = math.dist
        inf = float("inf")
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
            cp = points[current]
            cx, cy = cp
            for nxt, p in enumerate(points):
                if nxt in done or nxt == current:
                    continue
                bend_pen = 14.0 if nxt != 1 else 0.0
                candidate = distance + dist(cp, p) + bend_pen
                if candidate < distances.get(nxt, inf):
                    if vis_cache is not None and current >= 2 and nxt >= 2:
                        ek = (cp, p) if cp <= p else (p, cp)
                        clear = vis_cache.get(ek)
                        if clear is None:
                            px, py = p
                            x0, x1 = (cx, px) if cx < px else (px, cx)
                            y0, y1 = (cy, py) if cy < py else (py, cy)
                            clear = not any(_segment_box(cp, p, b) for b in avoid
                                            if b[0] <= x1 and b[0]+b[2] >= x0 and b[1] <= y1 and b[1]+b[3] >= y0)
                            vis_cache[ek] = clear
                    else:
                        px, py = p
                        x0, x1 = (cx, px) if cx < px else (px, cx)
                        y0, y1 = (cy, py) if cy < py else (py, cy)
                        clear = not any(_segment_box(cp, p, b) for b in avoid
                                        if b[0] <= x1 and b[0]+b[2] >= x0 and b[1] <= y1 and b[1]+b[3] >= y0)
                    if clear:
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


def _place_titles(nodes, core, width, height, soft_paths=None, inward_roles=(), center=None):
    try:
        place_outward_titles(nodes, core, width, height, center=center, move=_move, route=_route,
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


def _peptide_geometry(model, width, height, placement=None, *,
                      compact_receptors=False, consolidate_receptors=False, show_index=True):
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
    index_rows = max(1, math.ceil(len(rows)/index_columns)) if show_index else 0
    index_height = index_rows*22. if show_index else 0.
    site_columns = max(3, int((core_width-38)//30))
    site_extra = max(0, math.ceil(len(sites)/(site_columns*2))-1)*22.
    trace_y = center[1]-(index_height/2+27+site_extra if (show_index and not narrow) else 0.)
    core_h = ((201+index_height+site_extra*2) if (show_index and not narrow)
              else (188.+site_extra*2 if not show_index else 204.+site_extra*2))
    core_top = trace_y-(90 if (show_index and not narrow) else (92 if not show_index else 108))-site_extra
    # Heading baseline is trace_y-76; a 14px ascent puts its actual top at
    # trace_y-90. Reserve the content, rather than an extra empty 6px strip
    # that can unnecessarily prevent a neighbouring residue's micro-adjustment.
    core = (center[0]-core_width/2-10, core_top, core_width+20, core_h)
    outer_width = 130. if width >= 900 else 120. if width >= 740 else 108.
    inner_width = 128. if width >= 900 else 120. if width >= 740 else 112.
    outer_rx, outer_ry = width/2-outer_width/2-12, height/2-80
    inner_rx, inner_ry = width*.25, height*(.254 if narrow else .28)
    targets = {s["key"]: sorted({r["receptorFragment"] for r in by_site[s["key"]]},
                               key=lambda k: _sort_fragment(fragments[k])) for s in sites}
    if placement is not None:
        targets = {key: list(order) for key, order in placement[1]}

    if consolidate_receptors and sites:
        return _consolidated_peptide_geometry(
            model, sites, by_site, targets, core, center, core_width,
            index_columns, index_rows, index_height, site_extra, trace_y,
            narrow, width, height, inner_width, outer_width,
            compact_receptors=compact_receptors)

    arcs, lengths = _ellipse_arcs(outer_rx, outer_ry)
    def angle_at(fraction):
        target = (fraction % 1)*lengths[-1]
        hi = min(len(lengths)-1, max(1, bisect.bisect_left(lengths, target)))
        lo = hi-1
        return arcs[lo]+(arcs[hi]-arcs[lo])*(target-lengths[lo])/(lengths[hi]-lengths[lo] or 1.)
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
            c_targets = []
            for r in pairs:
                lpt = _mean(r["ligand_ids"], node["positions"])
                for rid in r["receptor_ids"]:
                    c_targets.append((rid, lpt))
            rec_node = _new_fragment(target, fragments[target], point,
                                     (point[0]-outer_width/2, point[1]-56, outer_width, 112),
                                     (-math.sin(angle), math.cos(angle)),
                                     list(dict.fromkeys(i for r in pairs for i in r["receptor_ids"])),
                                     "receptor:"+key+"~"+target, "receptor",
                                     compact_backbone=compact_receptors,
                                     contact_targets=c_targets)
            receptors[(key, target)] = rec_node
            nodes.append(rec_node)
        cursor += len(targets[key])
    return (nodes, ligands, receptors, core, center, core_width, index_columns,
            index_rows, index_height, site_extra, trace_y, narrow)


def _circular_angle_diff(a, b):
    diff = (b - a + math.pi) % math.tau - math.pi
    return abs(diff)


def _circular_mean_angle(angles):
    sx = sum(math.sin(a) for a in angles)
    cy = sum(math.cos(a) for a in angles)
    if math.hypot(sx, cy) < 1e-8:
        return angles[0] % math.tau
    return math.atan2(sx, cy) % math.tau


def _consolidated_peptide_geometry(model, sites, by_site, targets, core, center, core_width,
                                   index_columns, index_rows, index_height, site_extra, trace_y,
                                   narrow, width, height, inner_width, outer_width, *,
                                   compact_receptors=False):
    """Merge outer receptor copies shared across adjacent inner peptide sites."""
    fragments = model["fragments"]
    n_sites = len(sites)
    # Initial angular position for each inner site proportional to its contact weight.
    weights = [max(1, len(targets[s["key"]])) for s in sites]
    total_w = sum(weights) or 1
    site_angles = []
    acc = 0.0
    for w in weights:
        site_angles.append(((acc + w * 0.5) / total_w) * math.tau)
        acc += w

    # Group sites per receptor fragment into angularly/index-adjacent clusters (<=2 steps & <=75 deg).
    max_angle = math.radians(75.0)
    receptor_sites = defaultdict(list)
    for idx, site in enumerate(sites):
        for rec in targets[site["key"]]:
            receptor_sites[rec].append(idx)

    # First estimate tight inner/outer radii from core and tentative cluster count.
    def cluster_indices(indices, rx_in, ry_in, rx_out, ry_out):
        if len(indices) <= 1:
            return [list(indices)]
        # Split into runs respecting circular site gap <= 2 and angular span <= 75 deg
        # and ensuring no site->outer chord intersects the protected core.
        ordered = sorted(indices)
        # Rotate ordered list to start after largest circular gap.
        gaps = [((ordered[(i + 1) % len(ordered)] - ordered[i]) % n_sites, i) for i in range(len(ordered))]
        split_after = max(gaps, key=lambda g: (g[0], g[1]))[1]
        ordered = ordered[split_after + 1:] + ordered[:split_after + 1]
        clusters = []
        current = [ordered[0]]
        for idx in ordered[1:]:
            trial = current + [idx]
            step_gap = (idx - current[-1]) % n_sites
            total_span = sum((trial[k + 1] - trial[k]) % n_sites for k in range(len(trial) - 1))
            ang_span = max(_circular_angle_diff(site_angles[a], site_angles[b])
                           for a in trial for b in trial)
            mean_a = _circular_mean_angle([site_angles[k] for k in trial])
            out_pt = (center[0] + rx_out * math.sin(mean_a), center[1] - ry_out * math.cos(mean_a))
            clear_core = not any(
                _segment_box(
                    (center[0] + rx_in * math.sin(site_angles[k]),
                     center[1] - ry_in * math.cos(site_angles[k])),
                    out_pt, core)
                for k in trial
            )
            if (step_gap <= 2 and (total_span <= 2 or ang_span <= max_angle + 1e-6)
                    and ang_span <= math.radians(110.0) + 1e-6 and clear_core):
                current = trial
            else:
                clusters.append(current)
                current = [idx]
        clusters.append(current)
        return clusters

    # Compute compact dynamic inner/outer ellipse radii.
    core_half_w, core_half_h = core[2] * 0.5, core[3] * 0.5
    inner_perim_need = max(1, n_sites) * (inner_width + 22.0)
    min_inner_rx = max(core_half_w + inner_width * 0.60 + 22.0, inner_perim_need / math.tau * 1.05)
    min_inner_ry = max(core_half_h + 76.0, inner_perim_need / math.tau * 0.95)
    inner_rx = min(width * 0.30, max(min_inner_rx, width * 0.21))
    inner_ry = min(height * 0.30, max(min_inner_ry, height * 0.22))

    # Tentative outer radius to test core clearance during clustering.
    est_outer_rx = min(width * 0.5 - outer_width * 0.5 - 12.0, max(inner_rx + 145.0, width * 0.38))
    est_outer_ry = min(height * 0.5 - 76.0, max(inner_ry + 140.0, height * 0.38))

    clusters_list = []  # (mean_angle, receptor_key, site_indices)
    for rec in sorted(receptor_sites, key=lambda k: _sort_fragment(fragments[k])):
        for group in cluster_indices(receptor_sites[rec], inner_rx, inner_ry, est_outer_rx, est_outer_ry):
            mean_a = _circular_mean_angle([site_angles[k] for k in group])
            clusters_list.append((mean_a, rec, group))

    # Adjust outer radius to fit actual consolidated outer receptor count snugly.
    outer_slot_w = (96.0 if compact_receptors else outer_width) + 22.0
    outer_perim_need = max(1, len(clusters_list)) * outer_slot_w
    outer_rx = min(width * 0.5 - outer_width * 0.5 - 12.0,
                   max(inner_rx + (135.0 if compact_receptors else 155.0), outer_perim_need / math.tau * 1.06))
    outer_ry = min(height * 0.5 - 76.0,
                   max(inner_ry + (125.0 if compact_receptors else 145.0), outer_perim_need / math.tau * 0.96))

    # Build inner peptide nodes.
    nodes, ligands, receptors = [], {}, {}
    arcs_in, lengths_in = _ellipse_arcs(inner_rx, inner_ry)
    arcs_out, lengths_out = _ellipse_arcs(outer_rx, outer_ry)

    def angle_on(arcs, lengths, frac):
        target_len = (frac % 1.0) * lengths[-1]
        hi = min(len(lengths) - 1, max(1, bisect.bisect_left(lengths, target_len)))
        lo = hi - 1
        return arcs[lo] + (arcs[hi] - arcs[lo]) * (target_len - lengths[lo]) / (lengths[hi] - lengths[lo] or 1.0)

    for idx, site in enumerate(sites):
        key = site["key"]
        angle = angle_on(arcs_in, lengths_in, site_angles[idx] / math.tau)
        f = fragments[key]
        nw = inner_width + (12 if f.get("resn") == "ARG" else 17 if f.get("resn") == "PHE" else 0)
        nh = 120 if f.get("resn") in {"ARG", "PHE", "CYS"} else 104
        point = (center[0] + inner_rx * math.sin(angle), center[1] - inner_ry * math.cos(angle))
        node = _new_fragment(key, f, point, (point[0] - nw / 2, point[1] - nh / 2, nw, nh),
                             (math.sin(angle), -math.cos(angle)),
                             list(dict.fromkeys(i for r in by_site[key] for i in r["ligand_ids"])),
                             "ligand:" + key, "ligand")
        ligands[key] = node
        nodes.append(node)

    # Sort consolidated outer clusters by circular mean angle and relax evenly if crowded.
    clusters_list.sort(key=lambda item: (item[0], _sort_fragment(fragments[item[1]]), item[2]))
    n_out = len(clusters_list)
    if n_out:
        # Spread outer angles minimally around their ideal angles while keeping circular order.
        perim = lengths_out[-1]
        def angle_to_arc(ang):
            ang = ang % math.tau
            hi = min(len(arcs_out) - 1, max(1, bisect.bisect_left(arcs_out, ang)))
            lo = hi - 1
            frac = (ang - arcs_out[lo]) / (arcs_out[hi] - arcs_out[lo] or 1.0)
            return lengths_out[lo] + frac * (lengths_out[hi] - lengths_out[lo])
        targets_s = [angle_to_arc(item[0]) for item in clusters_list]
        widths_s = [outer_slot_w] * n_out
        relaxed_s = _relax_circular_arc_positions(targets_s, widths_s, perim)
        for (mean_a, rec, group), s_val in zip(clusters_list, relaxed_s):
            angle = angle_on(arcs_out, lengths_out, s_val / (perim or 1.0))
            point = (center[0] + outer_rx * math.sin(angle), center[1] - outer_ry * math.cos(angle))
            site_keys = [sites[k]["key"] for k in group]
            pairs = [r for sk in site_keys for r in by_site[sk] if r["receptorFragment"] == rec]
            # Aim receptor toward mean of its inner ligand contact positions.
            lpts = [_mean(r["ligand_ids"], ligands[r["ligandFragment"]]["positions"]) for r in pairs]
            aim_x = sum(p[0] for p in lpts) / len(lpts) - point[0]
            aim_y = sum(p[1] for p in lpts) / len(lpts) - point[1]
            c_targets = [(rid, lpt) for r, lpt in zip(pairs, lpts) for rid in r["receptor_ids"]]
            occ = ("receptor:" + site_keys[0] + "~" + rec if len(site_keys) == 1
                   else "receptor:" + "+".join(site_keys) + "~" + rec)
            rec_node = _new_fragment(
                rec, fragments[rec], point,
                (point[0] - outer_width / 2, point[1] - 56, outer_width, 112),
                (aim_x, aim_y),
                list(dict.fromkeys(i for r in pairs for i in r["receptor_ids"])),
                occ, "receptor",
                compact_backbone=compact_receptors,
                contact_targets=c_targets,
            )
            for sk in site_keys:
                receptors[(sk, rec)] = rec_node
            nodes.append(rec_node)
    return (nodes, ligands, receptors, core, center, core_width, index_columns,
            index_rows, index_height, site_extra, trace_y, narrow)


def _relax_circular_arc_positions(targets, widths, perimeter):
    """Exact deterministic 1D circular cluster-merging relaxation with minimum gaps.

    Minimizes sum((s_i - targets[i])^2) subject to circular spacing >= (w_i + w_{i+1})/2.
    ``targets`` must be in non-decreasing order in [0, perimeter).
    """
    n = len(targets)
    if n == 0:
        return []
    if n == 1:
        return [targets[0] % perimeter]
    total_w = sum(widths)
    scale = (perimeter * 0.98 / total_w) if total_w > perimeter * 0.98 else 1.0
    ws = [w * scale for w in widths]
    # Each cluster is [members_indices, offsets_from_first, target_anchor_unwrapped]
    # Use unwrapped monotonic ordering; wrap-around handled by testing the seam.
    clusters = []
    for i in range(n):
        clusters.append({"ids": [i], "offs": [0.0], "end_w": ws[i] * 0.5, "start_w": ws[i] * 0.5,
                         "anchor": targets[i]})

    def recenter(cluster):
        ids = cluster["ids"]
        offs = cluster["offs"]
        # Unwrap target values monotonically forward along the cluster so full-circle
        # clusters never wrap backwards by half a perimeter.
        prev_t = targets[ids[0]]
        vals = [prev_t - offs[0]]
        for idx, off in zip(ids[1:], offs[1:]):
            t = targets[idx]
            while t < prev_t - 1e-9:
                t += perimeter
            prev_t = t
            vals.append(t - off)
        cluster["anchor"] = sum(vals) / len(vals)

    def gap_between(c1, c2, wrap=False):
        span1 = c1["offs"][-1] + c1["end_w"]
        req = span1 + c2["start_w"]
        diff = c2["anchor"] - c1["anchor"]
        if wrap:
            diff += perimeter
        return diff - req

    for _ in range(n * 2 + 4):
        merged = False
        if len(clusters) == 1:
            break
        for i in range(len(clusters)):
            nxt = (i + 1) % len(clusters)
            wrap = (nxt == 0)
            if gap_between(clusters[i], clusters[nxt], wrap=wrap) < -1e-7:
                c1, c2 = clusters[i], clusters[nxt]
                shift = c1["offs"][-1] + c1["end_w"] + c2["start_w"]
                combined = {
                    "ids": c1["ids"] + c2["ids"],
                    "offs": c1["offs"] + [shift + o for o in c2["offs"]],
                    "start_w": c1["start_w"],
                    "end_w": c2["end_w"],
                    "anchor": c1["anchor"],
                }
                recenter(combined)
                if wrap:
                    clusters[0] = combined
                    clusters.pop(i)
                else:
                    clusters[i] = combined
                    clusters.pop(nxt)
                merged = True
                break
        if not merged:
            break

    result = [0.0] * n
    for c in clusters:
        for idx, off in zip(c["ids"], c["offs"]):
            result[idx] = (c["anchor"] + off) % perimeter
    return result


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
    with _fragment_memo_scope():
        return _peptide_assignments_impl(model, width, height)


def _peptide_assignments_impl(model, width, height):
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
            eps = _EPS
            n_paths = len(paths)
            aabbs = [
                (a[0] if a[0] < b[0] else b[0], a[1] if a[1] < b[1] else b[1],
                 b[0] if b[0] > a[0] else a[0], b[1] if b[1] > a[1] else a[1])
                for a, b in paths
            ]
            cross_total = 0
            for i in range(n_paths):
                ax0, ay0, ax1, ay1 = aabbs[i]
                ai = paths[i]
                for j in range(i + 1, n_paths):
                    bx0, by0, bx1, by1 = aabbs[j]
                    if ax1 + eps < bx0 or bx1 + eps < ax0 or ay1 + eps < by0 or by1 + eps < ay0:
                        continue
                    cross_total += crossings(ai, paths[j])
            value = (cross_total, sum(math.dist(a, b) for a, b in paths))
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



def _contact_label_size(row):
    """Return compact rectangular (width, height, radius) matching the rendered distance pill."""
    if row.get("type") == "water_bridge":
        geom = row.get("geometry") or {}
        try:
            a = float(geom["leg_a"]["distance"])
            b = float(geom["leg_b"]["distance"])
            if math.isfinite(a) and math.isfinite(b) and a >= 0 and b >= 0:
                return 92.0, 20.0, 10.0
        except (KeyError, TypeError, ValueError):
            pass
        return 44.0, 20.0, 10.0
    try:
        dist = float(row.get("distance", 0.0))
        if math.isfinite(dist) and dist >= 10.0:
            return 52.0, 20.0, 10.0
    except (TypeError, ValueError):
        pass
    return 46.0, 20.0, 10.0


def _point_along_path(points, fraction):
    """Return exact interpolated (x, y) at arc-length fraction t in [0, 1]."""
    if len(points) == 1:
        return tuple(points[0])
    lengths = [0.0]
    for a, b in zip(points, points[1:]):
        lengths.append(lengths[-1] + math.dist(a, b))
    total = lengths[-1]
    if total <= 1e-12:
        return tuple(points[0])
    target = max(0.0, min(1.0, float(fraction))) * total
    hi = min(len(lengths) - 1, max(1, bisect.bisect_left(lengths, target)))
    lo = hi - 1
    seg = lengths[hi] - lengths[lo]
    local_t = (target - lengths[lo]) / seg if seg > 1e-12 else 0.0
    a, b = points[lo], points[hi]
    return (a[0] + (b[0] - a[0]) * local_t, a[1] + (b[1] - a[1]) * local_t)


def _symmetric_micro_arc(start, end, arch_height):
    """Build a 5-point parabolic micro-arc polyline with exact endpoints."""
    if abs(arch_height) < 1e-6:
        return [tuple(start), tuple(end)]
    dx, dy = end[0] - start[0], end[1] - start[1]
    length = math.hypot(dx, dy)
    if length < 1e-6:
        return [tuple(start), tuple(end)]
    nx, ny = -dy / length, dx / length
    pts = [tuple(start)]
    for t in (0.25, 0.5, 0.75):
        off = 4.0 * t * (1.0 - t) * arch_height
        pts.append((start[0] + dx * t + nx * off, start[1] + dy * t + ny * off))
    pts.append(tuple(end))
    return pts


def _path_hits_boxes(path, boxes):
    return sum(_segment_box(a, b, box) for a, b in zip(path, path[1:]) for box in boxes)


def _path_inside(path, width, height, pad=4.0):
    return all(pad <= p[0] <= width - pad and pad <= p[1] <= height - pad for p in path)


def _min_segment_separation(a1, a2, b1, b2):
    """Approximate separation between two segments at their midpoints and endpoints."""
    def pt_seg(p, u, v):
        vx, vy = v[0] - u[0], v[1] - u[1]
        t = max(0.0, min(1.0, ((p[0] - u[0]) * vx + (p[1] - u[1]) * vy) / (vx * vx + vy * vy or 1.0)))
        return math.hypot(p[0] - u[0] - t * vx, p[1] - u[1] - t * vy)
    ma = ((a1[0] + a2[0]) * 0.5, (a1[1] + a2[1]) * 0.5)
    mb = ((b1[0] + b2[0]) * 0.5, (b1[1] + b2[1]) * 0.5)
    return min(pt_seg(ma, b1, b2), pt_seg(mb, a1, a2))


def _route_and_label_contacts(rows, pair_lookup, nodes, width, height, *, core=None):
    """Decoupled straight/micro-arc routing followed by continuous 1D sliding labels.

    Paths are determined strictly by geometry and obstacles (straight first,
    symmetric 5-point micro-arcs for multi-contact bundles, controlled visibility
    detour only when blocked). Labels then slide along the fixed path; short
    paths keep their straight line and place the label beside it with a short
    thin leader rather than bending the interaction line.
    """
    if not rows:
        return [], dict(
            crossings_before=0, shared_segments_before=0, shared_length_before=0.0,
            crossings_after=0, shared_segments_after=0, shared_length_after=0.0,
            routes_improved=0, route_obstacles_before=0, route_obstacles_after=0,
            route_obstacles=0, number_anchors_improved=0, straight_number_anchors=0,
            routes_simplified=0, final_routes_repaired=0,
        )

    # Step 1: Group contacts by fragment-occurrence pair and build initial paths.
    groups = defaultdict(list)
    pair_meta = []
    for idx, row in enumerate(rows):
        lig, rec = pair_lookup(row)
        start, end = _endpoints(row, lig, rec)
        fixed_avoid = ([core] if core else []) + [
            b for n in nodes for b in (
                [n["title"]["bounds"]] if (n is lig or n is rec)
                else [n["bounds"], n["title"]["bounds"]]
            )
        ]
        gkey = (lig.get("occurrence", lig["key"]), rec.get("occurrence", rec["key"]))
        pair_meta.append((row, lig, rec, start, end, fixed_avoid, gkey))
        groups[gkey].append(idx)

    paths = [None] * len(rows)
    preferred_t = [0.5] * len(rows)

    for gkey, members in groups.items():
        if len(members) == 1:
            i = members[0]
            _row, _lig, _rec, start, end, fixed_avoid, _ = pair_meta[i]
            if not _path_hits_boxes([start, end], fixed_avoid):
                paths[i] = [start, end]
            else:
                paths[i] = _clean(_route(start, end, fixed_avoid, width, height))
            preferred_t[i] = 0.5
            continue

        # Multi-contact same-pair bundle: check if straight segments are already clear and separated.
        raw_straight = [[pair_meta[i][3], pair_meta[i][4]] for i in members]
        straight_clear = all(
            not _path_hits_boxes(seg, pair_meta[i][5])
            for i, seg in zip(members, raw_straight)
        )
        straight_clean = straight_clear and all(
            pair_metrics(a, b)[:2] == (0, 0) and _min_segment_separation(a[0], a[1], b[0], b[1]) >= 22.0
            for idx_a, a in enumerate(raw_straight) for b in raw_straight[idx_a + 1:]
        )
        if straight_clean:
            for rank, i in enumerate(members):
                paths[i] = [pair_meta[i][3], pair_meta[i][4]]
                preferred_t[i] = 0.5 if len(members) <= 2 else (0.36 + 0.28 * (rank / max(1, len(members) - 1)))
            continue

        # Construct symmetric micro-arc bundle ordered by endpoint normal projection to avoid crossings.
        mean_s = (sum(pair_meta[i][3][0] for i in members) / len(members),
                  sum(pair_meta[i][3][1] for i in members) / len(members))
        mean_e = (sum(pair_meta[i][4][0] for i in members) / len(members),
                  sum(pair_meta[i][4][1] for i in members) / len(members))
        cdx, cdy = mean_e[0] - mean_s[0], mean_e[1] - mean_s[1]
        clen = math.hypot(cdx, cdy) or 1.0
        nx, ny = -cdy / clen, cdx / clen

        def member_order(i):
            s, e = pair_meta[i][3], pair_meta[i][4]
            proj = ((s[0] - mean_s[0]) + (e[0] - mean_e[0])) * nx + ((s[1] - mean_s[1]) + (e[1] - mean_e[1])) * ny
            return (round(proj, 5), pair_meta[i][0]["index"])

        ordered = sorted(members, key=member_order)
        k = len(ordered)
        if k == 2:
            arch_val = min(14.0, max(9.0, clen * 0.12))
            arches = (-arch_val, arch_val)
            t_prefs = (0.40, 0.60)
        elif k == 3:
            arch_val = min(18.0, max(12.0, clen * 0.14))
            arches = (-arch_val, 0.0, arch_val)
            t_prefs = (0.36, 0.50, 0.64)
        else:
            step = min(13.0, max(6.5, 130.0 / max(1, k - 1)))
            arches = tuple((j - (k - 1) * 0.5) * step for j in range(k))
            t_prefs = tuple(0.28 + 0.44 * ((j % 3) / 2.0) for j in range(k))

        for i, h, t0 in zip(ordered, arches, t_prefs):
            _row, _lig, _rec, start, end, fixed_avoid, _ = pair_meta[i]
            preferred_t[i] = t0
            chosen = None
            trials = [h] if abs(h) < 1e-6 else [h, h * 0.7, h * 0.45, -h * 0.7, 0.0]
            for h_try in trials:
                cand = _symmetric_micro_arc(start, end, h_try)
                if _path_inside(cand, width, height, 4.0) and not _path_hits_boxes(cand, fixed_avoid):
                    chosen = cand
                    break
            if chosen is None:
                chosen = _clean(_route(start, end, fixed_avoid, width, height))
            paths[i] = chosen

    before_metrics = route_metrics(paths)
    obstacles_before = sum(_path_hits_boxes(paths[i], pair_meta[i][5]) for i in range(len(rows)))

    # Step 2: Path-only cleanup for cross-pair coincident stems and removable crossings.
    routes_improved = 0
    if before_metrics["shared_segments"] > 0 or before_metrics["crossings"] > 0:
        for _pass in range(2):
            _layout_checkpoint()
            changed = False
            for i in range(len(rows)):
                others = paths[:i] + paths[i + 1:]
                fixed_avoid = pair_meta[i][5]
                cur = paths[i]
                cur_hits = _path_hits_boxes(cur, fixed_avoid)
                cur_pairs = [pair_metrics(cur, o) for o in others]
                cur_cross = sum(p[0] for p in cur_pairs)
                cur_shared = sum(p[1] for p in cur_pairs)
                cur_slen = sum(p[2] for p in cur_pairs)
                if cur_hits == 0 and cur_cross == 0 and cur_shared == 0:
                    continue
                start, end = cur[0], cur[-1]
                dx, dy = end[0] - start[0], end[1] - start[1]
                slen = math.hypot(dx, dy) or 1.0
                nx, ny = -dy / slen, dx / slen
                cur_len = sum(math.dist(a, b) for a, b in zip(cur, cur[1:]))
                best = cur
                best_key = (cur_hits, cur_cross, cur_shared, round(cur_slen, 5), cur_len + 12.0 * path_bends(cur))
                candidates = []
                for arch in (10.0, -10.0, 18.0, -18.0, 28.0, -28.0):
                    candidates.append(_symmetric_micro_arc(start, end, arch))
                if cur_shared > 0 and len(cur) >= 3:
                    for k_idx in range(1, len(cur) - 1):
                        pk = cur[k_idx]
                        for sx, sy in ((8.0, 0.0), (-8.0, 0.0), (0.0, 8.0), (0.0, -8.0),
                                       (12.0, 12.0), (-12.0, 12.0), (12.0, -12.0), (-12.0, -12.0)):
                            shifted = list(cur)
                            shifted[k_idx] = (pk[0] + sx, pk[1] + sy)
                            candidates.append(shifted)
                if cur_cross > 0:
                    for obs in fixed_avoid:
                        if _segment_box(start, end, obs):
                            ox, oy, ow, oh = obs
                            for corner in ((ox - 10.0, oy - 10.0), (ox + ow + 10.0, oy - 10.0),
                                           (ox + ow + 10.0, oy + oh + 10.0), (ox - 10.0, oy + oh + 10.0)):
                                candidates.append([start, corner, end])
                    conflicting = [o for o, pm in zip(others, cur_pairs) if pm[0] > 0]
                    near = sorted({tuple(p) for o in conflicting for p in o},
                                  key=lambda p: (math.dist(p, start) + math.dist(p, end), p))[:6]
                    for p in near:
                        for amt in (16.0, -16.0, 32.0, -32.0):
                            mid = (p[0] + nx * amt, p[1] + ny * amt)
                            candidates.append([start, mid, end])
                for cand in candidates:
                    if not _path_inside(cand, width, height, 4.0):
                        continue
                    clen_c = sum(math.dist(a, b) for a, b in zip(cand, cand[1:]))
                    if clen_c > cur_len * 1.28 + 24.0:
                        continue
                    chits = _path_hits_boxes(cand, fixed_avoid)
                    if chits > cur_hits:
                        continue
                    cpairs = [pair_metrics(cand, o) for o in others]
                    ccross = sum(p[0] for p in cpairs)
                    if ccross > cur_cross:
                        continue
                    cshared = sum(p[1] for p in cpairs)
                    cslen = sum(p[2] for p in cpairs)
                    ckey = (chits, ccross, cshared, round(cslen, 5), clen_c + 12.0 * path_bends(cand))
                    if ckey < best_key:
                        best, best_key = cand, ckey
                if best is not cur:
                    paths[i] = best
                    routes_improved += 1
                    changed = True
            if not changed:
                break

    # Step 3: Continuous 1D sliding label placement along fixed paths, with short-leader fallback.
    reserves = ([core] if core else []) + [b for n in nodes for b in (n["bounds"], n["title"]["bounds"])]
    label_sizes = [_contact_label_size(pair_meta[i][0]) for i in range(len(rows))]
    fractions_grid = [0.16 + 0.02 * step for step in range(35)]  # 0.16 .. 0.84
    path_aabbs = [_path_aabb(p) for p in paths]

    def box_clears_static(box, own_idx):
        if not _inside(box, width, height, 4.0):
            return False
        if any(_overlap(box, b, 3.0) for b in reserves):
            return False
        bx0, by0, bw, bh = box
        bx1, by1 = bx0 + bw, by0 + bh
        for j, pth in enumerate(paths):
            if j == own_idx:
                continue
            pa = path_aabbs[j]
            if pa is not None and (pa[2] < bx0 or pa[0] > bx1 or pa[3] < by0 or pa[1] > by1):
                continue
            if any(_segment_box(a, b, box) for a, b in zip(pth, pth[1:])):
                return False
        return True

    on_path_candidates = []
    for i in range(len(rows)):
        bw, bh, _rad = label_sizes[i]
        t0 = preferred_t[i]
        pts = []
        for frac in sorted(fractions_grid, key=lambda t: (abs(t - t0), t)):
            p = _point_along_path(paths[i], frac)
            box = (p[0] - bw * 0.5, p[1] - bh * 0.5, bw, bh)
            if box_clears_static(box, i):
                pts.append((abs(frac - t0), p, box))
        on_path_candidates.append(pts)

    order = sorted(range(len(rows)), key=lambda i: (len(on_path_candidates[i]), pair_meta[i][0]["index"]))
    placed_boxes = []
    placed_leaders = []
    placed_leader_aabbs = []
    contacts = [None] * len(rows)

    def box_clears_dynamic(box, pad=3.0):
        if any(_overlap(box, b, pad) for b in placed_boxes):
            return False
        bx0, by0, bw, bh = box
        bx1, by1 = bx0 + bw, by0 + bh
        for ldr, la in zip(placed_leaders, placed_leader_aabbs):
            if la is not None and (la[2] < bx0 or la[0] > bx1 or la[3] < by0 or la[1] > by1):
                continue
            if any(_segment_box(a, b, box) for a, b in zip(ldr, ldr[1:])):
                return False
        return True

    compass = [(math.cos(a * math.pi / 4.0), math.sin(a * math.pi / 4.0)) for a in range(8)]

    for i in order:
        _layout_checkpoint()
        row = pair_meta[i][0]
        pth = paths[i]
        bw, bh, rad = label_sizes[i]
        chosen = None
        for _cost, pt, box in on_path_candidates[i]:
            if box_clears_dynamic(box, 3.0):
                chosen = (pt, box, None)
                break

        if chosen is None:
            # Keep the interaction line untouched; place label beside it with a short thin leader.
            start, end = pth[0], pth[-1]
            dx, dy = end[0] - start[0], end[1] - start[1]
            slen = math.hypot(dx, dy) or 1.0
            nx, ny = -dy / slen, dx / slen
            directions = [(nx, ny), (-nx, -ny)] + compass
            anchor_fracs = (0.5, 0.42, 0.58, 0.34, 0.66, 0.25, 0.75)
            anchors = [_point_along_path(pth, f) for f in anchor_fracs]
            leader_avoid = reserves + placed_boxes

            def try_leader(anchor, pt, box, strict_cross=True):
                if not box_clears_static(box, i) or not box_clears_dynamic(box, 3.0):
                    return None
                seg = [anchor, pt]
                if not any(_segment_box(anchor, pt, b) for b in leader_avoid):
                    ldr = seg
                else:
                    ldr = _route(anchor, pt, leader_avoid, width, height)
                    if any(_segment_box(a, b, obs) for a, b in zip(ldr, ldr[1:]) for obs in leader_avoid):
                        if strict_cross:
                            return None
                        ldr = seg
                ldr_len = sum(math.dist(a, b) for a, b in zip(ldr, ldr[1:]))
                if strict_cross and ldr_len > 78.0:
                    return None
                if strict_cross:
                    for j, opth in enumerate(paths):
                        if j != i and any(pair_metrics(ldr, opth)[:2]):
                            return None
                    for oldr in placed_leaders:
                        if any(pair_metrics(ldr, oldr)[:2]):
                            return None
                return (ldr_len, pt, box, ldr)

            proposals = []
            for dist_off in (18.0, 24.0, 30.0, 38.0, 48.0, 60.0):
                for a_idx, anchor in enumerate(anchors):
                    for ux, uy in directions:
                        pt = (anchor[0] + ux * dist_off, anchor[1] + uy * dist_off)
                        box = (pt[0] - bw * 0.5, pt[1] - bh * 0.5, bw, bh)
                        res = try_leader(anchor, pt, box, strict_cross=True)
                        if res is not None:
                            proposals.append((res[0] + a_idx * 1.5, res[1], res[2], res[3]))
                if proposals:
                    break
            if proposals:
                _, pt, box, ldr = min(proposals, key=lambda item: item[0])
                chosen = (pt, box, ldr)

        if chosen is None:
            # Relaxed nearby search (strictly zero overlap for box and zero route hits on box).
            mid = _point_along_path(pth, 0.5)
            fallback_hits = []
            for radius in range(24, 180, 14):
                for step in range(16):
                    ang = step * math.tau / 16.0
                    pt = (mid[0] + radius * math.cos(ang), mid[1] + radius * math.sin(ang))
                    box = (pt[0] - bw * 0.5, pt[1] - bh * 0.5, bw, bh)
                    if box_clears_static(box, i) and box_clears_dynamic(box, 3.0):
                        fallback_hits.append((math.dist(pt, mid), pt, box, [mid, pt]))
                if fallback_hits:
                    break
            if not fallback_hits:
                step_x = max(24, int(bw + 6))
                step_y = max(22, int(bh + 6))
                for y in range(26, max(27, int(height) - 26), step_y):
                    for x in range(26, max(27, int(width) - 26), step_x):
                        pt = (float(x), float(y))
                        box = (pt[0] - bw * 0.5, pt[1] - bh * 0.5, bw, bh)
                        if box_clears_static(box, i) and box_clears_dynamic(box, 3.0):
                            fallback_hits.append((math.dist(pt, mid), pt, box, [mid, pt]))
            if not fallback_hits:
                raise _NoSpace("全部接触编号需要更大的画布。")
            _, pt, box, ldr = min(fallback_hits, key=lambda item: item[0])
            chosen = (pt, box, ldr)

        pt, box, ldr = chosen
        placed_boxes.append(box)
        if ldr is not None:
            placed_leaders.append(ldr)
            placed_leader_aabbs.append(_path_aabb(ldr))
        entry = dict(
            index=row["index"], number=_number(row), row=row,
            points=pth, label=pt, label_bounds=box, radius=rad,
            water_bridge=row.get("type") == "water_bridge",
        )
        if ldr is not None:
            entry["number_offset"] = True
            entry["number_leader"] = ldr
        contacts[i] = entry

    final_metrics = route_metrics(contacts)
    final_avoids = [
        pair_meta[i][5] + [contacts[j]["label_bounds"] for j in range(len(contacts)) if j != i]
        for i in range(len(contacts))
    ]
    hits = sum(_path_hits_boxes(c["points"], av) for c, av in zip(contacts, final_avoids))
    if hits > 0:
        raise _NoSpace("接触连线需要更大的排布空间。")
    routing = dict(
        crossings_before=before_metrics["crossings"],
        shared_segments_before=before_metrics["shared_segments"],
        shared_length_before=before_metrics["shared_length"],
        crossings_after=final_metrics["crossings"],
        shared_segments_after=final_metrics["shared_segments"],
        shared_length_after=final_metrics["shared_length"],
        routes_improved=routes_improved,
        route_obstacles_before=obstacles_before,
        route_obstacles_after=hits,
        route_obstacles=hits,
        number_anchors_improved=0,
        straight_number_anchors=sum(1 for c in contacts if path_bends(c["points"]) == 0),
        routes_simplified=0,
        final_routes_repaired=0,
    )
    return contacts, routing


def _radial_compact_nodes(movable_nodes, anchor_for, all_nodes, core, width, height, pairs, *,
                          with_titles=False, pad=12.0, core_pad=None, min_contact_dist=56.0):
    """Deterministically pull peripheral nodes inward toward their contact anchors.

    Preserves zero overlaps, non-increasing crossings, minimum contact line
    length for clean label readability, and (when ``with_titles=True``) strict
    outward/inward title facing and local title adjacency for all nodes.
    """
    if not movable_nodes:
        return 0
    eff_core_pad = pad if core_pad is None else float(core_pad)
    moved_count = 0
    by_node = defaultdict(list)
    for idx, pair in enumerate(pairs):
        by_node[id(pair[1])].append(idx)
        by_node[id(pair[2])].append(idx)

    ordered = sorted(
        movable_nodes,
        key=lambda n: (math.dist(n["center"], anchor_for(n)), n.get("occurrence", n["key"])),
    )

    orig_ports = [_endpoints(*p) for p in pairs]
    port_aabbs = [_path_aabb(pt) for pt in orig_ports]
    eps = _EPS

    def _pair_cross_sum(indices_a, ports_a, aabbs_a, indices_b, ports_b, aabbs_b):
        total = 0
        for pos_a, idx_a in enumerate(indices_a):
            pa = ports_a[pos_a]
            aa = aabbs_a[pos_a]
            if aa is None:
                continue
            ax0, ay0, ax1, ay1 = aa
            for pos_b, idx_b in enumerate(indices_b):
                ab = aabbs_b[pos_b]
                if ab is None or ax1 + eps < ab[0] or ab[2] + eps < ax0 or ay1 + eps < ab[1] or ab[3] + eps < ay0:
                    continue
                pb = ports_b[pos_b]
                total += (pair_metrics(pa, pb) if idx_a < idx_b else pair_metrics(pb, pa))[0]
        return total

    def _self_cross_sum(indices, ports, aabbs):
        total = 0
        m = len(indices)
        for i in range(m):
            aa = aabbs[i]
            if aa is None:
                continue
            pa = ports[i]
            idx_a = indices[i]
            ax0, ay0, ax1, ay1 = aa
            for j in range(i + 1, m):
                ab = aabbs[j]
                if ab is None or ax1 + eps < ab[0] or ab[2] + eps < ax0 or ay1 + eps < ab[1] or ab[3] + eps < ay0:
                    continue
                pb = ports[j]
                total += (pair_metrics(pa, pb) if idx_a < indices[j] else pair_metrics(pb, pa))[0]
        return total

    for node in ordered:
        _layout_checkpoint()
        anchor = anchor_for(node)
        dx0 = anchor[0] - node["center"][0]
        dy0 = anchor[1] - node["center"][1]
        dist0 = math.hypot(dx0, dy0)
        if dist0 < 8.0:
            continue
        ux, uy = dx0 / dist0, dy0 / dist0
        own_indices = by_node.get(id(node), ())
        own_set = set(own_indices)
        other_indices = [idx for idx in range(len(pairs)) if idx not in own_set]
        own_orig_ports = [orig_ports[idx] for idx in own_indices]
        own_orig_aabbs = [port_aabbs[idx] for idx in own_indices]
        other_ports = [orig_ports[idx] for idx in other_indices]
        other_aabbs = [port_aabbs[idx] for idx in other_indices]
        base_own_cross = (
            _self_cross_sum(own_indices, own_orig_ports, own_orig_aabbs)
            + _pair_cross_sum(own_indices, own_orig_ports, own_orig_aabbs, other_indices, other_ports, other_aabbs)
        )
        own_pairs = [pairs[idx] for idx in own_indices]
        own_orig_dists = [math.dist(*pt) for pt in own_orig_ports]
        other_nodes = [o for o in all_nodes if o is not node]
        other_bodies = [o["bounds"] for o in other_nodes]
        other_titles = [o["title"]["bounds"] for o in other_nodes] if with_titles else []
        nearby_specs = []
        if with_titles:
            node_pos = all_nodes.index(node)
            for o in other_nodes:
                if "layout_center" in o["title"] and math.dist(o["center"], node["center"]) < 260.0:
                    obs_list = [x["bounds"] for x in all_nodes if x is not o]
                    o_pos = all_nodes.index(o)
                    slot_idx = node_pos if node_pos < o_pos else node_pos - 1
                    nearby_specs.append((o["bounds"], o["title"]["bounds"], obs_list, slot_idx))

        def can_move(step):
            dx, dy = ux * step, uy * step
            b = node["bounds"]
            nb = (b[0] + dx, b[1] + dy, b[2], b[3])
            if not _inside(nb, width, height, 6.0):
                return False
            if core and _overlap(nb, core, eff_core_pad):
                return False
            if any(_overlap(nb, ob, pad) for ob in other_bodies):
                return False
            if with_titles:
                tb = node["title"]["bounds"]
                nt = (tb[0] + dx, tb[1] + dy, tb[2], tb[3])
                if not _inside(nt, width, height, 4.0):
                    return False
                if core and _overlap(nt, core, eff_core_pad):
                    return False
                if any(_overlap(nt, ob, pad) for ob in other_bodies):
                    return False
                if any(_overlap(nt, ot, pad) for ot in other_titles):
                    return False
                if any(_overlap(nb, ot, pad) for ot in other_titles):
                    return False
                lc = node["title"].get("layout_center")
                if lc is not None:
                    pred = title_is_inward if node["title"].get("placement") == "inward" else title_is_outward
                    if not pred(nb, nt, lc):
                        return False
                    if not title_is_adjacent(nb, nt, other_bodies):
                        return False
                for ob_b, ob_t, obs_list, slot_idx in nearby_specs:
                    old_b = obs_list[slot_idx]
                    obs_list[slot_idx] = nb
                    ok = title_is_adjacent(ob_b, ob_t, obs_list)
                    obs_list[slot_idx] = old_b
                    if not ok:
                        return False
            # Ensure contacts attached to this node keep clear length and do not create new crossings.
            moved_own = []
            moved_aabbs = []
            for pair, (s, e), orig_d in zip(own_pairs, own_orig_ports, own_orig_dists):
                if pair[1] is node:
                    s = (s[0] + dx, s[1] + dy)
                if pair[2] is node:
                    e = (e[0] + dx, e[1] + dy)
                d_new = math.dist(s, e)
                if d_new < min(min_contact_dist, orig_d - 0.5):
                    return False
                if core and _segment_box(s, e, core):
                    return False
                for o in other_nodes:
                    if o is pair[1] or o is pair[2]:
                        continue
                    if _segment_box(s, e, o["bounds"]):
                        return False
                moved_own.append((s, e))
                moved_aabbs.append(_path_aabb((s, e)))
            new_own_cross = (
                _self_cross_sum(own_indices, moved_own, moved_aabbs)
                + _pair_cross_sum(own_indices, moved_own, moved_aabbs, other_indices, other_ports, other_aabbs)
            )
            if new_own_cross > base_own_cross:
                return False
            return True

        # Binary search maximum valid inward pull.
        lo, hi = 0.0, max(0.0, dist0 - 24.0)
        if not can_move(6.0):
            continue
        lo = 6.0
        for _ in range(10):
            mid = (lo + hi) * 0.5
            if can_move(mid):
                lo = mid
            else:
                hi = mid
        if lo >= 2.0:
            mdx, mdy = ux * lo, uy * lo
            _move(node, mdx, mdy)
            moved_count += 1
            for idx in own_indices:
                pair = pairs[idx]
                s, e = orig_ports[idx]
                if pair[1] is node:
                    s = (s[0] + mdx, s[1] + mdy)
                if pair[2] is node:
                    e = (e[0] + mdx, e[1] + mdy)
                orig_ports[idx] = (s, e)
                port_aabbs[idx] = _path_aabb((s, e))
    return moved_count


def _translate_plan_elements(dx, dy, nodes, contacts, *, core=None, trace=None, trace_labels=None, notes=None):
    """Rigidly shift all diagram primitives (including title layout_center) by (dx, dy)."""
    if abs(dx) < 1e-9 and abs(dy) < 1e-9:
        return core
    for node in nodes:
        _move(node, dx, dy)
        lc = node.get("title", {}).get("layout_center")
        if lc is not None:
            node["title"]["layout_center"] = (lc[0] + dx, lc[1] + dy)
    for c in contacts:
        c["points"] = [(p[0] + dx, p[1] + dy) for p in c["points"]]
        c["label"] = (c["label"][0] + dx, c["label"][1] + dy)
        lb = c["label_bounds"]
        c["label_bounds"] = (lb[0] + dx, lb[1] + dy, lb[2], lb[3])
        if c.get("number_leader"):
            c["number_leader"] = [(p[0] + dx, p[1] + dy) for p in c["number_leader"]]
    if trace:
        for item in trace:
            p = item["point"]
            item["point"] = (p[0] + dx, p[1] + dy)
    if trace_labels:
        for item in trace_labels:
            p = item["point"]
            item["point"] = (p[0] + dx, p[1] + dy)
            if "from" in item:
                fp = item["from"]
                item["from"] = (fp[0] + dx, fp[1] + dy)
    if notes:
        for item in notes:
            p = item["point"]
            item["point"] = (p[0] + dx, p[1] + dy)
    if core is not None:
        return (core[0] + dx, core[1] + dy, core[2], core[3])
    return None


def _content_bbox(nodes, contacts, *, core=None, trace=None, trace_labels=None, notes=None):
    """Compute tight bounding box (min_x, min_y, max_x, max_y) of all visual elements."""
    xs, ys = [], []
    def add_box(b):
        xs.extend((b[0], b[0] + b[2]))
        ys.extend((b[1], b[1] + b[3]))
    for node in nodes:
        add_box(node["bounds"])
        add_box(node["title"]["bounds"])
    for c in contacts:
        add_box(c["label_bounds"])
        for p in c["points"]:
            xs.append(p[0]); ys.append(p[1])
        for p in c.get("number_leader") or ():
            xs.append(p[0]); ys.append(p[1])
    if core is not None:
        add_box(core)
    for item in trace or ():
        xs.append(item["point"][0]); ys.append(item["point"][1])
    for item in trace_labels or ():
        px, py = item["point"]
        xs.extend((px - 14.0, px + 14.0))
        ys.extend((py - 14.0, py + 6.0))
    for item in notes or ():
        px, py = item["point"]
        xs.append(px); ys.extend((py - 14.0, py + 6.0))
    if not xs:
        return 0.0, 0.0, 0.0, 0.0
    return min(xs), min(ys), max(xs), max(ys)


def _overview(model, width, height, placement=None, *,
              compact_receptors=False, consolidate_receptors=False, show_index=True):
    rows = model["rows"]
    (nodes, ligands, receptors, core, center, core_width, index_columns,
     index_rows, index_height, site_extra, trace_y, narrow) = _peptide_geometry(
         model, width, height, placement,
         compact_receptors=compact_receptors,
         consolidate_receptors=consolidate_receptors,
         show_index=show_index)
    _resolve_nodes(nodes, core, width, height)
    pairs = [(row, ligands[row["ligandFragment"]],
              receptors[(row["ligandFragment"], row["receptorFragment"])]) for row in rows]
    _open_short_contact_gaps(nodes, pairs, core, width, height)
    _place_titles(nodes, core, width, height, center=center, inward_roles=("ligand",), soft_paths=[
        _endpoints(*pair) for pair in pairs])

    # Post-title radial compaction on outer receptors toward their inner peptide anchors.
    outer_nodes = [n for n in nodes if n.get("role") == "receptor"]
    by_rec = defaultdict(list)
    for row, lig, rec in pairs:
        by_rec[id(rec)].append(_endpoints(row, lig, rec)[0])
    _radial_compact_nodes(
        outer_nodes,
        lambda n: (sum(p[0] for p in by_rec[id(n)]) / len(by_rec[id(n)]),
                   sum(p[1] for p in by_rec[id(n)]) / len(by_rec[id(n)])) if by_rec[id(n)] else center,
        nodes, core, width, height, pairs,
        with_titles=True, pad=10.0, min_contact_dist=54.0,
    )

    contacts, routing = _route_and_label_contacts(
        rows,
        lambda row: (ligands[row["ligandFragment"]], receptors[(row["ligandFragment"], row["receptorFragment"])]),
        nodes, width, height, core=core,
    )
    trace = _project_trace(model, (center[0]-(core_width-32)/2, trace_y-50, core_width-32, 100))
    labels = _trace_labels(model, trace, center[0], trace_y, core_width)
    notes = [dict(text="主链 Cα 投影 · {} 位点".format(len(trace)) if trace else "缺少 Cα 轮廓",
                  point=(center[0], trace_y-76-site_extra), anchor="middle")]

    # Tight adaptive canvas cropping and recentering (preserving layout_center & uniform trace scale).
    min_x, min_y, max_x, max_y = _content_bbox(nodes, contacts, core=core, trace=trace,
                                               trace_labels=labels, notes=notes)
    margin = 30.0
    content_w = max_x - min_x
    content_h = max_y - min_y
    final_width = max(620.0, math.ceil(content_w + 2.0 * margin))
    body_height = math.ceil(content_h + 2.0 * margin)
    shift_x = (final_width - content_w) * 0.5 - min_x
    shift_y = margin - min_y
    core = _translate_plan_elements(shift_x, shift_y, nodes, contacts, core=core,
                                    trace=trace, trace_labels=labels, notes=notes)
    for c in contacts:
        row = c["row"]
        start, end = _endpoints(row, ligands[row["ligandFragment"]],
                                receptors[(row["ligandFragment"], row["receptorFragment"])])
        c["points"] = [start] + list(c["points"][1:-1]) + [end]
    new_center_x = center[0] + shift_x
    new_trace_y = trace_y + shift_y

    entries = []
    if show_index:
        index_width = final_width if narrow else core_width
        column_width = index_width / index_columns
        index_top = body_height + 38.0 if narrow else new_trace_y + 125.0 + site_extra
        for i, row in enumerate(sorted(rows, key=lambda r: (int(r.get("number", r["index"]+1)), r["index"]))):
            col, slot = divmod(i, index_rows)
            entries.append(dict(index=row["index"], number=_number(row), row=row,
                                position=(new_center_x - index_width/2 + 8 + col*column_width, index_top - 14 + slot*22),
                                width=column_width - 14, height=22))
        notes.append(dict(text="接触索引 · 距离 / Å", point=(new_center_x, index_top - 28), anchor="middle"))
        final_height = body_height + (index_height + 62.0 if narrow else 0.0)
    else:
        final_height = body_height

    placed = [c["label_bounds"] for c in contacts]
    route_obstacles = routing["route_obstacles"]
    return dict(width=final_width, height=final_height,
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


def layout_peptide(model, width=1000, detail_index=None, *,
                   compact_receptors=False, consolidate_receptors=False, show_index=True):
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
    if consolidate_receptors:
        eff_outer = len({r["receptorFragment"] for r in rows})
        base_h = max(840. if width >= 900 else 940. if width >= 740 else 1200.,
                     760. + max(0, eff_outer - 10) * 52.)
    else:
        base_h = max(1040. if width >= 900 else 1120. if width >= 740 else 1460.,
                     1040. + max(0, pair_count - 18) * 62.,
                     650. + (len(rows) * 20. if show_index else len(rows) * 10.))
    height = base_h
    inner_count = len({row["ligandFragment"] for row in rows})
    default_flags = (not compact_receptors and not consolidate_receptors and show_index)

    def build_overview(w, h, state):
        if default_flags:
            return _overview(model, w, h, state)
        return _overview(model, w, h, state,
                         compact_receptors=compact_receptors,
                         consolidate_receptors=consolidate_receptors,
                         show_index=show_index)

    with _fragment_memo_scope():
        last = None
        for attempt in range(7):
            _layout_checkpoint()
            if height+attempt*160. > 24000:
                raise ValueError("完整接触图超过画布上限；请增大图宽或缩小目标范围，未省略任何接触。")
            try:
                actual_height = height+attempt*160.
                assignments = _peptide_assignments(model, width, actual_height)
                return choose_routed_assignment(assignments[0], assignments,
                    lambda state: build_overview(width, actual_height, state),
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
                                lambda state: build_overview(retry_width, retry_height, state), max_extra=0)
                            plan["diagnostics"].update(aspect_fallback=True,
                                requested_width=width, aspect_inner_sites=inner_count)
                            return plan
                        except _NoSpace as wide_error:
                            last = wide_error
        raise ValueError("完整接触图排布空间不足；请增大图宽或选择更小的目标。{}".format(last or ""))
