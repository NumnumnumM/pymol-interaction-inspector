"""Fast deterministic O(N) horizontal caption placement for radial & contour diagrams.

Caption rectangles are reserved before contact routes are built. This module
only moves drawing nodes; source chemical coordinates and atom identities are
never read or changed. Outer receptor captions face away from the contour;
inner peptide captions can face toward it without covering protected content.
"""

import math

from .diagram_routes import _layout_checkpoint


class OutwardTitleSpaceError(ValueError):
    pass


def _overlap(a, b, pad=0.0):
    return (a[0] < b[0] + b[2] + pad and a[0] + a[2] > b[0] - pad
            and a[1] < b[1] + b[3] + pad and a[1] + a[3] > b[1] - pad)


def _inside(box, width, height, pad=3.0):
    return (box[0] >= pad and box[1] >= pad
            and box[0] + box[2] <= width - pad and box[1] + box[3] <= height - pad)


def _center(box):
    return box[0] + box[2] * 0.5, box[1] + box[3] * 0.5


def _corners(box):
    x, y, w, h = box
    return ((x, y), (x + w, y), (x, y + h), (x + w, y + h))


def _normal(body, center):
    x, y = _center(body)
    dx, dy = x - center[0], y - center[1]
    distance = math.hypot(dx, dy)
    return (dx / distance, dy / distance) if distance > 1e-8 else (0.0, -1.0)


def title_is_outward(body, caption, center, tolerance=1e-6):
    """Check the compact, independently measurable outward placement rule."""
    if _overlap(body, caption, 2.0):
        return False
    bx, by = _center(body)
    tx, ty = _center(caption)
    nx, ny = _normal(body, center)
    if (tx - bx) * nx + (ty - by) * ny <= tolerance:
        return False
    if math.dist((tx, ty), center) <= math.dist((bx, by), center) + tolerance:
        return False
    if abs(ny) > 1e-8 and (ty - by) * ny < -tolerance:
        return False
    if abs(ny) >= abs(nx):
        if ny > 0 and caption[1] < body[1] + body[3] + 2.0 - tolerance:
            return False
        if ny < 0 and caption[1] + caption[3] > body[1] - 2.0 + tolerance:
            return False
    return True


def title_is_inward(body, caption, center, tolerance=1e-6):
    """Check that a clear caption faces the centre of its radial overview."""
    if _overlap(body, caption, 2.0):
        return False
    bx, by = _center(body)
    tx, ty = _center(caption)
    distance = math.dist((bx, by), center)
    if distance <= tolerance:
        return False
    nx, ny = (center[0] - bx) / distance, (center[1] - by) / distance
    if (tx - bx) * nx + (ty - by) * ny <= tolerance:
        return False
    if math.dist((tx, ty), center) >= distance - tolerance:
        return False
    if abs(ny) > 1e-8 and (ty - by) * ny < -tolerance:
        return False
    if abs(ny) >= abs(nx):
        if ny > 0 and caption[1] < body[1] + body[3] + 2.0 - tolerance:
            return False
        if ny < 0 and caption[1] + caption[3] > body[1] - 2.0 + tolerance:
            return False
    return True


def _face_normal(body, center, inward=False):
    nx, ny = _normal(body, center)
    return (-nx, -ny) if inward else (nx, ny)


def _support_gap(body, caption, center, inward=False):
    nx, ny = _face_normal(body, center, inward)
    return (min(x * nx + y * ny for x, y in _corners(caption))
            - max(x * nx + y * ny for x, y in _corners(body)))


def _rectangle_gap(a, b):
    dx = a[0] - b[0] - b[2]
    t = b[0] - a[0] - a[2]
    if t > dx:
        dx = t
    if dx < 0.0:
        dx = 0.0
    dy = a[1] - b[1] - b[3]
    t = b[1] - a[1] - a[3]
    if t > dy:
        dy = t
    if dy < 0.0:
        dy = 0.0
    if dx == 0.0:
        return dy
    if dy == 0.0:
        return dx
    return math.hypot(dx, dy)


def title_is_adjacent(body, caption, other_bodies=(), max_gap=24.0, tangent_pad=12.0):
    """Check a caption's direct local association with its chemical structure."""
    if _overlap(body, caption, 2.0):
        return False
    gap = _rectangle_gap(body, caption)
    if gap > max_gap + 1e-6:
        return False
    bx, by = _center(body)
    tx, ty = _center(caption)
    above_below = caption[1] + caption[3] <= body[1] or caption[1] >= body[1] + body[3]
    left_right = caption[0] + caption[2] <= body[0] or caption[0] >= body[0] + body[2]
    aligned = (above_below and abs(tx - bx) <= body[2] * 0.5 + tangent_pad + 1e-6
               or left_right and abs(ty - by) <= body[3] * 0.5 + tangent_pad + 1e-6)
    return aligned and not any(_overlap(other, caption, gap)
                               and _rectangle_gap(other, caption) + 1e-6 < gap
                               for other in other_bodies)


def _segment_hits_box(a, b, box):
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
    lo, hi = 0.0, 1.0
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


def _prepare_soft_paths(paths):
    prepared = []
    for path in paths:
        if len(path) == 2:
            (ax, ay), (bx, by) = path
            prepared.append((ax if ax < bx else bx, ay if ay < by else by,
                             bx if bx > ax else ax, by if by > ay else ay, path))
        else:
            xs = [p[0] for p in path]
            ys = [p[1] for p in path]
            prepared.append((min(xs), min(ys), max(xs), max(ys), path))
    return tuple(prepared)


def _soft_hits(box, paths, prepared=None):
    if not paths:
        return 0
    x0, y0, w, h = box
    x1, y1 = x0 + w, y0 + h
    if prepared is None:
        prepared = _prepare_soft_paths(paths)
    hits = 0
    for minx, miny, maxx, maxy, path in prepared:
        if maxx < x0 or minx > x1 or maxy < y0 or miny > y1:
            continue
        if len(path) == 2:
            if _segment_hits_box(path[0], path[1], box):
                hits += 1
        else:
            for k in range(len(path) - 1):
                if _segment_hits_box(path[k], path[k + 1], box):
                    hits += 1
                    break
    return hits


def _candidate_boxes(node, center, width, height, extended=False, soft_paths=(), inward=False):
    """Generate a compact, well-spaced set of valid outward/inward cardinal & diagonal slots."""
    body = node["bounds"]
    tw = float(node["title"]["bounds"][2])
    th = 20.0
    if not math.isfinite(tw) or tw <= 0.0 or tw > width - 6.0:
        return []
    body_x0, body_y0, body_w, body_h = body
    body_x1, body_y1 = body_x0 + body_w, body_y0 + body_h
    bx, by = body_x0 + body_w * 0.5, body_y0 + body_h * 0.5
    cx_center, cy_center = center
    body_dist = math.dist((bx, by), center)
    if inward and body_dist <= 1e-6:
        return []
    if body_dist > 1e-8:
        out_nx, out_ny = (bx - cx_center) / body_dist, (by - cy_center) / body_dist
    else:
        out_nx, out_ny = 0.0, -1.0
    nx, ny = (-out_nx, -out_ny) if inward else (out_nx, out_ny)
    cx = float(node.get("center", (bx, by))[0])
    half_tw, half_th = tw * 0.5, th * 0.5

    # Compact slot grid: exact support plane + facing cardinal edges at tight/medium gaps.
    gaps = (3.0, 6.0, 12.0, 20.0) if not extended else (3.0, 4.0, 8.0, 12.0, 16.0, 20.0, 24.0)
    offsets = (0.0, -16.0, 16.0, -34.0, 34.0, -58.0, 58.0) if not extended else (
        0.0, -12.0, 12.0, -24.0, 24.0, -40.0, 40.0, -64.0, 64.0, -96.0, 96.0
    )
    points = []
    support = max((x - bx) * nx + (y - by) * ny
                  for x, y in ((body_x0, body_y0), (body_x1, body_y0),
                               (body_x0, body_y1), (body_x1, body_y1)))
    extent = abs(nx) * half_tw + abs(ny) * half_th
    for gap in (3.0, 8.0, 16.0):
        distance = support + extent + gap
        px0, py0 = bx + nx * distance, by + ny * distance
        for tangent in (0.0, -24.0, 24.0):
            points.append((px0 - ny * tangent, py0 + nx * tangent))

    vertical = ("bottom",) if ny > 1e-8 else ("top",) if ny < -1e-8 else ("top", "bottom")
    horizontal = ("right",) if nx >= 0.0 else ("left",)
    sides = vertical + horizontal if abs(ny) >= abs(nx) else horizontal + vertical
    min_x, max_x = half_tw + 3.0, width - half_tw - 3.0
    min_y, max_y = half_th + 3.0, height - half_th - 3.0
    for side in sides:
        if side == "top":
            for gap in gaps:
                y = body_y0 - gap - half_th
                for offset in offsets:
                    x = max(min_x, min(max_x, cx + offset))
                    points.append((x, y))
        elif side == "bottom":
            for gap in gaps:
                y = body_y1 + gap + half_th
                for offset in offsets:
                    x = max(min_x, min(max_x, cx + offset))
                    points.append((x, y))
        elif side == "left":
            for gap in gaps:
                x = body_x0 - gap - half_tw
                for offset in offsets:
                    y = max(min_y, min(max_y, by + offset))
                    points.append((x, y))
        else:
            for gap in gaps:
                x = body_x1 + gap + half_tw
                for offset in offsets:
                    y = max(min_y, min(max_y, by + offset))
                    points.append((x, y))

    seen, candidates = set(), []
    tol = 1e-6
    check_ny = abs(ny) > 1e-8
    vertical_dominant = abs(ny) >= abs(nx)
    max_tx_delta = body_w * 0.5 + 12.0 + tol
    max_ty_delta = body_h * 0.5 + 12.0 + tol
    dist = math.dist
    hypot = math.hypot
    max_x_bound, max_y_bound = width - 3.0, height - 3.0

    for x, y in points:
        key = (round(x, 4), round(y, 4))
        if key in seen:
            continue
        seen.add(key)
        x0, y0 = x - half_tw, y - half_th
        x1, y1 = x0 + tw, y0 + th
        if x0 < 3.0 or y0 < 3.0 or x1 > max_x_bound or y1 > max_y_bound:
            continue
        if body_x0 < x1 + 2.0 and body_x1 > x0 - 2.0 and body_y0 < y1 + 2.0 and body_y1 > y0 - 2.0:
            continue
        dx_b, dy_b = x - bx, y - by
        projection = dx_b * nx + dy_b * ny
        if projection <= tol:
            continue
        c_dist = dist((x, y), center)
        if inward:
            if c_dist >= body_dist - tol:
                continue
        else:
            if c_dist <= body_dist + tol:
                continue
        if check_ny and dy_b * ny < -tol:
            continue
        if vertical_dominant:
            if ny > 0.0 and y0 < body_y1 + 2.0 - tol:
                continue
            if ny < 0.0 and y1 > body_y0 - 2.0 + tol:
                continue
        gx = max(0.0, body_x0 - x1, x0 - body_x1)
        gy = max(0.0, body_y0 - y1, y0 - body_y1)
        gap = gy if gx == 0.0 else (gx if gy == 0.0 else hypot(gx, gy))
        if gap > 24.0 + tol:
            continue
        above_below = (y1 <= body_y0) or (y0 >= body_y1)
        left_right = (x1 <= body_x0) or (x0 >= body_x1)
        if not ((above_below and abs(dx_b) <= max_tx_delta) or (left_right and abs(dy_b) <= max_ty_delta)):
            continue
        tangent = abs(-dx_b * ny + dy_b * nx)
        diagonal = projection - extent - support < 2.0
        score = gap + 0.34 * tangent + 0.025 * dist((x, y), (bx, by)) + 12.0 * diagonal
        candidates.append((score, (x0, y0, tw, th), projection))

    candidates.sort(key=lambda value: (value[0], value[1][1], value[1][0]))
    return candidates


def _obstacle_index(boxes):
    cells = {}
    floor = math.floor
    for index, (x, y, width, height) in enumerate(boxes):
        for col in range(floor(x / 128.0), floor((x + width) / 128.0) + 1):
            for row in range(floor(y / 128.0), floor((y + height) / 128.0) + 1):
                cells.setdefault((col, row), []).append(index)
    return cells


def _is_box_blocked(box, gap, own_index, node_count, chemical, cells):
    bx, by, bw, bh = box
    bx1, by1 = bx + bw, by + bh
    pad = gap if gap > 3.0 else 3.0
    floor = math.floor
    check_gap = gap > 3.0 + 1e-6
    seen = set()
    get_cell = cells.get
    for col in range(floor((bx - pad) / 128.0), floor((bx1 + pad) / 128.0) + 1):
        for row in range(floor((by - pad) / 128.0), floor((by1 + pad) / 128.0) + 1):
            bucket = get_cell((col, row))
            if bucket is None:
                continue
            for i in bucket:
                if i in seen:
                    continue
                seen.add(i)
                ox, oy, ow, oh = chemical[i]
                ox1, oy1 = ox + ow, oy + oh
                if bx < ox1 + 3.0 and bx1 > ox - 3.0 and by < oy1 + 3.0 and by1 > oy - 3.0:
                    return True
                if check_gap and i != own_index and i < node_count:
                    if ox < bx1 + gap and ox1 > bx - gap and oy < by1 + gap and oy1 > by - gap:
                        dx = max(0.0, ox - bx1, bx - ox1)
                        dy = max(0.0, oy - by1, by - oy1)
                        dist = dy if dx == 0.0 else (dx if dy == 0.0 else math.hypot(dx, dy))
                        if dist + 1e-6 < gap:
                            return True
    return False


def _prepare_obstacle_state(all_nodes, core, candidate_cache):
    chemical = tuple(tuple(n["bounds"]) for n in all_nodes) + ((tuple(core),) if core else ())
    if candidate_cache is None:
        return chemical, _obstacle_index(chemical)
    index_key = ("obstacles", chemical)
    cells = candidate_cache.get(index_key)
    if cells is None:
        cells = _obstacle_index(chemical)
        candidate_cache[index_key] = cells
    return chemical, cells


def _get_options(node, center, width, height, extended, soft_paths, inward, candidate_cache):
    bounds = tuple(node["bounds"])
    if candidate_cache is None:
        return bounds, _candidate_boxes(node, center, width, height, extended, soft_paths, inward=inward)
    cache_key = (bounds, float(node["title"]["bounds"][2]),
                 float(node.get("center", _center(bounds))[0]),
                 tuple(center), width, height, bool(extended), inward)
    options = candidate_cache.get(cache_key)
    if options is None:
        options = _candidate_boxes(node, center, width, height, extended, soft_paths, inward=inward)
        candidate_cache[cache_key] = options
    return bounds, options


def _has_clear_candidate(node, all_nodes, core, center, width, height, extended=False,
                         soft_paths=(), inward=False, candidate_cache=None):
    chemical, cells = _prepare_obstacle_state(all_nodes, core, candidate_cache)
    own_index = next(i for i, n in enumerate(all_nodes) if n is node)
    node_count = len(all_nodes)
    bounds, options = _get_options(node, center, width, height, extended, soft_paths, inward, candidate_cache)
    for candidate in options:
        _layout_checkpoint()
        box = candidate[1]
        gap = _rectangle_gap(bounds, box)
        if not _is_box_blocked(box, gap, own_index, node_count, chemical, cells):
            return True
    return False


def _clear_candidates(node, all_nodes, core, center, width, height, extended=False, soft_paths=(),
                      inward=False, candidate_cache=None):
    chemical, cells = _prepare_obstacle_state(all_nodes, core, candidate_cache)
    own_index = next(i for i, n in enumerate(all_nodes) if n is node)
    node_count = len(all_nodes)
    bounds, options = _get_options(node, center, width, height, extended, soft_paths, inward, candidate_cache)
    clear = []
    for candidate in options:
        _layout_checkpoint()
        box = candidate[1]
        gap = _rectangle_gap(bounds, box)
        if not _is_box_blocked(box, gap, own_index, node_count, chemical, cells):
            clear.append(candidate)
    if not soft_paths:
        return clear
    prepared_soft = None
    if candidate_cache is not None:
        sp_key = ("soft_prepared", soft_paths)
        prepared_soft = candidate_cache.get(sp_key)
        if prepared_soft is None:
            prepared_soft = _prepare_soft_paths(soft_paths)
            candidate_cache[sp_key] = prepared_soft
    weight = 18.0 if inward else 200.0
    weighted = []
    for score, box, projection in clear:
        if candidate_cache is None:
            hits = _soft_hits(box, soft_paths, prepared_soft)
        else:
            soft_key = ("soft", box)
            hits = candidate_cache.get(soft_key)
            if hits is None:
                hits = _soft_hits(box, soft_paths, prepared_soft)
                candidate_cache[soft_key] = hits
        weighted.append((score + weight * hits, box, projection))
    weighted.sort(key=lambda value: (value[0], value[1][1], value[1][0]))
    return weighted


def _build_shifts():
    shifts = {(float(x), float(y)) for x in (-10, -5, 0, 5, 10)
              for y in (-10, -5, 0, 5, 10) if x or y}
    for radius in (16.0, 24.0, 32.0, 48.0, 64.0):
        for step in range(16):
            angle = math.tau * step / 16.0
            shifts.add((round(radius * math.cos(angle), 6), round(radius * math.sin(angle), 6)))
    return tuple(sorted(shifts, key=lambda p: (math.hypot(*p), abs(p[0]), p[1], p[0])))


_SHIFTS = _build_shifts()


def _try_micro_move(node, nodes, core, center, width, height, move, origin=None, visited=None,
                    soft_paths=(), inward=False, candidate_cache=None):
    if move is None:
        return False
    body = node["bounds"]
    foreign = [n["bounds"] for n in nodes if n is not node] + ([core] if core else [])
    for dx, dy in _SHIFTS:
        trial_center = (node["center"][0] + dx, node["center"][1] + dy)
        if origin is not None and math.dist(trial_center, origin) > 64.0 + 1e-6:
            continue
        if visited is not None and (round(trial_center[0], 5), round(trial_center[1], 5)) in visited:
            continue
        shifted = (body[0] + dx, body[1] + dy, body[2], body[3])
        if not _inside(shifted, width, height, 6.0) or any(_overlap(shifted, b, 4.0) for b in foreign):
            continue
        trial = dict(node, bounds=shifted, center=trial_center)
        alternatives = [trial if n is node else n for n in nodes]
        if not _has_clear_candidate(trial, alternatives, core, center, width, height,
                                    extended=True, soft_paths=soft_paths, inward=inward,
                                    candidate_cache=candidate_cache):
            continue
        move(node, dx, dy)
        return True
    return False


def _node_affected_by_move(other, old_box, new_box):
    bx, by, bw, bh = other["bounds"]
    tw = float(other["title"]["bounds"][2])
    reach_x = max(tw, 80.0) + 60.0
    reach_y = 140.0
    rx0, ry0, rx1, ry1 = bx - reach_x, by - reach_y, bx + bw + reach_x, by + bh + reach_y
    for ox, oy, ow, oh in (old_box, new_box):
        if rx0 < ox + ow and rx1 > ox and ry0 < oy + oh and ry1 > oy:
            return True
    return False


def _diverse_top(options, limit=12):
    """Select up to *limit* spatially distinct top candidates (O(K))."""
    if len(options) <= limit:
        return options
    picked = [options[0]]
    for cand in options[1:]:
        if len(picked) >= limit:
            break
        bx, by = cand[1][0], cand[1][1]
        if all(abs(bx - p[1][0]) >= 10.0 or abs(by - p[1][1]) >= 8.0 for p in picked):
            picked.append(cand)
    if len(picked) < limit:
        seen = {id(p) for p in picked}
        for cand in options:
            if id(cand) not in seen:
                picked.append(cand)
                if len(picked) >= limit:
                    break
    return picked


def _pack(candidates):
    """Fast O(N) density-ordered greedy pass with tiny bounded forward-checking backup."""
    n = len(candidates)
    if n == 0:
        return {}
    short = [_diverse_top(opts, 12) for opts in candidates]

    # 1. Fast O(N * K) greedy pass ordered by most-constrained node first.
    order = sorted(range(n), key=lambda i: (len(short[i]), i))
    chosen = {}
    placed_boxes = []
    greedy_ok = True
    for idx in order:
        picked = None
        for cand in short[idx]:
            bx, by, bw, bh = cand[1]
            bx0, by0, bx1, by1 = bx - 3.0, by - 3.0, bx + bw + 3.0, by + bh + 3.0
            if not any(bx0 < ox + ow and bx1 > ox and by0 < oy + oh and by1 > oy
                       for ox, oy, ow, oh in placed_boxes):
                picked = cand
                break
        if picked is None:
            greedy_ok = False
            break
        chosen[idx] = picked
        placed_boxes.append(picked[1])
    if greedy_ok:
        return chosen

    # 2. Compact bounded forward-checking on pre-trimmed domains (<=10 options per node!).
    budget = [260]
    domains = {i: short[i][:10] for i in range(n)}

    def visit(pending, acc):
        _layout_checkpoint()
        budget[0] -= 1
        if budget[0] < 0:
            return None
        if not pending:
            return acc
        index = min(pending, key=lambda i: (len(pending[i]), i))
        for cand in pending[index]:
            bx, by, bw, bh = cand[1]
            bx0, by0, bx1, by1 = bx - 3.0, by - 3.0, bx + bw + 3.0, by + bh + 3.0
            rest = {}
            failed = False
            for i, choices in pending.items():
                if i == index:
                    continue
                filtered = [c for c in choices
                            if not (bx0 < c[1][0] + c[1][2] and bx1 > c[1][0]
                                    and by0 < c[1][1] + c[1][3] and by1 > c[1][1])]
                if not filtered:
                    failed = True
                    break
                rest[i] = filtered
            if failed:
                continue
            acc[index] = cand
            res = visit(rest, acc)
            if res is not None:
                return res
            del acc[index]
        return None

    return visit(domains, {})


def _try_conflict_move(nodes, candidates, core, center, width, height, move,
                       inward, origins, visits, soft_paths, candidate_cache):
    """Open a shared caption gap with strict O(1) trial cap (eliminates >25s stalls)."""
    if move is None:
        return None
    constrained = sorted(range(len(nodes)), key=lambda i: (len(candidates[i]), i))[:4]
    conflict_shifts = [p for p in _SHIFTS if abs(p[0]) >= 10.0 or abs(p[1]) >= 10.0][:28]
    trials = sorted((math.hypot(dx, dy), i, dx, dy)
                    for i in constrained for dx, dy in conflict_shifts)
    for _distance, i, dx, dy in trials[:36]:
        _layout_checkpoint()
        node = nodes[i]
        point = (node["center"][0] + dx, node["center"][1] + dy)
        if math.dist(point, origins[i]) > 64.0 + 1e-6:
            continue
        if (round(point[0], 5), round(point[1], 5)) in visits[i]:
            continue
        body = node["bounds"]
        shifted = (body[0] + dx, body[1] + dy, body[2], body[3])
        foreign = [n["bounds"] for n in nodes if n is not node] + ([core] if core else [])
        if not _inside(shifted, width, height, 6.0) or any(_overlap(shifted, b, 4.0) for b in foreign):
            continue
        trial = dict(node, bounds=shifted, center=point)
        alternatives = [trial if n is node else n for n in nodes]
        moved_options = _clear_candidates(trial, alternatives, core, center, width, height,
                                          extended=True, soft_paths=soft_paths, inward=inward[i],
                                          candidate_cache=candidate_cache)
        if not moved_options:
            continue
        options = list(candidates)
        options[i] = moved_options
        feasible = True
        for j, other in enumerate(alternatives):
            if j == i:
                continue
            if _node_affected_by_move(other, body, shifted):
                updated = _clear_candidates(other, alternatives, core, center, width, height,
                                            extended=True, soft_paths=soft_paths, inward=inward[j],
                                            candidate_cache=candidate_cache)
                if not updated:
                    feasible = False
                    break
                options[j] = updated
        if not feasible:
            continue
        packed = _pack(options)
        if packed is None:
            continue
        move(node, dx, dy)
        visits[i].add((round(point[0], 5), round(point[1], 5)))
        return packed
    return None


def place_outward_titles(nodes, core, width, height, center=None, move=None, route=None,
                         soft_paths=None, inward_roles=(), inward_occurrences=()):
    """Reserve clear captions on each fragment's requested radial side."""
    center = tuple(center or (float(width) / 2.0, float(height) / 2.0))
    if len(center) != 2 or not all(math.isfinite(float(v)) for v in (*center, width, height)):
        raise ValueError("残基名称画布坐标无效。")
    if not nodes:
        return
    inward_roles, inward_occurrences = set(inward_roles or ()), set(inward_occurrences or ())
    inward = [n.get("role") in inward_roles
              or n.get("occurrence", n.get("key")) in inward_occurrences for n in nodes]
    soft_paths = tuple(tuple(tuple(map(float, point)) for point in path) for path in (soft_paths or ()))
    if any(len(path) < 2 or any(len(point) != 2 or not all(math.isfinite(v) for v in point)
                                for point in path) for path in soft_paths):
        raise ValueError("残基名称的接触通道坐标无效。")

    candidate_cache = {}
    candidates = [_clear_candidates(n, nodes, core, center, width, height, soft_paths=soft_paths,
                                    inward=inward[i], candidate_cache=candidate_cache)
                  for i, n in enumerate(nodes)]
    placement = _pack(candidates) if all(candidates) else None
    if placement is None:
        origins = [tuple(n["center"]) for n in nodes]
        visits = [{(round(p[0], 5), round(p[1], 5))} for p in origins]
        for _attempt in range(len(nodes) * 3 + 1):
            empty = [i for i, values in enumerate(candidates) if not values]
            if not empty:
                placement = _pack(candidates)
                if placement is not None:
                    break
                packed = _try_conflict_move(nodes, candidates, core, center, width, height, move,
                                            inward, origins, visits, soft_paths, candidate_cache)
                if packed is not None:
                    placement = packed
                break
            index = next((i for i in empty if len(visits[i]) < 5), None)
            old_box = nodes[index]["bounds"] if index is not None else None
            if index is None or not _try_micro_move(nodes[index], nodes, core, center, width, height, move,
                                                    origin=origins[index], visited=visits[index],
                                                    soft_paths=soft_paths, inward=inward[index],
                                                    candidate_cache=candidate_cache):
                raise OutwardTitleSpaceError("残基名称朝向一侧需要更大的排布空间。")
            new_box = nodes[index]["bounds"]
            point = nodes[index]["center"]
            visits[index].add((round(point[0], 5), round(point[1], 5)))
            candidates[index] = _clear_candidates(nodes[index], nodes, core, center, width, height,
                                                  extended=True, soft_paths=soft_paths, inward=inward[index],
                                                  candidate_cache=candidate_cache)
            for j, other in enumerate(nodes):
                if j != index and _node_affected_by_move(other, old_box, new_box):
                    candidates[j] = _clear_candidates(other, nodes, core, center, width, height,
                                                      extended=True, soft_paths=soft_paths, inward=inward[j],
                                                      candidate_cache=candidate_cache)
    if placement is None:
        raise OutwardTitleSpaceError("残基名称互相遮挡，需要调整结构排布。")

    for index, node in enumerate(nodes):
        _score, box, projection = placement[index]
        body, title = node["bounds"], node["title"]
        bx, by = _center(body)
        tx, ty = _center(box)
        support = _support_gap(body, box, center, inward[index])
        title.pop("leader", None)
        title.pop("association_blocked", None)
        nx, ny = _face_normal(body, center, inward[index])
        tangent = abs(-(tx - bx) * ny + (ty - by) * nx)
        title.update(point=(tx, box[1] + 15.0), bounds=box, anchor="middle",
                     placement="inward" if inward[index] else "outward", layout_center=center,
                     face_vector=(nx, ny), face_projection=projection,
                     outward_vector=_normal(body, center),
                     outward_projection=-projection if inward[index] else projection,
                     radial_distance_gain=math.dist((tx, ty), center) - math.dist((bx, by), center),
                     facing_mode="support" if support >= 2.0 else "diagonal",
                     outward_mode="support" if support >= 2.0 else "diagonal",
                     association_gap=_rectangle_gap(body, box), association_tangent=tangent,
                     association_max_gap=24.0, association_tangent_pad=12.0,
                     soft_path_hits=_soft_hits(box, soft_paths))
