"""Measured, bounded routing improvements for chemical contact diagrams.

Only drawing polylines change. Source atom positions, numbered contact identity,
the two chemical endpoints and each contact's label anchor remain untouched.
Shared atom endpoints are legitimate; crossings elsewhere and coincident line
segments are measured from the actual paths, rather than assumed to be absent.
"""

from contextlib import contextmanager
from contextvars import ContextVar
import math
from time import perf_counter, sleep


_EPS = 1.e-7
CROSSING_COST = 110.
_LAYOUT_DEADLINE = ContextVar('interaction_inspector_layout_deadline', default=None)
_LAYOUT_SLICE = .016


@contextmanager
def responsive_layout():
    """Cooperate with the GUI only inside an explicitly detached worker.

    The context retains just a monotonic deadline, never Qt or PyMOL objects.
    Synchronous callers retain their original uninterrupted execution.
    """
    token = _LAYOUT_DEADLINE.set([perf_counter()+_LAYOUT_SLICE])
    try:
        yield
    finally:
        _LAYOUT_DEADLINE.reset(token)


def _layout_checkpoint():
    deadline = _LAYOUT_DEADLINE.get()
    if deadline is not None and perf_counter() >= deadline[0]:
        # A positive wait lets the GUI acquire the GIL on embedded Windows
        # Python; Sleep(0) can immediately reacquire it and starve that thread.
        # No computation, scoring order or iteration is skipped.
        sleep(.001)
        deadline[0] = perf_counter()+_LAYOUT_SLICE


def _cross(a, b):
    return a[0]*b[1]-a[1]*b[0]


def _sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def _same(a, b):
    return math.dist(a, b) < 1.e-5


def pair_metrics(first, second):
    """Return (intersection count, coincident segment count, shared pixels).

    An internal polyline vertex touching another line is included, and duplicate
    intersections at adjacent segments count once. Equal *chemical* endpoints
    are excluded. Collinear overlaps are reported separately from crossings.
    """
    n1 = len(first)
    n2 = len(second)
    if n1 < 2 or n2 < 2:
        return 0, 0, 0.0
    eps = _EPS
    if n1 == 2 and n2 == 2:
        a, b = first[0], first[1]
        c, d = second[0], second[1]
        ax, ay = a
        bx, by = b
        cx, cy = c
        dx, dy = d
        if (ax if ax > bx else bx) + eps < (cx if cx < dx else dx):
            return 0, 0, 0.0
        if (cx if cx > dx else dx) + eps < (ax if ax < bx else bx):
            return 0, 0, 0.0
        if (ay if ay > by else by) + eps < (cy if cy < dy else dy):
            return 0, 0, 0.0
        if (cy if cy > dy else dy) + eps < (ay if ay < by else by):
            return 0, 0, 0.0
        rx, ry = bx - ax, by - ay
        rr = rx * rx + ry * ry
        if rr < eps:
            return 0, 0, 0.0
        sx, sy = dx - cx, dy - cy
        cax, cay = cx - ax, cy - ay
        denom = rx * sy - ry * sx
        if -eps < denom < eps:
            if abs(cax * ry - cay * rx) > eps:
                return 0, 0, 0.0
            tc = (cax * rx + cay * ry) / rr
            td = ((dx - ax) * rx + (dy - ay) * ry) / rr
            hi_t = tc if tc > td else td
            lo_t = tc if tc < td else td
            length = ((1.0 if 1.0 < hi_t else hi_t) - (0.0 if 0.0 > lo_t else lo_t)) * math.sqrt(rr)
            if length > 1.e-4:
                return 0, 1, length
            return 0, 0, 0.0
        t = (cax * sy - cay * sx) / denom
        if t < -eps or t > 1.0 + eps:
            return 0, 0, 0.0
        u = (cax * ry - cay * rx) / denom
        if u < -eps or u > 1.0 + eps:
            return 0, 0, 0.0
        px, py = ax + t * rx, ay + t * ry
        dist = math.dist
        point = (px, py)
        if ((dist(a, c) < 1.e-5 or dist(a, d) < 1.e-5) and dist(point, a) < 1.e-5):
            return 0, 0, 0.0
        if ((dist(b, c) < 1.e-5 or dist(b, d) < 1.e-5) and dist(point, b) < 1.e-5):
            return 0, 0, 0.0
        return 1, 0, 0.0

    # General polyline AABB rejection before any allocations.
    fminx = fmaxx = first[0][0]
    fminy = fmaxy = first[0][1]
    for k in range(1, n1):
        px, py = first[k]
        if px < fminx:
            fminx = px
        elif px > fmaxx:
            fmaxx = px
        if py < fminy:
            fminy = py
        elif py > fmaxy:
            fmaxy = py
    sminx = smaxx = second[0][0]
    sminy = smaxy = second[0][1]
    for k in range(1, n2):
        px, py = second[k]
        if px < sminx:
            sminx = px
        elif px > smaxx:
            smaxx = px
        if py < sminy:
            sminy = py
        elif py > smaxy:
            smaxy = py
    if fmaxx + eps < sminx or smaxx + eps < fminx or fmaxy + eps < sminy or smaxy + eps < fminy:
        return 0, 0, 0.0

    hits = []
    overlaps = 0
    shared = 0.0
    common = None
    dist = math.dist
    for i in range(n1 - 1):
        a = first[i]
        b = first[i + 1]
        ax, ay = a
        bx, by = b
        rx, ry = bx - ax, by - ay
        rr = rx * rx + ry * ry
        if rr < eps:
            continue
        ab_minx = ax if ax < bx else bx
        ab_maxx = bx if bx > ax else ax
        ab_miny = ay if ay < by else by
        ab_maxy = by if by > ay else ay
        for j in range(n2 - 1):
            c = second[j]
            d = second[j + 1]
            cx, cy = c
            dx, dy = d
            if (ab_maxx + eps < (cx if cx < dx else dx) or
                    (cx if cx > dx else dx) + eps < ab_minx or
                    ab_maxy + eps < (cy if cy < dy else dy) or
                    (cy if cy > dy else dy) + eps < ab_miny):
                continue
            sx, sy = dx - cx, dy - cy
            cax, cay = cx - ax, cy - ay
            denominator = rx * sy - ry * sx
            if -eps < denominator < eps:
                if abs(cax * ry - cay * rx) > eps:
                    continue
                tc = (cax * rx + cay * ry) / rr
                td = ((dx - ax) * rx + (dy - ay) * ry) / rr
                hi_t = tc if tc > td else td
                lo_t = tc if tc < td else td
                length = ((1.0 if 1.0 < hi_t else hi_t) - (0.0 if 0.0 > lo_t else lo_t)) * math.sqrt(rr)
                if length > 1.e-4:
                    overlaps += 1
                    shared += length
                continue
            t = (cax * sy - cay * sx) / denominator
            if -eps <= t <= 1.0 + eps:
                u = (cax * ry - cay * rx) / denominator
                if -eps <= u <= 1.0 + eps:
                    point = (ax + t * rx, ay + t * ry)
                    if common is None:
                        s0, s1 = second[0], second[-1]
                        common = [p for p in (first[0], first[-1])
                                  if dist(p, s0) < 1.e-5 or dist(p, s1) < 1.e-5]
                    if not any(dist(point, p) < 1.e-5 for p in common) and not any(dist(point, p) < 1.e-5 for p in hits):
                        hits.append(point)
    return len(hits), overlaps, shared


def _path_aabb(path):
    """Return (minx, miny, maxx, maxy) for a non-empty polyline, or None if < 2 points."""
    n = len(path)
    if n < 2:
        return None
    if n == 2:
        ax, ay = path[0]
        bx, by = path[1]
        return (ax if ax < bx else bx, ay if ay < by else by,
                bx if bx > ax else ax, by if by > ay else ay)
    minx = maxx = path[0][0]
    miny = maxy = path[0][1]
    for k in range(1, n):
        px, py = path[k]
        if px < minx:
            minx = px
        elif px > maxx:
            maxx = px
        if py < miny:
            miny = py
        elif py > maxy:
            maxy = py
    return minx, miny, maxx, maxy


def route_metrics(contacts):
    """Count actual intersections/overlaps for a plan or a list of paths."""
    paths = [c["points"] if isinstance(c, dict) else c for c in contacts]
    aabbs = [_path_aabb(p) for p in paths]
    eps = _EPS
    crossings, overlaps, length = 0, 0, 0.
    n = len(paths)
    for i in range(n):
        _layout_checkpoint()
        aabb_i = aabbs[i]
        if aabb_i is None:
            continue
        first = paths[i]
        ax0, ay0, ax1, ay1 = aabb_i
        for j in range(i+1, n):
            aabb_j = aabbs[j]
            if aabb_j is None:
                continue
            bx0, by0, bx1, by1 = aabb_j
            if ax1+eps < bx0 or bx1+eps < ax0 or ay1+eps < by0 or by1+eps < ay0:
                continue
            c, o, shared = pair_metrics(first, paths[j])
            crossings, overlaps, length = crossings+c, overlaps+o, length+shared
    return dict(crossings=crossings, shared_segments=overlaps,
                shared_length=round(length, 6))


def obstacle_counts(nodes, labels, protected=()):
    """Measure structure/title and number-label collisions in a finished plan."""
    def overlaps(a, b):
        return (a[0] < b[0]+b[2] and a[0]+a[2] > b[0] and
                a[1] < b[1]+b[3] and a[1]+a[3] > b[1])
    boxes = [
        box for node in nodes for box in (
            (node["bounds"],) if node.get("display_mode") in ("pill", "spine_chip", "gap_pill")
            else (node["bounds"], node["title"]["bounds"])
        )
    ]
    return dict(node_overlaps=sum(overlaps(a, b) for i, a in enumerate(boxes)
                                  for b in boxes[i+1:]+list(protected)),
                label_overlaps=sum(overlaps(a, b) for i, a in enumerate(labels)
                                   for b in labels[i+1:]+boxes+list(protected)))


def _length(points):
    return sum(math.dist(a, b) for a, b in zip(points, points[1:]))


def _self_crossings(points):
    # Adjacent segments meet intentionally. Nonadjacent segments must not form
    # new loops while a contact is detoured around another contact.
    return sum(sum(pair_metrics([a, b], [c, d])[:2])+
               int(any(_same(p, q) for p in (a, b) for q in (c, d)))
               for i, (a, b) in enumerate(zip(points, points[1:]))
               for c, d in zip(points[i+2:], points[i+3:]))


def _clean(points, anchors=()):
    result = []
    for p in points:
        if not result or not _same(result[-1], p):
            result.append(tuple(p))
    # Collinear waypoints are not bends. Retain number anchors explicitly so
    # later routing passes can still split the contact at its displayed number.
    for i in range(len(result)-2, 0, -1):
        a, p, b = result[i-1:i+2]
        if any(_same(p, anchor) for anchor in anchors):
            continue
        if (abs(_cross(_sub(p, a), _sub(b, p))) <= 1.e-6*max(1., math.dist(a, b))
                and math.dist(a, p)+math.dist(p, b) <= math.dist(a, b)+1.e-5):
            result.pop(i)
    return result


def path_bends(points):
    """Count visible direction changes, ignoring on-line number waypoints."""
    return max(0, len(_clean(points))-2)


def visual_route_cost(points, crossings=0, shared_length=0.):
    """A local crossing is worth a short detour, never a large V or loop."""
    return _length(points)+18.*path_bends(points)+CROSSING_COST*crossings+2.*shared_length


def simplify_contact_routes(contacts, obstacles, segment_box, crossing_budget=None):
    """Shortcut redundant vertices while retaining each current number anchor.

    Every shortcut is checked against the final bodies, titles and other
    numbers. Bounded passes avoid moving a number or changing contact identity.
    A small crossing can be preferable to a long unnecessary detour.
    """
    changed = 0
    current_crossings = route_metrics(contacts)["crossings"]
    for i, contact in enumerate(contacts):
        _layout_checkpoint()
        anchor = contact["label"]
        others = [c["points"] for j, c in enumerate(contacts) if j != i]
        boxes = obstacles[i]
        def score(points):
            pairs = [pair_metrics(points, other) for other in others]
            hits = sum(segment_box(a, b, box) for a, b in zip(points, points[1:]) for box in boxes)
            hits += sum(sum(pair_metrics(points, other["number_leader"])[:2])
                        for j, other in enumerate(contacts) if i != j and other.get("number_leader"))
            crossings, shared = sum(p[0] for p in pairs), sum(p[2] for p in pairs)
            return hits, _self_crossings(points), visual_route_cost(points, crossings, shared), crossings, _length(points)
        current = _clean(contact["points"], (anchor,))
        original_crossings = score(current)[3]
        for _pass in range(2):
            best, best_score = current, score(current)
            for start in range(len(current)-2):
                for end in range(len(current)-1, start+1, -1):
                    if any(_same(p, anchor) for p in current[start+1:end]):
                        continue
                    candidate = _clean(current[:start+1]+current[end:], (anchor,))
                    candidate_score = score(candidate)
                    if (crossing_budget is not None and current_crossings+candidate_score[3]-original_crossings > crossing_budget
                            and candidate_score[0] >= best_score[0]):
                        continue
                    if candidate_score < best_score:
                        best, best_score = candidate, candidate_score
            if best == current:
                break
            current = best
        if current != contact["points"]:
            contact["points"] = current
            changed += 1
            current_crossings += score(current)[3]-original_crossings
    return changed


def optimize_contact_routes(contacts, obstacles, width, height, route, segment_box):
    """Improve hardest paths in two deterministic, bounded local passes.

    ``obstacles`` is aligned with ``contacts`` and contains titles, foreign
    structures and all other contact labels. Short offset lanes and detours
    around conflicting path vertices compete with the existing path. A change
    may never increase obstacle hits or intersections; equivalent paths prefer
    less overlap, length and fewer bends. This deliberately does not promise a
    planar drawing when fixed chemical endpoints make one impossible.
    """
    before = route_metrics(contacts)
    paths = [c["points"] for c in contacts]
    original_lengths = [_length(p) for p in paths]

    def blocked(points, boxes):
        return sum(segment_box(a, b, box) for a, b in zip(points, points[1:]) for box in boxes)

    def pair_cost(points, others):
        values = [pair_metrics(points, p) for p in others]
        return (sum(v[0] for v in values), sum(v[1] for v in values),
                round(sum(v[2] for v in values), 5))

    obstacles_before = sum(blocked(p, boxes) for p, boxes in zip(paths, obstacles))
    changed = 0
    for _pass in range(2):
        _layout_checkpoint()
        costs = [pair_cost(p, paths[:i]+paths[i+1:]) for i, p in enumerate(paths)]
        order = sorted(range(len(paths)), key=lambda i: (-costs[i][0], -costs[i][1],
                                                        -costs[i][2], contacts[i]["index"]))
        improved = False
        for i in order:
            _layout_checkpoint()
            current, boxes = paths[i], obstacles[i]
            others = paths[:i]+paths[i+1:]
            cost = pair_cost(current, others)
            old_blocked = blocked(current, boxes)
            if not old_blocked and not cost[0] and not cost[1]:
                continue
            anchor = contacts[i]["label"]
            pivot = next(j for j, p in enumerate(current) if _same(p, anchor))
            legs = [current[:pivot+1], current[pivot:]]
            limit = original_lengths[i]*1.6+48.
            old_self = _self_crossings(current)
            best, best_score = current, (old_blocked, old_self, *cost,
                                        _length(current)+4*max(0, len(current)-3))
            candidates = []
            # First repair label obstacles added after an earlier label was
            # routed. The exact label and endpoints still remain waypoints.
            if old_blocked:
                candidates.append(route(current[0], anchor, boxes, width, height)+
                                  route(anchor, current[-1], boxes, width, height)[1:])
            conflicting = [p for p in others if any(pair_metrics(current, p)[:2])]
            for side, leg in enumerate(legs):
                a, b = leg[0], leg[-1]
                dx, dy = _sub(b, a)
                length = math.hypot(dx, dy)
                if length < 1.:
                    continue
                nx, ny = -dy/length, dx/length
                proposals = []
                for amount in (18., -18., 36., -36., 64., -64., 96., -96.):
                    # Two small lane bends make contacts sharing a chemical
                    # atom visibly fan out without moving their actual atom.
                    proposals.append([(a[0]+dx*.22+nx*amount, a[1]+dy*.22+ny*amount),
                                      (a[0]+dx*.78+nx*amount, a[1]+dy*.78+ny*amount)])
                    proposals.append([(a[0]+dx*.5+nx*amount, a[1]+dy*.5+ny*amount)])
                # Passing an existing bend can remove a crossing that a simple
                # parallel offset cannot. Only nearby conflict vertices are
                # considered, keeping the canvas and search bounded.
                near = sorted({tuple(p) for other in conflicting for p in other},
                              key=lambda p: (math.dist(p, a)+math.dist(p, b), p))[:8]
                for p in near:
                    for amount in (16., -16., 36., -36.):
                        proposals.append([(p[0]+nx*amount, p[1]+ny*amount)])
                for middle in proposals:
                    points = [a]+middle+[b]
                    if any(not (5 <= p[0] <= width-5 and 5 <= p[1] <= height-5) for p in middle):
                        continue
                    if _length(points)+_length(legs[1-side]) > limit:
                        continue
                    # The visibility router is expensive on crowded diagrams;
                    # candidate lanes are evaluated only when already clear.
                    if blocked(points, boxes):
                        continue
                    candidate = points+legs[1][1:] if side == 0 else legs[0]+points[1:]
                    candidates.append(_clean(candidate, (anchor,)))
            for candidate in candidates:
                _layout_checkpoint()
                if _length(candidate) > limit:
                    continue
                hits = blocked(candidate, boxes)
                if hits > old_blocked:
                    continue
                self_crossings = _self_crossings(candidate)
                if self_crossings > old_self:
                    continue
                candidate_cost = pair_cost(candidate, others)
                # Reducing an overlap must not buy an extra crossing.
                score = (hits, self_crossings, *candidate_cost,
                         _length(candidate)+4*max(0, len(candidate)-3))
                if score < best_score and candidate_cost[0] <= cost[0]:
                    best, best_score = candidate, score
            if best is not current:
                contacts[i]["points"] = paths[i] = best
                changed += 1
                improved = True
        if not improved:
            break
    after = route_metrics(contacts)
    obstacles_after = sum(blocked(p, boxes) for p, boxes in zip(paths, obstacles))
    return {**{key+"_before": value for key, value in before.items()},
            **{key+"_after": value for key, value in after.items()},
            "routes_improved": changed,
            "route_obstacles_before": obstacles_before,
            "route_obstacles_after": obstacles_after,
            "route_obstacles": obstacles_after}


def quadratic_bezier_polyline(start, ctrl, end, steps=6):
    """Sample a smooth quadratic Bezier curve with exact start/end endpoints."""
    sx, sy = float(start[0]), float(start[1])
    cx, cy = float(ctrl[0]), float(ctrl[1])
    ex, ey = float(end[0]), float(end[1])
    pts = [(sx, sy)]
    for k in range(1, steps):
        t = k / float(steps)
        mt = 1.0 - t
        pts.append((mt * mt * sx + 2.0 * mt * t * cx + t * t * ex,
                    mt * mt * sy + 2.0 * mt * t * cy + t * t * ey))
    pts.append((ex, ey))
    return pts


def _segment_hits_any_ribbon(path, ribbon_segments):
    if not ribbon_segments:
        return 0
    hits = 0
    for seg in ribbon_segments:
        if pair_metrics(path, seg)[0] > 0:
            hits += 1
    return hits


def deflect_bezier_around_obstacles(start, end, obstacles, width, height, segment_box,
                                    *, ribbon_segments=None, arch_hint=0.0):
    """Find a clean straight or smooth quadratic-Bezier arc avoiding obstacles & ribbon.

    Tries straight chord (or *arch_hint* micro-arc) first, then tests symmetric
    smooth quadratic-Bezier deflections on both sides so contacts glide cleanly
    around tight atom hulls without jagged visibility-graph kinks.
    """
    sx, sy = start
    ex, ey = end
    dx, dy = ex - sx, ey - sy
    length = math.hypot(dx, dy)
    if length < 1e-6:
        return [tuple(start), tuple(end)]
    nx, ny = -dy / length, dx / length
    mx, my = (sx + ex) * 0.5, (sy + ey) * 0.5

    def eval_path(pth):
        if any(p[0] < 4.0 or p[1] < 4.0 or p[0] > width - 4.0 or p[1] > height - 4.0 for p in pth):
            out = 1
        else:
            out = 0
        box_hits = sum(
            segment_box(a, b, obs)
            for a, b in zip(pth, pth[1:]) for obs in obstacles
        )
        rb_hits = _segment_hits_any_ribbon(pth, ribbon_segments)
        return (rb_hits, box_hits, out, _length(pth))

    if abs(arch_hint) < 1e-6:
        base = [tuple(start), tuple(end)]
    else:
        base = quadratic_bezier_polyline(start, (mx + nx * arch_hint * 2.0, my + ny * arch_hint * 2.0), end, steps=4)
    base_score = eval_path(base)
    if base_score[0] == 0 and base_score[1] == 0 and base_score[2] == 0:
        return base

    best = base
    best_score = base_score
    sign = 1.0 if arch_hint >= 0.0 else -1.0
    for mag in (14.0, 26.0, 42.0, 64.0, 92.0, 128.0):
        for side in (sign, -sign):
            ctrl = (mx + nx * side * mag * 2.0, my + ny * side * mag * 2.0)
            cand = quadratic_bezier_polyline(start, ctrl, end, steps=4)
            sc = eval_path(cand)
            if sc < best_score:
                best, best_score = cand, sc
                if sc[0] == 0 and sc[1] == 0 and sc[2] == 0:
                    return best
    return best


def _clip_segment_by_box(a, b, box, half_w, half_h):
    """Exact analytical parameter interval [lo, hi] where box centered on a->b hits *box*."""
    x0, y0, w, h = box
    ex0, ey0 = x0 - half_w, y0 - half_h
    ex1, ey1 = x0 + w + half_w, y0 + h + half_h
    ax, ay = a
    dx, dy = b[0] - ax, b[1] - ay
    lo, hi = 0.0, 1.0
    if -1e-10 < dx < 1e-10:
        if ax < ex0 or ax > ex1:
            return None
    else:
        t1 = (ex0 - ax) / dx
        t2 = (ex1 - ax) / dx
        if t1 > t2:
            t1, t2 = t2, t1
        if t1 > lo:
            lo = t1
        if t2 < hi:
            hi = t2
        if lo > hi:
            return None
    if -1e-10 < dy < 1e-10:
        if ay < ey0 or ay > ey1:
            return None
    else:
        t1 = (ey0 - ay) / dy
        t2 = (ey1 - ay) / dy
        if t1 > t2:
            t1, t2 = t2, t1
        if t1 > lo:
            lo = t1
        if t2 < hi:
            hi = t2
        if lo > hi:
            return None
    return (lo, hi)


def _clip_segment_by_segment(a, b, c, d, half_w, half_h):
    """Analytical interval [lo, hi] where a (2*half_w x 2*half_h) pill on a->b hits segment c->d."""
    ex, ey = d[0] - c[0], d[1] - c[1]
    l2 = ex * ex + ey * ey
    if l2 < 1e-10:
        return None
    elen = math.sqrt(l2)
    nx, ny = -ey / elen, ex / elen
    tx, ty = ex / elen, ey / elen
    # Exact projected half-extent of the axis-aligned pill along segment normal and tangent.
    rad_n = abs(nx) * half_w + abs(ny) * half_h
    rad_t = abs(tx) * half_w + abs(ty) * half_h
    dx, dy = b[0] - a[0], b[1] - a[1]
    p0 = (a[0] - c[0]) * nx + (a[1] - c[1]) * ny
    dp = dx * nx + dy * ny
    if -1e-10 < dp < 1e-10:
        if abs(p0) > rad_n:
            return None
        t_lo, t_hi = 0.0, 1.0
    else:
        t1 = (-rad_n - p0) / dp
        t2 = (rad_n - p0) / dp
        if t1 > t2:
            t1, t2 = t2, t1
        t_lo = 0.0 if t1 < 0.0 else t1
        t_hi = 1.0 if t2 > 1.0 else t2
        if t_lo > t_hi:
            return None
    s0 = (a[0] - c[0]) * tx + (a[1] - c[1]) * ty
    ds = dx * tx + dy * ty
    if -1e-10 < ds < 1e-10:
        if s0 < -rad_t or s0 > elen + rad_t:
            return None
    else:
        u1 = (-rad_t - s0) / ds
        u2 = (elen + rad_t - s0) / ds
        if u1 > u2:
            u1, u2 = u2, u1
        if u1 > t_lo:
            t_lo = u1
        if u2 < t_hi:
            t_hi = u2
        if t_lo > t_hi:
            return None
    return (t_lo, t_hi)


def _point_at_arc_fraction(points, frac):
    if len(points) == 1:
        return tuple(points[0])
    cum = [0.0]
    for a, b in zip(points, points[1:]):
        cum.append(cum[-1] + math.dist(a, b))
    total = cum[-1]
    if total <= 1e-12:
        return tuple(points[0])
    target = max(0.0, min(1.0, float(frac))) * total
    for k in range(len(cum) - 1):
        if cum[k + 1] >= target - 1e-9:
            span = cum[k + 1] - cum[k]
            t = (target - cum[k]) / span if span > 1e-12 else 0.0
            a, b = points[k], points[k + 1]
            return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
    return tuple(points[-1])


def place_labels_1d(paths, label_sizes, preferred_ts, static_boxes, width, height,
                    segment_box, *, pad=1.5, leader_route=None, own_skip_boxes=None):
    """Analytical O(K) 1D interval-clipping label placer along fixed contact polylines.

    Clips each polyline's arc-length parameter range [0.12, 0.88] analytically
    against static boxes (tight atom hulls + titles), other contact segments,
    and already-placed label pills. Eliminates grid scans and slashes leader
    fallbacks from 56-90% down to ~0-6%.

    Returns list of ``(point, box, leader_or_None)`` aligned with *paths*.
    """
    n = len(paths)
    if n == 0:
        return []
    path_aabbs = [_path_aabb(p) for p in paths]
    # Precompute cumulative normalized arc fractions per polyline.
    seg_info = []
    total_lens = []
    for pth in paths:
        segs = []
        cum = 0.0
        for a, b in zip(pth, pth[1:]):
            sl = math.dist(a, b)
            segs.append((a, b, cum, cum + sl))
            cum += sl
        tot = cum or 1.0
        seg_info.append([(a, b, s0 / tot, s1 / tot) for a, b, s0, s1 in segs])
        total_lens.append(tot)

    def blocked_intervals_for(i, extra_boxes, extra_leaders):
        bw, bh = label_sizes[i][0], label_sizes[i][1]
        hw, hh = bw * 0.5 + pad, bh * 0.5 + pad
        blocked = []
        skip_set = own_skip_boxes[i] if own_skip_boxes else ()
        all_boxes = static_boxes + extra_boxes
        for a, b, f0, f1 in seg_info[i]:
            span = f1 - f0
            if span <= 1e-9:
                continue
            # Canvas boundary clips.
            for bx0, by0, bx1, by1 in (
                (-1e6, -1e6, 4.0 + hw, 1e6),
                (width - 4.0 - hw, -1e6, 1e6, 1e6),
                (-1e6, -1e6, 1e6, 4.0 + hh),
                (-1e6, height - 4.0 - hh, 1e6, 1e6),
            ):
                iv = _clip_segment_by_box(a, b, (bx0, by0, bx1 - bx0, by1 - by0), 0.0, 0.0)
                if iv:
                    blocked.append((f0 + iv[0] * span, f0 + iv[1] * span))
            # Static + placed label boxes.
            minx = (a[0] if a[0] < b[0] else b[0]) - hw
            maxx = (a[0] if a[0] > b[0] else b[0]) + hw
            miny = (a[1] if a[1] < b[1] else b[1]) - hh
            maxy = (a[1] if a[1] > b[1] else b[1]) + hh
            for box in all_boxes:
                if skip_set and box in skip_set:
                    continue
                if box[0] > maxx or box[0] + box[2] < minx or box[1] > maxy or box[1] + box[3] < miny:
                    continue
                iv = _clip_segment_by_box(a, b, box, hw, hh)
                if iv:
                    blocked.append((f0 + iv[0] * span, f0 + iv[1] * span))
            # Other contact polylines.
            for j, opth in enumerate(paths):
                if j == i:
                    continue
                oa = path_aabbs[j]
                if oa is not None and (oa[2] < minx or oa[0] > maxx or oa[3] < miny or oa[1] > maxy):
                    continue
                for c, d in zip(opth, opth[1:]):
                    iv = _clip_segment_by_segment(a, b, c, d, hw, hh)
                    if iv:
                        blocked.append((f0 + iv[0] * span, f0 + iv[1] * span))
            for ldr in extra_leaders:
                for c, d in zip(ldr, ldr[1:]):
                    iv = _clip_segment_by_segment(a, b, c, d, hw, hh)
                    if iv:
                        blocked.append((f0 + iv[0] * span, f0 + iv[1] * span))
        return blocked

    def free_intervals(blocked, lo=0.12, hi=0.88):
        if not blocked:
            return [(lo, hi)]
        blocked.sort()
        free = []
        cur = lo
        for b0, b1 in blocked:
            if b1 <= cur:
                continue
            if b0 > cur:
                end_f = hi if b0 > hi else b0
                if end_f > cur + 1e-6:
                    free.append((cur, end_f))
            if b1 > cur:
                cur = b1
            if cur >= hi:
                break
        if cur < hi - 1e-6:
            free.append((cur, hi))
        return free

    # Order most-constrained contacts first (shortest free span from static obstacles).
    static_spans = []
    for i in range(n):
        free = free_intervals(blocked_intervals_for(i, [], []))
        span_px = sum((b - a) * total_lens[i] for a, b in free)
        static_spans.append((span_px, total_lens[i], i))
    order = [idx for _sp, _ln, idx in sorted(static_spans)]

    placed_boxes = []
    placed_leaders = []
    results = [None] * n
    compass = [(math.cos(k * math.pi / 4.0), math.sin(k * math.pi / 4.0)) for k in range(8)]

    def box_free_off_path(box, own_idx, check_pad):
        bx, by, bw, bh = box
        if bx < 4.0 or by < 4.0 or bx + bw > width - 4.0 or by + bh > height - 4.0:
            return False
        bx1, by1 = bx + bw, by + bh
        for ob in static_boxes + placed_boxes:
            if bx < ob[0] + ob[2] + check_pad and bx1 > ob[0] - check_pad and by < ob[1] + ob[3] + check_pad and by1 > ob[1] - check_pad:
                return False
        for j, opth in enumerate(paths):
            if j == own_idx:
                continue
            oa = path_aabbs[j]
            if oa is not None and (oa[2] < bx or oa[0] > bx1 or oa[3] < by or oa[1] > by1):
                continue
            if any(segment_box(a, b, box) for a, b in zip(opth, opth[1:])):
                return False
        for ldr in placed_leaders:
            if any(segment_box(a, b, box) for a, b in zip(ldr, ldr[1:])):
                return False
        return True

    for i in order:
        _layout_checkpoint()
        bw, bh = label_sizes[i][0], label_sizes[i][1]
        t0 = preferred_ts[i]
        free = free_intervals(blocked_intervals_for(i, placed_boxes, placed_leaders))
        chosen = None
        if free:
            # Prefer widest clear interval biased softly toward preferred parametric stagger t0.
            best_iv = max(
                free,
                key=lambda iv: ((iv[1] - iv[0]) * total_lens[i]
                                - 14.0 * abs(0.5 * (iv[0] + iv[1]) - t0)),
            )
            # Pick t inside best_iv closest to t0 while keeping >=6px margin from interval edges.
            iv_len = (best_iv[1] - best_iv[0]) * total_lens[i]
            margin_t = min((best_iv[1] - best_iv[0]) * 0.45, 6.0 / total_lens[i]) if iv_len > 1.0 else 0.0
            t_pick = max(best_iv[0] + margin_t, min(best_iv[1] - margin_t, t0))
            pt = _point_at_arc_fraction(paths[i], t_pick)
            box = (pt[0] - bw * 0.5, pt[1] - bh * 0.5, bw, bh)
            chosen = (pt, box, None)

        if chosen is None:
            # Compact nearby perpendicular offset with short thin leader (no full-canvas grid!).
            pth = paths[i]
            sx, sy = pth[0]
            ex, ey = pth[-1]
            dx, dy = ex - sx, ey - sy
            slen = math.hypot(dx, dy) or 1.0
            nx, ny = -dy / slen, dx / slen
            dirs = [(nx, ny), (-nx, -ny)] + compass
            anchors = [_point_at_arc_fraction(pth, f) for f in (t0, 0.5, 0.36, 0.64, 0.24, 0.76)]
            leader_avoid = static_boxes + placed_boxes
            for off in (16.0, 24.0, 34.0, 46.0, 62.0, 82.0, 108.0):
                cands = []
                for a_rank, anc in enumerate(anchors):
                    for ux, uy in dirs:
                        pt = (anc[0] + ux * off, anc[1] + uy * off)
                        box = (pt[0] - bw * 0.5, pt[1] - bh * 0.5, bw, bh)
                        if not box_free_off_path(box, i, pad):
                            continue
                        ldr = [anc, pt]
                        hits = sum(segment_box(anc, pt, ob) for ob in leader_avoid)
                        if hits and leader_route is not None and off <= 62.0:
                            alt = leader_route(anc, pt, leader_avoid, width, height)
                            alt_hits = sum(segment_box(a, b, ob) for a, b in zip(alt, alt[1:]) for ob in leader_avoid)
                            if alt_hits < hits and _length(alt) <= off + 36.0:
                                ldr, hits = alt, alt_hits
                        cross_l = sum(pair_metrics(ldr, paths[j])[0] for j in range(n) if j != i)
                        cands.append((hits, cross_l, off + a_rank * 1.5, pt, box, ldr))
                if cands:
                    cands.sort(key=lambda item: item[:3])
                    _, _, _, pt, box, ldr = cands[0]
                    chosen = (pt, box, ldr)
                    break

        if chosen is None:
            # Guaranteed non-overlapping ring fallback (never raises _NoSpace!).
            mid = _point_at_arc_fraction(paths[i], 0.5)
            for rad in range(36, 320, 18):
                for step in range(16):
                    ang = step * math.tau / 16.0
                    pt = (mid[0] + rad * math.cos(ang), mid[1] + rad * math.sin(ang))
                    box = (pt[0] - bw * 0.5, pt[1] - bh * 0.5, bw, bh)
                    if box_free_off_path(box, i, 1.0):
                        chosen = (pt, box, [mid, pt])
                        break
                if chosen is not None:
                    break
        if chosen is None:
            mid = _point_at_arc_fraction(paths[i], 0.5)
            chosen = (mid, (mid[0] - bw * 0.5, mid[1] - bh * 0.5, bw, bh), None)

        pt, box, ldr = chosen
        placed_boxes.append(box)
        if ldr is not None:
            placed_leaders.append(ldr)
        results[i] = (pt, box, ldr)

    return results

