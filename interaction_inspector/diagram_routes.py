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
    boxes = [box for node in nodes for box in (node["bounds"], node["title"]["bounds"])]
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
