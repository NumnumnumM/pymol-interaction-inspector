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
    hits, overlaps, shared = [], 0, 0.
    common = [a for a in (first[0], first[-1])
              if any(_same(a, b) for b in (second[0], second[-1]))]
    for a, b in zip(first, first[1:]):
        r = _sub(b, a)
        rr = r[0]*r[0]+r[1]*r[1]
        if rr < _EPS:
            continue
        for c, d in zip(second, second[1:]):
            if (max(a[0], b[0])+_EPS < min(c[0], d[0]) or
                    max(c[0], d[0])+_EPS < min(a[0], b[0]) or
                    max(a[1], b[1])+_EPS < min(c[1], d[1]) or
                    max(c[1], d[1])+_EPS < min(a[1], b[1])):
                continue
            s, ca = _sub(d, c), _sub(c, a)
            denominator = _cross(r, s)
            if abs(denominator) < _EPS:
                if abs(_cross(ca, r)) > _EPS:
                    continue
                tc = (ca[0]*r[0]+ca[1]*r[1])/rr
                da = _sub(d, a)
                td = (da[0]*r[0]+da[1]*r[1])/rr
                length = (min(1., max(tc, td))-max(0., min(tc, td)))*math.sqrt(rr)
                if length > 1.e-4:
                    overlaps += 1
                    shared += length
                continue
            t, u = _cross(ca, s)/denominator, _cross(ca, r)/denominator
            if -_EPS <= t <= 1.+_EPS and -_EPS <= u <= 1.+_EPS:
                point = (a[0]+t*r[0], a[1]+t*r[1])
                if not any(_same(point, p) for p in common+hits):
                    hits.append(point)
    return len(hits), overlaps, shared


def route_metrics(contacts):
    """Count actual intersections/overlaps for a plan or a list of paths."""
    paths = [c["points"] if isinstance(c, dict) else c for c in contacts]
    crossings, overlaps, length = 0, 0, 0.
    for i, first in enumerate(paths):
        _layout_checkpoint()
        for second in paths[i+1:]:
            c, o, shared = pair_metrics(first, second)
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
