"""Bounded, deterministic assignment search before contact paths are drawn.

Residues are indivisible chemical drawings. Candidate assignments never change
their atoms, source bonds, contacts or endpoints. A cheap port-based search is
followed by comparison of complete routed plans, including the original plan.
"""

import math

from .diagram_routes import (pair_metrics, route_metrics, _self_crossings, _path_aabb,
                             visual_route_cost, path_bends, simplify_contact_routes)
from .diagram_routes import CROSSING_COST, _EPS, _layout_checkpoint


def port_objective(paths):
    """Real chemical attachment ports, scored by intersections then length."""
    _layout_checkpoint()
    n = len(paths)
    aabbs = [_path_aabb(p) for p in paths]
    eps = _EPS
    crossings = 0
    for i in range(n):
        aabb_i = aabbs[i]
        if aabb_i is None:
            continue
        a = paths[i]
        ax0, ay0, ax1, ay1 = aabb_i
        for j in range(i+1, n):
            aabb_j = aabbs[j]
            if aabb_j is None:
                continue
            bx0, by0, bx1, by1 = aabb_j
            if ax1+eps < bx0 or bx1+eps < ax0 or ay1+eps < by0 or by1+eps < ay0:
                continue
            crossings += pair_metrics(a, paths[j])[0]
    return crossings, sum(math.dist(a, b) for a, b in paths)


def swapped_orders(order):
    """Nearby exchanges first, followed by longer exchanges and cyclic moves."""
    order = tuple(order)
    for distance in range(1, len(order)):
        for i in range(len(order)-distance):
            j = i+distance
            trial = list(order)
            trial[i], trial[j] = trial[j], trial[i]
            yield tuple(trial)
    if len(order) > 2:
        yield tuple(reversed(order))
        for shift in range(1, min(len(order), 8)):
            yield order[shift:]+order[:shift]


def search_assignments(initial, neighbours, score, limit=80, rounds=2, keep=4):
    """Find a small deterministic shortlist without factorial enumeration."""
    values = {initial: score(initial)}
    current = initial
    for _ in range(rounds):
        previous = current
        for candidate in neighbours(current):
            _layout_checkpoint()
            if candidate not in values:
                if len(values) >= limit:
                    break
                values[candidate] = score(candidate)
        current = min(values, key=lambda value: (values[value], repr(value)))
        if current == previous or len(values) >= limit:
            break
    ranked = sorted(values, key=lambda value: (values[value], repr(value)))
    # The original assignment is always evaluated by the routed comparison.
    return [initial]+[state for state in ranked if state != initial][:max(0, keep-1)]


def routed_objective(plan):
    contacts = plan.get("contacts", [])
    metrics = route_metrics(contacts)
    length = sum(math.dist(a, b) for c in contacts
                 for a, b in zip(c["points"], c["points"][1:]))
    diagnostics = plan.get("diagnostics", {})
    blocked = sum(diagnostics.get(key, 0) for key in
                  ("node_overlaps", "label_overlaps", "route_obstacles"))
    return (blocked, metrics["crossings"], metrics["shared_length"], length)


def _plan_quality(plan):
    blocked, crossings, shared, length = routed_objective(plan)
    bends = sum(path_bends(c["points"]) for c in plan.get("contacts", []))
    rec_nodes = sum(1 for n in plan.get("fragments", ()) if n.get("role") == "receptor")
    return blocked, length+18.*bends+CROSSING_COST*crossings+2.*shared+240.*rec_nodes, crossings, shared, length


def _linear_free_fractions(start, end, boxes, padding=(0., 0.)):
    """Sample exact free segment intervals as well as a bounded uniform grid."""
    intervals = []
    for x, y, w, h in boxes:
        lo, hi = 0., 1.
        for origin, delta, lower, upper in ((start[0], end[0]-start[0], x-padding[0], x+w+padding[0]),
                                           (start[1], end[1]-start[1], y-padding[1], y+h+padding[1])):
            if abs(delta) < 1.e-9:
                if not lower <= origin <= upper:
                    lo, hi = 1., 0.
                    break
            else:
                first, last = sorted(((lower-origin)/delta, (upper-origin)/delta))
                lo, hi = max(lo, first), min(hi, last)
        if lo <= hi:
            intervals.append((lo, hi))
    events = sorted({0., 1.} | {t for interval in intervals for t in interval})
    values = {i/40. for i in range(1, 40)}
    values.update((a+b)/2 for a, b in zip(events, events[1:]) if b-a > 1.e-6
                  and not any(lo <= (a+b)/2 <= hi for lo, hi in intervals))
    return sorted(values, key=lambda f: (abs(f-.5), f))


def _straighten_number_anchors(contacts, fixed, reserves, width, height, segment_box,
                               route=None, allow_offset=False, crossing_budget=None):
    """Put numbers on clear chemical endpoint segments, rather than vice versa.

    A finite dense set includes positions near either endpoint; short contacts
    often have only a narrow free interval between the chemical drawings.
    Numbers remain outside all structures/titles and all foreign contact paths.
    """
    def overlap(a, b):
        return (a[0] < b[0]+b[2]+2. and a[0]+a[2] > b[0]-2.
                and a[1] < b[1]+b[3]+2. and a[1]+a[3] > b[1]-2.)
    changed = 0
    current_crossings = route_metrics(contacts)["crossings"]
    for _pass in range(2):
        moved = False
        order = sorted(range(len(contacts)), key=lambda i: (
            -(sum(math.dist(a, b) for a, b in zip(contacts[i]["points"], contacts[i]["points"][1:]))
              -math.dist(contacts[i]["points"][0], contacts[i]["points"][-1])), contacts[i]["index"]))
        for i in order:
            contact = contacts[i]
            start, end = contact["points"][0], contact["points"][-1]
            others = contacts[:i]+contacts[i+1:]
            avoid = fixed[i]+[other["label_bounds"] for other in others]
            if any(segment_box(start, end, obstacle) for obstacle in avoid):
                continue
            if any(any(pair_metrics([start, end], other["number_leader"])[:2])
                   for other in others if other.get("number_leader")):
                continue
            old_pairs = [pair_metrics(contact["points"], other["points"]) for other in others]
            new_pairs = [pair_metrics([start, end], other["points"]) for other in others]
            crossing_change = sum(p[0] for p in new_pairs)-sum(p[0] for p in old_pairs)
            if crossing_budget is not None and current_crossings+crossing_change > crossing_budget:
                continue
            old_cost = visual_route_cost(contact["points"], sum(p[0] for p in old_pairs), sum(p[2] for p in old_pairs))
            new_cost = visual_route_cost([start, end], sum(p[0] for p in new_pairs), sum(p[2] for p in new_pairs))
            if new_cost >= old_cost-1.e-6:
                continue
            bw, bh = contact["label_bounds"][2:]
            fractions = _linear_free_fractions(start, end,
                reserves+[other["label_bounds"] for other in others], (bw/2+2., bh/2+2.))
            placed = False
            for fraction in fractions:
                point = (start[0]+(end[0]-start[0])*fraction, start[1]+(end[1]-start[1])*fraction)
                box = (point[0]-bw/2, point[1]-bh/2, bw, bh)
                if (box[0] < 4 or box[1] < 4 or box[0]+bw > width-4 or box[1]+bh > height-4
                        or any(overlap(box, b) for b in reserves+[other["label_bounds"] for other in others])):
                    continue
                if any(segment_box(a, b, box) for other in others
                       for path in [other["points"]]+([other["number_leader"]] if other.get("number_leader") else [])
                       for a, b in zip(path, path[1:])):
                    continue
                contact["label"], contact["label_bounds"] = point, box
                contact["points"] = [start, point, end]
                contact.pop("number_offset", None)
                contact.pop("number_leader", None)
                changed += 1
                current_crossings += crossing_change
                moved = True
                placed = True
                break
            if placed or not allow_offset or route is None:
                continue
            # A short chemical gap may fit a line but not a full number disc.
            # Keep that interaction straight and put its number immediately
            # beside it, joined by a separate short, thin association leader.
            dx, dy = end[0]-start[0], end[1]-start[1]
            distance = math.hypot(dx, dy) or 1.
            normal = (-dy/distance, dx/distance)
            directions = [normal, (-normal[0], -normal[1])]+[
                (math.cos(a*math.pi/4), math.sin(a*math.pi/4)) for a in range(8)]
            leader_avoid = reserves+[other["label_bounds"] for other in others]
            projections = _linear_free_fractions(start, end, leader_avoid)
            proposals = []
            for amount in (20., 28., 36., 44., 56.):
                for fraction in projections:
                    projection = (start[0]+dx*fraction, start[1]+dy*fraction)
                    if any(segment_box(projection, projection, box) for box in leader_avoid):
                        continue
                    for ux, uy in directions:
                        point = (projection[0]+ux*amount, projection[1]+uy*amount)
                        box = (point[0]-bw/2, point[1]-bh/2, bw, bh)
                        if (box[0] < 4 or box[1] < 4 or box[0]+bw > width-4 or box[1]+bh > height-4
                                or any(overlap(box, b) for b in leader_avoid)):
                            continue
                        if any(segment_box(a, b, box) for other in others
                               for path in [other["points"]]+([other["number_leader"]] if other.get("number_leader") else [])
                               for a, b in zip(path, path[1:])):
                            continue
                        hits = sum(segment_box(projection, point, b) for b in leader_avoid)
                        proposals.append((amount+hits*8.+abs(fraction-.5)*4., amount, projection, point, box))
            ranked = sorted(proposals)
            # Cover every small-offset band; a crowded nearest band must not
            # exhaust all attempts before a legal neighbouring band is tried.
            shortlist = ranked[:16]
            for amount in (20., 28., 36., 44., 56.):
                for proposal in [p for p in ranked if p[1] == amount][:4]:
                    if proposal not in shortlist:
                        shortlist.append(proposal)
            for _cost, _amount, projection, point, box in sorted(shortlist):
                leader = route(projection, point, leader_avoid, width, height)
                leader_length = sum(math.dist(a, b) for a, b in zip(leader, leader[1:]))
                if (leader_length > 72. or any(segment_box(a, b, obstacle)
                        for a, b in zip(leader, leader[1:]) for obstacle in leader_avoid)):
                    continue
                if any(any(pair_metrics(leader, path)[:2]) for other in others
                       for path in [other["points"]]+([other["number_leader"]] if other.get("number_leader") else [])):
                    continue
                contact["label"], contact["label_bounds"] = point, box
                contact["points"] = [start, projection, end]
                contact["number_offset"], contact["number_leader"] = True, leader
                changed += 1
                current_crossings += crossing_change
                moved = True
                break
        if not moved:
            break
    return changed


def refine_contact_labels(contacts, obstacles, label_reserves, width, height, segment_box, route=None):
    """Reconsider crowded number anchors using clear, short two-leg paths.

    The fixed source endpoints and displayed contact number never move. Only
    a number's position, reserved rectangle and its matching path change as a
    unit. Bodies and foreign numbers remain hard obstacles; intersections
    compete with real line length and bends, rather than forcing long loops.
    """
    def overlap(a, b, pad=3.):
        return (a[0] < b[0]+b[2]+pad and a[0]+a[2] > b[0]-pad
                and a[1] < b[1]+b[3]+pad and a[1]+a[3] > b[1]-pad)
    labels = [c["label_bounds"] for c in contacts]
    fixed = [[box for box in boxes if box not in labels] for boxes in obstacles]
    def pair_cost(path, others):
        aabb = _path_aabb(path)
        if aabb is None:
            return 0, 0.0
        ax0, ay0, ax1, ay1 = aabb
        eps = _EPS
        cross_sum, shared_sum = 0, 0.0
        for other in others:
            oa = _path_aabb(other["points"])
            if oa is None or ax1+eps < oa[0] or oa[2]+eps < ax0 or ay1+eps < oa[1] or oa[3]+eps < ay0:
                continue
            m = pair_metrics(path, other["points"])
            cross_sum += m[0]
            shared_sum += m[2]
        return cross_sum, round(shared_sum, 6)
    crossing_budget = route_metrics(contacts)["crossings"]+1
    improved = _straighten_number_anchors(contacts, fixed, label_reserves, width, height,
                                          segment_box, crossing_budget=crossing_budget)
    straightened, repaired = improved, 0
    for _pass in range(2):
        costs = [pair_cost(c["points"], contacts[:i]+contacts[i+1:]) for i, c in enumerate(contacts)]
        order = sorted(range(len(contacts)), key=lambda i: (-costs[i][0], -costs[i][1], contacts[i]["index"]))[:12]
        changed = False
        for i in order:
            contact = contacts[i]
            others = contacts[:i]+contacts[i+1:]
            start, end = contact["points"][0], contact["points"][-1]
            old_length = sum(math.dist(a, b) for a, b in zip(contact["points"], contact["points"][1:]))
            cost = pair_cost(contact["points"], others)
            current_crossings = route_metrics(contacts)["crossings"]
            avoid = fixed[i]+[c["label_bounds"] for c in others]
            old_hits = sum(segment_box(a, b, box) for a, b in zip(contact["points"], contact["points"][1:]) for box in avoid)
            if not cost[0] and not cost[1] and not old_hits and old_length <= math.dist(start, end)*1.08:
                continue
            bw, bh = contact["label_bounds"][2:]
            dx, dy = end[0]-start[0], end[1]-start[1]
            distance = math.hypot(dx, dy) or 1.
            nx, ny = -dy/distance, dx/distance
            best, best_score = None, (old_hits, visual_route_cost(contact["points"], *cost), *cost, old_length)
            for fraction in (.5, .35, .65, .2, .8):
                for offset in (0., 24., -24., 48., -48., 72., -72., 108., -108.):
                    point = (start[0]+dx*fraction+nx*offset, start[1]+dy*fraction+ny*offset)
                    box = (point[0]-bw/2, point[1]-bh/2, bw, bh)
                    if (box[0] < 4 or box[1] < 4 or box[0]+bw > width-4 or box[1]+bh > height-4
                            or any(overlap(box, b) for b in label_reserves+[c["label_bounds"] for c in others])):
                        continue
                    if any(segment_box(a, b, box) for other in others
                           for a, b in zip(other["points"], other["points"][1:])):
                        continue
                    path = [start, point, end]
                    if any(segment_box(a, b, obstacle) for a, b in zip(path, path[1:]) for obstacle in avoid):
                        continue
                    length = math.dist(start, point)+math.dist(point, end)
                    if length > old_length*1.12+12:
                        continue
                    candidate_cost = pair_cost(path, others)
                    if current_crossings+candidate_cost[0]-cost[0] > crossing_budget and not old_hits:
                        continue
                    score = (0, visual_route_cost(path, *candidate_cost), *candidate_cost, length)
                    if score < best_score:
                        best, best_score = (point, box, path), score
            if best is not None:
                contact["label"], contact["label_bounds"], contact["points"] = best
                improved += 1
                changed = True
        if not changed:
            break
    # Two crowded anchors can lock each other in place. Exchanging their
    # existing free rectangles changes no unrelated label geometry; reroute
    # both contacts and accept the transaction only by a complete graph score.
    if route is not None:
        def global_score():
            avoided = [fixed[i]+[other["label_bounds"] for j, other in enumerate(contacts) if i != j]
                       for i in range(len(contacts))]
            hits = sum(segment_box(a, b, box) for contact, boxes in zip(contacts, avoided)
                       for a, b in zip(contact["points"], contact["points"][1:]) for box in boxes)
            metric = route_metrics(contacts)
            length = sum(math.dist(a, b) for c in contacts for a, b in zip(c["points"], c["points"][1:]))
            burden = length+18.*sum(path_bends(c["points"]) for c in contacts)+CROSSING_COST*metric["crossings"]+2.*metric["shared_length"]
            return hits, burden, metric["crossings"], metric["shared_length"], length
        current_score = global_score()
        conflicting = []
        for i, first in enumerate(contacts):
            for j in range(i+1, len(contacts)):
                metrics = pair_metrics(first["points"], contacts[j]["points"])
                if metrics[0] or metrics[1]:
                    conflicting.append((-metrics[0], -metrics[2], i, j))
        for _cross, _shared, i, j in sorted(conflicting)[:4]:
            first, second = contacts[i], contacts[j]
            if first["label_bounds"][2:] != second["label_bounds"][2:]:
                continue
            originals = [(c["label"], c["label_bounds"], c["points"]) for c in (first, second)]
            first["label"], first["label_bounds"] = originals[1][:2]
            second["label"], second["label_bounds"] = originals[0][:2]
            for k, contact in ((i, first), (j, second)):
                avoid = fixed[k]+[other["label_bounds"] for n, other in enumerate(contacts) if n != k]
                start, end = contact["points"][0], contact["points"][-1]
                contact["points"] = route(start, contact["label"], avoid, width, height)+route(
                    contact["label"], end, avoid, width, height)[1:]
            candidate_score = global_score()
            loop_safe = all(_self_crossings(c["points"]) <= _self_crossings(original[2])
                            for c, original in zip((first, second), originals))
            if (loop_safe and candidate_score < current_score and
                    (candidate_score[2] <= crossing_budget or candidate_score[0] < current_score[0])
                    and candidate_score[-1] <= current_score[-1]*1.12+12.):
                current_score = candidate_score
                improved += 2
            else:
                for contact, original in zip((first, second), originals):
                    contact["label"], contact["label_bounds"], contact["points"] = original
        # The initial visibility pass can have rejected a clear detour solely
        # because it introduces one crossing. A foreign number/body hit is
        # worse: repair against the final label rectangles before comparing
        # whole assignments. No label or unrelated contact moves here.
        for i, contact in enumerate(contacts):
            avoid = fixed[i]+[other["label_bounds"] for j, other in enumerate(contacts) if i != j]
            if not any(segment_box(a, b, box) for a, b in zip(contact["points"], contact["points"][1:]) for box in avoid):
                continue
            old_path = contact["points"]
            start, end = old_path[0], old_path[-1]
            point = contact["label"]
            contact["points"] = route(start, point, avoid, width, height)+route(point, end, avoid, width, height)[1:]
            candidate_score = global_score()
            if candidate_score < current_score and _self_crossings(contact["points"]) <= _self_crossings(old_path):
                current_score = candidate_score
                repaired += 1
            else:
                contact["points"] = old_path
    # Labels no longer need to force the original V-shaped number location.
    # Finish with exact collinear culling and obstacle-aware vertex shortcuts.
    second_straightened = _straighten_number_anchors(contacts, fixed, label_reserves, width, height,
                                                   segment_box, route=route, allow_offset=True,
                                                   crossing_budget=crossing_budget)
    improved += second_straightened
    straightened += second_straightened
    current_avoids = [fixed[i]+[other["label_bounds"] for j, other in enumerate(contacts) if i != j]
                      for i in range(len(contacts))]
    simplified = simplify_contact_routes(contacts, current_avoids, segment_box, crossing_budget=crossing_budget)
    metrics = route_metrics(contacts)
    hits = sum(segment_box(a, b, box) for contact, boxes in zip(contacts, current_avoids)
               for a, b in zip(contact["points"], contact["points"][1:]) for box in boxes)
    return {**{key+"_after": value for key, value in metrics.items()},
            "route_obstacles": hits, "route_obstacles_after": hits,
            "number_anchors_improved": improved, "straight_number_anchors": straightened,
            "routes_simplified": simplified, "final_routes_repaired": repaired}


def choose_routed_assignment(initial, candidates, build, max_extra=3):
    """Keep the best actual plan, limiting both work and excessive detours.

    Lower intersections may trade a small amount of path length, but never
    increase the baseline length by more than 12 percent plus six pixels per
    contact. A shorter graph therefore cannot be bought by deleting records.
    """
    original_error = None
    try:
        baseline = build(initial)
    except ValueError as error:
        baseline, original_error = None, error
    baseline_score = routed_objective(baseline) if baseline is not None else None
    baseline_quality = _plan_quality(baseline) if baseline is not None else None
    best, best_state, best_score = baseline, initial, baseline_score
    best_quality = baseline_quality
    evaluated = int(baseline is not None)
    attempts = 1
    tried = {initial}
    for candidate in candidates:
        _layout_checkpoint()
        if candidate == initial:
            continue
        if evaluated >= max_extra+1:
            break
        attempts += 1
        tried.add(candidate)
        try:
            plan = build(candidate)
        except ValueError:
            # Another assignment can fit outward names at the same canvas,
            # even if the original slot order has no feasible label packing.
            continue
        evaluated += 1
        score = routed_objective(plan)
        quality = _plan_quality(plan)
        limit = (baseline_score[-1]*1.12+6*len(baseline.get("contacts", []))
                 if baseline_score is not None else float("inf"))
        cross_safe = (baseline_score is None or score[1] <= baseline_score[1]+1
                      or score[0] < baseline_score[0])
        if cross_safe and score[-1] <= limit and (best_quality is None or quality < best_quality):
            best, best_state, best_score = plan, candidate, score
            best_quality = quality
    if best is None:
        raise original_error or ValueError("No feasible residue assignment")
    best.setdefault("diagnostics", {}).update(
        placement_evaluations=evaluated, placement_attempts=attempts,
        placement_baseline_feasible=baseline is not None,
        placement_changed=best_state != initial,
        placement_crossings_before=baseline_score[1] if baseline_score is not None else None,
        placement_crossings_after=best_score[1],
        placement_length_before=round(baseline_score[-1], 6) if baseline_score is not None else None,
        placement_length_after=round(best_score[-1], 6))
    return best


def optimize_cyclic_order_2opt(keys, anchors_by_key, slot_points, *, max_passes=6):
    """Fast incremental O(N) cyclic 2-opt crossing & length minimizer on anchor->slot rays.

    Decoupled completely from fragment geometry rebuilds: evaluates all N cyclic
    rotations of *keys*, then performs full 2-opt swaps and adjacent 3-cycles
    using incremental per-slot crossing deltas (O(N) per swap instead of O(N^2)),
    avoiding the limit=80 budget starvation of blind search_assignments.
    """
    n = len(keys)
    if n <= 1:
        return tuple(keys)
    eps = _EPS

    def make_slot_rays(key, slot_idx):
        sp = slot_points[slot_idx]
        rays = []
        aabbs = []
        tot = 0.0
        for ap in anchors_by_key[key]:
            rays.append((ap, sp))
            ax, ay = ap
            bx, by = sp
            aabbs.append((ax if ax < bx else bx, ay if ay < by else by,
                          bx if bx > ax else ax, by if by > ay else ay))
            tot += math.dist(ap, sp)
        return tuple(rays), tuple(aabbs), tot

    ray_cache = {}

    def get_rays(key, slot_idx):
        ck = (key, slot_idx)
        entry = ray_cache.get(ck)
        if entry is None:
            entry = make_slot_rays(key, slot_idx)
            ray_cache[ck] = entry
        return entry

    def pair_slot_cross(k1, s1, k2, s2):
        r1, ab1, _ = get_rays(k1, s1)
        r2, ab2, _ = get_rays(k2, s2)
        c = 0
        for p1, (ax0, ay0, ax1, ay1) in zip(r1, ab1):
            for p2, (bx0, by0, bx1, by1) in zip(r2, ab2):
                if ax1 + eps < bx0 or bx1 + eps < ax0 or ay1 + eps < by0 or by1 + eps < ay0:
                    continue
                c += pair_metrics(p1, p2)[0]
        return c

    def full_eval(order):
        cross = 0
        length = 0.0
        for i in range(n):
            _, _, l_i = get_rays(order[i], i)
            length += l_i
            for j in range(i + 1, n):
                cross += pair_slot_cross(order[i], i, order[j], j)
        return cross, length

    # 1. Pick optimal cyclic rotation of initial boundary-projected order.
    best_order = list(keys)
    best_cross, best_len = full_eval(best_order)
    for shift in range(1, n):
        _layout_checkpoint()
        rot = list(keys[shift:]) + list(keys[:shift])
        rc, rl = full_eval(rot)
        if (rc, round(rl, 6)) < (best_cross, round(best_len, 6)):
            best_order, best_cross, best_len = rot, rc, rl

    # 2. Build N x N pairwise crossing matrix for O(N) incremental swap deltas!
    order = best_order
    mat = [[0] * n for _ in range(n)]
    lens = [get_rays(order[i], i)[2] for i in range(n)]
    cur_cross = 0
    for i in range(n):
        for j in range(i + 1, n):
            c = pair_slot_cross(order[i], i, order[j], j)
            mat[i][j] = mat[j][i] = c
            cur_cross += c
    cur_len = sum(lens)

    for _pass in range(max_passes):
        _layout_checkpoint()
        improved = False
        for i in range(n):
            for j in range(i + 1, n):
                ki, kj = order[i], order[j]
                # Old contribution of slots i and j.
                old_c = -mat[i][j]
                for m in range(n):
                    if m != i:
                        old_c += mat[i][m]
                    if m != j:
                        old_c += mat[j][m]
                # New contribution with ki at slot j and kj at slot i.
                new_ij = pair_slot_cross(kj, i, ki, j)
                new_c = new_ij
                for m in range(n):
                    if m == i or m == j:
                        continue
                    km = order[m]
                    new_c += pair_slot_cross(kj, i, km, m)
                    new_c += pair_slot_cross(ki, j, km, m)
                new_li = get_rays(kj, i)[2]
                new_lj = get_rays(ki, j)[2]
                cand_cross = cur_cross - old_c + new_c
                cand_len = cur_len - lens[i] - lens[j] + new_li + new_lj
                if (cand_cross, round(cand_len, 6)) < (cur_cross, round(cur_len, 6) - 1e-5):
                    order[i], order[j] = kj, ki
                    lens[i], lens[j] = new_li, new_lj
                    mat[i][j] = mat[j][i] = new_ij
                    for m in range(n):
                        if m == i or m == j:
                            continue
                        km = order[m]
                        ci = pair_slot_cross(order[i], i, km, m)
                        cj = pair_slot_cross(order[j], j, km, m)
                        mat[i][m] = mat[m][i] = ci
                        mat[j][m] = mat[m][j] = cj
                    cur_cross, cur_len = cand_cross, cand_len
                    improved = True
        if not improved:
            break

    # 3. Final adjacent 3-cycle pass for tiny cyclic tangles.
    if n >= 3 and cur_cross > 0:
        for i in range(n):
            j, k = (i + 1) % n, (i + 2) % n
            a, b, c = order[i], order[j], order[k]
            for perm in ((b, c, a), (c, a, b)):
                trial = list(order)
                trial[i], trial[j], trial[k] = perm
                tc, tl = full_eval(trial)
                if (tc, round(tl, 6)) < (cur_cross, round(cur_len, 6) - 1e-5):
                    order, cur_cross, cur_len = trial, tc, tl
                    break

    return tuple(order)


def procrustes_align_2d(local_points, target_points):
    """Closed-form 2D Orthogonal Procrustes alignment across both planar reflections.

    Given matched lists of 2D ``local_points`` (raw fragment coordinates, Y-up)
    and ``target_points`` (screen-space targets converted to Y-up relative to
    centroid), returns ``[(flip, angle), ...]`` sorted by residual sum-of-squares.
    Runs in O(k) without discrete angle grids.
    """
    k = min(len(local_points), len(target_points))
    if k < 2:
        return [(1.0, 0.0), (-1.0, 0.0)]
    lx = sum(p[0] for p in local_points[:k]) / k
    ly = sum(p[1] for p in local_points[:k]) / k
    tx = sum(p[0] for p in target_points[:k]) / k
    ty = sum(p[1] for p in target_points[:k]) / k
    out = []
    for flip in (1.0, -1.0):
        dot = cross = 0.0
        for i in range(k):
            x = local_points[i][0] - lx
            y = flip * (local_points[i][1] - ly)
            u = target_points[i][0] - tx
            v = target_points[i][1] - ty
            dot += x * u + y * v
            cross += x * v - y * u
        angle = math.atan2(cross, dot) if (abs(dot) > 1e-12 or abs(cross) > 1e-12) else 0.0
        co, si = math.cos(angle), math.sin(angle)
        err = 0.0
        for i in range(k):
            x = local_points[i][0] - lx
            y = flip * (local_points[i][1] - ly)
            rx = co * x - si * y
            ry = si * x + co * y
            du = rx - (target_points[i][0] - tx)
            dv = ry - (target_points[i][1] - ty)
            err += du * du + dv * dv
        out.append((err, flip, angle))
    out.sort(key=lambda item: (round(item[0], 6), 0 if item[1] > 0 else 1))
    return [(flip, angle) for _err, flip, angle in out]

