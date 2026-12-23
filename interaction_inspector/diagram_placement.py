"""Bounded, deterministic assignment search before contact paths are drawn.

Residues are indivisible chemical drawings. Candidate assignments never change
their atoms, source bonds, contacts or endpoints. A cheap port-based search is
followed by comparison of complete routed plans, including the original plan.
"""

import math

from .diagram_routes import pair_metrics, route_metrics, _path_aabb, path_bends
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
    return crossings, round(sum(math.dist(a, b) for a, b in paths), 6)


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
    return (blocked, metrics["crossings"], round(metrics["shared_length"], 6), round(length, 6))


def _plan_quality(plan):
    blocked, crossings, shared, length = routed_objective(plan)
    bends = sum(path_bends(c["points"]) for c in plan.get("contacts", []))
    rec_nodes = sum(1 for n in plan.get("fragments", ()) if n.get("role") == "receptor")
    return blocked, round(length+18.*bends+CROSSING_COST*crossings+2.*shared+240.*rec_nodes, 6), crossings, shared, length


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

