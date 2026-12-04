"""Place horizontal chemical captions on a chosen side of a radial overview.

Caption rectangles are reserved before contact routes are built.  This module
only moves drawing nodes; source chemical coordinates and atom identities are
never read or changed.  Outer receptor captions face away from the contour;
inner peptide captions can face toward it without covering protected content.
The default remains outward for callers that do not supply a facing policy.
"""

import math

from .diagram_routes import _layout_checkpoint


class OutwardTitleSpaceError(ValueError):
    pass


def _overlap(a, b, pad=0.):
    return (a[0] < b[0]+b[2]+pad and a[0]+a[2] > b[0]-pad
            and a[1] < b[1]+b[3]+pad and a[1]+a[3] > b[1]-pad)


def _inside(box, width, height, pad=3.):
    return (box[0] >= pad and box[1] >= pad
            and box[0]+box[2] <= width-pad and box[1]+box[3] <= height-pad)


def _center(box):
    return box[0]+box[2]/2, box[1]+box[3]/2


def _corners(box):
    x, y, w, h = box
    return ((x, y), (x+w, y), (x, y+h), (x+w, y+h))


def _normal(body, center):
    x, y = _center(body)
    dx, dy = x-center[0], y-center[1]
    distance = math.hypot(dx, dy)
    # A central ligand is normally not passed to this function.  A genuinely
    # central fragment has no preferred radial direction; use a clear top.
    return (dx/distance, dy/distance) if distance > 1.e-8 else (0., -1.)


def title_is_outward(body, caption, center, tolerance=1.e-6):
    """Check the compact, independently measurable outward placement rule.

    The caption is outside its own chemical rectangle.  Its centre has a
    positive projection onto the radial vector, and is farther from the
    overview centre than its chemical fragment.  Top/bottom sectors require
    the entire caption to lie past the corresponding chemical edge.  Side
    sectors permit an outward diagonal when a long name cannot fit left/right.
    """
    if _overlap(body, caption, 2.):
        return False
    bx, by = _center(body)
    tx, ty = _center(caption)
    nx, ny = _normal(body, center)
    if (tx-bx)*nx+(ty-by)*ny <= tolerance:
        return False
    if math.dist((tx, ty), center) <= math.dist((bx, by), center)+tolerance:
        return False
    # A lower-sector name must never be put above the fragment (the old
    # failure), including the diagonals near the left and right canvas edges.
    if abs(ny) > 1.e-8 and (ty-by)*ny < -tolerance:
        return False
    if abs(ny) >= abs(nx):
        if ny > 0 and caption[1] < body[1]+body[3]+2.-tolerance:
            return False
        if ny < 0 and caption[1]+caption[3] > body[1]-2.+tolerance:
            return False
    return True


def title_is_inward(body, caption, center, tolerance=1.e-6):
    """Check that a clear caption faces the centre of its radial overview.

    This is a geometric rule rather than a role or colour test.  The caption
    must be outside its own chemistry, in the centre-facing half-plane, and
    nearer to the overview centre.  At the top and bottom poles it must clear
    the whole inner chemical edge; side sectors may use a tangent diagonal to
    avoid the protected trace and index.  A central fragment has no inner side.
    """
    if _overlap(body, caption, 2.):
        return False
    bx, by = _center(body)
    tx, ty = _center(caption)
    distance = math.dist((bx, by), center)
    if distance <= tolerance:
        return False
    nx, ny = (center[0]-bx)/distance, (center[1]-by)/distance
    if (tx-bx)*nx+(ty-by)*ny <= tolerance:
        return False
    if math.dist((tx, ty), center) >= distance-tolerance:
        return False
    if abs(ny) > 1.e-8 and (ty-by)*ny < -tolerance:
        return False
    if abs(ny) >= abs(nx):
        if ny > 0 and caption[1] < body[1]+body[3]+2.-tolerance:
            return False
        if ny < 0 and caption[1]+caption[3] > body[1]-2.+tolerance:
            return False
    return True


def _face_normal(body, center, inward=False):
    nx, ny = _normal(body, center)
    return (-nx, -ny) if inward else (nx, ny)


def _support_gap(body, caption, center, inward=False):
    nx, ny = _face_normal(body, center, inward)
    return (min(x*nx+y*ny for x, y in _corners(caption))
            - max(x*nx+y*ny for x, y in _corners(body)))


def _rectangle_gap(a, b):
    return math.hypot(max(0., a[0]-b[0]-b[2], b[0]-a[0]-a[2]),
                      max(0., a[1]-b[1]-b[3], b[1]-a[1]-a[3]))


def title_is_adjacent(body, caption, other_bodies=(), max_gap=24., tangent_pad=12.):
    """Check a caption's direct local association with its chemical structure.

    Text must sit near a body edge, with its centre aligned to that edge's
    span.  A nearby foreign structure must not be closer to the text than its
    owner.  This keeps association apparent without a separate leader line.
    """
    if _overlap(body, caption, 2.):
        return False
    gap = _rectangle_gap(body, caption)
    if gap > max_gap+1.e-6:
        return False
    bx, by = _center(body)
    tx, ty = _center(caption)
    above_below = caption[1]+caption[3] <= body[1] or caption[1] >= body[1]+body[3]
    left_right = caption[0]+caption[2] <= body[0] or caption[0] >= body[0]+body[2]
    aligned = (above_below and abs(tx-bx) <= body[2]/2+tangent_pad+1.e-6
               or left_right and abs(ty-by) <= body[3]/2+tangent_pad+1.e-6)
    return aligned and not any(_overlap(other, caption, gap)
                               and _rectangle_gap(other, caption)+1.e-6 < gap
                               for other in other_bodies)


def _segment_hits_box(a, b, box):
    lo, hi = 0., 1.
    dx, dy = b[0]-a[0], b[1]-a[1]
    for p, q in zip((-dx, dx, -dy, dy),
                    (a[0]-box[0], box[0]+box[2]-a[0],
                     a[1]-box[1], box[1]+box[3]-a[1])):
        if abs(p) < 1.e-10:
            if q < 0:
                return False
        elif p < 0:
            lo = max(lo, q/p)
        else:
            hi = min(hi, q/p)
        if lo > hi:
            return False
    return True


def _soft_hits(box, paths):
    return sum(any(_segment_hits_box(a, b, box) for a, b in zip(path, path[1:]))
               for path in paths)


def _candidate_boxes(node, center, width, height, extended=False, soft_paths=(), inward=False):
    body = node["bounds"]
    tw, th = float(node["title"]["bounds"][2]), 20.
    if not math.isfinite(tw) or tw <= 0 or tw > width-6:
        return []
    bx, by = _center(body)
    nx, ny = _face_normal(body, center, inward)
    cx = float(node.get("center", (bx, by))[0])
    offsets = (0., -12., 12., -24., 24., -40., 40., -64., 64., -96., 96.)
    points = []
    # First consider horizontal names beyond the exact radial support plane.
    support = max((x-bx)*nx+(y-by)*ny for x, y in _corners(body))
    extent = abs(nx)*tw/2+abs(ny)*th/2
    for gap in (3., 4., 8., 12., 16., 20., 24.):
        distance = support+extent+gap
        for tangent in (0., -24., 24., -48., 48.):
            points.append((bx+nx*distance-ny*tangent,
                           by+ny*distance+nx*tangent))
    # Axis-aligned facing edges are often closer and easier to associate than
    # a strict support-plane solution for a diagonal, wide text rectangle.
    vertical = ("bottom",) if ny > 1.e-8 else ("top",) if ny < -1.e-8 else ("top", "bottom")
    horizontal = ("right",) if nx >= 0 else ("left",)
    sides = vertical+horizontal if abs(ny) >= abs(nx) else horizontal+vertical
    gaps = (3., 4., 8., 12., 16., 20., 24.)
    for side in sides:
        for gap in gaps:
            for offset in offsets:
                if side in ("top", "bottom"):
                    # Clamping only the tangential coordinate keeps a caption
                    # on the requested edge, while respecting the canvas.
                    x = min(max(cx+offset, tw/2+3), width-tw/2-3)
                    y = body[1]-gap-th/2 if side == "top" else body[1]+body[3]+gap+th/2
                else:
                    x = body[0]-gap-tw/2 if side == "left" else body[0]+body[2]+gap+tw/2
                    y = min(max(by+offset, th/2+3), height-th/2-3)
                points.append((x, y))
    seen, candidates = set(), []
    faces = title_is_inward if inward else title_is_outward
    for x, y in points:
        key = round(x, 5), round(y, 5)
        if key in seen:
            continue
        seen.add(key)
        box = (x-tw/2, y-th/2, tw, th)
        if (not _inside(box, width, height) or not faces(body, box, center)
                or not title_is_adjacent(body, box)):
            continue
        gap = _rectangle_gap(body, box)
        projection = (x-bx)*nx+(y-by)*ny
        tangent = abs(-(x-bx)*ny+(y-by)*nx)
        diagonal = projection-extent-support < 2.
        score = (gap+.34*tangent+.025*math.dist((x, y), (bx, by))
                 +12.*diagonal)
        candidates.append((score, box, projection))
    candidates.sort(key=lambda value: (value[0], value[1][1], value[1][0]))
    return candidates


def _obstacle_index(boxes):
    """Index drawing rectangles; a caption only needs nearby exact checks."""
    cells = {}
    for index, (x, y, width, height) in enumerate(boxes):
        for col in range(math.floor(x/128.), math.floor((x+width)/128.)+1):
            for row in range(math.floor(y/128.), math.floor((y+height)/128.)+1):
                cells.setdefault((col, row), []).append(index)
    return cells


def _near_obstacles(box, cells, pad):
    x, y, width, height = box
    found = set()
    for col in range(math.floor((x-pad)/128.), math.floor((x+width+pad)/128.)+1):
        for row in range(math.floor((y-pad)/128.), math.floor((y+height+pad)/128.)+1):
            found.update(cells.get((col, row), ()))
    return sorted(found)


def _clear_candidates(node, all_nodes, core, center, width, height, extended=False, soft_paths=(),
                      inward=False, candidate_cache=None):
    chemical = tuple(tuple(n["bounds"]) for n in all_nodes)+((tuple(core),) if core else ())
    own_index = next(i for i, n in enumerate(all_nodes) if n is node)
    index_key = ("obstacles", chemical)
    if candidate_cache is None:
        cells = _obstacle_index(chemical)
    else:
        if index_key not in candidate_cache:
            candidate_cache[index_key] = _obstacle_index(chemical)
        cells = candidate_cache[index_key]
    cache_key = (tuple(node["bounds"]), float(node["title"]["bounds"][2]),
                 float(node.get("center", _center(node["bounds"]))[0]),
                 tuple(center), width, height, inward)
    if candidate_cache is None:
        options = _candidate_boxes(node, center, width, height, extended, soft_paths, inward=inward)
    else:
        if cache_key not in candidate_cache:
            candidate_cache[cache_key] = _candidate_boxes(node, center, width, height, extended, soft_paths,
                                                         inward=inward)
        options = candidate_cache[cache_key]
    clear = []
    for candidate in options:
        _layout_checkpoint()
        box = candidate[1]
        gap_key = ("gap", tuple(node["bounds"]), box)
        if candidate_cache is None:
            gap = _rectangle_gap(node["bounds"], box)
        else:
            if gap_key not in candidate_cache:
                candidate_cache[gap_key] = _rectangle_gap(node["bounds"], box)
            gap = candidate_cache[gap_key]
        blocked = False
        # Own-edge alignment and the 24px limit were already verified when
        # generating this raw candidate.  A grid query is only a broad phase;
        # every nearby body/core still receives the same exact rectangle test.
        for i in _near_obstacles(box, cells, max(3., gap)):
            obstacle = chemical[i]
            if _overlap(box, obstacle, 3.):
                blocked = True
                break
            if (i != own_index and i < len(all_nodes) and gap > 3.+1.e-6
                    and _overlap(obstacle, box, gap)
                    and _rectangle_gap(obstacle, box)+1.e-6 < gap):
                blocked = True
                break
        if not blocked:
            clear.append(candidate)
    # Contact corridors are a preference, not a hard obstacle.  Score them
    # only after chemical/core clearance; most trial boxes are rejected above.
    # The box cache remains valid as neighbouring bodies move because these
    # source endpoint paths stay fixed for this placement call.
    weighted = []
    for score, box, projection in clear:
        soft_key = ("soft", box)
        if candidate_cache is None:
            hits = _soft_hits(box, soft_paths)
        else:
            if soft_key not in candidate_cache:
                candidate_cache[soft_key] = _soft_hits(box, soft_paths)
            hits = candidate_cache[soft_key]
        weighted.append((score+(18. if inward else 200.)*hits, box, projection))
    weighted.sort(key=lambda value: (value[0], value[1][1], value[1][0]))
    return weighted


def _shifts():
    shifts = {(float(x), float(y)) for x in (-10, -5, 0, 5, 10)
              for y in (-10, -5, 0, 5, 10) if x or y}
    for radius in (16., 24., 32., 48., 64.):
        for step in range(16):
            angle = math.tau*step/16
            shifts.add((round(radius*math.cos(angle), 6), round(radius*math.sin(angle), 6)))
    return sorted(shifts, key=lambda p: (math.hypot(*p), abs(p[0]), p[1], p[0]))


def _try_micro_move(node, nodes, core, center, width, height, move, origin=None, visited=None,
                    soft_paths=(), inward=False, candidate_cache=None):
    if move is None:
        return False
    body = node["bounds"]
    foreign = [n["bounds"] for n in nodes if n is not node]+([core] if core else [])
    for dx, dy in _shifts():
        trial_center = node["center"][0]+dx, node["center"][1]+dy
        if origin is not None and math.dist(trial_center, origin) > 64.+1.e-6:
            continue
        if visited is not None and (round(trial_center[0], 5), round(trial_center[1], 5)) in visited:
            continue
        shifted = (body[0]+dx, body[1]+dy, body[2], body[3])
        if not _inside(shifted, width, height, 6.) or any(_overlap(shifted, b, 4.) for b in foreign):
            continue
        trial = dict(node, bounds=shifted,
                     center=(node["center"][0]+dx, node["center"][1]+dy))
        alternatives = [trial if n is node else n for n in nodes]
        options = _clear_candidates(trial, alternatives, core, center, width, height,
                                     extended=True, soft_paths=soft_paths, inward=inward,
                                     candidate_cache=candidate_cache)
        if not options:
            continue
        # Shifts are ordered by distance.  Every option already meets the hard
        # facing and local-association rules, so take the smallest feasible
        # whole-node clearance rather than searching progressively farther.
        move(node, dx, dy)
        return True
    return False


def _pack(candidates):
    """A small forward-checking search avoids order-dependent label dead ends."""
    budget = [1600]

    def visit(pending, chosen):
        _layout_checkpoint()
        budget[0] -= 1
        if budget[0] < 0:
            return None
        if not pending:
            return chosen
        index = min(pending, key=lambda i: (len(pending[i]), i))
        options = pending[index]
        for candidate in options[:10]:
            box = candidate[1]
            rest = {i: [c for c in choices if not _overlap(box, c[1], 3.)]
                    for i, choices in pending.items() if i != index}
            if any(not choices for choices in rest.values()):
                continue
            result = visit(rest, dict(chosen, **{str(index): candidate}))
            if result is not None:
                return result
        return None

    result = visit({i: options for i, options in enumerate(candidates)}, {})
    return None if result is None else {int(i): value for i, value in result.items()}


def _try_conflict_move(nodes, candidates, core, center, width, height, move,
                       inward, origins, visits, soft_paths, candidate_cache):
    """Open a shared caption gap without moving otherwise valid names far away."""
    if move is None:
        return False
    constrained = sorted(range(len(nodes)), key=lambda i: (len(candidates[i]), i))[:6]
    trials = sorted((math.hypot(dx, dy), i, dx, dy) for i in constrained
                    for dx, dy in _shifts())
    # This is only a fallback after caption-only packing fails.  Small moves
    # of the most constrained bodies are tried first, with a strict work cap.
    for _distance, i, dx, dy in trials[:96]:
        _layout_checkpoint()
        node = nodes[i]
        point = node["center"][0]+dx, node["center"][1]+dy
        if math.dist(point, origins[i]) > 64.+1.e-6:
            continue
        if (round(point[0], 5), round(point[1], 5)) in visits[i]:
            continue
        body = node["bounds"]
        shifted = (body[0]+dx, body[1]+dy, body[2], body[3])
        foreign = [n["bounds"] for n in nodes if n is not node]+([core] if core else [])
        if not _inside(shifted, width, height, 6.) or any(_overlap(shifted, b, 4.) for b in foreign):
            continue
        trial = dict(node, bounds=shifted, center=point)
        alternatives = [trial if n is node else n for n in nodes]
        options = [_clear_candidates(n, alternatives, core, center, width, height,
                                    extended=True, soft_paths=soft_paths, inward=inward[j],
                                    candidate_cache=candidate_cache)
                   for j, n in enumerate(alternatives)]
        if not all(options) or _pack(options) is None:
            continue
        move(node, dx, dy)
        visits[i].add((round(point[0], 5), round(point[1], 5)))
        return True
    return False


def place_outward_titles(nodes, core, width, height, center=None, move=None, route=None,
                         soft_paths=None, inward_roles=(), inward_occurrences=()):
    """Reserve clear captions on each fragment's requested radial side.

    ``move`` is the caller's complete-node drawing translation function.  Only
    a bounded 64-pixel local shift is attempted when a caption otherwise has
    no clear position.  Raise rather than silently reversing a caption's side.
    The central small molecule is normally omitted from ``nodes`` and supplied
    as ``core`` together with its adjacent caption.
    ``route`` is retained for API compatibility.  Captions must be locally
    adjacent to their structures and never use association leaders.
    ``soft_paths`` are raw chemical-endpoint segments. Crossing these with a
    caption is penalized, preserving clear outward interaction channels where
    possible without weakening the hard caption/structure constraints.
    ``inward_roles`` selects depiction roles, independent of analytical A/B
    identity and colour.  ``inward_occurrences`` selects explicit occurrence
    IDs (falling back to a node's key only when no occurrence is present).
    Both are empty by default for compatibility with all-outward callers.
    """
    center = tuple(center or (float(width)/2, float(height)/2))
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
        # Every local caption-only position has been considered.  Only now
        # open a small gap by translating a complete chemical drawing node.
        origins = [tuple(n["center"]) for n in nodes]
        visits = [{(round(p[0], 5), round(p[1], 5))} for p in origins]
        for _attempt in range(len(nodes)*4+1):
            candidates = [_clear_candidates(n, nodes, core, center, width, height,
                                            extended=True, soft_paths=soft_paths, inward=inward[i],
                                            candidate_cache=candidate_cache)
                          for i, n in enumerate(nodes)]
            empty = [i for i, values in enumerate(candidates) if not values]
            if not empty:
                placement = _pack(candidates)
                if placement is not None:
                    break
                if _try_conflict_move(nodes, candidates, core, center, width, height, move,
                                      inward, origins, visits, soft_paths, candidate_cache):
                    continue
                break
            # A neighbour's clearance move can consume a previously valid
            # caption gap. Permit another small correction without revisiting
            # old centres or exceeding the *total* local 64px move budget.
            index = next((i for i in empty if len(visits[i]) < 5), None)
            if index is None or not _try_micro_move(nodes[index], nodes, core, center, width, height, move,
                                                    origin=origins[index], visited=visits[index],
                                                    soft_paths=soft_paths, inward=inward[index],
                                                    candidate_cache=candidate_cache):
                raise OutwardTitleSpaceError("残基名称朝向一侧需要更大的排布空间。")
            point = nodes[index]["center"]
            visits[index].add((round(point[0], 5), round(point[1], 5)))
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
        tangent = abs(-(tx-bx)*ny+(ty-by)*nx)
        title.update(point=(tx, box[1]+15.), bounds=box, anchor="middle",
                     placement="inward" if inward[index] else "outward", layout_center=center,
                     face_vector=(nx, ny), face_projection=projection,
                     outward_vector=_normal(body, center),
                     outward_projection=-projection if inward[index] else projection,
                     radial_distance_gain=math.dist((tx, ty), center)-math.dist((bx, by), center),
                     facing_mode="support" if support >= 2. else "diagonal",
                     outward_mode="support" if support >= 2. else "diagonal",
                     association_gap=_rectangle_gap(body, box), association_tangent=tangent,
                     association_max_gap=24., association_tangent_pad=12.,
                     soft_path_hits=_soft_hits(box, soft_paths))
