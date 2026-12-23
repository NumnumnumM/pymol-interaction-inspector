"""Deterministic, dependency-free chemical graph layout.

Coordinates are *drawing* coordinates, never projected experimental coordinates.
Only supplied bonds are used. This module does not assign valence, aromaticity,
hydrogens, stereochemistry, or bond orders, and never mutates its input.

Algorithm (pure Python stdlib):
1. Vertex-biconnected (Tarjan) decomposition splits ring systems from acyclic
   linkers while keeping spiro rings cleanly separated.
2. Simple planar ortho-fused ring systems use exact regular-polygon stitching.
3. Bridged, caged, peri-distorted, or fused-macrocycle ring systems trigger
   deterministic Classical-MDS + Gansner-Koren-North Stress Majorization with
   short-range non-bonded repulsion (100% atom-order & 3D-coord invariant).
4. Hybridization-aware acyclic assembly respects triple-bond linearity (180°),
   quaternary/phosphate/sulfonamide 4-way crosses (90°), and 120° zigzags,
   ordered by subtree weight.
5. Flat-array incremental bridge relaxation resolves residual steric clashes
   and bond-bond crossings in O(N) typical time.
"""

from collections import defaultdict, deque
import math


_H = {"H", "D", "T"}
_WATER = {"HOH", "WAT", "SOL", "DOD", "H2O", "TIP3", "TIP3P"}
_AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HID HIE HIP HSD HSE HSP ASH GLH LYN CYX CYM".split())


def residue_key(atom):
    return "{}/{}/{}/{} {}".format(atom.get("object", ""), atom.get("segi") or "-",
                                    atom.get("chain") or "-", atom.get("resn", ""), atom.get("resi", ""))


def ligand_candidates(structure):
    """Complete nonprotein, nonwater residues intersecting either target."""
    if not isinstance(structure, dict):
        return []
    atoms = structure.get("atoms", [])
    if isinstance(atoms, dict):
        atoms = list(atoms.values())
    selected = set(structure.get("ids_a", [])) | set(structure.get("ids_b", []))
    grouped = defaultdict(list)
    for atom in atoms:
        grouped[residue_key(atom)].append(atom)
    result = []
    for key, members in sorted(grouped.items()):
        if not any(a.get("id") in selected for a in members):
            continue
        if any(a.get("is_protein", str(a.get("resn", "")).upper() in _AA) for a in members):
            continue
        if str(members[0].get("resn", "")).upper() in _WATER:
            continue
        heavy = [atom for atom in members if str(atom.get("elem", "")).upper() not in _H]
        if heavy:
            result.append({"key": key, "atoms": heavy})
    return result


def single_region_candidate(structure):
    """Complete chemical fragment for a single protein residue selected as B.

    Callers enable this only for same-chain regional analyses. Context atoms
    complete the drawing, while analytical target membership stays untouched.
    """
    if not isinstance(structure, dict):
        return None
    source = structure.get("atoms", [])
    if isinstance(source, dict):
        source = list(source.values())
    selected = set(structure.get("ids_b", []))
    keys = {residue_key(atom) for atom in source if atom.get("id") in selected}
    if len(keys) != 1:
        return None
    key = next(iter(keys))
    members = [atom for atom in source if residue_key(atom) == key
               and str(atom.get("elem", "")).upper() not in _H]
    if not members or not any(atom.get("is_protein", str(atom.get("resn", "")).upper() in _AA)
                              for atom in members):
        return None
    first = members[0]
    return dict(key=key, atoms=members, kind="region", side="B",
                label="{} {} · {} · 目标 B".format(
                    first.get("resn", ""), first.get("resi", ""),
                    (first.get("chain", "") + " 链") if first.get("chain") else "空链"))


def prepare_chemical_structure(structure, parameters=None):
    """Normalize the detached snapshot with the analysis' exact atom policy.

    The engine is also pure Python. Reusing its preparation prevents alternate
    conformers and occupancy-zero exclusions from diverging from the evidence.
    No coordinates, formal charges, or bond orders are chemically perceived.
    """
    from .engine import _prepare
    source_atoms = structure.get("atoms", [])
    if isinstance(source_atoms, dict):
        source_atoms = list(source_atoms.values())
    active, _graph = _prepare(source_atoms, structure.get("bonds", []),
        set(structure.get("ids_a", [])), set(structure.get("ids_b", [])), [],
        (parameters or {}).get("occupancy_policy", "auto"),
        [tuple(scope) for scope in structure.get("nonzero_scopes", [])])
    return dict(structure, atoms=list(active.values()))


def _canonical_cycle(nodes):
    start = min(range(len(nodes)), key=lambda i: nodes[i])
    forward = nodes[start:] + nodes[:start]
    backward = [forward[0]] + list(reversed(forward[1:]))
    return tuple(min(forward, backward))


def _cycles(graph):
    """Shortest cycle candidates, reduced to a minimum-like cycle basis."""
    edges = sorted((a, b) for a in graph for b in graph[a] if a < b)
    edge_ids = {edge: n for n, edge in enumerate(edges)}
    candidates = set()
    for a, b in edges:
        queue, previous = deque([a]), {a: None}
        while queue and b not in previous:
            node = queue.popleft()
            for nxt in sorted(graph[node]):
                if (node == a and nxt == b) or (node == b and nxt == a) or nxt in previous:
                    continue
                previous[nxt] = node
                queue.append(nxt)
        if b in previous:
            path, node = [], b
            while node is not None:
                path.append(node)
                node = previous[node]
            candidates.add(_canonical_cycle(path))
    pivots, selected = {}, []
    for cycle in sorted(candidates, key=lambda c: (len(c), c)):
        mask = 0
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            mask ^= 1 << edge_ids[tuple(sorted((a, b)))]
        value = mask
        while value:
            top = value.bit_length() - 1
            if top in pivots:
                value ^= pivots[top]
            else:
                pivots[top] = value
                selected.append(cycle)
                break
    return selected


def _biconnected_ring_blocks(local):
    """Iterative Tarjan vertex-biconnected components with >=3 nodes (ring systems).

    Spiro rings share a single articulation vertex and therefore split into
    independent blocks, whereas fused, bridged, caged, and fused-macrocycle
    ring systems stay intact as single blocks.
    """
    disc = {}
    low = {}
    parent = {}
    timer = 0
    edge_stack = []
    blocks = []

    for root in sorted(local):
        if root in disc:
            continue
        disc[root] = low[root] = timer
        timer += 1
        parent[root] = None
        nbrs = sorted(local[root])
        stack = [(root, nbrs, 0)]
        while stack:
            u, adj, idx = stack[-1]
            if idx < len(adj):
                stack[-1] = (u, adj, idx + 1)
                v = adj[idx]
                if v not in disc:
                    parent[v] = u
                    disc[v] = low[v] = timer
                    timer += 1
                    edge_stack.append((u, v))
                    stack.append((v, sorted(local[v]), 0))
                elif v != parent[u] and disc[v] < disc[u]:
                    edge_stack.append((u, v))
                    if disc[v] < low[u]:
                        low[u] = disc[v]
            else:
                stack.pop()
                if stack:
                    p = stack[-1][0]
                    if low[u] < low[p]:
                        low[p] = low[u]
                    if low[u] >= disc[p]:
                        block_nodes = set()
                        while edge_stack:
                            eu, ev = edge_stack.pop()
                            block_nodes.add(eu)
                            block_nodes.add(ev)
                            if (eu == p and ev == u) or (eu == u and ev == p):
                                break
                        if len(block_nodes) >= 3:
                            blocks.append(block_nodes)
    blocks.sort(key=lambda b: (-len(b), min(b)))
    return blocks


def _distance2(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def _segments_cross(a1, a2, b1, b2):
    """Fast strict-interior 2D segment intersection check for non-adjacent bonds."""
    ax, ay = a1
    bx, by = a2
    cx, cy = b1
    dx, dy = b2
    if (ax if ax > bx else bx) < (cx if cx < dx else dx) - 1e-9:
        return False
    if (cx if cx > dx else dx) < (ax if ax < bx else bx) - 1e-9:
        return False
    if (ay if ay > by else by) < (cy if cy < dy else dy) - 1e-9:
        return False
    if (cy if cy > dy else dy) < (ay if ay < by else by) - 1e-9:
        return False
    rx, ry = bx - ax, by - ay
    sx, sy = dx - cx, dy - cy
    denom = rx * sy - ry * sx
    if -1e-10 < denom < 1e-10:
        return False
    cax, cay = cx - ax, cy - ay
    t = (cax * sy - cay * sx) / denom
    if t <= 1e-6 or t >= 1.0 - 1e-6:
        return False
    u = (cax * ry - cay * rx) / denom
    return 1e-6 < u < 1.0 - 1e-6


def _placement_score(proposal, positions, graph):
    fresh = [node for node in proposal if node not in positions]
    score = 0.0
    for node in fresh:
        point = proposal[node]
        nbrs = graph[node]
        for other, occupied in positions.items():
            if other in nbrs:
                score += 8.0 * (_distance2(point, occupied) ** 0.5 - 1.0) ** 2
            else:
                distance = _distance2(point, occupied)
                score += 8.0 * max(0.0, 1.2 - distance) ** 2 + 0.025 / (distance + 0.05)
    return score


def _place_cycle(cycle, positions, graph):
    n = len(cycle)
    radius = 0.5 / math.sin(math.pi / n)
    template = {node: (radius * math.cos(2.0 * math.pi * i / n),
                       radius * math.sin(2.0 * math.pi * i / n))
                for i, node in enumerate(cycle)}
    shared = [node for node in cycle if node in positions]
    if not shared:
        return template
    proposals = []
    for reflection in (1, -1):
        local = {node: (point[0], reflection * point[1]) for node, point in template.items()}
        if len(shared) > 1:
            cx = sum(local[k][0] for k in shared) / len(shared)
            cy = sum(local[k][1] for k in shared) / len(shared)
            tx = sum(positions[k][0] for k in shared) / len(shared)
            ty = sum(positions[k][1] for k in shared) / len(shared)
            dot = cross = 0.0
            for k in shared:
                x, y = local[k][0] - cx, local[k][1] - cy
                u, v = positions[k][0] - tx, positions[k][1] - ty
                dot += x * u + y * v
                cross += x * v - y * u
            angles = [math.atan2(cross, dot)]
        else:
            anchor = shared[0]
            cx, cy = local[anchor]
            tx, ty = positions[anchor]
            angles = [i * math.pi / 12.0 for i in range(24)]
        for theta in angles:
            co, si = math.cos(theta), math.sin(theta)
            proposal = {k: (tx + co * (x - cx) - si * (y - cy),
                            ty + si * (x - cx) + co * (y - cy))
                        for k, (x, y) in local.items()}
            score = 100.0 * sum(_distance2(proposal[k], positions[k]) for k in shared)
            score += _placement_score(proposal, positions, graph)
            proposals.append((score, proposal))
    return min(proposals, key=lambda entry: entry[0])[1]


def _block_quality(pos, block_nodes, edges):
    """Return (overlap_count, bad_bond_count, crossing_count, -min_nb, max_blen_err)."""
    keys = sorted(block_nodes)
    edge_set = {(a, b) if a < b else (b, a) for a, b in edges}
    min_nb = float("inf")
    overlaps = 0
    for i, a in enumerate(keys):
        pa = pos[a]
        for b in keys[i + 1:]:
            if (a, b) in edge_set:
                continue
            d = math.hypot(pa[0] - pos[b][0], pa[1] - pos[b][1])
            if d < min_nb:
                min_nb = d
            if d < 0.45:
                overlaps += 1
    if min_nb == float("inf"):
        min_nb = 2.0
    bad_bonds = 0
    max_err = 0.0
    for a, b in edges:
        d = math.hypot(pos[a][0] - pos[b][0], pos[a][1] - pos[b][1])
        err = abs(d - 1.0)
        if err > max_err:
            max_err = err
        if d < 0.80 or d > 1.25:
            bad_bonds += 1
    crossings = 0
    for i, (a1, b1) in enumerate(edges):
        p1, p2 = pos[a1], pos[b1]
        for a2, b2 in edges[i + 1:]:
            if a1 == a2 or a1 == b2 or b1 == a2 or b1 == b2:
                continue
            if _segments_cross(p1, p2, pos[a2], pos[b2]):
                crossings += 1
    return (overlaps, bad_bonds, crossings, round(-min_nb, 5), round(max_err, 5))


def _stress_majorize_block(block_nodes, local_block, edges, iters=60):
    """Deterministic Classical-MDS + Gansner-Koren-North Stress Majorization.

    Uses only canonical sorted atom IDs and graph topology (never 3D coords or
    input atom list order). Includes short-range non-bonded repulsion (d < 0.78)
    so bridged/caged/polycyclic systems separate cleanly without collapsing.
    """
    nodes = sorted(block_nodes)
    n = len(nodes)
    idx = {u: i for i, u in enumerate(nodes)}
    adj = [[idx[v] for v in sorted(local_block[u])] for u in nodes]

    # All-pairs shortest-path distances (BFS).
    dist_mat = [[0] * n for _ in range(n)]
    for s in range(n):
        d_row = [-1] * n
        d_row[s] = 0
        queue = deque([s])
        while queue:
            u = queue.popleft()
            du = d_row[u] + 1
            for v in adj[u]:
                if d_row[v] == -1:
                    d_row[v] = du
                    queue.append(v)
        dist_mat[s] = d_row

    # Classical MDS on double-centered -0.5 * D^2 via deterministic power iteration.
    d2 = [[dist_mat[i][j] * dist_mat[i][j] for j in range(n)] for i in range(n)]
    row_m = [sum(d2[i]) / n for i in range(n)]
    tot_m = sum(row_m) / n
    gram = [[-0.5 * (d2[i][j] - row_m[i] - row_m[j] + tot_m) for j in range(n)] for i in range(n)]

    vecs = []
    coords = []
    for k in range(2):
        v = [math.cos((i + 1) * (k + 1) * 1.317 + 0.37 * k)
             + 0.13 * math.sin((i + 1) * 2.71 + k) for i in range(n)]
        for _ in range(44):
            for prev in vecs:
                dot = sum(v[i] * prev[i] for i in range(n))
                v = [v[i] - dot * prev[i] for i in range(n)]
            w = [sum(gram[i][j] * v[j] for j in range(n)) for i in range(n)]
            for prev in vecs:
                dot = sum(w[i] * prev[i] for i in range(n))
                w = [w[i] - dot * prev[i] for i in range(n)]
            norm = math.sqrt(sum(x * x for x in w)) or 1.0
            v = [x / norm for x in w]
        lam = max(0.1, sum(v[i] * sum(gram[i][j] * v[j] for j in range(n)) for i in range(n)))
        vecs.append(v)
        scale = math.sqrt(lam)
        coords.append([x * scale for x in v])
    xs, ys = coords[0], coords[1]

    # Deterministic symmetry-breaking jitter for coincident symmetric cage projections.
    for i in range(n):
        for j in range(i + 1, n):
            if math.hypot(xs[i] - xs[j], ys[i] - ys[j]) < 0.25:
                ang = i * 2.399963229728653 + j * 1.11
                xs[j] += 0.32 * math.cos(ang)
                ys[j] += 0.32 * math.sin(ang)

    weights = [[0.0] * n for _ in range(n)]
    targets = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            d = float(dist_mat[i][j])
            if d == 1.0:
                targets[i][j] = 1.0
                weights[i][j] = 8.0
            elif d == 2.0:
                targets[i][j] = 1.88
                weights[i][j] = 1.6 / (d * d)
            else:
                targets[i][j] = d * 0.90
                weights[i][j] = 1.6 / (d * d)
    w_row = [sum(weights[i]) for i in range(n)]

    # Gansner-Koren-North Stress Majorization + short-range non-bonded repulsion.
    repel_cut = 0.78
    for _ in range(iters):
        for i in range(n):
            sx = sy = 0.0
            xi, yi = xs[i], ys[i]
            wi = weights[i]
            ti = targets[i]
            di = dist_mat[i]
            w_eff = w_row[i]
            for j in range(n):
                if i == j:
                    continue
                dx = xi - xs[j]
                dy = yi - ys[j]
                dist = math.hypot(dx, dy)
                if dist < 1e-6:
                    ang = i * 2.399963229728653 + j * 0.73
                    ux, uy = math.cos(ang), math.sin(ang)
                else:
                    ux, uy = dx / dist, dy / dist
                w = wi[j]
                sx += w * (xs[j] + ti[j] * ux)
                sy += w * (ys[j] + ti[j] * uy)
                if di[j] > 1 and dist < repel_cut:
                    rw = 5.5
                    sx += rw * (xs[j] + repel_cut * ux)
                    sy += rw * (ys[j] + repel_cut * uy)
                    w_eff += rw
            xs[i] = sx / w_eff
            ys[i] = sy / w_eff

    blens = sorted(math.hypot(xs[idx[u]] - xs[idx[v]], ys[idx[u]] - ys[idx[v]]) for u, v in edges)
    med = blens[len(blens) // 2] if blens and blens[len(blens) // 2] > 1e-6 else 1.0
    return {nodes[i]: (xs[i] / med, ys[i] / med) for i in range(n)}


def _layout_ring_block(block_nodes, local_block):
    """Lay out a single biconnected ring system cleanly.

    Simple planar ortho-fused ring systems stay on exact regular polygons.
    Bridged, caged, or distorted fused-macrocycle systems automatically upgrade
    to deterministic Stress Majorization.
    """
    block_rings = _cycles(local_block)
    edges = sorted((a, b) for a in local_block for b in local_block[a] if a < b)
    if not block_rings:
        return {}, []

    # Fast check: does any cycle pair share >=3 atoms (bridged/cage/peri-bridge)?
    ring_sets = [set(c) for c in block_rings]
    has_bridge_sharing = any(
        len(ring_sets[i] & ring_sets[j]) >= 3
        for i in range(len(ring_sets)) for j in range(i + 1, len(ring_sets))
    )

    # Attempt exact regular-polygon stitching first.
    stitched = {}
    seed = min(block_rings, key=lambda c: (abs(len(c) - 6), len(c), c))
    stitched.update(_place_cycle(seed, stitched, local_block))
    while len(stitched) < len(block_nodes):
        pending = [c for c in block_rings if any(k in stitched for k in c)
                   and any(k not in stitched for k in c)]
        if not pending:
            break
        cycle = min(pending, key=lambda c: (-sum(k in stitched for k in c), len(c), c))
        proposal = _place_cycle(cycle, stitched, local_block)
        stitched.update((k, v) for k, v in proposal.items() if k not in stitched)

    complete = len(stitched) == len(block_nodes)
    if complete:
        q_stitch = _block_quality(stitched, block_nodes, edges)
        if not has_bridge_sharing and q_stitch[0] == 0 and q_stitch[1] == 0 and q_stitch[2] == 0:
            return stitched, block_rings
    else:
        q_stitch = (len(block_nodes), len(edges), len(edges), 0.0, 99.0)

    # Trigger deterministic Stress Majorization for bridged/cage/distorted ring systems.
    mds_pos = _stress_majorize_block(block_nodes, local_block, edges, iters=60)
    q_mds = _block_quality(mds_pos, block_nodes, edges)
    if not complete or q_mds < q_stitch:
        return mds_pos, block_rings
    return stitched, block_rings


def _align_block_onto_positions(block_pos, positions, local):
    """Rigidly place a pre-laid ring block sharing 1 vertex (spiro) or 1 bridge edge."""
    shared = [k for k in block_pos if k in positions]
    if shared:
        anchor = shared[0]
        ax, ay = block_pos[anchor]
        tx, ty = positions[anchor]
        # Prefer pointing block centroid away from existing neighbors of anchor.
        occupied = [positions[n] for n in sorted(local[anchor]) if n in positions and n not in block_pos]
        cx = sum(p[0] for p in block_pos.values()) / len(block_pos) - ax
        cy = sum(p[1] for p in block_pos.values()) / len(block_pos) - ay
        base_ang = math.atan2(cy, cx)
        if occupied:
            vx = sum(tx - p[0] for p in occupied)
            vy = sum(ty - p[1] for p in occupied)
            pref = math.atan2(vy, vx)
        else:
            pref = 0.0
        best = None
        for reflection in (1, -1):
            for step in range(24):
                theta = pref - reflection * base_ang + step * math.pi / 12.0
                co, si = math.cos(theta), math.sin(theta)
                prop = {k: (tx + co * (p[0] - ax) - si * reflection * (p[1] - ay),
                            ty + si * (p[0] - ax) + co * reflection * (p[1] - ay))
                        for k, p in block_pos.items()}
                sc = _placement_score(prop, positions, local)
                if best is None or sc < best[0]:
                    best = (sc, prop)
        return best[1]

    # Connected to placed atoms by one acyclic bond (a in positions, b in block_pos).
    link = None
    for a in sorted(positions):
        for b in sorted(local[a]):
            if b in block_pos:
                link = (a, b)
                break
        if link is not None:
            break
    if link is None:
        return block_pos
    a, b = link
    ax, ay = positions[a]
    bx, by = block_pos[b]
    # Direction from block centroid away from b (so ring extends outward from bond a->b).
    cx = sum(p[0] for p in block_pos.values()) / len(block_pos) - bx
    cy = sum(p[1] for p in block_pos.values()) / len(block_pos) - by
    # Local outward direction at b inside block (opposite mean of b's ring neighbors).
    rnbrs = [block_pos[n] for n in sorted(local[b]) if n in block_pos]
    if rnbrs:
        rx = sum(bx - p[0] for p in rnbrs)
        ry = sum(by - p[1] for p in rnbrs)
        inward_ang = math.atan2(-ry, -rx)
    else:
        inward_ang = math.atan2(cy, cx)

    occupied = [positions[n] for n in sorted(local[a]) if n in positions]
    # Filter nearby placed atoms once (rings attach at dist 1.0 from a).
    blk_rad = max((math.hypot(p[0] - bx, p[1] - by) for p in block_pos.values()), default=1.0)
    cut2 = (blk_rad + 4.5) ** 2
    near_pos = {
        k: p for k, p in positions.items()
        if (p[0] - ax) * (p[0] - ax) + (p[1] - ay) * (p[1] - ay) <= cut2
    }
    # Candidate bond directions for a -> b (respecting 120°/90°/180° at a).
    cand_bond_angles = _candidate_bond_angles(
        a, occupied, len(local[a]), is_linear=False, anchor_pt=(ax, ay),
    )
    exact_count = min(3, len(cand_bond_angles))
    trial_angles = cand_bond_angles[:exact_count] + cand_bond_angles[exact_count::4]
    best = None
    for idx_ang, bond_theta in enumerate(trial_angles):
        tbx, tby = ax + math.cos(bond_theta), ay + math.sin(bond_theta)
        ang_pen = _angle_penalty(a, bond_theta, occupied, len(local[a]),
                                 is_linear=False, anchor_pt=(ax, ay))
        for reflection in (1, -1):
            for offset_deg in (0, -25, 25):
                rot = bond_theta - reflection * inward_ang + math.radians(offset_deg)
                co, si = math.cos(rot), math.sin(rot)
                prop = {k: (tbx + co * (p[0] - bx) - si * reflection * (p[1] - by),
                            tby + si * (p[0] - bx) + co * reflection * (p[1] - by))
                        for k, p in block_pos.items()}
                sc = _placement_score(prop, near_pos, local) + ang_pen + 0.002 * abs(offset_deg)
                if best is None or sc < best[0]:
                    best = (sc, prop)
        if idx_ang + 1 == exact_count and best is not None and best[0] < 0.25:
            break
    return best[1]


def _candidate_bond_angles(a_key, occupied, total_deg, *, is_linear=False, anchor_pt=None):
    """Exact chemistry-aware candidate angles plus 24-point sweep fallback."""
    angles = []
    if occupied and anchor_pt is not None:
        ax, ay = anchor_pt
        base_angs = sorted(math.atan2(p[1] - ay, p[0] - ax) for p in occupied)
        if is_linear:
            angles.append(base_angs[0] + math.pi)
        elif total_deg == 4:
            # Exact 90° cross orientations relative to first neighbor.
            b0 = base_angs[0]
            for k in (1, 2, 3):
                angles.append(b0 + k * math.pi * 0.5)
        else:
            b0 = base_angs[0]
            angles.extend((b0 + 2.0 * math.pi / 3.0, b0 - 2.0 * math.pi / 3.0))
            if len(base_angs) == 2:
                vx = sum(ax - p[0] for p in occupied)
                vy = sum(ay - p[1] for p in occupied)
                if math.hypot(vx, vy) > 1e-6:
                    angles.append(math.atan2(vy, vx))
    for step in range(24):
        angles.append(step * math.pi / 12.0)
    return angles


def _angle_penalty(a_key, theta, occupied, total_deg, *, is_linear=False, anchor_pt=None):
    if not occupied:
        return 0.0
    ux, uy = math.cos(theta), math.sin(theta)
    ax, ay = anchor_pt if anchor_pt is not None else (0.0, 0.0)
    pen = 0.0
    if is_linear:
        for p in occupied:
            vx, vy = p[0] - ax, p[1] - ay
            vl = math.hypot(vx, vy) or 1.0
            cos_a = (vx * ux + vy * uy) / vl
            pen += 4.0 * (cos_a + 1.0) ** 2
        return pen
    if total_deg == 4:
        # Favor exact 90° / 180° orthogonal cross (PO4, SO4, -SO2-, tert-butyl).
        for p in occupied:
            vx, vy = p[0] - ax, p[1] - ay
            vl = math.hypot(vx, vy) or 1.0
            cos_a = (vx * ux + vy * uy) / vl
            # Strongly lock orthogonal 90°/180° cross; heavily repel acute (<75°) angles.
            if cos_a > 0.15:
                pen += 20.0 * (cos_a ** 2)
            else:
                d_ortho = min(abs(cos_a), abs(cos_a + 1.0))
                pen += 12.0 * (d_ortho ** 2)
        return pen
    for p in occupied:
        vx, vy = p[0] - ax, p[1] - ay
        vl = math.hypot(vx, vy) or 1.0
        cos_a = (vx * ux + vy * uy) / vl
        pen += 1.5 * (cos_a + 0.5) ** 2
    return pen


def _subtree_weights(local, ring_nodes):
    """Estimate acyclic branch sizes so heavy backbones grow straightest."""
    weights = {u: 1 for u in local}
    for u in ring_nodes:
        weights[u] = 4
    deg = {u: len(local[u]) for u in local}
    queue = deque(u for u in sorted(local) if deg[u] <= 1 and u not in ring_nodes)
    visited = set(queue)
    while queue:
        u = queue.popleft()
        for v in sorted(local[u]):
            if v in visited:
                continue
            weights[v] += weights[u]
            deg[v] -= 1
            if deg[v] <= 1 and v not in ring_nodes:
                visited.add(v)
                queue.append(v)
    return weights


def _component_layout(nodes, graph, bond_orders=None):
    local = {node: graph[node] & nodes for node in nodes}
    bond_orders = bond_orders or {}
    blocks = _biconnected_ring_blocks(local)
    block_layouts = []
    rings = []
    ring_node_set = set()
    for blk in blocks:
        blk_local = {u: local[u] & blk for u in blk}
        bpos, brings = _layout_ring_block(blk, blk_local)
        if bpos:
            block_layouts.append((blk, bpos))
            rings.extend(brings)
            ring_node_set.update(blk)

    positions = {}
    placed_blocks = set()
    if block_layouts:
        positions.update(block_layouts[0][1])
        placed_blocks.add(0)
    else:
        seed = min(nodes, key=lambda node: (-len(local[node]), node))
        positions[seed] = (0.0, 0.0)

    weights = _subtree_weights(local, ring_node_set)

    # Identify linear sp centers (degree == 2 with any triple bond order == 3).
    linear_nodes = set()
    for u in local:
        if len(local[u]) == 2:
            if any(bond_orders.get((u, v) if u < v else (v, u), 1) == 3 for v in local[u]):
                linear_nodes.add(u)

    # Maintain incremental frontier edges from placed -> unplaced for O(N) acyclic growth.
    frontier = set()
    for placed_u in positions:
        for nb in local[placed_u]:
            if nb not in positions:
                frontier.add((placed_u, nb))

    while len(positions) < len(nodes):
        # 1. Attach any unplaced ring block touching placed atoms (spiro or bridge-linked).
        next_blk = None
        for bi, (blk, bpos) in enumerate(block_layouts):
            if bi in placed_blocks:
                continue
            if any(k in positions for k in blk) or any(
                n in positions for k in blk for n in local[k]
            ):
                next_blk = bi
                break
        if next_blk is not None:
            _blk, bpos = block_layouts[next_blk]
            aligned = _align_block_onto_positions(bpos, positions, local)
            added = []
            for k, v in aligned.items():
                if k not in positions:
                    positions[k] = v
                    added.append(k)
            placed_blocks.add(next_blk)
            frontier = {e for e in frontier if e[1] not in positions}
            for u in added:
                for nb in local[u]:
                    if nb not in positions:
                        frontier.add((u, nb))
            continue

        # 2. Expand next acyclic atom, prioritizing heavy backbone branches first.
        if not frontier:
            break
        a, b = min(frontier, key=lambda edge: (-weights.get(edge[1], 1), -len(local[edge[1]]), edge))
        ax, ay = positions[a]
        occupied = [positions[k] for k in sorted(local[a]) if k in positions]
        if occupied:
            vx = sum(ax - p[0] for p in occupied)
            vy = sum(ay - p[1] for p in occupied)
            preferred = math.atan2(vy, vx)
        else:
            preferred = 0.0
        is_lin = a in linear_nodes
        total_deg = len(local[a])
        cand_angles = _candidate_bond_angles(
            a, occupied, total_deg, is_linear=is_lin, anchor_pt=(ax, ay),
        )
        # Filter nearby placed atoms once per parent (point is at dist 1.0 from a).
        near_pos = {
            k: p for k, p in positions.items()
            if (p[0] - ax) * (p[0] - ax) + (p[1] - ay) * (p[1] - ay) <= 25.0
        }
        best = None
        exact_n = 1 if is_lin else (3 if total_deg == 4 else (3 if len(occupied) == 2 else 2))
        if not occupied:
            exact_n = 0
        for idx_th, theta in enumerate(cand_angles):
            point = (ax + math.cos(theta), ay + math.sin(theta))
            score = _placement_score({b: point}, near_pos, local)
            score += _angle_penalty(a, theta, occupied, total_deg, is_linear=is_lin, anchor_pt=(ax, ay))
            if not is_lin and total_deg != 4:
                score += 0.003 * (1.0 - math.cos(theta - preferred))
            if best is None or score < best[0]:
                best = (score, point)
            # If exact chemistry angle already has zero steric clash, skip 24-angle sweep!
            if idx_th + 1 == exact_n and best is not None:
                if best[0] < (0.65 if total_deg == 4 else 0.08):
                    break
        positions[b] = best[1]
        frontier = {e for e in frontier if e[1] != b}
        for nb in local[b]:
            if nb not in positions:
                frontier.add((b, nb))

    _relax_acyclic_bonds(positions, local, rings, linear_nodes=linear_nodes)
    return positions, rings


def _acyclic_bridges(local, rings):
    """Return sorted non-ring cut edges ``(u, v, moving_set)`` for rigid relaxation."""
    ring_edges = {
        (a, b) if a < b else (b, a)
        for cycle in rings
        for a, b in zip(cycle, cycle[1:] + cycle[:1])
    }
    all_nodes = set(local)
    edges = sorted(
        (a, b) for a in local for b in local[a]
        if a < b and (a, b) not in ring_edges
    )
    bridges = []
    for u, v in edges:
        visited = {v}
        stack = [v]
        while stack:
            cur = stack.pop()
            for nxt in local[cur]:
                if (cur == v and nxt == u) or (cur == u and nxt == v):
                    continue
                if nxt not in visited:
                    visited.add(nxt)
                    stack.append(nxt)
        if u in visited:
            continue
        other = all_nodes - visited
        if len(visited) < len(other) or (len(visited) == len(other) and min(visited) < min(other)):
            bridges.append((u, v, visited))
        else:
            bridges.append((v, u, other))
    return bridges


def _relax_acyclic_bonds(positions, local, rings, *, linear_nodes=()):
    """Fast flat-array bond-length-preserving repulsion & crossing relaxation.

    Only non-ring bridge subtrees rotate rigidly around their hinge atom or
    reflect across the bridge axis (2D 180° dihedral flip). Already-clean
    molecules return immediately in O(N) via a global spatial grid check!
    """
    n = len(positions)
    if n < 4:
        return
    ordered_nodes = sorted(positions)
    idx_map = {k: i for i, k in enumerate(ordered_nodes)}
    px = [positions[k][0] for k in ordered_nodes]
    py = [positions[k][1] for k in ordered_nodes]
    adj = [frozenset(idx_map[nb] for nb in local[k] if nb in idx_map) for k in ordered_nodes]
    all_edges = [(idx_map[a], idx_map[b]) for a in ordered_nodes for b in local[a]
                 if a < b and b in idx_map]

    # O(N) spatial-grid preflight: if ZERO non-bonded pairs are closer than 1.35
    # AND ZERO non-adjacent bonds cross, no bridge rotation is needed at all!
    has_clash = False
    grid = {}
    floor = math.floor
    for i in range(n):
        cx, cy = floor(px[i] / 1.4), floor(py[i] / 1.4)
        nbrs = adj[i]
        for gx in (cx - 1, cx, cx + 1):
            for gy in (cy - 1, cy, cy + 1):
                bucket = grid.get((gx, gy))
                if bucket is None:
                    continue
                for j in bucket:
                    if j in nbrs:
                        continue
                    dx = px[i] - px[j]
                    dy = py[i] - py[j]
                    if dx * dx + dy * dy < 1.8225:
                        has_clash = True
                        break
                if has_clash:
                    break
            if has_clash:
                break
        if has_clash:
            break
        grid.setdefault((cx, cy), []).append(i)
    if not has_clash and len(all_edges) <= 220:
        # Quick AABB-pruned bond-crossing check.
        m_e = len(all_edges)
        eb = [(min(px[u], px[v]), min(py[u], py[v]), max(px[u], px[v]), max(py[u], py[v]))
              for u, v in all_edges]
        for i in range(m_e):
            u1, v1 = all_edges[i]
            x0, y0, x1, y1 = eb[i]
            p1, p2 = (px[u1], py[u1]), (px[v1], py[v1])
            for j in range(i + 1, m_e):
                u2, v2 = all_edges[j]
                if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                    continue
                bx0, by0, bx1, by1 = eb[j]
                if x1 < bx0 or bx1 < x0 or y1 < by0 or by1 < y0:
                    continue
                if _segments_cross(p1, p2, (px[u2], py[u2]), (px[v2], py[v2])):
                    has_clash = True
                    break
            if has_clash:
                break
    if not has_clash:
        return

    bridges = _acyclic_bridges(local, rings)
    if not bridges:
        return

    deg = [len(adj[i]) for i in range(n)]
    lin_idx = {idx_map[k] for k in linear_nodes if k in idx_map}
    all_idx = set(range(n))

    int_bridges = []
    for pivot_k, child_k, moving_set in bridges:
        p_i = idx_map[pivot_k]
        c_i = idx_map[child_k]
        mov = tuple(sorted(idx_map[k] for k in moving_set))
        mov_set = set(mov)
        fix = tuple(sorted(all_idx - mov_set))
        mov_edges = tuple((u, v) for u, v in all_edges if u in mov_set and v in mov_set)
        fix_edges = tuple((u, v) for u, v in all_edges if u not in mov_set and v not in mov_set)
        int_bridges.append((p_i, c_i, mov, fix, mov_edges, fix_edges))

    def eval_config(tx, ty, mov, fix, mov_edges, fix_edges):
        energy = 0.0
        min_d2 = float("inf")
        for a in mov:
            ax, ay = tx[a], ty[a]
            nbrs = adj[a]
            for b in fix:
                if b in nbrs:
                    continue
                dx = ax - tx[b]
                dy = ay - ty[b]
                d2 = dx * dx + dy * dy
                if d2 < min_d2:
                    min_d2 = d2
                if d2 < 2.56:
                    d = math.sqrt(d2)
                    gap = 1.45 - d
                    if gap > 0.0:
                        energy += 12.0 * gap * gap
                energy += 0.035 / (d2 + 0.05)
        crossings = 0
        if mov_edges and fix_edges:
            for u1, v1 in mov_edges:
                p1 = (tx[u1], ty[u1])
                p2 = (tx[v1], ty[v1])
                for u2, v2 in fix_edges:
                    if _segments_cross(p1, p2, (tx[u2], ty[u2]), (tx[v2], ty[v2])):
                        crossings += 1
        return min_d2, energy + 25.0 * crossings, crossings

    def hinge_pen(tx, ty, p_i, c_i, mov_set):
        ux = tx[c_i] - tx[p_i]
        uy = ty[c_i] - ty[p_i]
        ul = math.hypot(ux, uy) or 1.0
        ux /= ul
        uy /= ul
        is_lin = p_i in lin_idx
        d_p = deg[p_i]
        pen = 0.0
        for nb in adj[p_i]:
            if nb in mov_set:
                continue
            vx = tx[nb] - tx[p_i]
            vy = ty[nb] - ty[p_i]
            vl = math.hypot(vx, vy) or 1.0
            cos_a = (ux * vx + uy * vy) / vl
            if is_lin:
                pen += 12.0 * (cos_a + 1.0) ** 2
            elif d_p == 4:
                if cos_a > 0.15:
                    pen += 25.0 * (cos_a ** 2)
                else:
                    d_ortho = min(abs(cos_a), abs(cos_a + 1.0))
                    pen += 15.0 * (d_ortho ** 2)
            else:
                pen += 1.2 * (cos_a + 0.5) ** 2
        return pen

    angle_steps = tuple(math.radians(deg_v) for deg_v in (
        -15, 15, -30, 30, -60, 60, -90, 90, -120, 120, 180
    ))

    for _sweep in range(2):
        improved = False
        for p_i, c_i, mov, fix, mov_edges, fix_edges in int_bridges:
            # Fast O(|mov|+|fix|) bounding-box / distance check to skip already-clean subtrees.
            m_minx = min(px[a] for a in mov)
            m_maxx = max(px[a] for a in mov)
            m_miny = min(py[a] for a in mov)
            m_maxy = max(py[a] for a in mov)
            near_fix = [b for b in fix
                        if m_minx - 1.6 <= px[b] <= m_maxx + 1.6
                        and m_miny - 1.6 <= py[b] <= m_maxy + 1.6]
            if not near_fix and not mov_edges:
                continue
            # Check if any non-bonded clash (< 1.35) or crossing exists before full rotation search.
            clash = False
            for a in mov:
                ax, ay = px[a], py[a]
                nbrs = adj[a]
                for b in near_fix:
                    if b in nbrs:
                        continue
                    dx, dy = ax - px[b], ay - py[b]
                    if dx * dx + dy * dy < 1.8225:
                        clash = True
                        break
                if clash:
                    break
            if not clash and mov_edges and fix_edges:
                for u1, v1 in mov_edges:
                    p1, p2 = (px[u1], py[u1]), (px[v1], py[v1])
                    for u2, v2 in fix_edges:
                        if _segments_cross(p1, p2, (px[u2], py[u2]), (px[v2], py[v2])):
                            clash = True
                            break
                    if clash:
                        break
            if not clash:
                continue

            mov_set = set(mov)
            base_min_d2, base_nb, base_x = eval_config(px, py, mov, fix, mov_edges, fix_edges)
            base_pen = hinge_pen(px, py, p_i, c_i, mov_set)
            best_score = base_nb + base_pen
            best_min_d2 = base_min_d2
            best_xy = None
            piv_x, piv_y = px[p_i], py[p_i]
            tx = list(px)
            ty = list(py)

            # 1. Exact 180° planar reflection across pivot->child axis.
            if len(mov) >= 2:
                ax_v = px[c_i] - piv_x
                ay_v = py[c_i] - piv_y
                alen2 = ax_v * ax_v + ay_v * ay_v
                if alen2 > 1e-12:
                    for k in mov:
                        dx, dy = px[k] - piv_x, py[k] - piv_y
                        proj = 2.0 * (dx * ax_v + dy * ay_v) / alen2
                        tx[k] = piv_x + proj * ax_v - dx
                        ty[k] = piv_y + proj * ay_v - dy
                    t_min_d2, t_nb, _tx = eval_config(tx, ty, mov, fix, mov_edges, fix_edges)
                    t_score = t_nb + base_pen
                    if (t_score < best_score - 1e-5
                            and (t_min_d2 >= 0.72 or t_min_d2 >= base_min_d2 - 1e-9)):
                        best_score, best_min_d2 = t_score, t_min_d2
                        best_xy = [(tx[k], ty[k]) for k in mov]

            # 2. Bounded rigid rotation around pivot atom.
            for delta in angle_steps:
                co, si = math.cos(delta), math.sin(delta)
                for k in mov:
                    dx, dy = px[k] - piv_x, py[k] - piv_y
                    tx[k] = piv_x + co * dx - si * dy
                    ty[k] = piv_y + si * dx + co * dy
                t_min_d2, t_nb, _tx = eval_config(tx, ty, mov, fix, mov_edges, fix_edges)
                t_score = t_nb + hinge_pen(tx, ty, p_i, c_i, mov_set)
                if (t_score < best_score - 1e-5
                        and (t_min_d2 >= 0.72 or t_min_d2 >= base_min_d2 - 1e-9)):
                    best_score, best_min_d2 = t_score, t_min_d2
                    best_xy = [(tx[k], ty[k]) for k in mov]

            if best_xy is not None:
                for k, (nx_v, ny_v) in zip(mov, best_xy):
                    px[k] = nx_v
                    py[k] = ny_v
                improved = True
        if not improved:
            break

    for i, k in enumerate(ordered_nodes):
        positions[k] = (px[i], py[i])


def layout_molecule(atoms, bonds):
    """Return heavy-atom positions and exact supplied internal bond records.

    Unit length is one bond. Disconnected atoms/components are drawn separately,
    and missing connectivity is reported rather than inferred from coordinates.
    """
    heavy = {str(a["id"]): a for a in atoms if str(a.get("elem", "")).upper() not in _H}
    graph = {key: set() for key in sorted(heavy)}
    bond_orders = {}
    internal, invalid = [], False
    for bond in bonds:
        if len(bond) < 3:
            invalid = True
            continue
        a, b, order = str(bond[0]), str(bond[1]), bond[2]
        if a not in graph or b not in graph:
            continue
        if a == b:
            invalid = True
            continue
        internal.append((a, b, order))
        graph[a].add(b)
        graph[b].add(a)
        ek = (a, b) if a < b else (b, a)
        bond_orders[ek] = max(bond_orders.get(ek, 0), order)
    remaining, components = set(graph), []
    while remaining:
        seed = min(remaining)
        nodes, queue = {seed}, [seed]
        while queue:
            for nxt in sorted(graph[queue.pop()]):
                if nxt not in nodes:
                    nodes.add(nxt)
                    queue.append(nxt)
        remaining -= nodes
        components.append(nodes)
    positions, rings, offset = {}, [], 0.0
    for nodes in sorted(components, key=lambda part: (-len(part), min(part))):
        local, cycles = _component_layout(nodes, graph, bond_orders=bond_orders)
        left, right = min(p[0] for p in local.values()), max(p[0] for p in local.values())
        middle = (min(p[1] for p in local.values()) + max(p[1] for p in local.values())) / 2.0
        positions.update((key, (point[0] - left + offset, point[1] - middle)) for key, point in local.items())
        rings.extend(cycles)
        offset += right - left + 2.5
    if positions:
        middle = (min(p[0] for p in positions.values()) + max(p[0] for p in positions.values())) / 2.0
        positions = {key: (point[0] - middle, point[1]) for key, point in positions.items()}
    isolated = [key for key in graph if not graph[key]]
    warnings = []
    if isolated and len(heavy) > 1:
        warnings.append("{} 个重原子没有已知连接；未推断缺失化学键。".format(len(isolated)))
    if len(components) > 1:
        warnings.append("配体包含 {} 个独立连接组分。".format(len(components)))
    if invalid:
        warnings.append("忽略了格式无效的键记录。")
    lengths = [_distance2(positions[a], positions[b]) ** 0.5 for a, b, _ in internal]
    if any(d < 0.65 or d > 1.5 for d in lengths):
        warnings.append("复杂环系布局可能存在键长形变；连接关系以源结构为准。")
    keys = sorted(positions)
    if any(_distance2(positions[a], positions[b]) < 0.16 for i, a in enumerate(keys) for b in keys[i + 1:]):
        warnings.append("复杂图布局存在原子重叠；请结合三维结构查看。")
    return {"positions": positions, "bonds": internal, "isolated": isolated,
            "warnings": warnings, "rings": rings, "backend": "builtin"}
