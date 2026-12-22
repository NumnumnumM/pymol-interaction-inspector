"""Deterministic, dependency-free chemical graph layout.

Coordinates are *drawing* coordinates, never projected experimental coordinates.
Only supplied bonds are used. This module does not assign valence, aromaticity,
hydrogens, stereochemistry, or bond orders, and never mutates its input.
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


def _distance2(a, b):
    return (a[0]-b[0])**2 + (a[1]-b[1])**2


def _placement_score(proposal, positions, graph):
    fresh = [node for node in proposal if node not in positions]
    score = 0.
    for node in fresh:
        point = proposal[node]
        for other, occupied in positions.items():
            if other in graph[node]:
                score += 8 * (_distance2(point, occupied)**.5 - 1)**2
            else:
                distance = _distance2(point, occupied)
                score += 8 * max(0., 1.2-distance)**2 + .025/(distance+.05)
    return score


def _place_cycle(cycle, positions, graph):
    n = len(cycle)
    radius = .5 / math.sin(math.pi/n)
    template = {node: (radius*math.cos(2*math.pi*i/n), radius*math.sin(2*math.pi*i/n))
                for i, node in enumerate(cycle)}
    shared = [node for node in cycle if node in positions]
    if not shared:
        return template
    proposals = []
    for reflection in (1, -1):
        local = {node: (point[0], reflection*point[1]) for node, point in template.items()}
        if len(shared) > 1:
            # Least-squares rigid alignment; keep every existing shared vertex.
            cx = sum(local[k][0] for k in shared)/len(shared)
            cy = sum(local[k][1] for k in shared)/len(shared)
            tx = sum(positions[k][0] for k in shared)/len(shared)
            ty = sum(positions[k][1] for k in shared)/len(shared)
            dot = cross = 0.
            for k in shared:
                x, y = local[k][0]-cx, local[k][1]-cy
                u, v = positions[k][0]-tx, positions[k][1]-ty
                dot += x*u+y*v
                cross += x*v-y*u
            angles = [math.atan2(cross, dot)]
        else:
            anchor = shared[0]
            cx, cy = local[anchor]
            tx, ty = positions[anchor]
            angles = [i*math.pi/12 for i in range(24)]
        for theta in angles:
            co, si = math.cos(theta), math.sin(theta)
            proposal = {k: (tx+co*(x-cx)-si*(y-cy), ty+si*(x-cx)+co*(y-cy))
                        for k, (x, y) in local.items()}
            score = 100 * sum(_distance2(proposal[k], positions[k]) for k in shared)
            score += _placement_score(proposal, positions, graph)
            proposals.append((score, proposal))
    return min(proposals, key=lambda entry: entry[0])[1]


def _component_layout(nodes, graph):
    local = {node: graph[node] & nodes for node in nodes}
    rings = _cycles(local)
    positions = {}
    if rings:
        seed = min(rings, key=lambda c: (abs(len(c)-6), len(c), c))
        positions.update(_place_cycle(seed, positions, graph))
    else:
        seed = min(nodes, key=lambda node: (-len(graph[node]), node))
        positions[seed] = (0., 0.)
    while len(positions) < len(nodes):
        pending = [cycle for cycle in rings if any(k in positions for k in cycle)
                   and any(k not in positions for k in cycle)]
        if pending:
            cycle = min(pending, key=lambda c: (-sum(k in positions for k in c), len(c), c))
            proposal = _place_cycle(cycle, positions, graph)
            positions.update((k, v) for k, v in proposal.items() if k not in positions)
            continue
        options = [(a, b) for a in sorted(positions) for b in sorted(local[a]) if b not in positions]
        if not options:
            break
        # Expand high-degree vertices first so terminal groups occupy open space.
        a, b = min(options, key=lambda edge: (-len(local[edge[1]]), edge))
        x, y = positions[a]
        occupied = [positions[k] for k in local[a] if k in positions]
        if occupied:
            vx = sum(x-p[0] for p in occupied)
            vy = sum(y-p[1] for p in occupied)
            preferred = math.atan2(vy, vx)
        else:
            preferred = 0.
        proposals = []
        for step in range(24):
            theta = step*math.pi/12
            point = (x+math.cos(theta), y+math.sin(theta))
            score = _placement_score({b: point}, positions, graph)
            # A 120 degree zigzag is the usual acyclic skeletal convention.
            for p in occupied:
                cosine = (p[0]-x)*math.cos(theta)+(p[1]-y)*math.sin(theta)
                score += 1.5*(cosine+.5)**2
            score += .003*(1-math.cos(theta-preferred))
            proposals.append((score, point))
        positions[b] = min(proposals, key=lambda entry: entry[0])[1]
    _relax_acyclic_bonds(positions, local, rings)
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


def _relax_acyclic_bonds(positions, local, rings):
    """Deterministic, bond-length-preserving repulsion relaxation on cut edges.

    Only non-ring bridge subtrees rotate rigidly around their hinge atom or
    reflect across the bridge axis (2D 180° dihedral flip). All ring geometries
    and supplied bond lengths stay strictly invariant.
    """
    if len(positions) < 4:
        return
    bridges = _acyclic_bridges(local, rings)
    if not bridges:
        return
    ordered_nodes = sorted(positions)

    def nonbonded_metrics(pos, moving, fixed):
        energy = 0.0
        min_d2 = float("inf")
        for a in moving:
            pa = pos[a]
            nbrs = local[a]
            for b in fixed:
                if b in nbrs:
                    continue
                dx = pa[0] - pos[b][0]
                dy = pa[1] - pos[b][1]
                d2 = dx * dx + dy * dy
                if d2 < min_d2:
                    min_d2 = d2
                if d2 < 2.56:
                    d = math.sqrt(d2)
                    gap = max(0.0, 1.45 - d)
                    energy += 12.0 * gap * gap
                energy += 0.035 / (d2 + 0.05)
        return min_d2, energy

    def hinge_penalty(pos, pivot, child, fixed):
        px, py = pos[pivot]
        cx, cy = pos[child]
        ux, uy = cx - px, cy - py
        ulen = math.hypot(ux, uy) or 1.0
        ux /= ulen
        uy /= ulen
        pen = 0.0
        for nbr in local[pivot]:
            if nbr not in fixed:
                continue
            vx, vy = pos[nbr][0] - px, pos[nbr][1] - py
            vlen = math.hypot(vx, vy) or 1.0
            cos_a = (ux * vx + uy * vy) / vlen
            pen += 1.2 * (cos_a + 0.5) ** 2
        return pen

    all_nodes = set(ordered_nodes)
    angle_steps = tuple(math.radians(deg) for deg in (
        -10, 10, -20, 20, -30, 30, -45, 45, -60, 60, -90, 90, -120, 120, 180
    ))

    for _sweep in range(2):
        improved = False
        for pivot, child, moving in bridges:
            fixed = all_nodes - moving
            if len(moving) == 1:
                min_d2, _ = nonbonded_metrics(positions, moving, fixed)
                if min_d2 >= 1.1:
                    continue
            base_min_d2, base_nb = nonbonded_metrics(positions, moving, fixed)
            base_pen = hinge_penalty(positions, pivot, child, fixed)
            base_score = base_nb + base_pen
            best_score = base_score
            best_min_d2 = base_min_d2
            best_sub = None
            px, py = positions[pivot]

            # 1. Exact 2D 180-degree planar reflection of branch across pivot->child axis
            # (preserves ALL bond lengths and ALL hinge angles identically).
            if len(moving) >= 2:
                cx, cy = positions[child]
                ax, ay = cx - px, cy - py
                alen2 = ax * ax + ay * ay
                if alen2 > 1e-12:
                    sub = {}
                    for k in moving:
                        dx, dy = positions[k][0] - px, positions[k][1] - py
                        proj = 2.0 * (dx * ax + dy * ay) / alen2
                        sub[k] = (px + proj * ax - dx, py + proj * ay - dy)
                    trial = dict(positions)
                    trial.update(sub)
                    t_min_d2, t_nb = nonbonded_metrics(trial, moving, fixed)
                    t_score = t_nb + base_pen
                    if (t_score < best_score - 1e-5
                            and (t_min_d2 >= 0.72 or t_min_d2 >= base_min_d2 - 1e-9)):
                        best_score, best_min_d2, best_sub = t_score, t_min_d2, sub

            # 2. Bounded rigid rotation of moving subtree around pivot atom.
            for delta in angle_steps:
                co, si = math.cos(delta), math.sin(delta)
                sub = {
                    k: (px + co * (positions[k][0] - px) - si * (positions[k][1] - py),
                        py + si * (positions[k][0] - px) + co * (positions[k][1] - py))
                    for k in moving
                }
                trial = dict(positions)
                trial.update(sub)
                t_min_d2, t_nb = nonbonded_metrics(trial, moving, fixed)
                t_score = t_nb + hinge_penalty(trial, pivot, child, fixed)
                if (t_score < best_score - 1e-5
                        and (t_min_d2 >= 0.72 or t_min_d2 >= base_min_d2 - 1e-9)):
                    best_score, best_min_d2, best_sub = t_score, t_min_d2, sub

            if best_sub is not None:
                positions.update(best_sub)
                improved = True
        if not improved:
            break


def layout_molecule(atoms, bonds):
    """Return heavy-atom positions and exact supplied internal bond records.

    Unit length is one bond. Disconnected atoms/components are drawn separately,
    and missing connectivity is reported rather than inferred from coordinates.
    """
    heavy = {str(a["id"]): a for a in atoms if str(a.get("elem", "")).upper() not in _H}
    graph = {key: set() for key in sorted(heavy)}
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
    positions, rings, offset = {}, [], 0.
    for nodes in sorted(components, key=lambda part: (-len(part), min(part))):
        local, cycles = _component_layout(nodes, graph)
        left, right = min(p[0] for p in local.values()), max(p[0] for p in local.values())
        middle = (min(p[1] for p in local.values())+max(p[1] for p in local.values()))/2
        positions.update((key, (point[0]-left+offset, point[1]-middle)) for key, point in local.items())
        rings.extend(cycles)
        offset += right-left+2.5
    if positions:
        middle = (min(p[0] for p in positions.values())+max(p[0] for p in positions.values()))/2
        positions = {key: (point[0]-middle, point[1]) for key, point in positions.items()}
    isolated = [key for key in graph if not graph[key]]
    warnings = []
    if isolated and len(heavy) > 1:
        warnings.append("{} 个重原子没有已知连接；未推断缺失化学键。".format(len(isolated)))
    if len(components) > 1:
        warnings.append("配体包含 {} 个独立连接组分。".format(len(components)))
    if invalid:
        warnings.append("忽略了格式无效的键记录。")
    lengths = [_distance2(positions[a], positions[b])**.5 for a, b, _ in internal]
    if any(d < .65 or d > 1.5 for d in lengths):
        warnings.append("复杂环系布局可能存在键长形变；连接关系以源结构为准。")
    keys = sorted(positions)
    if any(_distance2(positions[a], positions[b]) < .16 for i, a in enumerate(keys) for b in keys[i+1:]):
        warnings.append("复杂图布局存在原子重叠；请结合三维结构查看。")
    return {"positions": positions, "bonds": internal, "isolated": isolated,
            "warnings": warnings, "rings": rings, "backend": "builtin"}
