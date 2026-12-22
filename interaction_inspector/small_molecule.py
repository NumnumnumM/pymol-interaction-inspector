"""Source-linked small-molecule and receptor chemical contact drawings.

Only the detached analysis snapshot is read. Full heavy-atom fragments retain
their source bonds, orders and charges. Drawing coordinates never alter source
coordinates and no missing chemistry is perceived or supplied here.
"""

from collections import Counter, defaultdict
from copy import deepcopy
from functools import lru_cache
import bisect
import math

from .diagram_routes import (optimize_contact_routes, pair_metrics, obstacle_counts,
                             _EPS, _layout_checkpoint)
from .diagram_placement import (port_objective, swapped_orders, search_assignments,
                                choose_routed_assignment, refine_contact_labels)
from .ligand_layout import residue_key, _acyclic_bridges
from .peptide_model import _atoms, _heavy, _group_residues, _order_map, _fragment
from .peptide_layout import (_NoSpace, _box, _mean, _overlap, _inside, _number,
                             _new_fragment, _resolve_nodes, _place_titles,
                             _endpoints, _segment_box, _route, _rank_label_routes,
                             _detail, _relax_circular_arc_positions,
                             _route_and_label_contacts, _radial_compact_nodes,
                             _translate_plan_elements, _content_bbox,
                             _fragment_memo_scope, _copy_node)


def build_small_molecule_model(structure, rows, candidate, visible_indices=None):
    """Return full source fragments and exact independently numbered contacts.

    Side A/B is inferred for each source row. Numbers are assigned before the
    visible filter and are stable while filtering the same ligand. A missing
    endpoint is an explicit error rather than a dropped or substituted contact.
    The central ligand is retained even when no contacts are currently visible.
    """
    if not isinstance(structure, dict) or not candidate.get("key"):
        raise ValueError("小分子化学结构快照或配体身份无效。")
    # The temporary index only normalizes IDs. _fragment detaches all retained
    # atoms and external connections, so unretained context needs no deep copy.
    source = [dict(a) for a in _atoms(structure) if _heavy(a)]
    for atom in source:
        atom["id"] = str(atom["id"])
    by_id = {a["id"]: a for a in source}
    if len(by_id) != len(source):
        raise ValueError("小分子化学结构快照包含重复原子 ID。")
    grouped = _group_residues(source)
    ligand_key = candidate["key"]
    if ligand_key not in grouped:
        raise ValueError("所选配体的完整化学快照已缺失，请重新分析。")
    selected = []
    for index, original in enumerate(rows):
        a, b = original.get("a_residue"), original.get("b_residue")
        if (a == ligand_key) == (b == ligand_key):
            continue
        side, other = ("a", "b") if a == ligand_key else ("b", "a")
        receptor_key = original.get(other+"_residue")
        if receptor_key not in grouped:
            raise ValueError("接触 {} 缺少受体残基化学快照，请重新分析。".format(index+1))
        row = deepcopy(original)
        row.update(index=index, id=index, aFragment=a, bFragment=b,
                   ligandFragment=ligand_key, receptorFragment=receptor_key,
                   ligand_ids=[str(i) for i in row.get(side+"_ids", [])],
                   receptor_ids=[str(i) for i in row.get(other+"_ids", [])],
                   ligand_side=side.upper())
        allowed = {}
        for prefix, key in (("ligand", ligand_key), ("receptor", receptor_key)):
            allowed[prefix] = {a["id"] for a in grouped[key]}
            if not row[prefix+"_ids"] or not set(row[prefix+"_ids"]) <= allowed[prefix]:
                raise ValueError("接触 {} 的原子与来源残基不一致，请重新分析。".format(index+1))
        row["ligand_atom_pairs"] = [[str(pair[0] if side == "a" else pair[1]),
                                     str(pair[1] if side == "a" else pair[0]),
                                     *deepcopy(list(pair[2:]))]
                                    for pair in row.get("atom_pairs", []) if len(pair) >= 2]
        if any(pair[0] not in allowed["ligand"] or pair[1] not in allowed["receptor"]
               for pair in row["ligand_atom_pairs"]):
            raise ValueError("接触 {} 的原子对与来源残基不一致，请重新分析。".format(index+1))
        selected.append(row)
    for number, row in enumerate(selected, 1):
        row["number"] = number
    visible = None if visible_indices is None else set(visible_indices)
    shown = [row for row in selected if visible is None or row["index"] in visible]
    required = {ligand_key} | {row["receptorFragment"] for row in shown}
    bonds = [(str(b[0]), str(b[1]), b[2]) for b in structure.get("bonds", [])
             if len(b) >= 3 and str(b[0]) in by_id and str(b[1]) in by_id and str(b[0]) != str(b[1])]
    sequence = _order_map(grouped)
    fragments = {key: _fragment(key, grouped[key], bonds, by_id, sequence) for key in sorted(required)}
    warnings = []
    for key, fragment in fragments.items():
        warnings.extend(dict(warning, residueKey=key) for warning in fragment["warnings"]
                        if warning.get("message"))
        isolated = set(fragment["isolated"])
        if len(fragment["atoms"]) <= 1 or not isolated:
            continue
        for row in shown:
            ids = row["ligand_ids"] if key == ligand_key else row["receptor_ids"] if key == row["receptorFragment"] else []
            endpoints = sorted(isolated & set(ids))
            if not endpoints:
                continue
            names = "/".join(str(by_id[i].get("name", i)) for i in endpoints)
            message = "{} {} 的 {} 没有残基内源连接；接触已保留，未补造化学键。".format(
                fragment["resn"], fragment["resi"], names)
            row["source_warning"] = True
            row.setdefault("source_warnings", []).append(message)
            warnings.append(dict(code="isolated_contact_endpoint", residueKey=key,
                                 atomIds=endpoints, contactIndices=[row["index"]], message=message))
    return dict(candidate=deepcopy(candidate), ligand_key=ligand_key, fragments=fragments,
                rows=shown, warnings=warnings, outline=[], sites=[],
                all_contact_indices=[r["index"] for r in selected],
                summary=dict(interactions=len(shown), totalInteractions=len(selected),
                             residuePairs=len({(r["a_residue"], r["b_residue"]) for r in shown}),
                             receptorResidues=len(required)-1,
                             types=dict(Counter(r["type"] for r in shown))))


def _union(boxes):
    return _box([(b[0], b[1]) for b in boxes]+[(b[0]+b[2], b[1]+b[3]) for b in boxes])


@lru_cache(maxsize=32)
def _cached_ring_offsets(count, rx, ry):
    angles, lengths, last = [0.], [0.], (0., -ry)
    for i in range(1, 721):
        angle = i*math.tau/720
        point = (rx*math.sin(angle), -ry*math.cos(angle))
        angles.append(angle)
        lengths.append(lengths[-1]+math.dist(last, point))
        last = point
    offsets = []
    for i in range(count):
        # Offset by half a slot: one/two receptor structures sit at the sides,
        # rather than covering the central ligand caption above its structure.
        fraction = (i+.5)/count if count > 1 else .25
        target = fraction*lengths[-1]
        hi = min(720, max(1, bisect.bisect_left(lengths, target)))
        lo = hi-1
        angle = angles[lo]+(angles[hi]-angles[lo])*(target-lengths[lo])/(lengths[hi]-lengths[lo] or 1.)
        offsets.append((rx*math.sin(angle), -ry*math.cos(angle)))
    return tuple(offsets)


def _ring_slots(count, center, rx, ry):
    """Even arc spacing keeps the ellipse's top and bottom from crowding."""
    if not count:
        return []
    cx, cy = center
    if type(rx) is float and type(ry) is float and rx > 0. and ry > 0. and math.isfinite(rx) and math.isfinite(ry):
        return [(cx + ox, cy + oy) for ox, oy in _cached_ring_offsets(count, rx, ry)]
    angles, lengths, last = [0.], [0.], (0., -ry)
    for i in range(1, 721):
        angle = i*math.tau/720
        point = (rx*math.sin(angle), -ry*math.cos(angle))
        angles.append(angle)
        lengths.append(lengths[-1]+math.dist(last, point))
        last = point
    result = []
    for i in range(count):
        fraction = (i+.5)/count if count > 1 else .25
        target = fraction*lengths[-1]
        hi = min(720, max(1, bisect.bisect_left(lengths, target)))
        lo = hi-1
        angle = angles[lo]+(angles[hi]-angles[lo])*(target-lengths[lo])/(lengths[hi]-lengths[lo] or 1.)
        result.append((cx+rx*math.sin(angle), cy-ry*math.cos(angle)))
    return result


def _convex_hull(points):
    """Return unique 2D convex hull vertices ordered with positive cross product."""
    raw = [(float(p[0]), float(p[1])) for p in points]
    if not raw:
        return []
    # Deduplicate and sort in mean-centered, micro-quantized coordinates so
    # vertical/horizontal ties never flip hull[0] under canvas translation.
    mx = sum(p[0] for p in raw) / len(raw)
    my = sum(p[1] for p in raw) / len(raw)
    unique = {}
    for x, y in raw:
        key = (round(x - mx, 6), round(y - my, 6))
        unique.setdefault(key, (x, y))
    pts = [unique[k] for k in sorted(unique)]
    if len(pts) <= 2:
        return pts

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 1e-10:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 1e-10:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def _pca_align_horizontal(positions):
    """Align heavy-atom 2D coordinates so the first principal axis is horizontal."""
    keys = sorted(positions)
    if len(keys) <= 1:
        return {k: (float(positions[k][0]), float(positions[k][1])) for k in keys}
    pts = [positions[k] for k in keys]
    mx = sum(p[0] for p in pts) / len(pts)
    my = sum(p[1] for p in pts) / len(pts)
    centered = {k: (positions[k][0] - mx, positions[k][1] - my) for k in keys}
    cxx = sum(p[0] * p[0] for p in centered.values())
    cyy = sum(p[1] * p[1] for p in centered.values())
    cxy = sum(p[0] * p[1] for p in centered.values())
    if abs(cxy) > 1e-10 or abs(cxx - cyy) > 1e-10:
        theta = 0.5 * math.atan2(2.0 * cxy, cxx - cyy)
        co, si = math.cos(theta), math.sin(theta)
        var1 = co * co * cxx + 2.0 * co * si * cxy + si * si * cyy
        var2 = si * si * cxx - 2.0 * co * si * cxy + co * co * cyy
        if var2 > var1 + 1e-10:
            theta += math.pi * 0.5
        co, si = math.cos(-theta), math.sin(-theta)
        rotated = {k: (co * p[0] - si * p[1], si * p[0] + co * p[1]) for k, p in centered.items()}
    else:
        rotated = dict(centered)
    # Canonical deterministic sign orientation independent of eigenvector sign.
    for axis in (0, 1):
        for k in keys:
            val = rotated[k][axis]
            if abs(val) > 1e-7:
                if val < 0.0:
                    if axis == 0:
                        rotated = {kk: (-p[0], p[1]) for kk, p in rotated.items()}
                    else:
                        rotated = {kk: (p[0], -p[1]) for kk, p in rotated.items()}
                break
    return rotated


def _point_to_hull_depth(point, hull):
    """Return distance from ``point`` to nearest point on convex hull boundary."""
    if len(hull) <= 1:
        return 0.0
    n = len(hull)
    best = float("inf")
    px, py = point
    for i in range(n):
        a = hull[i]
        b = hull[(i + 1) % n]
        vx, vy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((px - a[0]) * vx + (py - a[1]) * vy) / (vx * vx + vy * vy or 1.0)))
        d = math.hypot(px - a[0] - t * vx, py - a[1] - t * vy)
        if d < best:
            best = d
    return best


def _optimize_ligand_pose(fragment, rows):
    """PCA-align ligand horizontally, test acyclic branch 180° flips and (sx, sy) reflections."""
    raw = {str(k): (float(p[0]), float(p[1])) for k, p in fragment.get("positions", {}).items()}
    if len(raw) <= 1:
        return raw, True
    pos = _pca_align_horizontal(raw)
    if not rows:
        return pos, True

    # Build local bond graph for optional acyclic single-bond 180° planar flips.
    graph = {k: set() for k in pos}
    for a, b, _order in fragment.get("bonds", ()):
        sa, sb = str(a), str(b)
        if sa in graph and sb in graph and sa != sb:
            graph[sa].add(sb)
            graph[sb].add(sa)
    by_rec = defaultdict(list)
    contact_atoms = set()
    for row in rows:
        by_rec[row["receptorFragment"]].append(row)
        contact_atoms.update(str(i) for i in row.get("ligand_ids", ()))

    def exposure_score(positions):
        hull = _convex_hull(positions.values())
        depth = 0.0
        anchors = []
        for rec_key in sorted(by_rec):
            ids = [str(i) for r in by_rec[rec_key] for i in r["ligand_ids"] if str(i) in positions]
            if not ids:
                continue
            anc = _mean(ids, positions)
            anchors.append(anc)
            depth += _point_to_hull_depth(anc, hull)
        # Mild bonus for wider separation among distinct receptor anchors.
        crowd = 0.0
        for i, a in enumerate(anchors):
            for b in anchors[i + 1:]:
                d = math.dist(a, b)
                if d < 1.2:
                    crowd += (1.2 - d) ** 2
        return depth + 0.5 * crowd

    rings = [tuple(str(x) for x in c) for c in fragment.get("rings", ())]
    bridges = _acyclic_bridges(graph, rings)
    all_nodes = set(pos)
    if bridges and contact_atoms:
        def min_nb_dist(positions, moving, fixed):
            best_d2 = float("inf")
            for a in moving:
                pa = positions[a]
                nbrs = graph[a]
                for b in fixed:
                    if b in nbrs:
                        continue
                    d2 = (pa[0] - positions[b][0]) ** 2 + (pa[1] - positions[b][1]) ** 2
                    if d2 < best_d2:
                        best_d2 = d2
            return math.sqrt(best_d2) if best_d2 < float("inf") else 10.0

        for pivot, child, moving in bridges:
            fixed = all_nodes - moving
            if len(moving) < 2 or len(fixed) < 2 or not (moving & contact_atoms):
                continue
            base_exp = exposure_score(pos)
            base_min = min_nb_dist(pos, moving, fixed)
            px, py = pos[pivot]
            cx, cy = pos[child]
            ax, ay = cx - px, cy - py
            alen2 = ax * ax + ay * ay
            if alen2 < 1e-12:
                continue
            trial = dict(pos)
            for k in moving:
                dx, dy = pos[k][0] - px, pos[k][1] - py
                proj = 2.0 * (dx * ax + dy * ay) / alen2
                trial[k] = (px + proj * ax - dx, py + proj * ay - dy)
            t_min = min_nb_dist(trial, moving, fixed)
            if t_min >= max(0.82, base_min - 0.05) and exposure_score(trial) < base_exp - 0.12:
                pos = _pca_align_horizontal(trial)

    # Evaluate the 4 global planar symmetries (0°/180° rotation + horizontal/vertical mirror)
    # to minimize contacts crowding the ligand caption band (top preferred).
    best_pose = None
    for rank, (sx, sy) in enumerate(((1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0))):
        cand = {k: (sx * p[0], sy * p[1]) for k, p in pos.items()}
        xs = [p[0] for p in cand.values()]
        ys = [p[1] for p in cand.values()]
        mx = (min(xs) + max(xs)) * 0.5
        my = (min(ys) + max(ys)) * 0.5
        half_span = max(1.0, (max(xs) - min(xs)) * 0.35)
        # Note: _geometry flips raw Y when projecting (raw +Y maps to screen top).
        top_crowd = 0
        bot_crowd = 0
        for rec_key in sorted(by_rec):
            ids = [str(i) for r in by_rec[rec_key] for i in r["ligand_ids"] if str(i) in cand]
            if not ids:
                continue
            anc = _mean(ids, cand)
            if abs(anc[0] - mx) <= half_span:
                if anc[1] > my:
                    top_crowd += 1
                elif anc[1] < my:
                    bot_crowd += 1
        title_on_top = top_crowd <= bot_crowd
        caption_hits = top_crowd if title_on_top else bot_crowd
        score = (caption_hits, 0 if title_on_top else 1, rank)
        if best_pose is None or score < best_pose[0]:
            best_pose = (score, cand, title_on_top)
    return best_pose[1], best_pose[2]


class _OffsetContour:
    """Exact C1-smooth Minkowski offset polygon around the ligand's convex hull.

    Consists of straight offset edges alternating with circular corner arcs of
    radius ``radius`` (exact total perimeter = hull_perimeter + 2*pi*radius).
    Screen coordinate convention: hull vertices are ordered with positive
    2D cross product so outward normal of edge (a -> b) is (dy/L, -dx/L).
    """

    def __init__(self, hull_points, radius):
        self.radius = max(1.0, float(radius))
        self.hull = list(hull_points) if hull_points else [(0.0, 0.0)]
        self.segments = []  # tuples of ('line', a, b, normal, s0, s1) or ('arc', center, a0, da, s0, s1)
        s = 0.0
        n = len(self.hull)
        if n == 1:
            c = self.hull[0]
            self.segments.append(("arc", c, -math.pi * 0.5, math.tau, 0.0, math.tau * self.radius))
            self.perimeter = math.tau * self.radius
            self.hull_perimeter = 0.0
            return
        if n == 2:
            a, b = self.hull[0], self.hull[1]
            dx, dy = b[0] - a[0], b[1] - a[1]
            elen = math.hypot(dx, dy) or 1.0
            n0 = (dy / elen, -dx / elen)
            n1 = (-n0[0], -n0[1])
            ang0 = math.atan2(n0[1], n0[0])
            ang1 = math.atan2(n1[1], n1[0])
            p0 = (a[0] + n0[0] * self.radius, a[1] + n0[1] * self.radius)
            p1 = (b[0] + n0[0] * self.radius, b[1] + n0[1] * self.radius)
            p2 = (b[0] + n1[0] * self.radius, b[1] + n1[1] * self.radius)
            p3 = (a[0] + n1[0] * self.radius, a[1] + n1[1] * self.radius)
            arc_len = math.pi * self.radius
            self.segments.append(("line", p0, p1, n0, s, s + elen)); s += elen
            self.segments.append(("arc", b, ang0, math.pi, s, s + arc_len)); s += arc_len
            self.segments.append(("line", p2, p3, n1, s, s + elen)); s += elen
            self.segments.append(("arc", a, ang1, math.pi, s, s + arc_len)); s += arc_len
            self.perimeter = s
            self.hull_perimeter = 2.0 * elen
            return
        normals = []
        edge_lens = []
        for i in range(n):
            a, b = self.hull[i], self.hull[(i + 1) % n]
            dx, dy = b[0] - a[0], b[1] - a[1]
            elen = math.hypot(dx, dy) or 1.0
            normals.append((dy / elen, -dx / elen))
            edge_lens.append(elen)
        self.hull_perimeter = sum(edge_lens)
        for i in range(n):
            a, b = self.hull[i], self.hull[(i + 1) % n]
            nx, ny = normals[i]
            elen = edge_lens[i]
            pa = (a[0] + nx * self.radius, a[1] + ny * self.radius)
            pb = (b[0] + nx * self.radius, b[1] + ny * self.radius)
            self.segments.append(("line", pa, pb, (nx, ny), s, s + elen))
            s += elen
            n_next = normals[(i + 1) % n]
            ang0 = math.atan2(ny, nx)
            ang1 = math.atan2(n_next[1], n_next[0])
            da = (ang1 - ang0) % math.tau
            if da > 1e-8:
                arc_len = da * self.radius
                self.segments.append(("arc", b, ang0, da, s, s + arc_len))
                s += arc_len
        self.perimeter = s

    def point_and_normal(self, s):
        s = float(s) % self.perimeter
        for seg in self.segments:
            if seg[-2] <= s <= seg[-1] + 1e-9:
                span = (seg[-1] - seg[-2]) or 1.0
                t = max(0.0, min(1.0, (s - seg[-2]) / span))
                if seg[0] == "line":
                    _, a, b, normal, _, _ = seg
                    return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t), normal
                _, c, a0, da, _, _ = seg
                ang = a0 + da * t
                nx, ny = math.cos(ang), math.sin(ang)
                return (c[0] + nx * self.radius, c[1] + ny * self.radius), (nx, ny)
        seg = self.segments[0]
        if seg[0] == "line":
            return seg[1], seg[3]
        _, c, a0, _, _, _ = seg
        nx, ny = math.cos(a0), math.sin(a0)
        return (c[0] + nx * self.radius, c[1] + ny * self.radius), (nx, ny)

    def outward_normal_for(self, anchor):
        """Local outward normal perpendicular to nearest hull edge (not canvas center ray)."""
        n = len(self.hull)
        ax, ay = anchor
        if n == 1:
            dx, dy = ax - self.hull[0][0], ay - self.hull[0][1]
            d = math.hypot(dx, dy)
            return (dx / d, dy / d) if d > 1e-8 else (0.0, -1.0)
        if n == 2:
            p0, p1 = self.hull
            vx, vy = p1[0] - p0[0], p1[1] - p0[1]
            elen = math.hypot(vx, vy) or 1.0
            t = ((ax - p0[0]) * vx + (ay - p0[1]) * vy) / (elen * elen)
            if t <= 0.12:
                return (-vx / elen, -vy / elen)
            if t >= 0.88:
                return (vx / elen, vy / elen)
            return (vy / elen, -vx / elen)
        # Find nearest boundary point on convex hull edges.
        best = None
        for i in range(n):
            a, b = self.hull[i], self.hull[(i + 1) % n]
            vx, vy = b[0] - a[0], b[1] - a[1]
            elen2 = vx * vx + vy * vy or 1.0
            elen = math.sqrt(elen2)
            t = max(0.0, min(1.0, ((ax - a[0]) * vx + (ay - a[1]) * vy) / elen2))
            qx, qy = a[0] + t * vx, a[1] + t * vy
            d = math.hypot(ax - qx, ay - qy)
            en = (vy / elen, -vx / elen)
            cand = (d, i, t, (qx, qy), en)
            if best is None or cand[0] < best[0]:
                best = cand
        d, i, t, q, en = best
        if t < 1e-3:
            # Near vertex i: blend incoming and outgoing edge normals.
            prev_a, prev_b = self.hull[(i - 1) % n], self.hull[i]
            pvx, pvy = prev_b[0] - prev_a[0], prev_b[1] - prev_a[1]
            plen = math.hypot(pvx, pvy) or 1.0
            pn = (pvy / plen, -pvx / plen)
            bx, by = pn[0] + en[0], pn[1] + en[1]
            bl = math.hypot(bx, by) or 1.0
            return (bx / bl, by / bl)
        if t > 1.0 - 1e-3:
            nxt_a, nxt_b = self.hull[(i + 1) % n], self.hull[(i + 2) % n]
            nvx, nvy = nxt_b[0] - nxt_a[0], nxt_b[1] - nxt_a[1]
            nlen = math.hypot(nvx, nvy) or 1.0
            nn = (nvy / nlen, -nvx / nlen)
            bx, by = en[0] + nn[0], en[1] + nn[1]
            bl = math.hypot(bx, by) or 1.0
            return (bx / bl, by / bl)
        return en

    def project_anchor(self, anchor, ideal_dist=None):
        """Return (s, point, normal) on the offset contour closest to anchor + ideal_dist*n."""
        normal = self.outward_normal_for(anchor)
        dist = self.radius if ideal_dist is None else float(ideal_dist)
        target = (anchor[0] + normal[0] * dist, anchor[1] + normal[1] * dist)
        best = None
        tx, ty = target
        for seg in self.segments:
            if seg[0] == "line":
                _, a, b, n_seg, s0, s1 = seg
                vx, vy = b[0] - a[0], b[1] - a[1]
                v2 = vx * vx + vy * vy or 1.0
                t = max(0.0, min(1.0, ((tx - a[0]) * vx + (ty - a[1]) * vy) / v2))
                pt = (a[0] + t * vx, a[1] + t * vy)
                d = math.dist(pt, target)
                s_val = s0 + t * (s1 - s0)
                if best is None or d < best[0]:
                    best = (d, s_val, pt, n_seg)
            else:
                _, c, a0, da, s0, s1 = seg
                ang = math.atan2(ty - c[1], tx - c[0])
                rel = (ang - a0) % math.tau
                if rel <= da:
                    t = rel / (da or 1.0)
                else:
                    # Clamp to nearer arc endpoint.
                    d_end = math.tau - rel
                    d_start = rel - da
                    t = 0.0 if d_end < d_start else 1.0
                eff_ang = a0 + t * da
                nx, ny = math.cos(eff_ang), math.sin(eff_ang)
                pt = (c[0] + nx * self.radius, c[1] + ny * self.radius)
                d = math.dist(pt, target)
                s_val = s0 + t * (s1 - s0)
                if best is None or d < best[0]:
                    best = (d, s_val, pt, (nx, ny))
        return best[1] % self.perimeter, best[2], best[3]


def _central_fragment(model, width, height):
    key = model["ligand_key"]
    fragment = deepcopy(model["fragments"][key])
    posed_pos, title_on_top = _optimize_ligand_pose(fragment, model.get("rows", ()))
    fragment["positions"] = posed_pos
    bounds = _box(list(fragment["positions"].values()))
    center = (width / 2.0, height / 2.0)
    # Give horizontal elongated ligands generous horizontal span and compact vertical span.
    max_w = min(480.0, max(300.0, width * 0.48))
    max_h = min(280.0, max(200.0, height * 0.34))
    rect = (center[0] - max_w * 0.5, center[1] - max_h * 0.5, max_w, max_h)
    node = _new_fragment(key, fragment, center, rect, (1, 0), [], "ligand:" + key, "ligand",
                         max_scale=28., optimize_orientation=False)
    # Place ligand caption snugly on the sparser side (top preferred).
    text = node["title"]
    tw = text["bounds"][2]
    b = node["bounds"]
    if title_on_top:
        point = (b[0] + b[2] * 0.5, b[1] - 11.0)
        text.update(point=point, bounds=(point[0] - tw / 2.0, point[1] - 15.0, tw, 20.0))
    else:
        point = (b[0] + b[2] * 0.5, b[1] + b[3] + 22.0)
        text.update(point=point, bounds=(point[0] - tw / 2.0, point[1] - 15.0, tw, 20.0))
    return node


def _contour_slots_and_order(ligand, by_receptor, fragments, *, compact_receptors=False, extra_radius=0.0):
    """Compute offset-contour close slots and ideal cyclic receptor order."""
    keys = sorted(by_receptor)
    if not keys:
        return [], [], {}
    anchors = {
        key: _mean([i for row in by_receptor[key] for i in row["ligand_ids"]], ligand["positions"])
        for key in keys
    }
    hull = _convex_hull(ligand["positions"].values())
    # Estimate each receptor's real tangential footprint under the active backbone mode.
    est_widths = {}
    est_depths = []
    for key in keys:
        ids = list(dict.fromkeys(i for row in by_receptor[key] for i in row["receptor_ids"]))
        probe = _new_fragment(key, fragments[key], (0.0, 0.0), (-75.0, -60.0, 150.0, 120.0),
                              (1.0, 0.0), ids, "receptor:" + key, "receptor",
                              max_scale=23.0, compact_backbone=compact_receptors)
        bw, bh = probe["bounds"][2], probe["bounds"][3]
        tw = probe["title"]["bounds"][2]
        est_widths[key] = max(78.0 if compact_receptors else 96.0,
                              min(148.0, max(bw, bh) * 0.82 + 20.0, max(bw, tw * 0.72) + 18.0))
        est_depths.append(min(bw, bh) * 0.5)
    avg_depth = sum(est_depths) / len(est_depths)
    # Keep ideal chemical contact length in the tight 85-115 px band.
    base_radius = (88.0 if compact_receptors else 98.0) + avg_depth * 0.55
    hull_perim = _OffsetContour(hull, 1.0).hull_perimeter
    needed_perim = sum(est_widths.values()) * 1.08
    radius = max(base_radius, (needed_perim - hull_perim) / math.tau) + extra_radius
    contour = _OffsetContour(hull, radius)

    projected = []
    for key in keys:
        s_val, _pt, _nrm = contour.project_anchor(anchors[key], ideal_dist=radius)
        projected.append((s_val, key))
    projected.sort(key=lambda item: (item[0], item[1]))
    ordered_keys = [key for _s, key in projected]
    target_s = [s for s, _key in projected]
    slot_widths = [est_widths[k] for k in ordered_keys]
    relaxed_s = _relax_circular_arc_positions(target_s, slot_widths, contour.perimeter)
    slots = [contour.point_and_normal(s) for s in relaxed_s]
    return ordered_keys, slots, anchors


class _LazySlotCache:
    """Shared per-attempt cache computing each (receptor, slot) fragment at most once."""

    def __init__(self, keys, slots, grouped, ligand, fragments, anchors, *, compact_receptors=False):
        self._slots = slots
        self._grouped = grouped
        self._ligand = ligand
        self._fragments = fragments
        self._anchors = anchors
        self._compact = compact_receptors
        self._box_w = 152.0 if compact_receptors else 174.0
        self._box_h = 128.0 if compact_receptors else 142.0
        self._nodes = {}
        self._key_meta = {}
        for key in keys:
            ids = list(dict.fromkeys(i for row in grouped[key] for i in row["receptor_ids"]))
            c_targets = []
            for row in grouped[key]:
                lpt = _mean(row["ligand_ids"], ligand["positions"])
                for rid in row["receptor_ids"]:
                    c_targets.append((rid, lpt))
            self._key_meta[key] = (ids, c_targets)

    def _build(self, key, slot):
        ids, c_targets = self._key_meta[key]
        anc = self._anchors[key]
        point, normal = self._slots[slot]
        dx, dy = anc[0] - point[0], anc[1] - point[1]
        dlen = math.hypot(dx, dy)
        if dlen > 1e-6:
            direction = (dx / dlen - 0.35 * normal[0], dy / dlen - 0.35 * normal[1])
        else:
            direction = (-normal[0], -normal[1])
        node = _new_fragment(
            key, self._fragments[key], point,
            (point[0] - self._box_w * 0.5, point[1] - self._box_h * 0.5, self._box_w, self._box_h),
            direction, ids, "receptor:" + key, "receptor",
            max_scale=23.0, compact_backbone=self._compact,
            contact_targets=c_targets,
        )
        self._nodes[key, slot] = node
        return node

    def __getitem__(self, item):
        node = self._nodes.get(item)
        if node is None:
            node = self._build(*item)
        return node

    def get_copy(self, key, slot):
        return _copy_node(self[key, slot])


def _receptor_slot_cache(keys, slots, grouped, ligand, fragments, anchors, *, compact_receptors=False):
    lazy = _LazySlotCache(keys, slots, grouped, ligand, fragments, anchors,
                          compact_receptors=compact_receptors)
    return {(key, slot): lazy[key, slot] for key in keys for slot in range(len(slots))}


def _contour_neighbours(order):
    """Yield 2-swaps, adjacent 3-cycles, and cyclic shifts for contour slot search."""
    order = tuple(order)
    seen = set()
    for trial in swapped_orders(order):
        if trial not in seen:
            seen.add(trial)
            yield trial
    n = len(order)
    if n >= 3:
        for i in range(n):
            j, k = (i + 1) % n, (i + 2) % n
            for perm in ((order[j], order[k], order[i]), (order[k], order[i], order[j])):
                lst = list(order)
                lst[i], lst[j], lst[k] = perm
                trial = tuple(lst)
                if trial not in seen:
                    seen.add(trial)
                    yield trial


def _work_canvas(width, height, *, receptor_count=0, extra_radius=0.0):
    """Shared virtual canvas so slot assignment and overview use identical contour slots."""
    base_w = max(width + 320.0, 1400.0)
    base_h = max(height + 320.0, 1400.0)
    if receptor_count >= 28 or extra_radius > 0.0:
        span = max(base_w, base_h) + extra_radius * 2.0
        return span, max(base_h + extra_radius * 2.0, span)
    return base_w, base_h


def _build_slot_context(model, width, height, *, compact_receptors=False, extra_radius=0.0, receptor_count=0):
    """Compute central fragment, contour slots, and lazy receptor cache once per attempt."""
    work_w, work_h = _work_canvas(width, height, receptor_count=receptor_count, extra_radius=extra_radius)
    ligand = _central_fragment(model, work_w, work_h)
    grouped = defaultdict(list)
    for row in model["rows"]:
        grouped[row["receptorFragment"]].append(row)
    keys, slots, anchors = _contour_slots_and_order(
        ligand, grouped, model["fragments"],
        compact_receptors=compact_receptors, extra_radius=extra_radius,
    )
    cache = _LazySlotCache(keys, slots, grouped, ligand, model["fragments"], anchors,
                           compact_receptors=compact_receptors)
    return dict(work_w=work_w, work_h=work_h, ligand=ligand, grouped=grouped,
                keys=keys, slots=slots, anchors=anchors, cache=cache)


def _small_assignments(model, width, height, *, compact_receptors=False, extra_radius=0.0, _ctx=None):
    ctx = _ctx or _build_slot_context(
        model, width, height, compact_receptors=compact_receptors, extra_radius=extra_radius,
    )
    keys = ctx["keys"]
    if len(keys) <= 1:
        return [tuple(keys)]
    ligand, grouped, slots, anchors, cache = (
        ctx["ligand"], ctx["grouped"], ctx["slots"], ctx["anchors"], ctx["cache"],
    )
    slot_data = {}
    cross_cache = {}
    eps = _EPS

    def get_slot_data(key, slot):
        entry = slot_data.get((key, slot))
        if entry is None:
            rec = cache[key, slot]
            paths = tuple(_endpoints(row, ligand, rec) for row in grouped[key])
            aabbs = tuple(
                (a[0] if a[0] < b[0] else b[0], a[1] if a[1] < b[1] else b[1],
                 b[0] if b[0] > a[0] else a[0], b[1] if b[1] > a[1] else a[1])
                for a, b in paths
            )
            dists = tuple(math.dist(a, b) for a, b in paths)
            pt, nrm = slots[slot]
            anc = anchors[key]
            vx, vy = pt[0] - anc[0], pt[1] - anc[1]
            vl = math.hypot(vx, vy) or 1.0
            dot = (vx * nrm[0] + vy * nrm[1]) / vl
            ang = 14.0 * max(0.0, 1.0 - dot)
            entry = (paths, aabbs, dists, ang)
            slot_data[key, slot] = entry
        return entry

    def score(order):
        _layout_checkpoint()
        all_paths = []
        all_aabbs = []
        length = 0.0
        ang_pen = 0.0
        for slot, key in enumerate(order):
            paths, aabbs, dists, ang = get_slot_data(key, slot)
            all_paths.extend(paths)
            all_aabbs.extend(aabbs)
            for d in dists:
                length += d
            ang_pen += ang
        cross = 0
        m = len(all_paths)
        for i in range(m):
            ax0, ay0, ax1, ay1 = all_aabbs[i]
            pa = all_paths[i]
            for j in range(i + 1, m):
                bx0, by0, bx1, by1 = all_aabbs[j]
                if ax1 + eps < bx0 or bx1 + eps < ax0 or ay1 + eps < by0 or by1 + eps < ay0:
                    continue
                pb = all_paths[j]
                ck = (pa, pb)
                c = cross_cache.get(ck)
                if c is None:
                    c = pair_metrics(pa, pb)[0]
                    cross_cache[ck] = c
                cross += c
        return cross, round(length + ang_pen, 6)

    shifts = [tuple(keys[shift:] + keys[:shift]) for shift in range(len(keys))]
    initial = min(shifts, key=lambda order: (score(order), repr(order)))
    return search_assignments(initial, _contour_neighbours, score, limit=120, rounds=3, keep=5)


def _overview(model, width, height, placement=None, *,
              compact_receptors=False, show_index=True, extra_radius=0.0, _ctx=None):
    rows = model["rows"]
    ctx = _ctx or _build_slot_context(
        model, width, height, compact_receptors=compact_receptors, extra_radius=extra_radius,
    )
    work_w, work_h = ctx["work_w"], ctx["work_h"]
    ligand = _copy_node(ctx["ligand"])
    core = _union([ligand["bounds"], ligand["title"]["bounds"]])
    lig_center = (ligand["bounds"][0] + ligand["bounds"][2] * 0.5,
                  ligand["bounds"][1] + ligand["bounds"][3] * 0.5)
    ordered_keys, anchors, cache = ctx["keys"], ctx["anchors"], ctx["cache"]
    if placement is not None and len(placement) == len(ordered_keys):
        assigned = tuple(placement)
    else:
        assigned = tuple(ordered_keys)
    receptors = {key: cache.get_copy(key, slot) for slot, key in enumerate(assigned)}
    outer = [receptors[key] for key in assigned]

    _resolve_nodes(outer, core, work_w, work_h)
    pairs = [(row, ligand, receptors[row["receptorFragment"]]) for row in rows]
    # Pick the clearest adjacent ligand-title slot (top-center preferred) to avoid crossing contact rays.
    if pairs:
        lb = ligand["bounds"]
        tw = ligand["title"]["bounds"][2]
        raw_rays = [_endpoints(*pair) for pair in pairs]
        outer_boxes = [n["bounds"] for n in outer]
        cand_titles = [
            (0, (lb[0] + lb[2] * 0.5, lb[1] - 11.0)),
            (1, (lb[0] + lb[2] * 0.5, lb[1] + lb[3] + 22.0)),
            (2, (lb[0] - tw * 0.5 - 10.0, lb[1] + lb[3] * 0.5 + 5.0)),
            (3, (lb[0] + lb[2] + tw * 0.5 + 10.0, lb[1] + lb[3] * 0.5 + 5.0)),
        ]
        best_t = None
        for rank, pt in cand_titles:
            tbox = (pt[0] - tw * 0.5, pt[1] - 15.0, tw, 20.0)
            if any(_overlap(tbox, ob, 6.0) for ob in outer_boxes):
                continue
            hits = sum(_segment_box(a, b, tbox) for a, b in raw_rays)
            cand_score = (hits, rank)
            if best_t is None or cand_score < best_t[0]:
                best_t = (cand_score, pt, tbox)
        if best_t is not None:
            ligand["title"].update(point=best_t[1], bounds=best_t[2])
            core = _union([ligand["bounds"], ligand["title"]["bounds"]])
    # Pre-title radial compaction pulls resolved receptors snugly toward their ligand contact anchors,
    # while keeping a clean ~30 px corridor around the ligand so inline distance labels sit directly on lines.
    _radial_compact_nodes(
        outer, lambda n: anchors[n["key"]], [ligand] + outer, core, work_w, work_h, pairs,
        with_titles=False, pad=14.0, core_pad=30.0, min_contact_dist=72.0,
    )
    _place_titles(outer, core, work_w, work_h, center=lig_center, soft_paths=[
        _endpoints(*pair) for pair in pairs])
    # Post-title tight radial compaction (respecting title outwardness, adjacency, and clearance).
    _radial_compact_nodes(
        outer, lambda n: anchors[n["key"]], [ligand] + outer, core, work_w, work_h, pairs,
        with_titles=True, pad=12.0, core_pad=28.0, min_contact_dist=70.0,
    )

    nodes = [ligand] + outer
    contacts, routing = _route_and_label_contacts(
        rows, lambda row: (ligand, receptors[row["receptorFragment"]]),
        nodes, work_w, work_h, core=None,
    )

    # Adaptive tight canvas cropping and recentering.
    min_x, min_y, max_x, max_y = _content_bbox(nodes, contacts)
    margin = 32.0
    content_w = max_x - min_x
    content_h = max_y - min_y
    final_width = max(740.0, math.ceil(content_w + 2.0 * margin))
    body_height = max(240.0, math.ceil(content_h + 2.0 * margin))
    shift_x = (final_width - content_w) * 0.5 - min_x
    shift_y = margin - min_y
    _translate_plan_elements(shift_x, shift_y, nodes, contacts)
    for c in contacts:
        row = c["row"]
        start, end = _endpoints(row, ligand, receptors[row["receptorFragment"]])
        c["points"] = [start] + list(c["points"][1:-1]) + [end]

    entries = []
    notes = []
    if show_index:
        columns = max(1, min(4, int((final_width - 48.0) // 220.0)))
        index_rows = max(1, math.ceil(len(rows) / columns))
        col_width = (final_width - 48.0) / columns
        index_top = body_height + 44.0
        for i, row in enumerate(sorted(rows, key=lambda r: r["number"])):
            slot, col = divmod(i, columns)
            entries.append(dict(index=row["index"], number=_number(row), row=row,
                                position=(24.0 + col * col_width, index_top + slot * 24.0),
                                width=col_width - 10.0, height=23.0))
        notes = [dict(text="配体结构与受体残基 · 接触索引 / Å",
                      point=(final_width / 2.0, body_height + 26.0), anchor="middle")]
        if not rows:
            notes = [dict(text="当前筛选中没有该配体的接触；完整配体结构仍保留。",
                          point=(final_width / 2.0, body_height + 26.0), anchor="middle")]
        final_height = body_height + index_rows * 24.0 + 64.0
    else:
        if not rows:
            notes = [dict(text="当前筛选中没有该配体的接触；完整配体结构仍保留。",
                          point=(final_width / 2.0, body_height + 16.0), anchor="middle")]
            final_height = body_height + 36.0
        else:
            final_height = body_height

    placed = [c["label_bounds"] for c in contacts]
    route_obstacles = routing["route_obstacles"]
    return dict(width=final_width, height=final_height, view="overview", detail_index=None,
                fragments=nodes, trace=[], trace_labels=[],
                contacts=sorted(contacts, key=lambda c: int(c["number"])),
                index_entries=entries, notes=notes,
                diagnostics=dict(contact_count=len(contacts), structure_count=len(nodes),
                                 **obstacle_counts(nodes, placed), route_obstacles=route_obstacles,
                                 protected_bounds=[], label_bounds=placed, **{
                                     k: v for k, v in routing.items() if k != "route_obstacles"}))


def layout_small_molecule(model, width=1000, detail_index=None, *,
                          compact_receptors=False, show_index=True):
    """Lay out every visible contact, or exactly one source-indexed detail.

    The intrinsic canvas grows rather than hiding receptor structures or rows.
    It is independent of display zoom, theme, PNG and SVG export.
    """
    width = float(width)
    if not math.isfinite(width) or width > 16000:
        raise ValueError("二维图宽度无效。")
    width = max(740., width)
    rows = model.get("rows", [])
    if detail_index is not None:
        row = next((r for r in rows if r["index"] == detail_index), None)
        if row is None:
            raise ValueError("所选接触不在当前小分子结果中。")
        return _detail(model, width, row)
    count = len({r["receptorFragment"] for r in rows})
    height = max(620., 400. + count * 30., 420. + len(rows) * 12.)
    if count >= 28:
        height = max(height, 400. + count * 48.)
    if not rows:
        height = 420.
    with _fragment_memo_scope():
        for attempt in range(7):
            _layout_checkpoint()
            if height + attempt * 180. > 24000:
                raise ValueError("完整接触图超过画布上限；请缩小目标范围，未省略任何接触。")
            try:
                actual_height = height + attempt * 180.
                extra_r = (max(0, count - 26) * 14.0 + attempt * 48.0) if count >= 28 else attempt * 34.0
                ctx = _build_slot_context(
                    model, width, actual_height,
                    compact_receptors=compact_receptors, extra_radius=extra_r,
                    receptor_count=count,
                )
                assignments = _small_assignments(
                    model, width, actual_height,
                    compact_receptors=compact_receptors, extra_radius=extra_r, _ctx=ctx,
                )
                return choose_routed_assignment(
                    assignments[0], assignments,
                    lambda state: _overview(
                        model, width, actual_height, state,
                        compact_receptors=compact_receptors, show_index=show_index,
                        extra_radius=extra_r, _ctx=ctx,
                    ),
                    max_extra=1 if len(rows) > 26 else 3,
                )
            except _NoSpace:
                if attempt == 6:
                    raise ValueError("无法在完整画布中清晰放置全部结构，请缩小目标范围。")
