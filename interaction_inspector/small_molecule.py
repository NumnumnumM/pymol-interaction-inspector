"""Unified topology-first small-molecule and receptor chemical contact drawings.

Only the detached analysis snapshot is read. Full heavy-atom fragments retain
their source bonds, orders and charges. Drawing coordinates never alter source
coordinates and no missing chemistry is perceived or supplied here.

Handles both classic and editorial (PoseView / adaptive L0-L1-L2) layouts
through ONE deterministic pipeline:
1. PCA-aligned ligand posing with acyclic branch exposure flips.
2. Adaptive variable-radius / 2-tier offset contour with composite footprints.
3. Fast incremental O(N) cyclic 2-opt crossing minimization decoupled from
   fragment geometry rebuilds.
4. O(N) outward title placement + hub-coordinated Bezier routing + O(K)
   analytical 1D interval-clipping distance pills.
"""

from collections import Counter, defaultdict
from copy import deepcopy
import math

from .diagram_routes import (pair_metrics, route_metrics, obstacle_counts,
                             path_bends, _EPS, _layout_checkpoint)
from .diagram_placement import (swapped_orders, search_assignments,
                                choose_routed_assignment, optimize_cyclic_order_2opt)
from .ligand_layout import residue_key, _acyclic_bridges
from .peptide_model import _atoms, _heavy, _group_residues, _order_map, _fragment
from .peptide_layout import (_NoSpace, _box, _mean, _overlap, _inside, _number,
                             _caption, _new_fragment, _resolve_nodes, _place_titles,
                             _endpoints, _endpoints_for_nodes, _segment_box, _detail,
                             _relax_circular_arc_positions, _route_and_label_contacts,
                             _radial_compact_nodes, _translate_plan_elements,
                             _content_bbox, _fragment_memo_scope, _copy_node, _move)


_AROMATIC_RESN = frozenset({"PHE", "TYR", "TRP", "HIS", "HID", "HIE", "HIP"})


def build_small_molecule_model(structure, rows, candidate, visible_indices=None):
    """Return full source fragments and exact independently numbered contacts.

    Side A/B is inferred for each source row. Numbers are assigned before the
    visible filter and are stable while filtering the same ligand. A missing
    endpoint is an explicit error rather than a dropped or substituted contact.
    The central ligand is retained even when no contacts are currently visible.
    """
    if not isinstance(structure, dict) or not candidate.get("key"):
        raise ValueError("小分子化学结构快照或配体身份无效。")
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
        receptor_key = original.get(other + "_residue")
        if receptor_key not in grouped:
            raise ValueError("接触 {} 缺少受体残基化学快照，请重新分析。".format(index + 1))
        row = deepcopy(original)
        row.update(index=index, id=index, aFragment=a, bFragment=b,
                   ligandFragment=ligand_key, receptorFragment=receptor_key,
                   ligand_ids=[str(i) for i in row.get(side + "_ids", [])],
                   receptor_ids=[str(i) for i in row.get(other + "_ids", [])],
                   ligand_side=side.upper())
        allowed = {}
        for prefix, key in (("ligand", ligand_key), ("receptor", receptor_key)):
            allowed[prefix] = {a["id"] for a in grouped[key]}
            if not row[prefix + "_ids"] or not set(row[prefix + "_ids"]) <= allowed[prefix]:
                raise ValueError("接触 {} 的原子与来源残基不一致，请重新分析。".format(index + 1))
        row["ligand_atom_pairs"] = [[str(pair[0] if side == "a" else pair[1]),
                                     str(pair[1] if side == "a" else pair[0]),
                                     *deepcopy(list(pair[2:]))]
                                    for pair in row.get("atom_pairs", []) if len(pair) >= 2]
        if any(pair[0] not in allowed["ligand"] or pair[1] not in allowed["receptor"]
               for pair in row["ligand_atom_pairs"]):
            raise ValueError("接触 {} 的原子对与来源残基不一致，请重新分析。".format(index + 1))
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
                             receptorResidues=len(required) - 1,
                             types=dict(Counter(r["type"] for r in shown))))


def _union(boxes):
    return _box([(b[0], b[1]) for b in boxes] + [(b[0] + b[2], b[1] + b[3]) for b in boxes])


def _convex_hull(points):
    """Return unique 2D convex hull vertices ordered with positive cross product."""
    raw = [(float(p[0]), float(p[1])) for p in points]
    if not raw:
        return []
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

    best_pose = None
    for rank, (sx, sy) in enumerate(((1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0))):
        cand = {k: (sx * p[0], sy * p[1]) for k, p in pos.items()}
        xs = [p[0] for p in cand.values()]
        ys = [p[1] for p in cand.values()]
        mx = (min(xs) + max(xs)) * 0.5
        my = (min(ys) + max(ys)) * 0.5
        half_span = max(1.0, (max(xs) - min(xs)) * 0.35)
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
    """Exact C1-smooth Minkowski offset polygon around the ligand's convex hull."""

    def __init__(self, hull_points, radius):
        self.radius = max(1.0, float(radius))
        self.hull = list(hull_points) if hull_points else [(0.0, 0.0)]
        self.segments = []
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
        _d, i, t, _q, en = best
        if t < 1e-3:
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
    center = (width / 2.0, height / 2.0)
    max_w = min(480.0, max(300.0, width * 0.48))
    max_h = min(280.0, max(200.0, height * 0.34))
    rect = (center[0] - max_w * 0.5, center[1] - max_h * 0.5, max_w, max_h)
    node = _new_fragment(key, fragment, center, rect, (1, 0), [], "ligand:" + key, "ligand",
                         max_scale=28.0, optimize_orientation=False)
    node["display_mode"] = "chemical"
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


def _infer_functional_tag(fragment, rec_rows):
    """Pure display tag from supplied atom names/elements/charges (no perception mutation)."""
    if not rec_rows:
        return ""
    resn = str(fragment.get("resn", "")).upper()
    kinds = {r.get("type", "") for r in rec_rows}
    if kinds == {"hydrophobic"}:
        return "Ar" if resn in _AROMATIC_RESN else "Aliph"
    if kinds & {"pi_stacking", "cation_pi"} and resn in _AROMATIC_RESN:
        return "Ar"
    by_id = {str(a["id"]): a for a in fragment.get("atoms", ())}
    c_atoms = [by_id[str(aid)] for r in rec_rows for aid in r.get("receptor_ids", ()) if str(aid) in by_id]
    for a in c_atoms:
        chg = a.get("formal_charge") or 0
        nm = str(a.get("name", "")).upper()
        el = str(a.get("elem", "")).upper()
        if chg > 0 or (resn == "LYS" and nm == "NZ"):
            return "NH₃⁺"
        if resn == "ARG" and nm in ("NH1", "NH2", "NE", "CZ"):
            return "NH₂⁺"
        if chg < 0 or (resn in ("ASP", "GLU") and nm in ("OD1", "OD2", "OE1", "OE2")):
            return "COO⁻"
        if el == "O" and nm in ("OG", "OG1", "OH"):
            return "OH"
        if el == "O" and nm in ("O", "OXT", "OD1", "OE1"):
            return "C=O"
        if el == "N" and nm in ("N", "ND2", "NE2", "NE1", "ND1"):
            return "N–H"
        if el == "S":
            return "SH" if resn == "CYS" else "S"
    return "Ar" if resn in _AROMATIC_RESN else ""


def _build_pill_receptor_node(key, fragment, center_pt, rec_rows, occurrence, *,
                              is_hydrophobic_only=False):
    """Build a crisp L0 typed receptor pill retaining all source atom positions."""
    cx, cy = float(center_pt[0]), float(center_pt[1])
    resn = str(fragment.get("resn", "")).strip() or "?"
    resi = str(fragment.get("resi", "")).strip()
    chain = str(fragment.get("chain", "")).strip()
    tag = _infer_functional_tag(fragment, rec_rows)
    core_txt = f"{resn} {resi}".strip()
    pw = max(78.0, len(core_txt) * 7.8 + 26.0
             + (len(chain) * 6.8 + 14.0 if chain else 0.0)
             + (len(tag) * 6.2 + 12.0 if tag else 0.0))
    ph = 26.0
    bounds = (cx - pw * 0.5, cy - ph * 0.5, pw, ph)

    # Collapse source atom positions cleanly to pill center (preserving 100% IDs & finiteness).
    raw = {str(k): (float(p[0]), float(p[1])) for k, p in fragment.get("positions", {}).items()}
    if raw:
        mx = sum(p[0] for p in raw.values()) / len(raw)
        my = sum(p[1] for p in raw.values()) / len(raw)
        positions = {k: (cx + (p[0] - mx) * 0.02, cy + (p[1] - my) * 0.02) for k, p in raw.items()}
    else:
        positions = {}
    all_heavy = sorted(positions)
    caption = _caption(fragment)
    # Zero-area dummy title placed just outside bounds so _move/FragmentDragPreview work
    # while peptide_drawing renders the pill label directly inside bounds.
    title = dict(
        text=caption,
        point=(cx, cy),
        anchor="middle",
        bounds=(bounds[0], bounds[1] - 1.0, 0.0, 0.0),
        placement="outward",
        editorial_style="receptor",
    )
    node = dict(
        key=key,
        occurrence=occurrence,
        role="receptor",
        display_mode="pill",
        poseview_mode="pill",
        functional_tag=tag,
        hydrophobic_only=bool(is_hydrophobic_only),
        fragment=fragment,
        center=(cx, cy),
        bounds=bounds,
        pill_rect=bounds,
        positions=positions,
        ports=[],
        highlight_ids=list(dict.fromkeys(i for r in rec_rows for i in r["receptor_ids"])),
        hidden_atom_ids=all_heavy,
        title=title,
    )
    if fragment.get("analysis_side") is not None:
        node["analysis_side"] = fragment["analysis_side"]
        node["title"]["color"] = "side_" + str(fragment["analysis_side"]).lower()
    elif fragment.get("analysis_conflict"):
        node["analysis_side"] = None
        node["title"]["color"] = "muted"
    return node


def _contour_slots_and_order(ligand, by_receptor, fragments, *, compact_receptors=False,
                             extra_radius=0.0, pill_keys=(), editorial=False,
                             regional=False, same_chain=False):
    """Compute adaptive variable-radius / 2-tier offset-contour slots & initial cyclic order."""
    keys = sorted(by_receptor)
    if not keys:
        return [], [], {}, {}
    pill_set = set(pill_keys)
    anchors = {
        key: _mean([i for row in by_receptor[key] for i in row["ligand_ids"]], ligand["positions"])
        for key in keys
    }
    hull = _convex_hull(ligand["positions"].values())

    est_widths = {}
    est_depths = []
    if editorial:
        from .diagram_editorial import _new_stub_node
    for key in keys:
        if key in pill_set:
            probe_pill = _build_pill_receptor_node(
                key, fragments[key], (0.0, 0.0), by_receptor[key], "receptor:" + key,
                is_hydrophobic_only=all(r.get("type") == "hydrophobic" for r in by_receptor[key]),
            )
            pw, ph = probe_pill["bounds"][2], probe_pill["bounds"][3]
            est_widths[key] = max(68.0, min(118.0, pw * 0.78 + 16.0))
            est_depths.append(ph * 0.5 + 4.0)
        elif editorial:
            d_rows = [r for r in by_receptor[key] if r.get("type") != "hydrophobic"] or by_receptor[key]
            r_ids = list(dict.fromkeys(i for r in d_rows for i in r["receptor_ids"]))
            r_kinds = [r.get("type", "") for r in d_rows]
            probe = _new_stub_node(
                key, fragments[key], (0.0, 0.0), (-82.0, -72.0, 164.0, 144.0),
                (1.0, 0.0), r_ids, r_kinds, "receptor:" + key,
                compact_stub=compact_receptors, max_scale=28.0,
                regional=regional, same_chain=same_chain,
            )
            bw, bh = probe["bounds"][2], probe["bounds"][3]
            tw = probe["title"]["bounds"][2]
            est_widths[key] = max(84.0 if compact_receptors else 108.0,
                                  min(176.0, max(bw, tw * 0.85) + 22.0))
            est_depths.append(min(bw, bh) * 0.5)
        else:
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
    all_pills = len(pill_set) == len(keys)
    base_radius = (
        (82.0 + avg_depth * 0.7) if all_pills
        else ((112.0 if editorial else 92.0) + avg_depth * 0.58)
    )
    hull_perim = _OffsetContour(hull, 1.0).hull_perimeter
    needed_perim = sum(est_widths.values()) * (1.06 if all_pills else 1.12)
    single_ring_radius = max(base_radius, (needed_perim - hull_perim) / math.tau)

    # Adaptive 2-tier radial stagger for dense L0 pill pockets (>=16 pills):
    # pills have no external outward titles so 2-tier keeps sparse sides tight!
    use_two_tier = (all_pills and len(keys) >= 16 and single_ring_radius > base_radius + 60.0)
    if use_two_tier:
        radius = min(single_ring_radius, base_radius + (single_ring_radius - base_radius) * 0.56) + extra_radius
    else:
        radius = single_ring_radius + extra_radius

    contour = _OffsetContour(hull, radius)
    projected = []
    for key in keys:
        s_val, _pt, _nrm = contour.project_anchor(anchors[key], ideal_dist=radius)
        projected.append((s_val, key))
    projected.sort(key=lambda item: (item[0], item[1]))
    ordered_keys = [key for _s, key in projected]
    target_s = [s for s, _key in projected]
    width_boost = extra_radius * 0.28 if extra_radius > 0.0 else 0.0
    slot_widths = [est_widths[k] + width_boost for k in ordered_keys]
    relaxed_s = _relax_circular_arc_positions(target_s, slot_widths, contour.perimeter)

    # Build slots with optional 2-tier radial bulge on locally crowded alternating slots.
    slots = []
    n_slots = len(relaxed_s)
    tier_boost = 44.0 if all_pills else 84.0
    for idx_s, s in enumerate(relaxed_s):
        pt, nrm = contour.point_and_normal(s)
        if use_two_tier and n_slots >= 4:
            prev_s = relaxed_s[(idx_s - 1) % n_slots]
            next_s = relaxed_s[(idx_s + 1) % n_slots]
            d_prev = (s - prev_s) % contour.perimeter
            d_next = (next_s - s) % contour.perimeter
            req_gap = slot_widths[idx_s] * 0.95
            if (d_prev < req_gap or d_next < req_gap) and (idx_s % 2 == 1):
                pt = (pt[0] + nrm[0] * tier_boost, pt[1] + nrm[1] * tier_boost)
        slots.append((pt, nrm))
    return ordered_keys, slots, anchors, est_widths


class _LazySlotCache:
    """Shared per-attempt cache computing each (receptor, slot) fragment at most once."""

    def __init__(self, keys, slots, grouped, ligand, fragments, anchors, *,
                 compact_receptors=False, pill_keys=(), editorial=False,
                 regional=False, same_chain=False):
        self._slots = slots
        self._grouped = grouped
        self._ligand = ligand
        self._fragments = fragments
        self._anchors = anchors
        self._compact = compact_receptors
        self._pill_set = set(pill_keys)
        self._editorial = editorial
        self._regional = regional
        self._same_chain = same_chain
        self._box_w = 162.0 if (editorial and compact_receptors) else (152.0 if compact_receptors else 174.0)
        self._box_h = 144.0 if (editorial and compact_receptors) else (128.0 if compact_receptors else 142.0)
        self._nodes = {}
        self._key_meta = {}
        for key in keys:
            r_list = grouped[key]
            d_rows = ([r for r in r_list if r.get("type") != "hydrophobic"] or r_list) if editorial else r_list
            ids = list(dict.fromkeys(i for row in d_rows for i in row["receptor_ids"]))
            kinds = [r.get("type", "") for r in d_rows]
            c_targets = []
            for row in d_rows:
                lpt = _mean(row["ligand_ids"], ligand["positions"])
                for rid in row["receptor_ids"]:
                    c_targets.append((rid, lpt))
            self._key_meta[key] = (ids, kinds, c_targets)

    def _build(self, key, slot):
        point, normal = self._slots[slot]
        if key in self._pill_set:
            r_list = self._grouped[key]
            node = _build_pill_receptor_node(
                key, self._fragments[key], point, r_list, "receptor:" + key,
                is_hydrophobic_only=all(r.get("type") == "hydrophobic" for r in r_list),
            )
            self._nodes[key, slot] = node
            return node
        ids, kinds, c_targets = self._key_meta[key]
        anc = self._anchors[key]
        dx, dy = anc[0] - point[0], anc[1] - point[1]
        dlen = math.hypot(dx, dy)
        if dlen > 1e-6:
            direction = (dx / dlen - 0.35 * normal[0], dy / dlen - 0.35 * normal[1])
        else:
            direction = (-normal[0], -normal[1])
        rect = (point[0] - self._box_w * 0.5, point[1] - self._box_h * 0.5,
                self._box_w, self._box_h)
        if self._editorial:
            from .diagram_editorial import _new_stub_node
            node = _new_stub_node(
                key, self._fragments[key], point, rect, direction, ids, kinds,
                "receptor:" + key, compact_stub=self._compact, max_scale=28.0,
                contact_targets=c_targets, regional=self._regional, same_chain=self._same_chain,
            )
            node["display_mode"] = "chemical"
        else:
            node = _new_fragment(
                key, self._fragments[key], point, rect, direction, ids,
                "receptor:" + key, "receptor", max_scale=23.0,
                compact_backbone=self._compact, contact_targets=c_targets,
            )
            node["display_mode"] = "chemical"
        self._nodes[key, slot] = node
        return node

    def __getitem__(self, item):
        node = self._nodes.get(item)
        if node is None:
            node = self._build(*item)
        return node

    def get_copy(self, key, slot):
        return _copy_node(self[key, slot])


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
    base_w = max(width + 360.0, 1480.0)
    base_h = max(height + 360.0, 1480.0)
    if receptor_count >= 24 or extra_radius > 0.0:
        span = max(base_w, base_h) + extra_radius * 2.5
        return span, max(base_h + extra_radius * 2.5, span)
    return base_w, base_h


def _resolve_sm_detail(detail_level, receptor_count, row_count, *, editorial, compact_receptors):
    if not editorial:
        return "chemical"
    if detail_level in ("overview", "functional", "chemical"):
        return detail_level
    if not compact_receptors:
        return "chemical"
    if receptor_count > 14 or row_count > 18:
        return "overview"
    return "functional"


def _build_slot_context(model, width, height, *, compact_receptors=False, extra_radius=0.0,
                        receptor_count=0, editorial=False, detail_level="auto"):
    """Compute central fragment, adaptive contour slots, and lazy receptor cache once."""
    regional = bool(model.get("diagram_regions"))
    same_chain = bool(model.get("same_chain_regions"))
    rows = model.get("rows", [])
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["receptorFragment"]].append(row)
    n_rec = receptor_count or len(grouped)
    resolved_detail = _resolve_sm_detail(
        detail_level, n_rec, len(rows), editorial=editorial, compact_receptors=compact_receptors,
    )
    pill_keys = set()
    if editorial:
        if resolved_detail == "overview":
            pill_keys = set(grouped)
        elif resolved_detail == "functional" and compact_receptors:
            pill_keys = {k for k, r_list in grouped.items()
                         if all(r.get("type") == "hydrophobic" for r in r_list)}

    work_w, work_h = _work_canvas(width, height, receptor_count=n_rec, extra_radius=extra_radius)
    ligand = _central_fragment(model, work_w, work_h)
    if editorial and not (regional and same_chain):
        from .diagram_editorial import _editorial_title_width
        tw = _editorial_title_width(ligand["fragment"], is_regional=regional,
                                    same_chain=same_chain, role="ligand")
        pt = ligand["title"]["point"]
        ligand["title"].update(
            bounds=(pt[0] - tw * 0.5, pt[1] - 15.0, tw, 19.0),
            editorial_style="ligand",
        )
    keys, slots, anchors, est_widths = _contour_slots_and_order(
        ligand, grouped, model["fragments"],
        compact_receptors=compact_receptors, extra_radius=extra_radius,
        pill_keys=pill_keys, editorial=editorial, regional=regional, same_chain=same_chain,
    )
    cache = _LazySlotCache(
        keys, slots, grouped, ligand, model["fragments"], anchors,
        compact_receptors=compact_receptors, pill_keys=pill_keys,
        editorial=editorial, regional=regional, same_chain=same_chain,
    )
    return dict(work_w=work_w, work_h=work_h, ligand=ligand, grouped=grouped,
                keys=keys, slots=slots, anchors=anchors, cache=cache,
                pill_keys=pill_keys, editorial=editorial, detail_level=detail_level,
                resolved_detail=resolved_detail, est_widths=est_widths)


def _small_assignments(model, width, height, *, compact_receptors=False, extra_radius=0.0, _ctx=None):
    """Fast decoupled O(N) incremental cyclic 2-opt ordering on anchor->slot rays."""
    ctx = _ctx or _build_slot_context(
        model, width, height, compact_receptors=compact_receptors, extra_radius=extra_radius,
    )
    keys = ctx["keys"]
    if len(keys) <= 1:
        return [tuple(keys)]
    ligand, grouped, slots = ctx["ligand"], ctx["grouped"], ctx["slots"]
    anchors_by_key = {
        k: [_mean(r["ligand_ids"], ligand["positions"]) for r in grouped[k]]
        for k in keys
    }
    slot_pts = [pt for pt, _nrm in slots]
    best = optimize_cyclic_order_2opt(keys, anchors_by_key, slot_pts)
    initial = tuple(keys)
    return [best] if best == initial else [best, initial]


def _place_fallback_titles(chem_nodes, lig_center, all_boxes, width, height, soft_paths):
    """Guaranteed non-overlapping outward title fallback for dense chemical stubs."""
    occupied = list(all_boxes)
    for node in chem_nodes:
        body = node["bounds"]
        tw, th = node["title"]["bounds"][2], node["title"]["bounds"][3]
        bx, by, bw, bh = body
        bcx, bcy = bx + bw * 0.5, by + bh * 0.5
        dx, dy = bcx - lig_center[0], bcy - lig_center[1]
        dl = math.hypot(dx, dy) or 1.0
        nx, ny = dx / dl, dy / dl
        others = [b for b in occupied if b != body]
        best = None
        sides = (("top", "bottom") if ny < 0 else ("bottom", "top")) + (
            ("left", "right") if nx < 0 else ("right", "left")
        )
        for s_rank, side in enumerate(sides):
            for gap in (4.0, 8.0, 14.0, 20.0):
                for off in (0.0, -14.0, 14.0, -28.0, 28.0):
                    if side == "top":
                        box = (bcx + off - tw * 0.5, by - gap - th, tw, th)
                    elif side == "bottom":
                        box = (bcx + off - tw * 0.5, by + bh + gap, tw, th)
                    elif side == "left":
                        box = (bx - gap - tw, bcy + off - th * 0.5, tw, th)
                    else:
                        box = (bx + bw + gap, bcy + off - th * 0.5, tw, th)
                    if not _inside(box, width, height, 4.0):
                        continue
                    if any(_overlap(box, ob, 3.0) for ob in others):
                        continue
                    hits = sum(1 for a, b in soft_paths if _segment_box(a, b, box))
                    sc = (hits, s_rank, gap, abs(off))
                    if best is None or sc < best[0]:
                        best = (sc, box)
        if best is None:
            # Push slightly outward into guaranteed open margin.
            for mult in (1.0, 1.8, 2.8, 4.0):
                px = bcx + nx * (max(bw, bh) * 0.5 + 14.0 * mult)
                py = bcy + ny * (max(bw, bh) * 0.5 + 14.0 * mult)
                box = (px - tw * 0.5, py - th * 0.5, tw, th)
                if _inside(box, width, height, 4.0) and not any(_overlap(box, ob, 2.0) for ob in others):
                    best = ((99, 0, 0, 0), box)
                    break
        box = best[1] if best is not None else (bcx - tw * 0.5, by - 6.0 - th if ny < 0 else by + bh + 6.0, tw, th)
        node["title"].update(
            point=(box[0] + tw * 0.5, box[1] + 14.0),
            bounds=box,
            placement="outward",
            layout_center=lig_center,
        )
        occupied.append(box)


def _overview(model, width, height, placement=None, *,
              compact_receptors=False, show_index=True, extra_radius=0.0,
              _ctx=None, editorial=False, detail_level="auto", allow_soft_obstacles=False):
    rows = model["rows"]
    ctx = _ctx or _build_slot_context(
        model, width, height, compact_receptors=compact_receptors,
        extra_radius=extra_radius, editorial=editorial, detail_level=detail_level,
    )
    is_editorial = ctx["editorial"]
    resolved_detail = ctx["resolved_detail"]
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
        th = ligand["title"]["bounds"][3]
        raw_rays = [_endpoints_for_nodes(*pair) for pair in pairs]
        outer_boxes = [n["bounds"] for n in outer]
        cand_titles = [
            (0, (lb[0] + lb[2] * 0.5, lb[1] - 11.0)),
            (1, (lb[0] + lb[2] * 0.5, lb[1] + lb[3] + 22.0)),
            (2, (lb[0] - tw * 0.5 - 10.0, lb[1] + lb[3] * 0.5 + 5.0)),
            (3, (lb[0] + lb[2] + tw * 0.5 + 10.0, lb[1] + lb[3] * 0.5 + 5.0)),
        ]
        best_t = None
        for rank, pt in cand_titles:
            tbox = (pt[0] - tw * 0.5, pt[1] - 15.0, tw, th)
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
    # keeping >=42 px clear corridor on editorial stubs/pills so 34x14 halo pills sit inline!
    all_pills = bool(outer) and all(n.get("display_mode") == "pill" for n in outer)
    if is_editorial:
        # Ensure initial slots also clear ligand["bounds"] enough for inline 34x14 halo pills.
        lbx, lby, lbw, lbh = ligand["bounds"]
        for node in outer:
            nb = node["bounds"]
            gap_x = max(0.0, lbx - (nb[0] + nb[2]), nb[0] - (lbx + lbw))
            gap_y = max(0.0, lby - (nb[1] + nb[3]), nb[1] - (lby + lbh))
            is_h = gap_x >= gap_y
            need = 42.0 if is_h else 26.0
            cur_g = gap_x if is_h else gap_y
            if cur_g < need:
                dx_n = node["center"][0] - lig_center[0]
                dy_n = node["center"][1] - lig_center[1]
                dl = math.hypot(dx_n, dy_n) or 1.0
                push = need - cur_g + 2.0
                _move(node, dx_n / dl * push, dy_n / dl * push)
        _resolve_nodes(outer, core, work_w, work_h)
    min_d_pre = 64.0 if all_pills else (92.0 if is_editorial else 72.0)
    c_pad_pre = 32.0 if all_pills else (42.0 if is_editorial else 30.0)
    # Only compact inward before title placement on initial tight attempt;
    # expanded retry attempts (extra_radius > 0) must keep their open title room!
    if extra_radius <= 1e-6 or all_pills:
        _radial_compact_nodes(
            outer, lambda n: anchors[n["key"]], [ligand] + outer, core, work_w, work_h, pairs,
            with_titles=False, pad=10.0 if all_pills else 14.0,
            core_pad=c_pad_pre, min_contact_dist=min_d_pre,
        )

    # Place outward titles ONLY for chemical receptor nodes (pills render text inside bounds!).
    chem_outer = [n for n in outer if n.get("display_mode") != "pill"]
    pill_outer = [n for n in outer if n.get("display_mode") == "pill"]
    if chem_outer:
        soft_rays = [_endpoints_for_nodes(*pair) for pair in pairs]
        try:
            _place_titles(chem_outer, core, work_w, work_h, center=lig_center, soft_paths=soft_rays)
            # Ensure no newly placed chemical title overlaps a pill receptor; if so, nudge the pill cleanly.
            for pn in pill_outer:
                p_obs = [core] + [b for cn in chem_outer for b in (cn["bounds"], cn["title"]["bounds"])] + [
                    op["bounds"] for op in pill_outer if op is not pn
                ]
                if any(_overlap(pn["bounds"], ob, 5.0) for ob in p_obs):
                    pcx, pcy = pn["center"]
                    dx, dy = pcx - lig_center[0], pcy - lig_center[1]
                    dl = math.hypot(dx, dy) or 1.0
                    ux, uy = dx / dl, dy / dl
                    for step in (14.0, 28.0, 44.0, 64.0, 88.0, 120.0):
                        pb = pn["bounds"]
                        cand = (pb[0] + ux * step, pb[1] + uy * step, pb[2], pb[3])
                        if _inside(cand, work_w, work_h, 6.0) and not any(_overlap(cand, ob, 5.0) for ob in p_obs):
                            _move(pn, ux * step, uy * step)
                            pn["pill_rect"] = pn["bounds"]
                            break
        except _NoSpace:
            if not allow_soft_obstacles:
                raise
            all_boxes = [core] + [n["bounds"] for n in outer]
            _place_fallback_titles(chem_outer, lig_center, all_boxes, work_w, work_h, soft_rays)

        _radial_compact_nodes(
            chem_outer, lambda n: anchors[n["key"]], [ligand] + outer, core, work_w, work_h, pairs,
            with_titles=True, pad=12.0,
            core_pad=40.0 if is_editorial else 28.0,
            min_contact_dist=82.0 if is_editorial else 70.0,
        )

    for pn in pill_outer:
        pn["pill_rect"] = pn["bounds"]

    nodes = [ligand] + outer
    contacts, routing = _route_and_label_contacts(
        rows, lambda row: (ligand, receptors[row["receptorFragment"]]),
        nodes, work_w, work_h, core=None,
        halo_pill=is_editorial, allow_soft_obstacles=allow_soft_obstacles,
    )
    if is_editorial:
        for c in contacts:
            c["halo_pill"] = True
            if c["row"].get("type") == "hydrophobic":
                c["hydrophobic_connected"] = True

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
    for pn in pill_outer:
        pn["pill_rect"] = pn["bounds"]
    for c in contacts:
        row = c["row"]
        start, end = _endpoints_for_nodes(row, ligand, receptors[row["receptorFragment"]])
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
    final_metrics = route_metrics(contacts)
    obs = obstacle_counts(nodes, placed)
    plan = dict(
        width=final_width,
        height=final_height,
        view="overview",
        detail_index=None,
        detail_level=detail_level,
        resolved_detail_level=resolved_detail,
        fragments=nodes,
        trace=[],
        trace_labels=[],
        trace_gaps=[],
        contacts=sorted(contacts, key=lambda c: int(c["number"])),
        index_entries=entries,
        notes=notes,
        diagnostics=dict(
            contact_count=len(contacts),
            structure_count=len(nodes),
            node_overlaps=obs["node_overlaps"],
            label_overlaps=obs["label_overlaps"],
            route_obstacles=routing["route_obstacles"],
            route_obstacles_before=routing["route_obstacles_before"],
            route_obstacles_after=routing["route_obstacles_after"],
            protected_bounds=[],
            label_bounds=placed,
            crossings_before=max(routing["crossings_before"], final_metrics["crossings"]),
            shared_segments_before=max(routing["shared_segments_before"], final_metrics["shared_segments"]),
            shared_length_before=max(routing["shared_length_before"], final_metrics["shared_length"]),
            crossings_after=final_metrics["crossings"],
            shared_segments_after=final_metrics["shared_segments"],
            shared_length_after=final_metrics["shared_length"],
            routes_improved=routing["routes_improved"],
            number_anchors_improved=routing["number_anchors_improved"],
            straight_number_anchors=sum(1 for c in contacts if path_bends(c["points"]) == 0),
            routes_simplified=routing["routes_simplified"],
            final_routes_repaired=routing["final_routes_repaired"],
        ),
    )
    if is_editorial:
        plan["diagram_style"] = "editorial"
    return plan


def layout_small_molecule_editorial(model, width=1000, *,
                                    compact_receptors=True, show_index=False,
                                    detail_level="auto"):
    """Self-contained editorial small-molecule PoseView / adaptive L0-L1-L2 layout."""
    return layout_small_molecule(
        model, width=width, compact_receptors=compact_receptors,
        show_index=show_index, editorial=True, detail_level=detail_level,
    )


def layout_small_molecule(model, width=1000, detail_index=None, *,
                          compact_receptors=False, show_index=True,
                          style="classic", editorial=None, detail_level="auto"):
    """Lay out every visible contact, or exactly one source-indexed detail.

    Unified entry point for both classic and editorial (PoseView / adaptive
    L0-L1-L2) small-molecule diagrams. Never drops contacts or mutates inputs.
    """
    width = float(width)
    if not math.isfinite(width) or width > 16000:
        raise ValueError("二维图宽度无效。")
    width = max(740.0, width)
    rows = model.get("rows", [])
    if detail_index is not None:
        row = next((r for r in rows if r["index"] == detail_index), None)
        if row is None:
            raise ValueError("所选接触不在当前小分子结果中。")
        return _detail(model, width, row)

    is_editorial = bool(editorial) if editorial is not None else str(style).startswith("editorial")
    count = len({r["receptorFragment"] for r in rows})
    height = max(620.0, 400.0 + count * 28.0, 420.0 + len(rows) * 10.0)
    if count >= 28:
        height = max(height, 400.0 + count * 42.0)
    if not rows:
        height = 420.0

    # Adaptive contour + 2-opt usually succeeds on attempt 0; bounded retries
    # handle extreme 30-50+ receptor pockets cleanly without crashing.
    radius_steps = (0.0, 56.0, 128.0, 220.0) if is_editorial else (0.0, 34.0, 74.0, 124.0, 184.0, 260.0)
    with _fragment_memo_scope():
        for attempt, base_extra in enumerate(radius_steps):
            _layout_checkpoint()
            actual_height = height + attempt * 180.0
            if actual_height > 24000:
                raise ValueError("完整接触图超过画布上限；请缩小目标范围，未省略任何接触。")
            extra_r = (max(0, count - 26) * 12.0 + base_extra) if count >= 28 else base_extra
            is_last = (attempt == len(radius_steps) - 1)
            try:
                ctx = _build_slot_context(
                    model, width, actual_height,
                    compact_receptors=compact_receptors, extra_radius=extra_r,
                    receptor_count=count, editorial=is_editorial, detail_level=detail_level,
                )
                assignments = _small_assignments(
                    model, width, actual_height,
                    compact_receptors=compact_receptors, extra_radius=extra_r, _ctx=ctx,
                )
                if is_editorial:
                    return _overview(
                        model, width, actual_height, assignments[0],
                        compact_receptors=compact_receptors, show_index=show_index,
                        extra_radius=extra_r, _ctx=ctx, editorial=True,
                        detail_level=detail_level, allow_soft_obstacles=is_last,
                    )
                return choose_routed_assignment(
                    assignments[0], assignments,
                    lambda state: _overview(
                        model, width, actual_height, state,
                        compact_receptors=compact_receptors, show_index=show_index,
                        extra_radius=extra_r, _ctx=ctx, editorial=False,
                        detail_level=detail_level, allow_soft_obstacles=False,
                    ),
                    max_extra=1,
                )
            except _NoSpace:
                if is_last:
                    if is_editorial:
                        return _overview(
                            model, width, actual_height, None,
                            compact_receptors=compact_receptors, show_index=show_index,
                            extra_radius=extra_r + 80.0, _ctx=ctx, editorial=True,
                            detail_level="overview", allow_soft_obstacles=True,
                        )
                    raise ValueError("无法在完整画布中清晰放置全部结构，请缩小目标范围。")
