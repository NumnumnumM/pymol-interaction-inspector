"""Interface Strip: planar sequence-spine layout for peptide / macrocycle / PPI contacts.

First-principles layout engine replacing projected-ribbon heuristics:
- Linear peptides & segmented antibodies/PPIs: monotone N->C spine with variable
  site spacing, compressed short non-contact runs, and collapsed gap pills.
- Head-to-tail cyclic peptides / macrocycles: closed stadium (racetrack) spine
  with exterior unique receptors ordered by circular barycentre + sifting.
- Unique receptor nodes only (zero receptor cloning), crossing-minimised across
  primary contact track + optional solvent track for long-span hubs.
- Intra-peptide disulfides & cyclic closures drawn cleanly on the solvent side
  (or interior of a closed stadium) — zero crossings with contacts.
- Every hydrophobic source row is a real connected edge (zero floating arcs).
- Honest undistorted raw 3D Cα PCA fold inset linked by fragment occurrence ID.
- Coordinated symmetric quadratic Bézier bundles + O(K) analytical 1D interval-
  clipping halo distance labels.

Pure Python standard library, deterministic, zero mutation of input models.
"""

from collections import defaultdict
import math

from .diagram_editorial import _editorial_title_width, _new_stub_node
from .diagram_routes import _layout_checkpoint, obstacle_counts, pair_metrics, path_bends, route_metrics
from .ligand_layout import residue_key
from .peptide_layout import (
    _box,
    _caption,
    _fragment_memo_scope,
    _geometry,
    _hidden_backbone_ids,
    _number,
    _overlap,
    _route,
    _segment_box,
    _sort_fragment,
)

# Named spacing tokens (pixels)
SITE_GAP = 12.0          # horizontal gap between adjacent peptide sites
RESIDUE_STEP = 14.0      # inline pitch per non-contact residue (runs <= 3 aa)
COLLAPSE_RUN = 4         # non-contact runs >= this collapse to a gap pill
SEGMENT_RUN = 10         # runs >= this open a labelled segment
GAP_W = 74.0             # minimum interior gap pill width
TERMINAL_W = 54.0        # minimum N/C tail token width
PILL_GAP = 10.0          # horizontal gap between neighbouring receptors
CHIP_H = 24.0            # L0 peptide spine-chip height
PILL_H = 24.0            # L0 receptor pill height
TIER_DROP = 124.0        # L0 spine -> receptor row centre distance
L1_EDGE_GAP = 92.0       # L1/L2 chemistry glyph -> receptor clearance
ARC_RISE = 28.0          # base rise for solvent-side topology arcs
LABEL_W, LABEL_H = 34.0, 14.0
INSET_W, INSET_H = 248.0, 162.0
MARGIN = 32.0

_AROMATIC = {
    "PHE": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "HIS": {"CG", "ND1", "CD2", "CE1", "NE2"},
}
_TAG_PRIORITY = ("COO⁻", "NH₃⁺", "Gdm⁺", "OH", "NH₂", "N–H", "C=O", "Im", "SH", "S", "Ar", "Aliph")
_KIND_ORDER = ("salt_bridge", "hbond", "water_bridge", "halogen_bond", "metal_coordination",
               "cation_pi", "pi_stacking", "hydrophobic")


def _core(fragment):
    return "{} {}".format(fragment.get("resn", "?"), fragment.get("resi", "?")).strip()


def _functional_tag(fragment, atom_ids):
    resn = str(fragment.get("resn", "")).upper()
    names = {str(a["id"]): (str(a.get("name", "")).upper(), str(a.get("elem", "")).upper())
             for a in fragment.get("atoms", ())}
    counts = defaultdict(int)
    for aid in atom_ids:
        name, elem = names.get(str(aid), ("", ""))
        if name in ("O", "OXT"):
            tag = "C=O"
        elif name == "N":
            tag = "N–H"
        elif resn in ("ASP", "GLU") and name in ("OD1", "OD2", "OE1", "OE2"):
            tag = "COO⁻"
        elif resn == "LYS" and name == "NZ":
            tag = "NH₃⁺"
        elif resn == "ARG" and name in ("NE", "NH1", "NH2"):
            tag = "Gdm⁺"
        elif name in ("OG", "OG1", "OH"):
            tag = "OH"
        elif resn in ("ASN", "GLN") and name in ("OD1", "OE1"):
            tag = "C=O"
        elif resn in ("ASN", "GLN") and name in ("ND2", "NE2"):
            tag = "NH₂"
        elif resn == "HIS" and name in ("ND1", "NE2"):
            tag = "Im"
        elif resn == "TRP" and name == "NE1":
            tag = "N–H"
        elif name == "SG":
            tag = "SH"
        elif elem == "S":
            tag = "S"
        elif name in _AROMATIC.get(resn, ()):
            tag = "Ar"
        elif elem == "C":
            tag = "Aliph"
        else:
            tag = elem or "?"
        counts[tag] += 1
    if not counts:
        return ""
    rank = {t: i for i, t in enumerate(_TAG_PRIORITY)}
    return min(counts, key=lambda t: (-counts[t], rank.get(t, 99), t))


def _pill_width(fragment, *, role, tag, regional, same_chain, dense=False):
    if regional and same_chain:
        return _editorial_title_width(fragment, is_regional=True, same_chain=True, role=role)
    core = _core(fragment)
    chain = str(fragment.get("chain", "")).strip() if role != "ligand" else ""
    chain_w = (max(16.0, len(chain) * 6.5 + 10.0) + 6.0) if chain else 0.0
    if dense:
        # Compact L0 pill sized for dot + bold label + chain chip (tag stays in tooltip if tight).
        base = 28.0 + len(core) * 7.2 + chain_w
        return max(60.0 if role == "ligand" else 76.0, min(88.0 if role == "ligand" else 104.0, base))
    tag_w = (len(tag) * 6.0 + 16.0) if tag else 0.0
    base = 30.0 + len(core) * 7.2 + tag_w + chain_w
    return max(64.0 if role == "ligand" else 78.0, min(126.0 if role == "ligand" else 138.0, base))


def _side_color(node, fragment):
    if fragment.get("analysis_side") is not None:
        node["analysis_side"] = fragment["analysis_side"]
        node["title"]["color"] = "side_" + str(fragment["analysis_side"]).lower()
    elif fragment.get("analysis_conflict"):
        node["analysis_side"] = None
        node["title"]["color"] = "muted"
    return node


def _shift_node(node, dx, dy):
    if abs(dx) < 1e-12 and abs(dy) < 1e-12:
        return node
    sh = lambda p: (p[0] + dx, p[1] + dy)
    node["positions"] = {k: sh(p) for k, p in node["positions"].items()}
    node["ports"] = [dict(p, end=sh(p["end"])) for p in node.get("ports", ())]
    node["center"] = sh(node["center"])
    b = node["bounds"]
    node["bounds"] = (b[0] + dx, b[1] + dy, b[2], b[3])
    title = node["title"]
    tb = title["bounds"]
    title["point"] = sh(title["point"])
    title["bounds"] = (tb[0] + dx, tb[1] + dy, tb[2], tb[3])
    if title.get("layout_center") is not None:
        title["layout_center"] = sh(title["layout_center"])
    if node.get("ribbon_anchor") is not None:
        node["ribbon_anchor"] = sh(node["ribbon_anchor"])
    if node.get("ribbon_stem"):
        node["ribbon_stem"] = tuple(sh(p) for p in node["ribbon_stem"])
    if node.get("pill_rect"):
        r = node["pill_rect"]
        node["pill_rect"] = (r[0] + dx, r[1] + dy, r[2], r[3])
    return node


def _union(a, b):
    x0, y0 = min(a[0], b[0]), min(a[1], b[1])
    return (x0, y0, max(a[0] + a[2], b[0] + b[2]) - x0, max(a[1] + a[3], b[1] + b[3]) - y0)


def _extent(node):
    return _union(node["bounds"], node["title"]["bounds"])


def _isotonic(desired, seps, weights=None):
    """Exact PAVA: minimise sum w_i(x_i - d_i)^2 subject to x_{i+1} - x_i >= seps[i]."""
    n = len(desired)
    if not n:
        return []
    weights = weights or [1.0] * n
    offs = [0.0] * n
    for i in range(1, n):
        offs[i] = offs[i - 1] + seps[i - 1]
    blocks = []
    for i in range(n):
        blocks.append([weights[i], weights[i] * (desired[i] - offs[i]), 1])
        while len(blocks) > 1 and blocks[-2][1] / blocks[-2][0] > blocks[-1][1] / blocks[-1][0]:
            w, s, c = blocks.pop()
            blocks[-1][0] += w
            blocks[-1][1] += s
            blocks[-1][2] += c
    ys = [s / w for w, s, c in blocks for _ in range(c)]
    return [ys[i] + offs[i] for i in range(n)]


# ---------------------------------------------------------------------------
# Crossing-minimised receptor ordering (matrix sifting, O(R^2) per pass)
# ---------------------------------------------------------------------------
def _crossing_matrix(recs, nbrs, rank):
    return {
        u: {v: sum(mu * mv for a, mu in nbrs[u] for b, mv in nbrs[v] if rank[a] > rank[b])
            for v in recs if v != u}
        for u in recs
    }


def _order_tier(recs, nbrs, rank):
    """Deterministic barycentre + sifting. Returns (order, crossings)."""
    if not recs:
        return [], 0
    bary = {r: sum(rank[s] * m for s, m in nbrs[r]) / sum(m for _s, m in nbrs[r]) for r in recs}
    order = sorted(recs, key=lambda r: (bary[r], r))
    cm = _crossing_matrix(recs, nbrs, rank)
    for _ in range(8):
        improved = False
        for r in sorted(recs, key=lambda r: (-len(nbrs[r]), r)):
            i = order.index(r)
            base = order[:i] + order[i + 1:]
            cost = sum(cm[r][v] for v in base)
            costs = [cost]
            for v in base:
                cost += cm[v][r] - cm[r][v]
                costs.append(cost)
            best = min(range(len(costs)), key=lambda p: (costs[p], abs(p - i)))
            if costs[best] < costs[i]:
                order = base[:best] + [r] + base[best:]
                improved = True
        if not improved:
            break
    total = sum(cm[order[i]][order[j]] for i in range(len(order)) for j in range(i + 1, len(order)))
    return order, total


# ---------------------------------------------------------------------------
# Sequence & topology preparation
# ---------------------------------------------------------------------------
def _prepare(model):
    rows = list(model.get("rows", []))
    fragments = model["fragments"]
    outline = [e for e in model.get("outline", ()) if e.get("coord") is not None]
    index = {e["key"]: i for i, e in enumerate(outline)}
    site_keys = sorted({r["ligandFragment"] for r in rows},
                       key=lambda k: (index.get(k, 10 ** 9), _sort_fragment(fragments[k])))
    entries = [dict(key=e["key"], resn=e.get("resn", ""), resi=e.get("resi", ""),
                    chain=e.get("chain", ""), segment=e.get("segment", 0),
                    break_before=bool(e.get("break_before")), point=e.get("point"))
               for e in outline]
    for key in site_keys:
        if key not in index:
            frag = fragments[key]
            entries.append(dict(key=key, resn=frag.get("resn", ""), resi=frag.get("resi", ""),
                                chain=frag.get("chain", ""),
                                segment=(entries[-1]["segment"] + 1) if entries else 0,
                                break_before=True, point=None, synthetic=True))
            index[key] = len(entries) - 1
    return rows, entries, index, site_keys


def _topology_bonds(model, entries, index):
    """Detect intra-peptide disulfides and head-to-tail / macrocycle closures."""
    found = {}
    keyset = set(index)
    n = len(entries)
    for key in sorted(model["fragments"]):
        if key not in keyset:
            continue
        frag = model["fragments"][key]
        for conn in frag.get("otherExternalConnections", ()):
            outside = conn.get("outside") or {}
            try:
                other = residue_key(outside)
            except (KeyError, TypeError):
                continue
            if other not in keyset or other == key:
                continue
            inside = conn.get("insideAtom") or {}
            names = {str(inside.get("name", "")).upper(), str(outside.get("name", "")).upper()}
            a, b = sorted((index[key], index[other]))
            if conn.get("classification") == "disulfide_source_connection":
                kind, label = "disulfide", "S–S"
            elif names == {"C", "N"} and (b - a) >= 3:
                kind, label = "cyclic", "N–C"
            elif n >= 5 and a <= 1 and b >= n - 2 and (b - a) >= 4:
                kind, label = "cyclic", "Cyclic"
            else:
                continue
            found.setdefault(((a, b), kind), label)
    return [dict(a=a, b=b, kind=kind, label=label) for ((a, b), kind), label in sorted(found.items())]


def _token_w(label, minimum):
    return max(minimum, 6.2 * len(label) + 12.0)


def _gap_label(run):
    return "··· {} aa ···".format(len(run)) if run else "···"


def _spine_plan(entries, site_idx, widths, force_segments):
    collapse = 2 if force_segments else COLLAPSE_RUN
    links = []
    for a, b in zip(site_idx, site_idx[1:]):
        run = list(range(a + 1, b))
        broken = any(entries[j]["segment"] != entries[j - 1]["segment"] or entries[j].get("break_before")
                     for j in range(a + 1, b + 1))
        if broken or len(run) >= collapse:
            kind = "gap"
            inner = _token_w(_gap_label(run), GAP_W) + 2 * SITE_GAP
        elif run:
            kind = "inline"
            inner = (len(run) + 1) * RESIDUE_STEP
        else:
            kind = "adjacent"
            inner = SITE_GAP
        segment_break = broken or len(run) >= SEGMENT_RUN or (force_segments and kind == "gap")
        links.append(dict(kind=kind, run=run, broken=broken, segment_break=segment_break,
                          sep=widths[a] / 2 + widths[b] / 2 + inner))
    return links


def _realize_spine(entries, site_idx, site_x, widths, links, y):
    xs = {i: site_x[k] for k, i in enumerate(site_idx)}
    gaps, segments, seg_id = [], [], 0
    seg_of = {site_idx[0]: 0}
    for k, link in enumerate(links):
        a, b = site_idx[k], site_idx[k + 1]
        ra, lb = site_x[k] + widths[a] / 2, site_x[k + 1] - widths[b] / 2
        if link["kind"] == "inline":
            for n, j in enumerate(link["run"], 1):
                xs[j] = ra + (lb - ra) * n / (len(link["run"]) + 1)
                seg_of[j] = seg_id
        elif link["kind"] == "gap":
            mid = (ra + lb) / 2
            label = _gap_label(link["run"])
            gw = _token_w(label, GAP_W)
            start, end = mid - gw / 2, mid + gw / 2
            for n, j in enumerate(link["run"], 1):
                xs[j] = start + (end - start) * n / (len(link["run"]) + 1)
            gaps.append(dict(start=(start, y), end=(end, y), label=label, terminal=None,
                             broken=link["broken"], bounds=(start, y - 9, end - start, 18)))
            seg_id += 1
        seg_of[b] = seg_id
    n_tail, c_tail = site_idx[0], len(entries) - 1 - site_idx[-1]
    left = site_x[0] - widths[site_idx[0]] / 2
    right = site_x[-1] + widths[site_idx[-1]] / 2
    if n_tail > 0:
        label = "··· +{} aa".format(n_tail)
        start, end = left - SITE_GAP - _token_w(label, TERMINAL_W), left - SITE_GAP
        for n, j in enumerate(range(0, site_idx[0]), 1):
            xs[j] = start + (end - start) * n / (n_tail + 1)
        gaps.insert(0, dict(start=(start, y), end=(left, y), label=label,
                            terminal="N", broken=False, bounds=(start, y - 9, end - start, 18)))
    if c_tail > 0:
        label = "+{} aa ···".format(c_tail)
        start, end = right + SITE_GAP, right + SITE_GAP + _token_w(label, TERMINAL_W)
        for n, j in enumerate(range(site_idx[-1] + 1, len(entries)), 1):
            xs[j] = start + (end - start) * n / (c_tail + 1)
        gaps.append(dict(start=(right, y), end=(end, y), label=label,
                         terminal="C", broken=False, bounds=(start, y - 9, end - start, 18)))
    for i in range(site_idx[0], site_idx[-1] + 1):
        if i in seg_of:
            while len(segments) <= seg_of[i]:
                segments.append([])
            segments[seg_of[i]].append(i)
    polylines = []
    for seg in segments:
        if not seg:
            continue
        first, last = seg[0], seg[-1]
        x0 = xs[first] - (widths[first] / 2 + 6 if first in widths else 6)
        x1 = xs[last] + (widths[last] / 2 + 6 if last in widths else 6)
        polylines.append([(x0, y)] + [(xs[i], y) for i in seg] + [(x1, y)])
    return xs, gaps, segments, polylines


# ---------------------------------------------------------------------------
# Node builders
# ---------------------------------------------------------------------------
def _collapsed_positions(fragment, center):
    raw = {str(k): (float(p[0]), float(p[1])) for k, p in fragment.get("positions", {}).items()}
    for atom in fragment.get("atoms", ()):
        raw.setdefault(str(atom["id"]), (0.0, 0.0))
    if not raw:
        return {}
    mx = sum(p[0] for p in raw.values()) / len(raw)
    my = sum(p[1] for p in raw.values()) / len(raw)
    return {k: (center[0] + (p[0] - mx) * 0.02, center[1] + (p[1] - my) * 0.02) for k, p in raw.items()}


def _capsule_node(key, occurrence, role, fragment, center, width, height, *, mode, tag,
                  contact_ids, regional, same_chain):
    """L0 capsule: disjoint bounds + title.bounds whose union is pill_rect."""
    x0, y0 = center[0] - width / 2, center[1] - height / 2
    cap = min(16.0, width * 0.3)
    style = "ribbon_ca" if mode == "spine_chip" else "receptor"
    # Title sits strictly right of body: layout_center right => inward, left => outward.
    layout_center = (x0 + width + 80.0, center[1]) if role == "ligand" else (x0 - 80.0, center[1])
    node = dict(
        key=key, occurrence=occurrence, role=role, fragment=fragment,
        center=tuple(center), bounds=(x0, y0, cap, height),
        positions=_collapsed_positions(fragment, center), ports=[],
        highlight_ids=[str(i) for i in contact_ids],
        hidden_atom_ids=sorted(str(a["id"]) for a in fragment.get("atoms", ())
                               if str(a.get("elem", "")).upper() not in ("H", "D", "T")),
        poseview_mode=mode, display_mode=mode, functional_tag=tag,
        pill_rect=(x0, y0, width, height),
        title=dict(text=_caption(fragment), point=(center[0], center[1] + 5.5), anchor="middle",
                   bounds=(x0 + cap, y0, width - cap, height),
                   placement="inward" if role == "ligand" else "outward",
                   layout_center=layout_center, editorial_style=style),
    )
    return _side_color(node, fragment)


def _glyph_site_node(key, fragment, ca_pt, direction, contact_ids, *, compact, regional,
                     same_chain, arc_partners=frozenset(), gap=10.0, max_scale=30.0,
                     contact_targets=None, straddle=False, up_ids=()):
    ux, uy = direction
    hidden = _hidden_backbone_ids(fragment, contact_ids) if compact else []
    all_ids = {str(k) for k in fragment.get("positions", ())}
    vis_ids = sorted(all_ids - set(hidden)) if hidden else sorted(all_ids)
    box_w, box_h = (158.0, 148.0) if (compact and hidden) else (190.0, 174.0)
    # Build inside a rect anchored near ca_pt so contact_targets (absolute coords) align accurately.
    rect_y = (ca_pt[1] - box_h / 2) if straddle else ((ca_pt[1] - 11.0 - gap - box_h) if uy < 0 else (ca_pt[1] + 11.0 + gap))
    raw_pos, raw_ports = _geometry(fragment, (ca_pt[0] - box_w / 2, rect_y, box_w, box_h),
                                   (ux, uy), contact_ids, max_scale=max_scale,
                                   visible_ids=vis_ids, contact_targets=contact_targets,
                                   optimize_orientation=True)
    ports = []
    for p in raw_ports:
        if compact and not p.get("disulfide"):
            continue
        if p.get("disulfide"):
            try:
                if residue_key(p.get("outside") or {}) in arc_partners:
                    continue
            except (KeyError, TypeError):
                pass
        ports.append(p)
    vis = set(vis_ids)
    pts = [raw_pos[k] for k in vis if k in raw_pos] + [p["end"] for p in ports]
    rb = _box(pts, pad=12.0)
    tw = _editorial_title_width(fragment, is_regional=regional, same_chain=same_chain,
                                role="ligand", poseview_mode="ribbon_ca")
    th = 22.0
    if straddle:
        # Center the two-sided glyph on the spine Y; seat the CA badge on the spine to its left.
        t_gap = 8.0
        total_w = tw + t_gap + rb[2]
        x_left = ca_pt[0] - total_w / 2
        tbox = (x_left, ca_pt[1] - th / 2, tw, th)
        dx = (x_left + tw + t_gap) - rb[0]
        dy = ca_pt[1] - (rb[1] + rb[3] / 2)
        if up_ids:
            up_ys = [raw_pos[k][1] + dy for k in up_ids if k in raw_pos]
            if up_ys and max(up_ys) > ca_pt[1] - 2.0:
                shift = max(up_ys) - (ca_pt[1] - 2.0)
                if rb[1] + rb[3] + dy - shift >= ca_pt[1] + 4.0:
                    dy -= shift
        badge_pt = (tbox[0] + tw / 2, ca_pt[1])
        layout_center = (tbox[0] - 60.0, ca_pt[1])
    else:
        tbox = (ca_pt[0] - tw / 2, ca_pt[1] - th / 2, tw, th)
        ty = (tbox[1] - gap - rb[3]) if uy < 0 else (tbox[1] + th + gap)
        dx, dy = (ca_pt[0] - rb[2] / 2) - rb[0], ty - rb[1]
        badge_pt = tuple(ca_pt)
        layout_center = (ca_pt[0], ca_pt[1] + (60.0 if uy < 0 else -60.0))
    positions = {k: (p[0] + dx, p[1] + dy) for k, p in raw_pos.items()}
    ports = [dict(p, end=(p["end"][0] + dx, p["end"][1] + dy)) for p in ports]
    bounds = (rb[0] + dx, rb[1] + dy, rb[2], rb[3])
    ca_id = next((str(a["id"]) for a in fragment.get("atoms", ())
                  if str(a.get("name", "")).upper() == "CA" and str(a.get("elem", "")).upper() == "C"
                  and str(a["id"]) in vis), None)
    stem_end = positions[ca_id] if ca_id in positions else (bounds[0] + bounds[2] / 2, bounds[1] + bounds[3] / 2)
    node = dict(
        key=key, occurrence="ligand:" + key, role="ligand", fragment=fragment,
        center=(bounds[0] + bounds[2] / 2, bounds[1] + bounds[3] / 2), bounds=bounds,
        positions=positions, ports=ports, highlight_ids=[str(i) for i in contact_ids],
        hidden_atom_ids=hidden, poseview_mode="ribbon_ca", display_mode="chemical",
        sprout_dir=(ux, uy), ribbon_anchor=badge_pt, ribbon_stem=(badge_pt, stem_end),
        ribbon_ca_atom_id=ca_id, functional_tag=_functional_tag(fragment, contact_ids),
        straddle=straddle,
        title=dict(text=_caption(fragment), point=(badge_pt[0], tbox[1] + 15.5), anchor="middle",
                   bounds=tbox, placement="inward",
                   layout_center=layout_center, editorial_style="ribbon_ca"),
    )
    return _side_color(node, fragment)


def _stub_receptor_node(key, fragment, rows, center, toward, *, compact, regional, same_chain,
                        targets=None):
    ids = list(dict.fromkeys(str(i) for r in rows for i in r["receptor_ids"]))
    kinds = [r.get("type", "") for r in rows]
    box_w, box_h = (172.0, 152.0) if compact else (208.0, 182.0)
    node = _new_stub_node(key, fragment, center,
                          (center[0] - box_w / 2, center[1] - box_h / 2, box_w, box_h),
                          toward, ids, kinds, key, compact_stub=compact, max_scale=29.5,
                          contact_targets=targets, regional=regional, same_chain=same_chain)
    node["display_mode"] = "chemical"
    node["functional_tag"] = _functional_tag(fragment, ids)
    return node


def _place_receptor_title(node, below):
    b, t = node["bounds"], node["title"]
    tw, th = t["bounds"][2], t["bounds"][3]
    cx = b[0] + b[2] / 2
    top = (b[1] + b[3] + 4.0) if below else (b[1] - 4.0 - th)
    t["bounds"] = (cx - tw / 2, top, tw, th)
    t["point"] = (cx, top + 15.0)
    t["placement"] = "outward"
    t["layout_center"] = (cx, b[1] - 60.0) if below else (cx, b[1] + b[3] + 60.0)


# ---------------------------------------------------------------------------
# Contacts: anchors, Bézier fan routing, own-bond deflection, 1D halo labels
# ---------------------------------------------------------------------------
def _atom_end(row, node, ligand):
    pos = node["positions"]
    ids = row["ligand_ids"] if ligand else row["receptor_ids"]
    pairs = row.get("ligand_atom_pairs") or []
    if row.get("type") not in {"salt_bridge", "pi_stacking", "cation_pi", "water_bridge"} and pairs:
        aid = str(pairs[0][0] if ligand else pairs[0][1])
        if aid in pos:
            return pos[aid]
    pts = [pos[str(i)] for i in ids if str(i) in pos]
    if not pts:
        raise ValueError("接触端点不在对应残基的源结构中。")
    return (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))


def _capsule_anchors(node, count, side):
    """Anchor incident edges flush on a capsule's top, bottom, left, or right border."""
    r = node["pill_rect"]
    cx, cy = r[0] + r[2] / 2, r[1] + r[3] / 2
    if side in ("left", "right"):
        x = r[0] if side == "left" else r[0] + r[2]
        step = min(6.0, (r[3] - 8.0) / max(1, count - 1)) if count > 1 else 0.0
        return [(x, cy + (k - (count - 1) / 2) * step) for k in range(count)]
    flat = max(0.0, r[2] - r[3] - 4.0)
    step = min(9.0, flat / max(1, count - 1)) if count > 1 else 0.0
    y = r[1] if side == "top" else r[1] + r[3]
    return [(cx + (k - (count - 1) / 2) * step, y) for k in range(count)]


def _visible_bonds(node):
    if node.get("display_mode") in ("pill", "spine_chip"):
        return []
    hid = {str(i) for i in node.get("hidden_atom_ids", ())}
    pos = node["positions"]
    return [(str(u), str(v), pos[str(u)], pos[str(v)])
            for u, v, _o in node["fragment"].get("bonds", ())
            if str(u) not in hid and str(v) not in hid and str(u) in pos and str(v) in pos]


def _hits_own_bonds(pts, own_bonds, ep_ids, start, end):
    for su, sv, pu, pv in own_bonds:
        if su in ep_ids or sv in ep_ids:
            continue
        if (math.dist(pu, start) < 1.5 or math.dist(pv, start) < 1.5
                or math.dist(pu, end) < 1.5 or math.dist(pv, end) < 1.5):
            continue
        if pair_metrics(pts, [pu, pv])[0]:
            return True
    return False


def _bow_path(start, end, offset):
    dx, dy = end[0] - start[0], end[1] - start[1]
    dl = math.hypot(dx, dy)
    if dl < 1e-6 or abs(offset) < 2.0:
        return [start, end]
    nx, ny = -dy / dl, dx / dl
    # Keep nx >= 0 so negative offset ALWAYS bows left and positive ALWAYS bows right,
    # matching the left-to-right border-anchor order (zero self-crossings in fans).
    if nx < 0 or (abs(nx) < 1e-6 and ny < 0):
        nx, ny = -nx, -ny
    return [start, ((start[0] + end[0]) / 2 + nx * offset, (start[1] + end[1]) / 2 + ny * offset), end]


def _skirt_own_bonds(start, end, sn, rn, own_bonds, ep_ids, avoid, polylines):
    """Find a clean 1- or 2-bend detour around own non-incident chemical bonds."""
    for off in (22.0, -22.0, 36.0, -36.0, 52.0, -52.0, 72.0, -72.0, 96.0, -96.0):
        cand = _bow_path(start, end, off)
        if not _hits_own_bonds(cand, own_bonds, ep_ids, start, end) and not _hits_any(cand, avoid, polylines):
            return cand
    # Horizontal-exit skirt past the obstructing own fragment box, then straight to end.
    for node, anchor, other in ((sn, start, end), (rn, end, start)):
        bx, by, bw, bh = node["bounds"]
        for sx in (bx - 8.0, bx + bw + 8.0):
            mid = (sx, anchor[1])
            cand = ([start, mid, end] if anchor is start else [start, mid, end])
            if not _hits_own_bonds(cand, own_bonds, ep_ids, start, end) and not _hits_any(cand, avoid, polylines):
                return cand
            ym = by + bh + 6.0 if other[1] > anchor[1] else by - 6.0
            cand2 = ([start, (sx, anchor[1]), (sx, ym), end] if anchor is start
                     else [start, (sx, ym), (sx, anchor[1]), end])
            if not _hits_own_bonds(cand2, own_bonds, ep_ids, start, end) and not _hits_any(cand2, avoid, polylines):
                return cand2
    return None


def _hits_any(pts, boxes, spine_polys):
    for a, b in zip(pts, pts[1:]):
        if any(_segment_box(a, b, box) for box in boxes):
            return True
        if any(_proper_cross(a, b, p, q) for poly in spine_polys for p, q in zip(poly, poly[1:])):
            return True
    return False


def _route_contacts(contacts, nodes, site_nodes, rec_nodes, side_of_rec, pair_rows, polylines, chem,
                    *, extra_avoid=(), site_side_map=None):
    by_occ = {n["occurrence"]: n for n in nodes}
    incident = defaultdict(list)
    for c in contacts:
        incident[c["ligand_occurrence"]].append(c)
        incident[c["receptor_occurrence"]].append(c)

    ends = {}
    for occ, cs in incident.items():
        node = by_occ[occ]
        if node.get("display_mode") not in ("pill", "spine_chip"):
            continue
        is_lig = node["role"] == "ligand"
        groups = defaultdict(list)
        for c in cs:
            rk = c["row"]["receptorFragment"]
            sk = c["row"]["ligandFragment"]
            far = rec_nodes[rk] if is_lig else site_nodes[sk]
            rside = side_of_rec[rk]
            if rside in ("left", "right"):
                if is_lig:
                    sside = (site_side_map or {}).get(sk, "up")
                    border = "top" if sside == "up" else "bottom"
                    sort_k = far["center"][0]
                else:
                    border = "right" if rside == "left" else "left"
                    sort_k = far["center"][1]
            else:
                up = rside == "up"
                border = ("top" if up else "bottom") if is_lig else ("bottom" if up else "top")
                sort_k = far["center"][0]
            groups[border].append((
                sort_k, far["key"],
                _KIND_ORDER.index(c["row"]["type"]) if c["row"].get("type") in _KIND_ORDER else 99,
                c["index"], c,
            ))
        for border, items in groups.items():
            items.sort(key=lambda t: t[:4])
            cs_sorted = [t[4] for t in items]
            for c, p in zip(cs_sorted, _capsule_anchors(node, len(cs_sorted), border)):
                ends[(id(c), is_lig)] = p

    # Resolve exact contact endpoints first so pair slots sort by actual left-to-right order!
    raw_ends = {}
    for c in contacts:
        r = c["row"]
        sn, rn = site_nodes[r["ligandFragment"]], rec_nodes[r["receptorFragment"]]
        raw_ends[c["index"]] = (
            ends.get((id(c), True)) or _atom_end(r, sn, True),
            ends.get((id(c), False)) or _atom_end(r, rn, False),
        )

    pair_slot = {}
    by_pair_cs = defaultdict(list)
    for c in contacts:
        r = c["row"]
        by_pair_cs[(r["ligandFragment"], r["receptorFragment"])].append(c)
    for (sk, rk), cs_p in by_pair_cs.items():
        cs_p.sort(key=lambda c: (
            round((raw_ends[c["index"]][0][0] + raw_ends[c["index"]][1][0]) * 0.5, 2),
            round(raw_ends[c["index"]][0][0], 2),
            round(raw_ends[c["index"]][1][0], 2),
            c["index"],
        ))
        m = len(cs_p)
        for k, c in enumerate(cs_p):
            pair_slot[c["index"]] = (k, m, cs_p)

    work_w = max(_extent(n)[0] + _extent(n)[2] for n in nodes) + 400.0
    bonds_cache = {n["occurrence"]: _visible_bonds(n) for n in nodes} if chem else {}
    spine_boxes = [(min(p[0], q[0]) - 2.0, min(p[1], q[1]) - 3.0,
                    abs(q[0] - p[0]) + 4.0, abs(q[1] - p[1]) + 6.0)
                   for poly in polylines for p, q in zip(poly, poly[1:])]
    for c in contacts:
        r = c["row"]
        sn, rn = site_nodes[r["ligandFragment"]], rec_nodes[r["receptorFragment"]]
        start, end = raw_ends[c["index"]]
        own = {c["ligand_occurrence"], c["receptor_occurrence"]}
        avoid = ([b for n in nodes if n["occurrence"] not in own for b in (n["bounds"], n["title"]["bounds"])]
                 + list(extra_avoid))
        pts = [start, end]
        k_slot, m_slot, sibs = pair_slot[r["index"]]
        c["_t0"] = 0.5 + (k_slot - (m_slot - 1) / 2) * (0.16 if m_slot <= 3 else 0.12)

        if _hits_any(pts, (), polylines) and sn.get("straddle"):
            # Exit cleanly across the spine band inside the glyph's own horizontal span.
            going_up = end[1] < start[1]
            y_sp = sn["ribbon_anchor"][1]
            y_clear = (y_sp - 8.0) if going_up else (y_sp + 8.0)
            cand_exit = [start, (start[0], y_clear), end]
            if not _hits_any(cand_exit, avoid, polylines):
                pts = cand_exit
        if any(_segment_box(a, b, box) for a, b in zip(pts, pts[1:]) for box in avoid) or _hits_any(pts, (), polylines):
            pts = _route(start, end, avoid + spine_boxes, work_w, 6000.0)
            if _hits_any(pts, (), polylines):
                pts = _route(start, end, avoid, work_w, 6000.0)
        if chem:
            ep_ids = {str(i) for i in r["ligand_ids"]} | {str(i) for i in r["receptor_ids"]}
            own_bonds = bonds_cache[c["ligand_occurrence"]] + bonds_cache[c["receptor_occurrence"]]
            if _hits_own_bonds(pts, own_bonds, ep_ids, start, end):
                detour = _skirt_own_bonds(start, end, sn, rn, own_bonds, ep_ids, avoid, polylines)
                if detour is not None:
                    pts = detour
        if len(pts) == 2 and m_slot >= 2:
            # In chem mode, only bow edges that share or crowd the same atom endpoint (avoid crossing distinct atoms).
            need_bow = (not chem) or any(
                o is not c and (math.dist(start, raw_ends[o["index"]][0]) < 8.0
                                or math.dist(end, raw_ends[o["index"]][1]) < 8.0)
                for o in sibs
            )
            chord = math.hypot(end[0] - start[0], end[1] - start[1])
            want = (k_slot - (m_slot - 1) / 2) * min(11.0, chord * 0.10)
            if need_bow and abs(want) >= 2.2:
                cand = _bow_path(start, end, want)
                if not _hits_any(cand, avoid, polylines):
                    if not chem:
                        pts = cand
                    else:
                        ep_ids = {str(i) for i in r["ligand_ids"]} | {str(i) for i in r["receptor_ids"]}
                        own_bonds = bonds_cache[c["ligand_occurrence"]] + bonds_cache[c["receptor_occurrence"]]
                        if not _hits_own_bonds(cand, own_bonds, ep_ids, start, end):
                            pts = cand
        c["points"] = pts


def _seg_box_t_interval(a, b, box, hw, hh):
    """Exact Liang-Barsky [t0, t1] subset of [0, 1] where segment ab enters expanded box."""
    x0, y0, x1, y1 = box[0] - hw, box[1] - hh, box[0] + box[2] + hw, box[1] + box[3] + hh
    dx, dy = b[0] - a[0], b[1] - a[1]
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, a[0] - x0), (dx, x1 - a[0]), (-dy, a[1] - y0), (dy, y1 - a[1])):
        if abs(p) < 1e-12:
            if q < 0.0:
                return None
        else:
            t = q / p
            if p < 0.0:
                if t > t0:
                    t0 = t
            elif t < t1:
                t1 = t
            if t0 > t1:
                return None
    return (t0, t1)


def _subtract_intervals(base, forbidden):
    cur = list(base)
    for flo, fhi in forbidden:
        nxt = []
        for alo, ahi in cur:
            if fhi <= alo or flo >= ahi:
                nxt.append((alo, ahi))
            else:
                if alo < flo:
                    nxt.append((alo, flo))
                if fhi < ahi:
                    nxt.append((fhi, ahi))
        cur = nxt
        if not cur:
            break
    return cur


def _point_along(points, u):
    lengths = [math.dist(a, b) for a, b in zip(points, points[1:])]
    total = sum(lengths)
    if total < 1e-9:
        return points[0]
    target, acc = u * total, 0.0
    for (a, b), seg in zip(zip(points, points[1:]), lengths):
        if acc + seg >= target:
            t = (target - acc) / seg if seg > 1e-9 else 0.0
            return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
        acc += seg
    return points[-1]


def _seg_cross_point(a, b, p, q):
    """Return proper intersection point (x, y) of segments ab and pq, or None."""
    r0, r1 = b[0] - a[0], b[1] - a[1]
    s0, s1 = q[0] - p[0], q[1] - p[1]
    denom = r0 * s1 - r1 * s0
    if abs(denom) < 1e-9:
        return None
    qp0, qp1 = p[0] - a[0], p[1] - a[1]
    t = (qp0 * s1 - qp1 * s0) / denom
    u = (qp0 * r1 - qp1 * r0) / denom
    if 1e-4 < t < 1.0 - 1e-4 and 1e-4 < u < 1.0 - 1e-4:
        return (a[0] + t * r0, a[1] + t * r1)
    return None


def _place_labels_1d(contacts, blockers):
    """O(K) analytical 1D interval-clipping halo label placement along each contact."""
    placed = []
    segs_of = {id(c): list(zip(c["points"], c["points"][1:])) for c in contacts}
    # Precompute segment-crossing exclusion boxes so labels sit cleanly away from X-crossings.
    cross_boxes = defaultdict(list)
    for i, ci in enumerate(contacts):
        for cj in contacts[i + 1:]:
            for a, b in segs_of[id(ci)]:
                for p, q in segs_of[id(cj)]:
                    hit = _seg_cross_point(a, b, p, q)
                    if hit is not None:
                        cbox = (hit[0] - 10.0, hit[1] - 8.0, 20.0, 16.0)
                        cross_boxes[id(ci)].append(cbox)
                        cross_boxes[id(cj)].append(cbox)

    hw_b, hh_b = LABEL_W / 2.0 + 1.5, LABEL_H / 2.0 + 1.5
    for c in contacts:
        _layout_checkpoint()
        pts = c["points"]
        t0 = max(0.14, min(0.86, c.pop("_t0", 0.5)))
        lens = [math.dist(a, b) for a, b in zip(pts, pts[1:])]
        total = sum(lens)
        chosen = None
        # Pass 1: generous sibling-label breathing room (+6/+4 px) + crossing-point exclusion.
        # Pass 2: relaxed tight clearance (+1.5 px) so inline rate stays 100% without leaders.
        for pad_l_x, pad_l_y, use_cross in ((5.5, 3.5, True), (1.5, 1.5, False)):
            hw_l, hh_l = LABEL_W / 2.0 + pad_l_x, LABEL_H / 2.0 + pad_l_y
            forb = []
            if total > 1e-6:
                acc = 0.0
                for (a, b), seg_l in zip(zip(pts, pts[1:]), lens):
                    for box in blockers:
                        iv = _seg_box_t_interval(a, b, box, hw_b, hh_b)
                        if iv is not None:
                            forb.append(((acc + iv[0] * seg_l) / total, (acc + iv[1] * seg_l) / total))
                    for box in placed:
                        iv = _seg_box_t_interval(a, b, box, hw_l, hh_l)
                        if iv is not None:
                            forb.append(((acc + iv[0] * seg_l) / total, (acc + iv[1] * seg_l) / total))
                    if use_cross:
                        for box in cross_boxes[id(c)]:
                            iv = _seg_box_t_interval(a, b, box, hw_b, hh_b)
                            if iv is not None:
                                forb.append(((acc + iv[0] * seg_l) / total, (acc + iv[1] * seg_l) / total))
                    acc += seg_l
            free = _subtract_intervals([(0.14, 0.86)], forb)
            if not free:
                continue
            cands = []
            for lo, hi in free:
                if hi - lo < 1e-4:
                    continue
                u_near = max(lo, min(hi, t0))
                for u in {u_near, (lo + hi) / 2.0, lo + (hi - lo) * 0.25, lo + (hi - lo) * 0.75}:
                    p = _point_along(pts, u)
                    box = (p[0] - LABEL_W / 2, p[1] - LABEL_H / 2, LABEL_W, LABEL_H)
                    if any(_overlap(box, b, 1.5) for b in blockers) or any(_overlap(box, b, 1.5) for b in placed):
                        continue
                    sib_box = (box[0] - 4.0, box[1] - 3.0, box[2] + 8.0, box[3] + 6.0)
                    sib = sum(1 for o in contacts if o is not c for a, b in segs_of[id(o)] if _segment_box(a, b, sib_box))
                    cands.append((sib, round(abs(u - t0), 4), -(hi - lo), p, box))
            if cands:
                cands.sort(key=lambda item: item[:3])
                chosen = (cands[0][3], cands[0][4], None)
                break
        if chosen is None:
            for off in (16.0, -16.0, 26.0, -26.0, 38.0, -38.0, 52.0, -52.0):
                for u in (t0, 0.5, 0.35, 0.65, 0.22, 0.78):
                    p = _point_along(pts, u)
                    q = _point_along(pts, min(1.0, u + 0.02))
                    dx, dy = q[0] - p[0], q[1] - p[1]
                    dl = math.hypot(dx, dy) or 1.0
                    lp = (p[0] - dy / dl * off, p[1] + dx / dl * off)
                    box = (lp[0] - LABEL_W / 2, lp[1] - LABEL_H / 2, LABEL_W, LABEL_H)
                    if not any(_overlap(box, b, 1.5) for b in blockers) and not any(_overlap(box, b, 1.5) for b in placed):
                        chosen = (lp, box, [lp, p])
                        break
                if chosen:
                    break
        if chosen is None:
            p = _point_along(pts, 0.5)
            chosen = (p, (p[0] - LABEL_W / 2, p[1] - LABEL_H / 2, LABEL_W, LABEL_H), None)
        c["label"], c["label_bounds"] = chosen[0], chosen[1]
        if chosen[2]:
            c["number_offset"] = True
            c["number_leader"] = chosen[2]
        placed.append(chosen[1])


# ---------------------------------------------------------------------------
# Honest raw 3D fold inset & finalization
# ---------------------------------------------------------------------------
def _inset_origin(content, contacts, cx0, cy0, cx1, band_bottom):
    segs = [(a, b) for c in contacts for a, b in zip(c["points"], c["points"][1:])]
    y = band_bottom - 18.0 - INSET_H
    if y >= cy0 - INSET_H * 0.5 and cx1 - cx0 >= INSET_W:
        steps = int((cx1 - cx0 - INSET_W) // 24.0) + 1
        for k in sorted(range(steps), key=lambda k: (-k, k)):
            x = cx0 + k * 24.0
            box = (x - 8.0, y - 8.0, INSET_W + 16.0, INSET_H + 16.0)
            if not any(_overlap(box, b) for b in content) and not any(_segment_box(a, b, box) for a, b in segs):
                return x, y
    return cx1 - INSET_W, cy0 - INSET_H - 20.0


def _build_fold_inset(entries, index, site_keys, site_nodes, fragments, content, contacts, band_bottom):
    raw_pts = [(i, e) for i, e in enumerate(entries) if e.get("point") is not None]
    if len(raw_pts) < 2:
        return None
    cx0 = min(b[0] for b in content)
    cy0 = min(b[1] for b in content)
    cx1 = max(b[0] + b[2] for b in content)
    proj = [(float(e["point"][1]), -float(e["point"][0])) for _i, e in raw_pts]
    pb = _box(proj)
    inner_w, inner_h = INSET_W - 44.0, INSET_H - 52.0
    scale = min(inner_w / max(pb[2], 1e-6), inner_h / max(pb[3], 1e-6))
    ix, iy = _inset_origin(content, contacts, cx0, cy0, cx1, band_bottom)
    ox = ix + 18.0 + (inner_w - pb[2] * scale) / 2
    oy = iy + 36.0 + (inner_h - pb[3] * scale) / 2
    mapped = [(ox + (p[0] - pb[0]) * scale, oy + (p[1] - pb[1]) * scale) for p in proj]
    pos_of = {raw_pts[k][0]: q for k, q in enumerate(mapped)}
    n_pos, c_pos = mapped[0], mapped[-1]
    labelled = [n_pos, c_pos]
    short_mode = len(site_keys) > 6 or len(entries) > 25
    sites = []
    for sk in site_keys:
        if index[sk] not in pos_of:
            continue
        px, py = pos_of[index[sk]]
        frag = fragments[sk]
        lbl = ""
        if all(math.hypot(px - lx, py - ly) >= 38.0 for lx, ly in labelled):
            lbl = str(frag.get("resi", "")) if short_mode else _core(frag)
            labelled.append((px, py))
        sites.append(dict(fragment_id=site_nodes[sk]["occurrence"], key=sk, label=lbl,
                          resn=frag.get("resn", ""), x=px, y=py))
    return dict(
        bounds=(ix, iy, INSET_W, INSET_H), title="3D Cα 原始投影", points=mapped,
        n_pos=n_pos, c_pos=c_pos,
        segments=[[k for k, (_i, e) in enumerate(raw_pts) if e["segment"] == s]
                  for s in sorted({e["segment"] for _i, e in raw_pts})],
        sites=sites,
    )


def _finalize_plan(rows, nodes, contacts, trace, trace_labels, gaps, polylines, arcs, notes,
                   fold_inset, *, detail_level, level, variant, closed, show_index,
                   best_cost, top_recs):
    content = [_extent(n) for n in nodes] + [c["label_bounds"] for c in contacts]
    content += [g["bounds"] for g in gaps]
    content += [(a["apex"][0] - 20, a["apex"][1] - 12, 40, 24) for a in arcs]
    content += [(nt["point"][0] - 40, nt["point"][1] - 14, 80, 18) for nt in notes]
    xs_all, ys_all = [], []
    for b in content + ([fold_inset["bounds"]] if fold_inset else []):
        xs_all.extend((b[0], b[0] + b[2]))
        ys_all.extend((b[1], b[1] + b[3]))
    for c in contacts:
        for p in c["points"] + list(c.get("number_leader") or ()):
            xs_all.append(p[0]); ys_all.append(p[1])
    for poly in polylines:
        for p in poly:
            xs_all.append(p[0]); ys_all.append(p[1])
    for lab in trace_labels:
        xs_all.extend((lab["point"][0] - 10, lab["point"][0] + 10))
        ys_all.extend((lab["point"][1] - 12, lab["point"][1] + 6))
    min_x, min_y, max_x, max_y = min(xs_all), min(ys_all), max(xs_all), max(ys_all)
    final_w = max(620.0, math.ceil(max_x - min_x + 2 * MARGIN))
    body_h = max(260.0, math.ceil(max_y - min_y + 2 * MARGIN))
    dx, dy = (final_w - (max_x - min_x)) / 2 - min_x, MARGIN - min_y
    sh = lambda p: (p[0] + dx, p[1] + dy)
    shb = lambda b: (b[0] + dx, b[1] + dy, b[2], b[3])
    for n in nodes:
        _shift_node(n, dx, dy)
    for c in contacts:
        c["points"] = [sh(p) for p in c["points"]]
        c["label"], c["label_bounds"] = sh(c["label"]), shb(c["label_bounds"])
        if c.get("number_leader"):
            c["number_leader"] = [sh(p) for p in c["number_leader"]]
    for t in trace:
        t["point"] = sh(t["point"])
    for lab in trace_labels:
        lab["point"] = sh(lab["point"])
    for nt in notes:
        nt["point"] = sh(nt["point"])
    for g in gaps:
        g["start"], g["end"], g["bounds"] = sh(g["start"]), sh(g["end"]), shb(g["bounds"])
    polylines = [[sh(p) for p in poly] for poly in polylines]
    for a in arcs:
        a["start"], a["ctrl"], a["end"], a["apex"] = sh(a["start"]), sh(a["ctrl"]), sh(a["end"]), sh(a["apex"])
    if fold_inset:
        fold_inset["bounds"] = shb(fold_inset["bounds"])
        fold_inset["points"] = [sh(p) for p in fold_inset["points"]]
        fold_inset["n_pos"], fold_inset["c_pos"] = sh(fold_inset["n_pos"]), sh(fold_inset["c_pos"])
        for s in fold_inset["sites"]:
            s["x"], s["y"] = s["x"] + dx, s["y"] + dy

    entries_out = []
    if show_index:
        cols = max(1, min(4, int((final_w - 48.0) // 220.0)))
        idx_rows = max(1, math.ceil(len(rows) / cols))
        col_w = (final_w - 48.0) / cols
        for i, row in enumerate(sorted(rows, key=lambda r: (int(r.get("number", r["index"] + 1)), r["index"]))):
            slot, col = divmod(i, cols)
            entries_out.append(dict(index=row["index"], number=_number(row), row=row,
                                    position=(24.0 + col * col_w, body_h + 44.0 + slot * 24.0),
                                    width=col_w - 10.0, height=23.0))
        notes.append(dict(text="接触索引 · 距离 / Å", point=(final_w / 2.0, body_h + 26.0), anchor="middle"))
        final_h = body_h + idx_rows * 24.0 + 64.0
    else:
        final_h = body_h

    metrics = route_metrics(contacts)
    obs = obstacle_counts(nodes, [c["label_bounds"] for c in contacts])
    spine_x = sum(1 for c in contacts for poly in polylines
                  for a, b in zip(c["points"], c["points"][1:])
                  for p, q in zip(poly, poly[1:] + ([poly[0]] if closed and len(poly) > 2 else []))
                  if _proper_cross(a, b, p, q))
    arc_x = 0
    for a in arcs:
        curve = [_quad(a["start"], a["ctrl"], a["end"], k / 16.0) for k in range(17)]
        arc_x += sum(1 for c in contacts for s, e in zip(c["points"], c["points"][1:])
                     for p, q in zip(curve, curve[1:]) if _proper_cross(s, e, p, q))
    obstacles = 0
    for c in contacts:
        own = {c["ligand_occurrence"], c["receptor_occurrence"]}
        boxes = [b for n in nodes if n["occurrence"] not in own for b in (n["bounds"], n["title"]["bounds"])]
        obstacles += sum(1 for a, b in zip(c["points"], c["points"][1:]) for box in boxes if _segment_box(a, b, box))
    rec_counts = defaultdict(int)
    for n in nodes:
        if n["role"] == "receptor":
            rec_counts[n["key"]] += 1
    spine = dict(segments=polylines, gaps=gaps,
                 n_pos=trace_labels[0]["point"] if trace_labels else None,
                 c_pos=trace_labels[1]["point"] if len(trace_labels) > 1 else None,
                 style="strip_neutral", closed=closed)
    return dict(
        width=final_w, height=final_h, view="overview", detail_index=None,
        diagram_style="editorial", ribbon_style="strip_neutral", editorial_variant=variant,
        layout_engine="interface_strip", detail_level=detail_level, resolved_detail_level=level,
        fragments=nodes, trace=trace, trace_labels=trace_labels,
        trace_gaps=[dict(start=g["start"], end=g["end"], label=g["label"], terminal=g["terminal"]) for g in gaps],
        spine=spine, topology_arcs=arcs, fold_inset=fold_inset,
        contacts=contacts, index_entries=entries_out, notes=notes,
        diagnostics=dict(
            contact_count=len(contacts), structure_count=len(nodes),
            node_overlaps=obs["node_overlaps"], label_overlaps=obs["label_overlaps"],
            route_obstacles=obstacles, route_obstacles_before=obstacles, route_obstacles_after=obstacles,
            protected_bounds=[], label_bounds=[c["label_bounds"] for c in contacts],
            crossings_before=metrics["crossings"], crossings_after=metrics["crossings"],
            shared_segments_before=metrics["shared_segments"], shared_segments_after=metrics["shared_segments"],
            shared_length_before=metrics["shared_length"], shared_length_after=metrics["shared_length"],
            routes_improved=0, number_anchors_improved=0, routes_simplified=0, final_routes_repaired=0,
            straight_number_anchors=sum(1 for c in contacts if path_bends(c["points"]) == 0),
            receptor_duplicates=sum(v - 1 for v in rec_counts.values()),
            receptor_nodes=sum(rec_counts.values()), unique_receptors=len(rec_counts),
            spine_crossings=spine_x, topology_arc_crossings=arc_x, detached_arcs=0,
            tier_crossings=best_cost, solvent_track_receptors=sorted(top_recs),
            label_leaders=sum(1 for c in contacts if c.get("number_leader")),
        ),
    )


# ---------------------------------------------------------------------------
# Closed stadium (racetrack) layout for cyclic peptides / macrocycles
# ---------------------------------------------------------------------------
def _layout_closed_stadium(model, rows, entries, index, site_keys, topo, *,
                           compact, show_index, detail_level, level):
    fragments = model["fragments"]
    regional = bool(model.get("diagram_regions"))
    same_chain = bool(model.get("same_chain_regions"))
    chem = level != "overview"
    compact_chem = compact and level == "functional"

    rows_by_site, rows_by_rec, pair_rows = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in rows:
        rows_by_site[r["ligandFragment"]].append(r)
        rows_by_rec[r["receptorFragment"]].append(r)
        pair_rows[(r["ligandFragment"], r["receptorFragment"])].append(r)
    rec_keys = sorted(rows_by_rec)
    hydro_only = {rk: all(r.get("type") == "hydrophobic" for r in rows_by_rec[rk]) for rk in rec_keys}

    # Split cyclic sites across top straightaway (L->R) and bottom straightaway (R->L).
    k_top = (len(site_keys) + 1) // 2
    top_sites = list(site_keys[:k_top])
    bot_sites = list(reversed(site_keys[k_top:]))   # left-to-right visual order on bottom lane
    site_side = {sk: "up" for sk in top_sites}
    site_side.update({sk: "down" for sk in bot_sites})
    rank_top = {sk: i for i, sk in enumerate(top_sites)}
    rank_bot = {sk: i for i, sk in enumerate(bot_sites)}

    # Assign each unique receptor to top, bottom, or left/right endcap exterior (for cross-lane hubs!).
    side_of_rec = {}
    for rk in rec_keys:
        u_sites = [r["ligandFragment"] for r in rows_by_rec[rk] if site_side[r["ligandFragment"]] == "up"]
        d_sites = [r["ligandFragment"] for r in rows_by_rec[rk] if site_side[r["ligandFragment"]] == "down"]
        if u_sites and d_sites:
            frac = sum((rank_top[s] / max(1, len(top_sites) - 1)) if s in rank_top
                       else (rank_bot[s] / max(1, len(bot_sites) - 1))
                       for s in u_sites + d_sites) / (len(u_sites) + len(d_sites))
            side_of_rec[rk] = "left" if frac < 0.5 else "right"
        else:
            side_of_rec[rk] = "up" if len(u_sites) >= len(d_sites) else "down"
    top_recs = [rk for rk in rec_keys if side_of_rec[rk] == "up"]
    bot_recs = [rk for rk in rec_keys if side_of_rec[rk] == "down"]
    left_recs = sorted(rk for rk in rec_keys if side_of_rec[rk] == "left")
    right_recs = sorted(rk for rk in rec_keys if side_of_rec[rk] == "right")
    nbrs_top = {rk: [(sk, len(pair_rows[(sk, rk)])) for sk in top_sites if (sk, rk) in pair_rows]
                or [(top_sites[0], 1)] for rk in top_recs}
    nbrs_bot = {rk: [(sk, len(pair_rows[(sk, rk)])) for sk in bot_sites if (sk, rk) in pair_rows]
                or [(bot_sites[0], 1)] for rk in bot_recs}
    top_order, ct = _order_tier(top_recs, nbrs_top, rank_top)
    bot_order, cb = _order_tier(bot_recs, nbrs_bot, rank_bot)

    y_mid, r_cap = 3000.0, 56.0
    y_top, y_bot = y_mid - r_cap, y_mid + r_cap
    arc_partners = frozenset(entries[t[i]]["key"] for t in topo if t["kind"] == "disulfide" for i in ("a", "b"))

    site_nodes = {}
    for sk in site_keys:
        frag = fragments[sk]
        ids = list(dict.fromkeys(str(i) for r in rows_by_site[sk] for i in r["ligand_ids"]))
        is_up = site_side[sk] == "up"
        y_lane = y_top if is_up else y_bot
        if chem:
            node = _glyph_site_node(sk, frag, (0.0, y_lane), (0.0, -1.0 if is_up else 1.0), ids,
                                    compact=compact_chem, regional=regional, same_chain=same_chain,
                                    arc_partners=arc_partners)
        else:
            tag = _functional_tag(frag, ids)
            w = _pill_width(frag, role="ligand", tag=tag, regional=regional, same_chain=same_chain)
            node = _capsule_node(sk, "ligand:" + sk, "ligand", frag, (0.0, y_lane), w, CHIP_H,
                                 mode="spine_chip", tag=tag, contact_ids=ids,
                                 regional=regional, same_chain=same_chain)
            node["anchor_side"] = "up" if is_up else "down"
        site_nodes[sk] = node

    def _pack_lane(keys, x_start):
        pos = {}
        cur = x_start
        for k in keys:
            w = _extent(site_nodes[k])[2]
            pos[k] = cur + w / 2
            cur += w + SITE_GAP + 14.0
        return pos, cur - (SITE_GAP + 14.0)

    x_top, end_t = _pack_lane(top_sites, 2000.0)
    x_bot, end_b = _pack_lane(bot_sites, 2000.0)
    span_r = max(end_t, end_b)
    if bot_sites and end_b < span_r:
        off = (span_r - end_b) / 2
        x_bot = {k: v + off for k, v in x_bot.items()}
    if top_sites and end_t < span_r:
        off = (span_r - end_t) / 2
        x_top = {k: v + off for k, v in x_top.items()}
    site_x = {**x_top, **x_bot}
    for sk, sx in site_x.items():
        n = site_nodes[sk]
        _shift_node(n, sx - (n["ribbon_anchor"][0] if chem else n["center"][0]), 0.0)

    # Smoothly sampled stadium perimeter (uniform chord spacing avoids Catmull-Rom corner kinks).
    left_x = min(_extent(site_nodes[k])[0] for k in site_keys) - 22.0
    right_x = max(_extent(site_nodes[k])[0] + _extent(site_nodes[k])[2] for k in site_keys) + 22.0
    n_run = max(3, int((right_x - left_x) // 36.0))
    poly = [(left_x + (right_x - left_x) * i / n_run, y_top) for i in range(n_run + 1)]
    for deg in range(-75, 90, 15):
        a = math.radians(deg)
        poly.append((right_x + r_cap * math.cos(a), y_mid + r_cap * math.sin(a)))
    poly.extend((right_x - (right_x - left_x) * i / n_run, y_bot) for i in range(n_run + 1))
    for deg in range(105, 270, 15):
        a = math.radians(deg)
        poly.append((left_x + r_cap * math.cos(a), y_mid + r_cap * math.sin(a)))
    polylines = [poly]

    # Interior disulfide arcs (inside the stadium -> 0 crossings with exterior contacts).
    arcs = []
    for t in topo:
        if t["kind"] != "disulfide":
            continue
        ka, kb = entries[t["a"]]["key"], entries[t["b"]]["key"]
        if ka in site_nodes and kb in site_nodes:
            pa = (site_x[ka], y_top + CHIP_H / 2 if site_side[ka] == "up" else y_bot - CHIP_H / 2)
            pb = (site_x[kb], y_top + CHIP_H / 2 if site_side[kb] == "up" else y_bot - CHIP_H / 2)
            ctrl = ((pa[0] + pb[0]) / 2, y_mid)
            arcs.append(dict(start=pa, ctrl=ctrl, end=pb, label=t["label"], kind="disulfide",
                             apex=_quad(pa, ctrl, pb, 0.5)))

    # Exterior unique receptors on top, bottom, and left/right endcaps.
    top_edge = min(_extent(site_nodes[sk])[1] for sk in top_sites) if top_sites else y_top - CHIP_H / 2
    bot_edge = max(_extent(site_nodes[sk])[1] + _extent(site_nodes[sk])[3] for sk in bot_sites) if bot_sites else y_bot + CHIP_H / 2
    rec_nodes = {}

    def _build_rec_item(rk, toward, title_below):
        frag, rrows = fragments[rk], rows_by_rec[rk]
        if chem and not (hydro_only[rk] and level == "functional"):
            d_rows = [r for r in rrows if r.get("type") != "hydrophobic"] or rrows
            targets = [(str(i), _atom_end(r, site_nodes[r["ligandFragment"]], True))
                       for r in d_rows for i in r["receptor_ids"]]
            node = _stub_receptor_node(rk, frag, d_rows, (0.0, 0.0), toward,
                                       compact=compact_chem, regional=regional,
                                       same_chain=same_chain, targets=targets)
            _place_receptor_title(node, title_below)
            return node
        ids = list(dict.fromkeys(str(i) for r in rrows for i in r["receptor_ids"]))
        tag = _functional_tag(frag, ids)
        w = _pill_width(frag, role="receptor", tag=tag, regional=regional, same_chain=same_chain)
        return _capsule_node(rk, rk, "receptor", frag, (0.0, 0.0), w, PILL_H,
                             mode="pill", tag=tag, contact_ids=ids,
                             regional=regional, same_chain=same_chain)

    for order, is_up in ((top_order, True), (bot_order, False)):
        if not order:
            continue
        des, built = [], []
        for rk in order:
            partners = [site_x[r["ligandFragment"]] for r in rows_by_rec[rk]]
            des.append(sum(partners) / len(partners))
            built.append((rk, _build_rec_item(rk, (0.0, 1.0 if is_up else -1.0), not is_up)))
        wids = [_extent(nd)[2] for _rk, nd in built]
        rxs = _isotonic(des, [wids[i] / 2 + wids[i + 1] / 2 + PILL_GAP for i in range(len(wids) - 1)])
        for (rk, nd), rx in zip(built, rxs):
            ext = _extent(nd)
            dy = ((top_edge - (L1_EDGE_GAP if chem else TIER_DROP - 24.0)) - (ext[1] + ext[3]) if is_up
                  else (bot_edge + (L1_EDGE_GAP if chem else TIER_DROP - 24.0)) - ext[1])
            _shift_node(nd, rx - (ext[0] + ext[2] / 2), dy)
            rec_nodes[rk] = nd

    for side_list, is_left in ((left_recs, True), (right_recs, False)):
        if not side_list:
            continue
        built = [(rk, _build_rec_item(rk, (1.0 if is_left else -1.0, 0.0), True)) for rk in side_list]
        hs = [_extent(nd)[3] for _rk, nd in built]
        total_h = sum(hs) + PILL_GAP * (len(hs) - 1)
        cur_y = y_mid - total_h / 2
        anchor_x = (left_x - r_cap - (L1_EDGE_GAP if chem else 74.0) if is_left
                    else right_x + r_cap + (L1_EDGE_GAP if chem else 74.0))
        for (rk, nd), h_i in zip(built, hs):
            ext = _extent(nd)
            dx = (anchor_x - (ext[0] + ext[2])) if is_left else (anchor_x - ext[0])
            _shift_node(nd, dx, cur_y - ext[1])
            cur_y += h_i + PILL_GAP
            rec_nodes[rk] = nd

    nodes = [site_nodes[k] for k in site_keys] + [rec_nodes[r] for r in top_order + bot_order + left_recs + right_recs]
    contacts = []
    for r in rows:
        sn, rn = site_nodes[r["ligandFragment"]], rec_nodes[r["receptorFragment"]]
        c = dict(index=r["index"], number=_number(r), row=r, ligand_occurrence=sn["occurrence"],
                 receptor_occurrence=rn["occurrence"], radius=7.0, halo_pill=True,
                 water_bridge=r.get("type") == "water_bridge", editorial_style="strip")
        if r.get("type") == "hydrophobic":
            c["hydrophobic_connected"] = True
        contacts.append(c)
    stadium_box = (left_x - r_cap + 4.0, y_top + 4.0, (right_x - left_x) + 2 * r_cap - 8.0, (y_bot - y_top) - 8.0)
    _route_contacts(contacts, nodes, site_nodes, rec_nodes, side_of_rec, pair_rows, polylines, chem,
                    extra_avoid=(stadium_box,), site_side_map=site_side)
    contacts.sort(key=lambda c: (int(c["number"]), c["index"]))
    blockers = [b for n in nodes for b in (n["bounds"], n["title"]["bounds"])]
    _place_labels_1d(contacts, blockers)

    trace = [dict(key=sk, residueKey=sk, resn=fragments[sk].get("resn", ""),
                  resi=fragments[sk].get("resi", ""), chain=fragments[sk].get("chain", ""),
                  point=(site_x[sk], y_top if site_side[sk] == "up" else y_bot),
                  segment=0, break_before=False, is_contact=True) for sk in site_keys]
    content = [_extent(n) for n in nodes] + [c["label_bounds"] for c in contacts]
    fold_inset = _build_fold_inset(entries, index, site_keys, site_nodes, fragments, content, contacts,
                                   min(b[1] for b in content))
    return _finalize_plan(rows, nodes, contacts, trace, [], [], polylines, arcs, [], fold_inset,
                          detail_level=detail_level, level=level, variant="strip_closed",
                          closed=True, show_index=show_index, best_cost=ct + cb, top_recs=top_order)


# ---------------------------------------------------------------------------
# Main linear / segmented strip entry point
# ---------------------------------------------------------------------------
def _resolve_detail(detail_level, rows, site_keys, force_overview):
    if force_overview:
        return "overview"
    if detail_level in ("overview", "functional", "chemical"):
        return detail_level
    return "overview" if (len(rows) > 12 or len(site_keys) > 8) else "functional"


def _empty_plan(model, width, detail_level):
    pts = [e for e in model.get("outline", ()) if e.get("point") is not None]
    trace = []
    if len(pts) >= 2:
        raw = [(float(e["point"][1]), -float(e["point"][0])) for e in pts]
        b = _box(raw)
        scale = min(40.0, (width - 100.0) / max(1.0, b[2]), 130.0 / max(1.0, b[3]))
        trace = [dict(e, point=(width / 2 + (p[0] - b[0] - b[2] / 2) * scale,
                                115.0 + (p[1] - b[1] - b[3] / 2) * scale)) for e, p in zip(pts, raw)]
    return dict(width=width, height=260.0, view="overview", detail_index=None,
                diagram_style="editorial", ribbon_style="strip_neutral", editorial_variant="strip",
                layout_engine="interface_strip", detail_level=detail_level,
                resolved_detail_level="overview", fragments=[], trace=trace, trace_labels=[],
                trace_gaps=[], contacts=[], index_entries=[], topology_arcs=[], spine=None,
                fold_inset=None,
                notes=[dict(text="当前筛选中没有多肽接触", point=(width / 2, 230.0), anchor="middle")],
                diagnostics=dict(contact_count=0, structure_count=0, node_overlaps=0,
                                 label_overlaps=0, route_obstacles=0, route_obstacles_after=0,
                                 crossings_after=0, receptor_duplicates=0, spine_crossings=0,
                                 detached_arcs=0))


def layout_peptide_strip(model, width=1000, *, compact_receptors=True, show_index=False,
                         detail_level="auto", force_segments=False, force_overview=False):
    """Interface Strip layout (schema-compatible with legacy peptide plans)."""
    width = max(620.0, float(width))
    rows, entries, index, site_keys = _prepare(model)
    if not rows:
        return _empty_plan(model, width, detail_level)
    with _fragment_memo_scope():
        return _layout(model, width, rows, entries, index, site_keys,
                       compact=compact_receptors, show_index=show_index, detail_level=detail_level,
                       force_segments=force_segments, force_overview=force_overview)


def _layout(model, width, rows, entries, index, site_keys, *, compact, show_index, detail_level,
            force_segments, force_overview):
    fragments = model["fragments"]
    regional = bool(model.get("diagram_regions"))
    same_chain = bool(model.get("same_chain_regions"))
    level = _resolve_detail(detail_level, rows, site_keys, force_overview)
    topo = _topology_bonds(model, entries, index)
    if any(t["kind"] == "cyclic" for t in topo) and len(site_keys) >= 3 and not force_segments:
        return _layout_closed_stadium(model, rows, entries, index, site_keys, topo,
                                      compact=compact, show_index=show_index,
                                      detail_level=detail_level, level=level)

    chem = level != "overview"
    compact_chem = compact and level == "functional"
    rows_by_site, rows_by_rec, pair_rows = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in rows:
        rows_by_site[r["ligandFragment"]].append(r)
        rows_by_rec[r["receptorFragment"]].append(r)
        pair_rows[(r["ligandFragment"], r["receptorFragment"])].append(r)
    rec_keys = sorted(rows_by_rec)
    site_rank = {k: i for i, k in enumerate(site_keys)}
    site_idx = [index[k] for k in site_keys]
    nbrs = {rk: sorted(((sk, len(rs)) for (sk, r2), rs in pair_rows.items() if r2 == rk),
                       key=lambda t: site_rank[t[0]]) for rk in rec_keys}
    hydro_only = {rk: all(r.get("type") == "hydrophobic" for r in rows_by_rec[rk]) for rk in rec_keys}

    # Tier assignment: unique receptors on bottom track; promote long-span hubs to top track
    # only when that strictly decreases total crossings (including solvent topology arcs).
    def config_cost(top_set):
        bottom = [r for r in rec_keys if r not in top_set]
        arc_x = sum(m * sum(1 for t in topo if t["a"] < index[sk] < t["b"])
                    for rk in top_set for sk, m in nbrs[rk])
        return _order_tier(bottom, nbrs, site_rank)[1] + _order_tier(sorted(top_set), nbrs, site_rank)[1] + arc_x

    top = set()
    best_cost = config_cost(top)
    hubs = sorted((rk for rk in rec_keys if site_rank[nbrs[rk][-1][0]] - site_rank[nbrs[rk][0][0]] >= 2),
                  key=lambda rk: (-(site_rank[nbrs[rk][-1][0]] - site_rank[nbrs[rk][0][0]]), -len(nbrs[rk]), rk))
    for _ in range(3):
        changed = False
        for rk in hubs:
            trial = (top - {rk}) if rk in top else (top | {rk})
            cost = config_cost(trial)
            if cost < best_cost:
                top, best_cost, changed = trial, cost, True
        if not changed:
            break
    bottom_order = _order_tier([r for r in rec_keys if r not in top], nbrs, site_rank)[0]
    top_order = _order_tier(sorted(top), nbrs, site_rank)[0]
    side_of_rec = {rk: ("up" if rk in top else "down") for rk in rec_keys}
    site_sides = {sk: sorted({side_of_rec[r["receptorFragment"]] for r in rows_by_site[sk]}) for sk in site_keys}

    # Build initial site nodes at origin to measure widths; chem sites re-orient once rec_x is known.
    Y = 3000.0
    dense = (len(site_keys) >= 10) or (len(rec_keys) >= 10)
    arc_partners = frozenset(entries[t[i]]["key"] for t in topo if t["kind"] == "disulfide" for i in ("a", "b"))

    def build_site(sk, cx, targets=None):
        frag = fragments[sk]
        ids = list(dict.fromkeys(str(i) for r in rows_by_site[sk] for i in r["ligand_ids"]))
        sides = site_sides[sk]
        if chem:
            straddle = len(sides) > 1
            up_ids = list(dict.fromkeys(
                str(i) for r in rows_by_site[sk]
                if side_of_rec[r["receptorFragment"]] == "up" for i in r["ligand_ids"]
            )) if straddle else ()
            return _glyph_site_node(sk, frag, (cx, Y), (0.0, -1.0 if sides == ["up"] else 1.0), ids,
                                    compact=compact_chem, regional=regional, same_chain=same_chain,
                                    arc_partners=arc_partners, contact_targets=targets,
                                    straddle=straddle, up_ids=up_ids)
        tag = _functional_tag(frag, ids)
        w = _pill_width(frag, role="ligand", tag=tag, regional=regional, same_chain=same_chain, dense=dense)
        node = _capsule_node(sk, "ligand:" + sk, "ligand", frag, (cx, Y), w, CHIP_H,
                             mode="spine_chip", tag=tag, contact_ids=ids,
                             regional=regional, same_chain=same_chain)
        node["anchor_side"] = "both" if len(sides) > 1 else sides[0]
        return node

    site_nodes = {sk: build_site(sk, 0.0) for sk in site_keys}
    widths = {index[sk]: _extent(site_nodes[sk])[2] for sk in site_keys}

    def build_receptor(rk, center, targets=None):
        frag, rrows = fragments[rk], rows_by_rec[rk]
        below = side_of_rec[rk] == "down"
        if chem and not (hydro_only[rk] and level == "functional"):
            d_rows = [r for r in rrows if r.get("type") != "hydrophobic"] or rrows
            node = _stub_receptor_node(rk, frag, d_rows, center, (0.0, -1.0) if below else (0.0, 1.0),
                                       compact=compact_chem, regional=regional, same_chain=same_chain,
                                       targets=targets)
            _place_receptor_title(node, below)
            return node
        ids = list(dict.fromkeys(str(i) for r in rrows for i in r["receptor_ids"]))
        tag = _functional_tag(frag, ids)
        w = _pill_width(frag, role="receptor", tag=tag, regional=regional, same_chain=same_chain, dense=dense)
        return _capsule_node(rk, rk, "receptor", frag, center, w, PILL_H, mode="pill",
                             tag=tag, contact_ids=ids, regional=regional, same_chain=same_chain)

    rec_nodes = {rk: build_receptor(rk, (0.0, 0.0)) for rk in rec_keys}
    links = _spine_plan(entries, site_idx, widths, force_segments)
    seps = [l["sep"] for l in links]
    site_x = [4000.0]
    for s in seps:
        site_x.append(site_x[-1] + s)

    def rec_positions(order):
        if not order:
            return {}
        des = [sum(site_x[site_rank[s]] * m for s, m in nbrs[r]) / sum(m for _s, m in nbrs[r]) for r in order]
        wid = [_extent(rec_nodes[r])[2] for r in order]
        return dict(zip(order, _isotonic(des, [wid[i] / 2 + wid[i + 1] / 2 + PILL_GAP for i in range(len(order) - 1)])))

    for _ in range(3):
        rec_x = {**rec_positions(bottom_order), **rec_positions(top_order)}
        des = [sum(rec_x[r["receptorFragment"]] for r in rows_by_site[sk]) / len(rows_by_site[sk]) for sk in site_keys]
        site_x = _isotonic(des, seps)
    rec_x = {**rec_positions(bottom_order), **rec_positions(top_order)}

    # Re-orient chemical peptide glyphs toward their actual partner receptors (eliminates flip crossings!).
    if chem:
        for k, sk in enumerate(site_keys):
            targets = [(str(i), (rec_x[r["receptorFragment"]],
                                 Y - 240.0 if side_of_rec[r["receptorFragment"]] == "up" else Y + 240.0))
                       for r in rows_by_site[sk] for i in r["ligand_ids"]]
            site_nodes[sk] = build_site(sk, site_x[k], targets=targets)
            widths[index[sk]] = _extent(site_nodes[sk])[2]
        links = _spine_plan(entries, site_idx, widths, force_segments)
        seps = [l["sep"] for l in links]
        site_x = _isotonic(site_x, seps)
        rec_x = {**rec_positions(bottom_order), **rec_positions(top_order)}

    xs, gaps, segments, polylines = _realize_spine(entries, site_idx, site_x, widths, links, Y)
    for k, sk in enumerate(site_keys):
        n = site_nodes[sk]
        ext = _extent(n)
        cx_cur = (ext[0] + ext[2] / 2) if n.get("straddle") else (n["ribbon_anchor"][0] if chem else n["center"][0])
        _shift_node(n, site_x[k] - cx_cur, 0.0)

    # Break horizontal spine wire cleanly around straddling two-sided chemical glyphs (zero wire-through-glyph!).
    if chem:
        cut_spans = [(site_nodes[sk]["bounds"][0] - 2.0, site_nodes[sk]["bounds"][0] + site_nodes[sk]["bounds"][2] + 2.0)
                     for sk in site_keys if site_nodes[sk].get("straddle")]
        if cut_spans:
            clean_polys = []
            for poly in polylines:
                if len(poly) < 2:
                    continue
                for lo, hi in _subtract_intervals([(poly[0][0], poly[-1][0])], cut_spans):
                    if hi - lo >= 4.0:
                        clean_polys.append([(lo, Y), (hi, Y)])
            polylines = clean_polys

    # Solvent-side topology arcs above spine / up-facing or straddling glyphs.
    up_tops = [_extent(site_nodes[sk])[1] for sk in site_keys
               if chem and ("up" in site_sides[sk])]
    arc_base = min([Y - CHIP_H / 2 - 2.0] + [t - 6.0 for t in up_tops])
    arcs = []
    for n_arc, t in enumerate(sorted(topo, key=lambda t: (t["b"] - t["a"], t["a"], t["kind"]))):
        xa = xs.get(t["a"], xs[min(xs, key=lambda i: abs(i - t["a"]))])
        xb = xs.get(t["b"], xs[min(xs, key=lambda i: abs(i - t["b"]))])
        rise = ARC_RISE + 12.0 * n_arc + min(56.0, 0.08 * abs(xb - xa))
        start, end = (xa, Y - CHIP_H / 2 - 1.0), (xb, Y - CHIP_H / 2 - 1.0)
        ctrl = ((xa + xb) / 2, arc_base - 2.0 * rise)
        arcs.append(dict(start=start, ctrl=ctrl, end=end, label=t["label"], kind=t["kind"],
                         apex=((xa + xb) / 2, arc_base - rise)))
    arc_top = min([a["apex"][1] - 16.0 for a in arcs] + [arc_base])

    # Place receptors cleanly on bottom and top tracks.
    down_bottom = (max([_extent(site_nodes[sk])[1] + _extent(site_nodes[sk])[3]
                        for sk in site_keys if "down" in site_sides[sk]] + [Y + CHIP_H / 2])
                   if chem else Y + CHIP_H / 2)
    top_ceiling = min([arc_top] + [_extent(site_nodes[sk])[1] for sk in site_keys if chem and "up" in site_sides[sk]])
    for rk in rec_keys:
        below = side_of_rec[rk] == "down"
        targets = ([(str(i), _atom_end(r, site_nodes[r["ligandFragment"]], True))
                    for r in rows_by_rec[rk] for i in r["receptor_ids"]] if chem else None)
        node = build_receptor(rk, (rec_x[rk], 0.0), targets)
        if chem:
            dy = ((down_bottom + L1_EDGE_GAP) - node["bounds"][1] if below
                  else (top_ceiling - L1_EDGE_GAP) - (node["bounds"][1] + node["bounds"][3]))
        else:
            dy = ((Y + TIER_DROP) if below else (min(arc_top, Y - CHIP_H / 2) - TIER_DROP + 20.0)) - node["center"][1]
        _shift_node(node, 0.0, dy)
        rec_nodes[rk] = node
    for order in (bottom_order, top_order):
        for a, b in zip(order, order[1:]):
            need = _extent(rec_nodes[a])[0] + _extent(rec_nodes[a])[2] + PILL_GAP - _extent(rec_nodes[b])[0]
            if need > 0:
                for r in order[order.index(b):]:
                    _shift_node(rec_nodes[r], need, 0.0)

    nodes = [site_nodes[k] for k in site_keys] + [rec_nodes[r] for r in bottom_order + top_order]
    contacts = []
    for r in rows:
        sn, rn = site_nodes[r["ligandFragment"]], rec_nodes[r["receptorFragment"]]
        c = dict(index=r["index"], number=_number(r), row=r, ligand_occurrence=sn["occurrence"],
                 receptor_occurrence=rn["occurrence"], radius=7.0, halo_pill=True,
                 water_bridge=r.get("type") == "water_bridge", editorial_style="strip")
        if r.get("type") == "hydrophobic":
            c["hydrophobic_connected"] = True
        contacts.append(c)
    _route_contacts(contacts, nodes, site_nodes, rec_nodes, side_of_rec, pair_rows, polylines, chem)
    contacts.sort(key=lambda c: (int(c["number"]), c["index"]))
    blockers = [b for n in nodes for b in (n["bounds"], n["title"]["bounds"])] + [g["bounds"] for g in gaps]
    _place_labels_1d(contacts, blockers)

    seg_index = {i: s for s, seg in enumerate(segments) for i in seg}
    site_set = set(site_keys)
    trace = []
    for i in sorted(i for i in xs if site_idx[0] <= i <= site_idx[-1] and i in seg_index):
        e = entries[i]
        trace.append(dict(key=e["key"], residueKey=e["key"], resn=e["resn"], resi=e["resi"],
                          chain=e["chain"], point=(xs[i], Y), segment=seg_index[i],
                          break_before=bool(trace) and trace[-1]["segment"] != seg_index[i],
                          is_contact=e["key"] in site_set))
    n_pos = ((gaps[0]["start"][0] - 14.0, Y + 4.0) if gaps and gaps[0].get("terminal") == "N"
             else (polylines[0][0][0] - 14.0, Y + 4.0))
    c_pos = ((gaps[-1]["end"][0] + 14.0, Y + 4.0) if gaps and gaps[-1].get("terminal") == "C"
             else (polylines[-1][-1][0] + 14.0, Y + 4.0))
    trace_labels = [dict(text="N", point=n_pos, size=12, anchor="middle", color="side_b", terminal=True),
                    dict(text="C", point=c_pos, size=12, anchor="middle", color="#0d9488", terminal=True)]
    segmented = len(entries) > 40 or force_segments or any(l["segment_break"] for l in links)
    notes = []
    if segmented and len(segments) > 1:
        c_segs = [(a, b) for c in contacts for a, b in zip(c["points"], c["points"][1:])]
        for seg in segments:
            if not seg:
                continue
            a, b = entries[seg[0]], entries[seg[-1]]
            span = a["resi"] if seg[0] == seg[-1] else "{}–{}".format(a["resi"], b["resi"])
            txt = "{}{}".format((a["chain"] + " ") if a["chain"] else "", span)
            mx = (xs[seg[0]] + xs[seg[-1]]) / 2
            hw_n = max(24.0, len(txt) * 3.6 + 6.0)
            y_cands = ((Y - CHIP_H / 2 - 22.0, Y + CHIP_H / 2 + 22.0) if not chem
                       else (arc_base - 10.0, down_bottom + 20.0, top_ceiling - 10.0))
            pt_y = y_cands[0]
            for yc in y_cands:
                nbox = (mx - hw_n, yc - 12.0, hw_n * 2, 15.0)
                if not any(_overlap(nbox, bl, 2.0) for bl in blockers) and not any(_segment_box(p, q, nbox) for p, q in c_segs):
                    pt_y = yc
                    break
            else:
                if chem:
                    continue
            notes.append(dict(text=txt, point=(mx, pt_y), anchor="middle", size=11,
                              color="muted", segment_header=True))

    content = [_extent(n) for n in nodes] + [c["label_bounds"] for c in contacts] + [g["bounds"] for g in gaps]
    content += [(a["apex"][0] - 20, a["apex"][1] - 12, 40, 24) for a in arcs]
    content += [(nt["point"][0] - 40, nt["point"][1] - 14, 80, 18) for nt in notes]
    band_bottom = min(Y - CHIP_H / 2, min((_extent(site_nodes[sk])[1] for sk in site_keys), default=Y))
    fold_inset = _build_fold_inset(entries, index, site_keys, site_nodes, fragments, content, contacts, band_bottom)
    variant = "strip_segments" if (segmented and len(segments) > 1) else "strip"
    return _finalize_plan(rows, nodes, contacts, trace, trace_labels, gaps, polylines, arcs, notes,
                          fold_inset, detail_level=detail_level, level=level, variant=variant,
                          closed=False, show_index=show_index, best_cost=best_cost, top_recs=top_order)


def _quad(a, c, b, t):
    u = 1.0 - t
    return (u * u * a[0] + 2 * u * t * c[0] + t * t * b[0], u * u * a[1] + 2 * u * t * c[1] + t * t * b[1])


def _proper_cross(a, b, p, q):
    def orient(o, s, t):
        return (s[0] - o[0]) * (t[1] - o[1]) - (s[1] - o[1]) * (t[0] - o[0])
    d1, d2 = orient(p, q, a), orient(p, q, b)
    d3, d4 = orient(a, b, p), orient(a, b, q)
    return d1 * d2 < -1e-9 and d3 * d4 < -1e-9
