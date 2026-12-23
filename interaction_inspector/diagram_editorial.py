"""Editorial 2D diagram entry points and shared PoseView residue builders.

The heuristic projected-ribbon peptide engines (S1+ ribbon relaxation, push
loops, segmented loops, bipartite track and the 8-attempt retry ladder) are
gone. Peptide / antibody / PPI interfaces now use the planar Interface Strip
(:mod:`diagram_strip`), and editorial small molecules live in
:mod:`small_molecule`. This module keeps the shared, well-tested residue
builders (``poseview_stub_hidden_ids``, ``_new_stub_node``,
``_editorial_title_width``) and thin, backward-compatible dispatchers.

Pure Python standard library. Input models, source chemistry, bonds and 3D
coordinates are never mutated.
"""

from collections import deque
import math

from .ligand_layout import _AA
from .peptide_layout import _box, _caption, _geometry, _segment_box, _title_width

_HYDROGEN = frozenset({"H", "D", "T"})
_BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})
_POLAR_HETEROS = frozenset({"N", "O", "S", "P", "F", "CL", "BR", "I", "SE", "B"})


def _heavy_atoms(fragment):
    return {
        str(a["id"]): a
        for a in fragment.get("atoms", ())
        if str(a.get("elem", "")).upper() not in _HYDROGEN
    }


def _bond_graph(fragment, atoms):
    graph = {aid: set() for aid in atoms}
    for a, b, _order in fragment.get("bonds", ()):
        sa, sb = str(a), str(b)
        if sa in graph and sb in graph and sa != sb:
            graph[sa].add(sb)
            graph[sb].add(sa)
    return graph


def _shortest_path(graph, sources, targets, max_hops=4):
    if not sources or not targets:
        return None
    target_set = set(targets)
    queue = deque((s, [s]) for s in sorted(sources))
    visited = set(sources)
    while queue:
        cur, path = queue.popleft()
        if cur in target_set:
            return path
        if len(path) - 1 >= max_hops:
            continue
        for nxt in sorted(graph.get(cur, ())):
            if nxt not in visited:
                visited.add(nxt)
                queue.append((nxt, path + [nxt]))
    return None


def poseview_stub_hidden_ids(fragment, directional_ids, directional_kinds=()):
    """Compute hidden atom IDs for high-precision PoseView receptor fragments.

    - For standard protein amino-acid residues whose contacts are strictly on
      sidechain atoms, hides ONLY the non-contacting backbone ``N/CA/C/O/OXT``
      so full functional side chains and complete aromatic/bicyclic rings
      (e.g. full TYR phenol, full TRP bicyclic indole, full LYS butyl-ammonium)
      remain 100% intact. For tiny 1-2 atom side chains (SER/CYS/ALA), retains
      ``CA`` too so at least two covalent bonds are shown.
    - For pure backbone-contacting residues with long uncontacted side chains,
      retains the full backbone ``N/CA/C/O/OXT`` + ``CB`` stub.
    - For non-amino-acid cofactors/ligands, retains all rings touching kept
      atoms AND transitively all fused rings sharing >=2 atoms (never slicing
      bicyclic or polycyclic rings in half).
    """
    atoms = _heavy_atoms(fragment)
    if len(atoms) <= 4:
        return []
    seeds = {str(i) for i in directional_ids if str(i) in atoms}
    if not seeds:
        return []
    resn = str(fragment.get("resn", "")).upper()
    if resn in _AA:
        backbone_ids = {
            aid for aid, a in atoms.items()
            if str(a.get("name", "")).upper() in _BACKBONE_ATOMS
        }
        sidechain_ids = set(atoms) - backbone_ids
        if resn not in ("GLY", "PRO") and sidechain_ids:
            if not (seeds & backbone_ids):
                kept = set(sidechain_ids)
                if len(kept) <= 2:
                    ca_id = next(
                        (aid for aid, a in atoms.items()
                         if str(a.get("name", "")).upper() == "CA"),
                        None,
                    )
                    if ca_id is not None:
                        kept.add(ca_id)
                return sorted(set(atoms) - kept)
            if seeds <= backbone_ids and len(sidechain_ids) >= 3:
                kept = set(backbone_ids)
                cb_id = next(
                    (aid for aid, a in atoms.items()
                     if str(a.get("name", "")).upper() == "CB"),
                    None,
                )
                if cb_id is not None:
                    kept.add(cb_id)
                return sorted(set(atoms) - kept)
        return []

    graph = _bond_graph(fragment, atoms)
    rings = [
        {str(aid) for aid in cycle if str(aid) in atoms}
        for cycle in fragment.get("rings", ())
    ]
    rings = [r for r in rings if len(r) >= 3]

    kept = set(seeds)
    first_hop = set()
    for s in sorted(seeds):
        for nbr in sorted(graph.get(s, ())):
            kept.add(nbr)
            first_hop.add(nbr)

    # Transitively include EVERY ring intersecting kept atoms and ALL fused rings (>=2 shared atoms).
    changed = True
    while changed:
        changed = False
        for ring in rings:
            if (ring & kept) and not (ring <= kept):
                kept |= ring
                changed = True

    for c_id in sorted(first_hop):
        c_elem = str(atoms[c_id].get("elem", "")).upper()
        if c_elem in ("C", "S", "P"):
            for nbr in sorted(graph.get(c_id, ())):
                if str(atoms[nbr].get("elem", "")).upper() in _POLAR_HETEROS:
                    kept.add(nbr)

    comps = []
    remaining = set(kept)
    while remaining:
        start = min(remaining)
        comp = {start}
        stack = [start]
        while stack:
            u = stack.pop()
            for v in graph.get(u, ()):
                if v in remaining and v not in comp:
                    comp.add(v)
                    stack.append(v)
        remaining -= comp
        comps.append(comp)
    if len(comps) > 1:
        anchor = comps[0]
        for other in comps[1:]:
            bridge = _shortest_path(graph, anchor, other, max_hops=4)
            if bridge:
                kept.update(bridge)
                anchor |= other | set(bridge)

    if len(kept) == 1:
        only = next(iter(kept))
        nbrs = sorted(graph.get(only, ()))
        if nbrs:
            kept.add(nbrs[0])

    return sorted(set(atoms) - kept)


def _editorial_title_width(fragment, *, is_regional=False, same_chain=False,
                           role="receptor", poseview_mode=None):
    if is_regional and same_chain:
        return _title_width(_caption(fragment))
    resn = str(fragment.get("resn", "")).strip() or "?"
    resi = str(fragment.get("resi", "")).strip()
    chain = str(fragment.get("chain", "")).strip()
    core = f"{resn} {resi}".strip()
    if role == "ligand" and poseview_mode == "ribbon_ca":
        return max(58.0, len(core) * 8.0 + 20.0)
    if poseview_mode == "hydrophobic_arc":
        return max(60.0, len(core) * 8.0 + 12.0)
    extra = (len(chain) * 7.0 + 18.0) if (chain and role != "ligand") else 0.0
    return max(74.0, len(core) * 8.2 + 24.0 + extra)


def _new_stub_node(key, fragment, center, rect, direction, directional_ids, directional_kinds,
                   occurrence, *, compact_stub=True, max_scale=29.5, contact_targets=None,
                   regional=False, same_chain=False):
    hidden = (
        poseview_stub_hidden_ids(fragment, directional_ids, directional_kinds)
        if compact_stub else []
    )
    hidden_set = set(hidden)
    all_ids = set(str(k) for k in fragment.get("positions", ()))
    vis_ids = sorted(all_ids - hidden_set) if hidden_set else None
    positions, raw_ports = _geometry(
        fragment, rect, direction, directional_ids, max_scale=max_scale,
        visible_ids=vis_ids, contact_targets=contact_targets, optimize_orientation=True,
    )
    ports = [p for p in raw_ports if p.get("disulfide")] if (compact_stub and hidden_set) else list(raw_ports)
    vis_set = set(vis_ids) if vis_ids else set(positions)
    # Add one clean subtle wavy backbone-truncation stub (~) where the visible side chain
    # detaches from the hidden backbone (e.g. CB -> hidden CA) for ChemDraw-grade clarity.
    if compact_stub and hidden_set:
        existing_cut_inside = {str(p.get("inside")) for p in ports}
        vis_bond_lens = [
            math.dist(positions[str(a)], positions[str(b)])
            for a, b, _o in fragment.get("bonds", ())
            if str(a) in vis_set and str(b) in vis_set and str(a) in positions and str(b) in positions
        ]
        cut_len = 18.0
        if vis_bond_lens:
            vis_bond_lens.sort()
            cut_len = max(14.0, min(22.0, vis_bond_lens[len(vis_bond_lens) // 2] * 0.68))
        cut_added = False
        for a, b, _o in fragment.get("bonds", ()):
            sa, sb = str(a), str(b)
            if (sa in vis_set) != (sb in vis_set):
                vis_id, hid_id = (sa, sb) if sa in vis_set else (sb, sa)
                if vis_id in existing_cut_inside or vis_id not in positions or hid_id not in positions:
                    continue
                pa, pb = positions[vis_id], positions[hid_id]
                dx, dy = pb[0] - pa[0], pb[1] - pa[1]
                dl = math.hypot(dx, dy)
                if dl > 1e-4:
                    ports.append(dict(
                        inside=vis_id,
                        end=(pa[0] + dx / dl * cut_len, pa[1] + dy / dl * cut_len),
                        order=1,
                        backbone_cut=True,
                    ))
                    cut_added = True
                    break
        if not cut_added:
            pass
    vis_pts = [positions[k] for k in vis_set if k in positions] + [p["end"] for p in ports]
    bounds = _box(vis_pts, pad=13.5 if compact_stub else 14.5)
    caption = _caption(fragment)
    tw = _editorial_title_width(fragment, is_regional=regional, same_chain=same_chain,
                                role="receptor", poseview_mode="stub")
    title = dict(
        text=caption,
        point=(bounds[0] + bounds[2] * 0.5, bounds[1] - 10.0),
        anchor="middle",
        bounds=(bounds[0] + bounds[2] * 0.5 - tw * 0.5, bounds[1] - 25.0, tw, 20.5),
        editorial_style="receptor",
    )
    node = dict(
        key=key,
        occurrence=occurrence,
        role="receptor",
        fragment=fragment,
        center=(bounds[0] + bounds[2] * 0.5, bounds[1] + bounds[3] * 0.5),
        bounds=bounds,
        positions=positions,
        ports=ports,
        highlight_ids=list(directional_ids),
        hidden_atom_ids=hidden,
        poseview_mode="stub" if (compact_stub and hidden) else "full",
        title=title,
    )
    if fragment.get("analysis_side") is not None:
        node["analysis_side"] = fragment["analysis_side"]
        node["title"]["color"] = "side_" + str(fragment["analysis_side"]).lower()
    elif fragment.get("analysis_conflict"):
        node["analysis_side"] = None
        node["title"]["color"] = "muted"
    return node


def _point_to_segment_dist(pt, a, b):
    vx, vy = b[0] - a[0], b[1] - a[1]
    v2 = vx * vx + vy * vy
    if v2 < 1e-10:
        return math.dist(pt, a)
    t = max(0.0, min(1.0, ((pt[0] - a[0]) * vx + (pt[1] - a[1]) * vy) / v2))
    return math.hypot(pt[0] - (a[0] + t * vx), pt[1] - (a[1] + t * vy))


def _box_near_ribbon(box, ribbon_pts, segments, *, pad=16.0, skip_idx=None):
    x0, y0, w, h = box
    cx, cy = x0 + w * 0.5, y0 + h * 0.5
    probes = (
        (cx, cy),
        (x0, y0), (x0 + w, y0), (x0, y0 + h), (x0 + w, y0 + h),
        (cx, y0), (cx, y0 + h), (x0, cy), (x0 + w, cy),
    )
    for k in range(len(ribbon_pts) - 1):
        if segments[k] != segments[k + 1]:
            continue
        if skip_idx is not None and (abs(k - skip_idx) <= 1 or abs(k + 1 - skip_idx) <= 1):
            continue
        a, b = ribbon_pts[k], ribbon_pts[k + 1]
        if (max(a[0], b[0]) + pad < x0 or min(a[0], b[0]) - pad > x0 + w
                or max(a[1], b[1]) + pad < y0 or min(a[1], b[1]) - pad > y0 + h):
            continue
        if _segment_box(a, b, (x0 - pad * 0.65, y0 - pad * 0.65, w + pad * 1.3, h + pad * 1.3)):
            return True
        if any(_point_to_segment_dist(pt, a, b) < pad for pt in probes):
            return True
    return False


# ===========================================================================
# Public dispatchers
# ===========================================================================
_STRIP_STYLES = {
    "editorial": {},
    "editorial_ribbon": {},
    "editorial_loops": {"force_segments": True},
    "editorial_bipartite": {"force_overview": True},
}
_LEGACY_MODES = {"auto": "editorial", "ribbon": "editorial_ribbon",
                 "loops": "editorial_loops", "bipartite": "editorial_bipartite"}


def layout_small_molecule_editorial(model, width=1000, *, compact_receptors=True,
                                    show_index=False, detail_level="auto"):
    """Delegate to the self-contained editorial small-molecule layout."""
    from .small_molecule import layout_small_molecule_editorial as _impl
    return _impl(model, width=width, compact_receptors=compact_receptors,
                 show_index=show_index, detail_level=detail_level)


def layout_peptide_editorial(model, width=1000, *, compact_receptors=True, show_index=False,
                             style="editorial", detail_level="auto",
                             consolidate_receptors=None, mode=None):
    """Interface Strip layout for peptide / macrocycle / antibody / PPI interfaces.

    Legacy style tokens stay accepted: ``editorial_loops`` forces labelled
    segments, ``editorial_bipartite`` forces the L0 overview strip, and the
    ``mode`` / ``consolidate_receptors`` keywords of the removed engines are
    ignored. Receptors are always unique nodes.
    """
    from .diagram_strip import layout_peptide_strip
    if mode is not None and style == "editorial":
        style = _LEGACY_MODES.get(str(mode), "editorial")
    options = _STRIP_STYLES.get(str(style), {})
    return layout_peptide_strip(model, width=width, compact_receptors=compact_receptors,
                                show_index=show_index, detail_level=detail_level, **options)


def layout_peptide_bipartite(model, width=1000, *, compact_receptors=True,
                             consolidate_receptors=True, show_index=False, detail_level="auto"):
    """Backward-compatible alias: the overview Interface Strip."""
    return layout_peptide_editorial(model, width=width, compact_receptors=compact_receptors,
                                    show_index=show_index, style="editorial_bipartite",
                                    detail_level=detail_level)
