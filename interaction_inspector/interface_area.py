"""Detached Shrake--Rupley solvent accessible and buried interface areas.

Sampling a fixed Fibonacci sphere makes repeated calculations deterministic.
Radii are Bondi-style van der Waals radii in Angstroms (SE=1.90, B=1.92).
Only conformer-eligible heavy endpoint atoms participate: solvent/metal ions
and atoms outside A/B do not occlude the measured two-component interface.
Reference: Shrake & Rupley (1973); https://biopython.org/docs/latest/api/Bio.PDB.SASA.html
"""
from collections import defaultdict
import csv
import json
import math
from pathlib import Path

from .engine import _prepare, _selected_endpoints, _parameters, AnalysisCancelled
from .science_io import atomic_text

RADII = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'P': 1.80,
         'F': 1.47, 'CL': 1.75, 'BR': 1.85, 'I': 1.98, 'B': 1.92, 'SE': 1.90}

_NUMPY_UNKNOWN = object()
_NUMPY = _NUMPY_UNKNOWN
_OCCLUDE_EPS = 1.e-10
_STAGE1_K = 6
_TAIL_STEPS = (4, 8, 16, 32)
_BATCH_ATOMS = 256
_TAIL_CHUNK_POINTS = 32768
_CELL_PAIR_BUDGET = 500000


def _numpy():
    global _NUMPY
    if _NUMPY is _NUMPY_UNKNOWN:
        try:
            import numpy
        except ImportError:
            _NUMPY = None
        else:
            _NUMPY = numpy
    return _NUMPY


def residue_key(atom):
    return tuple(str(atom.get(k) or '') for k in ('object', 'segi', 'chain', 'resi', 'resn'))


def sphere_points(samples):
    if isinstance(samples, bool) or int(samples) != samples or not 32 <= int(samples) <= 4096:
        raise ValueError('表面采样点数须为 32–4096 的整数。')
    samples = int(samples)
    golden = math.pi * (3. - math.sqrt(5.))
    points = []
    for i in range(samples):
        z = 1. - 2. * (i + .5) / samples
        r = math.sqrt(max(0., 1. - z*z))
        angle = golden * i
        points.append((r*math.cos(angle), r*math.sin(angle), z))
    return points


class _ProgressTracker:
    """Emit monotonic integer progress percentages ending at 100."""

    def __init__(self, callback, total):
        self._callback = callback
        self._total = total
        self._last = -1

    def report(self, pct, done):
        if self._callback is None:
            return
        pct = max(0, min(100, int(pct)))
        if pct > self._last:
            self._last = pct
            self._callback(pct, '计算溶剂可及表面 {}/{}'.format(done, self._total))


def _check_cancel(cancel):
    if cancel and cancel():
        raise AnalysisCancelled('界面面积计算已取消。')


def _raise_duplicate():
    raise ValueError('存在同坐标、同半径的重原子，面积归属不确定；请检查重叠原子。')


def _occlude_stdlib(coords, radii, sides, points, progress, cancel):
    """Exact pure-Python Shrake-Rupley visibility counts per atom."""
    n_atoms = len(coords)
    cell_size = max(radii) * 2.
    cells = defaultdict(list)

    def cell(p):
        return tuple(math.floor(x / cell_size) for x in p)

    for i, coord in enumerate(coords):
        cells[cell(coord)].append(i)
    iso_counts, comp_counts = [], []
    for i, (cx, cy, cz) in enumerate(coords):
        _check_cancel(cancel)
        r = radii[i]
        gx, gy, gz = cell((cx, cy, cz))
        own, other = [], []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in cells.get((gx + dx, gy + dy, gz + dz), ()):
                        if i == j:
                            continue
                        px, py, pz = coords[j]
                        d2 = (px - cx)**2 + (py - cy)**2 + (pz - cz)**2
                        if d2 < 1.e-16 and abs(r - radii[j]) < 1.e-8:
                            _raise_duplicate()
                        if d2 < (r + radii[j])**2:
                            (own if sides[j] == sides[i] else other).append((px, py, pz, radii[j]**2))
        # Nearby occluders usually terminate a sample's tests early.
        own.sort(key=lambda p: (p[0] - cx)**2 + (p[1] - cy)**2 + (p[2] - cz)**2)
        other.sort(key=lambda p: (p[0] - cx)**2 + (p[1] - cy)**2 + (p[2] - cz)**2)
        isolated = combined = 0
        for n, (ux, uy, uz) in enumerate(points):
            if n % 64 == 0:
                _check_cancel(cancel)
            x, y, z = cx + r*ux, cy + r*uy, cz + r*uz
            if any((x - px)**2 + (y - py)**2 + (z - pz)**2 < rsq - _OCCLUDE_EPS for px, py, pz, rsq in own):
                continue
            isolated += 1
            if not any((x - px)**2 + (y - py)**2 + (z - pz)**2 < rsq - _OCCLUDE_EPS for px, py, pz, rsq in other):
                combined += 1
        iso_counts.append(isolated)
        comp_counts.append(combined)
        if progress and (i % 8 == 0 or i == n_atoms - 1):
            progress(round(100 * (i + 1) / n_atoms), '计算溶剂可及表面 {}/{}'.format(i + 1, n_atoms))
    return iso_counts, comp_counts


def _build_csr(np, u_i, u_j, u_d2, n_atoms):
    """Build distance-sorted CSR neighbor arrays from undirected edges."""
    if len(u_i) == 0:
        empty_i32 = np.empty(0, dtype=np.int32)
        zeros = np.zeros(n_atoms, dtype=np.int32)
        return zeros, zeros, empty_i32
    src = np.concatenate([u_i, u_j])
    dst = np.concatenate([u_j, u_i])
    d2 = np.concatenate([u_d2, u_d2])
    perm = np.lexsort((d2, src))
    src = src[perm]
    dst = dst[perm]
    counts = np.bincount(src, minlength=n_atoms).astype(np.int32)
    starts = (np.cumsum(counts) - counts).astype(np.int32)
    return starts, counts, dst


def _filter_tail_points(np, sa, sx, sy, sz, starts, counts, nbr_j,
                        cx, cy, cz, rsq_arr, n_atoms, lo_start, cancel,
                        collect_surviving=False):
    """Test surviving sample points against neighbors starting at *lo_start*."""
    survived = np.zeros(n_atoms, dtype=np.int64)
    surv_a, surv_x, surv_y, surv_z = [], [], [], []
    n_pts_tot = len(sa)
    for p0 in range(0, n_pts_tot, _TAIL_CHUNK_POINTS):
        _check_cancel(cancel)
        p1 = min(p0 + _TAIL_CHUNK_POINTS, n_pts_tot)
        ca, cxp, cyp, czp = sa[p0:p1], sx[p0:p1], sy[p0:p1], sz[p0:p1]
        cur_lo = lo_start
        step_i = 0
        while len(ca) > 0:
            rem = counts[ca] - cur_lo
            done = rem <= 0
            if done.any():
                da = ca[done]
                survived += np.bincount(da, minlength=n_atoms)
                if collect_surviving:
                    surv_a.append(da)
                    surv_x.append(cxp[done])
                    surv_y.append(cyp[done])
                    surv_z.append(czp[done])
                keep = ~done
                ca, cxp, cyp, czp, rem = ca[keep], cxp[keep], cyp[keep], czp[keep], rem[keep]
                if len(ca) == 0:
                    break
            step = _TAIL_STEPS[min(step_i, len(_TAIL_STEPS) - 1)]
            step_i += 1
            w = min(step, int(rem.max()))
            offs = np.arange(w, dtype=np.int32)
            valid = offs[None, :] < rem[:, None]
            raw_idx = (starts[ca] + cur_lo)[:, None] + offs[None, :]
            j = nbr_j[np.where(valid, raw_idx, 0)]
            dxs = cxp[:, None] - cx[j]
            dys = cyp[:, None] - cy[j]
            dzs = czp[:, None] - cz[j]
            # Explicit left-to-right sum matches stdlib reduction order.
            d2 = (dxs**2 + dys**2) + dzs**2
            occ = ((d2 < (rsq_arr[j] - _OCCLUDE_EPS)) & valid).any(axis=1)
            if occ.any():
                keep = ~occ
                ca, cxp, cyp, czp = ca[keep], cxp[keep], cyp[keep], czp[keep]
            cur_lo += w
    if not collect_surviving:
        return survived
    if surv_a:
        return (survived, np.concatenate(surv_a), np.concatenate(surv_x),
                np.concatenate(surv_y), np.concatenate(surv_z))
    empty_i32 = np.empty(0, dtype=np.int32)
    empty_f64 = np.empty(0, dtype=np.float64)
    return survived, empty_i32, empty_f64, empty_f64, empty_f64


def _occlude_numpy(np, coords, radii, sides, points, progress, cancel):
    """Vectorized cell-list + two-stage Shrake-Rupley visibility counts.

    Returns ``None`` if coordinates exceed safe 20-bit cell-key bounds so the
    caller can fall back to the pure-Python path.
    """
    _check_cancel(cancel)
    n_atoms = len(coords)
    coords_arr = np.array(coords, dtype=np.float64)
    if not np.isfinite(coords_arr).all():
        return None
    cell_size = max(radii) * 2.
    cell_floats = np.floor(coords_arr / cell_size)
    if float(np.abs(cell_floats).max()) >= float(1 << 50):
        return None
    cell_coords = cell_floats.astype(np.int64)
    cell_min = cell_coords.min(axis=0)
    if ((cell_coords.max(axis=0) - cell_min) >= (1 << 20) - 2).any():
        return None

    tracker = _ProgressTracker(progress, n_atoms)
    cx = np.ascontiguousarray(coords_arr[:, 0])
    cy = np.ascontiguousarray(coords_arr[:, 1])
    cz = np.ascontiguousarray(coords_arr[:, 2])
    radii_arr = np.array(radii, dtype=np.float64)
    rsq_arr = np.array([r**2 for r in radii], dtype=np.float64)
    side_b = np.array([s == 'B' for s in sides], dtype=bool)
    pts = np.array(points, dtype=np.float64)
    ux = np.ascontiguousarray(pts[:, 0])
    uy = np.ascontiguousarray(pts[:, 1])
    uz = np.ascontiguousarray(pts[:, 2])
    n_pts = len(pts)

    u = cell_coords - cell_min + 1
    keys = (u[:, 0] << 40) | (u[:, 1] << 20) | u[:, 2]
    order = np.argsort(keys, kind='mergesort').astype(np.int32)
    sorted_keys = keys[order]
    uniq_keys, cell_starts, cell_counts = np.unique(
        sorted_keys, return_index=True, return_counts=True
    )
    cell_starts = cell_starts.astype(np.int32)
    cell_counts = cell_counts.astype(np.int32)
    n_cells = len(uniq_keys)

    half_offsets = np.array(
        [(dx << 40) + (dy << 20) + dz
         for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)
         if (dx, dy, dz) > (0, 0, 0)],
        dtype=np.int64,
    )
    q_c = uniq_keys[:, None] + half_offsets[None, :]
    pos_c = np.searchsorted(uniq_keys, q_c)
    valid_c = (pos_c < n_cells) & (uniq_keys[np.minimum(pos_c, n_cells - 1)] == q_c)
    c1_off = np.nonzero(valid_c)[0].astype(np.int32)
    c2_off = pos_c[valid_c].astype(np.int32)

    all_c1 = np.concatenate([np.arange(n_cells, dtype=np.int32), c1_off])
    all_c2 = np.concatenate([np.arange(n_cells, dtype=np.int32), c2_off])
    is_self = np.zeros(len(all_c1), dtype=bool)
    is_self[:n_cells] = True

    src_list, dst_list, d2_list = [], [], []
    pair_est = cell_counts[all_c1].astype(np.int64) * cell_counts[all_c2].astype(np.int64)
    n_cp = len(all_c1)
    cp_start = 0
    while cp_start < n_cp:
        _check_cancel(cancel)
        cum_est = np.cumsum(pair_est[cp_start:])
        cut = int(np.searchsorted(cum_est, _CELL_PAIR_BUDGET, side='right'))
        cp_end = min(n_cp, cp_start + max(1, cut))
        cc1, cc2, sf = all_c1[cp_start:cp_end], all_c2[cp_start:cp_end], is_self[cp_start:cp_end]
        n1, n2, s1, s2 = cell_counts[cc1], cell_counts[cc2], cell_starts[cc1], cell_starts[cc2]
        tot_pairs = n1 * n2
        sum_tot = int(tot_pairs.sum())
        if sum_tot > 0:
            cp_idx = np.repeat(np.arange(len(cc1), dtype=np.int32), tot_pairs)
            cum_t = np.cumsum(tot_pairs, dtype=np.int32)
            flat_off = np.arange(sum_tot, dtype=np.int32) - np.repeat(cum_t - tot_pairs, tot_pairs)
            n2_rep = n2[cp_idx]
            loc1 = flat_off // n2_rep
            loc2 = flat_off - loc1 * n2_rep
            keep_half = (~sf[cp_idx]) | (loc1 < loc2)
            kh_cp = cp_idx[keep_half]
            pi = order[s1[kh_cp] + loc1[keep_half]]
            pj = order[s2[kh_cp] + loc2[keep_half]]
            dx = cx[pj] - cx[pi]
            mx = np.abs(dx) < cell_size
            pi, pj, dx = pi[mx], pj[mx], dx[mx]
            dy = cy[pj] - cy[pi]
            my = np.abs(dy) < cell_size
            pi, pj, dx, dy = pi[my], pj[my], dx[my], dy[my]
            dz = cz[pj] - cz[pi]
            mz = np.abs(dz) < cell_size
            pi, pj, dx, dy, dz = pi[mz], pj[mz], dx[mz], dy[mz], dz[mz]
            d2 = (dx**2 + dy**2) + dz**2
            if (d2 < 1.e-15).any():
                near = d2 < 1.e-15
                for idx_i, idx_j in zip(pi[near].tolist(), pj[near].tolist()):
                    x1, y1, z1 = coords[idx_i]
                    x2, y2, z2 = coords[idx_j]
                    if ((x2 - x1)**2 + (y2 - y1)**2) + (z2 - z1)**2 < 1.e-16 and abs(radii[idx_i] - radii[idx_j]) < 1.e-8:
                        _raise_duplicate()
            # Slightly widen candidate cutoff so exact boundary spheres are retained.
            keep = d2 < ((radii_arr[pi] + radii_arr[pj])**2 + 1.e-12)
            src_list.append(pi[keep])
            dst_list.append(pj[keep])
            d2_list.append(d2[keep])
        cp_start = cp_end
        tracker.report(round(15 * cp_end / n_cp), 0)

    u_i = np.concatenate(src_list) if src_list else np.empty(0, dtype=np.int32)
    u_j = np.concatenate(dst_list) if dst_list else np.empty(0, dtype=np.int32)
    u_d2 = np.concatenate(d2_list) if d2_list else np.empty(0, dtype=np.float64)

    same = side_b[u_i] == side_b[u_j]
    own_starts, own_counts, own_j = _build_csr(np, u_i[same], u_j[same], u_d2[same], n_atoms)
    oth_starts, oth_counts, oth_j = _build_csr(np, u_i[~same], u_j[~same], u_d2[~same], n_atoms)

    k1 = _STAGE1_K
    batch_size = min(_BATCH_ATOMS, n_atoms)
    buf_acc = np.empty((batch_size, n_pts, k1), dtype=np.float64)
    buf_tmp = np.empty((batch_size, n_pts, k1), dtype=np.float64)
    buf_occ = np.empty((batch_size, n_pts, k1), dtype=bool)
    buf_surv = np.empty((batch_size, n_pts), dtype=bool)

    sa_list, sx_list, sy_list, sz_list = [], [], [], []
    for start in range(0, n_atoms, batch_size):
        _check_cancel(cancel)
        end = min(start + batch_size, n_atoms)
        bsz = end - start
        x = cx[start:end, None] + radii_arr[start:end, None] * ux[None, :]
        y = cy[start:end, None] + radii_arr[start:end, None] * uy[None, :]
        z = cz[start:end, None] + radii_arr[start:end, None] * uz[None, :]
        b_cnts = own_counts[start:end]
        b_starts = own_starts[start:end]
        surv = buf_surv[:bsz]
        if (b_cnts > 0).any():
            px1 = np.full((bsz, k1), 1.e100, dtype=np.float64)
            py1 = np.full((bsz, k1), 1.e100, dtype=np.float64)
            pz1 = np.full((bsz, k1), 1.e100, dtype=np.float64)
            rsq1 = np.full((bsz, k1), -1., dtype=np.float64)
            c_clip = np.minimum(b_cnts, k1)
            tot1 = int(c_clip.sum())
            b_rep = np.repeat(np.arange(bsz, dtype=np.int32), c_clip)
            cum1 = np.cumsum(c_clip, dtype=np.int32)
            r_rep = np.arange(tot1, dtype=np.int32) - np.repeat(cum1 - c_clip, c_clip)
            j1 = own_j[np.repeat(b_starts, c_clip) + r_rep]
            px1[b_rep, r_rep] = cx[j1]
            py1[b_rep, r_rep] = cy[j1]
            pz1[b_rep, r_rep] = cz[j1]
            rsq1[b_rep, r_rep] = rsq_arr[j1]
            acc, tmp, occ = buf_acc[:bsz], buf_tmp[:bsz], buf_occ[:bsz]
            np.subtract(x[:, :, None], px1[:, None, :], out=acc)
            np.square(acc, out=acc)
            np.subtract(y[:, :, None], py1[:, None, :], out=tmp)
            np.square(tmp, out=tmp)
            np.add(acc, tmp, out=acc)
            np.subtract(z[:, :, None], pz1[:, None, :], out=tmp)
            np.square(tmp, out=tmp)
            np.add(acc, tmp, out=acc)
            np.less(acc, rsq1[:, None, :] - _OCCLUDE_EPS, out=occ)
            np.any(occ, axis=2, out=surv)
            np.logical_not(surv, out=surv)
        else:
            surv.fill(True)
        sb, ss = np.nonzero(surv)
        if len(sb) > 0:
            sa_list.append((sb + start).astype(np.int32))
            sx_list.append(x[sb, ss])
            sy_list.append(y[sb, ss])
            sz_list.append(z[sb, ss])
        tracker.report(15 + round(45 * end / n_atoms), end)

    isolated_all = np.zeros(n_atoms, dtype=np.int64)
    combined_all = np.zeros(n_atoms, dtype=np.int64)
    if sa_list:
        sa = np.concatenate(sa_list)
        sx = np.concatenate(sx_list)
        sy = np.concatenate(sy_list)
        sz = np.concatenate(sz_list)
        isolated_all, sa_iso, sx_iso, sy_iso, sz_iso = _filter_tail_points(
            np, sa, sx, sy, sz, own_starts, own_counts, own_j,
            cx, cy, cz, rsq_arr, n_atoms, k1, cancel, collect_surviving=True,
        )
        tracker.report(85, n_atoms)
        if len(sa_iso) > 0:
            has_o = oth_counts[sa_iso] > 0
            no_o = ~has_o
            if no_o.any():
                combined_all += np.bincount(sa_iso[no_o], minlength=n_atoms)
            if has_o.any():
                combined_all += _filter_tail_points(
                    np, sa_iso[has_o], sx_iso[has_o], sy_iso[has_o], sz_iso[has_o],
                    oth_starts, oth_counts, oth_j, cx, cy, cz, rsq_arr, n_atoms, 0, cancel,
                )
    tracker.report(95, n_atoms)
    return isolated_all.tolist(), combined_all.tolist()


def compute_interface_area(structure, settings=None, probe_radius=1.4, samples=240,
                           progress=None, cancel=None):
    """Return JSON-safe per-atom/residue areas without mutating input atoms.

    The exact same sampled point is used for isolated and complex visibility,
    ensuring each atom's buried area is non-negative even at low resolution.
    Total buried SASA = delta_A + delta_B. Mean interface area = total / 2.
    These are geometric descriptors, not interaction energies.
    """
    probe = float(probe_radius)
    if not math.isfinite(probe) or not .1 <= probe <= 5.:
        raise ValueError('探针半径须为 0.1–5.0 Å。')
    points = sphere_points(samples)
    params = _parameters(settings)
    warnings = []
    a, b = set(structure['ids_a']), set(structure['ids_b'])
    if a & b:
        raise ValueError('界面面积计算的 A/B 原子不能重叠。')
    prepared, _ = _prepare(structure['atoms'], structure.get('bonds', []), a, b,
                           warnings, params['occupancy_policy'],
                           {tuple(s) for s in structure.get('nonzero_scopes', [])})
    counts = {}
    for side, ids in (('A', a), ('B', b)):
        counts[side] = {}
        eligible = _selected_endpoints(ids, prepared, counts[side])
        if side == 'A':
            a = eligible
        else:
            b = eligible
    if not a or not b:
        raise ValueError('两侧均需至少一个符合原分析过滤策略的重原子。')
    cross_bonds = sum((i in a and j in b) or (i in b and j in a)
                      for i, j, _order in structure.get('bonds', []))
    if cross_bonds:
        warnings.append('A/B 之间存在 {} 条输入化学键；面积描述选区的几何分界，不代表两个独立分子的结合界面。'.format(cross_bonds))
    atoms = [prepared[i] for i in sorted(a | b)]
    sides = ['A' if atom['id'] in a else 'B' for atom in atoms]
    radii = [RADII[atom['elem']] + probe for atom in atoms]
    coords = [atom['coord'] for atom in atoms]

    np = _numpy()
    counts_pair = None
    used_numpy = False
    if np is not None:
        counts_pair = _occlude_numpy(np, coords, radii, sides, points, progress, cancel)
        used_numpy = counts_pair is not None
    if counts_pair is None:
        counts_pair = _occlude_stdlib(coords, radii, sides, points, progress, cancel)
    iso_counts, comp_counts = counts_pair

    n_pts = len(points)
    four_pi = 4. * math.pi
    result_atoms, residues = [], {}
    for i, atom in enumerate(atoms):
        if used_numpy and i & 255 == 0:
            _check_cancel(cancel)
        r = radii[i]
        factor = four_pi * r * r / n_pts
        isolated = iso_counts[i]
        combined = comp_counts[i]
        iso, comp, buried = isolated * factor, combined * factor, (isolated - combined) * factor
        rk = residue_key(atom)
        rk_list = list(rk)
        row = dict(id=atom['id'], side=sides[i], residue=rk_list,
                   isolated_sasa=iso, complex_sasa=comp, buried_sasa=buried)
        result_atoms.append(row)
        key = (sides[i], rk)
        group = residues.setdefault(key, dict(side=sides[i], residue=list(rk),
                            isolated_sasa=0., complex_sasa=0., buried_sasa=0., atom_ids=[]))
        for name in ('isolated_sasa', 'complex_sasa', 'buried_sasa'):
            group[name] += row[name]
        group['atom_ids'].append(atom['id'])
    if used_numpy and progress is not None:
        progress(100, '计算溶剂可及表面 {}/{}'.format(len(atoms), len(atoms)))

    totals = {side: {field: sum(r[field] for r in result_atoms if r['side'] == side)
                    for field in ('isolated_sasa', 'complex_sasa', 'buried_sasa')} for side in ('A', 'B')}
    total_buried = totals['A']['buried_sasa'] + totals['B']['buried_sasa']
    return dict(schema_version=1, method='Shrake-Rupley / Fibonacci sphere', units='Angstrom^2',
                probe_radius=probe, samples_per_atom=n_pts, radii=dict(RADII),
                occupancy_policy=params['occupancy_policy'], atom_counts={'A': len(a), 'B': len(b)},
                cross_target_covalent_bonds=cross_bonds,
                area_definition='total_buried_sasa=delta_A+delta_B; mean_interface_area=total_buried_sasa/2',
                total_buried_sasa=total_buried, mean_interface_area=total_buried / 2.,
                totals=totals, residues=sorted(residues.values(), key=lambda r: (r['side'], r['residue'])),
                atoms=result_atoms, warnings=warnings,
                interpretation='基于当前冻结坐标的几何面积；不是结合能或亲和力。')


def export_interface_area(result, path):
    path = Path(path)
    if path.suffix.lower() == '.json':
        with atomic_text(path) as handle:
            json.dump(result, handle, ensure_ascii=False, indent=2, allow_nan=False)
        return
    with atomic_text(path, 'utf-8-sig') as handle:
        writer = csv.writer(handle)
        writer.writerow(['side', 'object', 'segment', 'chain', 'position', 'residue',
                         'isolated_SASA_A2', 'complex_SASA_A2', 'buried_SASA_A2', 'probe_A', 'samples'])
        for row in result['residues']:
            writer.writerow([row['side'], *row['residue'], row['isolated_sasa'], row['complex_sasa'],
                             row['buried_sasa'], result['probe_radius'], result['samples_per_atom']])
