"""Worker-local reuse of invariant chemistry across exact MD frame snapshots.

No PyMOL objects, coordinates, externally supplied hashes, or scientific
results are used as proof of topology. Every call compares a detached snapshot
of all non-coordinate input fields, selections, bonds, settings and scopes.
Only the chemical plan is reused; geometry and its warnings remain per-frame.
"""

from collections import defaultdict
from contextlib import contextmanager
from itertools import product
import math
from types import MappingProxyType

from . import engine
from .coordinate_block import _ROW, _numpy
from .trajectory_data import SealedAtoms, sealed_input, sealed_prepared


_SCALARS = {str, int, float, bool, bytes, type(None)}
_MISSING = object()


def _plain(value):
    """Unknown mutable/custom objects cannot provide a reusable snapshot."""
    kind = type(value)
    if kind in _SCALARS:
        return True
    if kind is dict:
        return all(_plain(key) and _plain(item) for key, item in value.items())
    if kind in (list, tuple, set, frozenset):
        return all(_plain(item) for item in value)
    return False


def _same(value, saved):
    """Exact type-aware equality with an immutable-scalar identity fast path."""
    if type(value) is not type(saved):
        return False
    if type(value) in _SCALARS:
        return value is saved or value == saved
    if isinstance(value, dict):
        return (len(value) == len(saved)
                and all(_same(key, previous_key) and _same(item, previous_item)
                        for (key, item), (previous_key, previous_item)
                        in zip(value.items(), saved.items())))
    if isinstance(value, (list, tuple)):
        return (len(value) == len(saved)
                and all(left is right or _same(left, right) for left, right in zip(value, saved)))
    if isinstance(value, (set, frozenset)):
        # Selections are normally strings; sorting is deterministic and retains
        # value types, unlike Python set equality (which equates True and 1).
        try:
            return len(value) == len(saved) and _same(sorted(value), sorted(saved))
        except TypeError:
            # Heterogeneous optional metadata need not be orderable. Rebuild
            # rather than turning an otherwise valid frame into an error.
            return False
    return False


class _Inputs:
    def __init__(self, atoms, bonds, a, b, parameters, nonzero_scopes):
        from copy import deepcopy
        self.atoms = []
        self.cacheable = True
        for n, raw in enumerate(atoms):
            if n % 256 == 0:
                engine._check_cancel()
            metadata = {key: value for key, value in raw.items() if key != 'coord'}
            if not _plain(metadata):
                self.cacheable = False
                return
            self.atoms.append(deepcopy(metadata))
        if not all(_plain(value) for value in (bonds, a, b, parameters, nonzero_scopes)):
            self.cacheable = False
            return
        self.bonds = deepcopy(bonds)
        self.a, self.b = deepcopy(a), deepcopy(b)
        self.parameters = deepcopy(parameters)
        self.scopes = deepcopy(nonzero_scopes)

    def matches(self, atoms, bonds, a, b, parameters, nonzero_scopes):
        if (not self.cacheable or len(atoms) != len(self.atoms) or not _same(bonds, self.bonds)
                or not _same(a, self.a) or not _same(b, self.b)
                or not _same(parameters, self.parameters) or not _same(nonzero_scopes, self.scopes)):
            return False
        scalars = _SCALARS
        missing = _MISSING
        for n, (raw, saved) in enumerate(zip(atoms, self.atoms)):
            if n & 255 == 0:
                engine._check_cancel()
            if len(raw) != len(saved) + 1 or 'coord' not in raw:
                return False
            raw_get = raw.get
            for key, previous in saved.items():
                current = raw_get(key, missing)
                if current is previous:
                    continue
                t_cur = type(current)
                if t_cur is not type(previous):
                    return False
                if t_cur in scalars:
                    if current != previous:
                        return False
                elif not _same(current, previous):
                    return False
        return True


def _coordinates(atoms, templates=None):
    """Validate all atoms, including filtered atoms, as ordinary _prepare does."""
    result = {} if templates is not None else None
    isfinite = math.isfinite
    for n, raw in enumerate(atoms):
        if n & 255 == 0:
            engine._check_cancel()
        c = raw['coord']
        if len(c) != 3:
            raise ValueError('原子坐标无效：' + str(raw['id']))
        cx, cy, cz = float(c[0]), float(c[1]), float(c[2])
        if not (isfinite(cx) and isfinite(cy) and isfinite(cz)):
            raise ValueError('原子坐标无效：' + str(raw['id']))
        if templates is not None:
            aid = raw['id']
            if aid in templates:
                result[aid] = dict(templates[aid], coord=(cx, cy, cz))
    return result


class _SealedFastPlan:
    """Pre-indexed invariant topology for zero-dict per-frame geometry scoring."""
    __slots__ = (
        'positions', 'ord_a', 'ord_b', 'idx_a', 'idx_b', 'water_ids', 'idx_w',
        'water_h', 'polar_a', 'polar_b', 'idx_pa', 'idx_pb', 'res_labels',
        'proxies', 'charge_a_specs', 'charge_b_specs', 'metals_a_pts',
        'metals_b_pts', 'donors_a_pts', 'donors_b_pts', 'covalent_pairs',
        'np_idx_a', 'np_idx_b', 'np_idx_w', 'np_idx_pa', 'np_idx_pb',
    )

    def __init__(self, topology, plan):
        positions = topology.positions
        atoms_plan = plan['atoms']
        graph = plan['graph']
        reskeys = plan['reskeys']
        ord_a = plan['ordered_a']
        ord_b = plan['ordered_b']
        water_ids = plan['water_ids']
        roles = plan['roles']
        polar_a = tuple(aid for aid in ord_a if roles[aid][0] or roles[aid][1])
        polar_b = tuple(aid for aid in ord_b if roles[aid][0] or roles[aid][1])

        self.positions = positions
        self.ord_a, self.ord_b = ord_a, ord_b
        self.idx_a = tuple(positions[aid] for aid in ord_a)
        self.idx_b = tuple(positions[aid] for aid in ord_b)
        self.water_ids = water_ids
        self.idx_w = tuple(positions[aid] for aid in water_ids)
        self.water_h = {
            w: tuple(h for h in graph[w] if atoms_plan[h]['elem'] in engine._H and reskeys[h] == reskeys[w])
            for w in water_ids
        }
        self.polar_a, self.polar_b = polar_a, polar_b
        self.idx_pa = tuple(positions[aid] for aid in polar_a)
        self.idx_pb = tuple(positions[aid] for aid in polar_b)
        self.res_labels = {aid: engine._label(rk) for aid, rk in reskeys.items()}
        self.proxies = {aid: MappingProxyType({k: v for k, v in atom.items() if k != 'coord'})
                        for aid, atom in atoms_plan.items()}
        self.charge_a_specs = tuple((list(ids), sign, tuple(positions[aid] for aid in ids), note)
                                    for ids, sign, note in plan['charge_a'])
        self.charge_b_specs = tuple((list(ids), sign, tuple(positions[aid] for aid in ids), note)
                                    for ids, sign, note in plan['charge_b'])
        self.metals_a_pts = tuple((m, positions[m]) for m in sorted(plan['metals_a']))
        self.metals_b_pts = tuple((m, positions[m]) for m in sorted(plan['metals_b']))
        self.donors_a_pts = tuple((d, positions[d]) for d in sorted(plan['metal_donors_a']))
        self.donors_b_pts = tuple((d, positions[d]) for d in sorted(plan['metal_donors_b']))
        b_set = plan['b']
        self.covalent_pairs = tuple(
            (i, j, order, atoms_plan[i]['elem'] == 'S' and atoms_plan[j]['elem'] == 'S')
            for i in ord_a for j, order in graph[i].items() if j in b_set
        )
        self.np_idx_a = self.np_idx_b = self.np_idx_w = self.np_idx_pa = self.np_idx_pb = None

    def numpy_indices(self, np):
        if self.np_idx_a is None:
            self.np_idx_a = np.asarray(self.idx_a, dtype=np.intp)
            self.np_idx_b = np.asarray(self.idx_b, dtype=np.intp)
            self.np_idx_w = np.asarray(self.idx_w, dtype=np.intp)
            self.np_idx_pa = np.asarray(self.idx_pa, dtype=np.intp)
            self.np_idx_pb = np.asarray(self.idx_pb, dtype=np.intp)
        return self.np_idx_a, self.np_idx_b, self.np_idx_w, self.np_idx_pa, self.np_idx_pb


class _FrameAtomsView:
    """Lazy coordinate/metadata view over one immutable frame without cloning all atoms."""
    __slots__ = ('_templates', '_positions', '_coords', '_packed', '_coord_cache', '_row_cache')

    def __init__(self, templates, positions, coords):
        self._templates = templates
        self._positions = positions
        self._coords = coords
        self._packed = getattr(coords, 'packed', None)
        self._coord_cache = {}
        self._row_cache = {}

    def coordinate(self, aid):
        cached = self._coord_cache.get(aid)
        if cached is not None:
            return cached
        pos = self._positions[aid]
        if self._packed is not None:
            pt = _ROW.unpack_from(self._packed, pos * _ROW.size)
        else:
            pt = self._coords[pos]
        self._coord_cache[aid] = pt
        return pt

    def __getitem__(self, aid):
        row = self._row_cache.get(aid)
        if row is not None:
            return row
        row = dict(self._templates[aid])
        row['coord'] = self.coordinate(aid)
        self._row_cache[aid] = row
        return row


def _numpy_cube_pairs(np, pts_array, idx_first, ids_first, idx_second, ids_second,
                      cutoff, coord_fn, cancel=None):
    """Conservative axis-cube NumPy prefilter + exact float64 math.dist recheck."""
    n1, n2 = len(ids_first), len(ids_second)
    if not n1 or not n2:
        if cancel is not None and cancel():
            raise engine.AnalysisCancelled('分析已取消。')
        return
    reverse = n1 > n2
    if reverse:
        idx_q, ids_q, idx_t, ids_t = idx_second, ids_second, idx_first, ids_first
    else:
        idx_q, ids_q, idx_t, ids_t = idx_first, ids_first, idx_second, ids_second
    nq, nt = len(ids_q), len(ids_t)
    q_pts = pts_array[idx_q]
    t_pts = pts_array[idx_t]
    limit = math.nextafter(cutoff, math.inf)
    dist = math.dist
    scanned = 0
    # Process queries in small blocks so scratch boolean masks remain <= ~256 KB.
    q_block = 32 if nt > 2048 else 64
    with np.errstate(over='ignore', invalid='ignore', under='ignore'):
        for q0 in range(0, nq, q_block):
            if cancel is not None and cancel():
                raise engine.AnalysisCancelled('分析已取消。')
            q1 = min(nq, q0 + q_block)
            qb = q_pts[q0:q1]
            for t0 in range(0, nt, 4096):
                if cancel is not None and cancel():
                    raise engine.AnalysisCancelled('分析已取消。')
                t1 = min(nt, t0 + 4096)
                tb = t_pts[t0:t1]
                mask = np.abs(qb[:, 0, None] - tb[None, :, 0]) <= limit
                mask &= np.abs(qb[:, 1, None] - tb[None, :, 1]) <= limit
                mask &= np.abs(qb[:, 2, None] - tb[None, :, 2]) <= limit
                hits_q, hits_t = np.nonzero(mask)
                for hq, ht in zip(hits_q.tolist(), hits_t.tolist()):
                    scanned += 1
                    if cancel is not None and (scanned & 255) == 0 and cancel():
                        raise engine.AnalysisCancelled('分析已取消。')
                    qid = ids_q[q0 + hq]
                    tid = ids_t[t0 + ht]
                    d = dist(coord_fn(qid), coord_fn(tid))
                    if d <= cutoff:
                        yield (tid, qid, d) if reverse else (qid, tid, d)


def _grid_pairs(points_a, points_b, cutoff, cancel=None):
    from .spatial import _grid
    yield from _grid(points_a, points_b, cutoff, check_cancel=cancel)


def compute_sealed_frame(payload, chemistry, *, cancel=None):
    """Exact geometry & chemistry scoring for one immutable SealedAtoms frame.

    Uses optional NumPy axis-cube candidate prefiltering (with pure-stdlib
    _grid fallback when NumPy is unavailable) and ligand-first water bridge
    filtering while rechecking every distance and angle with exact scalar math.
    """
    p = engine._parameters(payload.get('settings'))
    a, b = set(payload['ids_a']), set(payload['ids_b'])
    if not a or not b:
        raise ValueError('A、B 两个选择都必须包含原子。')
    if a & b:
        raise ValueError('A、B 选择包含重叠原子，请使用互不重叠的选择。')

    token = engine._CONTROL.set([None, cancel, -1, None])
    try:
        plan, _ = chemistry.prepare(payload['atoms'], payload['bonds'], a, b, p,
                                    payload.get('nonzero_scopes'))
        fast = chemistry._sealed_fast
        if fast is None:
            return engine.analyze(payload['atoms'], payload['bonds'], payload['ids_a'],
                                  payload['ids_b'], payload.get('settings'),
                                  payload.get('nonzero_scopes'), cancel=cancel)

        graph = plan['graph']
        a_set, b_set = plan['a'], plan['b']
        warnings = list(plan['warnings'])
        filter_counts = {side: dict(counts) for side, counts in plan['filter_counts'].items()}
        selected_residues, uncharged = plan['selected_residues'], plan['uncharged']
        roles, hydrophobic = plan['roles'], plan['hydrophobic']
        exclusions = plan['exclusions']
        objects, reskeys = plan['objects'], plan['reskeys']
        res_labels = fast.res_labels
        atoms_plan = plan['atoms']

        coords = payload['atoms'].coordinates
        fatoms = _FrameAtomsView(atoms_plan, fast.positions, coords)
        coord = fatoms.coordinate

        np = _numpy()
        pts_array = None
        if np is not None:
            pts_array = getattr(coords, 'array', None)
            if pts_array is None:
                pts_array = np.asarray(coords, dtype=np.float64)
            np_idx_a, np_idx_b, np_idx_w, np_idx_pa, np_idx_pb = fast.numpy_indices(np)

        def excluded(i, j):
            if objects[i] != objects[j]:
                return False
            seen = exclusions.get(i)
            if seen is None:
                seen = engine._short_paths(i, graph)
                exclusions[i] = seen
            return j in seen

        cutoff = max(p['hbond_distance'], p['hydrophobic_distance'], p['halogen_distance'])
        if np is not None:
            pair_iter = _numpy_cube_pairs(np, pts_array, np_idx_a, fast.ord_a,
                                          np_idx_b, fast.ord_b, cutoff, coord, cancel)
        else:
            first_pts = [(aid, coord(aid)) for aid in fast.ord_a]
            second_pts = [(aid, coord(aid)) for aid in fast.ord_b]
            pair_iter = _grid_pairs(first_pts, second_pts, cutoff, cancel)

        rows = []
        contacts = defaultdict(list)
        very_close = 0
        clashes = []
        hbond_d = p['hbond_distance']
        hbond_ang = p['hbond_angle']
        hydro_d = p['hydrophobic_distance']
        halo_d = p['halogen_distance']
        halo_ang = p['halogen_angle']
        halo_acc = plan.get('halogen_acceptors')

        for i, j, distance in pair_iter:
            if excluded(i, j):
                continue
            if distance < 1.5:
                very_close += 1
                clashes.append({
                    'a_id': i, 'b_id': j,
                    'a_residue': res_labels[i], 'b_residue': res_labels[j],
                    'a_atom': atoms_plan[i]['name'], 'b_atom': atoms_plan[j]['name'],
                    'a_elem': atoms_plan[i]['elem'], 'b_elem': atoms_plan[j]['elem'],
                    'distance': round(distance, 3),
                    'a_point': list(coord(i)), 'b_point': list(coord(j)),
                })
            if i in hydrophobic and j in hydrophobic and distance <= hydro_d:
                contacts[(reskeys[i], reskeys[j])].append([i, j, distance])
            if distance <= hbond_d:
                rows.extend(engine._hbonds(i, j, distance, roles, fatoms, hbond_ang))
            if distance <= halo_d:
                rows.extend(engine._halogen_bonds(i, j, distance, fatoms, graph, halo_ang, halo_acc))

        clashes.sort(key=lambda item: (item['distance'], item['a_id'], item['b_id']))
        if very_close:
            warnings.append('有 {} 对非共价重原子距离小于 1.5 Å；请检查对象叠合、键连接及异常坐标。'.format(very_close))
        for pairs in contacts.values():
            if cancel is not None and cancel():
                raise engine.AnalysisCancelled('分析已取消。')
            pairs.sort(key=lambda v: (v[2], v[0], v[1]))
            i, j, distance = pairs[0]
            rows.append(engine._row('hydrophobic', 'matched', [i], [j], fatoms, distance,
                                    '显示最近原子对；所有命中原子对保存在明细中。', pairs))

        # Salt bridges
        ga = [(ids, sign, engine._center([coord(i) for i in ids]), note)
              for ids, sign, _idxs, note in fast.charge_a_specs]
        gb = [(ids, sign, engine._center([coord(i) for i in ids]), note)
              for ids, sign, _idxs, note in fast.charge_b_specs]
        warnings.extend(plan['group_warnings'])
        if ga and gb:
            gpoints_a = [(k, g[2]) for k, g in enumerate(ga)]
            gpoints_b = [(k, g[2]) for k, g in enumerate(gb)]
            for ka, kb, distance in _grid_pairs(gpoints_a, gpoints_b, p['salt_distance'], cancel):
                ia, sa, _, na = ga[ka]
                ib, sb, _, nb = gb[kb]
                if sa == sb or any(excluded(i, j) for i in ia for j in ib):
                    continue
                pairs = [[i, j, math.dist(coord(i), coord(j))] for i in ia for j in ib]
                sign_label = {1: '正', -1: '负'}
                note = '异号基团中心距离。A（{}）{}，B（{}）{}。'.format(sign_label[sa], na, sign_label[sb], nb)
                row = engine._row('salt_bridge', 'matched', ia, ib, fatoms, distance, note, pairs)
                row.update(a_charge_sign=sa, b_charge_sign=sb)
                rows.append(row)

        # Aromatic interactions (exact per-frame ring geometry & warnings)
        from .aromatic import aromatic_interactions
        rows.extend(aromatic_interactions(fatoms, graph, a_set, b_set, ga, gb, p, excluded, warnings,
                                          ring_specs=plan['ring_specs'], pi_members=plan['pi_members']))

        # Water bridges: ligand-first filter discards >98% waters before touching receptor A
        water_ids = fast.water_ids
        if not water_ids:
            warnings.append('本次结构与指定水分子范围内没有可用的水氧坐标，无法评估单水桥。')
        else:
            from .water import _leg_options, _choose_legs
            water_d = p['water_distance']
            min_wd = engine.MIN_WATER_DISTANCE
            water_h = fast.water_h
            if np is not None:
                wb_iter = _numpy_cube_pairs(np, pts_array, np_idx_pb, fast.polar_b,
                                            np_idx_w, water_ids, water_d, coord, cancel)
            else:
                pb_pts = [(aid, coord(aid)) for aid in fast.polar_b]
                w_pts = [(aid, coord(aid)) for aid in water_ids]
                wb_iter = _grid_pairs(pb_pts, w_pts, water_d, cancel)
            side_b = defaultdict(list)
            for j, w, distance in wb_iter:
                if distance < min_wd or excluded(j, w):
                    continue
                opts = _leg_options(j, w, distance, fatoms, roles, water_h[w], hbond_ang)
                if opts:
                    side_b[w].append((j, opts))
            if side_b and fast.polar_a:
                active_w = sorted(side_b)
                if np is not None:
                    np_idx_aw = np.asarray([fast.positions[w] for w in active_w], dtype=np.intp)
                    wa_iter = _numpy_cube_pairs(np, pts_array, np_idx_pa, fast.polar_a,
                                                np_idx_aw, active_w, water_d, coord, cancel)
                else:
                    pa_pts = [(aid, coord(aid)) for aid in fast.polar_a]
                    aw_pts = [(w, coord(w)) for w in active_w]
                    wa_iter = _grid_pairs(pa_pts, aw_pts, water_d, cancel)
                side_a = defaultdict(list)
                for i, w, distance in wa_iter:
                    if distance < min_wd or excluded(i, w):
                        continue
                    opts = _leg_options(i, w, distance, fatoms, roles, water_h[w], hbond_ang)
                    if opts:
                        side_a[w].append((i, opts))
                for w in sorted(side_a.keys() & side_b.keys()):
                    if cancel is not None and cancel():
                        raise engine.AnalysisCancelled('分析已取消。')
                    origin = coord(w)
                    for i, a_options in side_a[w]:
                        x = coord(i)
                        for j, b_options in side_b[w]:
                            if excluded(i, j):
                                continue
                            y = coord(j)
                            bend = engine._angle(x, origin, y)
                            if bend is None or not p['water_min_angle'] <= bend <= p['water_max_angle']:
                                continue
                            legs, possible = _choose_legs(i, j, w, a_options, b_options, fatoms)
                            if legs is None:
                                continue
                            left, right = legs
                            matched = all(leg['status'] == 'matched' for leg in legs)
                            note = '同一水氧连接两端；主距离为两目标重原子间距，主角度为 A–Ow–B。'
                            if not matched:
                                note += '至少一段缺少供体氢坐标或供受体化学角色未定。'
                            if possible > 1:
                                note += '存在多种可行供受方向；明细给出显式角度证据优先的一种。'
                            if atoms_plan[w]['occupancy'] == 0:
                                note += '水氧所在对象占有率全零，已按自动模式使用其坐标。'
                            row = engine._row('water_bridge', 'matched' if matched else 'candidate',
                                              [i], [j], fatoms, math.dist(x, y), note, [], angle=bend)
                            row.update(water_id=w, water_point=list(origin), water_residue=res_labels[w],
                                       geometry={'water_angle': bend, 'leg_a': left, 'leg_b': right,
                                                 'possible_directions': possible})
                            rows.append(row)

        # Metal coordinations
        def metal_excluded(m, d):
            if objects[m] != objects[d]:
                return False
            if d in graph[m]:
                return False
            return excluded(m, d)

        metals_a, metals_b = plan.get('metals_a', ()), plan.get('metals_b', ())
        if fast.metals_a_pts and fast.donors_b_pts:
            m_pts = [(m, coord(m)) for m, _ in fast.metals_a_pts]
            d_pts = [(d, coord(d)) for d, _ in fast.donors_b_pts]
            for m, d, distance in _grid_pairs(m_pts, d_pts, p['metal_distance'], cancel):
                if m == d or metal_excluded(m, d):
                    continue
                note = '金属 {} 与配位原子 {} 距离 {:.2f} Å。'.format(atoms_plan[m]['elem'], atoms_plan[d]['name'], distance)
                row = engine._row('metal_coordination', 'matched', [m], [d], fatoms, distance, note, [[m, d, distance]], side='A')
                row['geometry'] = {'metal_side': 'A', 'metal_element': atoms_plan[m]['elem'], 'ligand_element': atoms_plan[d]['elem']}
                rows.append(row)
        if fast.metals_b_pts and fast.donors_a_pts:
            m_pts = [(m, coord(m)) for m, _ in fast.metals_b_pts]
            d_pts = [(d, coord(d)) for d, _ in fast.donors_a_pts]
            for m, d, distance in _grid_pairs(m_pts, d_pts, p['metal_distance'], cancel):
                if m == d or metal_excluded(m, d):
                    continue
                note = '金属 {} 与配位原子 {} 距离 {:.2f} Å。'.format(atoms_plan[m]['elem'], atoms_plan[d]['name'], distance)
                row = engine._row('metal_coordination', 'matched', [d], [m], fatoms, distance, note, [[d, m, distance]], side='B')
                row['geometry'] = {'metal_side': 'B', 'metal_element': atoms_plan[m]['elem'], 'ligand_element': atoms_plan[d]['elem']}
                rows.append(row)

        covalent_bonds = []
        for i, j, order, is_ss in fast.covalent_pairs:
            dist_v = math.dist(coord(i), coord(j))
            covalent_bonds.append({
                'a_id': i, 'b_id': j,
                'a_residue': res_labels[i], 'b_residue': res_labels[j],
                'a_atom': atoms_plan[i]['name'], 'b_atom': atoms_plan[j]['name'],
                'a_elem': atoms_plan[i]['elem'], 'b_elem': atoms_plan[j]['elem'],
                'order': order,
                'kind': '二硫键' if is_ss else '共价键',
                'distance': round(dist_v, 3),
                'a_point': list(coord(i)), 'b_point': list(coord(j)),
            })
        covalent_bonds.sort(key=lambda item: (item['distance'], item['a_id'], item['b_id']))
        rows.sort(key=lambda r: (r['a_residue'], r['b_residue'], r['type'], r['status'],
                                 r['distance'], r['a_ids'], r['b_ids'], r.get('water_id', '')))
        return {
            'interactions': rows,
            'summary': engine.summarize(rows),
            'warnings': warnings,
            'parameters': p,
            'applicability': engine._applicability(rows, selected_residues, uncharged, water_ids,
                                                   bool(metals_a or metals_b),
                                                   metals_by_side={'A': metals_a, 'B': metals_b}),
            'atom_filter': filter_counts,
            'clashes': clashes,
            'covalent_bonds': covalent_bonds,
        }
    finally:
        engine._CONTROL.reset(token)


class TrajectoryChemistryCache:
    """One bounded plan for one calculation worker, never a process-wide cache."""

    def __init__(self):
        self.clear()
        self.build_count = 0

    def clear(self):
        self._inputs = self._plan = self._topology = self._topology_selections = None
        self._sealed_topology = self._sealed_parameters = self._sealed_fast = None

    @contextmanager
    def activate(self):
        token = engine._CHEMISTRY_CACHE.set(self)
        try:
            yield self
        finally:
            engine._CHEMISTRY_CACHE.reset(token)

    def prepare(self, atoms, bonds, a, b, parameters, nonzero_scopes):
        topology = sealed_input(atoms, bonds, a, b, nonzero_scopes)
        if topology is not None:
            if self._sealed_topology is not topology or not _same(parameters, self._sealed_parameters):
                plan = engine._chemical_plan(atoms, bonds, a, b, parameters, nonzero_scopes)
                self._inputs = self._topology = self._topology_selections = None
                self._sealed_topology, self._sealed_parameters = topology, dict(parameters)
                plan['indices_a'] = tuple(topology.positions[aid] for aid in plan['ordered_a'])
                plan['indices_b'] = tuple(topology.positions[aid] for aid in plan['ordered_b'])
                self._plan = plan
                self._sealed_fast = _SealedFastPlan(topology, plan)
                self.build_count += 1
                return plan, plan['atoms']
            return self._plan, atoms.positioned(self._plan['atoms'])
        if self._inputs is None or not self._inputs.matches(atoms, bonds, a, b, parameters, nonzero_scopes):
            plan = engine._chemical_plan(atoms, bonds, a, b, parameters, nonzero_scopes)
            fingerprint = _Inputs(atoms, bonds, a, b, parameters, nonzero_scopes)
            # Commit only after the complete chemical preparation succeeds.
            self._inputs, self._plan, self._topology = fingerprint, plan, None
            self._topology_selections = None
            self._sealed_topology = self._sealed_parameters = self._sealed_fast = None
            self.build_count += 1
            return plan, plan['atoms']
        return self._plan, _coordinates(atoms, self._plan['atoms'])

    def topology_signature(self, prepared, parameters=None):
        """Use the exact legacy topology signature after validating the inputs.

        This is a method on an internal worker object, not a field accepted
        from imported records. Rechecking metadata also makes standalone or
        interveningly mutated captures take the ordinary validation path.
        """
        from .ensemble import topology_signature
        parameters = engine._parameters(parameters)
        topology = sealed_prepared(prepared)
        if topology is not None and topology is self._sealed_topology and _same(parameters, self._sealed_parameters):
            if self._topology is None:
                self._topology = topology_signature(prepared, parameters)
            return self._topology
        if self._inputs is None or not self._inputs.matches(
                prepared['atoms'], prepared.get('bonds', []),
                set(prepared['ids_a']), set(prepared['ids_b']), parameters,
                prepared.get('nonzero_scopes')):
            return topology_signature(prepared, parameters)
        selections = (sorted(prepared['ids_a']), sorted(prepared['ids_b']))
        if self._topology is None or not _same(selections, self._topology_selections):
            from copy import deepcopy
            self._topology = topology_signature(prepared, parameters)
            self._topology_selections = deepcopy(selections)
        else:
            _coordinates(prepared['atoms'])
        return self._topology


class ReceptorPlanCache:
    """Session-local cache reusing receptor A chemical perception across ligands.

    Only activates when receptor A and ligand B occupy disjoint objects with no
    cross-selection covalent bonds; same-object selections fall back to full
    ``_chemical_plan`` so alternate conformers, occupancy scopes, and warnings
    stay exact.
    """

    def __init__(self):
        self.clear()
        self.build_count = 0

    def clear(self):
        self._key = None
        self._rec = None

    @contextmanager
    def activate(self):
        token = engine._CHEMISTRY_CACHE.set(self)
        try:
            yield self
        finally:
            engine._CHEMISTRY_CACHE.reset(token)

    def prepare(self, atoms, bonds, a, b, parameters, nonzero_scopes):
        plan = self.prepare_pair(atoms, bonds, a, b, parameters, nonzero_scopes)
        return plan, plan['atoms']

    def _receptor_key(self, rec_atoms, rec_bonds, ids_a, nonzero_scopes, p):
        return (
            len(rec_atoms),
            tuple(sorted(ids_a)),
            tuple(sorted(nonzero_scopes or ())),
            tuple(sorted(p.items())),
            tuple((a['id'], a.get('object'), a.get('segi'), a.get('chain'), a.get('resi'),
                   a.get('resn'), a.get('name'), a.get('elem'), a.get('alt'),
                   tuple(a['coord']), a.get('formal_charge'), a.get('occupancy'),
                   a.get('is_protein'), a.get('bridge_water'), a.get('water_scope_selected'),
                   a.get('donor'), a.get('acceptor')) for a in rec_atoms),
            tuple((u, v, o) for u, v, o in rec_bonds),
        )

    def prepare_pair(self, atoms, bonds, ids_a, ids_b, p, nonzero_scopes):
        a, b = set(ids_a), set(ids_b)
        b_objs = {raw['object'] for raw in atoms if raw['id'] in b}
        rec_atoms = [raw for raw in atoms if raw['id'] not in b and raw.get('object') not in b_objs]
        rec_ids = {raw['id'] for raw in rec_atoms}
        if not rec_ids.issuperset(a):
            return engine._chemical_plan(atoms, bonds, a, b, p, nonzero_scopes)
        lig_atoms = [raw for raw in atoms if raw['id'] not in rec_ids]
        lig_ids = {raw['id'] for raw in lig_atoms}
        rec_bonds = []
        lig_bonds = []
        for u, v, o in bonds:
            if u in rec_ids and v in rec_ids:
                rec_bonds.append((u, v, o))
            elif u in lig_ids and v in lig_ids:
                lig_bonds.append((u, v, o))
            else:
                return engine._chemical_plan(atoms, bonds, a, b, p, nonzero_scopes)

        # Normalize receptor scopes alone vs full scopes
        rec_scopes = {tuple(s) for s in (nonzero_scopes or ()) if s and s[0] not in b_objs}
        key = self._receptor_key(rec_atoms, rec_bonds, a, rec_scopes, p)
        if self._key != key:
            rec_fc = {}
            rec_warn = []
            r_active, r_graph = engine._prepare(rec_atoms, rec_bonds, a, set(), rec_warn,
                                               p['occupancy_policy'], rec_scopes, rec_fc)
            metals_a = {i for i in a.intersection(r_active) if r_active[i]['elem'] in engine._METALS}
            sel_a = engine._selected_endpoints(a, r_active, rec_fc['A'])
            r_residues = defaultdict(list)
            r_reskeys = {}
            r_objects = {}
            for i, atom in r_active.items():
                rk = (atom['object'], atom['segi'], atom['chain'], atom['resi'], atom['resn'])
                r_reskeys[i] = rk
                r_objects[i] = atom['object']
                r_residues[rk].append(i)
            r_sel_res_a = {r_reskeys[i] for i in sel_a}
            r_nonstd_a = {k for k in r_sel_res_a if k[-1] not in engine._AA}
            r_uncharged_a = {k for k in r_nonstd_a if not any(r_active[i]['formal_charge'] for i in r_residues[k])}
            r_hist = engine._histidine_roles(r_active, r_graph, r_residues)
            r_roles, r_hydro, r_halo, r_mdon_a = {}, set(), set(), set()
            for i in sel_a:
                r_roles[i] = engine._roles(i, r_active, r_graph, r_hist)
                if engine._hydrophobic(i, r_active, r_graph):
                    r_hydro.add(i)
                el = r_active[i]['elem']
                if el in engine._HALOGEN_ACCEPTORS or el in engine._METAL_DONORS:
                    if engine._is_lewis_base_donor(i, r_active, r_graph, r_hist):
                        if el in engine._HALOGEN_ACCEPTORS and r_active[i]['resn'] not in engine._WATER:
                            r_halo.add(i)
                        if el in engine._METAL_DONORS:
                            r_mdon_a.add(i)
            # Water roles for water_interactions (bridge_water atoms can exist on receptor)
            for i, atom in r_active.items():
                if i not in r_roles and atom['resn'] in engine._WATER:
                    r_roles[i] = engine._roles(i, r_active, r_graph, r_hist)
            from .aromatic import _ring_specs, _pi_members
            from .water import water_oxygens
            r_gw = set()
            r_ga = engine._charge_groups(r_active, r_graph, sel_a, r_residues, r_gw)
            r_rings = _ring_specs(r_active, r_graph, sel_a, residues=r_residues)
            r_pi = _pi_members(r_rings, r_ga, r_active)
            # Only collect recovery warnings (pre-removed warning is combined with B below)
            r_recov_warns = [w for w in rec_warn if not w.startswith('选择中有 ')]
            self._rec = dict(
                atoms=r_active, graph=r_graph, a=sel_a, ordered_a=tuple(sorted(sel_a)),
                objects=r_objects, reskeys=r_reskeys,
                water_ids=tuple(i for i, _ in water_oxygens(r_active)),
                filter_a=rec_fc['A'],
                removed_a=len(a - r_active.keys()),
                recov_warns=r_recov_warns,
                selected_res_a=r_sel_res_a, nonstd_a=bool(r_nonstd_a),
                uncharged_a=r_uncharged_a, empty_graph_a=any(not r_graph[i] for i in sel_a),
                roles=r_roles, hydrophobic=r_hydro, group_warnings=r_gw,
                charge_a=[(tuple(ids), sign, note) for ids, sign, _, note in r_ga],
                ring_spec_a=r_rings, pi_a=r_pi,
                metals_a=metals_a, halogen_a=r_halo, metal_donors_a=r_mdon_a,
                exclusions={},
            )
            self._key = key
            self.build_count += 1

        rec = self._rec
        # Perceive only the ligand atoms!
        lig_scopes = {tuple(s) for s in (nonzero_scopes or ()) if s and s[0] in b_objs}
        lig_fc = {}
        lig_warn = []
        l_active, l_graph = engine._prepare(lig_atoms, lig_bonds, set(), b, lig_warn,
                                           p['occupancy_policy'], lig_scopes, lig_fc)
        metals_b = {i for i in b.intersection(l_active) if l_active[i]['elem'] in engine._METALS}
        sel_b = engine._selected_endpoints(b, l_active, lig_fc['B'])
        l_residues = defaultdict(list)
        l_reskeys = {}
        l_objects = {}
        for i, atom in l_active.items():
            rk = (atom['object'], atom['segi'], atom['chain'], atom['resi'], atom['resn'])
            l_reskeys[i] = rk
            l_objects[i] = atom['object']
            l_residues[rk].append(i)
        l_sel_res_b = {l_reskeys[i] for i in sel_b}
        l_nonstd_b = {k for k in l_sel_res_b if k[-1] not in engine._AA}
        l_uncharged_b = {k for k in l_nonstd_b if not any(l_active[i]['formal_charge'] for i in l_residues[k])}
        l_hist = engine._histidine_roles(l_active, l_graph, l_residues)
        l_roles, l_hydro, l_halo, l_mdon_b = {}, set(), set(), set()
        for i in sel_b:
            l_roles[i] = engine._roles(i, l_active, l_graph, l_hist)
            if engine._hydrophobic(i, l_active, l_graph):
                l_hydro.add(i)
            el = l_active[i]['elem']
            if el in engine._HALOGEN_ACCEPTORS or el in engine._METAL_DONORS:
                if engine._is_lewis_base_donor(i, l_active, l_graph, l_hist):
                    if el in engine._HALOGEN_ACCEPTORS and l_active[i]['resn'] not in engine._WATER:
                        l_halo.add(i)
                    if el in engine._METAL_DONORS:
                        l_mdon_b.add(i)
        for i, atom in l_active.items():
            if i not in l_roles and atom['resn'] in engine._WATER:
                l_roles[i] = engine._roles(i, l_active, l_graph, l_hist)
        from .aromatic import _ring_specs, _pi_members
        from .water import water_oxygens
        l_gw = set()
        l_gb = engine._charge_groups(l_active, l_graph, sel_b, l_residues, l_gw)
        l_rings = _ring_specs(l_active, l_graph, sel_b, residues=l_residues)
        l_pi = _pi_members(l_rings, l_gb, l_active)
        l_water_ids = tuple(i for i, _ in water_oxygens(l_active))

        # Combine warnings identically to engine._prepare + engine._chemical_plan
        warnings = sorted(set(rec['recov_warns'] + [w for w in lig_warn if not w.startswith('选择中有 ')]))
        removed = rec['removed_a'] + len(b - l_active.keys())
        if removed:
            warnings.append('选择中有 {} 个原子因替代构象或非正占有率被排除。'.format(removed))
        if not (rec['a'] or rec['metals_a']) or not (sel_b or metals_b):
            warnings.append('过滤水、氢及不可用构象后，至少一侧无可分析的重原子或金属离子。')
        uncharged = rec['uncharged_a'] | l_uncharged_b
        if rec['nonstd_a'] or l_nonstd_b:
            warnings.append('非标准残基与配体的氢键依赖输入原子类型和键连接，盐桥和阳离子–π 的带电基团依赖显式形式电荷。')
            if uncharged:
                examples = '、'.join(engine._label(k) for k in sorted(uncharged)[:5])
                warnings.append('有 {} 个非标准残基未读到非零形式电荷，无法据此判断其溶液电荷状态。'
                                '请核对配体质子化和键级。涉及残基：{}。'.format(len(uncharged), examples))
        if rec['empty_graph_a'] or any(not l_graph[i] for i in sel_b):
            warnings.append('部分原子缺少键连接，其疏水性质和氢键几何可能无法判定。')

        merged_atoms = dict(rec['atoms']); merged_atoms.update(l_active)
        merged_graph = dict(rec['graph']); merged_graph.update(l_graph)
        merged_objects = dict(rec['objects']); merged_objects.update(l_objects)
        merged_reskeys = dict(rec['reskeys']); merged_reskeys.update(l_reskeys)
        merged_roles = dict(rec['roles']); merged_roles.update(l_roles)
        return dict(
            atoms=merged_atoms, graph=merged_graph, a=rec['a'], b=sel_b, warnings=warnings,
            ordered_a=rec['ordered_a'], ordered_b=tuple(sorted(sel_b)),
            objects=merged_objects, reskeys=merged_reskeys,
            water_ids=rec['water_ids'] + l_water_ids,
            filter_counts={'A': dict(rec['filter_a']), 'B': lig_fc['B']},
            selected_residues={'A': rec['selected_res_a'], 'B': l_sel_res_b},
            uncharged=uncharged, roles=merged_roles,
            hydrophobic=rec['hydrophobic'] | l_hydro,
            exclusions=dict(rec['exclusions']),
            group_warnings=sorted(rec['group_warnings'] | l_gw),
            charge_a=rec['charge_a'],
            charge_b=[(tuple(ids), sign, note) for ids, sign, _, note in l_gb],
            ring_specs=(rec['ring_spec_a'], l_rings),
            pi_members=(rec['pi_a'], l_pi),
            metals_a=rec['metals_a'], metals_b=metals_b,
            halogen_acceptors=rec['halogen_a'] | l_halo,
            metal_donors_a=rec['metal_donors_a'], metal_donors_b=l_mdon_b,
        )
