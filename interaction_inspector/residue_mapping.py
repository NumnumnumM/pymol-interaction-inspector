"""Source-preserving sequence correspondence and detached CA rigid fitting.

Only receptor A protein residues enter a sequence. Atom IDs, insertion codes,
objects and experimental coordinates are retained. Repeated optimal residue
alignments and equivalent chains are reported as ambiguous, never guessed.
"""
from collections import Counter, defaultdict
from functools import lru_cache
import math
import re

from .comparison import ComparisonError, _atoms
from .engine import (_METALS, _NB_ELEMENTS, _WATER, _prepare, _histidine_roles,
                     _is_lewis_base_donor, _roles, _hydrophobic)

_CODES = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
                  'ARNDCQEGHILKMFPSTWYV'))
_ALIASES = dict(HID='HIS', HIE='HIS', HIP='HIS', HSD='HIS', HSE='HIS', HSP='HIS',
                ASH='ASP', GLH='GLU', LYN='LYS', CYX='CYS', CYM='CYS', MSE='MET')


def residue_identity(atom):
    return tuple(str(atom.get(k, '')) for k in ('object', 'segi', 'chain', 'resi', 'resn'))


def chain_label(key):
    obj, segi, chain = key
    return '{} / {}{}'.format(obj, (segi+':') if segi else '', chain or '空链')


def residue_label(key):
    return '{} {} · {}链'.format(key[4], key[3], key[2] or '空')


def _resi_order(residue):
    match = re.fullmatch(r'(-?\d+)(.*)', residue['key'][3])
    return (0, int(match[1]), match[2]) if match else (1, 0, residue['key'][3])


def _extract_receptor_features(record):
    """Extract both receptor protein chains and nonprotein sites in a single _prepare pass."""
    structure, raw_atoms, selected = _atoms(record)
    eligible, graph = _prepare(
        list(raw_atoms.values()), structure.get('bonds', ()), selected,
        set(structure.get('ids_b', ())), [],
        (record.get('parameters') or {}).get('occupancy_policy', 'auto'),
        [tuple(scope) for scope in structure.get('nonzero_scopes', ())],
    )
    raw_reskeys = {
        aid: (str(a.get('object', '')), str(a.get('segi', '')),
              str(a.get('chain', '')), str(a.get('resi', '')), str(a.get('resn', '')))
        for aid, a in raw_atoms.items()
    }
    elig_reskeys = {
        aid: (a['object'], a['segi'], a['chain'], a['resi'], a['resn'])
        for aid, a in eligible.items()
    }
    residue_context = defaultdict(list)
    for aid in eligible:
        residue_context[elig_reskeys[aid]].append(aid)
    histidines = _histidine_roles(eligible, graph, residue_context)

    prot_groups = defaultdict(list)
    site_groups = defaultdict(list)
    for aid in selected.intersection(eligible):
        atom = eligible[aid]
        resn = atom['resn']
        rk = raw_reskeys[aid]
        if atom.get('is_protein') or resn in _CODES or resn in _ALIASES:
            prot_groups[rk].append(atom)
        elif resn.upper() not in _WATER:
            site_groups[rk].append(atom)

    site_groups = {
        key: members for key, members in site_groups.items()
        if any(a['elem'] in _NB_ELEMENTS or a['elem'] in _METALS for a in members)
    }

    prot_contexts = defaultdict(list)
    site_contexts = defaultdict(list)
    for aid, atom in eligible.items():
        rk = raw_reskeys[aid]
        if rk in prot_groups:
            prot_contexts[rk].append(atom)
        elif rk in site_groups:
            site_contexts[rk].append(atom)

    prot_bonds, prot_boundaries = defaultdict(list), defaultdict(list)
    prot_raw_bonds, prot_raw_boundaries = defaultdict(list), defaultdict(list)
    site_bonds, site_raw_bonds = defaultdict(list), defaultdict(list)
    for i, j, order in structure.get('bonds', ()):
        if i not in eligible or j not in eligible:
            continue
        try:
            order = float(order)
        except (ValueError, TypeError):
            order = str(order)
        if isinstance(order, float) and not math.isfinite(order):
            raise ComparisonError('受体包含无效键级。')
        ki, kj = raw_reskeys[i], raw_reskeys[j]
        ai, aj = eligible[i], eligible[j]
        heavy_pair = ai['elem'] not in {'H', 'D', 'T'} and aj['elem'] not in {'H', 'D', 'T'}
        if ki == kj:
            if ki in prot_groups:
                entry = [ai['name'], aj['name'], order] if ai['name'] <= aj['name'] else [aj['name'], ai['name'], order]
                prot_raw_bonds[ki].append(entry)
                if heavy_pair:
                    prot_bonds[ki].append(entry)
            elif ki in site_groups:
                entry = [ai['name'], aj['name'], order] if ai['name'] <= aj['name'] else [aj['name'], ai['name'], order]
                site_raw_bonds[ki].append(entry)
                if heavy_pair:
                    site_bonds[ki].append(entry)
        elif prot_groups:
            for own, foreign, key in ((ai, aj, ki), (aj, ai, kj)):
                if key in prot_groups:
                    entry = [own['name'], own['elem'], foreign['name'], foreign['elem'], foreign['formal_charge'], order]
                    prot_raw_boundaries[key].append(entry)
                    if heavy_pair:
                        prot_boundaries[key].append(entry)

    def _chem_sort_key(row):
        return (row[0], row[1], row[2], row[3], row[4], row[5], row[6], -1 if row[7] is None else int(row[7]))

    def _input_sort_key(row):
        return (row[0], row[1], row[2], row[3], -1 if row[4] is None else (1 if row[4] else 0) if type(row[4]) is bool else repr(row[4]))

    def _bond_sort_key(row):
        return (row[0], row[1], str(row[2]))

    def _bound_sort_key(row):
        return (row[0], row[1], row[2], row[3], row[4], str(row[5]))

    chains = defaultdict(list)
    for key, members in prot_groups.items():
        canonical = _ALIASES.get(key[4].upper(), key[4].upper())
        ca = [a for a in members if a['name'] == 'CA' and a['elem'] == 'C']
        if len(ca) > 1:
            ca.sort(key=lambda a: (-a['occupancy'], bool(a['alt']), str(a['id'])))
        heavy = sorted(([a['name'], a['elem']] for a in members if a['elem'] not in {'H', 'D', 'T'}))
        chemistry = []
        for atom in prot_contexts[key]:
            if atom['elem'] in {'H', 'D', 'T'}:
                continue
            donor, acceptor, _hydrogens, ambiguous = _roles(atom['id'], eligible, graph, histidines)
            lewis = (_is_lewis_base_donor(atom['id'], eligible, graph, histidines)
                     if atom['elem'] in {'N', 'O', 'S', 'SE'} else None)
            chemistry.append([atom['name'], atom['elem'], atom['formal_charge'],
                              donor, acceptor, ambiguous, _hydrophobic(atom['id'], eligible, graph), lewis])
        chemistry.sort(key=_chem_sort_key)
        input_atoms = sorted(
            ([a['name'], a['elem'], a['formal_charge'], bool(a.get('donor')), a.get('acceptor')]
             for a in prot_contexts[key]),
            key=_input_sort_key,
        )
        chains[key[:3]].append(dict(
            key=list(key), code=_CODES.get(canonical, 'X'),
            canonical=canonical, ca=list(ca[0]['coord']) if ca else None,
            ca_id=ca[0]['id'] if ca else None, heavy_atoms=heavy,
            chemical_signature=[chemistry, sorted(prot_bonds[key], key=_bond_sort_key),
                                sorted(prot_boundaries[key], key=_bound_sort_key)],
            input_signature=[input_atoms, sorted(prot_raw_bonds[key], key=_bond_sort_key),
                             sorted(prot_raw_boundaries[key], key=_bound_sort_key)],
            selected_atom_ids=sorted((a['id'] for a in members), key=str),
        ))
    chain_result = []
    for key, residues in sorted(chains.items()):
        residues.sort(key=_resi_order)
        chain_result.append(dict(key=list(key), label=chain_label(key), residues=residues,
                                 sequence=''.join(r['code'] for r in residues)))

    sites = []
    for key in sorted(site_groups, key=lambda k: (k[:3], _resi_order({'key': k}), k[4])):
        members = site_groups[key]
        heavy = sorted(([a['name'], a['elem']] for a in members if a['elem'] not in {'H', 'D', 'T'}))
        chemistry = []
        for atom in site_contexts[key]:
            if atom['elem'] in {'H', 'D', 'T'}:
                continue
            donor, acceptor, _hydrogens, ambiguous = _roles(atom['id'], eligible, graph, histidines)
            lewis = (_is_lewis_base_donor(atom['id'], eligible, graph, histidines)
                     if atom['elem'] in {'N', 'O', 'S', 'SE'} else None)
            chemistry.append([
                atom['name'], atom['elem'], atom['formal_charge'],
                donor, acceptor, ambiguous, _hydrophobic(atom['id'], eligible, graph), lewis,
            ])
        chemistry.sort(key=_chem_sort_key)
        input_atoms = sorted(
            ([a['name'], a['elem'], a['formal_charge'], bool(a.get('donor')), a.get('acceptor')]
             for a in site_contexts[key]),
            key=_input_sort_key,
        )
        bonds = sorted(site_bonds[key], key=_bond_sort_key)
        site_kind = ('metal' if heavy and all(elem in _METALS for _name, elem in heavy)
                     else 'cofactor')
        sites.append(dict(
            key=list(key), site_kind=site_kind, heavy_atoms=heavy,
            chemical_signature=[chemistry, bonds],
            input_signature=[input_atoms, sorted(site_raw_bonds[key], key=_bond_sort_key)],
            selected_atom_ids=sorted((a['id'] for a in members), key=str),
        ))
    return chain_result, sites


def receptor_chains(record):
    """Extract eligible receptor sequences using the analysis conformer policy."""
    chains, _sites = _extract_receptor_features(record)
    if not chains:
        raise ComparisonError('受体 A 中没有可用于对应的蛋白残基。请选择蛋白作为受体 A。')
    return chains


def receptor_nonprotein_sites(record):
    """Extract eligible non-water metal ions and cofactors in receptor A."""
    _chains, sites = _extract_receptor_features(record)
    return sites


@lru_cache(maxsize=64)
def _aligned_indices(first, second):
    n, m = len(first), len(second)
    if not n or not m:
        raise ComparisonError('链序列为空，无法建立残基对应。')
    if (n+1)*(m+1) > 4_000_000:
        raise ComparisonError('链序列过长，请选择需要比较的蛋白链或区域。')
    # Needleman-Wunsch, with all optimal predecessor directions retained.
    # Trace ambiguity is subsequently measured over the optimal-path DAG.
    width = m+1
    trace = bytearray((n+1)*width)
    previous = [-3*j for j in range(width)]
    for j in range(1, width):
        trace[j] = 4
    for i in range(1, n+1):
        current = [-3*i]+[0]*m
        trace[i*width] = 2
        for j in range(1, m+1):
            diagonal = previous[j-1]+(3 if first[i-1] == second[j-1] and first[i-1] != 'X' else -2)
            up, left = previous[j]-3, current[j-1]-3
            best = max(diagonal, up, left)
            current[j] = best
            trace[i*width+j] = (1 if diagonal == best else 0) | (2 if up == best else 0) | (4 if left == best else 0)
        previous = current
    pairs, missing_first, missing_second = [], [], []
    i, j = n, m
    while i or j:
        flag = trace[i*width+j]
        if flag & 1:
            pairs.append((i-1, j-1)); i -= 1; j -= 1
        elif flag & 2:
            missing_second.append(i-1); i -= 1
        else:
            missing_first.append(j-1); j -= 1
    options_first, options_second = [None]*n, [None]*m
    ambiguous_first, ambiguous_second = set(), set()
    gap_first, gap_second = set(), set()
    queue, visited = [(n,m)], bytearray((n+1)*width)
    while queue:
        i,j = queue.pop()
        index = i*width+j
        if visited[index]:
            continue
        visited[index] = 1
        flag = trace[index]
        if flag & 1:
            a,b = i-1,j-1
            if options_first[a] is not None and options_first[a] != b:
                ambiguous_first.add(a)
            if options_second[b] is not None and options_second[b] != a:
                ambiguous_second.add(b)
            options_first[a], options_second[b] = b,a
            queue.append((i-1,j-1))
        if flag & 2:
            gap_first.add(i-1); queue.append((i-1,j))
        if flag & 4:
            gap_second.add(j-1); queue.append((i,j-1))
    ambiguous_first.update(k for k in gap_first if options_first[k] is not None)
    ambiguous_second.update(k for k in gap_second if options_second[k] is not None)
    return (tuple(reversed(pairs)), tuple(sorted(ambiguous_first)), tuple(sorted(ambiguous_second)),
            tuple(i for i,x in enumerate(options_first) if x is None),
            tuple(i for i,x in enumerate(options_second) if x is None), previous[m])


def align_sequences(first, second):
    pairs, ambiguous_first, ambiguous_second, missing_target, missing_reference, score = _aligned_indices(first, second)
    identical = sum(first[a] == second[b] and first[a] != 'X' for a,b in pairs)
    return dict(pairs=[list(p) for p in pairs], ambiguous_reference=list(ambiguous_first),
        ambiguous_target=list(ambiguous_second), missing_target=list(missing_target),
        missing_reference=list(missing_reference), score=score,
        identity=identical/len(pairs) if pairs else 0.,
        reference_coverage=len(pairs)/len(first), target_coverage=len(pairs)/len(second),
        quality=identical/max(len(first),len(second)))


def _transform(point, rotation, translation):
    return [sum(rotation[i][j]*point[j] for j in range(3))+translation[i] for i in range(3)]


def rigid_fit(reference, target):
    """Return a proper target→reference rigid transform; never modify inputs."""
    if len(reference) != len(target):
        raise ComparisonError('CA 拟合点数不一致。')
    if any(len(p) != 3 or not all(math.isfinite(float(v)) for v in p) for p in reference+target):
        raise ComparisonError('CA 拟合坐标无效。')
    def noncollinear(points):
        if len(points) < 3:
            return False
        first = points[0]
        vectors = [[p[k]-first[k] for k in range(3)] for p in points[1:]]
        longest = max(vectors, key=lambda p: sum(v*v for v in p))
        scale = sum(v*v for v in longest)
        return any(sum(v*v for v in (longest[1]*p[2]-longest[2]*p[1],
            longest[2]*p[0]-longest[0]*p[2],longest[0]*p[1]-longest[1]*p[0])) > max(1e-12,scale*scale*1e-12) for p in vectors)
    if not noncollinear(reference) or not noncollinear(target):
        return dict(available=False, count=len(reference), reason='需要至少三个非共线的对应 CA 原子，未生成唯一空间变换。')
    n = len(reference)
    rc = [sum(p[k] for p in reference)/n for k in range(3)]
    tc = [sum(p[k] for p in target)/n for k in range(3)]
    s = [[sum((b[i]-tc[i])*(a[j]-rc[j]) for a,b in zip(reference,target)) for j in range(3)] for i in range(3)]
    xx,xy,xz = s[0]; yx,yy,yz = s[1]; zx,zy,zz = s[2]
    a = [[xx+yy+zz,yz-zy,zx-xz,xy-yx], [yz-zy,xx-yy-zz,xy+yx,zx+xz],
         [zx-xz,xy+yx,-xx+yy-zz,yz+zy],[xy-yx,zx+xz,yz+zy,-xx-yy+zz]]
    vectors = [[float(i==j) for j in range(4)] for i in range(4)]
    for _ in range(80):
        p,q = max(((i,j) for i in range(4) for j in range(i+1,4)),key=lambda ij:abs(a[ij[0]][ij[1]]))
        if abs(a[p][q]) < 1e-13:
            break
        tau = (a[q][q]-a[p][p])/(2*a[p][q])
        t = (1 if tau >= 0 else -1)/(abs(tau)+math.sqrt(1+tau*tau))
        c = 1/math.sqrt(1+t*t); sn = t*c
        ap,aq,pq = a[p][p],a[q][q],a[p][q]
        a[p][p],a[q][q],a[p][q],a[q][p] = ap-t*pq,aq+t*pq,0.,0.
        for k in range(4):
            if k not in (p,q):
                kp,kq = a[k][p],a[k][q]
                a[k][p]=a[p][k]=c*kp-sn*kq
                a[k][q]=a[q][k]=sn*kp+c*kq
            vp,vq = vectors[k][p],vectors[k][q]
            vectors[k][p],vectors[k][q] = c*vp-sn*vq,sn*vp+c*vq
    col = max(range(4),key=lambda i:a[i][i])
    w,x,y,z = [vectors[i][col] for i in range(4)]
    rotation = [[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],
                [2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],
                [2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]]
    translation = [rc[i]-sum(rotation[i][j]*tc[j] for j in range(3)) for i in range(3)]
    rmsd = math.sqrt(sum(math.dist(a,_transform(b,rotation,translation))**2 for a,b in zip(reference,target))/n)
    return dict(available=True,count=n,rmsd=rmsd,rotation=rotation,translation=translation,
                direction='target_to_reference', applied_to_source=False)


def plan_mapping(reference, target, chain_map=None, min_identity=.35, min_coverage=.5,
                 *, _ref_features=None, _tgt_features=None):
    """Propose or explicitly review one-to-one receptor-chain correspondences."""
    if _ref_features is not None:
        refs, ref_sites = _ref_features
    else:
        refs, ref_sites = _extract_receptor_features(reference)
    if not refs:
        raise ComparisonError('受体 A 中没有可用于对应的蛋白残基。请选择蛋白作为受体 A。')
    if _tgt_features is not None:
        targets, tgt_sites = _tgt_features
    else:
        targets, tgt_sites = _extract_receptor_features(target)
    if not targets:
        raise ComparisonError('受体 A 中没有可用于对应的蛋白残基。请选择蛋白作为受体 A。')
    rb = {tuple(c['key']):c for c in refs}; tb = {tuple(c['key']):c for c in targets}
    aligns = {(r,t):align_sequences(rc['sequence'],tc['sequence']) for r,rc in rb.items() for t,tc in tb.items()}
    qualified = {p:a for p,a in aligns.items() if a['identity'] >= min_identity
                 and min(a['reference_coverage'],a['target_coverage']) >= min_coverage}
    selected, reasons = {}, {}
    if chain_map is not None:
        used = set()
        for key,value in chain_map.items():
            r,t = tuple(key),tuple(value)
            if r not in rb or t not in tb:
                raise ComparisonError('手动链对应包含来源中不存在的链。')
            if t in used:
                raise ComparisonError('同一目标链不能同时对应多条参考链。')
            used.add(t)
            if (r,t) not in qualified:
                reasons[r] = '链序列一致性或双侧覆盖率不足，未将其作为可比较对应。'
            else:
                selected[r] = t
    else:
        for r in rb:
            candidates = [(t,a) for (rr,t),a in qualified.items() if rr==r]
            if not candidates:
                reasons[r] = '没有达到一致性及覆盖要求的目标链。'; continue
            best = max(a['quality'] for _,a in candidates)
            winners = [t for t,a in candidates if abs(a['quality']-best) < 1e-10]
            if len(winners) != 1:
                reasons[r] = '存在等价目标链，请手动指定链对应。'; continue
            t = winners[0]
            reverse = [(rr,a) for (rr,tt),a in qualified.items() if tt==t]
            reverse_best = max(a['quality'] for _,a in reverse)
            reverse_winners = [rr for rr,a in reverse if abs(a['quality']-reverse_best)<1e-10]
            if reverse_winners != [r]:
                reasons[r] = '目标链对应存在竞争或等价参考链，请手动指定。'; continue
            selected[r] = t
    chains, pairs, missing, ca_ref,ca_target = [],[],[],[],[]
    for r,rc in rb.items():
        t = selected.get(r)
        if t is None:
            chains.append(dict(reference_chain=list(r),target_chain=None,reason=reasons.get(r,'未指定目标链。')))
            missing += [dict(reference_residue=res['key'],target_residue=None,status='unmapped_chain',reason=reasons.get(r,'未指定目标链。')) for res in rc['residues']]
            continue
        tc,a = tb[t],aligns[r,t]
        chain_pairs=[]
        for ri,ti in a['pairs']:
            rr,tr = rc['residues'][ri],tc['residues'][ti]
            if ri in a['ambiguous_reference'] or ti in a['ambiguous_target']:
                status,reason='ambiguous','残基序列存在多个等优对应，未推断唯一位点。'
            elif rr['code']=='X' or tr['code']=='X':
                status,reason='unsupported','非标准残基的序列身份无法可靠对应。'
            elif rr['canonical'] != tr['canonical']:
                status,reason='mutation','对应位点的残基类型不同。'
            elif rr['key'][4] != tr['key'][4]:
                status,reason='variant','残基变体或质子化标签不同。'
            elif rr['heavy_atoms'] != tr['heavy_atoms']:
                status,reason='partial_scope','对应残基的所选重原子名称或元素不同。'
            elif rr['chemical_signature'] != tr['chemical_signature']:
                status,reason='chemistry','对应残基的重原子上下文、形式电荷、键级、共价连接或实际供受体角色不同。'
            else:
                status,reason='same',''
            pair=dict(reference_residue=rr['key'],target_residue=tr['key'],status=status,reason=reason,
                      reference_ca_id=rr['ca_id'],target_ca_id=tr['ca_id'])
            pair['representation_difference']=status=='same' and rr['input_signature']!=tr['input_signature']
            if pair['representation_difference']:
                pair['reason']='氢名称、补氢范围或输入类型标注不同；重原子化学与分析角色一致，可比较。'
            chain_pairs.append(pair); pairs.append(pair)
            if status not in {'ambiguous','unsupported'} and rr['ca'] is not None and tr['ca'] is not None:
                ca_ref.append(rr['ca']); ca_target.append(tr['ca'])
        for i in a['missing_target']:
            missing.append(dict(reference_residue=rc['residues'][i]['key'],target_residue=None,
                                status='missing_target',reason='目标受体没有可对应的残基。'))
        for i in a['missing_reference']:
            missing.append(dict(reference_residue=None,target_residue=tc['residues'][i]['key'],
                                status='missing_reference',reason='参考受体没有可对应的残基。'))
        chains.append(dict(reference_chain=list(r),target_chain=list(t),source='explicit' if chain_map is not None else 'unambiguous_sequence',
            identity=a['identity'],reference_coverage=a['reference_coverage'],target_coverage=a['target_coverage'],
            aligned=len(a['pairs']),usable=sum(p['status']=='same' for p in chain_pairs),
            mutations=sum(p['status']=='mutation' for p in chain_pairs),
            chemistry=sum(p['status']=='chemistry' for p in chain_pairs),
            partial_scope=sum(p['status']=='partial_scope' for p in chain_pairs),
            ambiguous=sum(p['status']=='ambiguous' for p in chain_pairs),
            missing_reference=len(a['missing_reference']),missing_target=len(a['missing_target']),reason=''))
    mapped_targets=set(selected.values())
    for t,tc in tb.items():
        if t not in mapped_targets:
            missing += [dict(reference_residue=None,target_residue=res['key'],status='unmapped_chain',reason='目标链未建立明确对应。') for res in tc['residues']]

    # Reuse already-extracted nonprotein sites from the single _prepare pass.
    if ref_sites or tgt_sites:
        site_candidates = []
        target_claims = Counter()
        for r_site in ref_sites:
            r_key = tuple(r_site['key'])
            r_chain_key = r_key[:3]
            _r_obj, r_segi, r_chain, r_resi, r_resn = r_key
            if r_chain_key in rb:
                if r_chain_key not in selected:
                    site_candidates.append((r_site, 'unmapped_chain', None))
                    continue
                t_chain_key = selected[r_chain_key]
                cands = [
                    ts for ts in tgt_sites
                    if tuple(ts['key'][:3]) == t_chain_key
                    and ts['key'][3] == r_resi
                    and ts['key'][4].upper() == r_resn.upper()
                ]
            else:
                cands = [
                    ts for ts in tgt_sites
                    if tuple(ts['key'][:3]) not in tb
                    and ts['key'][1] == r_segi
                    and ts['key'][2] == r_chain
                    and ts['key'][3] == r_resi
                    and ts['key'][4].upper() == r_resn.upper()
                ]
            site_candidates.append((r_site, 'match', cands))
            if len(cands) == 1:
                target_claims[tuple(cands[0]['key'])] += 1
        matched_tgt_sites = set()
        ambiguous_tgt_sites = set()
        for r_site, mode, cands in site_candidates:
            r_key = tuple(r_site['key'])
            if mode == 'unmapped_chain':
                missing.append(dict(
                    reference_residue=r_site['key'], target_residue=None,
                    status='unmapped_chain', reason=reasons.get(r_key[:3], '未指定目标链。'),
                ))
                continue
            if not cands:
                missing.append(dict(
                    reference_residue=r_site['key'], target_residue=None,
                    status='missing_target', reason='目标受体缺少对应的金属离子或辅因子位点。',
                ))
                continue
            if len(cands) > 1 or target_claims[tuple(cands[0]['key'])] > 1:
                ambiguous_tgt_sites.update(tuple(ts['key']) for ts in cands)
                missing.append(dict(
                    reference_residue=r_site['key'], target_residue=None,
                    status='ambiguous', reason='目标受体存在多个同标识的非蛋白位点，无法建立唯一对应。',
                ))
                continue
            t_site = cands[0]
            matched_tgt_sites.add(tuple(t_site['key']))
            if r_site['key'][4] != t_site['key'][4]:
                status, reason = 'variant', '非蛋白位点的残基标签不同。'
            elif r_site['heavy_atoms'] != t_site['heavy_atoms']:
                status, reason = 'partial_scope', '对应金属或辅因子的所选重原子名称或元素不同。'
            elif r_site['chemical_signature'] != t_site['chemical_signature']:
                status, reason = 'chemistry', '对应金属或辅因子的元素、形式电荷、键级或供受体化学状态不同。'
            else:
                status, reason = 'same', ''
            pair = dict(
                reference_residue=r_site['key'], target_residue=t_site['key'],
                status=status, reason=reason, reference_ca_id=None, target_ca_id=None,
            )
            pair['representation_difference'] = status == 'same' and r_site['input_signature'] != t_site['input_signature']
            if pair['representation_difference']:
                pair['reason'] = '氢名称、补氢范围或输入类型标注不同；重原子化学与分析角色一致，可比较。'
            pairs.append(pair)
        for t_site in tgt_sites:
            t_key = tuple(t_site['key'])
            if t_key in matched_tgt_sites:
                continue
            if t_key in ambiguous_tgt_sites:
                missing.append(dict(
                    reference_residue=None, target_residue=t_site['key'],
                    status='ambiguous', reason='目标受体存在多个同标识的非蛋白位点，无法建立唯一对应。',
                ))
            elif t_key[:3] in tb and t_key[:3] not in mapped_targets:
                missing.append(dict(
                    reference_residue=None, target_residue=t_site['key'],
                    status='unmapped_chain', reason='目标链未建立明确对应。',
                ))
            else:
                missing.append(dict(
                    reference_residue=None, target_residue=t_site['key'],
                    status='missing_reference', reason='参考受体没有对应的金属离子或辅因子位点。',
                ))

    status_counts=dict(Counter(p['status'] for p in pairs+missing))
    representation_count=sum(p.get('representation_difference',False) for p in pairs)
    return dict(schema_version=1,reference_chains=refs,target_chains=targets,
        reference_nonprotein=ref_sites,target_nonprotein=tgt_sites,
        chains=chains,pairs=pairs,
        missing=missing,usable_pairs=sum(p['status']=='same' for p in pairs),
        status_counts=status_counts,representation_differences=representation_count,
        fit=rigid_fit(ca_ref,ca_target),min_identity=min_identity,min_coverage=min_coverage,
        notes=['对应仅按明确的序列位点建立；CA 拟合只计算变换，不修改输入结构。',
               '缺失、突变、所选重原子范围不同或有歧义的位点记为不可比较，不计作接触丢失。',
               '仅忽略不改变实际分析角色的氢命名、C-H 补全和来源类型标注差异；HIS 质子化、形式电荷、重原子键级与共价连接差异仍为 NA。',
               '{} 个对应位点存在不影响角色的输入表示差异；氢键的候选与满足判据状态分别保留。'.format(representation_count)])
