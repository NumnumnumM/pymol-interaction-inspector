"""Detached drawing edits: no source chemistry, coordinates, Qt or PyMOL changes."""
from copy import deepcopy
import math

from .ligand_layout import _AA, residue_key
from .peptide_layout import _move, _endpoints, _segment_box, _overlap


_SNAPSHOT_SCALARS = frozenset((str, int, float, bool, type(None)))
_SCOPED_SNAPSHOT_MIN_ATOMS = 512


def _copy_scalar_atom(atom, memo):
    if type(atom) is not dict:
        return None
    if id(atom) in memo:
        return memo[id(atom)]
    coord = atom.get('coord')
    if (type(coord) not in (list, tuple)
            or not all(type(value) in _SNAPSHOT_SCALARS for value in coord)
            or not all(type(key) is str and
                       (key == 'coord' or type(value) in _SNAPSHOT_SCALARS)
                       for key, value in atom.items())):
        return None
    record = atom.copy()
    if type(coord) is list:
        record['coord'] = memo.setdefault(id(coord), list(coord))
    memo[id(atom)] = record
    return record


def _has_only_native_containers(roots, memo):
    pending, seen = list(roots), set()
    while pending:
        value = pending.pop()
        vid = id(value)
        if vid in memo or vid in seen or type(value) in _SNAPSHOT_SCALARS:
            continue
        seen.add(vid)
        vtype = type(value)
        if vtype is dict:
            pending.extend(value.keys())
            pending.extend(value.values())
        elif vtype in (list, tuple, set, frozenset):
            pending.extend(value)
        else:
            return False
    return True


def _scoped_snapshot(structure, rows, candidate, roles):
    """Slice large native protein snapshots to candidate + row residues + 1-hop bonded neighbors."""
    if type(candidate) is not dict:
        return None
    src_atoms = structure['atoms']
    role_atoms = roles['atoms']
    if len(src_atoms) <= _SCOPED_SNAPSHOT_MIN_ATOMS and len(role_atoms) <= _SCOPED_SNAPSHOT_MIN_ATOMS:
        return None

    seed_residues = set()
    ckey = candidate.get('key')
    if type(ckey) is str and ckey and not ckey.startswith('peptide:'):
        seed_residues.add(ckey)
    for rk in (candidate.get('residue_keys') or ()):
        if type(rk) is str and rk:
            seed_residues.add(rk)
    for atom in (candidate.get('atoms') or ()):
        if type(atom) is dict:
            seed_residues.add(residue_key(atom))
    for row in (rows or ()):
        if type(row) is dict:
            for field in ('a_residue', 'b_residue'):
                val = row.get(field)
                if type(val) is str and val:
                    seed_residues.add(val)
    if not seed_residues:
        return None

    seed_rr = set()
    exact_rr = True
    for rk in seed_residues:
        if rk.count('/') != 3:
            exact_rr = False
            break
        tail = rk.rsplit('/', 1)[-1]
        resn, sep, resi = tail.partition(' ')
        if not sep:
            exact_rr = False
            break
        seed_rr.add((resn, resi))

    def match_residues(atoms_list, rr_set, res_set):
        if exact_rr:
            return [a for a in atoms_list if type(a) is dict
                    and (a.get('resn', ''), str(a.get('resi', ''))) in rr_set
                    and residue_key(a) in res_set]
        return [a for a in atoms_list if type(a) is dict and residue_key(a) in res_set]

    atom_lists = (src_atoms,) if role_atoms is src_atoms else (src_atoms, role_atoms)
    seed_atoms = [a for lst in atom_lists for a in match_residues(lst, seed_rr, seed_residues)]
    if not seed_atoms:
        return None
    seed_ids = {str(a['id']) for a in seed_atoms if 'id' in a}

    nbr_ids = set()
    for src in (structure, roles) if roles is not structure else (structure,):
        for bond in (src.get('bonds') or ()):
            if len(bond) >= 2:
                sa, sb = str(bond[0]), str(bond[1])
                if sa in seed_ids and sb not in seed_ids:
                    nbr_ids.add(sb)
                elif sb in seed_ids and sa not in seed_ids:
                    nbr_ids.add(sa)

    all_residues = set(seed_residues)
    all_rr = set(seed_rr)
    if nbr_ids:
        for lst in atom_lists:
            for a in lst:
                if type(a) is dict and str(a.get('id', '')) in nbr_ids:
                    all_residues.add(residue_key(a))
                    if exact_rr:
                        all_rr.add((a.get('resn', ''), str(a.get('resi', ''))))

    kept_src_atoms = match_residues(src_atoms, all_rr, all_residues)
    kept_role_atoms = kept_src_atoms if role_atoms is src_atoms else match_residues(role_atoms, all_rr, all_residues)
    kept_src_ids = {str(a['id']) for a in kept_src_atoms if 'id' in a}
    kept_role_by_id = {str(a['id']): a for a in kept_role_atoms if 'id' in a}
    kept_role_ids = set(kept_role_by_id)

    # Preserve roles' target membership and same_chain_targets() semantics without copying 60k atoms.
    extra_role_atoms = []
    extra_role_ids = {'a': [], 'b': []}
    if roles.get('ids_a') is not None or roles.get('ids_b') is not None:
        raw_by_side = {}
        missing_by_side = {}
        kept_by_side = {}
        for side in ('a', 'b'):
            raw_ids = roles.get('ids_' + side) or ()
            if not raw_ids:
                continue
            raw_strs = set(map(str, raw_ids))
            missing_s = raw_strs - kept_role_ids
            if missing_s:
                raw_by_side[side] = raw_ids
                kept_by_side[side] = raw_strs & kept_role_ids
                missing_by_side[side] = missing_s
        if missing_by_side:
            seen_by_side = {}
            for side, kept_s in kept_by_side.items():
                seen = set()
                for sid in kept_s:
                    a = kept_role_by_id.get(sid)
                    if a is not None:
                        prot = bool(a.get('is_protein')) or str(a.get('resn', '')).upper() in _AA
                        seen.add((a.get('object', ''), a.get('segi', ''), a.get('chain', ''), prot))
                seen_by_side[side] = seen
            missing_a = missing_by_side.get('a', ())
            missing_b = missing_by_side.get('b', ())
            all_missing = set(missing_a) | set(missing_b)
            found_missing = 0
            picked_for_a = set()
            picked_for_b = set()
            for a in role_atoms:
                if type(a) is not dict or 'id' not in a:
                    continue
                sid = a['id']
                if type(sid) is not str:
                    sid = str(sid)
                if sid not in all_missing:
                    continue
                found_missing += 1
                prot = bool(a.get('is_protein')) or str(a.get('resn', '')).upper() in _AA
                sig = (a.get('object', ''), a.get('segi', ''), a.get('chain', ''), prot)
                added = False
                if sid in missing_a and sig not in seen_by_side['a']:
                    seen_by_side['a'].add(sig)
                    picked_for_a.add(sid)
                    added = True
                if sid in missing_b and sig not in seen_by_side['b']:
                    seen_by_side['b'].add(sig)
                    picked_for_b.add(sid)
                    added = True
                if added:
                    extra_role_atoms.append(a)
            if found_missing < len(all_missing):
                return None
            if picked_for_a:
                extra_role_ids['a'] = [aid for aid in raw_by_side['a']
                                       if (aid if type(aid) is str else str(aid)) in picked_for_a]
            if picked_for_b:
                extra_role_ids['b'] = [aid for aid in raw_by_side['b']
                                       if (aid if type(aid) is str else str(aid)) in picked_for_b]

    memo = {}
    copied_src_atoms = []
    for a in kept_src_atoms:
        rec = _copy_scalar_atom(a, memo)
        if rec is None:
            return None
        copied_src_atoms.append(rec)
    if role_atoms is src_atoms and not extra_role_atoms:
        copied_role_atoms = copied_src_atoms
    else:
        copied_role_atoms = []
        for a in kept_role_atoms + extra_role_atoms:
            rec = _copy_scalar_atom(a, memo)
            if rec is None:
                return None
            copied_role_atoms.append(rec)
    kept_role_all_ids = kept_role_ids | {str(a['id']) for a in extra_role_atoms if 'id' in a}

    def filter_bonds(bonds, valid_ids):
        return [b for b in bonds if len(b) >= 2
                and (b[0] if type(b[0]) is str else str(b[0])) in valid_ids
                and (b[1] if type(b[1]) is str else str(b[1])) in valid_ids]

    def filter_ids(ids_list, valid_ids, extra_ids):
        out = [aid for aid in ids_list if (aid if type(aid) is str else str(aid)) in valid_ids]
        if extra_ids:
            seen_s = set(map(str, out))
            for aid in extra_ids:
                sid = aid if type(aid) is str else str(aid)
                if sid not in seen_s:
                    out.append(aid)
                    seen_s.add(sid)
        return out

    # Validate non-atom/bond/id parts have no custom __deepcopy__ hooks.
    check_roots = [rows, candidate]
    for src in (structure, roles) if roles is not structure else (structure,):
        for k, v in src.items():
            if k not in ('atoms', 'bonds', 'ids_a', 'ids_b'):
                check_roots.append(v)
    if not _has_only_native_containers(check_roots, memo):
        return None

    def copy_shell(src, atoms_copy, valid_ids, extra_a, extra_b):
        out = {}
        for k, v in src.items():
            if k == 'atoms':
                out[k] = atoms_copy
            elif k == 'bonds':
                out[k] = deepcopy(filter_bonds(v or (), valid_ids), memo)
            elif k == 'ids_a':
                out[k] = deepcopy(filter_ids(v or (), valid_ids, extra_a), memo)
            elif k == 'ids_b':
                out[k] = deepcopy(filter_ids(v or (), valid_ids, extra_b), memo)
            else:
                out[k] = deepcopy(v, memo)
        return out

    struct_copy = copy_shell(structure, copied_src_atoms, kept_src_ids, (), ())
    if roles is structure and not extra_role_atoms:
        roles_copy = struct_copy
    else:
        roles_copy = copy_shell(roles, copied_role_atoms, kept_role_all_ids,
                                extra_role_ids['a'], extra_role_ids['b'])
    return (struct_copy, deepcopy(rows, memo), deepcopy(candidate, memo), roles_copy)


def layout_snapshot(structure, rows, candidate, roles):
    """Detach layout inputs with the same aliases as a full deepcopy.

    For large protein contexts (>512 atoms), slice down to candidate residues,
    row-referenced residues, and 1-hop covalently bonded neighbor residues
    while preserving target membership and same-chain semantics.
    """
    payload = (structure, rows, candidate, roles)
    if type(structure) is not dict or type(roles) is not dict:
        return deepcopy(payload)
    if type(structure.get('atoms')) is not list or type(roles.get('atoms')) is not list:
        return deepcopy(payload)
    sliced = _scoped_snapshot(structure, rows, candidate, roles)
    if sliced is not None:
        return sliced
    memo = {}
    for source in (structure, roles):
        atoms = source['atoms']
        if id(atoms) in memo:
            continue
        copied = []
        memo[id(atoms)] = copied
        for atom in atoms:
            record = _copy_scalar_atom(atom, memo)
            if record is None:
                return deepcopy(payload)
            copied.append(record)
    if not _has_only_native_containers([payload], memo):
        return deepcopy(payload)
    return deepcopy(payload, memo)


def occurrence(node):
    return str(node.get('occurrence', node['key']))


def _pair(contact, nodes):
    row = contact['row']
    possible = [(left, right) for left in nodes for right in nodes
                if left['role'] == 'ligand' and right['role'] == 'receptor'
                and left['key'] == row['ligandFragment'] and right['key'] == row['receptorFragment']]
    if not possible:
        raise ValueError('接触端点没有对应的残基结构。')
    left_id, right_id = contact.get('ligand_occurrence'), contact.get('receptor_occurrence')
    exact = [(a,b) for a,b in possible if occurrence(a)==left_id and occurrence(b)==right_id]
    if exact:
        return exact[0]
    return min(possible, key=lambda pair: sum(math.dist(a,b) for a,b in zip(
        _endpoints(row, *pair), (contact['points'][0], contact['points'][-1]))))


def bind_occurrences(plan):
    for contact in plan.get('contacts', ()):
        left, right = _pair(contact, plan['fragments'])
        contact['ligand_occurrence'], contact['receptor_occurrence'] = occurrence(left), occurrence(right)
    return plan


def _finite_delta(dx,dy):
    if not all(isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(v) for v in (dx,dy)):
        raise ValueError('残基排布位置无效。')
    return float(dx),float(dy)


def _shape_box(shape):
    kind,p,_category=shape
    if kind=='rect':return p
    if kind=='circle':
        x,y,r=p;return (x-r,y-r,2*r,2*r)
    ax,ay,bx,by,r=p
    return (min(ax,bx)-r,min(ay,by)-r,abs(bx-ax)+2*r,abs(by-ay)+2*r)


def _envelope(shapes):
    boxes=[_shape_box(s) for s in shapes]
    if not boxes:return (0.,0.,0.,0.)
    x,y=min(b[0] for b in boxes),min(b[1] for b in boxes)
    return (x,y,max(b[0]+b[2] for b in boxes)-x,max(b[1]+b[3] for b in boxes)-y)


def _shift_badge(badge, dx, dy):
    """Hydrophobic badges are owned by one fragment and always travel with it."""
    if badge.get('pos') is not None:
        badge['pos'] = (badge['pos'][0] + dx, badge['pos'][1] + dy)
    if badge.get('anchor') is not None:
        badge['anchor'] = (badge['anchor'][0] + dx, badge['anchor'][1] + dy)
    if badge.get('bounds') is not None:
        b = badge['bounds']
        badge['bounds'] = (b[0] + dx, b[1] + dy, b[2], b[3])


def _node_ink(node):
    """Fragment ink plus any docked hydrophobic badges (they travel with the fragment)."""
    shapes = _node_ink_body(node)
    for badge in node.get('hydrophobic_badges') or ():
        if badge.get('bounds'):
            shapes.append(('rect', tuple(badge['bounds']), 'titles'))
    return shapes


def _node_ink_body(node):
    """Small circles/capsules and the actual reserved title, not a body box."""
    if node.get('display_mode') in ('pill', 'spine_chip', 'gap_pill'):
        # L0 pills/chips: one stadium filling pill_rect (or bounds); label lives inside it.
        rect = node.get('pill_rect') or node['bounds']
        return [('rect', tuple(rect), 'structures')]
    atoms={str(a['id']):a for a in node['fragment'].get('atoms',())}
    hidden={str(i) for i in node.get('hidden_atom_ids',())}
    if node.get('poseview_mode') == 'hydrophobic_arc' and node.get('arc_points'):
        pts = node['arc_points']
        shapes = [('line', (*a, *b, 3.0), 'structures') for a, b in zip(pts, pts[1:])]
        title = node.get('title') or {}
        if title.get('bounds'):
            shapes.append(('rect', tuple(title['bounds']), 'titles'))
        return shapes
    positions={str(k):p for k,p in node['positions'].items() if str(k) not in hidden}
    if not positions:
        positions={str(k):p for k,p in node['positions'].items()}
    shapes=[]
    degree={str(a):0 for a in positions}
    for a,b,order in node['fragment'].get('bonds',()):
        a,b=str(a),str(b)
        if a in positions and b in positions:
            degree[a]+=1;degree[b]+=1
            try:wide=float(order) in (1.5,2.,3.,4.)
            except (TypeError,ValueError):wide=False
            shapes.append(('line',(*positions[a],*positions[b],4. if wide else 1.8),'structures'))
    ca_label_id = str(node['ribbon_ca_atom_id']) if node.get('ribbon_ca_atom_id') is not None else None
    label_radius = 9.5 if node.get('poseview_mode') else 8.
    for aid,p in positions.items():
        atom=atoms.get(aid,{})
        if str(atom.get('elem','')).upper() in ('H','D','T'):continue
        radius=label_radius if atom.get('elem','').upper()!='C' or not degree[aid] or atom.get('formal_charge') or aid==ca_label_id else 2.5
        shapes.append(('circle',(*p,radius),'structures'))
    for port in node.get('ports',()):
        p=positions.get(str(port.get('inside')))
        if p is not None:
            shapes.extend([('line',(*p,*port['end'],1.8),'structures'),
                           ('circle',(*port['end'],5.),'structures')])
    if not shapes:shapes.append(('rect',tuple(node['bounds']),'structures'))
    title=node.get('title') or {}
    if title.get('bounds'):shapes.append(('rect',tuple(title['bounds']),'titles'))
    return shapes


def _translate(shape,dx,dy):
    kind,p,category=shape
    if kind=='line':p=(p[0]+dx,p[1]+dy,p[2]+dx,p[3]+dy,p[4])
    else:p=(p[0]+dx,p[1]+dy,*p[2:])
    return kind,p,category


def _point_segment(point,a,b):
    vx,vy=b[0]-a[0],b[1]-a[1]
    t=max(0.,min(1.,((point[0]-a[0])*vx+(point[1]-a[1])*vy)/(vx*vx+vy*vy or 1.)))
    return math.hypot(point[0]-a[0]-t*vx,point[1]-a[1]-t*vy)


def _touches(a,b):
    if not _overlap(_shape_box(a),_shape_box(b)):return False
    ka,pa,_=a;kb,pb,_=b
    if ka=='rect' and kb=='rect':return True
    if kb=='circle' and ka!='circle':return _touches(b,a)
    if ka=='circle':
        if kb=='circle':return math.dist(pa[:2],pb[:2])<pa[2]+pb[2]
        if kb=='rect':
            nearest=(max(pb[0],min(pa[0],pb[0]+pb[2])),max(pb[1],min(pa[1],pb[1]+pb[3])))
            return math.dist(pa[:2],nearest)<pa[2]
        return _point_segment(pa[:2],pb[:2],pb[2:4])<pa[2]+pb[4]
    if ka=='rect':return _touches(b,a)
    if kb=='rect':
        r=pa[4];return _segment_box(pa[:2],pa[2:4],(pb[0]-r,pb[1]-r,pb[2]+2*r,pb[3]+2*r))
    a1,a2,b1,b2=pa[:2],pa[2:4],pb[:2],pb[2:4]
    def cross(p,q,r):return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
    if cross(a1,a2,b1)*cross(a1,a2,b2)<=0 and cross(b1,b2,a1)*cross(b1,b2,a2)<=0:return True
    return min(_point_segment(a1,b1,b2),_point_segment(a2,b1,b2),
               _point_segment(b1,a1,a2),_point_segment(b2,a1,a2))<pa[4]+pb[4]


def _index_ink(plan):
    groups=[]
    for item in plan.get('index_entries',()):
        if 'position' in item:
            shapes=[('rect',(*item['position'],item.get('width',145.),item.get('height',22.)),'index')]
            groups.append((_envelope(shapes),shapes))
    trace=plan.get('trace',())
    for a,b in zip(trace,trace[1:]):
        if not b.get('break_before') and a.get('segment')==b.get('segment'):
            shapes=[('line',(*a['point'],*b['point'],2.),'index')]
            groups.append((_envelope(shapes),shapes))
    return groups


def _contact_ink(contact,lines=True):
    shapes=[('circle',(*contact['label'],contact.get('radius',14.)+1.),'index')]
    if lines:
        shapes.extend(('line',(*a,*b,1.),'lines') for a,b in zip(contact['points'],contact['points'][1:]))
    return _envelope(shapes),shapes


def _collision_report(shapes,groups):
    report=dict(count=0,structures=0,titles=0,index=0,lines=0)
    bounds=_envelope(shapes)
    shape_boxes=[(_shape_box(s),s) for s in shapes]
    for box,obstacles in groups:
        if not _overlap(bounds,box):continue
        hits=set()
        for a_box,a in shape_boxes:
            if not _overlap(a_box,box):continue
            for b in obstacles:
                category=b[2] if b[2] in ('index','lines') else 'titles' if 'titles' in (a[2],b[2]) else 'structures'
                if category not in hits and _touches(a,b):hits.add(category)
        for category in hits:report[category]+=1
    report['count']=sum(v for k,v in report.items() if k!='count')
    return report


def _constrain(shapes,width,height,dx,dy):
    dx,dy=_finite_delta(dx,dy)
    x,y,w,h=_envelope(shapes)
    # Include zero even for an imperfect auto-layout. First press never snaps
    # an existing drawing; movements cannot make an existing overshoot worse.
    return (max(min(0.,1.-x),min(max(0.,width-1.-x-w),dx)),
            max(min(0.,1.-y),min(max(0.,height-1.-y-h),dy)))


def _progress(contact):
    points=[tuple(p) for p in contact['points']]
    stored=contact.get('_edit_progress')
    if stored is not None:return stored
    lengths=[0.]
    for a,b in zip(points,points[1:]):lengths.append(lengths[-1]+math.dist(a,b))
    total=lengths[-1]
    fractions=[v/total if total>1.e-12 else i/max(1,len(points)-1) for i,v in enumerate(lengths)]
    def at(point):
        closest=(float('inf'),.5)
        for i,(a,b) in enumerate(zip(points,points[1:])):
            vx,vy=b[0]-a[0],b[1]-a[1]
            t=max(0.,min(1.,((point[0]-a[0])*vx+(point[1]-a[1])*vy)/(vx*vx+vy*vy or 1.)))
            projection=(a[0]+t*vx,a[1]+t*vy)
            closest=min(closest,(math.dist(point,projection),fractions[i]+t*(fractions[i+1]-fractions[i])))
        return closest[1]
    return dict(points=fractions,label=at(contact['label']),leader=[at(p) for p in contact.get('number_leader',())])


def _nearest_path(point,points):
    nearest=(float('inf'),tuple(point))
    for a,b in zip(points,points[1:]):
        vx,vy=b[0]-a[0],b[1]-a[1]
        t=max(0.,min(1.,((point[0]-a[0])*vx+(point[1]-a[1])*vy)/(vx*vx+vy*vy or 1.)))
        projection=(a[0]+t*vx,a[1]+t*vy)
        nearest=min(nearest,(math.dist(point,projection),projection))
    return nearest


def _deform(contact,left_delta,right_delta,width,height):
    # Raw geometry and fixed weights survive clipping. Repeated dragging and
    # project replay therefore use the same absolute deformation, and moving
    # back can reveal bends/labels that temporarily reached the canvas edge.
    origin=contact.get('_edit_origin') or {key:deepcopy(contact[key]) for key in
            ('points','label','label_bounds','number_leader','number_offset','hydrophobic_arc') if key in contact}
    previous=contact.get('_edit_delta',((0.,0.),(0.,0.)))
    left_delta=tuple(a+b for a,b in zip(previous[0],left_delta))
    right_delta=tuple(a+b for a,b in zip(previous[1],right_delta))
    progress=_progress(contact)
    def shifted(point,t):
        return tuple(point[i]+left_delta[i]*(1.-t)+right_delta[i]*t for i in (0,1))
    def clip(point):
        return (max(1.,min(width-1.,point[0])),max(1.,min(height-1.,point[1])))
    raw_points=[shifted(p,t) for p,t in zip(origin['points'],progress['points'])]
    points=[p if i in (0,len(raw_points)-1) else clip(p) for i,p in enumerate(raw_points)]
    label=shifted(origin['label'],progress['label']);old=origin['label_bounds']
    box=(old[0]+label[0]-origin['label'][0],old[1]+label[1]-origin['label'][1],*old[2:])
    x=max(1.,min(max(1.,width-1.-box[2]),box[0]))
    y=max(1.,min(max(1.,height-1.-box[3]),box[1]))
    label=(label[0]+x-box[0],label[1]+y-box[1])
    result=dict(contact,points=points,label=label,label_bounds=(x,y,*old[2:]),_edit_progress=progress,
                _edit_origin=origin,_edit_delta=(left_delta,right_delta))
    if origin.get('hydrophobic_arc'):
        adx = right_delta[0] if any(right_delta) else left_delta[0]
        ady = right_delta[1] if any(right_delta) else left_delta[1]
        result['hydrophobic_arc'] = [clip((p[0] + adx, p[1] + ady)) for p in origin['hydrophobic_arc']]
        arc_mid = result['hydrophobic_arc'][len(result['hydrophobic_arc']) // 2]
        result['label'] = arc_mid
        result['label_bounds'] = (arc_mid[0] - old[2] * 0.5, arc_mid[1] - old[3] * 0.5, old[2], old[3])
    result.pop('number_leader',None);result.pop('number_offset',None)
    if origin.get('number_leader'):
        leader=[clip(shifted(p,t)) for p,t in zip(origin['number_leader'],progress['leader'])]
        leader[-1]=label
        result.update(number_offset=True,number_leader=leader)
    elif not origin.get('hydrophobic_arc'):
        distance,projection=_nearest_path(label,points)
        if distance>1.:
            result.update(number_offset=True,number_leader=[projection,label])
    return result


def _reroute(plan):
    """Compatibility hook: manual edits no longer force obstacle routing."""
    return plan


def apply_positions(base, offsets, straight=()):
    """Replay free manual offsets deterministically, constrained only to canvas."""
    plan = bind_occurrences(deepcopy(base))
    if straight:
        from .diagram_arrange import direct_contact
        plan['contacts']=[direct_contact(c) if c['index'] in straight else c
                          for c in plan.get('contacts',())]
    nodes = plan.get('fragments',())
    actual={}
    for node in nodes:
        delta=offsets.get(occurrence(node),(0.,0.))
        if not isinstance(delta,(list,tuple)) or len(delta)!=2:
            raise ValueError('残基排布位置无效。')
        delta=_constrain(_node_ink(node),plan['width'],plan['height'],*delta)
        actual[occurrence(node)]=delta
        if any(delta):
            _move(node,*delta)
            if node.get('pill_rect'):
                pr=node['pill_rect']
                node['pill_rect']=(pr[0]+delta[0],pr[1]+delta[1],pr[2],pr[3])
            for badge in node.get('hydrophobic_badges') or ():
                _shift_badge(badge,*delta)
            if node.get('arc_points'):
                node['arc_points'] = [(p[0]+delta[0], p[1]+delta[1]) for p in node['arc_points']]
            if node.get('ribbon_stem'):
                sa, sb = node['ribbon_stem']
                node['ribbon_stem'] = ((sa[0]+delta[0], sa[1]+delta[1]), (sb[0]+delta[0], sb[1]+delta[1]))
    if offsets:
        for i,contact in enumerate(plan.get('contacts',())):
            left,right=contact['ligand_occurrence'],contact['receptor_occurrence']
            if any(actual[left]) or any(actual[right]):
                plan['contacts'][i]=_deform(contact,actual[left],actual[right],plan['width'],plan['height'])
        # Diagnostics are advisory. Overlap never changes or rejects a drawing.
        groups=[(_envelope(_node_ink(n)),_node_ink(n)) for n in nodes]
        fixed=_index_ink(plan)
        report=dict(count=0,structures=0,titles=0,index=0,lines=0)
        for i,node in enumerate(nodes):
            contacts=[_contact_ink(c,occurrence(node) not in (c['ligand_occurrence'],c['receptor_occurrence']))
                      for c in plan.get('contacts',())]
            current=_collision_report(groups[i][1],groups[i+1:]+fixed+contacts)
            for key in report:report[key]+=current[key]
        plan.setdefault('diagnostics',{}).update(manual_overlap=report,route_obstacles=report['lines'],
                route_obstacles_after=report['lines'],label_bounds=[c['label_bounds'] for c in plan.get('contacts',())])
    plan['edited']=bool(offsets or straight)
    return plan


class FragmentDragPreview:
    """Cheap, detached geometry for a single drag, without routing or history.

    The existing path is deformed by the endpoint displacement, interpolated
    along its arc length. Straight paths therefore remain straight, while both
    atom and centroid endpoints follow the exact rigid fragment translation.
    Overlap is advisory; the canvas edge is the only movement constraint.
    """
    def __init__(self, plan, key):
        self.width, self.height = plan['width'], plan['height']
        nodes = plan.get('fragments', ())
        node = next((n for n in nodes if occurrence(n) == key), None)
        if node is None:
            raise ValueError('残基不属于当前结构图。')
        self.ink = _node_ink(node)
        body=[s for s in self.ink if s[2]!='titles']
        self.bounds = (_envelope(body),tuple((node.get('title') or {}).get('bounds') or node['bounds']))
        self.obstacles = []
        for other in nodes:
            if other is not node:
                ink=_node_ink(other)
                self.obstacles.append((_envelope(ink),ink))
        self.obstacles += _index_ink(plan)
        self.contacts = []
        self.contact_deltas = []
        by_occurrence = {occurrence(n):n for n in nodes}
        for contact in plan.get('contacts', ()):
            left = by_occurrence.get(contact.get('ligand_occurrence'))
            right = by_occurrence.get(contact.get('receptor_occurrence'))
            if left is None or right is None:
                left, right = _pair(contact, nodes)
            start, end = float(occurrence(left) == key), float(occurrence(right) == key)
            if not (start or end):
                self.obstacles.append(_contact_ink(contact))
                continue
            # Keep the first element compatible with the GUI's rollback loop.
            self.contacts.append((contact,))
            self.contact_deltas.append((start,end))

    def constrain(self,dx,dy):
        """Return the feasible delta, including zero for imperfect auto plans."""
        return _constrain(self.ink,self.width,self.height,dx,dy)

    def geometry(self, dx, dy):
        requested=_finite_delta(dx,dy)
        dx,dy=self.constrain(*requested)
        clamped=any(abs(a-b)>1.e-9 for a,b in zip(requested,(dx,dy)))
        contacts = []
        for (contact,), (left,right) in zip(self.contacts,self.contact_deltas):
            contacts.append(_deform(contact,(dx*left,dy*left),(dx*right,dy*right),self.width,self.height))
        overlap=_collision_report([_translate(s,dx,dy) for s in self.ink],
                self.obstacles+[_contact_ink(c,False) for c in contacts])
        warning='已到画布边界。' if clamped else ''
        if overlap['count']:warning+=(' ' if warning else '')+'存在结构、名称、编号或连线交叠；仍可放置。'
        return dict(contacts=contacts,valid=True,delta=(dx,dy),clamped=clamped,warning=warning,overlap=overlap)


class DiagramEditor:
    """Small undo history of drawing offsets, scoped to one complete overview."""
    def __init__(self,base,state=None):
        self.base=bind_occurrences(deepcopy(base))
        self.offsets={}
        self.locked=set()
        self.straight=set()
        self.undo_stack=[]
        self.redo_stack=[]
        self.plan=deepcopy(self.base)
        if state:
            self.restore(state)

    def snapshot(self):
        state=dict(version=1,offsets={key:list(value) for key,value in self.offsets.items()},locked=sorted(self.locked))
        if self.straight:state['straight_contacts']=sorted(self.straight)
        return state

    def restore(self,state):
        if not isinstance(state,dict) or not isinstance(state.get('offsets',{}),dict) or not isinstance(state.get('locked',[]),(list,tuple,set)):
            raise ValueError('保存的残基排布格式无效。')
        valid={occurrence(n) for n in self.base.get('fragments',())}
        offsets={}
        for key,value in (state.get('offsets') or {}).items():
            if str(key) in valid:
                if not isinstance(value,(list,tuple)) or len(value)!=2:
                    raise ValueError('保存的残基位置无效。')
                offsets[str(key)]=tuple(value)
        nodes={occurrence(n):n for n in self.base.get('fragments',())}
        offsets={key:_constrain(_node_ink(nodes[key]),self.base['width'],self.base['height'],*value)
                 for key,value in offsets.items()}
        straight=state.get('straight_contacts',[])
        if not isinstance(straight,(list,tuple)) or any(not isinstance(i,int) or isinstance(i,bool) for i in straight):
            raise ValueError('保存的局部连线路径无效。')
        valid_indices={c['index'] for c in self.base.get('contacts',())}
        straight=set(straight)&valid_indices
        plan=apply_positions(self.base,offsets,straight)
        self.offsets,self.plan=offsets,plan
        self.straight=straight
        self.locked={str(k) for k in state.get('locked',()) if str(k) in valid}

    def move(self,key,dx,dy):
        if key in self.locked:
            raise ValueError('这个残基的位置已锁定。')
        if key not in {occurrence(n) for n in self.base.get('fragments',())}:
            raise ValueError('残基不属于当前结构图。')
        node=next(n for n in self.plan['fragments'] if occurrence(n)==key)
        dx,dy=_constrain(_node_ink(node),self.plan['width'],self.plan['height'],dx,dy)
        if abs(dx)+abs(dy)<1.e-10:return self.plan
        offsets=dict(self.offsets)
        old=offsets.get(key,(0.,0.))
        offsets[key]=(old[0]+dx,old[1]+dy)
        plan=apply_positions(self.base,offsets,self.straight)
        self.undo_stack.append(self.snapshot())
        self.undo_stack=self.undo_stack[-40:]
        self.redo_stack=[]
        self.offsets,self.plan=offsets,plan
        return plan

    def arrange(self,keys):
        """One reversible local operation; all other manual positions stay put."""
        from .diagram_arrange import arrange_local
        report=arrange_local(self.plan,keys,self.locked)
        if not report['deltas'] and not report['straight']:
            return report
        state=self.snapshot();offsets=dict(self.offsets)
        for key,delta in report['deltas'].items():
            offsets[key]=tuple(a+b for a,b in zip(offsets.get(key,(0.,0.)),delta))
        straight=self.straight|report['straight']
        plan=apply_positions(self.base,offsets,straight)
        from .diagram_arrange import layout_cost
        actual=layout_cost(plan)
        if actual>report['before']+1.e-7:
            return dict(report,deltas={},straight=set(),after=report['before'])
        report['after']=actual
        self.undo_stack=(self.undo_stack+[state])[-40:];self.redo_stack=[]
        self.offsets,self.straight,self.plan=offsets,straight,plan
        return report

    def toggle_lock(self,key):
        if key not in {occurrence(n) for n in self.base.get('fragments',())}:
            return
        self.undo_stack.append(self.snapshot()); self.redo_stack=[]
        self.locked.symmetric_difference_update({key})

    def toggle_locks(self,keys):
        valid={occurrence(n) for n in self.base.get('fragments',())}
        keys=set(keys)&valid
        if not keys:return
        self.undo_stack=(self.undo_stack+[self.snapshot()])[-40:];self.redo_stack=[]
        if keys<=self.locked:self.locked.difference_update(keys)
        else:self.locked.update(keys)

    def undo(self):
        if self.undo_stack:
            self.redo_stack.append(self.snapshot()); self.restore(self.undo_stack.pop())
        return self.plan

    def redo(self):
        if self.redo_stack:
            self.undo_stack.append(self.snapshot()); self.restore(self.redo_stack.pop())
        return self.plan

    def reset(self):
        self.undo_stack.append(self.snapshot()); self.redo_stack=[]
        self.offsets={}; self.locked=set(); self.straight=set(); self.plan=deepcopy(self.base)
        return self.plan


def visible_plan(plan,indices,stable=True):
    """Hide unmatched contacts without changing chemical drawing positions."""
    result=deepcopy(plan)
    selected=set(indices)
    result['contacts']=[c for c in result.get('contacts',()) if c['index'] in selected]
    result['index_entries']=[c for c in result.get('index_entries',()) if c['index'] in selected]
    active={c.get(side) for c in result['contacts'] for side in ('ligand_occurrence','receptor_occurrence')}
    if stable:
        for node in result.get('fragments',()):
            node['inactive']=occurrence(node) not in active
    result['stable_layout']=stable
    return result
