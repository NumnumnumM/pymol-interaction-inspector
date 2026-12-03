"""Pure multi-state contact statistics, with missing frames kept as NA.

Distances are per-frame minimum *reported* distances for a residue pair, type
and evidence status. Frame frequency is not crystallographic atom occupancy,
binding probability or affinity. An ensemble need not be a time trajectory.
"""
from collections import defaultdict
from copy import deepcopy
import csv
import hashlib
import json
from math import isfinite
from pathlib import Path
from statistics import median
from .science_io import atomic_text
from .engine import _prepare, _selected_endpoints


def residue_key(atom):
    return tuple(str(atom.get(k) or '') for k in ('object', 'segi', 'chain', 'resi', 'resn'))


def topology_signature(structure, parameters=None):
    """Compare identity, selection and chemistry while deliberately excluding xyz."""
    atoms = {a['id']: a for a in structure['atoms']}
    selected = set(structure['ids_a']) | set(structure['ids_b'])
    if not selected or not selected.issubset(atoms):
        raise ValueError('构象的所选原子身份不完整。')
    keys = ('id', 'object', 'segi', 'chain', 'resi', 'resn', 'name', 'elem', 'alt', 'formal_charge')
    # Non-selected residue context can determine donors, charges and bonds.
    # Solvent search shells may legitimately contain different waters per
    # state, so only selected waters enter the topology comparison.
    waters = {'HOH','WAT','SOL','DOD','H2O','TIP3','TIP3P'}
    context = {aid for aid,a in atoms.items() if aid in selected or str(a.get('resn','')).upper() not in waters}
    a,b=set(structure['ids_a']),set(structure['ids_b'])
    active,_ = _prepare(structure['atoms'],structure.get('bonds',[]),a,b,[],
        (parameters or {}).get('occupancy_policy','auto'),
        {tuple(scope) for scope in structure.get('nonzero_scopes',[])})
    active_a=_selected_endpoints(a,active,{})
    active_b=_selected_endpoints(b,active,{})
    if not active_a or not active_b:
        raise ValueError('该构象至少一侧缺少可用重原子。')
    payload = dict(atoms=[[a.get(k, '') for k in keys] for a in sorted(atoms.values(), key=lambda a: a['id'])
                          if a['id'] in context],
                   ids_a=sorted(structure['ids_a']), ids_b=sorted(structure['ids_b']),
                   active_a=sorted(active_a),active_b=sorted(active_b),
                   active_context=sorted(context.intersection(active)),
                   bonds=sorted((min(a,b), max(a,b), order) for a,b,order in structure.get('bonds', [])
                                if a in context and b in context))
    return hashlib.sha256(json.dumps(payload, sort_keys=True, allow_nan=False).encode('utf-8')).hexdigest()


def aggregate_ensemble(records):
    """Aggregate complete compatible states; failed/incompatible states stay NA."""
    frames, features, reference, params, rules = [], {}, None, None, None
    seen = set()
    for raw in records:
        record = deepcopy(raw)
        state = int(record['state'])
        if state < 1 or state in seen:
            raise ValueError('构象编号须为互不重复的正整数。')
        seen.add(state)
        frame = dict(state=state, status=record.get('status', 'error'), error=record.get('error', ''), values={})
        if frame['status'] == 'complete':
            try:
                structure = record['chemical_structure']
                signature = topology_signature(structure,record.get('parameters'))
                if reference is not None and signature != reference:
                    raise ValueError('所选原子、残基或键连接发生变化；该构象不计入分母。')
                if reference is not None and record.get('parameters', {}) != params:
                    raise ValueError('分析参数不同；该构象不计入分母。')
                if reference is not None and record.get('rules_version') != rules:
                    raise ValueError('分析规则版本不同；该构象不计入分母。')
                atoms = {a['id']: a for a in structure['atoms']}
                for index, row in enumerate(record['interactions']):
                    if row['status'] not in ('candidate', 'matched'):
                        raise ValueError('接触证据状态无效。')
                    aa = {residue_key(atoms[i]) for i in row['a_ids']}
                    bb = {residue_key(atoms[i]) for i in row['b_ids']}
                    distance = float(row['distance'])
                    if not isfinite(distance) or distance < 0:
                        raise ValueError('接触距离无效。')
                    for a in aa:
                        for b in bb:
                            key = (a, b, row['type'], row['status'])
                            old = frame['values'].get(key)
                            if old is None or distance < old['distance']:
                                frame['values'][key] = dict(distance=distance, index=index)
                if reference is None:
                    reference, params, rules = signature, record.get('parameters', {}), record.get('rules_version')
            except (ValueError, TypeError, KeyError) as error:
                frame.update(status='invalid', error=str(error), values={})
        frames.append(frame)
    valid = [frame for frame in frames if frame['status'] == 'complete']
    denominator = len(valid)
    for frame in valid:
        for key in frame['values']:
            features[key] = None
    rows = []
    for key in sorted(features):
        a, b, kind, status = key
        observations = [(f['state'], f['values'][key]) for f in valid if key in f['values']]
        distances = [v['distance'] for _, v in observations]
        rows.append(dict(a_residue=list(a), b_residue=list(b), type=kind, status=status,
            frames_present=len(observations), valid_frames=denominator,
            frequency=len(observations)/denominator if denominator else None,
            minimum=min(distances), median=median(distances), maximum=max(distances),
            distance_definition='minimum reported distance per valid state for this pair/type/status',
            state_values=[None if f['status'] != 'complete' else int(key in f['values']) for f in frames],
            occurrences=[dict(state=s, **value) for s,value in observations]))
    return dict(schema_version=1, states=[f['state'] for f in frames], total_frames=len(frames),
                valid_frames=denominator, invalid_frames=len(frames)-denominator,
                frames=[dict(state=f['state'], status=f['status'], error=f['error']) for f in frames],
                rows=rows, parameters=params or {}, rules_version=rules, topology_signature=reference,
                interpretation='出现率仅指有效构象中满足同一规则的比例；不是原子占有率、结合概率或亲和力。')


def export_ensemble(result, path):
    path = Path(path)
    if path.suffix.lower() == '.json':
        with atomic_text(path) as handle:
            json.dump(result,handle,ensure_ascii=False,indent=2,allow_nan=False)
        return
    with atomic_text(path,'utf-8-sig') as handle:
        writer = csv.writer(handle)
        writer.writerow(['A_object','A_segment','A_chain','A_position','A_residue',
                         'B_object','B_segment','B_chain','B_position','B_residue',
                         'type','evidence','frames_present','valid_frames','frequency',
                         'min_distance_A','median_distance_A','max_distance_A',
                         *['state_'+str(s) for s in result['states']]])
        for row in result['rows']:
            writer.writerow([*row['a_residue'], *row['b_residue'], row['type'], row['status'],
                             row['frames_present'], row['valid_frames'], row['frequency'],
                             row['minimum'], row['median'], row['maximum'],
                             *['NA' if v is None else v for v in row['state_values']]])
    status_path = path.with_name(path.stem+'_states.csv')
    with atomic_text(status_path,'utf-8-sig') as handle:
        writer = csv.writer(handle)
        writer.writerow(['state','status','reason','valid_frames','total_frames'])
        for frame in result['frames']:
            writer.writerow([frame['state'],frame['status'],frame['error'],result['valid_frames'],result['total_frames']])
