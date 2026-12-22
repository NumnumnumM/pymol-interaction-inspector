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
from types import MappingProxyType
from .science_io import atomic_text
from .engine import AnalysisCancelled, _METALS, _prepare, _selected_endpoints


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
    metals_a = {aid for aid in a.intersection(active) if active[aid]['elem'] in _METALS}
    metals_b = {aid for aid in b.intersection(active) if active[aid]['elem'] in _METALS}
    active_a = _selected_endpoints(a, active, {}) | metals_a
    active_b = _selected_endpoints(b, active, {}) | metals_b
    if not active_a or not active_b:
        raise ValueError('该构象至少一侧缺少可用重原子或金属离子。')
    payload = dict(atoms=[[a.get(k, '') for k in keys] for a in sorted(atoms.values(), key=lambda a: a['id'])
                          if a['id'] in context],
                   ids_a=sorted(structure['ids_a']), ids_b=sorted(structure['ids_b']),
                   active_a=sorted(active_a),active_b=sorted(active_b),
                   active_context=sorted(context.intersection(active)),
                   bonds=sorted((min(a,b), max(a,b), order) for a,b,order in structure.get('bonds', [])
                                if a in context and b in context))
    return hashlib.sha256(json.dumps(payload, sort_keys=True, allow_nan=False).encode('utf-8')).hexdigest()


_COMPACT_TOKEN = object()


_STAMP_CACHE = {}


def _analysis_stamp(record):
    state = record.get('state')
    params = record.get('parameters', {})
    rules = record.get('rules_version')
    if (type(state) is int and type(params) is dict
            and all(type(k) is str and type(v) in (str, int, float, bool, type(None)) for k, v in params.items())
            and (rules is None or type(rules) is str)):
        cache_key = (rules, tuple(sorted((k, type(v), v) for k, v in params.items())))
        cached = _STAMP_CACHE.get(cache_key)
        if cached is None:
            params_json = json.dumps(params, sort_keys=True, ensure_ascii=False,
                                     allow_nan=False, separators=(',', ':'))
            rules_json = json.dumps(rules, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
            cached = (params_json, rules_json)
            if len(_STAMP_CACHE) > 128:
                _STAMP_CACHE.clear()
            _STAMP_CACHE[cache_key] = cached
        payload = '[{},{},{}]'.format(state, cached[0], cached[1]).encode('utf-8')
        return hashlib.sha256(payload).digest()
    data = (state, params, rules)
    return hashlib.sha256(json.dumps(data, sort_keys=True, ensure_ascii=False,
                                    allow_nan=False, separators=(',', ':')).encode('utf-8')).digest()


class _CompactRecord(dict):
    """An internally captured frame; serialized dictionaries cannot claim it.

    The ordinary computed result is retained for later 3-D replay. Only the
    identities actually used by its contacts are needed by the statistics;
    retaining all atom dictionaries, coordinates and bonds for each frame is
    unnecessary. Private metadata is immutable and survives legitimate copies.
    """
    __slots__ = ('_token', '_topology', '_residues', '_stamp', '_capture_error')

    def __deepcopy__(self, memo):
        copied = type(self)()
        memo[id(self)] = copied
        copied.update(deepcopy(dict(self), memo))
        for field in self.__slots__:
            setattr(copied, field, getattr(self, field))
        return copied


def _clone_plain_computed(value):
    kind = type(value)
    if kind in (str, int, float, bool, type(None)):
        return value
    if kind is list:
        return [_clone_plain_computed(item) for item in value]
    if kind is dict:
        return {k: _clone_plain_computed(v) for k, v in value.items()}
    return deepcopy(value)


def compact_record(prepared, computed, name=None, *, topology_cache=None, copy_computed=True):
    """Capture a plain-data computed frame without its full molecular snapshot.

    This function makes no PyMOL calls and is safe in the calculation worker.
    Topology and atom availability use exactly the legacy statistics check.
    A bad capture is retained as an invalid frame at aggregation time rather
    than becoming an apparent frame with zero contacts.
    """
    if copy_computed:
        record = _CompactRecord({key: _clone_plain_computed(value) for key, value in computed.items()
                                 if key != 'chemical_structure'})
    else:
        record = _CompactRecord({key: value for key, value in computed.items()
                                 if key != 'chemical_structure'})
    record.update(status='complete', state=int(prepared['state']),
                  label=str(name if name is not None else 'state '+str(prepared['state'])),
                  selection_a=prepared.get('selection_a', ''),
                  selection_b=prepared.get('selection_b', ''),
                  water_selection=prepared.get('water_selection'),
                  rules_version=computed.get('rules_version', '1.1.0'))
    if prepared.get('source_signature') is not None:
        record['source_signature'] = prepared['source_signature']
    record._token, record._topology = _COMPACT_TOKEN, None
    record._residues = MappingProxyType({})
    record._stamp, record._capture_error = None, ''
    try:
        structure = {key: prepared[key] for key in ('atoms', 'bonds', 'ids_a', 'ids_b')}
        structure['nonzero_scopes'] = prepared.get('nonzero_scopes', ())
        if topology_cache is None:
            record._topology = topology_signature(structure, record.get('parameters'))
        else:
            # Only the worker's private, exact-metadata cache is accepted here;
            # no serialized frame tag can bypass normal topology validation.
            from .trajectory_engine import TrajectoryChemistryCache
            if not isinstance(topology_cache, TrajectoryChemistryCache):
                raise TypeError('无效的构象化学缓存。')
            record._topology = topology_cache.topology_signature(prepared, record.get('parameters'))
        atom_ids = {aid for row in record['interactions'] for side in ('a_ids', 'b_ids')
                    for aid in row[side]}
        from .trajectory_data import SealedAtoms
        if type(prepared['atoms']) is SealedAtoms:
            residues = prepared['atoms'].topology.residues
            record._residues = MappingProxyType({aid: residues[aid] for aid in atom_ids})
        else:
            atoms = {atom['id']: atom for atom in prepared['atoms']}
            record._residues = MappingProxyType({aid: residue_key(atoms[aid]) for aid in atom_ids})
        record._stamp = _analysis_stamp(record)
    except (ValueError, TypeError, KeyError) as error:
        record._capture_error = str(error)
    return record


def _frame_input(record):
    if (isinstance(record, _CompactRecord) and record._token is _COMPACT_TOKEN
            and 'chemical_structure' not in record):
        if record._capture_error:
            raise ValueError(record._capture_error)
        if _analysis_stamp(record) != record._stamp:
            raise ValueError('精简构象的状态或分析元数据已被修改，请重新统计。')
        return record._topology, record._residues
    # Do not accept an external topology-signature field as proof that a
    # structure was checked. Historical/imported full records are rechecked.
    structure = record['chemical_structure']
    signature = topology_signature(structure, record.get('parameters'))
    return signature, {a['id']: residue_key(a) for a in structure['atoms']}


def _frame_values(record, residues):
    values = {}
    for index, row in enumerate(record['interactions']):
        if row['status'] not in ('candidate', 'matched'):
            raise ValueError('接触证据状态无效。')
        aa = {residues[aid] for aid in row['a_ids']}
        bb = {residues[aid] for aid in row['b_ids']}
        distance = float(row['distance'])
        if not isfinite(distance) or distance < 0:
            raise ValueError('接触距离无效。')
        for a in aa:
            for b in bb:
                key = (a, b, row['type'], row['status'])
                old = values.get(key)
                if old is None or distance < old['distance']:
                    values[key] = dict(distance=distance, index=index)
    return values


def aggregate_ensemble(records, *, progress=None, cancelled=None):
    """Aggregate complete compatible states; failed/incompatible states stay NA.

    Reads input without copying full source structures. A sparse occurrence
    index is built once, so each feature no longer rescans every frame's
    contact dictionary. Full output matrices and exact medians are retained.
    """
    frames, features, reference, params, rules = [], defaultdict(list), None, None, None
    seen, denominator, last_progress, last_message = set(), 0, -1, None
    total = len(records) if hasattr(records, '__len__') else None

    def check_cancel():
        if cancelled is not None and cancelled():
            raise AnalysisCancelled('构象统计已取消。')

    def report(percent, message):
        nonlocal last_progress, last_message
        check_cancel()
        if progress is not None and (percent > last_progress or message != last_message):
            last_progress, last_message = percent, message
            progress(percent, message)

    report(0, '汇总构象接触')
    for position, record in enumerate(records):
        check_cancel()
        state = int(record['state'])
        if state < 1 or state in seen:
            raise ValueError('构象编号须为互不重复的正整数。')
        seen.add(state)
        err = record.get('error', '')
        frame = dict(state=state, status=record.get('status', 'error'),
                     error=err if type(err) is str else deepcopy(err))
        if frame['status'] == 'complete':
            try:
                signature, residues = _frame_input(record)
                if reference is not None and signature != reference:
                    raise ValueError('所选原子、残基或键连接发生变化；该构象不计入分母。')
                if reference is not None and record.get('parameters', {}) != params:
                    raise ValueError('分析参数不同；该构象不计入分母。')
                if reference is not None and record.get('rules_version') != rules:
                    raise ValueError('分析规则版本不同；该构象不计入分母。')
                values = _frame_values(record, residues)
                if reference is None:
                    raw_params = record.get('parameters', {})
                    params = (dict(raw_params) if type(raw_params) is dict
                              and all(type(v) in (str, int, float, bool, type(None)) for v in raw_params.values())
                              else deepcopy(raw_params))
                    reference, rules = signature, record.get('rules_version')
                denominator += 1
                for key, value in values.items():
                    features[key].append((position, state, value['distance'], value['index']))
            except (ValueError, TypeError, KeyError) as error:
                frame.update(status='invalid', error=str(error))
        frames.append(frame)
        if total and position % 64 == 0:
            report(min(69, int(70*(position+1)/total)), '汇总构象接触')
    report(70, '生成出现率与距离统计')
    base_values = [0 if frame['status'] == 'complete' else None for frame in frames]
    rows = []
    for number, key in enumerate(sorted(features)):
        check_cancel()
        a, b, kind, status = key
        observations = features[key]
        distances = [observation[2] for observation in observations]
        state_values = base_values.copy()
        occurrences = []
        for frame_index, state, distance, index in observations:
            if len(occurrences) % 256 == 0:
                check_cancel()
            state_values[frame_index] = 1
            occurrences.append(dict(state=state, distance=distance, index=index))
        rows.append(dict(a_residue=list(a), b_residue=list(b), type=kind, status=status,
            frames_present=len(observations), valid_frames=denominator,
            frequency=len(observations)/denominator if denominator else None,
            minimum=min(distances), median=median(distances), maximum=max(distances),
            distance_definition='minimum reported distance per valid state for this pair/type/status',
            state_values=state_values, occurrences=occurrences))
        report(70+int(30*(number+1)/max(1, len(features))), '生成出现率与距离统计')
    report(100, '构象统计完成')
    return dict(schema_version=1, states=[frame['state'] for frame in frames], total_frames=len(frames),
                valid_frames=denominator, invalid_frames=len(frames)-denominator,
                frames=frames, rows=rows, parameters=params or {}, rules_version=rules,
                topology_signature=reference,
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
