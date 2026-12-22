"""Auditable multi-ligand contact matrix in reference receptor coordinates.

Cells preserve type AND evidence state. Missing correspondence or incompatible
rules is NA even when neither source has a contact. No source coordinates are
transformed and no ligand atom correspondence or affinity is inferred.
"""
from copy import deepcopy
import csv
import json
import os
from pathlib import Path
import tempfile

from .comparison import ComparisonError, contact_fingerprint, DISTANCE_DEFINITIONS
from .cross_comparison import comparison_blocker, comparison_label
from .residue_mapping import _extract_receptor_features, plan_mapping

KINDS = ('hbond', 'hydrophobic', 'salt_bridge', 'pi_stacking', 'cation_pi',
         'water_bridge', 'halogen_bond', 'metal_coordination')
TYPE_NAMES = dict(zip(KINDS, ('氢键', '疏水', '盐桥', 'π–π', '阳离子–π', '水桥', '卤键', '金属配位')))


def _groups(record):
    groups = contact_fingerprint(record)
    if any(key[-2] not in KINDS for key in groups):
        raise ComparisonError('接触包含不支持的相互作用类型，不能按空白显示。')
    by_residue = {}
    for key, value in groups.items():
        by_residue.setdefault(key[:5], []).append(dict(
            type=key[-2], status=key[-1], count=value['count'],
            nearest_distance=value['nearest_distance'], source_rows=list(value['rows']),
            distance_definition=DISTANCE_DEFINITIONS[key[-2]]))
    for value in by_residue.values():
        value.sort(key=lambda feature: (KINDS.index(feature['type']), feature['status']))
    return by_residue


def feature_set(cell):
    """Existence, not count or distance, defines shared / changed features."""
    return frozenset((f['type'], f['status']) for f in cell['features'])


def _receptor_identity(record):
    """Content key for receptor-side chemistry/membership (ignoring ligand-only atoms/state)."""
    structure = record.get('chemical_structure') or {}
    atoms = structure.get('atoms')
    if not isinstance(atoms, list):
        return None
    ids_a = structure.get('ids_a') or ()
    ids_b = set(structure.get('ids_b') or ())
    if not ids_a:
        return None
    rec_atoms = []
    rec_ids = set()
    for atom in atoms:
        aid = atom.get('id')
        if aid not in ids_b:
            rec_ids.add(aid)
            rec_atoms.append((
                aid, atom.get('object'), atom.get('segi'), atom.get('chain'),
                atom.get('resi'), atom.get('resn'), atom.get('name'), atom.get('elem'),
                atom.get('alt'), tuple(atom.get('coord') or ()),
                atom.get('formal_charge'), atom.get('occupancy'),
                atom.get('is_protein'), atom.get('donor'), atom.get('acceptor'),
            ))
    if not set(ids_a).issubset(rec_ids):
        return None
    rec_bonds = tuple(sorted(
        (min(a, b), max(a, b), o)
        for a, b, o in (structure.get('bonds') or ())
        if a in rec_ids and b in rec_ids
    ))
    policy = (record.get('parameters') or {}).get('occupancy_policy', 'auto')
    scopes = tuple(sorted(tuple(s) for s in (structure.get('nonzero_scopes') or ())))
    return (tuple(rec_atoms), rec_bonds, tuple(sorted(ids_a)), scopes, policy)


def _clone_features(features):
    return [dict(feature, source_rows=list(feature['source_rows'])) for feature in features]


def build_fingerprint(records, reference_index=0, chain_maps=None):
    """Build all reference residues, including correctly unavailable blanks.

    ``chain_maps`` maps input record indices to explicit chain dictionaries.
    Maps are always checked again by plan_mapping; serialized mapping status
    cannot be used to bypass chemistry or sequence ambiguity checks.
    A blocked target remains an explicit NA column; an invalid reference fails.
    """
    records = list(records)
    if len(records) < 2 or not isinstance(reference_index, int) or not 0 <= reference_index < len(records):
        raise ComparisonError('请选择参考体系和至少另一个已分析体系。')
    reference = records[reference_index]
    blocker = comparison_blocker(reference, reference)
    if blocker:
        raise ComparisonError('参考体系无效：' + blocker)
    reference_groups = _groups(reference)
    ref_chains, ref_sites = _extract_receptor_features(reference)
    if not ref_chains:
        raise ComparisonError('受体 A 中没有可用于对应的蛋白残基。请选择蛋白作为受体 A。')
    ref_features = (ref_chains, ref_sites)
    keys = [tuple(r['key']) for chain in ref_chains for r in chain['residues']]
    key_set = set(keys)
    for site in ref_sites:
        site_key = tuple(site['key'])
        if site_key not in key_set:
            keys.append(site_key)
            key_set.add(site_key)
    if any(key not in key_set for key in reference_groups):
        raise ComparisonError('参考接触包含不在可对应受体范围内的残基或位点。')
    chain_maps = chain_maps or {}
    ref_key = _receptor_identity(reference)
    feature_cache = {ref_key: ref_features} if ref_key is not None else {}
    identity_mapping = None
    identity_pairs = {key: dict(reference_residue=list(key), target_residue=list(key),
                               status='same', reason='参考体系原始受体位点。') for key in keys}
    columns, column_cells = [], []
    for index, record in enumerate(records):
        params = record.get('parameters')
        sv = record.get('source_validation')
        column = dict(record_index=index, name=record.get('name', str(index)),
            label=comparison_label(record), is_reference=index == reference_index,
            parameters=dict(params) if type(params) is dict else deepcopy(params),
            rules_version=record.get('rules_version'),
            source_status=record.get('status', 'complete'),
            source_validation=dict(sv) if type(sv) is dict else deepcopy(sv),
            interactions=[dict(row) if type(row) is dict else deepcopy(row)
                          for row in record.get('interactions', ())],
            mapping=None, reason='', unmapped_contacts=[])
        groups = reference_groups if index == reference_index else {}
        try:
            if index == reference_index:
                pairs = identity_pairs
            else:
                column['reason'] = comparison_blocker(reference, record)
                groups = _groups(record)
                cmap = chain_maps.get(index)
                tgt_key = _receptor_identity(record) if not cmap else None
                if (not column['reason'] and not cmap and ref_key is not None
                        and tgt_key == ref_key and set(groups).issubset(key_set)):
                    if identity_mapping is None:
                        identity_mapping = plan_mapping(
                            reference, reference, None,
                            _ref_features=ref_features, _tgt_features=ref_features,
                        )
                    column['mapping'] = dict(identity_mapping)
                    pairs = identity_pairs
                    column['unmapped_contacts'] = []
                else:
                    tgt_features = feature_cache.get(tgt_key) if tgt_key is not None else None
                    mapping = plan_mapping(
                        reference, record, cmap,
                        _ref_features=ref_features, _tgt_features=tgt_features,
                    )
                    if tgt_key is not None and tgt_key not in feature_cache:
                        feature_cache[tgt_key] = (mapping['target_chains'], mapping['target_nonprotein'])
                    column['mapping'] = mapping
                    pairs = {tuple(p['reference_residue']): p for p in mapping['pairs'] + mapping['missing']
                             if p['reference_residue'] is not None}
                    mapped_target = {tuple(p['target_residue']) for p in pairs.values()
                                     if p.get('target_residue') is not None}
                    column['unmapped_contacts'] = [dict(target_residue=list(key), features=_clone_features(features),
                        reason='该目标位点在参考受体中没有唯一对应，未塞入其它参考残基。')
                        for key, features in groups.items() if key not in mapped_target]
        except (ComparisonError, ValueError, TypeError, KeyError) as error:
            column['reason'] = (column['reason'] + ' ' + str(error)).strip()
            pairs = {}
            column['unmapped_contacts'] = [dict(target_residue=list(key), features=_clone_features(features),
                reason='未建立可审查的参考对应；仅保留该体系原始接触。') for key, features in groups.items()]
        cells = []
        for key in keys:
            pair = pairs.get(key)
            target = pair.get('target_residue') if pair else None
            reason = column['reason'] or (pair.get('reason', '') if pair else '该参考位点未建立唯一对应。')
            comparable = not column['reason'] and pair is not None and pair['status'] == 'same'
            feats = groups.get(tuple(target), ()) if target else ()
            observed = _clone_features(feats)
            cells.append(dict(reference_residue=list(key), target_residue=list(target) if target else None,
                state='comparable' if comparable else 'unavailable',
                mapping_status=pair['status'] if pair else 'unmapped', reason=reason,
                observed_features=observed,
                features=_clone_features(feats) if comparable and target else []))
        columns.append(column)
        column_cells.append(cells)
    rows = []
    for row_index, key in enumerate(keys):
        cells = [column[row_index] for column in column_cells]
        valid = [feature_set(cell) for cell in cells if cell['state'] == 'comparable']
        unavailable = len(valid) != len(cells)
        common = sorted(frozenset.intersection(*valid)) if valid and not unavailable else []
        different = len(valid) >= 2 and any(value != valid[0] for value in valid[1:])
        rows.append(dict(reference_residue=list(key), cells=cells,
            has_contacts=any(cell['observed_features'] for cell in cells),
            has_unavailable=unavailable, shared_features=[list(f) for f in common], different=different))
    return dict(schema_version=1, reference_index=reference_index,
        reference_label=comparison_label(reference), columns=columns, rows=rows,
        kinds=list(KINDS), notes=[
            '行使用参考受体的完整残基身份；列为各体系与自己的配体 B 的接触，不推断配体原子对应。',
            '实色为符合判据，斜纹为候选；— 仅表示可比较位点无接触，NA 表示不能判断接触差异。',
            '共有按相互作用类型与证据状态同时存在判断；差异按至少两个可比较列的类型／证据集合不同判断。',
            '含 NA 的行不列入所有体系共有；目标独有、未对应的接触单列保留在各列 unmapped_contacts。',
            '参数、规则版本、突变、缺失、化学与原子范围检查沿用双体系比较；原结构不移动或重编号。'])


def select_rows(matrix, mode='contact', query=''):
    query = str(query).casefold().replace(' ', '')
    result = []
    for index, row in enumerate(matrix['rows']):
        include = (mode == 'all' or mode == 'contact' and row['has_contacts']
                   or mode == 'shared' and bool(row['shared_features'])
                   or mode == 'different' and row['different']
                   or mode == 'unavailable' and row['has_unavailable'])
        identity = row['reference_residue']
        labels = ' '.join(identity) + ' ' + identity[4] + identity[3]
        if include and (not query or query in labels.casefold().replace(' ', '')):
            result.append(index)
    return result


def _label(key):
    return '{} {}'.format(key[4], key[3]) if key else ''


def export_fingerprint(matrix, path):
    """Atomic complete exports; UI filtering never silently drops NA rows."""
    path = Path(path)
    if path.suffix.lower() not in ('.csv', '.json'):
        raise ComparisonError('请选择 CSV 或 JSON 导出。')
    fd, temporary = tempfile.mkstemp(prefix='.ia-fingerprint-', suffix='.tmp', dir=path.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8-sig' if path.suffix.lower() == '.csv' else 'utf-8', newline='') as out:
            if path.suffix.lower() == '.json':
                json.dump(matrix, out, ensure_ascii=False, indent=2, allow_nan=False)
            else:
                fields = ['reference_system', 'system', 'reference_residue', 'target_residue',
                    'reference_chain', 'target_chain', 'reference_object', 'target_object',
                    'state', 'mapping_status', 'type', 'evidence', 'count', 'nearest_distance_A',
                    'distance_definition', 'source_rows_1based', 'reason', 'rules_version', 'parameters_json']
                writer = csv.DictWriter(out, fieldnames=fields)
                writer.writeheader()
                for row in matrix['rows']:
                    r = row['reference_residue']
                    for column, cell in zip(matrix['columns'], row['cells']):
                        t = cell['target_residue']
                        for feature in cell['observed_features'] or [{}]:
                            writer.writerow(dict(reference_system=matrix['reference_label'], system=column['label'],
                                reference_residue=_label(r), target_residue=_label(t),
                                reference_chain=r[2], target_chain=t[2] if t else '',
                                reference_object=r[0], target_object=t[0] if t else '',
                                state=cell['state'], mapping_status=cell['mapping_status'],
                                type=feature.get('type', ''), evidence=feature.get('status', ''),
                                count=feature.get('count', 0 if cell['state'] == 'comparable' else ''),
                                nearest_distance_A=feature.get('nearest_distance', ''),
                                distance_definition=feature.get('distance_definition', ''),
                                source_rows_1based=';'.join(str(i + 1) for i in feature.get('source_rows', ())),
                                reason=cell['reason'], rules_version=column['rules_version'],
                                parameters_json=json.dumps(column['parameters'], ensure_ascii=False, sort_keys=True)))
                for column in matrix['columns']:
                    for entry in column['unmapped_contacts']:
                        t = entry['target_residue']
                        for feature in entry['features']:
                            writer.writerow(dict(reference_system=matrix['reference_label'], system=column['label'],
                                reference_residue='', target_residue=_label(t),
                                reference_chain='', target_chain=t[2], reference_object='', target_object=t[0],
                                state='unavailable', mapping_status='unmapped_reference',
                                type=feature['type'], evidence=feature['status'], count=feature['count'],
                                nearest_distance_A=feature['nearest_distance'],
                                distance_definition=feature['distance_definition'],
                                source_rows_1based=';'.join(str(i + 1) for i in feature['source_rows']),
                                reason=(column['reason'] + ' ' + entry['reason']).strip(),
                                rules_version=column['rules_version'],
                                parameters_json=json.dumps(column['parameters'], ensure_ascii=False, sort_keys=True)))
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    return str(path)
