"""Pairwise contact details projected from the reviewed fingerprint matrix.

The matrix is the single authority for correspondence and comparability.
``reference`` and ``target`` names are retained for the existing CSV schema;
they denote selected systems 1 and 2, not a biological standard or ranking.
"""
from copy import deepcopy

from .comparison import ComparisonError, DISTANCE_DEFINITIONS
from .cross_comparison import export_cross_comparison
from .fingerprint import KINDS


_CHANGES = ('shared', 'new', 'lost', 'unavailable')


def _features(cell):
    return {(feature['type'], feature['status']): feature
            for feature in cell['observed_features']}


def _feature_order(key):
    return KINDS.index(key[0]), key[1]


def _unavailable_reason(left, right):
    return '；'.join('体系 {}：{}'.format(side, cell.get('reason') or '该位点没有可确认的唯一对应。')
                    for side, cell in ((1, left), (2, right)) if cell['state'] != 'comparable')


def _entry(left, right, key, a, b, change, reason, first, second, matrix_row,
           matrix_residue=None, reference_unmapped=None, target_unmapped=None):
    """Snapshot both sources, keeping unknown absence distinct from zero."""
    kind, status = key
    observed = a or b or {}
    return dict(
        reference_residue=deepcopy(left.get('target_residue')),
        target_residue=deepcopy(right.get('target_residue')),
        type=kind, status=status, change=change, reason=reason,
        reference_rows=list(a['source_rows']) if a else [],
        target_rows=list(b['source_rows']) if b else [],
        reference_count=a['count'] if a else (0 if left['state'] == 'comparable' else None),
        target_count=b['count'] if b else (0 if right['state'] == 'comparable' else None),
        reference_distance=a['nearest_distance'] if a else None,
        target_distance=b['nearest_distance'] if b else None,
        distance_definition=observed.get('distance_definition', DISTANCE_DEFINITIONS.get(kind, '')),
        matrix_row=matrix_row, matrix_residue=deepcopy(matrix_residue),
        reference_column=first, target_column=second,
        reference_unmapped=reference_unmapped, target_unmapped=target_unmapped,
        reference_state=left['state'], target_state=right['state'],
        reference_reason=left.get('reason', ''), target_reason=right.get('reason', ''),
        reference_mapping_status=left.get('mapping_status', 'unmapped'),
        target_mapping_status=right.get('mapping_status', 'unmapped'))


def build_pair_details(matrix, first=0, second=1):
    """Compare two selected columns without re-aligning or re-running analysis.

    Type AND evidence status identify a feature. Counts and distances describe
    its source observations, and never determine whether it is shared. If
    either cell is unavailable, observed contacts stay inspectable but none
    can be classified as shared, new or lost. Unmapped contacts remain
    separate unavailable entries, even if their labels happen to match.
    """
    columns = matrix.get('columns', ()) if isinstance(matrix, dict) else ()
    if (len(columns) < 2 or type(first) is not int or type(second) is not int
            or first == second or not 0 <= first < len(columns)
            or not 0 <= second < len(columns)):
        raise ComparisonError('请选择两个不同的矩阵体系。')
    selected = columns[first], columns[second]
    features = []
    for row_index, row in enumerate(matrix['rows']):
        if len(row['cells']) != len(columns):
            raise ComparisonError('矩阵位点与体系数量不一致，无法读取差异明细。')
        left, right = row['cells'][first], row['cells'][second]
        a, b = _features(left), _features(right)
        available = left['state'] == right['state'] == 'comparable'
        keys = sorted(a.keys() | b.keys(), key=_feature_order)
        if not keys and not available:
            keys = [(None, None)]
        for key in keys:
            change = ('shared' if key in a and key in b else 'lost' if key in a else 'new') if available else 'unavailable'
            features.append(_entry(left, right, key, a.get(key), b.get(key), change,
                '' if available else _unavailable_reason(left, right), first, second,
                row_index, row['reference_residue']))

    # No common matrix coordinate exists for these entries. In particular,
    # matching residue text across two insertions is not proof of equivalence.
    for side, column in enumerate(selected):
        for index, unmapped in enumerate(column['unmapped_contacts']):
            reason = ' '.join(part for part in (column.get('reason'), unmapped.get('reason')) if part)
            reason = reason or '该体系的原始接触没有唯一的矩阵对应。'
            observed = dict(target_residue=unmapped['target_residue'], state='unavailable',
                            mapping_status='unmapped_reference', reason=reason)
            absent = dict(target_residue=None, state='unavailable',
                          mapping_status='unmapped_reference', reason='未建立该原始接触的双侧对应。')
            left, right = (observed, absent) if side == 0 else (absent, observed)
            for feature in sorted(unmapped['features'], key=lambda f: _feature_order((f['type'], f['status']))):
                key = feature['type'], feature['status']
                features.append(_entry(left, right, key, feature if side == 0 else None,
                    feature if side == 1 else None, 'unavailable',
                    '体系 {}：{}'.format(side + 1, reason), first, second, None,
                    reference_unmapped=index if side == 0 else None,
                    target_unmapped=index if side == 1 else None))

    first_column, second_column = selected
    metadata_keys = ('record_index', 'name', 'label', 'parameters', 'rules_version',
                     'source_status', 'source_validation', 'reason')
    return dict(
        schema_version=1, reference_label=first_column['label'], target_label=second_column['label'],
        reference_column=first, target_column=second,
        parameters=deepcopy(first_column['parameters']) if first_column['parameters'] == second_column['parameters'] else None,
        rules_version=first_column['rules_version'] if first_column['rules_version'] == second_column['rules_version'] else None,
        systems=[deepcopy({key: column.get(key) for key in metadata_keys}) for column in selected],
        mapping=dict(kind='reviewed_matrix_coordinates',
            matrix_reference_index=matrix['reference_index'], matrix_reference_label=matrix['reference_label'],
            reference_mapping=deepcopy(first_column['mapping']), target_mapping=deepcopy(second_column['mapping'])),
        features=features,
        counts={change: sum(feature['change'] == change for feature in features) for change in _CHANGES},
        notes=[
            '明细使用矩阵已经核查的受体对应，不另行对齐、移动或重编号源结构。',
            'reference / target 字段依次指所选体系 1 / 2；界面“仅体系 1 / 2”不表示亲和力改善或降低。',
            '共有按接触类型与证据状态判断，保留两侧原始记录行号、条数和最近报告距离。',
            '不可比较位点保留 NA；没有接触的不可比较位点也保留一条核查记录，未知数量为 null。',
            '未对应接触逐体系保留，不根据相同残基名称或编号自动配对。'])


def export_pair_details(details, path):
    """Retain the existing complete CSV columns and atomic JSON export."""
    return export_cross_comparison(details, path)
