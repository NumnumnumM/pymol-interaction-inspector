"""Read-only chart views of validated, already aggregated contact statistics.

One group is a residue pair, interaction type AND evidence state. The count
series therefore must not be described as atom contacts, binding probability
or affinity. Failed or incompatible frames remain None, never a zero count.
No PyMOL calls, coordinate reads, trajectory analysis or third-party imports
are needed here. Callers cache this view until the result or filters change.
"""
from math import isfinite
from numbers import Integral, Real


KINDS = ('hbond', 'hydrophobic', 'salt_bridge', 'pi_stacking', 'cation_pi', 'water_bridge')
TYPE_NAMES = dict(zip(KINDS, ('氢键', '疏水', '盐桥', 'π–π', '阳离子–π', '水桥')))
EVIDENCE_NAMES = {'matched': '符合判据', 'candidate': '候选'}


def _integer(value, name, minimum=0):
    # Aggregation emits builtin ints. Avoid millions of ABC/subclass checks
    # on a dense long trajectory, while still accepting external Integral
    # implementations through the checked fallback.
    if type(value) is int and value >= minimum:
        return value
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError('{}须为不小于 {} 的整数。'.format(name, minimum))
    return int(value)


def _finite(value, name):
    if type(value) in (int, float):
        if isfinite(value):
            return float(value)
        raise ValueError('{}须为有限数值。'.format(name))
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ValueError('{}须为有限数值。'.format(name))
    return float(value)


def _residue_parts(key):
    if not isinstance(key, (list, tuple)) or len(key) != 5:
        raise ValueError('残基身份须包含对象、分段、链、位置和残基名称。')
    return tuple('' if item is None else str(item) for item in key)


def _residue_label(key):
    _object, segment, chain, position, name = _residue_parts(key)
    scope = chain or '空链'
    if segment:
        scope = segment + '/' + scope
    return '{}:{} {}'.format(scope, name, position)


def residue_pair_label(row):
    """Compact, explicit pair label; preserve full identities on ``row``."""
    return '{} ↔ {}'.format(_residue_label(row['a_residue']), _residue_label(row['b_residue']))


def _frame_layout(statistics):
    states = tuple(statistics['states'])
    frames = statistics['frames']
    total = _integer(statistics['total_frames'], '总构象数')
    valid_count = _integer(statistics['valid_frames'], '有效构象数')
    invalid_count = _integer(statistics['invalid_frames'], '不可用构象数')
    if total != len(states) or len(frames) != total or valid_count + invalid_count != total:
        raise ValueError('构象数量与统计摘要不一致。')
    positions, valid = {}, []
    previous = 0
    for position, (state, frame) in enumerate(zip(states, frames)):
        value = _integer(state, '构象编号', 1)
        if value <= previous:
            raise ValueError('图表构象编号须严格递增且不重复。')
        if _integer(frame['state'], '构象状态编号', 1) != value:
            raise ValueError('构象状态与横轴编号不一致。')
        previous = value
        positions[value] = position
        valid.append(frame.get('status') == 'complete')
    if sum(valid) != valid_count:
        raise ValueError('有效构象数与逐构象状态不一致。')
    return states, positions, tuple(valid), total, valid_count, invalid_count


def _validated_row(row, states, positions, valid, valid_count):
    kind, evidence = row['type'], row['status']
    if kind not in TYPE_NAMES or evidence not in EVIDENCE_NAMES:
        raise ValueError('接触类型或证据状态无效。')
    key = (_residue_parts(row['a_residue']), _residue_parts(row['b_residue']), kind, evidence)
    values = row['state_values']
    if len(values) != len(states):
        raise ValueError('接触逐构象数据与横轴长度不一致。')
    if _integer(row['valid_frames'], '接触有效构象数') != valid_count:
        raise ValueError('接触出现率分母与有效构象数不一致。')
    occurrences = row['occurrences']
    present_positions = set()
    for occurrence in occurrences:
        state = _integer(occurrence['state'], '接触构象编号', 1)
        position = positions.get(state)
        if position is None or not valid[position]:
            raise ValueError('接触出现在未分析或不可用的构象中。')
        if position in present_positions:
            raise ValueError('同一接触组在一个构象中只能出现一次。')
        if _finite(occurrence['distance'], '报告距离') < 0:
            raise ValueError('报告距离不能为负数。')
        _integer(occurrence['index'], '原始接触索引')
        present_positions.add(position)
    if _integer(row['frames_present'], '接触出现构象数') != len(present_positions):
        raise ValueError('接触出现构象数与原始证据不一致。')
    for position, (value, available) in enumerate(zip(values, valid)):
        if not available:
            if value is not None:
                raise ValueError('不可用构象须保留为 NA，不能显示为无接触。')
        elif ((type(value) is not int and
               (isinstance(value, bool) or not isinstance(value, Integral))) or
              value not in (0, 1) or bool(value) != (position in present_positions)):
            raise ValueError('接触逐构象状态与原始证据不一致。')
    if not valid_count:
        raise ValueError('没有有效构象时不能包含接触组。')
    frequency = _finite(row['frequency'], '出现率')
    expected = len(present_positions) / valid_count
    if not 0 <= frequency <= 1 or abs(frequency - expected) > 1e-12:
        raise ValueError('接触出现率与有效构象分母不一致。')
    return key, present_positions, frequency


def _projection_options(top_n, time_step_ns, time_origin_ns):
    top_n = _integer(top_n, '显示接触组数', 1)
    if top_n > 20:
        raise ValueError('图表最多同时展示 20 组接触。')
    origin = _finite(time_origin_ns, '起始时间')
    if time_step_ns is not None:
        interval = _finite(time_step_ns, '原始相邻构象时间间隔')
        if interval <= 0:
            raise ValueError('原始相邻构象时间间隔须大于零。')
    else:
        interval = None
    return top_n, interval, origin


def project_chart_data(model, *, top_n=8, time_step_ns=None,
                       time_origin_ns=0.0, title=None):
    """Cheap presentation projection of a previously validated chart model.

    Changing Top N, the time axis or title must not rescan contact evidence or
    the full contact-by-state matrix. Count arrays, the valid-frame mask and
    each original row/matrix reference are shared. Only the small ranked list
    and, when needed, the original-state-to-time axis are projected again.
    A projection remains a valid source for another projection.
    """
    top_n, interval, origin = _projection_options(top_n, time_step_ns, time_origin_ns)
    ranked = model.get('_ranked_entries', model['ranking'])
    if top_n > len(ranked) and len(ranked) < model['displayed_groups']:
        raise ValueError('缓存缺少所需的接触排行，请重新生成完整图表数据。')
    states = model['states']
    if interval is None:
        x = states
    elif model.get('time_step_ns') == interval and model.get('time_origin_ns') == origin:
        x = model['x']
    else:
        x = tuple(origin + (state - 1) * interval for state in states)
        if any(not isfinite(value) for value in x):
            raise ValueError('构象编号与时间间隔换算后超出有限数值范围。')
    top = list(ranked[:top_n])
    projected = dict(model)
    projected.update(title=model['title'] if title is None else str(title), x=x,
                     axis_label='构象编号' if interval is None else '时间 / ns',
                     time_step_ns=interval, time_origin_ns=origin,
                     top_n=top_n, ranking=top, timeline=top)
    return projected


def build_chart_data(statistics, rows=None, *, top_n=8, time_step_ns=None,
                     time_origin_ns=0.0, title='接触变化'):
    """Prepare real report data without reanalysis or copying per-row matrices.

    ``rows`` is an optional filtered sequence of statistics rows. Counts use
    every selected group, while only ranking and timeline are limited by
    ``top_n``. Returned ``row`` and ``state_values`` references are read-only
    views of the input. Callers must not mutate the source while using them.
    Keep this result and use ``project_chart_data`` for presentation changes.

    ``time_step_ns`` is the interval between original consecutive states, not
    between sampled rows. Time is origin + (state - 1) * interval, so a stride
    or a gap in state numbers is never compressed. Without an explicit finite
    positive interval the horizontal axis remains the original state number.
    """
    _projection_options(top_n, time_step_ns, time_origin_ns)
    states, positions, valid, total, valid_count, invalid_count = _frame_layout(statistics)
    selected = statistics['rows'] if rows is None else rows
    grouped, entries, seen = {}, [], set()
    for row in selected:
        key, present, frequency = _validated_row(row, states, positions, valid, valid_count)
        if key in seen:
            raise ValueError('筛选结果包含重复的残基对、类型和证据组。')
        seen.add(key)
        series_key = key[-2:]
        values = grouped.get(series_key)
        if values is None:
            values = [0 if available else None for available in valid]
            grouped[series_key] = values
        for position in present:
            values[position] += 1
        pair_label = residue_pair_label(row)
        label = '{} · {} · {}'.format(pair_label, TYPE_NAMES[key[-2]], EVIDENCE_NAMES[key[-1]])
        entries.append(dict(label=label, pair_label=pair_label, frequency=frequency,
                            type=key[-2], status=key[-1], row=row,
                            state_values=row['state_values'], _sort_key=key))
    entries.sort(key=lambda entry: (-entry['frequency'], entry['_sort_key']))
    for entry in entries:
        del entry['_sort_key']
    counts = [dict(type=kind, status=evidence,
                   label='{} · {}'.format(TYPE_NAMES[kind], EVIDENCE_NAMES[evidence]),
                   values=tuple(grouped[(kind, evidence)]))
              for kind in KINDS for evidence in ('matched', 'candidate')
              if (kind, evidence) in grouped]
    base = dict(title=str(title), states=states, x=states, axis_label='构象编号',
                time_step_ns=None, time_origin_ns=0.0, ranking=(), timeline=(),
                _ranked_entries=tuple(entries),
                total_frames=total, valid_frames=valid_count, invalid_frames=invalid_count,
                total_groups=len(statistics['rows']), displayed_groups=len(entries),
                counts=counts, valid_mask=valid,
                group_definition='接触组 = 残基对 × 相互作用类型 × 证据状态；候选与符合判据分别统计。',
                distance_definition='距离仅指接触出现时的最小报告距离；无接触构象不补值。',
                interpretation='出现率以有效构象为分母；失败或不兼容构象为 NA，不作为零接触。')
    return project_chart_data(base, top_n=top_n, time_step_ns=time_step_ns,
                              time_origin_ns=time_origin_ns)
