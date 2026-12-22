"""Bounded local improvement, preserving every unselected fragment and contact."""
from copy import deepcopy
import math
from .diagram_routes import route_metrics


def direct_contact(contact):
    """A straight chemical connection; retain identity, measured data and label."""
    result=deepcopy(contact)
    for key in ('_edit_origin','_edit_progress','_edit_delta','number_leader','number_offset'):
        result.pop(key,None)
    a,b=contact['points'][0],contact['points'][-1]
    result['points']=[tuple(a),tuple(b)]
    # Keep the existing number position. A short number leader never bends
    # the actual interaction just to make it pass through a caption.
    from .diagram_edit import _nearest_path
    distance,projection=_nearest_path(result['label'],result['points'])
    if distance>1.:
        result.update(number_offset=True,number_leader=[projection,tuple(result['label'])])
    return result


def _cost_from_inks(nodes, node_inks, node_groups, contacts, contact_inks, fixed):
    from .diagram_edit import _collision_report
    collisions = 0
    obstructions = 0
    n = len(nodes)
    for i, node in enumerate(nodes):
        occ = node['occurrence']
        groups = node_groups[i+1:] + fixed
        foreign = [contact_inks[j] for j, c in enumerate(contacts)
                   if occ not in (c['ligand_occurrence'], c['receptor_occurrence'])]
        collisions += _collision_report(node_inks[i], groups)['count']
        obstructions += _collision_report(node_inks[i], foreign)['count']
    metrics = route_metrics(contacts)
    length = sum(math.dist(a, b) for c in contacts for a, b in zip(c['points'], c['points'][1:]))
    bends = sum(max(0, len(c['points'])-2) for c in contacts)
    return (collisions*1500.+obstructions*280.+metrics['crossings']*180.+
            metrics['shared_segments']*220.+metrics['shared_length']*2.+length*.08+bends*12.)


def layout_cost(plan):
    """Drawing-only quality, not a chemistry score or an impossibility test."""
    from .diagram_edit import _node_ink, _envelope, _index_ink, _contact_ink
    nodes = plan['fragments']
    inks = [_node_ink(n) for n in nodes]
    node_groups = [(_envelope(ink), ink) for ink in inks]
    fixed = _index_ink(plan)
    contacts = plan.get('contacts', ())
    contact_inks = [_contact_ink(c) for c in contacts]
    return _cost_from_inks(nodes, inks, node_groups, contacts, contact_inks, fixed)


def arrange_local(plan, keys, locked=(), max_evaluations=120):
    """Translate only requested, unlocked ink, then simplify its connections.

    Finite deterministic trials bound work. The original layout is always a
    valid candidate: this command never rejects a manual position or worsens
    the measured combined quality in order to force a particular arrangement.
    """
    from .diagram_edit import (occurrence, _node_ink, _envelope, _index_ink,
                               _contact_ink, _constrain, _deform, _translate)
    from .peptide_layout import _move, _copy_node
    selected = set(keys)-set(locked)
    selected.intersection_update(occurrence(n) for n in plan['fragments'])
    working = deepcopy(plan)
    fixed = _index_ink(working)
    w_inks = [_node_ink(n) for n in working['fragments']]
    w_groups = [(_envelope(ink), ink) for ink in w_inks]
    w_cinks = [_contact_ink(c) for c in working.get('contacts', ())]
    before = best = _cost_from_inks(working['fragments'], w_inks, w_groups,
                                    working.get('contacts', ()), w_cinks, fixed)
    evaluations = 0
    deltas = {key: (0., 0.) for key in selected}
    straight = set()

    def moved(current, cur_inks, cur_groups, cur_cinks, changes):
        result = dict(current, fragments=list(current['fragments']), contacts=list(current.get('contacts', ())))
        new_inks = list(cur_inks)
        new_groups = list(cur_groups)
        new_cinks = list(cur_cinks)
        actual = {}
        for i, node in enumerate(current['fragments']):
            key = occurrence(node)
            if key not in changes:
                continue
            dx, dy = _constrain(cur_inks[i], plan['width'], plan['height'], *changes[key])
            actual[key] = (dx, dy)
            moved_node = _copy_node(node)
            _move(moved_node, dx, dy)
            result['fragments'][i] = moved_node
            if dx or dy:
                t_ink = [_translate(shape, dx, dy) for shape in cur_inks[i]]
                new_inks[i] = t_ink
                new_groups[i] = (_envelope(t_ink), t_ink)
        for i, c in enumerate(result['contacts']):
            left = actual.get(c['ligand_occurrence'], (0., 0.))
            right = actual.get(c['receptor_occurrence'], (0., 0.))
            if any(left) or any(right):
                deformed = _deform(c, left, right, plan['width'], plan['height'])
                result['contacts'][i] = deformed
                new_cinks[i] = _contact_ink(deformed)
        return result, new_inks, new_groups, new_cinks, actual

    def accept(candidate, c_inks, c_groups, c_cinks, changes):
        nonlocal working, w_inks, w_groups, w_cinks, best, evaluations
        evaluations += 1
        cost = _cost_from_inks(candidate['fragments'], c_inks, c_groups,
                               candidate.get('contacts', ()), c_cinks, fixed)
        if cost < best-1.e-7:
            working, w_inks, w_groups, w_cinks, best = candidate, c_inks, c_groups, c_cinks, cost
            for key, d in changes.items():
                deltas[key] = tuple(a+b for a, b in zip(deltas[key], d))
            return True
        return False

    # Swaps can resolve crossings that single-node coordinate descent cannot.
    order = sorted(selected)
    for i, key in enumerate(order):
        for other in order[i+1:]:
            if evaluations >= max_evaluations:
                break
            a = next(n for n in working['fragments'] if occurrence(n) == key)['center']
            b = next(n for n in working['fragments'] if occurrence(n) == other)['center']
            cand, c_inks, c_groups, c_cinks, changes = moved(
                working, w_inks, w_groups, w_cinks,
                {key: (b[0]-a[0], b[1]-a[1]), other: (a[0]-b[0], a[1]-b[1])})
            accept(cand, c_inks, c_groups, c_cinks, changes)
    for step in (36., 18., 8.):
        for key in order:
            if evaluations >= max_evaluations:
                break
            baseline, b_inks, b_groups, b_cinks = working, w_inks, w_groups, w_cinks
            choice = None
            quality = best
            for dx, dy in ((step, 0.), (-step, 0.), (0., step), (0., -step),
                           (step, step), (-step, step), (step, -step), (-step, -step)):
                if evaluations >= max_evaluations:
                    break
                cand, c_inks, c_groups, c_cinks, changes = moved(
                    baseline, b_inks, b_groups, b_cinks, {key: (dx, dy)})
                evaluations += 1
                cost = _cost_from_inks(cand['fragments'], c_inks, c_groups,
                                       cand.get('contacts', ()), c_cinks, fixed)
                if cost < quality-1.e-7:
                    choice = (cand, c_inks, c_groups, c_cinks, changes)
                    quality = cost
            if choice:
                working, w_inks, w_groups, w_cinks, best = choice[0], choice[1], choice[2], choice[3], quality
                for k, d in choice[4].items():
                    deltas[k] = tuple(a+b for a, b in zip(deltas[k], d))
    for i, c in enumerate(working.get('contacts', ())):
        if not selected.intersection((c['ligand_occurrence'], c['receptor_occurrence'])):
            continue
        if c['row'].get('type') == 'water_bridge' or len(c['points']) <= 2:
            continue
        candidate = dict(working, contacts=list(working['contacts']))
        straightened = direct_contact(c)
        candidate['contacts'][i] = straightened
        c_cinks = list(w_cinks)
        c_cinks[i] = _contact_ink(straightened)
        if accept(candidate, w_inks, w_groups, c_cinks, {}):
            straight.add(c['index'])
    return dict(plan=working, deltas={k: v for k, v in deltas.items() if any(v)},
                straight=straight, before=before, after=best, evaluations=evaluations)
