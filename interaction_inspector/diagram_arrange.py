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


def layout_cost(plan):
    """Drawing-only quality, not a chemistry score or an impossibility test."""
    from .diagram_edit import _node_ink,_envelope,_collision_report,_index_ink,_contact_ink
    nodes=plan['fragments'];inks=[_node_ink(n) for n in nodes]
    fixed=_index_ink(plan);contacts=plan.get('contacts',())
    collisions=0;obstructions=0
    for i,node in enumerate(nodes):
        groups=[(_envelope(ink),ink) for ink in inks[i+1:]]+fixed
        # Endpoint-owning structures legitimately touch their connection.
        foreign=[_contact_ink(c) for c in contacts if node['occurrence'] not in
                 (c['ligand_occurrence'],c['receptor_occurrence'])]
        collision=_collision_report(inks[i],groups)
        collisions+=collision['count']
        obstructions+=_collision_report(inks[i],foreign)['count']
    metrics=route_metrics(contacts)
    length=sum(math.dist(a,b) for c in contacts for a,b in zip(c['points'],c['points'][1:]))
    bends=sum(max(0,len(c['points'])-2) for c in contacts)
    return (collisions*1500.+obstructions*280.+metrics['crossings']*180.+
            metrics['shared_segments']*220.+metrics['shared_length']*2.+length*.08+bends*12.)


def arrange_local(plan,keys,locked=(),max_evaluations=120):
    """Translate only requested, unlocked ink, then simplify its connections.

    Finite deterministic trials bound work. The original layout is always a
    valid candidate: this command never rejects a manual position or worsens
    the measured combined quality in order to force a particular arrangement.
    """
    from .diagram_edit import occurrence,_node_ink,_constrain,_deform
    from .peptide_layout import _move
    selected=set(keys)-set(locked)
    selected.intersection_update(occurrence(n) for n in plan['fragments'])
    working=deepcopy(plan);before=best=layout_cost(working);evaluations=0
    deltas={key:(0.,0.) for key in selected};straight=set()

    def moved(current,changes):
        result=dict(current,fragments=list(current['fragments']),contacts=list(current.get('contacts',())))
        actual={}
        for i,node in enumerate(current['fragments']):
            key=occurrence(node)
            if key not in changes:continue
            dx,dy=_constrain(_node_ink(node),plan['width'],plan['height'],*changes[key])
            actual[key]=(dx,dy);node=deepcopy(node);_move(node,dx,dy);result['fragments'][i]=node
        for i,c in enumerate(result['contacts']):
            left=actual.get(c['ligand_occurrence'],(0.,0.));right=actual.get(c['receptor_occurrence'],(0.,0.))
            if any(left) or any(right):
                result['contacts'][i]=_deform(c,left,right,plan['width'],plan['height'])
        return result,actual

    def accept(candidate,changes):
        nonlocal working,best,evaluations
        evaluations+=1;cost=layout_cost(candidate)
        if cost<best-1.e-7:
            working,best=candidate,cost
            for key,d in changes.items():deltas[key]=tuple(a+b for a,b in zip(deltas[key],d))
            return True
        return False

    # Swaps can resolve crossings that single-node coordinate descent cannot.
    order=sorted(selected)
    for i,key in enumerate(order):
        for other in order[i+1:]:
            if evaluations>=max_evaluations:break
            a=next(n for n in working['fragments'] if occurrence(n)==key)['center']
            b=next(n for n in working['fragments'] if occurrence(n)==other)['center']
            candidate,changes=moved(working,{key:(b[0]-a[0],b[1]-a[1]),other:(a[0]-b[0],a[1]-b[1])})
            accept(candidate,changes)
    for step in (36.,18.,8.):
        for key in order:
            if evaluations>=max_evaluations:break
            baseline=working;choice=None;quality=best
            for dx,dy in ((step,0.),(-step,0.),(0.,step),(0.,-step),
                          (step,step),(-step,step),(step,-step),(-step,-step)):
                if evaluations>=max_evaluations:break
                candidate,changes=moved(baseline,{key:(dx,dy)})
                evaluations+=1;cost=layout_cost(candidate)
                if cost<quality-1.e-7:choice=(candidate,changes);quality=cost
            if choice:
                working,best=choice[0],quality
                for k,d in choice[1].items():deltas[k]=tuple(a+b for a,b in zip(deltas[k],d))
    for i,c in enumerate(working.get('contacts',())):
        if not selected.intersection((c['ligand_occurrence'],c['receptor_occurrence'])):continue
        if c['row'].get('type')=='water_bridge' or len(c['points'])<=2:continue
        candidate=dict(working,contacts=list(working['contacts']))
        candidate['contacts'][i]=direct_contact(c)
        if accept(candidate,{}):straight.add(c['index'])
    return dict(plan=working,deltas={k:v for k,v in deltas.items() if any(v)},
                straight=straight,before=before,after=best,evaluations=evaluations)
