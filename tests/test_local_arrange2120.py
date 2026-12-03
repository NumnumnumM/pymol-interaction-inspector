"""Local layout improves measured drawing quality and preserves all other work."""
from copy import deepcopy
import json
import unittest
from interaction_inspector.diagram_edit import DiagramEditor,FragmentDragPreview
from interaction_inspector.diagram_arrange import layout_cost
from tests.test_diagram_edit import drawing


def crossed():
    source=drawing();l,r=source['fragments']
    l2,r2=deepcopy(l),deepcopy(r)
    from interaction_inspector.peptide_layout import _move
    _move(l2,0,160);_move(r,0,160)
    for n,key,role in ((l2,'L2','ligand'),(r2,'R2','receptor')):
        old=n['key'];old_id=old+':O';new_id=key+':O'
        n['key']=key;n['occurrence']=role+':'+key
        n['fragment']['atoms'][0]['id']=new_id
        n['positions'][new_id]=n['positions'].pop(old_id)
        n['title']['text']=key
    source['fragments']=[l,l2,r,r2];source['index_entries']=[]
    first=source['contacts'][0];first['points']=[(100.,150.),(400.,310.)]
    first['label']=(250.,230.);first['label_bounds']=(234.,214.,32.,32.)
    second=deepcopy(first);second['index']=8;second['number']='09'
    second['row'].update(index=8,number=9,ligandFragment='L2',receptorFragment='R2',
                          ligand_ids=['L2:O'],receptor_ids=['R2:O'])
    second['points']=[(100.,310.),(400.,150.)];second['label']=(275.,230.)
    second['label_bounds']=(259.,214.,32.,32.)
    source['contacts'].append(second)
    return source


class LocalArrangeTests(unittest.TestCase):
    def test_selected_receptors_reduce_crossing_cost_and_preserve_fixed_ligands(self):
        base=crossed();original=deepcopy(base);editor=DiagramEditor(base)
        fixed=deepcopy(editor.plan['fragments'][:2]);before=layout_cost(editor.plan)
        report=editor.arrange(['receptor:R','receptor:R2'])
        self.assertLess(layout_cost(editor.plan),before)
        self.assertEqual(editor.plan['fragments'][:2],fixed)
        self.assertEqual(report['after'],layout_cost(editor.plan))
        self.assertEqual(base,original);self.assertEqual(len(editor.undo_stack),1)
        for before_c,after_c in zip(base['contacts'],editor.plan['contacts']):
            self.assertEqual(before_c['row'],after_c['row'])
        saved=json.loads(json.dumps(editor.snapshot()))
        self.assertEqual(DiagramEditor(base,saved).plan,editor.plan)
        optimized=deepcopy(editor.plan);editor.undo()
        self.assertFalse(editor.offsets);editor.redo();self.assertEqual(editor.plan,optimized)

    def test_locked_and_unselected_manual_positions_and_unrelated_paths_are_exact(self):
        editor=DiagramEditor(crossed());editor.move('ligand:L',12.,5.)
        editor.toggle_lock('receptor:R2');before=deepcopy(editor.plan)
        editor.arrange(['receptor:R','receptor:R2'])
        for key in ('ligand:L','ligand:L2','receptor:R2'):
            self.assertEqual(next(n for n in editor.plan['fragments'] if n['occurrence']==key),
                             next(n for n in before['fragments'] if n['occurrence']==key))
        self.assertEqual(editor.plan['contacts'][1],before['contacts'][1])

    def test_single_fragment_routes_straighten_and_undo_restores_exact_geometry(self):
        base=drawing();base['index_entries']=[]
        base['contacts'][0]['points']=[(100.,150.),(250.,60.),(400.,150.)]
        editor=DiagramEditor(base);before=deepcopy(editor.plan)
        report=editor.arrange(['receptor:R'])
        self.assertLess(report['after'],report['before']);self.assertIn(7,editor.straight)
        self.assertEqual(len(editor.plan['contacts'][0]['points']),2)
        saved=editor.snapshot();self.assertEqual(DiagramEditor(base,saved).plan,editor.plan)
        preview=FragmentDragPreview(editor.plan,'receptor:R').geometry(5.,10.)
        editor.move('receptor:R',5.,10.)
        self.assertEqual(preview['contacts'][0],editor.plan['contacts'][0])
        editor.undo();editor.undo();restored=deepcopy(editor.plan);restored.pop('edited',None)
        self.assertEqual(restored,before)

    def test_no_selection_or_all_locked_never_changes_history_or_geometry(self):
        editor=DiagramEditor(drawing());before=deepcopy(editor.plan)
        report=editor.arrange([]);self.assertFalse(report['deltas']);self.assertFalse(editor.undo_stack)
        editor.toggle_locks(['receptor:R','ligand:L']);history=len(editor.undo_stack)
        editor.arrange(['receptor:R','ligand:L'])
        self.assertEqual(editor.plan,before);self.assertEqual(len(editor.undo_stack),history)
        self.assertEqual(editor.snapshot()['version'],1)

    def test_bulk_lock_is_one_reversible_operation(self):
        editor=DiagramEditor(crossed());keys={'receptor:R','receptor:R2'}
        editor.toggle_locks(keys);self.assertEqual(editor.locked,keys)
        self.assertEqual(len(editor.undo_stack),1)
        editor.undo();self.assertFalse(editor.locked);editor.redo();self.assertEqual(editor.locked,keys)
        editor.toggle_locks(keys);self.assertFalse(editor.locked)

    def test_bad_straight_contact_state_is_rejected_and_unknown_indices_ignored(self):
        for value in (True,{},['bad'],[True]):
            with self.assertRaises(ValueError):DiagramEditor(drawing(),dict(straight_contacts=value))
        self.assertFalse(DiagramEditor(drawing(),dict(straight_contacts=[999])).straight)
