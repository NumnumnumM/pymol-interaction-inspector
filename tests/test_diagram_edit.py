"""Editing only changes detached 2D drawings and preserves source contact identity."""
from copy import deepcopy
import unittest

from interaction_inspector.diagram_edit import DiagramEditor, FragmentDragPreview, visible_plan


def drawing():
    def node(key,role,x):
        aid=key+':O'
        fragment=dict(atoms=[dict(id=aid,elem='O',name='O',coord=[0.,0.,0.])],bonds=[])
        return dict(key=key,role=role,occurrence=role+':'+key,fragment=fragment,
            positions={aid:(x,150.)},ports=[],center=(x,150.),bounds=(x-20,130.,40.,40.),
            title=dict(text=key,point=(x,115.),bounds=(x-30,100.,60.,20.)))
    row=dict(index=7,number=8,type='hbond',status='candidate',distance=3.1,
        ligandFragment='L',receptorFragment='R',ligand_ids=['L:O'],receptor_ids=['R:O'],
        a_ids=['R:O'],b_ids=['L:O'],a_residue='R',b_residue='L',atom_pairs=[['R:O','L:O',3.1]])
    return dict(width=600.,height=400.,view='overview',detail_index=None,
        fragments=[node('L','ligand',100.),node('R','receptor',400.)],trace=[],trace_labels=[],
        contacts=[dict(index=7,number='08',row=row,points=[(100.,150.),(250.,150.),(400.,150.)],
            label=(250.,150.),label_bounds=(234.,134.,32.,32.),radius=14.)],
        index_entries=[dict(index=7)],notes=[],diagnostics=dict(protected_bounds=[(200.,260.,160.,100.)]))


class DiagramEditTests(unittest.TestCase):
    def test_whole_fragment_moves_but_source_chemistry_and_contact_do_not(self):
        base=drawing(); original=deepcopy(base)
        editor=DiagramEditor(base)
        plan=editor.move('receptor:R',0.,40.)
        self.assertEqual(base,original)
        moved=plan['fragments'][1]
        self.assertEqual(moved['positions']['R:O'],(400.,190.))
        self.assertEqual(moved['title']['point'],(400.,155.))
        self.assertEqual(moved['fragment'],original['fragments'][1]['fragment'])
        contact=plan['contacts'][0]
        self.assertEqual(contact['points'][-1],(400.,190.))
        self.assertEqual((contact['index'],contact['number'],contact['row']),
            (7,'08',original['contacts'][0]['row']))
        self.assertEqual(plan['diagnostics']['route_obstacles'],0)

    def test_overlap_is_advisory_and_survives_snapshot_undo_redo(self):
        import json
        base=drawing();original=deepcopy(base);editor=DiagramEditor(base)
        plan=editor.move('receptor:R',-300.,0.)
        self.assertEqual(plan['fragments'][1]['positions']['R:O'],(100.,150.))
        self.assertGreater(plan['diagnostics']['manual_overlap']['structures'],0)
        saved=json.loads(json.dumps(editor.snapshot()))
        self.assertEqual(DiagramEditor(base,saved).plan,plan)
        editor.undo();self.assertFalse(editor.offsets)
        editor.redo();self.assertEqual(editor.plan,plan)
        self.assertEqual(base,original)

    def test_fragment_rectangles_do_not_warn_when_actual_ink_is_clear(self):
        base=drawing()
        for node in base['fragments']:node['bounds']=(50.,50.,450.,200.)
        value=FragmentDragPreview(base,'receptor:R').geometry(0.,0.)
        self.assertEqual(value['overlap']['count'],0)
        self.assertFalse(value['warning'])

    def test_true_atom_title_and_index_overlap_are_diagnostic(self):
        base=drawing()
        base['index_entries']=[dict(index=7,position=(90.,140.),width=40.,height=25.)]
        value=FragmentDragPreview(base,'receptor:R').geometry(-300.,0.)
        self.assertTrue(value['valid'])
        self.assertGreater(value['overlap']['structures'],0)
        self.assertGreater(value['overlap']['titles'],0)
        self.assertGreater(value['overlap']['index'],0)
        self.assertIn('仍可放置',value['warning'])
        self.assertEqual(DiagramEditor(base).move('receptor:R',-300.,0.)['contacts'][0]['points'][-1],(100.,150.))

    def test_boundary_clamps_continuously_and_programmatic_move_matches_preview(self):
        editor=DiagramEditor(drawing());preview=FragmentDragPreview(editor.plan,'receptor:R')
        self.assertEqual(preview.constrain(-10000.,10000.),(-369.,241.))
        value=preview.geometry(-10000.,10000.)
        self.assertTrue(value['clamped']);self.assertTrue(value['valid'])
        self.assertEqual(value['delta'],(-369.,241.))
        moved=editor.move('receptor:R',-10000.,10000.)
        self.assertEqual(moved['fragments'][1]['positions']['R:O'],(31.,391.))
        self.assertEqual(moved['contacts'][0],value['contacts'][0])
        self.assertEqual(len(editor.undo_stack),1)
        editor.move('receptor:R',-10000.,10000.)
        self.assertEqual(len(editor.undo_stack),1)

    def test_initial_overshoot_never_snaps_on_zero_delta(self):
        base=drawing();base['fragments'][1]['title']['bounds']=(-5.,100.,60.,20.)
        preview=FragmentDragPreview(base,'receptor:R')
        self.assertEqual(preview.constrain(0.,0.),(0.,0.))
        self.assertEqual(preview.constrain(-50.,0.),(0.,0.))
        editor=DiagramEditor(base);before=deepcopy(editor.plan)
        editor.move('receptor:R',0.,0.)
        self.assertEqual(editor.plan,before);self.assertFalse(editor.undo_stack)

    def test_edge_detour_clipping_unclips_and_replays_from_absolute_offsets(self):
        import json
        base=drawing();contact=base['contacts'][0]
        contact.update(points=[(100.,150.),(5.,5.),(580.,375.),(400.,150.)],
                       label=(580.,375.),label_bounds=(564.,359.,32.,32.))
        for requested in ((-300.,0.),(169.,0.),(0.,-99.),(0.,241.)):
            value=FragmentDragPreview(base,'receptor:R').geometry(*requested)
            c=value['contacts'][0];dx,dy=value['delta']
            self.assertEqual(c['points'][0],(100.,150.))
            self.assertEqual(c['points'][-1],(400.+dx,150.+dy))
            self.assertTrue(all(0<=x<=600 and 0<=y<=400 for x,y in c['points'][1:-1]))
            x,y,w,h=c['label_bounds']
            self.assertTrue(x>=0 and y>=0 and x+w<=600 and y+h<=400)
            for p in c.get('number_leader',()):self.assertTrue(0<=p[0]<=600 and 0<=p[1]<=400)
        editor=DiagramEditor(base)
        for delta in ((169.,241.),(-120.,-100.),(-40.,-50.)):
            value=FragmentDragPreview(editor.plan,'receptor:R').geometry(*delta)
            plan=editor.move('receptor:R',*delta)
            self.assertEqual(plan['contacts'][0],value['contacts'][0])
            replay=DiagramEditor(base,json.loads(json.dumps(editor.snapshot())))
            self.assertEqual(replay.plan,editor.plan)
        dx,dy=editor.offsets['receptor:R'];editor.move('receptor:R',-dx,-dy)
        final=editor.plan['contacts'][0]
        for key in ('points','label','label_bounds'):self.assertEqual(final[key],contact[key])
        self.assertEqual(final['row'],contact['row'])

    def test_lock_undo_redo_reset_and_serializable_replay(self):
        import json
        editor=DiagramEditor(drawing())
        editor.move('receptor:R',0.,40.)
        saved=json.loads(json.dumps(editor.snapshot()))
        replay=DiagramEditor(drawing(),saved)
        self.assertEqual(replay.plan,editor.plan)
        editor.toggle_lock('receptor:R')
        with self.assertRaises(ValueError): editor.move('receptor:R',1.,0.)
        editor.undo(); self.assertNotIn('receptor:R',editor.locked)
        editor.undo(); self.assertFalse(editor.offsets)
        editor.redo(); self.assertTrue(editor.offsets)
        editor.reset(); self.assertFalse(editor.offsets); self.assertFalse(editor.locked)

    def test_stable_filter_preserves_positions_and_source_numbers(self):
        editor=DiagramEditor(drawing())
        editor.move('receptor:R',0.,40.)
        shown=visible_plan(editor.plan,[7])
        empty=visible_plan(editor.plan,[])
        self.assertEqual([n['positions'] for n in shown['fragments']],
            [n['positions'] for n in empty['fragments']])
        self.assertEqual(shown['contacts'][0]['number'],'08')
        self.assertFalse(empty['contacts'])
        self.assertTrue(all(n['inactive'] for n in empty['fragments']))

    def test_nonfinite_restore_is_rejected(self):
        with self.assertRaises(ValueError):
            DiagramEditor(drawing(),dict(offsets={'receptor:R':[float('nan'),0.]}))


if __name__=='__main__': unittest.main()
