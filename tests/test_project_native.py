"""Native project recovery, isolated copies and the integrated tool entry points."""
from copy import deepcopy
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic, sleep
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge, ui
    from interaction_inspector.project_scene import restore_scene, capture_atom_metadata
    from interaction_inspector.structure_guard import check_signature
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class NativeProjectTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_class=QtCore.QSettings

    def setUp(self):
        for result in list(bridge._RESULTS.values()): bridge.clear_result(result)
        cmd.reinitialize()
        cmd.fab('AVDKLY','project_rec',chain='A')
        cmd.fragment('benzene','project_lig')
        c=cmd.get_atom_coords('project_rec and resi 3 and name CA')
        cmd.translate([c[0],c[1],c[2]+3.5],'project_lig')
        self.temp=TemporaryDirectory()
        self.settings=self.settings_class(str(Path(self.temp.name)/'settings.ini'),self.settings_class.IniFormat)
        self.settings_patch=patch.object(QtCore,'QSettings',return_value=self.settings)
        self.settings_patch.start()
        self.owner=ui.Inspector();self.owner.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.owner.resize(640,900);self.owner.show()
        self.result=bridge.run_analysis('model "project_rec"','model "project_lig"')
        self.owner._commit_result(self.result)
        self.owner.tabs.setCurrentWidget(self.owner.ligand_diagram)
        self.pump()

    def pump(self, timeout=10.):
        end=monotonic()+timeout
        while True:
            self.app.processEvents()
            if getattr(self.owner.ligand_diagram,'_layout_job_key',None) is None:
                break
            if monotonic()>end: self.fail('Project diagram did not finish')
            sleep(.001)
        for _ in range(3):self.app.processEvents()

    def tearDown(self):
        self.owner._cancel_on_destroy()
        for name in ('display_timer','source_timer','debounce','reflow'):
            getattr(self.owner,name).stop()
        self.owner.close();self.owner.deleteLater()
        self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        for result in list(bridge._RESULTS.values()):bridge.clear_result(result)
        self.settings_patch.stop();self.temp.cleanup()

    def original_atoms(self):
        return [(obj,a.index,tuple(a.coord),a.b,a.q,a.formal_charge)
                for obj in ('project_rec','project_lig') for a in cmd.get_model('model "'+obj+'"').atom]

    def test_replay_preserves_originals_contacts_and_live_guard(self):
        before=self.original_atoms();old=deepcopy(self.result)
        saved=deepcopy(self.result);saved.pop('target_labels',None)
        replay, identities, copies=restore_scene(saved,capture_atom_metadata(self.result))
        self.assertEqual(len(replay['interactions']),len(self.result['interactions']))
        self.assertEqual([r['distance'] for r in replay['interactions']], [r['distance'] for r in self.result['interactions']])
        self.assertEqual([r['status'] for r in replay['interactions']], [r['status'] for r in self.result['interactions']])
        self.assertTrue(check_signature(bridge.result_guard(replay))[0])
        self.assertEqual(self.original_atoms(),before)
        self.assertEqual(self.result,old)
        self.assertTrue(identities)
        self.assertEqual(len(replay['target_labels']),2)
        for label,source in zip(replay['target_labels'],('project_rec','project_lig')):
            self.assertIn(source,label)
            self.assertLess(len(label),150)
            self.assertNotIn('index ',label)
            self.assertNotIn('ii_project_',label)
        bridge.clear_result(replay)
        self.assertFalse(set(copies)&set(cmd.get_names('objects')))

    def test_replay_keeps_explicit_human_readable_target_labels(self):
        saved=deepcopy(self.result)
        saved['target_labels']=['受体 · 自定义口袋','配体 · 苯环']
        replay,_identities,_copies=restore_scene(saved)
        self.assertEqual(replay['target_labels'],saved['target_labels'])
        bridge.clear_result(replay)

    def test_copy_cleanup_protects_same_name_replacement(self):
        replay,_identities,copies=restore_scene(self.result)
        replaced=copies[0]
        cmd.delete(replaced)
        cmd.create(replaced,'project_rec')
        count=cmd.count_atoms('model "'+replaced+'"')
        bridge.clear_result(replay)
        self.assertEqual(cmd.count_atoms('model "'+replaced+'"'),count)

    def test_replay_preserves_historical_rules_and_plugin_versions_after_resave(self):
        historical=deepcopy(self.result)
        historical['rules_version']='historical-rules-0.7'
        historical['plugin_version']='historical-plugin-1.4'
        replay,_identities,_copies=restore_scene(historical)
        self.assertEqual(replay['rules_version'],historical['rules_version'])
        self.assertEqual(replay['plugin_version'],historical['plugin_version'])
        self.assertEqual(replay['project_origin']['saved_plugin_version'],historical['plugin_version'])
        self.assertIn('restored_with_version',replay['project_origin'])
        self.owner._commit_result(replay);self.pump()
        saved=self.owner.save_project_file(Path(self.temp.name)/'historical.iiproj')
        restored=next(w['result'] for w in saved['workspaces'] if w['result']['name']==replay['name'])
        self.assertEqual(restored['rules_version'],'historical-rules-0.7')
        self.assertEqual(restored['plugin_version'],'historical-plugin-1.4')

    def test_missing_or_empty_historical_versions_remain_unknown_on_replay(self):
        source=self.original_atoms()
        for value in (None,''):
            with self.subTest(value=value):
                saved=deepcopy(self.result)
                for key in ('plugin_version','rules_version'):
                    if value is None:saved.pop(key,None)
                    else:saved[key]=value
                before=deepcopy(saved)
                replay,_identities,_copies=restore_scene(saved)
                try:
                    self.assertEqual(replay['rules_version'],'unknown')
                    self.assertEqual(replay['plugin_version'],'unknown')
                    self.assertEqual(replay['project_origin']['saved_rules_version'],value)
                    self.assertEqual(replay['project_origin']['saved_plugin_version'],value)
                    self.assertTrue(check_signature(bridge.result_guard(replay))[0])
                    self.assertEqual(self.original_atoms(),source)
                    self.assertEqual(saved,before)
                finally:bridge.clear_result(replay)

    def test_cancel_second_system_rolls_back_staged_copies_and_preserves_current_workspace(self):
        from interaction_inspector.project_scene import private_copy_selections
        from interaction_inspector.projects import ProjectError
        from interaction_inspector.structure_guard import private_selections
        cmd.create('project_second','project_rec')
        second=bridge.run_analysis('project_second','project_lig')
        self.owner._commit_result(second);self.pump()
        path=Path(self.temp.name)/'two.iiproj'
        self.owner.save_project_file(path)
        current=self.owner.result;before_atoms=self.original_atoms()
        before_objects=set(cmd.get_names('objects'))
        before_guards=set(private_selections());before_copies=set(private_copy_selections())
        before_workspaces=dict(self.owner._workspaces)
        before_view=tuple(cmd.get_view());calls=[]
        def cancel(index,count):
            calls.append((index,count))
            return index<1
        with self.assertRaisesRegex(ProjectError,'取消'):
            self.owner.load_project_file(path,progress=cancel)
        self.assertEqual(calls,[(0,2),(1,2)])
        self.assertIs(self.owner.result,current)
        self.assertEqual(set(self.owner._workspaces),set(before_workspaces))
        for name,entry in before_workspaces.items():
            self.assertIs(self.owner._workspaces[name]['result'],entry['result'])
        self.assertEqual(set(cmd.get_names('objects')),before_objects)
        self.assertEqual(set(private_selections()),before_guards)
        self.assertEqual(set(private_copy_selections()),before_copies)
        self.assertEqual(self.original_atoms(),before_atoms)
        self.assertLess(max(abs(a-b) for a,b in zip(before_view,cmd.get_view())),1e-5)
        self.assertTrue(check_signature(bridge.result_guard(current))[0])

    def test_import_uses_new_names_when_user_objects_already_occupy_copy_names(self):
        name='ii_project_project_rec01'
        cmd.create(name,'project_lig')
        before=[(a.index,a.name,tuple(a.coord)) for a in cmd.get_model('model '+name).atom]
        replay,_identities,copies=restore_scene(self.result)
        self.assertNotIn(name,copies)
        self.assertEqual([(a.index,a.name,tuple(a.coord)) for a in cmd.get_model('model '+name).atom],before)
        bridge.clear_result(replay)
        self.assertEqual([(a.index,a.name,tuple(a.coord)) for a in cmd.get_model('model '+name).atom],before)

    def test_reanalysis_transfers_copy_ownership_until_last_result_is_cleared(self):
        replay,_identities,copies=restore_scene(self.result)
        other=bridge.run_analysis(replay['selection_a'],replay['selection_b'])
        bridge.clear_result(replay)
        self.assertTrue(set(copies)<=set(cmd.get_names('objects')))
        bridge.clear_result(other)
        self.assertFalse(set(copies)&set(cmd.get_names('objects')))

    def test_project_load_restores_editor_and_filters_after_sources_are_gone(self):
        graph=self.owner.ligand_diagram
        graph.set_editing(True)
        moved=False
        for node in graph._peptide_plan['fragments']:
            for dx,dy in ((2.,0.),(-2.,0.),(0.,2.),(0.,-2.)):
                if graph.move_fragment(node['occurrence'],dx,dy):
                    moved=True;break
            if moved:break
        self.assertTrue(moved)
        graph.toggle_fragment_lock()
        saved_state=graph.view_state()
        path=Path(self.temp.name)/'saved.iiproj'
        self.owner.save_project_file(path)
        old_rows=deepcopy(self.result['interactions'])
        self.owner.clear_all_workspaces()
        cmd.delete('project_rec');cmd.delete('project_lig')
        records=self.owner.load_project_file(path)
        self.owner.tabs.setCurrentWidget(graph);self.pump()
        self.assertEqual(len(records),1)
        self.assertEqual([r['distance'] for r in records[0]['interactions']],[r['distance'] for r in old_rows])
        self.assertTrue(graph._editor.locked)
        self.assertTrue(graph._editor.offsets)
        self.assertEqual([tuple(v) for v in graph._editor.offsets.values()],
                         [tuple(v) for v in next(iter(saved_state['layout_editor'].values()))['offsets'].values()])
        self.assertTrue(check_signature(bridge.result_guard(records[0]))[0])

    def test_offline_snapshot_import_is_marked_stale_and_cannot_focus_live_sources(self):
        path=Path(self.temp.name)/'offline.iiproj'
        self.owner.save_project_file(path)
        records=self.owner.load_project_file(path,restore_structures=False)
        self.pump()
        self.assertTrue(self.owner._source_stale)
        self.assertIsNone(bridge.result_guard(records[0]))
        self.assertNotIn(records[0]['name'],cmd.get_names('objects'))

    def test_menu_tools_open_with_workspace_results_without_modifying_source(self):
        before=self.original_atoms()
        # Distinct source identities are needed to preserve two workspaces.
        cmd.create('project_second','project_rec')
        second=bridge.run_analysis('project_second','project_lig')
        self.owner._commit_result(second);self.pump()
        self.owner.open_cross_comparison()
        self.owner.open_ensemble()
        self.owner.open_interface_area()
        self.assertEqual(set(self.owner._tool_dialogs),{'fingerprint','ensemble','area'})
        self.assertEqual(self.owner._tool_dialogs['fingerprint'].result_views.currentIndex(),1)
        for dialog in self.owner._tool_dialogs.values():self.assertTrue(dialog.isVisible())
        self.assertEqual(self.original_atoms(),before)


if __name__=='__main__':unittest.main()
