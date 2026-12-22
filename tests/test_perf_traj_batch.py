"""Regression and parity tests for trajectory, batch, fingerprint, project, and report optimizations."""
from copy import deepcopy
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from interaction_inspector import engine
from interaction_inspector.analysis_report import ProjectError, render_report, report_page, safe_svg
from interaction_inspector.comparison import completed_record
from interaction_inspector.ensemble import aggregate_ensemble, compact_record
from interaction_inspector.fingerprint import build_fingerprint
from interaction_inspector.projects import make_project, read_project, write_project
from interaction_inspector.residue_mapping import plan_mapping
from interaction_inspector.trajectory_data import SealedAtoms, capture_topology
from interaction_inspector.trajectory_engine import ReceptorPlanCache, TrajectoryChemistryCache, compute_sealed_frame
from tests.fixtures import atom
from tests.test_cross_comparison import SEQUENCE, add_contact, record as make_cmp_record
from tests.test_projects import result_fixture

try:
    from pymol import cmd
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector import bridge, ui
    from interaction_inspector.batch_dialog import BatchScreeningDialog
    from interaction_inspector.trajectory_reader import TrajectoryReader
except ImportError:
    cmd = None
    QtWidgets = None


def _rich_complex_inputs():
    """Build a multi-feature complex covering H-bond, hydrophobic, salt bridge, pi, halogen, metal, water."""
    atoms = [
        # Receptor A: PHE ring + LYS cation + ASP anion + polar backbone + water
        atom(1, 'N', 'N', (0.0, 0.0, 0.0), resn='PHE', resi='10', chain='A'),
        atom(2, 'H', 'H', (0.0, 1.0, 0.0), resn='PHE', resi='10', chain='A'),
        atom(3, 'CA', 'C', (1.45, 0.0, 0.0), resn='PHE', resi='10', chain='A'),
        atom(4, 'CB', 'C', (2.0, 1.4, 0.0), resn='PHE', resi='10', chain='A'),
        atom(5, 'CG', 'C', (2.5, 2.5, 0.0), resn='PHE', resi='10', chain='A'),
        atom(6, 'CD1', 'C', (3.89, 2.5, 0.0), resn='PHE', resi='10', chain='A'),
        atom(7, 'CE1', 'C', (4.59, 3.7, 0.0), resn='PHE', resi='10', chain='A'),
        atom(8, 'CZ', 'C', (3.89, 4.9, 0.0), resn='PHE', resi='10', chain='A'),
        atom(9, 'CE2', 'C', (2.5, 4.9, 0.0), resn='PHE', resi='10', chain='A'),
        atom(10, 'CD2', 'C', (1.8, 3.7, 0.0), resn='PHE', resi='10', chain='A'),
        atom(11, 'NZ', 'N', (0.0, 4.0, 3.0), resn='LYS', resi='11', chain='A', formal_charge=1),
        atom(12, 'HZ1', 'H', (0.8, 4.0, 3.0), resn='LYS', resi='11', chain='A'),
        atom(13, 'OD1', 'O', (6.0, 0.0, 0.0), resn='ASP', resi='12', chain='A', formal_charge=-1),
        atom(14, 'OD2', 'O', (6.0, 1.8, 0.0), resn='ASP', resi='12', chain='A'),
        atom(15, 'ZN', 'ZN', (8.0, 2.0, 0.0), resn='ZN', resi='90', chain='A', formal_charge=2),
        # Water bridging A:N (0,0,0) and B:O1
        atom(16, 'O', 'O', (1.5, -2.5, 0.0), resn='HOH', resi='201', chain='W', bridge_water=True),
        atom(17, 'H1', 'H', (1.0, -1.6, 0.0), resn='HOH', resi='201', chain='W'),
        atom(18, 'H2', 'H', (2.4, -2.6, 0.0), resn='HOH', resi='201', chain='W'),
        # Ligand B: aromatic ring + carboxylate + halogen + donor + metal donor
        atom(19, 'C1', 'C', (2.5, 2.5, 3.6), resn='LIG', resi='1', chain='B'),
        atom(20, 'C2', 'C', (3.89, 2.5, 3.6), resn='LIG', resi='1', chain='B'),
        atom(21, 'C3', 'C', (4.59, 3.7, 3.6), resn='LIG', resi='1', chain='B'),
        atom(22, 'C4', 'C', (3.89, 4.9, 3.6), resn='LIG', resi='1', chain='B'),
        atom(23, 'C5', 'C', (2.5, 4.9, 3.6), resn='LIG', resi='1', chain='B'),
        atom(24, 'C6', 'C', (1.8, 3.7, 3.6), resn='LIG', resi='1', chain='B'),
        atom(25, 'O1', 'O', (3.8, -2.5, 0.0), resn='LIG', resi='1', chain='B', acceptor=True),
        atom(26, 'CL1', 'CL', (4.5, 0.0, 0.0), resn='LIG', resi='1', chain='B'),
        atom(27, 'C7', 'C', (3.0, 0.0, 0.0), resn='LIG', resi='1', chain='B'),
        atom(28, 'N1', 'N', (6.5, 2.2, 0.0), resn='LIG', resi='1', chain='B', acceptor=True),
    ]
    ids = [a['id'] for a in atoms]
    bonds = [
        (ids[0], ids[1], 1), (ids[0], ids[2], 1), (ids[2], ids[3], 1), (ids[3], ids[4], 1),
        (ids[4], ids[5], 1.5), (ids[5], ids[6], 1.5), (ids[6], ids[7], 1.5),
        (ids[7], ids[8], 1.5), (ids[8], ids[9], 1.5), (ids[9], ids[4], 1.5),
        (ids[10], ids[11], 1),
        (ids[15], ids[16], 1), (ids[15], ids[17], 1),
        (ids[18], ids[19], 1.5), (ids[19], ids[20], 1.5), (ids[20], ids[21], 1.5),
        (ids[21], ids[22], 1.5), (ids[22], ids[23], 1.5), (ids[23], ids[18], 1.5),
        (ids[25], ids[26], 1), (ids[24], ids[26], 1), (ids[26], ids[27], 1),
    ]
    ids_a = set(ids[:15])
    ids_b = set(ids[18:])
    return atoms, bonds, ids_a, ids_b


class PurePythonTrajBatchTests(unittest.TestCase):
    def test_compute_sealed_frame_matches_engine_with_and_without_numpy(self):
        atoms, bonds, ids_a, ids_b = _rich_complex_inputs()
        base_source = dict(atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=ids_b,
                           settings={}, nonzero_scopes=set())
        topology = capture_topology(base_source)
        chem_np = TrajectoryChemistryCache()
        chem_py = TrajectoryChemistryCache()

        for step in range(4):
            cur = deepcopy(base_source)
            for a in cur['atoms']:
                if a['chain'] == 'B':
                    a['coord'][0] += step * 0.25
                    a['coord'][2] += step * 0.1
            sealed_payload = dict(
                cur,
                atoms=SealedAtoms(topology, (a['coord'] for a in cur['atoms'])),
                bonds=topology.bonds,
                ids_a=topology.ids_a,
                ids_b=topology.ids_b,
                nonzero_scopes=topology.nonzero_scopes,
            )
            expected = engine.analyze(cur['atoms'], cur['bonds'], cur['ids_a'], cur['ids_b'],
                                      cur['settings'], cur['nonzero_scopes'])
            got_np = compute_sealed_frame(sealed_payload, chem_np)
            with patch('interaction_inspector.trajectory_engine._numpy', return_value=None):
                got_py = compute_sealed_frame(sealed_payload, chem_py)
            self.assertEqual(got_np, expected)
            self.assertEqual(got_py, expected)

    def test_receptor_plan_cache_matches_engine_and_handles_warnings(self):
        atoms, bonds, ids_a, ids_b = _rich_complex_inputs()
        # Move ligand onto a separate object so ReceptorPlanCache activates
        for a in atoms:
            if a['id'] in ids_b:
                a['object'] = 'lig_obj'
        cache = ReceptorPlanCache()
        for shift in (0.0, 0.3, -0.4):
            cur_atoms = deepcopy(atoms)
            for a in cur_atoms:
                if a['id'] in ids_b:
                    a['coord'][0] += shift
            expected = engine.analyze(cur_atoms, bonds, ids_a, ids_b, {})
            with cache.activate():
                got = engine.analyze(cur_atoms, bonds, ids_a, ids_b, {})
            self.assertEqual(got, expected)
        self.assertEqual(cache.build_count, 1)

    def test_fingerprint_identity_fast_path_and_mutation_parity(self):
        shared_a = make_cmp_record('ref', 'A')
        shared_b = deepcopy(shared_a)
        shared_b['name'] = 'pose_2'
        shared_b['label'] = 'Pose 2'
        shared_b['state'] = 2
        add_contact(shared_a, 3, status='matched', distance=2.8)
        add_contact(shared_b, 3, status='matched', distance=2.9)
        add_contact(shared_b, 5, kind='hydrophobic', status='matched', distance=3.8)

        mutated_seq = SEQUENCE.copy()
        mutated_seq[2] = 'GLU'
        mutated = make_cmp_record('mut', 'X', mutated_seq, start=101)
        add_contact(mutated, 103, status='matched', distance=3.0)

        matrix = build_fingerprint([shared_a, shared_b, mutated], reference_index=0)
        # Shared receptor column matches plan_mapping(ref, ref)
        self.assertEqual(matrix['columns'][1]['mapping'], plan_mapping(shared_a, shared_a))
        self.assertEqual(matrix['rows'][2]['cells'][1]['state'], 'comparable')
        self.assertEqual(matrix['rows'][2]['cells'][2]['mapping_status'], 'mutation')
        self.assertEqual(matrix['rows'][2]['cells'][2]['state'], 'unavailable')
        self.assertEqual(matrix['rows'][4]['cells'][1]['features'][0]['source_rows'], [1])

    def test_project_v1_v2_roundtrip_interleaved_atoms_and_rejection(self):
        r1 = result_fixture()
        # Interleave A and B atoms in both systems while keeping the shared receptor identical
        atoms_ordered = r1['chemical_structure']['atoms']
        a_only = [x for x in atoms_ordered if x['id'] in r1['chemical_structure']['ids_a']]
        b_only = [x for x in atoms_ordered if x['id'] in r1['chemical_structure']['ids_b']]
        interleaved = [b_only[0]] + a_only + b_only[1:]
        r1['chemical_structure']['atoms'] = deepcopy(interleaved)
        r2 = deepcopy(r1)
        r2['name'] = 'saved_2'
        r2['chemical_structure']['atoms'][0]['coord'][0] += 0.5
        r2['interactions'] = []
        r2['summary'] = []
        entries = [
            dict(result=r1, title='Sys 1', ui=dict(page='pair'), view=None),
            dict(result=r2, title='Sys 2', ui=dict(page='pair'), view=None),
        ]
        proj = make_project(entries, active=0)
        before = deepcopy(proj)

        with TemporaryDirectory() as tmp:
            p_v2 = Path(tmp) / 'v2.iiproj'
            p_v1 = Path(tmp) / 'v1.iiproj'
            write_project(proj, p_v2, schema_version=2)
            write_project(proj, p_v1, schema_version=1)
            raw_v2 = json.loads(p_v2.read_text(encoding='utf-8'))
            self.assertEqual(raw_v2['schema'], 2)
            self.assertIn('shared_receptors', raw_v2)
            self.assertEqual(len(raw_v2['shared_receptors']), 1)
            self.assertLess(p_v2.stat().st_size, p_v1.stat().st_size)
            self.assertEqual(read_project(p_v2), before)
            self.assertEqual(read_project(p_v1), before)

            # Corrupt shared_receptors reference -> rejected
            raw_v2['workspaces'][0]['result']['chemical_structure']['shared_receptor'] = 'missing'
            p_bad = Path(tmp) / 'bad.iiproj'
            p_bad.write_text(json.dumps(raw_v2), encoding='utf-8')
            with self.assertRaises(ProjectError):
                read_project(p_bad)

            # NaN / Inf / runtime object rejection
            p_nan = Path(tmp) / 'nan.iiproj'
            p_nan.write_text('{"format":"interaction-inspector-project","schema":1,"workspaces":[]}', encoding='utf-8')
            with self.assertRaises(ProjectError):
                read_project(p_nan)

        bad_entries = deepcopy(entries)
        bad_entries[0]['result']['interactions'][0]['distance'] = float('nan')
        with self.assertRaises(ProjectError):
            make_project(bad_entries)

        bad_ui = deepcopy(entries)
        bad_ui[0]['ui']['bad'] = object()
        with self.assertRaises(ProjectError):
            make_project(bad_ui)

    def test_single_pass_svg_sanitization_and_xss_rejection(self):
        result = result_fixture()
        svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100"><line x1="0" y1="0" x2="50" y2="50" stroke="#000"/></svg>'
        page = report_page(result, 'Safe', svg, [dict(index=0, number='01', label=(25., 25.), radius=14.)], [0])
        with patch('interaction_inspector.analysis_report.safe_svg', wraps=safe_svg) as spy:
            html = render_report([page])
            self.assertEqual(spy.call_count, 0)
            self.assertIn('data-index="0"', page['svg'])
            self.assertIn('data-index=\\"0\\"', html)

        # Mutating page['svg'] after report_page must still be rejected by render_report
        evil_page = dict(page, svg='<svg xmlns="http://www.w3.org/2000/svg"><script>alert(1)</script></svg>')
        with self.assertRaises(ProjectError):
            render_report([evil_page])


@unittest.skipIf(cmd is None or QtWidgets is None, 'Native PyMOL/Qt required')
class NativeTrajBatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        for r in list(bridge._RESULTS.values()):
            bridge.clear_result(r)
        cmd.reinitialize()

    def tearDown(self):
        for r in list(bridge._RESULTS.values()):
            bridge.clear_result(r)

    def test_read_batch_numpy_and_stdlib_parity_and_validation_catches_edits(self):
        cmd.fab('AVDKLY', 'traj_cpx', chain='A')
        for st in range(2, 6):
            cmd.create('traj_cpx', 'traj_cpx', 1, st)
            cmd.translate([0.1 * st, 0.0, 0.0], 'traj_cpx and resi 6', state=st)

        r1 = TrajectoryReader('traj_cpx and resi 1-3', 'traj_cpx and resi 4-6', {}, sealed=True)
        r2 = TrajectoryReader('traj_cpx and resi 1-3', 'traj_cpx and resi 4-6', {}, sealed=True)
        try:
            batch_np = r1.read_batch([1, 2, 3, 4, 5], chunk_size=2)
            with patch('interaction_inspector.coordinate_block._numpy', return_value=None):
                batch_py = r2.read_batch([1, 2, 3, 4, 5], chunk_size=2)
            self.assertEqual([b['source_signature'] for b in batch_np],
                             [b['source_signature'] for b in batch_py])
            self.assertEqual([b['atoms'].coordinates.packed for b in batch_np],
                             [b['atoms'].coordinates.packed for b in batch_py])

            # Mid-run coordinate edit on frame 3 -> only frame 3 fails validation (NA)
            self.assertTrue(r1.begin_validation()[0])
            cmd.translate([5.0, 0.0, 0.0], 'traj_cpx', state=3)
            statuses = [r1.validate(b['state'], b['source_signature'])[0] for b in batch_np]
            self.assertEqual(statuses, [True, True, False, True, True])
            self.assertTrue(r1.end_validation()[0])

            # Metadata edit invalidates end_validation()
            cmd.alter('traj_cpx and resi 1 and name CA', 'formal_charge=1')
            self.assertFalse(r1.end_validation()[0])
        finally:
            r1.close()
            r2.close()

    def test_20_pose_batch_screening_shared_receptor_and_deferred_publish(self):
        cmd.fab('ACDEFG', 'rec_b', chain='A')
        cmd.fragment('benzene', 'lig_b')
        c = cmd.get_atom_coords('rec_b and resi 3 and name CA')
        cmd.translate([c[0], c[1], c[2] + 3.8], 'lig_b')
        for st in range(2, 21):
            cmd.create('lig_b', 'lig_b', 1, st)
            cmd.translate([0.05 * st, 0.0, 0.0], 'lig_b', state=st)

        insp = ui.Inspector()
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(insp.clear_all_workspaces)
        self.addCleanup(insp.close)

        dlg = insp.open_batch_screening()
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(dlg.close)
        dlg.auto_open_compare.setChecked(False)
        dlg._check_visible(False)
        dlg.search_edit.setText('lig_b')
        dlg._check_visible(True)
        entries = dlg.checked_entries()
        self.assertEqual(len(entries), 20)

        payloads = []
        dlg.batch_completed.connect(payloads.append)
        dlg.run_batch()
        while not payloads or len(insp._workspaces) < 20:
            self.app.processEvents()
            QtCore.QThread.msleep(2)
        self.assertEqual(dlg._receptor_plan_cache.build_count, 1)

        items = payloads[0]['items']
        self.assertEqual(len(items), 20)
        # Verify exact parity against standalone run_analysis for poses 1 and 20
        for idx in (0, 19):
            exact = bridge.run_analysis('model rec_b', 'model lig_b', state=idx + 1)
            self.addCleanup(bridge.clear_result, exact)
            self.assertEqual(items[idx][1]['interactions'], exact['interactions'])

        self.assertEqual(len(insp._workspaces), 20)
        ws_results = [e['result'] for e in insp._workspaces.values()]
        # 0..18 suspended, 19 active
        self.assertTrue(all(bridge.is_suspended(r) for r in ws_results[:-1]))
        self.assertTrue(bridge.is_active(ws_results[-1]))
        # Switching to suspended workspace 0 lazily materializes it
        self.assertTrue(insp.switch_workspace(ws_results[0]['name']))
        self.assertTrue(bridge.is_active(ws_results[0]))

    def test_finalize_suspended_batch_item_prefers_binary_digest_and_releases_deferred(self):
        from types import SimpleNamespace
        from interaction_inspector.advanced_tools import AnalysisToolsMixin

        released = []

        class _BinaryOnlyGuard:
            binary_digest = 'bin-digest-xyz'
            closed = False

            @property
            def digest(self):
                raise AssertionError('must not access legacy .digest when binary_digest exists')

            def _release_deferred(self):
                released.append(True)

            def close(self):
                self.closed = True

        atoms, bonds, ids_a, ids_b = _rich_complex_inputs()
        guard = _BinaryOnlyGuard()
        prepared = dict(
            atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=ids_b,
            nonzero_scopes=set(), selection_a='rec', selection_b='lig',
            requested_selection_a='rec', requested_selection_b='lig',
            selection_resolution={'active': False, 'mode': 'auto'},
            overlap_mode='auto', water_selection=None, state=1,
            object_states={'demo_complex': 1}, name_base='ia_batch_bin',
            structure_digest='struct-dig-1', receptor_digest='rec-dig-1',
            source_guard=guard, finalized=False,
        )
        computed = {'interactions': [], 'summary': [], 'warnings': [], 'parameters': {}}
        host = SimpleNamespace()
        with patch('interaction_inspector.structure_guard.check_signature', return_value=(True, '')):
            result = AnalysisToolsMixin._finalize_suspended_batch_item(
                host, prepared, computed,
                radius=0.08, label_mode='auto', focus_mode='local',
                focus_radius=5.0, lock_camera=False, atom_labels=True,
            )
        self.addCleanup(bridge.clear_result, result)
        self.assertEqual(released, [True])
        self.assertEqual(result['source_validation'], {'status': 'current', 'signature': 'bin-digest-xyz'})
        self.assertEqual(result['structure_digest'], 'struct-dig-1')
        self.assertEqual(result['receptor_digest'], 'rec-dig-1')
        self.assertEqual(result['chemical_structure']['structure_digest'], 'struct-dig-1')
        self.assertEqual(result['chemical_structure']['receptor_digest'], 'rec-dig-1')
        self.assertTrue(bridge.is_suspended(result))


if __name__ == '__main__':
    unittest.main()
