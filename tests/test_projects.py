"""Saved projects preserve historical evidence and never execute imported data."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from interaction_inspector.projects import (ProjectError, make_project, write_project,
    read_project, validate_project, json_data)
from interaction_inspector.analysis_report import safe_svg, report_page, render_report
from tests.fixtures import export_fixture


def result_fixture():
    result = export_fixture()
    atoms = list(result['atoms'].values())
    for number, atom in enumerate(atoms, 1):
        atom['index'] = number
    result['name'] = 'saved_analysis'
    result['chemical_structure'] = dict(atoms=deepcopy(atoms), bonds=[],
        ids_a=[a['id'] for a in atoms if a['chain'] == 'A'],
        ids_b=[a['id'] for a in atoms if a['chain'] == 'B'], nonzero_scopes=[])
    return result


def project_fixture():
    return make_project([dict(result=result_fixture(), title='测试体系',
        ui=dict(page='ligand', types=['hbond'], indices=[0], visible_indices=[0],
            ligand_diagram=dict(candidate='ligand', center=[20., 30.], scale=1.2,
                stable_layout=True, layout_editor={'ligand':dict(version=1,offsets={'site':[3.,4.]},locked=['site'])})),
        view=[1.,0.,0.,0.,1.,0.,0.,0.,1.,0.,0.,-30.,0.,0.,0.,10.,40.,-20.])])


class ProjectTests(unittest.TestCase):
    def test_round_trip_preserves_indices_candidate_status_settings_and_layout(self):
        project = project_fixture()
        before = deepcopy(project)
        with TemporaryDirectory() as temp:
            path = Path(temp)/'project.iiproj'
            write_project(project, path)
            loaded = read_project(path)
        self.assertEqual(loaded, before)
        row = loaded['workspaces'][0]['result']['interactions'][0]
        self.assertEqual(row['status'], before['workspaces'][0]['result']['interactions'][0]['status'])
        self.assertEqual(loaded['workspaces'][0]['ui']['ligand_diagram']['layout_editor'],
                         before['workspaces'][0]['ui']['ligand_diagram']['layout_editor'])
        self.assertEqual(project, before)

    def test_invalid_write_leaves_previous_project_intact(self):
        project = project_fixture()
        with TemporaryDirectory() as temp:
            path = Path(temp)/'project.iiproj'
            write_project(project,path)
            original = path.read_bytes()
            project['workspaces'][0]['result']['interactions'][0]['distance'] = float('nan')
            with self.assertRaises(ProjectError):
                write_project(project,path)
            self.assertEqual(path.read_bytes(), original)

    def test_invalid_identity_or_out_of_scope_endpoint_is_rejected(self):
        for change in ('duplicate','missing_endpoint','scope','nonfinite','overlap'):
            with self.subTest(change=change):
                project = project_fixture()
                result = project['workspaces'][0]['result']
                structure = result['chemical_structure']
                if change == 'duplicate': structure['atoms'].append(deepcopy(structure['atoms'][0]))
                if change == 'missing_endpoint': result['interactions'][0]['a_ids'] = ['absent']
                if change == 'scope': result['interactions'][0]['a_ids'] = structure['ids_b'][:1]
                if change == 'nonfinite': structure['atoms'][0]['coord'][0] = float('inf')
                if change == 'overlap': structure['ids_b'].append(structure['ids_a'][0])
                with self.assertRaises(ProjectError): validate_project(project)

    def test_unknown_schema_and_invalid_display_positions_fail_before_restore(self):
        for change in ('schema','scale','offset','runtime'):
            with self.subTest(change=change):
                project=project_fixture()
                state=project['workspaces'][0]['ui']['ligand_diagram']
                if change=='schema':project['schema']=99
                if change=='scale':state['scale']='invalid'
                if change=='offset':state['layout_editor']['ligand']['offsets']['site']=['x',1]
                if change=='runtime':project['workspaces'][0]['ui']['live_widget']=object()
                with self.assertRaises(ProjectError):validate_project(project)

    def test_json_only_rejects_nonfinite_and_binary_pickle(self):
        with TemporaryDirectory() as temp:
            path=Path(temp)/'project.iiproj'
            for payload in (b'\x80\x04pickle', b'{"value":NaN}', b'not JSON'):
                path.write_bytes(payload)
                with self.assertRaises(ProjectError):read_project(path)
        self.assertEqual(json_data({'value':{2,1}}),{'value':[1,2]})


class OfflineReportTests(unittest.TestCase):
    SVG='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 200 100"><text x="20" y="30">ARG 99</text></svg>'

    def test_report_is_offline_keeps_source_index_candidate_evidence_and_no_script_injection(self):
        result=result_fixture()
        result['warnings'].append('</script><img src=x onerror="alert(1)">')
        contact=dict(index=0,number='07',label=(100.,50.),radius=14.)
        page=report_page(result,'体系 </script>',self.SVG,[contact],[0])
        report=render_report([page])
        self.assertIn('data-index="0"', page['svg'])
        self.assertEqual(page['rows'][0]['number'],'07')
        self.assertEqual(page['rows'][0]['index'],0)
        self.assertNotIn('</script><img',report)
        self.assertIn('\\u003c/script\\u003e',report)
        self.assertNotIn('<script src=',report)
        self.assertIn("default-src 'none'",report)

    def test_active_svg_and_external_assets_rejected(self):
        for body in ('<script>alert(1)</script>','<image href="https://example.org/x.png"/>',
                     '<g onclick="alert(1)"/>','<foreignObject/>','<path style="fill:url(https://x)"/>',
                     '<style>@import url(https://example.org/x.css)</style>',
                     '<path style="fill:url(#ok);stroke:url(https://example.org/x)"/>'):
            with self.subTest(body=body), self.assertRaises(ProjectError):
                safe_svg('<svg xmlns="http://www.w3.org/2000/svg">'+body+'</svg>')

    def test_graph_export_metadata_is_not_reinterpreted_as_new_contacts(self):
        result=result_fixture()
        page=report_page(result,'snapshot',self.SVG,[dict(index=1,number='12',label=(20.,30.))],[1])
        self.assertEqual([r['index'] for r in page['rows']],[1])
        self.assertEqual(page['rows'][0]['status'],result['interactions'][1]['status'])
        self.assertEqual(page['rules_version'],result.get('rules_version') or 'unknown')
        self.assertIn('data-index="1"',page['svg'])
        self.assertNotIn('data-index="0"',page['svg'])


if __name__=='__main__':unittest.main()
