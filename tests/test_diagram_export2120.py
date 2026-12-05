"""Detached figure rendering, frozen provenance and native export controls."""
from copy import deepcopy
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore,QtGui,QtWidgets
    from interaction_inspector.diagram_export import (DiagramSnapshot,ExportOptions,DiagramRenderer,
        DiagramExportDialog,capture_diagram,_FigureItem,_PenProxy)
    from interaction_inspector.peptide_drawing import _AtomItem,_BondItem,PeptideContactLabel
    from interaction_inspector.theme import PluginTheme
    from tests.test_peptide_drawing import _regional_fixture
except ImportError:
    QtWidgets=None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class DiagramExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def native(self):
        if os.name!='nt' or self.app.platformName()=='windows':return False
        child=subprocess.run([sys.executable,'-m','unittest',
            'tests.test_diagram_export2120.DiagramExportTests.'+self._testMethodName],
            cwd=Path(__file__).resolve().parents[1],env=dict(os.environ,QT_QPA_PLATFORM='windows'),
            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=35)
        self.assertEqual(child.returncode,0,child.stdout+child.stderr)
        return True

    def renderer(self,**options):
        snapshot=DiagramSnapshot(deepcopy(_regional_fixture()),'#333333','public synthetic example',
            '总览 · 2 / 2 条','二维拓扑示意；不表示三维距离。')
        renderer=DiagramRenderer(snapshot,ExportOptions(**options))
        self.addCleanup(renderer.owner.deleteLater)
        return renderer

    def graph(self):
        graph=QtWidgets.QWidget();graph.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        graph.theme=PluginTheme('#333333');graph.result={'name':'source_one','target_objects':{'A':['synthetic_rec'],'B':['synthetic_lig']}}
        graph._peptide_plan=_regional_fixture();graph.atom_items={'a':object()}
        graph._layout_job_key=None;graph._rendered_result=graph.result
        graph.visible_indices=[5,7];graph._rendered_indices=(5,7)
        graph.count_label=QtWidgets.QLabel('总览 · 2 / 2 条');graph.disclaimer=QtWidgets.QLabel('二维示意')
        graph.has_active_drag=lambda:False;graph.export_stem=lambda:'synthetic-contact'
        self.addCleanup(graph.deleteLater)
        return graph

    def test_snapshot_is_frozen_and_rejects_active_drag_without_cancelling_it(self):
        if self.native():return
        graph=self.graph();snapshot=capture_diagram(graph);before=deepcopy(snapshot.plan)
        self.assertNotIn(snapshot.font_family.lower(),('simsun','宋体','ms shell dlg 2','times new roman'))
        graph._peptide_plan['contacts'].clear();graph.result['name']='different'
        self.assertEqual(snapshot.plan,before);self.assertEqual(snapshot.indices,(5,7))
        graph.has_active_drag=lambda:True
        with self.assertRaisesRegex(ValueError,'松开鼠标'):capture_diagram(graph)
        self.assertTrue(graph.has_active_drag())

    def test_preview_and_png_share_pixels_and_dpi_and_all_contacts(self):
        if self.native():return
        renderer=self.renderer(width=900,dpi=300)
        with TemporaryDirectory() as directory:
            path=Path(directory)/'figure.png';renderer.export(path)
            image=QtGui.QImage(str(path));reference=renderer.preview((900,16000))
            self.assertEqual(image.convertToFormat(QtGui.QImage.Format_ARGB32),
                             reference.convertToFormat(QtGui.QImage.Format_ARGB32))
            self.assertEqual(image.width(),900)
            self.assertAlmostEqual(image.dotsPerMeterX()*.0254,300,delta=.1)
            self.assertEqual(image.text('Contact source indices'),'5,7')
            self.assertEqual(image.pixelColor(0,0),QtGui.QColor('#ffffff'))

    def test_transparent_background_has_no_opaque_white_atom_plates(self):
        if self.native():return
        renderer=self.renderer(width=900,background='transparent')
        image=renderer.image()
        self.assertEqual(image.pixelColor(0,0).alpha(),0)
        opaque=white=0
        for x in range(0,image.width(),2):
            for y in range(0,image.height(),2):
                c=image.pixelColor(x,y)
                opaque+=c.alpha()>200
                white+=c.alpha()>200 and c.red()>245 and c.green()>245 and c.blue()>245
        self.assertGreater(opaque,100);self.assertEqual(white,0)

    def test_font_size_scales_atoms_titles_numbers_and_line_width_reaches_bonds(self):
        if self.native():return
        renderer=self.renderer(font_scale=1.5,line_scale=2)
        for cls in (_AtomItem,PeptideContactLabel):
            items=[i for i in renderer.items if isinstance(i.source,cls)]
            self.assertTrue(items);self.assertTrue(all(i.scale()==1.5 for i in items))
        titles=[i for i in renderer.items if i.source.data(0)=='peptide_residue_title']
        self.assertTrue(titles);self.assertTrue(all(i.scale()==1.5 for i in titles))
        image=QtGui.QImage(20,20,QtGui.QImage.Format_ARGB32_Premultiplied)
        painter=QtGui.QPainter(image);proxy=_PenProxy(painter,renderer.options,'#fff')
        proxy.setPen(QtGui.QPen(QtGui.QColor('#000'),1.5))
        self.assertEqual(painter.pen().widthF(),3);painter.end()
        self.assertTrue(any(isinstance(i.source,_BondItem) for i in renderer.items))

    def test_svg_retains_chemistry_numbers_regions_and_candidate_description(self):
        if self.native():return
        renderer=self.renderer(width=1000,background='transparent')
        with TemporaryDirectory() as directory:
            path=Path(directory)/'figure.svg';renderer.export(path)
            xml=ElementTree.fromstring(path.read_bytes());text=' '.join(' '.join(xml.itertext()).split())
            for token in ('06','08','ARG','ASP','受体区域 A','选取区域 B','候选','5,7'):
                self.assertIn(token,text)
            self.assertEqual(xml.attrib['viewBox'].split()[-2:],[str(renderer.pixel_size.width()),str(renderer.pixel_size.height())])
            self.assertNotIn('可编辑画布',text)

    def test_crop_keeps_every_item_and_fixed_height_does_not_distort_geometry(self):
        if self.native():return
        renderer=self.renderer(width=1000,height=800)
        for item in renderer.items:
            self.assertTrue(renderer.bounds.contains(item.sceneBoundingRect()))
        self.assertEqual(renderer.image().size(),QtCore.QSize(1000,800))
        full=self.renderer(crop=False)
        self.assertTrue(full.bounds.contains(QtCore.QRectF(0,0,500,360)))

    def test_modeless_controls_capture_source_presets_and_render_pending_changes(self):
        if self.native():return
        graph=self.graph();before=deepcopy(graph._peptide_plan)
        dialog=DiagramExportDialog(graph,theme=graph.theme);dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(dialog.deleteLater)
        dialog.show();self.app.processEvents()
        self.assertFalse(dialog.isModal());self.assertTrue(dialog.export_button.isEnabled(),dialog.message.text())
        self.assertEqual(graph._peptide_plan,before);self.assertEqual(graph.theme.values['base'],'#333333')
        dialog.preset.setCurrentIndex(1);self.assertEqual(dialog.units.currentIndex(),1)
        self.assertAlmostEqual(dialog.options().width,88*300/25.4,delta=1)
        dialog.background.setCurrentIndex(1);dialog.font_scale.setValue(125)
        graph._peptide_plan['contacts'].clear();graph.result['name']='source_two'
        with TemporaryDirectory() as directory:
            path=Path(directory)/'frozen.png';dialog.export(path)
            image=QtGui.QImage(str(path));self.assertEqual(image.text('Contact source indices'),'5,7')
            self.assertIn('synthetic_rec',image.text('Source'))
            self.assertEqual(dialog._renderer.options.font_scale,1.25)
        dialog.close()

    def test_invalid_options_and_unknown_format_do_not_overwrite_existing_file(self):
        if self.native():return
        for options in ({'width':0},{'font_scale':float('nan')},{'line_scale':4},{'background':'black'}):
            with self.assertRaises(ValueError):self.renderer(**options)
        renderer=self.renderer()
        with TemporaryDirectory() as directory:
            path=Path(directory)/'existing.txt';path.write_text('keep',encoding='utf-8')
            with self.assertRaises(ValueError):renderer.export(path)
            self.assertEqual(path.read_text(encoding='utf-8'),'keep')


if __name__=='__main__':unittest.main()
