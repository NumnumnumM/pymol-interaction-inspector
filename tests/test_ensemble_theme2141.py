"""Report colors remain local and legible when native Qt retains a light palette."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from pymol.Qt import QtCore,QtGui,QtWidgets
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.ensemble_chart_data import build_chart_data
    from interaction_inspector.theme import PluginTheme,_contrast
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None,'Native PyMOL/Qt required')
class EnsembleThemeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.old_palette = QtGui.QPalette(self.app.palette())
        self.old_style = self.app.styleSheet()
        self.app.setStyleSheet('')
        style = QtWidgets.QStyleFactory.create('Fusion')
        self.light = style.standardPalette()
        self.app.setPalette(self.light)
        self.host = QtWidgets.QMainWindow()
        self.host.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.host.setObjectName('extgui')
        self.host.setStyleSheet('#extgui {background:#343434;color:#e8e8e8;}')
        self.host.show()
        with patch('interaction_inspector.ensemble_dialog.cmd.get_object_list',return_value=[]):
            self.dialog = EnsembleDialog(self.host,selection_a='none',selection_b='none',
                                         theme=PluginTheme('#333333'))
        self.dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.dialog.resize(1240,860)
        self.dialog.show()
        self.pump()

    def tearDown(self):
        self.dialog.close()
        self.dialog.deleteLater()
        self.host.close()
        self.host.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)
        self.app.setStyleSheet(self.old_style)
        self.app.setPalette(self.old_palette)

    def pump(self):
        for _ in range(6):
            self.app.processEvents()

    def pixel(self,widget,x=3,y=3):
        position = widget.mapTo(self.dialog,QtCore.QPoint(x,y))
        image = self.dialog.grab().toImage()
        ratio = image.devicePixelRatio()
        return image.pixelColor(round(position.x()*ratio),round(position.y()*ratio)).name()

    def assert_surfaces(self,base):
        dialog = self.dialog
        visible_width = min(dialog.chart_options.width(),dialog.chart_options_scroll.viewport().width())
        self.assertEqual(self.pixel(dialog.chart_options,visible_width//2,1),base)
        for area in (dialog.chart_options_scroll,dialog.report_scroll):
            for widget in (area,area.viewport()):
                self.assertEqual(widget.palette().color(QtGui.QPalette.Window).name(),base)
                self.assertEqual(widget.palette().color(QtGui.QPalette.Base).name(),base)
        self.assertEqual(dialog.chart_options.palette().color(QtGui.QPalette.Window).name(),base)

    def test_empty_default_host_canvas_and_sidebar_match_under_light_application(self):
        dialog = self.dialog
        self.assertNotEqual(self.app.palette().color(QtGui.QPalette.Window).name(),'#333333')
        self.assertEqual(dialog.chart_background.currentData(),'host')
        self.assertEqual(dialog.report_canvas.background,'host')
        self.assertEqual(self.pixel(dialog.report_canvas),'#333333')
        self.assert_surfaces('#333333')
        self.assertFalse(dialog.chart_export_button.isEnabled())
        self.assertIsNone(dialog.report_canvas.model)

    def test_explicit_stale_native_palettes_are_repaired_for_all_owned_surfaces(self):
        dialog = self.dialog
        widgets = [dialog.chart_options,dialog.time_options,
                   *dialog.chart_options.findChildren(QtWidgets.QWidget)]
        for area in (dialog.chart_options_scroll,dialog.report_scroll):
            widgets.extend((area,area.viewport()))
        for widget in widgets:
            widget.setPalette(self.light)
        self.assertEqual(dialog.chart_options.palette().color(QtGui.QPalette.Window).name(),'#efefef')
        before = self.app.palette().color(QtGui.QPalette.Window).name()
        dialog.set_theme(PluginTheme('#333333'))
        self.pump()
        self.assert_surfaces('#333333')
        self.assertEqual(before,self.app.palette().color(QtGui.QPalette.Window).name())

    def test_checkbox_labels_and_controls_keep_contrast_in_enabled_and_disabled_states(self):
        dialog = self.dialog
        theme = dialog.theme.values
        for control in (dialog.chart_count_check,dialog.chart_ranking_check,dialog.chart_timeline_check):
            self.assertGreaterEqual(_contrast(control.palette().color(QtGui.QPalette.WindowText).name(),theme['base']),4.5)
        self.assertGreaterEqual(_contrast(dialog.chart_top_n.palette().color(QtGui.QPalette.Text).name(),theme['surface']),4.5)
        dialog.chart_top_n.setEnabled(False)
        self.pump()
        self.assertFalse(dialog.chart_top_n.isEnabled())
        self.assertGreaterEqual(_contrast(theme['disabled_ink'],theme['surface']),2.)

    def test_white_canvas_is_explicit_and_never_recolors_settings_or_native_application(self):
        dialog = self.dialog
        before = self.app.palette().color(QtGui.QPalette.Window).name()
        dialog.chart_background.setCurrentIndex(dialog.chart_background.findData('light'))
        self.pump()
        self.assertEqual(self.pixel(dialog.report_canvas),'#ffffff')
        self.assert_surfaces('#333333')
        dialog.set_theme(PluginTheme('#292d35'))
        self.pump()
        self.assertEqual(self.pixel(dialog.report_canvas),'#ffffff')
        self.assert_surfaces('#292d35')
        self.assertEqual(before,self.app.palette().color(QtGui.QPalette.Window).name())

    def test_host_canvas_tracks_actual_host_color_and_readable_light_ink(self):
        dialog = self.dialog
        for color in ('#292d35','#eeeeee','#333333'):
            theme = PluginTheme(color)
            dialog.set_theme(theme)
            self.pump()
            self.assertEqual(dialog.report_canvas._palette()['base'],color)
            self.assertEqual(self.pixel(dialog.report_canvas),color)
            self.assert_surfaces(color)
            self.assertGreaterEqual(_contrast(dialog.report_canvas._palette()['text'],color),4.5)

    def test_viewport_exposed_space_and_small_window_do_not_revert_to_native_light(self):
        dialog = self.dialog
        dialog.report_scroll.setWidgetResizable(False)
        dialog.report_canvas.resize(720,720)
        self.pump()
        view = dialog.report_scroll.viewport()
        self.assertGreater(view.width(),dialog.report_canvas.width())
        self.assertEqual(self.pixel(view,view.width()-4,3),'#333333')
        dialog.resize(720,480)
        self.pump()
        self.assertEqual(dialog.size(),QtCore.QSize(720,480))
        self.assert_surfaces('#333333')

    def test_completed_report_exports_host_and_white_colors_without_mutating_statistics(self):
        source = dict(states=[1,2,3],total_frames=3,valid_frames=3,invalid_frames=0,
            rows=[],frames=[dict(state=i,status='complete') for i in (1,2,3)])
        original = deepcopy(source)
        self.dialog.report_canvas.set_data(build_chart_data(source))
        self.pump()
        with TemporaryDirectory() as directory:
            for mode,expected in (('host','#333333'),('dark','#333333'),('light','#ffffff')):
                self.dialog.chart_background.setCurrentIndex(self.dialog.chart_background.findData(mode))
                self.pump()
                target = Path(directory)/(mode+'.png')
                self.assertTrue(self.dialog.report_canvas.export(target))
                self.assertEqual(QtGui.QImage(str(target)).pixelColor(3,3).name(),expected)
                svg = target.with_suffix('.svg')
                self.assertTrue(self.dialog.report_canvas.export(svg))
                self.assertIn(b'<svg',svg.read_bytes())
                self.assert_surfaces('#333333')
        self.assertEqual(source,original)


if __name__ == '__main__':
    unittest.main()
