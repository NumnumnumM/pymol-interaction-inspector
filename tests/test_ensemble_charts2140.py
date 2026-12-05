"""Native report figures, exact source linkage and atomic image exports."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.ensemble_chart_data import build_chart_data, project_chart_data
    from interaction_inspector.ensemble_charts import EnsembleReportCanvas, _bins, _nice_max
except ImportError:
    QtWidgets = None


def statistics(n=4, groups=3):
    states = [1, 4, 17, 10001] if n == 4 else list(range(1, n+1))
    missing = 2 if n >= 4 else -1
    valid = [index != missing for index in range(n)]
    denominator = sum(valid)
    rows = []
    for number in range(groups):
        present = [state for index, state in enumerate(states)
                   if valid[index] and (index+number) % 3 != 1]
        rows.append(dict(a_residue=['complex', '', 'A', str(number+33), 'TYR'],
            b_residue=['complex', '', 'P', '23', 'VAL'],
            type='salt_bridge' if number == 2 else 'hbond',
            status='candidate' if number == 1 else 'matched',
            frames_present=len(present), valid_frames=denominator,
            frequency=len(present)/denominator if denominator else None,
            state_values=[int(state in present) if available else None
                          for state, available in zip(states, valid)],
            occurrences=[dict(state=state, index=number, distance=2.8) for state in present],
            minimum=2.8, median=2.8, maximum=2.8))
    return dict(states=states, rows=rows, total_frames=n, valid_frames=denominator,
        invalid_frames=n-denominator,
        frames=[dict(state=state, status='complete' if available else 'invalid')
                for state, available in zip(states, valid)])


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class EnsembleChartTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.result = statistics()
        self.original = deepcopy(self.result)
        self.model = build_chart_data(self.result, title='complex · 接触变化')
        self.canvas = EnsembleReportCanvas()
        self.canvas.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.canvas.set_data(self.model)
        self.canvas.resize(1000, 800)

    def tearDown(self):
        self.assertEqual(self.result, self.original)
        self.canvas.close()
        self.canvas.deleteLater()
        self.app.processEvents()

    def paint(self):
        image = QtGui.QImage(self.canvas.size(), QtGui.QImage.Format_ARGB32)
        painter = QtGui.QPainter(image)
        try:
            self.canvas.paint_report(painter, QtCore.QRectF(image.rect()), collect_hits=True)
        finally:
            painter.end()
        return image

    def test_bins_preserve_rare_peak_na_and_proportional_irregular_x(self):
        bins = _bins(tuple(range(10001)), [0]*99+[29, None]+[0]*9900, 10)
        self.assertEqual(len(bins), 10)
        self.assertEqual(bins[0][4], 29)
        self.assertEqual(bins[0][5], 1)
        self.assertEqual(bins[0][7], 1)
        irregular = _bins((1, 2, 10000), (1, None, 0), 10)
        self.assertEqual([(b[0], b[1]) for b in irregular], [(0, 1), (2, 2)])
        self.assertIsNone(_bins((1,), (None,), 1)[0][2])

    def test_model_arrays_retained_and_preview_does_not_analyze(self):
        with patch('interaction_inspector.engine.analyze', side_effect=AssertionError('view reanalysed')):
            image = self.paint()
            self.assertIs(self.canvas.model, self.model)
            self.assertIs(self.canvas.model['timeline'][0]['state_values'], self.model['timeline'][0]['row']['state_values'])
            self.assertFalse(image.isNull())
            self.assertEqual(image.pixelColor(1, 1).name(), '#ffffff')

    def test_background_switch_and_noop_options_keep_cache(self):
        self.paint()
        cache = dict(self.canvas._cache)
        self.canvas.set_options()
        self.assertEqual(self.canvas._cache, cache)
        self.canvas.set_options(background='dark')
        self.assertEqual(self.paint().pixelColor(1, 1).name(), '#333333')
        self.assertEqual(self.canvas.background, 'dark')

    def test_empty_panels_and_cleared_model_are_safe_preview_states(self):
        self.canvas.set_options(panels=())
        self.assertFalse(self.paint().isNull())
        with TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, '至少'):
                self.canvas.export(Path(directory)/'empty.png')
        self.canvas.set_data(None)
        self.assertIsNone(self.canvas.model)
        self.assertFalse(self.paint().isNull())
        with TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, '统计'):
                self.canvas.export(Path(directory)/'none.png')

    def test_output_png_has_publication_dpi_and_vector_exports_have_text(self):
        with TemporaryDirectory() as directory:
            for suffix in ('png', 'svg', 'pdf'):
                path = Path(directory)/('contacts.'+suffix)
                self.assertTrue(self.canvas.export(path, dpi=300))
                data = path.read_bytes()
                self.assertGreater(len(data), 500)
                if suffix == 'png':
                    self.assertTrue(data.startswith(b'\x89PNG\r\n\x1a\n'))
                    image = QtGui.QImage(str(path))
                    self.assertGreaterEqual(image.width(), 3000)
                    self.assertAlmostEqual(image.dotsPerMeterX()*.0254, 300, places=1)
                elif suffix == 'svg':
                    xml = ET.fromstring(data)
                    text = ''.join(xml.itertext())
                    self.assertIn('候选', text)
                    self.assertIn('构象编号', text)
                    self.assertIn('A:TYR 33', text)
                    self.assertIn('NA', text)
                    self.assertIn('接触组', text)
                    self.assertIn(b'<path', data)
                else:
                    self.assertTrue(data.startswith(b'%PDF-'))
                    self.assertIn(b'%%EOF', data[-100:])

    def test_empty_figures_distinguish_na_from_valid_zero_contacts(self):
        result = statistics(groups=0)
        with TemporaryDirectory() as directory:
            for invalid in (False,True):
                if invalid:
                    result['valid_frames'] = 0
                    result['invalid_frames'] = result['total_frames']
                    for frame in result['frames']:
                        frame['status'] = 'invalid'
                self.canvas.set_data(build_chart_data(result))
                target = Path(directory)/('invalid.svg' if invalid else 'zero.svg')
                self.canvas.export(target)
                text = ' '.join(''.join(ET.fromstring(target.read_bytes()).itertext()).split())
                self.assertIn('没有有效构象；接触统计为 NA。' if invalid else '当前筛选范围无接触。',text)
                if invalid:
                    self.assertNotIn('当前筛选范围无接触。',text)

    def test_atomic_export_keeps_existing_destination_and_removes_partial_files(self):
        with TemporaryDirectory() as directory:
            for suffix in ('png', 'svg', 'pdf'):
                path = Path(directory)/('contacts.'+suffix)
                path.write_bytes(b'previous')
                with patch.object(self.canvas, 'paint_report', side_effect=RuntimeError('render failure')):
                    with self.assertRaisesRegex(RuntimeError, 'render failure'):
                        self.canvas.export(path)
                self.assertEqual(path.read_bytes(), b'previous')
            self.assertEqual(sorted(p.name for p in Path(directory).iterdir()),
                             ['contacts.pdf', 'contacts.png', 'contacts.svg'])

    def test_time_axis_explicit_and_gaps_not_compressed_in_vector_figure(self):
        model = build_chart_data(self.result, time_step_ns=.01, time_origin_ns=2)
        self.canvas.set_data(model)
        with TemporaryDirectory() as directory:
            path = Path(directory)/'time.svg'
            self.canvas.export(path)
            text = ' '.join(''.join(ET.fromstring(path.read_bytes()).itertext()).split())
            self.assertIn('时间 / ns', text)
            self.assertIn('0.01 ns', text)
            self.assertEqual(model['x'], (2., 2.03, 2.16, 102.))

    def test_present_timeline_hit_resolves_only_exact_analysed_occurrence(self):
        self.paint()
        rect, row, bins = next(item for item in self.canvas._hit_rows
                              if self.model['timeline'][item[1]]['state_values'][0] == 1)
        hit = self.canvas._find_hit(QtCore.QPointF(rect.left(), rect.center().y()))
        self.assertEqual(hit, (row, 0))
        entry = self.model['timeline'][row]
        self.assertEqual(entry['state_values'][hit[1]], 1)
        x = self.model['x']
        zero_rect, zero_row, _ = next(item for item in self.canvas._hit_rows
            if self.model['timeline'][item[1]]['state_values'][-1] == 0)
        self.assertIsNone(self.canvas._find_hit(QtCore.QPointF(zero_rect.right(), zero_rect.center().y())))

    def test_top20_height_and_single_panel_layout_prevent_row_clipping(self):
        large = statistics(10001, 20)
        model = build_chart_data(large, top_n=20)
        self.canvas.set_data(model)
        self.assertGreater(self.canvas.minimumHeight(), 1000)
        self.assertEqual(len(self.canvas.model['states']), 10001)
        self.canvas.set_options(panels=('counts',))
        self.assertEqual(self.canvas.panels, ('counts',))
        self.assertEqual(self.canvas.minimumHeight(), 540)
        self.assertFalse(self.paint().isNull())
        self.canvas.set_options(panels=('timeline',))
        self.assertGreater(self.canvas.minimumHeight(), 800)

    def test_invalid_axis_lengths_and_unsupported_exports_fail_cleanly(self):
        wrong = dict(self.model, x=(1,))
        with self.assertRaisesRegex(ValueError, '横轴'):
            self.canvas.set_data(wrong)
        wrong = dict(self.model, x=(1, 1, 2, 3))
        with self.assertRaisesRegex(ValueError, '递增'):
            self.canvas.set_data(wrong)
        for dpi in (0, 10000, float('nan')):
            with self.assertRaises(ValueError):
                self.canvas.set_options(dpi=dpi)
        with TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, 'PNG'):
                self.canvas.export(Path(directory)/'wrong.jpg')
            self.assertEqual(list(Path(directory).iterdir()), [])

    def test_irregular_unobserved_ranges_remain_blank_and_have_no_replay_hit(self):
        image = self.paint()
        rect, _, _ = self.canvas._hit_rows[0]
        middle = QtCore.QPointF(rect.center().x(), rect.center().y())
        self.assertIsNone(self.canvas._find_hit(middle))
        self.assertEqual(image.pixelColor(round(middle.x()), round(middle.y())).name(), '#ffffff')
        # Large gaps split summaries even when several observations would
        # otherwise land in the same pixel bucket of a very long trajectory.
        self.assertEqual([(b[0], b[1]) for b in _bins((1, 2, 17, 10001), (1, 0, 1, 1), 2)],
                         [(0, 1), (2, 2), (3, 3)])

    def test_count_maximum_supports_integer_ticks_and_top_n_keeps_curve_cache(self):
        self.assertEqual((_nice_max(1), _nice_max(3), _nice_max(13)), (1, 4, 20))
        self.paint()
        count_cache = {key: value for key, value in self.canvas._cache.items() if key[0][0] == 'count'}
        projected = project_chart_data(self.model, top_n=1)
        self.canvas.set_data(projected)
        self.assertEqual(len(self.canvas.model['timeline']), 1)
        for key, values in count_cache.items():
            self.assertIs(self.canvas._cache[key], values)
        self.canvas.set_options(background='dark')
        for key, values in count_cache.items():
            self.assertIs(self.canvas._cache[key], values)

    def test_long_title_is_wrapped_and_full_text_survives_vector_export(self):
        title = '受体与配体的完整名称 · '*18
        self.canvas.set_data(project_chart_data(self.model, title=title))
        self.assertGreater(self.canvas._title_height(640), 27)
        self.assertGreater(self.canvas.minimumHeight(), 700)
        with TemporaryDirectory() as directory:
            path = Path(directory)/'long.svg'
            self.canvas.export(path)
            text = ' '.join(''.join(ET.fromstring(path.read_bytes()).itertext()).split())
            self.assertGreaterEqual(text.count('受体与配体的完整名称'), 18)


if __name__ == '__main__':
    unittest.main()
