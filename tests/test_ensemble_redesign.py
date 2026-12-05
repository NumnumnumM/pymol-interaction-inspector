"""Tests for the redesigned multi-state ensemble workbench (P0 + P1)."""
from copy import deepcopy
import os
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
    from interaction_inspector.ensemble_chart_data import (
        active_frame_summary, build_chart_data, contact_metrics, distance_threshold,
    )
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.theme import PluginTheme
except ImportError:
    QtWidgets = None


def _sample_statistics():
    states = list(range(1, 21))
    valid = [s != 12 for s in states]  # state 12 is NA
    frames = [
        dict(state=s, status='complete' if ok else 'invalid',
             error='' if ok else '原子拓扑不匹配（测试 NA）')
        for s, ok in zip(states, valid)
    ]
    denom = sum(valid)

    def make_row(a_resi, a_resn, b_resi, b_resn, kind, status, present_states, base_dist):
        present_set = set(present_states)
        state_vals = [None if not ok else (1 if s in present_set else 0)
                      for s, ok in zip(states, valid)]
        occs = [
            dict(state=s, distance=round(base_dist + 0.08 * ((i % 5) - 2), 3), index=i)
            for i, s in enumerate(sorted(present_set))
        ]
        dists = [o['distance'] for o in occs]
        ordered = sorted(dists)
        mid = len(ordered) // 2
        median = ordered[mid] if len(ordered) % 2 else (ordered[mid - 1] + ordered[mid]) / 2.0
        return dict(
            a_residue=['complex', '', 'A', str(a_resi), a_resn],
            b_residue=['complex', '', 'B', str(b_resi), b_resn],
            type=kind,
            status=status,
            frames_present=len(occs),
            valid_frames=denom,
            frequency=len(occs) / denom,
            state_values=state_vals,
            minimum=min(dists),
            median=median,
            maximum=max(dists),
            occurrences=occs,
        )

    rows = [
        make_row(33, 'TYR', 201, 'LIG', 'hbond', 'matched',
                 [s for s in states if s != 12 and s != 19], 2.82),
        make_row(78, 'ASP', 201, 'LIG', 'salt_bridge', 'matched',
                 [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15], 3.15),
        make_row(104, 'PHE', 201, 'LIG', 'pi_stacking', 'matched',
                 [2, 3, 4, 5, 8, 9, 10, 14, 15, 16, 17], 4.20),
        make_row(112, 'LEU', 201, 'LIG', 'hydrophobic', 'candidate',
                 [4, 5, 6, 13, 14, 15], 3.85),
    ]
    return dict(
        states=states,
        total_frames=len(states),
        valid_frames=denom,
        invalid_frames=len(states) - denom,
        frames=frames,
        rows=rows,
    )


class EnsembleMetricsTests(unittest.TestCase):
    def test_contact_metrics_computes_mean_sd_max_run_without_bridging_na(self):
        stats = _sample_statistics()
        original = deepcopy(stats)
        row = stats['rows'][1]  # present 1..11, NA at 12, present 13..15
        m = contact_metrics(row)
        self.assertEqual(m['max_run'], 11)
        self.assertAlmostEqual(m['max_run_fraction'], 11 / 19)
        self.assertIsNotNone(m['mean'])
        self.assertGreater(m['std'], 0.0)
        self.assertEqual(m['nearest']['distance'], row['minimum'])
        self.assertIsNotNone(m['median_occ'])
        self.assertEqual(stats, original)

    def test_active_frame_summary_excludes_na_from_mean_and_sd(self):
        stats = _sample_statistics()
        model = build_chart_data(stats)
        totals, mean, std = active_frame_summary(model['counts'], model['valid_mask'])
        self.assertIsNone(totals[11])  # state 12 is NA
        self.assertEqual(totals[0], 2)  # state 1 has hbond + salt_bridge
        self.assertIsNotNone(mean)
        self.assertIsNotNone(std)

    def test_distance_threshold_respects_custom_settings(self):
        self.assertEqual(distance_threshold('hbond'), 3.5)
        self.assertEqual(distance_threshold('hbond', {'hbond_distance': 3.2}), 3.2)
        self.assertEqual(distance_threshold('salt_bridge'), 5.5)


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class EnsembleWorkbenchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def make_dialog(self, bg='#333333'):
        dialog = EnsembleDialog(
            selection_a='model complex and chain A',
            selection_b='model complex and resn LIG',
            theme=PluginTheme(bg),
        )
        dialog.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        stats = _sample_statistics()
        dialog.records = [dict(state=s, source_signature='sig-{}'.format(s), signature_kind='native')
                          for s in stats['states']]
        dialog._state_indices = {s: i for i, s in enumerate(stats['states'])}
        dialog.statistics = stats
        dialog._elapsed_seconds = 1.2
        dialog._render()
        dialog.show()
        self.app.processEvents()
        self.addCleanup(self._destroy, dialog)
        return dialog

    def _destroy(self, dialog):
        dialog.close()
        dialog.deleteLater()
        self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def test_global_filters_drive_all_views_without_mutating_statistics(self):
        dialog = self.make_dialog()
        snapshot = deepcopy(dialog.statistics)
        self.assertEqual(len(dialog._display_rows), 4)
        self.assertEqual(dialog.contacts.rowCount(), 4)
        self.assertEqual(dialog.heatmap.rowCount(), 4)

        # Residue search filters all views
        dialog.residue_search.setText('TYR')
        self.assertEqual(len(dialog._display_rows), 1)
        self.assertEqual(dialog.contacts.rowCount(), 1)
        self.assertEqual(dialog.heatmap.rowCount(), 1)
        self.assertTrue(dialog.reset_filter_button.isEnabled())

        # Reset restores all rows
        dialog.reset_filters()
        self.assertEqual(len(dialog._display_rows), 4)
        self.assertFalse(dialog.reset_filter_button.isEnabled())

        # Type chip toggles off hydrophobic
        dialog.type_filters['hydrophobic'].setChecked(False)
        self.assertEqual(len(dialog._display_rows), 3)

        # Evidence filter restricts to candidate (0 left since hydrophobic was candidate)
        idx = dialog.evidence_filter.findData('candidate')
        dialog.evidence_filter.setCurrentIndex(idx)
        self.assertEqual(len(dialog._display_rows), 0)

        # Re-enabling hydrophobic brings back the 1 candidate row
        dialog.type_filters['hydrophobic'].setChecked(True)
        self.assertEqual(len(dialog._display_rows), 1)
        self.assertEqual(dialog.statistics, snapshot)

    def test_distance_panel_syncs_and_locates_nearest_and_median(self):
        dialog = self.make_dialog()
        emitted = []
        dialog.frame_requested.connect(emitted.append)
        self.assertTrue(dialog.distance_panel.nearest_button.isEnabled())
        self.assertTrue(dialog.distance_panel.median_button.isEnabled())

        # Select second row from canvas
        dialog.report_canvas.row_selected.emit(1)
        self.assertIn('ASP 78', dialog.distance_panel.pair_label.text())

        dialog.distance_panel.nearest_button.click()
        dialog.distance_panel.median_button.click()
        self.assertEqual(len(emitted), 2)
        self.assertEqual(emitted[0]['type'], 'salt_bridge')
        self.assertEqual(emitted[1]['type'], 'salt_bridge')

    def test_na_kpi_pill_jumps_to_filtered_invalid_frames(self):
        dialog = self.make_dialog()
        self.assertTrue(dialog.na_jump_button.isVisible())
        self.assertIn('1 NA', dialog.na_jump_button.text())
        dialog.na_jump_button.click()
        self.assertIs(dialog.tabs.currentWidget(), dialog.frames_tab)
        self.assertEqual(dialog.frames.rowCount(), 1)
        self.assertEqual(dialog.frames.model().data(dialog.frames.model().index(0, 0)), '12')

    def test_contacts_sorting_preserves_double_click_row_mapping(self):
        dialog = self.make_dialog()
        emitted = []
        dialog.frame_requested.connect(emitted.append)
        # Sort by minimum distance ascending (col 7)
        dialog.contacts.sortItems(7, QtCore.Qt.AscendingOrder)
        first_res = dialog.contacts.item(0, 0).text()
        dialog._activate_row(0, 0)
        self.assertEqual(len(emitted), 1)
        self.assertIn(emitted[0]['a_residue'][4], first_res)

    def test_heatmap_frozen_column_density_and_jump_to_state(self):
        dialog = self.make_dialog()
        self.assertEqual(dialog.heatmap._frozen.model().columnCount(), 1)
        self.assertEqual(dialog.heatmap.columnWidth(0), 350)
        dialog.heatmap_density.setCurrentIndex(0)  # 24px
        self.assertEqual(dialog.heatmap.horizontalHeader().defaultSectionSize(), 24)
        dialog.heatmap_jump_spin.setValue(17)
        dialog._jump_heatmap_state()
        self.assertIn('#17', dialog.message.text())

    def test_unified_and_total_curve_toggles_keep_report_canvas_rendering_clean(self):
        dialog = self.make_dialog('#f0f0f0')
        self.assertTrue(dialog.report_canvas.unified_lower)
        self.assertTrue(dialog.report_canvas.show_total)
        # Switch to dual-column classic mode and disable total
        dialog.chart_unified_check.setChecked(False)
        dialog.chart_total_check.setChecked(False)
        self.assertFalse(dialog.report_canvas.unified_lower)
        self.assertFalse(dialog.report_canvas.show_total)
        img = dialog.report_canvas.grab().toImage()
        self.assertFalse(img.isNull())


if __name__ == '__main__':
    unittest.main()
