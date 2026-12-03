"""Report plots reflect aggregate evidence without re-reading trajectories."""
from copy import deepcopy
from math import inf, nan
import unittest
from unittest.mock import patch

from interaction_inspector.ensemble_chart_data import (
    build_chart_data, project_chart_data, residue_pair_label)


def fixture(states=(1, 4, 17, 10001), valid=(True, True, False, True)):
    return dict(states=list(states), total_frames=len(states), valid_frames=sum(valid),
                invalid_frames=len(states)-sum(valid), rows=[],
                frames=[dict(state=state, status='complete' if available else 'invalid',
                             error='' if available else 'missing coordinates')
                        for state, available in zip(states, valid)])


def add_row(result, present=(1, 10001), kind='hbond', status='matched', resi='60'):
    valid = [frame['status'] == 'complete' for frame in result['frames']]
    denominator = sum(valid)
    row = dict(a_residue=['complex', '', 'A', resi, 'TYR'],
               b_residue=['complex', '', 'P', '23', 'VAL'], type=kind, status=status,
               frames_present=len(present), valid_frames=denominator,
               frequency=len(present)/denominator if denominator else None,
               state_values=[int(state in present) if available else None
                             for state, available in zip(result['states'], valid)],
               minimum=2.4, median=2.8, maximum=3.4,
               occurrences=[dict(state=state, distance=2.8, index=index)
                            for index, state in enumerate(present)])
    result['rows'].append(row)
    return row


class EnsembleChartDataTests(unittest.TestCase):
    def test_counts_keep_na_zero_and_evidence_separate(self):
        result = fixture()
        add_row(result)
        add_row(result, (4,), status='candidate')
        add_row(result, (1, 4), kind='hydrophobic')
        model = build_chart_data(result)
        series = {(item['type'], item['status']): item['values'] for item in model['counts']}
        self.assertEqual(series[('hbond', 'matched')], (1, 0, None, 1))
        self.assertEqual(series[('hbond', 'candidate')], (0, 1, None, 0))
        self.assertEqual(series[('hydrophobic', 'matched')], (1, 1, None, 0))
        self.assertEqual(model['valid_mask'], (True, True, False, True))
        self.assertEqual((model['valid_frames'], model['invalid_frames']), (3, 1))
        self.assertIn('证据状态', model['group_definition'])
        self.assertIn('不补值', model['distance_definition'])

    def test_model_preserves_input_and_shares_only_read_only_matrix_references(self):
        result = fixture()
        row = add_row(result)
        original = deepcopy(result)
        model = build_chart_data(result)
        entry = model['ranking'][0]
        self.assertIs(entry['row'], row)
        self.assertIs(entry['state_values'], row['state_values'])
        self.assertIs(model['timeline'][0], entry)
        self.assertEqual(result, original)
        self.assertEqual(model['states'], tuple(result['states']))
        self.assertEqual(model['x'], tuple(result['states']))
        self.assertEqual(model['axis_label'], '构象编号')
        self.assertEqual(entry['frequency'], 2/3)

    def test_time_mapping_preserves_stride_gaps_and_original_frame_origin(self):
        result = fixture()
        add_row(result)
        model = build_chart_data(result, time_step_ns=.01, time_origin_ns=2.)
        self.assertEqual(model['x'], (2., 2.03, 2.16, 102.))
        self.assertEqual(model['axis_label'], '时间 / ns')
        self.assertEqual(model['time_step_ns'], .01)
        self.assertEqual(build_chart_data(result)['x'], (1, 4, 17, 10001))

    def test_top_n_does_not_limit_counts_and_filter_is_applied_to_all_panels(self):
        result = fixture()
        most = add_row(result, (1, 4, 10001), resi='2')
        second = add_row(result, (1, 10001), resi='3')
        third = add_row(result, (4,), resi='1')
        model = build_chart_data(result, top_n=1)
        self.assertEqual(len(model['ranking']), 1)
        self.assertIs(model['ranking'][0]['row'], most)
        self.assertEqual(model['counts'][0]['values'], (2, 2, None, 2))
        self.assertEqual((model['total_groups'], model['displayed_groups']), (3, 3))
        filtered = build_chart_data(result, [second, third], top_n=1)
        self.assertIs(filtered['ranking'][0]['row'], second)
        self.assertEqual(filtered['counts'][0]['values'], (1, 1, None, 1))
        self.assertEqual((filtered['total_groups'], filtered['displayed_groups']), (3, 2))

    def test_ties_are_deterministic_and_labels_disambiguate_type_evidence_and_chain(self):
        result = fixture()
        add_row(result, kind='salt_bridge')
        add_row(result, status='candidate')
        add_row(result)
        initial = build_chart_data(result)
        result['rows'].reverse()
        reordered = build_chart_data(result)
        self.assertEqual([entry['label'] for entry in initial['ranking']],
                         [entry['label'] for entry in reordered['ranking']])
        labels = [entry['label'] for entry in initial['ranking']]
        self.assertTrue(any('候选' in label for label in labels))
        self.assertTrue(any('符合判据' in label for label in labels))
        self.assertTrue(any('盐桥' in label for label in labels))
        self.assertTrue(all('A:TYR 60' in label and 'P:VAL 23' in label for label in labels))
        row = result['rows'][0]
        row['a_residue'][1:3] = ['SEG', '']
        self.assertIn('SEG/空链', residue_pair_label(row))

    def test_empty_valid_frames_and_empty_selection_are_safe(self):
        for result in (fixture((), ()), fixture((1, 2), (False, False)),
                       fixture((1, 2), (True, True))):
            model = build_chart_data(result)
            self.assertEqual(model['counts'], [])
            self.assertEqual(model['ranking'], [])
            self.assertEqual(model['timeline'], [])
            self.assertEqual(model['displayed_groups'], 0)
        result = fixture()
        add_row(result)
        self.assertEqual(build_chart_data(result, [])['counts'], [])

    def test_large_full_trajectory_retains_every_state_and_exact_count(self):
        states = tuple(range(1, 10002))
        valid = tuple(state % 17 != 0 for state in states)
        result = fixture(states, valid)
        for index in range(24):
            present = tuple(state for state in states if state % 17 and state % 29 == index)
            add_row(result, present, resi=str(index))
        model = build_chart_data(result, top_n=20)
        self.assertEqual(len(model['states']), 10001)
        self.assertEqual(len(model['counts'][0]['values']), 10001)
        expected = tuple(None if not available else int(state % 29 < 24)
                         for state, available in zip(states, valid))
        self.assertEqual(model['counts'][0]['values'], expected)
        self.assertEqual(len(model['timeline']), 20)
        self.assertEqual(len(model['ranking']), 20)
        self.assertEqual(model['displayed_groups'], 24)
        self.assertEqual(model['states'][-1], 10001)
        self.assertIs(model['timeline'][0]['state_values'], model['timeline'][0]['row']['state_values'])

    def test_invalid_time_parameters_and_top_n_are_rejected(self):
        result = fixture()
        for value in (0, -1, nan, inf, '0.01', True):
            with self.subTest(interval=value), self.assertRaises(ValueError):
                build_chart_data(result, time_step_ns=value)
        for value in (nan, inf, '0', True):
            with self.subTest(origin=value), self.assertRaises(ValueError):
                build_chart_data(result, time_origin_ns=value)
        for value in (0, -1, 21, 2.5, True):
            with self.subTest(top_n=value), self.assertRaises(ValueError):
                build_chart_data(result, top_n=value)
        with self.assertRaises(ValueError):
            build_chart_data(result, time_step_ns=1e308)

    def test_bad_frame_counts_order_and_state_mapping_are_rejected(self):
        result = fixture()
        variants = []
        changed = deepcopy(result); changed['total_frames'] = 3; variants.append(changed)
        changed = deepcopy(result); changed['valid_frames'] = 4; variants.append(changed)
        changed = deepcopy(result); changed['frames'][0]['status'] = 'error'; variants.append(changed)
        changed = deepcopy(result); changed['states'][1] = 1; variants.append(changed)
        changed = deepcopy(result); changed['states'][1] = 0; variants.append(changed)
        changed = deepcopy(result); changed['states'][1] = True; variants.append(changed)
        changed = deepcopy(result); changed['frames'][1]['state'] = 3; variants.append(changed)
        changed = fixture((4, 1), (True, True)); variants.append(changed)
        for changed in variants:
            with self.subTest(result=changed), self.assertRaises(ValueError):
                build_chart_data(changed)

    def test_bad_binary_na_and_occurrence_data_cannot_be_plotted(self):
        base = fixture()
        add_row(base)
        variants = []
        def change(field, value):
            changed = deepcopy(base)
            changed['rows'][0][field] = value
            variants.append(changed)
        change('state_values', [1, 0, None])
        change('state_values', [1, 0, 0, 1])
        change('state_values', [1, None, None, 1])
        change('state_values', [1, 1, None, 1])
        change('state_values', [True, 0, None, 1])
        change('state_values', [2, 0, None, 1])
        change('frames_present', 3)
        change('valid_frames', 4)
        change('frequency', .5)
        change('frequency', nan)
        change('type', 'unknown')
        change('status', 'unknown')
        change('a_residue', ['broken'])
        for value in ([dict(state=1, distance=2.8, index=0)]*2,
                      [dict(state=17, distance=2.8, index=0)],
                      [dict(state=2, distance=2.8, index=0)],
                      [dict(state=1, distance=nan, index=0)],
                      [dict(state=1, distance=-1, index=0)],
                      [dict(state=1, distance=2.8, index=-1)]):
            change('occurrences', value)
        for changed in variants:
            with self.subTest(row=changed['rows'][0]), self.assertRaises(ValueError):
                build_chart_data(changed)

    def test_duplicate_selected_groups_are_rejected(self):
        result = fixture()
        row = add_row(result)
        with self.assertRaisesRegex(ValueError, '重复'):
            build_chart_data(result, [row, row])

    def test_projection_shares_arrays_and_never_revalidates_contacts(self):
        result = fixture()
        add_row(result)
        add_row(result, (4,), status='candidate')
        base = build_chart_data(result, top_n=20)
        original = deepcopy(base)
        with patch('interaction_inspector.ensemble_chart_data._validated_row',
                   side_effect=AssertionError('presentation revalidated contact evidence')):
            projected = project_chart_data(base, top_n=1, time_step_ns=.02,
                                           time_origin_ns=5., title='轨迹图')
            restored = project_chart_data(projected, top_n=2)
        self.assertIs(projected['states'], base['states'])
        self.assertIs(projected['counts'], base['counts'])
        self.assertIs(projected['valid_mask'], base['valid_mask'])
        self.assertIs(projected['ranking'][0]['row'], base['ranking'][0]['row'])
        self.assertIs(projected['ranking'][0]['state_values'], base['ranking'][0]['state_values'])
        self.assertEqual(projected['x'], (5., 5.06, 5.32, 205.))
        self.assertEqual(projected['title'], '轨迹图')
        self.assertEqual(projected['top_n'], 1)
        self.assertEqual(len(restored['ranking']), 2)
        self.assertIs(restored['x'], base['states'])
        self.assertEqual(base, original)

    def test_projection_matches_a_direct_build_and_reuses_unchanged_time_axis(self):
        result = fixture()
        for position in range(23):
            add_row(result, (1, 4) if position % 2 else (1,), resi=str(position))
        base = build_chart_data(result, top_n=1)
        for top_n in (1, 8, 20):
            for interval in (None, .01):
                with self.subTest(top_n=top_n, interval=interval):
                    projected = project_chart_data(base, top_n=top_n, time_step_ns=interval,
                                                   time_origin_ns=2., title='PBC')
                    direct = build_chart_data(result, top_n=top_n, time_step_ns=interval,
                                              time_origin_ns=2., title='PBC')
                    self.assertEqual(projected, direct)
        timed = project_chart_data(base, time_step_ns=.01, time_origin_ns=2.)
        changed_title = project_chart_data(timed, time_step_ns=.01, time_origin_ns=2.,
                                          title='仅更改标题')
        self.assertIs(changed_title['x'], timed['x'])

    def test_projection_checks_only_presentation_parameters(self):
        base = build_chart_data(fixture())
        for kwargs in (dict(top_n=21), dict(top_n=False), dict(time_step_ns=0),
                       dict(time_step_ns=nan), dict(time_origin_ns=inf)):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                project_chart_data(base, **kwargs)


if __name__ == '__main__':
    unittest.main()
