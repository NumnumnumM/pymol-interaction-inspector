"""Exact geometry caching preserves ellipse samples and assignment ordering."""
from copy import deepcopy
import math
import random
from threading import Thread
import unittest
from unittest.mock import patch

from interaction_inspector import peptide_layout as layout
from interaction_inspector import diagram_routes as routes
from interaction_inspector.peptide_layout import (_peptide_orders, swapped_orders, _endpoints,
    _peptide_geometry, port_objective, search_assignments)
from tests.test_peptide_layout import model


def reference_arcs(rx, ry):
    arcs, lengths, previous = [0.], [0.], (0., -ry)
    for i in range(1, 1441):
        angle = i*math.tau/1440
        point = (rx*math.sin(angle), -ry*math.cos(angle))
        arcs.append(angle)
        lengths.append(lengths[-1]+math.dist(point, previous))
        previous = point
    return tuple(arcs), tuple(lengths)


def reference_assignments(model, width, height):
    initial = _peptide_orders(model)
    def neighbours(state):
        sites, target_items = state
        # Interleave site and receptor exchanges, rather than spending the
        # whole search on a large group before another group is considered.
        changes = [iter(swapped_orders(sites))]
        changes += [iter(swapped_orders(order)) for key, order in target_items]
        active = list(enumerate(changes))
        while active:
            remaining = []
            for group, iterator in active:
                try:
                    order = next(iterator)
                except StopIteration:
                    continue
                remaining.append((group, iterator))
                if group == 0:
                    yield order, target_items
                else:
                    trial = list(target_items)
                    trial[group-1] = (trial[group-1][0], order)
                    yield sites, tuple(trial)
            active = remaining
    def score(state):
        _nodes, ligands, receptors, *_ = _peptide_geometry(model, width, height, state)
        paths = [_endpoints(row, ligands[row["ligandFragment"]],
                            receptors[(row["ligandFragment"], row["receptorFragment"])])
                 for row in model["rows"]]
        return port_objective(paths)
    # Several independent receptor fans can each require an exchange. A
    # global one-swap shortlist cannot reach that combined assignment, so
    # establish a coordinate-descent seed before the broader site search.
    current = initial
    current_score = score(current)
    seeds = []
    remaining = 96
    for _pass in range(2):
        changed = False
        for group in range(len(current[1])):
            key, order = current[1][group]
            trials = []
            for trial_order in swapped_orders(order):
                if remaining <= 0:
                    break
                remaining -= 1
                groups = list(current[1])
                groups[group] = key, trial_order
                trial = current[0], tuple(groups)
                trials.append((score(trial), trial))
            if trials:
                value, trial = min(trials, key=lambda item: (item[0], repr(item[1])))
                if value < current_score:
                    current, current_score, changed = trial, value, True
                    seeds.append(current)
        if not changed:
            break
    def seeded_neighbours(state):
        yield from reversed(seeds)
        yield from neighbours(state)
    return search_assignments(initial, seeded_neighbours, score, limit=96, rounds=2, keep=5)



class LayoutGeometryCacheTests(unittest.TestCase):
    def test_exact_arc_samples_for_finite_radii_without_rounding(self):
        rng = random.Random(2161)
        radii = [(423.,440.),(423.,600.),(1.e-12,1.e9),(1.e8,1.e-12)]
        radii += [(10.**rng.uniform(-8.,6.),10.**rng.uniform(-8.,6.)) for _ in range(40)]
        for rx,ry in radii:
            expected = reference_arcs(rx,ry)
            self.assertEqual(layout._ellipse_arcs(rx,ry),expected)
            self.assertEqual(layout._ellipse_arcs(rx,ry),expected)

    def test_tables_are_immutable_and_cache_size_is_bounded(self):
        layout._cached_ellipse_arcs.cache_clear()
        arcs,lengths = layout._ellipse_arcs(423.,440.)
        with self.assertRaises(TypeError): arcs[0] = 42.
        with self.assertRaises(TypeError): lengths[-1] = 42.
        for radius in range(40): layout._ellipse_arcs(10.+radius,20.+radius)
        self.assertLessEqual(layout._cached_ellipse_arcs.cache_info().currsize,16)
        self.assertEqual(layout._ellipse_arcs(423.,440.),reference_arcs(423.,440.))

    def test_foreign_or_nonpositive_radii_keep_uncached_behavior(self):
        class Radius(float): pass
        for radii in ((3,4), (Radius(3.),4.), (0.,4.),(-3.,4.),(float('inf'),4.),(float('nan'),4.)):
            marker = object()
            with patch.object(layout,'_make_ellipse_arcs',return_value=marker) as legacy, \
                    patch.object(layout,'_cached_ellipse_arcs',side_effect=AssertionError('Must not cache')):
                self.assertIs(layout._ellipse_arcs(*radii),marker)
                legacy.assert_called_once_with(*radii)

    def test_assignment_shortlists_match_reference_after_model_changes(self):
        rng = random.Random(2161)
        for count,width,height in ((1,620.,1460.),(6,1000.,1040.),(12,1000.,1360.),(20,740.,1680.)):
            source = model(count)
            for trial in range(2):
                before = deepcopy(source)
                self.assertEqual(layout._peptide_assignments(source,width,height),
                                 reference_assignments(source,width,height))
                self.assertEqual(source,before)
                for fragment in source['fragments'].values():
                    for key,point in list(fragment['positions'].items()):
                        fragment['positions'][key] = (point[0]+rng.uniform(-1.,1.), point[1]+rng.uniform(-1.,1.))

    def test_synchronous_callers_never_check_time_or_yield(self):
        with patch.object(routes,'perf_counter',side_effect=AssertionError('Sync clock check')), \
                patch.object(routes,'sleep',side_effect=AssertionError('Sync yield')):
            for _ in range(10):
                routes._layout_checkpoint()

    def test_foreign_integer_and_nonfinite_paths_use_original_scoring(self):
        native_endpoints = layout._endpoints
        class Coordinate(float): pass
        for convert in (int,Coordinate,lambda value:float('nan')):
            def endpoints(*args):
                return tuple(tuple(convert(value) for value in point)
                             for point in native_endpoints(*args))
            with patch.object(layout,'_endpoints',new=endpoints), \
                    patch(__name__+'._endpoints',new=endpoints), \
                    patch.object(layout,'pair_metrics',side_effect=AssertionError('Only native paths may use pair cache')):
                source = model(4)
                self.assertEqual(layout._peptide_assignments(source,1000.,1040.),
                                 reference_assignments(source,1000.,1040.))

    def test_responsive_context_is_scoped_and_restored_after_failure(self):
        expired = routes._LAYOUT_SLICE*2
        with patch.object(routes,'perf_counter',side_effect=[0.,expired,expired,expired+1.e-6]), \
                patch.object(routes,'sleep') as pause:
            with self.assertRaisesRegex(ValueError,'layout error'):
                with routes.responsive_layout():
                    routes._layout_checkpoint()
                    routes._layout_checkpoint()
                    raise ValueError('layout error')
            routes._layout_checkpoint()
            pause.assert_called_once_with(.001)
        self.assertIsNone(routes._LAYOUT_DEADLINE.get())

    def test_responsive_context_is_local_to_its_thread_and_nested_scope(self):
        observed = []
        with routes.responsive_layout():
            outer = routes._LAYOUT_DEADLINE.get()
            thread = Thread(target=lambda:observed.append(routes._LAYOUT_DEADLINE.get()))
            thread.start(); thread.join(2.)
            self.assertFalse(thread.is_alive())
            with routes.responsive_layout():
                self.assertIsNot(routes._LAYOUT_DEADLINE.get(),outer)
            self.assertIs(routes._LAYOUT_DEADLINE.get(),outer)
        self.assertEqual(observed,[None])
        self.assertIsNone(routes._LAYOUT_DEADLINE.get())

    def test_cooperation_preserves_the_complete_plan_and_source_model(self):
        source = model(6)
        before = deepcopy(source)
        expected = layout.layout_peptide(source)
        ticks,pauses = [0.],[0]
        def clock():
            ticks[0] += .01
            return ticks[0]
        def pause(delay):
            self.assertEqual(delay,.001)
            pauses[0] += 1
        with patch.object(routes,'perf_counter',side_effect=clock),patch.object(routes,'sleep',side_effect=pause):
            with routes.responsive_layout():
                actual = layout.layout_peptide(source)
        self.assertGreater(pauses[0],0)
        self.assertEqual(actual,expected)
        self.assertEqual(source,before)


if __name__ == '__main__':
    unittest.main()
