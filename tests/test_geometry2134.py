"""Exact topology pruning and 3-D geometry, including signed-zero arithmetic."""
from copy import deepcopy
import math
import random
import struct
import unittest

from interaction_inspector import aromatic, engine
from interaction_inspector.coordinate_block import Coordinates
from interaction_inspector.spatial import use_backend
from interaction_inspector.trajectory_data import capture_topology, SealedAtoms
from interaction_inspector.trajectory_engine import TrajectoryChemistryCache
from tests.fixtures import atom, polar_fixture
from tests.test_trajectory_chemistry2131 import aromatic_payload


def reference_dot(left, right):
    return sum(x*y for x, y in zip(left, right))


def reference_plane(ids, atoms):
    # Independent original polygon formula, retained as a numeric oracle.
    coords = [atoms[aid]['coord'] for aid in ids]
    center = [sum(axis)/len(coords) for axis in zip(*coords)]
    points = [tuple(x-c for x, c in zip(point, center)) for point in coords]
    normal = [0., 0., 0.]
    for start, end in zip(points, points[1:]+points[:1]):
        if not 1. <= math.dist(start, end) <= 1.95:
            return None
        x, y, z = start
        u, v, w = end
        normal[0] += y*w-z*v
        normal[1] += z*u-x*w
        normal[2] += x*v-y*u
    magnitude = math.sqrt(reference_dot(normal, normal))
    if magnitude < 1.:
        return None
    unit = tuple(value/magnitude for value in normal)
    if max(abs(reference_dot(unit, point)) for point in points) > .20:
        return None
    return aromatic.Ring(tuple(ids), center, unit)


def run(source, cache=None):
    args = (source['atoms'], source['bonds'], source['ids_a'], source['ids_b'],
            source.get('settings'), source.get('nonzero_scopes'))
    if cache is None:
        return engine.analyze(*args)
    with cache.activate():
        return engine.analyze(*args)


class GeometryOptimizationTests(unittest.TestCase):
    def test_fixed_dot_keeps_builtin_sum_bits(self):
        randomizer = random.Random(2134)
        cases = [((0., -0., 0.), (-0., 0., -0.)),
                 ((1e100, 1., -1e100), (1., 1., 1.)),
                 ((1e-200, -1e-200, 0.), (1e-100, 1e-100, -0.))]
        cases += [(tuple(randomizer.uniform(-1e50, 1e50) for _ in range(3)),
                   tuple(randomizer.uniform(-1e50, 1e50) for _ in range(3))) for _ in range(500)]
        for left, right in cases:
            self.assertEqual(struct.pack('d', aromatic._dot3(left, right)),
                             struct.pack('d', reference_dot(left, right)))

    def test_polygon_geometry_keeps_exact_centers_normals_and_rejection(self):
        source = aromatic_payload()
        ids = source['ids_a']
        for delta in (0., 1e-12, .05, .3, 2., 1e100):
            atoms = deepcopy(source['atoms'])
            atoms[0]['coord'][2] += delta
            by_id = {item['id']: item for item in atoms}
            actual, expected = aromatic._plane(ids, by_id), reference_plane(ids, by_id)
            self.assertEqual(actual, expected)
            if actual is not None:
                for first, second in zip(actual.center+list(actual.normal), expected.center+list(expected.normal)):
                    self.assertEqual(struct.pack('d', first), struct.pack('d', second))

    def test_empty_chemical_specs_removed_without_losing_partial_ring_warning(self):
        atoms = [atom(n, 'CA', 'C', (n*10., 0., 0.), resn='ALA', resi=str(n)) for n in range(30)]
        atoms.append(atom(100, 'CG', 'C', (0., 0., 0.), resn='PHE', resi='100'))
        by_id = {item['id']: item for item in atoms}
        graph = {aid: {} for aid in by_id}
        selected = set(by_id)
        specs = aromatic._ring_specs(by_id, graph, selected)
        self.assertEqual(len(specs), 1)
        self.assertTrue(specs[0][3])
        warnings = []
        self.assertEqual(aromatic._rings(by_id, graph, selected, warnings, specs), [])
        self.assertEqual(warnings, [engine._label(engine._reskey(atoms[-1]))+
                                   '：芳香侧链缺少环原子，未分析该环。'])

    def test_pi_eligibility_rebuilds_for_charge_changes_and_preserves_all_rows(self):
        source = aromatic_payload()
        extra = atom(100, 'NZ', 'N', (0., 0., 6.6), resn='LYS', resi='100', chain='A')
        source['atoms'].append(extra)
        source['ids_a'].append(extra['id'])
        cache = TrajectoryChemistryCache()
        for charge in (0, 1, -1, 0):
            source['atoms'][6]['formal_charge'] = charge
            for displacement in (0., .2, .8):
                source['atoms'][7]['coord'][2] = 3.6+displacement
                actual = run(source, cache)
                self.assertEqual(actual, run(source))
                lysine_contacts = [row for row in actual['interactions']
                                   if row['type'] == 'cation_pi' and row['cation_side'] == 'A']
                if displacement == 0:
                    self.assertEqual(bool(lysine_contacts), charge <= 0)
                if displacement == .8:
                    self.assertEqual(lysine_contacts, [])
        self.assertGreater(cache.build_count, 1)

    def test_cached_planarity_warnings_remain_per_frame(self):
        source, cache = aromatic_payload(single=True), TrajectoryChemistryCache()
        for height in (0., .5, 0., 2., -.4):
            source['atoms'][0]['coord'][2] = height
            actual = run(source, cache)
            self.assertEqual(actual, run(source))
            warnings = [message for message in actual['warnings'] if '只有单键记录' in message]
            if height == 0:
                self.assertEqual(len(warnings), 2)
            if height == 2:
                self.assertEqual(len(warnings), 1)
        self.assertEqual(cache.build_count, 1)

    def test_grid_row_expansion_is_exact_bounded_and_frame_local(self):
        atoms, bonds, a, b = polar_fixture()
        atoms[0]['coord'] = [-0., 0., -0.]
        normal = dict(atoms=atoms, bonds=bonds, ids_a=a, ids_b=b, nonzero_scopes=set(), settings={})
        topology = capture_topology(normal)
        packed = Coordinates(item['coord'] for item in atoms)
        frame = dict(normal, atoms=SealedAtoms(topology, packed), bonds=topology.bonds,
                     ids_a=topology.ids_a, ids_b=topology.ids_b, nonzero_scopes=topology.nonzero_scopes)
        cache = TrajectoryChemistryCache()
        expected = run(normal)
        with use_backend('grid'):
            self.assertEqual(run(frame, cache), expected)
            _, view = cache.prepare(frame['atoms'], frame['bonds'], set(frame['ids_a']), set(frame['ids_b']),
                                    cache._sealed_parameters, frame['nonzero_scopes'])
            self.assertIs(type(view._coordinates), tuple)
            self.assertIs(frame['atoms'].coordinates, packed)
            saved = view.coordinate(atoms[0]['id'])
            self.assertEqual(struct.pack('<3d', *saved), packed.packed[:24])
            later_points = [list(point) for point in packed]
            later_points[0][0] += 20
            later = dict(frame, atoms=SealedAtoms(topology, Coordinates(later_points)))
            run(later, cache)
            self.assertEqual(struct.pack('<3d', *view.coordinate(atoms[0]['id'])), struct.pack('<3d', *saved))
        _, normal_view = cache.prepare(frame['atoms'], frame['bonds'], set(frame['ids_a']), set(frame['ids_b']),
                                      cache._sealed_parameters, frame['nonzero_scopes'])
        self.assertIs(normal_view._coordinates, packed)


if __name__ == '__main__':
    unittest.main()
