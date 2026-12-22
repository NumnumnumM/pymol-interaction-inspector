"""Immutable, detached topology and per-frame coordinates for fixed MD input.

These carriers contain no native objects or source leases. Their metadata is
copied once and limited to immutable scalar fields; each frame owns immutable
coordinate tuples. Normal mutable bridge inputs keep their ordinary checks.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import math
from types import MappingProxyType


_SCALARS = {str, int, float, bool, bytes, type(None)}


@dataclass(frozen=True, slots=True, eq=False, init=False)
class _Topology:
    metadata: tuple
    bonds: tuple
    ids_a: frozenset
    ids_b: frozenset
    nonzero_scopes: frozenset
    positions: Mapping
    residues: Mapping

    def __init__(self, *args, **kwargs):
        raise TypeError('固定拓扑须由经过复制校验的输入创建。')


def capture_topology(prepared):
    """Copy supported plain metadata; reject anything that could stay mutable."""
    metadata, positions, residues = [], {}, {}
    for index, raw in enumerate(prepared['atoms']):
        values = {key: value for key, value in raw.items() if key != 'coord'}
        if any(type(key) is not str or type(value) not in _SCALARS
               for key, value in values.items()):
            raise TypeError('固定拓扑快照只接受不可变的原子元数据。')
        aid = values['id']
        if type(aid) is not str or aid in positions:
            raise ValueError('固定拓扑原子 ID 须为唯一字符串。')
        positions[aid] = index
        residues[aid] = tuple(str(values.get(key) or '')
                              for key in ('object', 'segi', 'chain', 'resi', 'resn'))
        metadata.append(MappingProxyType(values))
    bonds = tuple(tuple(bond) for bond in prepared['bonds'])
    if any(len(bond) != 3 or any(type(value) not in _SCALARS for value in bond) for bond in bonds):
        raise TypeError('固定拓扑键数据无效。')
    a, b = frozenset(prepared['ids_a']), frozenset(prepared['ids_b'])
    if any(type(aid) is not str for aid in a | b) or not (a | b).issubset(positions):
        raise ValueError('固定拓扑选区身份不完整。')
    scopes = frozenset(tuple(scope) for scope in prepared.get('nonzero_scopes', ()))
    if any(any(type(value) not in _SCALARS for value in scope) for scope in scopes):
        raise TypeError('固定拓扑占有率范围无效。')
    result = object.__new__(_Topology)
    for key, value in (('metadata', tuple(metadata)), ('bonds', bonds), ('ids_a', a), ('ids_b', b),
                       ('nonzero_scopes', scopes), ('positions', MappingProxyType(positions)),
                       ('residues', MappingProxyType(residues))):
        object.__setattr__(result, key, value)
    return result


@dataclass(frozen=True, slots=True, eq=False)
class _AtomView(Mapping):
    metadata: Mapping
    point: tuple

    def __getitem__(self, key):
        return self.point if key == 'coord' else self.metadata[key]

    def get(self, key, default=None):
        return self.point if key == 'coord' else self.metadata.get(key, default)

    def __iter__(self):
        yield from self.metadata
        yield 'coord'

    def __len__(self):
        return len(self.metadata) + 1


@dataclass(frozen=True, slots=True, eq=False, init=False)
class SealedAtoms(Sequence):
    topology: _Topology
    coordinates: tuple

    def __init__(self, topology, coordinates):
        if type(topology) is not _Topology:
            raise TypeError('无效的固定拓扑快照。')
        try:
            from .coordinate_block import Coordinates
        except ImportError:
            Coordinates = None
        if Coordinates is not None and type(coordinates) is Coordinates:
            if len(coordinates) != len(topology.metadata):
                raise ValueError('构象坐标与固定拓扑不一致。')
            object.__setattr__(self, 'topology', topology)
            object.__setattr__(self, 'coordinates', coordinates)
            return
        points = []
        for point in coordinates:
            xyz = tuple(map(float, point))
            if (len(xyz) != 3 or not math.isfinite(xyz[0])
                    or not math.isfinite(xyz[1]) or not math.isfinite(xyz[2])):
                raise ValueError('原子坐标无效。')
            points.append(xyz)
        if len(points) != len(topology.metadata):
            raise ValueError('构象坐标与固定拓扑不一致。')
        object.__setattr__(self, 'topology', topology)
        object.__setattr__(self, 'coordinates', tuple(points))

    def __len__(self):
        return len(self.coordinates)

    def __iter__(self):
        return (_AtomView(metadata, point)
                for metadata, point in zip(self.topology.metadata, self.coordinates))

    def __getitem__(self, index):
        if isinstance(index, slice):
            return tuple(self)[index]
        return _AtomView(self.topology.metadata[index], self.coordinates[index])

    def __deepcopy__(self, memo):
        # Legacy full records are normal, independently editable dictionaries.
        return [dict(metadata, coord=list(point))
                for metadata, point in zip(self.topology.metadata, self.coordinates)]

    def positioned(self, templates, proxies=None):
        return PositionedAtoms(templates, self, proxies=proxies)


@dataclass(frozen=True, slots=True, eq=False, init=False)
class FramePointCloud(Sequence):
    """A private endpoint view over one validated, immutable coordinate frame."""
    ids: tuple
    coordinates: Sequence
    indices: tuple

    def __init__(self, *args, **kwargs):
        raise TypeError('端点视图须由固定拓扑坐标创建。')

    def __len__(self):
        return len(self.ids)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [(aid, self.coordinates[position])
                    for aid, position in zip(self.ids[index], self.indices[index])]
        return self.ids[index], self.coordinates[self.indices[index]]

    def __iter__(self):
        return ((aid, self.coordinates[position]) for aid, position in zip(self.ids, self.indices))

    @property
    def array(self):
        # The gather is a disposable calculation buffer; immutable source
        # bytes/tuples are never exposed as a writable array.
        import numpy as np
        source = getattr(self.coordinates, 'array', None)
        if source is None:
            source = np.asarray(self.coordinates, dtype=np.float64)
        return source[np.asarray(self.indices, dtype=np.intp)]


@dataclass(frozen=True, slots=True, eq=False)
class _PositionedAtom(Mapping):
    template: Mapping
    point: tuple

    def __getitem__(self, key):
        return self.point if key == 'coord' else self.template[key]

    def get(self, key, default=None):
        return self.point if key == 'coord' else self.template.get(key, default)

    def __iter__(self):
        return iter(self.template)

    def __len__(self):
        return len(self.template)


class PositionedAtoms(Mapping):
    """Only atom rows used by current geometry are materialized for a frame."""
    __slots__ = ('_templates', '_proxies', '_positions', '_coordinates', '_unpacked', '_rows', '_coord_cache')

    def __init__(self, templates, frame, proxies=None):
        if type(frame) is not SealedAtoms:
            raise TypeError('原子位置视图须使用已验证的不可变坐标。')
        coordinates = frame.coordinates
        from .coordinate_block import Coordinates
        from .spatial import _SEARCH_BACKEND
        unpacked = None
        if type(coordinates) is Coordinates and _SEARCH_BACKEND.get() == 'grid':
            # Exact C-level row unpacking once per frame is cheaper than
            # repeated checked sequence access while building Python grids.
            # Auto/NumPy search keeps the original packed array path.
            unpacked = coordinates.unpack_tuples()
            coordinates = unpacked
        self._templates = templates
        self._proxies = proxies
        self._positions = frame.topology.positions
        self._coordinates = coordinates
        self._unpacked = unpacked
        self._rows = {}
        self._coord_cache = {}

    def __len__(self):
        return len(self._templates)

    def __iter__(self):
        return iter(self._templates)

    def __getitem__(self, aid):
        try:
            return self._rows[aid]
        except KeyError:
            proxy = self._proxies[aid] if self._proxies is not None else MappingProxyType(self._templates[aid])
            row = _PositionedAtom(proxy, self.coordinate(aid))
            self._rows[aid] = row
            return row

    def coordinate(self, aid):
        cached = self._coord_cache.get(aid)
        if cached is not None:
            return cached
        pos = self._positions[aid]
        if self._unpacked is not None:
            pt = self._unpacked[pos]
        elif len(self._coord_cache) >= 64 and hasattr(self._coordinates, 'unpack_tuples'):
            # Once a frame touches >64 coordinates, C-level batch unpack beats
            # repeated struct.unpack_from calls for the remaining lookups.
            self._unpacked = self._coordinates.unpack_tuples()
            pt = self._unpacked[pos]
        else:
            pt = self._coordinates[pos]
        self._coord_cache[aid] = pt
        return pt

    def points(self, ids, indices=None):
        cloud = object.__new__(FramePointCloud)
        object.__setattr__(cloud, 'ids', tuple(ids))
        object.__setattr__(cloud, 'coordinates', self._coordinates)
        object.__setattr__(cloud, 'indices', tuple(indices) if indices is not None
                           else tuple(self._positions[aid] for aid in ids))
        return cloud


def sealed_input(atoms, bonds, a, b, scopes):
    """Recognize a real immutable carrier; external dictionary tags do nothing."""
    if type(atoms) is not SealedAtoms:
        return None
    topology = atoms.topology
    if (bonds is topology.bonds and scopes is topology.nonzero_scopes
            and a == topology.ids_a and b == topology.ids_b
            and all(type(aid) is str for aid in a) and all(type(aid) is str for aid in b)):
        return topology
    return None


def sealed_prepared(prepared):
    atoms = prepared['atoms']
    if type(atoms) is not SealedAtoms:
        return None
    topology = atoms.topology
    if (prepared['bonds'] is topology.bonds and prepared['ids_a'] is topology.ids_a
            and prepared['ids_b'] is topology.ids_b
            and prepared.get('nonzero_scopes') is topology.nonzero_scopes):
        return topology
    return None
