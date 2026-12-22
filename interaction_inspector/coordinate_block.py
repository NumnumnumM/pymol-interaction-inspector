"""Finite immutable coordinate blocks with the trajectory-v1 byte layout.

Only bytes are retained. Native arrays, their writeable flags and their owner
never cross a worker boundary. Optional NumPy accelerates canonical conversion;
the standard-library constructor and sequence protocol remain complete.
"""
from collections.abc import Sequence
from dataclasses import dataclass
import math
import operator
import struct


_UNKNOWN = object()
_NUMPY = _UNKNOWN
_ROW = struct.Struct('<3d')


def _numpy():
    global _NUMPY
    if _NUMPY is _UNKNOWN:
        try:
            import numpy
        except ImportError:
            _NUMPY = None
        else:
            _NUMPY = numpy
    return _NUMPY


def _made(packed):
    if type(packed) is not bytes or len(packed) % _ROW.size:
        raise ValueError('构象坐标块长度无效。')
    result = object.__new__(Coordinates)
    object.__setattr__(result, 'packed', packed)
    return result


@dataclass(frozen=True, slots=True, eq=False, init=False)
class Coordinates(Sequence):
    """Rows of exactly three finite floats backed by immutable little-endian bytes."""
    packed: bytes

    def __init__(self, points):
        data = bytearray()
        for point in points:
            xyz = tuple(map(float, point))
            if (len(xyz) != 3 or not math.isfinite(xyz[0])
                    or not math.isfinite(xyz[1]) or not math.isfinite(xyz[2])):
                raise ValueError('原子坐标无效。')
            data.extend(_ROW.pack(*xyz))
        object.__setattr__(self, 'packed', bytes(data))

    @classmethod
    def from_array(cls, array):
        np = _numpy()
        if np is None:
            return cls(array)
        source = np.asarray(array)
        if source.dtype.kind == 'c':
            raise TypeError('原子坐标须为实数。')
        values = np.asarray(source, dtype='<f8', order='C')
        if values.ndim != 2 or values.shape[1] != 3 or not np.isfinite(values).all():
            raise ValueError('原子坐标无效。')
        return _made(values.tobytes(order='C'))

    @property
    def array(self):
        np = _numpy()
        if np is None:
            return None
        # The underlying immutable bytes make WRITEABLE=True impossible,
        # including through a caller's view/base chain.
        return np.frombuffer(self.packed, dtype='<f8').reshape((-1, 3))

    def __len__(self):
        return len(self.packed) // _ROW.size

    def __iter__(self):
        return struct.iter_unpack('<3d', self.packed)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return tuple(self)[index]
        index = operator.index(index)
        if index < 0:
            index += len(self)
        if not 0 <= index < len(self):
            raise IndexError('coordinate index out of range')
        return _ROW.unpack_from(self.packed, index*_ROW.size)

    def __deepcopy__(self, memo):
        return self

    def unpack_tuples(self):
        return tuple(_ROW.iter_unpack(self.packed))


@dataclass(frozen=True, slots=True, eq=False, init=False)
class CoordinateLayout:
    """Once-validated native object rows in exact bridge atom order."""
    count: int
    groups: tuple
    targets: tuple

    def __init__(self, count, groups):
        if type(count) is not int or count < 0:
            raise ValueError('构象原子数无效。')
        groups = tuple(tuple(group) for group in groups)
        if any(type(index) is not int for group in groups for index in group):
            raise ValueError('构象原子顺序无效。')
        flattened = [index for group in groups for index in group]
        if sorted(flattened) != list(range(count)):
            raise ValueError('构象原子顺序不完整或重复。')
        np = _numpy()
        targets = []
        for group in groups:
            if not group:
                targets.append(slice(0, 0))
            elif group == tuple(range(group[0], group[0]+len(group))):
                targets.append(slice(group[0], group[0]+len(group)))
            elif np is not None:
                # Scatter indices themselves also have immutable ownership.
                encoded = np.asarray(group, dtype=np.intp).tobytes()
                targets.append(np.frombuffer(encoded, dtype=np.intp))
            else:
                targets.append(group)
        object.__setattr__(self, 'count', count)
        object.__setattr__(self, 'groups', groups)
        object.__setattr__(self, 'targets', tuple(targets))

    def pack(self, native):
        native = tuple(native)
        if len(native) != len(self.groups):
            raise ValueError('构象坐标对象范围无效。')
        np = _numpy()
        if np is not None:
            if (len(native) == 1 and type(self.targets[0]) is slice
                    and self.targets[0].start == 0 and self.targets[0].stop == self.count):
                source = np.asarray(native[0])
                if source.shape != (self.count, 3):
                    raise ValueError('构象坐标与固定拓扑不一致。')
                if source.dtype.kind == 'c':
                    raise TypeError('原子坐标须为实数。')
                values = np.asarray(source, dtype='<f8', order='C')
                if not np.isfinite(values).all():
                    raise ValueError('原子坐标无效。')
                return _made(values.tobytes(order='C'))
            values = np.empty((self.count, 3), dtype='<f8')
            for block, group, target in zip(native, self.groups, self.targets):
                source = np.asarray(block)
                if source.shape != (len(group), 3):
                    raise ValueError('构象坐标与固定拓扑不一致。')
                if source.dtype.kind == 'c':
                    raise TypeError('原子坐标须为实数。')
                if type(target) is tuple:
                    target = list(target)
                values[target] = source
            if not np.isfinite(values).all():
                raise ValueError('原子坐标无效。')
            return _made(values.tobytes(order='C'))
        points = [None]*self.count
        for block, group in zip(native, self.groups):
            if len(block) != len(group):
                raise ValueError('构象坐标与固定拓扑不一致。')
            for index, point in zip(group, block):
                points[index] = point
        return Coordinates(points)
