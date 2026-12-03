"""Adaptive exact radius search with an optional bounded NumPy prefilter.

Grid construction is linear in the indexed set. Querying a grid visits 27
cells per endpoint, so the smaller set is queried when the sets differ in
size. The original A/B endpoint orientation and ``math.dist`` calculation
are retained; callers must not depend on candidate enumeration order. NumPy
only rejects points outside a conservative coordinate cube; it never decides
the final distance or changes the scientific cutoff.
"""

from collections import defaultdict
from contextlib import contextmanager
from contextvars import ContextVar
from itertools import product
import math


_OFFSETS = tuple(product((-1, 0, 1), repeat=3))
_NORMAL_AXIS = (-1, 0, 1)
_LOW_AXIS = (-2, -1, 0, 1)
_HIGH_AXIS = (-1, 0, 1, 2)
_NUMPY_UNKNOWN = object()
_NUMPY = _NUMPY_UNKNOWN
_MAX_GRID_RATIO = 2.**40
_SEARCH_BACKEND = ContextVar('interaction_inspector_search_backend', default='auto')


@contextmanager
def use_backend(mode='auto'):
    """Choose a kernel for this calculation context without global settings."""
    if mode not in ('auto', 'grid'):
        raise ValueError('不支持的空间搜索方式。')
    token = _SEARCH_BACKEND.set(mode)
    try:
        yield
    finally:
        _SEARCH_BACKEND.reset(token)


def _numpy():
    global _NUMPY
    if _NUMPY is _NUMPY_UNKNOWN:
        try:
            import numpy
        except ImportError:
            _NUMPY = None
        else:
            _NUMPY = numpy
    return _NUMPY


def _kernel(first_count, second_count):
    smaller, larger = sorted((first_count, second_count))
    pairs = smaller*larger
    if larger <= 512 and 512 <= pairs <= 32768:
        return 'cube'
    if larger >= 2048 and smaller <= 64:
        return 'query'
    return 'grid'


def nearby(first, second, cutoff, scan_progress=None, check_cancel=None):
    """Yield ``(first_id, second_id, distance)`` within inclusive *cutoff*.

    ``first`` and ``second`` are sequences of ``(id, xyz)`` pairs. Coordinates
    and the positive cutoff have already been validated by the analysis
    engine. Progress refers to querying the smaller set, and cancellation
    is checked during both grid construction and dense candidate scans.
    """
    if not first or not second:
        if check_cancel is not None:
            check_cancel()
        if scan_progress is not None:
            scan_progress(1)
        return
    method = 'grid' if _SEARCH_BACKEND.get() == 'grid' else _kernel(len(first), len(second))
    np = _numpy() if method != 'grid' else None
    if np is not None:
        yield from _vector(first, second, cutoff, method, np, scan_progress, check_cancel)
    else:
        yield from _grid(first, second, cutoff, scan_progress, check_cancel)


def _exact(queries, indexed, cutoff, reverse, scan_progress, check_cancel):
    """Bounded-work fallback when a finite coordinate cannot be safely binned."""
    scanned = 0
    for n, (endpoint, coords) in enumerate(queries):
        if check_cancel is not None:
            check_cancel()
        if scan_progress is not None:
            scan_progress(n/max(1, len(queries)))
        for other_id, other in indexed:
            scanned += 1
            if check_cancel is not None and scanned % 256 == 0:
                check_cancel()
            distance = math.dist(coords, other)
            if distance <= cutoff:
                yield (other_id, endpoint, distance) if reverse else (endpoint, other_id, distance)
    if scan_progress is not None:
        scan_progress(1)


def _axis_offsets(value, integer):
    # A rounded math.dist can equal the cutoff when the exact coordinate gap
    # is infinitesimally larger. Division near a cell boundary can also round.
    # Query the extra cell only near that boundary, retaining 27 usual cells.
    fraction = value-integer
    margin = max(4*math.ulp(value), 1e-14)
    if fraction <= margin:
        return _LOW_AXIS
    if fraction >= 1-margin:
        return _HIGH_AXIS
    return _NORMAL_AXIS


def _query_box(queries, indexed, cutoff):
    """A conservative spatial domain; dense/small searches keep the full grid.

    This only removes points that cannot reach *any* query. Sampling decides
    whether the extra comparisons are worthwhile, never whether a pair exists.
    """
    if not queries or len(indexed) < 512 or len(queries) > 64 or not 1e-6 <= cutoff <= 1e6:
        return None
    coordinates = [point for _, point in queries]
    if any(abs(value) > 1e9 for point in coordinates for value in point):
        return None
    radius = math.nextafter(cutoff, math.inf)
    low = tuple(math.nextafter(min(point[axis] for point in coordinates)-radius, -math.inf)
                for axis in range(3))
    high = tuple(math.nextafter(max(point[axis] for point in coordinates)+radius, math.inf)
                 for axis in range(3))
    x0, y0, z0 = low
    x1, y1, z1 = high
    samples, inside = 0, 0
    stride = max(1, len(indexed)//32)
    for index in range(0, len(indexed), stride):
        point = indexed[index][1]
        inside += (x0 <= point[0] <= x1 and y0 <= point[1] <= y1 and z0 <= point[2] <= z1)
        samples += 1
    return None if inside*4 >= samples*3 else (low, high)


def _grid(first, second, cutoff, scan_progress=None, check_cancel=None):
    reverse = len(first) > len(second)
    queries, indexed = (second, first) if reverse else (first, second)
    floor = math.floor
    distance_between = math.dist

    def cell(point):
        return (floor(point[0] / cutoff), floor(point[1] / cutoff),
                floor(point[2] / cutoff))

    query_cells = []
    for n, (_, coords) in enumerate(queries):
        if check_cancel is not None and n and n % 256 == 0:
            check_cancel()
        ratios = (coords[0]/cutoff, coords[1]/cutoff, coords[2]/cutoff)
        if not all(-_MAX_GRID_RATIO <= value <= _MAX_GRID_RATIO for value in ratios):
            yield from _exact(queries, indexed, cutoff, reverse, scan_progress, check_cancel)
            return
        query_cells.append((ratios, tuple(floor(value) for value in ratios)))
    grid = defaultdict(list)
    bounds = _query_box(queries, indexed, cutoff)
    try:
        if bounds is None:
            for n, (endpoint, coords) in enumerate(indexed):
                if check_cancel is not None and n % 256 == 0:
                    check_cancel()
                grid[cell(coords)].append((endpoint, coords))
        else:
            (x0, y0, z0), (x1, y1, z1) = bounds
            for n, (endpoint, coords) in enumerate(indexed):
                if check_cancel is not None and n % 256 == 0:
                    check_cancel()
                if x0 <= coords[0] <= x1 and y0 <= coords[1] <= y1 and z0 <= coords[2] <= z1:
                    grid[cell(coords)].append((endpoint, coords))
    except (OverflowError, ValueError):
        yield from _exact(queries, indexed, cutoff, reverse, scan_progress, check_cancel)
        return

    scanned = 0
    total_queries = max(1, len(queries))
    for n, (endpoint, coords) in enumerate(queries):
        if check_cancel is not None:
            check_cancel()
        if scan_progress is not None:
            scan_progress(n / total_queries)
        ratios, (x, y, z) = query_cells[n]
        axes = tuple(_axis_offsets(value, integer) for value, integer in zip(ratios, (x, y, z)))
        offsets = _OFFSETS if axes == (_NORMAL_AXIS,)*3 else product(*axes)
        for dx, dy, dz in offsets:
            for other_id, other in grid.get((x + dx, y + dy, z + dz), ()):
                scanned += 1
                if check_cancel is not None and scanned % 256 == 0:
                    check_cancel()
                distance = distance_between(coords, other)
                if distance <= cutoff:
                    if reverse:
                        yield other_id, endpoint, distance
                    else:
                        yield endpoint, other_id, distance
    if scan_progress is not None:
        scan_progress(1)


def _points(np, points, check_cancel):
    from .trajectory_data import FramePointCloud
    if type(points) is FramePointCloud:
        if check_cancel is not None:
            check_cancel()
        return points.array
    result = np.empty((len(points), 3), dtype=np.float64)
    for begin in range(0, len(points), 4096):
        if check_cancel is not None:
            check_cancel()
        result[begin:begin+4096] = [coords for _, coords in points[begin:begin+4096]]
    return result


def _vector(first, second, cutoff, method, np, scan_progress, check_cancel):
    reverse = len(first) > len(second)
    queries, indexed = (second, first) if reverse else (first, second)
    points = _points(np, indexed, check_cancel)
    query_points = _points(np, queries, check_cancel) if method == 'cube' else None
    # A broad axis interval prevents a floating-point prefilter from excluding
    # any pair accepted by the original norm. Every survivor is rechecked.
    limit = math.nextafter(cutoff, math.inf)
    scanned = 0
    if method == 'cube':
        # Adaptive eligibility already bounds the entire pair matrix to 32768.
        with np.errstate(over='ignore', invalid='ignore', under='ignore'):
            mask = np.abs(query_points[:, 0, None]-points[None, :, 0]) <= limit
            mask &= np.abs(query_points[:, 1, None]-points[None, :, 1]) <= limit
            mask &= np.abs(query_points[:, 2, None]-points[None, :, 2]) <= limit
    for n, (endpoint, coords) in enumerate(queries):
        if check_cancel is not None:
            check_cancel()
        if scan_progress is not None:
            scan_progress(n/max(1, len(queries)))
        # Query mode avoids an N×M allocation; each scratch block has <=8192
        # entries. Cancellation is checked both per block and per 256 hits.
        for begin in range(0, len(indexed), 8192):
            if check_cancel is not None:
                check_cancel()
            if method == 'cube':
                candidates = np.flatnonzero(mask[n, begin:begin+8192]).tolist()
            else:
                subset = points[begin:begin+8192]
                with np.errstate(over='ignore', invalid='ignore', under='ignore'):
                    inside = np.abs(subset[:, 0]-coords[0]) <= limit
                    inside &= np.abs(subset[:, 1]-coords[1]) <= limit
                    inside &= np.abs(subset[:, 2]-coords[2]) <= limit
                candidates = np.flatnonzero(inside).tolist()
            for position in candidates:
                scanned += 1
                if check_cancel is not None and scanned % 256 == 0:
                    check_cancel()
                other_id, other = indexed[begin+position]
                distance = math.dist(coords, other)
                if distance <= cutoff:
                    yield (other_id, endpoint, distance) if reverse else (endpoint, other_id, distance)
    if scan_progress is not None:
        scan_progress(1)
