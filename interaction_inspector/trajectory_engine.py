"""Worker-local reuse of invariant chemistry across exact MD frame snapshots.

No PyMOL objects, coordinates, externally supplied hashes, or scientific
results are used as proof of topology. Every call compares a detached snapshot
of all non-coordinate input fields, selections, bonds, settings and scopes.
Only the chemical plan is reused; geometry and its warnings remain per-frame.
"""

from contextlib import contextmanager
import math

from . import engine
from .trajectory_data import sealed_input, sealed_prepared


_SCALARS = {str, int, float, bool, bytes, type(None)}
_MISSING = object()


def _plain(value):
    """Unknown mutable/custom objects cannot provide a reusable snapshot."""
    kind = type(value)
    if kind in _SCALARS:
        return True
    if kind is dict:
        return all(_plain(key) and _plain(item) for key, item in value.items())
    if kind in (list, tuple, set, frozenset):
        return all(_plain(item) for item in value)
    return False


def _same(value, saved):
    """Exact type-aware equality with an immutable-scalar identity fast path."""
    if type(value) is not type(saved):
        return False
    if type(value) in _SCALARS:
        return value is saved or value == saved
    if isinstance(value, dict):
        return (len(value) == len(saved)
                and all(_same(key, previous_key) and _same(item, previous_item)
                        for (key, item), (previous_key, previous_item)
                        in zip(value.items(), saved.items())))
    if isinstance(value, (list, tuple)):
        return (len(value) == len(saved)
                and all(left is right or _same(left, right) for left, right in zip(value, saved)))
    if isinstance(value, (set, frozenset)):
        # Selections are normally strings; sorting is deterministic and retains
        # value types, unlike Python set equality (which equates True and 1).
        try:
            return len(value) == len(saved) and _same(sorted(value), sorted(saved))
        except TypeError:
            # Heterogeneous optional metadata need not be orderable. Rebuild
            # rather than turning an otherwise valid frame into an error.
            return False
    return False


class _Inputs:
    def __init__(self, atoms, bonds, a, b, parameters, nonzero_scopes):
        from copy import deepcopy
        self.atoms = []
        self.cacheable = True
        for n, raw in enumerate(atoms):
            if n % 256 == 0:
                engine._check_cancel()
            metadata = {key: value for key, value in raw.items() if key != 'coord'}
            if not _plain(metadata):
                self.cacheable = False
                return
            self.atoms.append(deepcopy(metadata))
        if not all(_plain(value) for value in (bonds, a, b, parameters, nonzero_scopes)):
            self.cacheable = False
            return
        self.bonds = deepcopy(bonds)
        self.a, self.b = deepcopy(a), deepcopy(b)
        self.parameters = deepcopy(parameters)
        self.scopes = deepcopy(nonzero_scopes)

    def matches(self, atoms, bonds, a, b, parameters, nonzero_scopes):
        if (not self.cacheable or len(atoms) != len(self.atoms) or not _same(bonds, self.bonds)
                or not _same(a, self.a) or not _same(b, self.b)
                or not _same(parameters, self.parameters) or not _same(nonzero_scopes, self.scopes)):
            return False
        scalars = _SCALARS
        missing = _MISSING
        for n, (raw, saved) in enumerate(zip(atoms, self.atoms)):
            if n & 255 == 0:
                engine._check_cancel()
            if len(raw) != len(saved) + 1 or 'coord' not in raw:
                return False
            raw_get = raw.get
            for key, previous in saved.items():
                current = raw_get(key, missing)
                if current is previous:
                    continue
                t_cur = type(current)
                if t_cur is not type(previous):
                    return False
                if t_cur in scalars:
                    if current != previous:
                        return False
                elif not _same(current, previous):
                    return False
        return True


def _coordinates(atoms, templates=None):
    """Validate all atoms, including filtered atoms, as ordinary _prepare does."""
    result = {} if templates is not None else None
    isfinite = math.isfinite
    for n, raw in enumerate(atoms):
        if n & 255 == 0:
            engine._check_cancel()
        c = raw['coord']
        if len(c) != 3:
            raise ValueError('原子坐标无效：' + str(raw['id']))
        cx, cy, cz = float(c[0]), float(c[1]), float(c[2])
        if not (isfinite(cx) and isfinite(cy) and isfinite(cz)):
            raise ValueError('原子坐标无效：' + str(raw['id']))
        if templates is not None:
            aid = raw['id']
            if aid in templates:
                result[aid] = dict(templates[aid], coord=(cx, cy, cz))
    return result


class TrajectoryChemistryCache:
    """One bounded plan for one calculation worker, never a process-wide cache."""

    def __init__(self):
        self.clear()
        self.build_count = 0

    def clear(self):
        self._inputs = self._plan = self._topology = self._topology_selections = None
        self._sealed_topology = self._sealed_parameters = None

    @contextmanager
    def activate(self):
        token = engine._CHEMISTRY_CACHE.set(self)
        try:
            yield self
        finally:
            engine._CHEMISTRY_CACHE.reset(token)

    def prepare(self, atoms, bonds, a, b, parameters, nonzero_scopes):
        topology = sealed_input(atoms, bonds, a, b, nonzero_scopes)
        if topology is not None:
            if self._sealed_topology is not topology or not _same(parameters, self._sealed_parameters):
                plan = engine._chemical_plan(atoms, bonds, a, b, parameters, nonzero_scopes)
                self._inputs = self._topology = self._topology_selections = None
                self._sealed_topology, self._sealed_parameters = topology, dict(parameters)
                plan['indices_a'] = tuple(topology.positions[aid] for aid in plan['ordered_a'])
                plan['indices_b'] = tuple(topology.positions[aid] for aid in plan['ordered_b'])
                self._plan = plan
                self.build_count += 1
                return plan, plan['atoms']
            return self._plan, atoms.positioned(self._plan['atoms'])
        if self._inputs is None or not self._inputs.matches(atoms, bonds, a, b, parameters, nonzero_scopes):
            plan = engine._chemical_plan(atoms, bonds, a, b, parameters, nonzero_scopes)
            fingerprint = _Inputs(atoms, bonds, a, b, parameters, nonzero_scopes)
            # Commit only after the complete chemical preparation succeeds.
            self._inputs, self._plan, self._topology = fingerprint, plan, None
            self._topology_selections = None
            self._sealed_topology = self._sealed_parameters = None
            self.build_count += 1
            return plan, plan['atoms']
        return self._plan, _coordinates(atoms, self._plan['atoms'])

    def topology_signature(self, prepared, parameters=None):
        """Use the exact legacy topology signature after validating the inputs.

        This is a method on an internal worker object, not a field accepted
        from imported records. Rechecking metadata also makes standalone or
        interveningly mutated captures take the ordinary validation path.
        """
        from .ensemble import topology_signature
        parameters = engine._parameters(parameters)
        topology = sealed_prepared(prepared)
        if topology is not None and topology is self._sealed_topology and _same(parameters, self._sealed_parameters):
            if self._topology is None:
                self._topology = topology_signature(prepared, parameters)
            return self._topology
        if self._inputs is None or not self._inputs.matches(
                prepared['atoms'], prepared.get('bonds', []),
                set(prepared['ids_a']), set(prepared['ids_b']), parameters,
                prepared.get('nonzero_scopes')):
            return topology_signature(prepared, parameters)
        selections = (sorted(prepared['ids_a']), sorted(prepared['ids_b']))
        if self._topology is None or not _same(selections, self._topology_selections):
            from copy import deepcopy
            self._topology = topology_signature(prepared, parameters)
            self._topology_selections = deepcopy(selections)
        else:
            _coordinates(prepared['atoms'])
        return self._topology
