"""Fixed-topology trajectory input without a native guard for every frame.

All native calls belong to the constructing thread. Fast frames share only
immutable chemistry and take fresh native coordinates. Arbitrary selections,
discrete objects and normalized overlapping targets use the exact bridge.
"""
from copy import deepcopy
import hashlib
import json
import re
import struct
import threading

from pymol import cmd

from . import bridge
from .structure_guard import capture_signature, _fingerprint, _identity, _pause_undo
from .trajectory_data import SealedAtoms, capture_topology
from .coordinate_block import Coordinates, CoordinateLayout


FAST_SIGNATURE_KIND = 'trajectory-v1'
_PREFIX = FAST_SIGNATURE_KIND + ':'
_FIELDS = frozenset(('model', 'chain', 'segi', 'resi', 'resn', 'name', 'index',
                     'id', 'rank', 'elem', 'alt'))
_WORDS = frozenset(('and', 'or', 'not', 'all', 'none', 'polymer',
                    'polymer.protein', 'polymer.nucleic', 'organic', 'inorganic',
                    'solvent', 'hydro', 'hetatm', 'donors', 'acceptors', 'byres',
                    'bychain', 'byobj', 'neighbor', 'br.', 'byobject'))
_TOKEN = re.compile(r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|[()]|[^\s()]+')
_REASON = '轨迹来源的对象身份、化学信息、选区或状态范围已变化，请重新分析。'


def _count_selection(obj):
    """Use PyMOL's exact-object count path for unambiguous native names.

    A coordinate selection can omit late-state atoms, so its count cannot
    replace the full object's count. Complex names keep the quoted selector.
    """
    return '%' + obj if re.fullmatch(r'[A-Za-z0-9_]+', obj) else bridge._model_selection(obj)


def _static_selection(expression, objects):
    """Admit a small static grammar; unknown/dynamic selections stay exact."""
    tokens = _TOKEN.findall(str(expression or '').strip())
    if not tokens:
        return False
    value = False
    for token in tokens:
        if value:
            # Native static selector operands can contain +, ranges and
            # wildcards; their meaning is checked again by the bridge.
            if token in ('(', ')') or token.lower() in ('and', 'or', 'not'):
                return False
            value = False
            continue
        if token in ('(', ')'):
            continue
        word = token.lower()
        if word in _FIELDS:
            value = True
        elif word in _WORDS or token in objects:
            continue
        else:
            return False
    return not value


def _structure(prepared):
    return tuple(prepared[key] for key in ('atoms', 'bonds', 'ids_a', 'ids_b',
                                          'object_states', 'nonzero_scopes'))


def _metadata(prepared):
    fields = sorted({key for atom in prepared['atoms'] for key in atom if key != 'coord'})
    atoms = sorted(prepared['atoms'], key=lambda atom: atom['id'])
    payload = dict(fields=fields, atoms=[[a.get(k) for k in fields] for a in atoms],
        bonds=sorted((min(a, b), max(a, b), order) for a, b, order in prepared['bonds']),
        a=sorted(prepared['ids_a']), b=sorted(prepared['ids_b']),
        nonzero_scopes=sorted(prepared['nonzero_scopes']))
    encoded = json.dumps(payload, ensure_ascii=False, sort_keys=True,
                         allow_nan=False, separators=(',', ':')).encode('utf-8')
    return hashlib.sha256(encoded).digest()


def _signature(prepared, metadata, coordinates=None):
    digest = hashlib.sha256(metadata)
    if coordinates is None:
        atoms = prepared['atoms']
        coordinates = (atoms.coordinates if type(atoms) is SealedAtoms
                       else (atom['coord'] for atom in atoms))
    if type(coordinates) is Coordinates:
        digest.update(coordinates.packed)
    else:
        for point in coordinates:
            digest.update(struct.pack('<3d', *point))
    for obj, state in sorted(prepared['object_states'].items()):
        digest.update(obj.encode('utf-8'))
        digest.update(struct.pack('<q', state))
        matrix = cmd.get_object_matrix(obj, state=state) or ()
        digest.update(struct.pack('<I', len(matrix)))
        if matrix:
            digest.update(struct.pack('<{}d'.format(len(matrix)), *matrix))
    return _PREFIX + digest.hexdigest()


def prepared_signature(prepared):
    """Sign a fresh normal bridge input for one clicked historical frame."""
    return _signature(prepared, _metadata(prepared))


def verify_prepared(prepared, digest):
    """Compare replay input using its recorded protocol, never guessed IDs."""
    try:
        current = prepared_signature(prepared) if str(digest).startswith(_PREFIX) else prepared['source_guard'].digest
        return (True, '') if current == digest else (False, '该构象的原始结构或坐标已变化，请重新统计。')
    except Exception as error:
        return False, '无法核对该构象来源：' + str(error)


class _FrameGuard:
    """A plain lease: only its session owns the one live native guard."""
    def __init__(self, reader, state, digest):
        self.reader, self.state, self.digest = reader, state, digest
        self.closed = False

    def close(self):
        self.closed = True


class TrajectoryReader:
    def __init__(self, selection_a, selection_b, settings=None,
                 water_selection=None, overlap_mode='auto', *, sealed=False):
        self.selection_a, self.selection_b = str(selection_a), str(selection_b)
        self.settings = dict(settings or {})
        self.water_selection = str(water_selection or '').strip() or None
        self.overlap_mode = overlap_mode
        self._thread = threading.get_ident()
        self._template, self._guard, self._metadata = None, None, None
        self._counts, self._objects = {}, []
        self._by_object = {}
        self._coordinate_selections = {}
        self._batch_valid = False
        self.closed, self.fast = False, False
        self.mode = 'exact'
        self._identity_guards, self._object_leases = [], {}
        self._tainted_objects = set()
        self._legacy_objects = {}
        self._sealed = bool(sealed)
        self._topology = None
        self._coordinate_layout = None

    def _assert_thread(self):
        if threading.get_ident() != self._thread:
            raise RuntimeError('轨迹结构须在创建读取器的线程中读取。')
        if self.closed:
            raise RuntimeError('轨迹读取器已关闭。')

    def _prepare(self, state):
        return bridge.prepare_analysis(self.selection_a, self.selection_b,
            self.settings, state, name='ia_ensemble', water_selection=self.water_selection,
            overlap_mode=self.overlap_mode)

    def _initialize(self, state):
        prepared = self._prepare(state)
        self._guard = prepared['source_guard']
        self._remember_identity(self._guard)
        self._template = prepared
        self._objects = sorted(prepared['object_states'])
        self._counts = {obj: cmd.count_states(_count_selection(obj)) for obj in self._objects}
        objects = set(cmd.get_object_list('(all)'))
        expressions = [self.selection_a, self.selection_b] + ([self.water_selection] if self.water_selection else [])
        self.fast = (not prepared['selection_resolution']['active']
            and all(_static_selection(value, objects) for value in expressions)
            and not cmd.count_discrete('%' + self._guard.scope))
        self._by_object = {obj: [i for i, atom in enumerate(prepared['atoms']) if atom['object'] == obj]
                           for obj in self._objects}
        for obj in self._objects:
            selection = '(%{}) and ({})'.format(self._guard.scope, bridge._model_selection(obj))
            if len(self._objects) == 1:
                selection = '%' + self._guard.scope
            else:
                lease = self._object_leases.get(obj)
                context_identity = tuple(row for row in self._guard._identity if row[0] == obj)
                if lease is not None and context_identity == lease[1]:
                    # The existing whole-object lease has exactly these atoms.
                    # Its identity remains part of both boundary validations.
                    selection = '%' + lease[0].scope
            self._coordinate_selections[obj] = selection
        if self.fast:
            # Prove native coordinate order and precision against the exact
            # first bridge snapshot, including all object transformations.
            try:
                test = self._coordinates(state)
                self.fast = all(test[i] == atom['coord'] for i, atom in enumerate(prepared['atoms']))
            except Exception:
                self.fast = False
        self.mode = 'fixed-topology' if self.fast else 'exact'
        if self.fast:
            self._metadata = _metadata(prepared)
            if self._sealed:
                # Unsupported metadata keeps the existing exact snapshot
                # path. Only detached immutable fields cross the fast lane.
                try:
                    self._topology = capture_topology(prepared)
                    self._coordinate_layout = CoordinateLayout(len(prepared['atoms']),
                        (self._by_object[obj] for obj in self._objects))
                except (TypeError, ValueError, KeyError):
                    self._sealed = False
        else:
            # Exact frames use the whole-object leases below; their initial
            # analytical selection is not needed for coordinate extraction.
            self._guard.close()
        return prepared

    def _coordinates(self, state):
        packed = self._sealed and self._coordinate_layout is not None
        coords, blocks = (None if packed else [None] * len(self._template['atoms'])), []
        for obj in self._objects:
            count = cmd.count_states(_count_selection(obj))
            if count != self._counts[obj]:
                raise bridge.SourceChangedError(_REASON)
            effective = 1 if count == 1 else state
            if effective > count:
                raise ValueError('对象 {} 没有状态 {}。'.format(obj, state))
            # A one-object lease already has the exact object domain. Reusing
            # its name avoids rebuilding an equivalent compound selector for
            # every state, whose native work grows with a long trajectory.
            selection = self._coordinate_selections[obj]
            native = cmd.get_coords(selection, state=effective)
            indices = self._by_object[obj]
            if native is None or len(native) != len(indices):
                raise bridge.SourceChangedError('该构象的原子坐标范围与固定拓扑不一致。')
            if packed:
                blocks.append(native)
            else:
                for i, point in zip(indices, native):
                    coords[i] = [float(point[0]), float(point[1]), float(point[2])]
        return self._coordinate_layout.pack(blocks) if packed else coords

    def _remember_identity(self, guard):
        objects = {entry[0] for entry in guard._identity}
        with _pause_undo():
            for obj in objects:
                observed = {entry for entry in guard._identity if entry[0] == obj}
                if obj not in self._object_leases:
                    # A later coordinate-dependent selection may visit atoms
                    # outside the first frame's analytical context. Lease the
                    # complete all-state native object from its first use.
                    atoms = [dict(id=bridge._atom_id(model, index), object=model, index=index)
                             for model, index in cmd.index(bridge._model_selection(obj))]
                    lease = capture_signature(bridge._model_selection(obj), 'none', 1,
                        structure=(atoms, [], {a['id'] for a in atoms}, set(), {}, set()))
                    self._identity_guards.append(lease)
                    self._object_leases[obj] = (lease, lease._identity)
                    continue
                lease, expected = self._object_leases[obj]
                if lease.closed or lease.scope not in cmd.get_names('selections') or _identity(lease.scope) != expected:
                    self._tainted_objects.add(obj)
                elif not observed.issubset(set(expected)):
                    # New atoms can be added between exact fallback frames.
                    # Extend only an intact lease; never replace its expected
                    # identity after a deletion or a same-index replacement.
                    cmd.select(lease.scope, '(%{}) or ({})'.format(lease.scope,
                        bridge._model_selection(obj)), enable=0, state=0)
                    lease._identity = _identity(lease.scope)
                    self._object_leases[obj] = (lease, lease._identity)
        if guard is not self._guard:
            guard.close()
        return tuple(sorted(objects))

    def _identity_valid(self, objects=None):
        current = {}
        selections = set(cmd.get_names('selections'))
        for obj in self._object_leases if objects is None else objects:
            if obj in self._tainted_objects:
                return False
            guard, expected = self._object_leases[obj]
            if guard.closed or guard.scope not in selections:
                return False
            if guard.scope not in current:
                current[guard.scope] = _identity(guard.scope)
            if tuple(entry for entry in current[guard.scope] if entry[0] == obj) != expected:
                return False
        return bool(self._object_leases)

    def read(self, state):
        self._assert_thread()
        state = int(state)
        if state < 1:
            raise ValueError('state 必须是正整数。')
        initial = self._initialize(state) if self._template is None else None
        if not self.fast:
            prepared = initial or self._prepare(state)
            guard = prepared['source_guard']
            digest = guard.digest
            try:
                self._legacy_objects[state] = self._remember_identity(guard)
            finally:
                # A failed new-object lease must not orphan this frame's
                # exact native guard before a payload reaches the caller.
                if guard is not self._guard:
                    guard.close()
            prepared['source_guard'] = _FrameGuard(self, state, digest)
            prepared['source_signature'] = digest
            prepared['signature_kind'] = 'legacy'
            return prepared
        coords = self._coordinates(state)
        template = self._template
        prepared = dict(template)
        if self._sealed:
            topology = self._topology
            prepared['atoms'] = SealedAtoms(topology, coords)
            prepared['bonds'] = topology.bonds
            prepared['ids_a'], prepared['ids_b'] = topology.ids_a, topology.ids_b
            prepared['nonzero_scopes'] = topology.nonzero_scopes
        else:
            prepared['atoms'] = [dict(atom, coord=point) for atom, point in zip(template['atoms'], coords)]
            prepared['ids_a'], prepared['ids_b'] = set(template['ids_a']), set(template['ids_b'])
        prepared['settings'] = dict(self.settings)
        prepared['state'] = state
        prepared['object_states'] = {obj: 1 if self._counts[obj] == 1 else state for obj in self._objects}
        prepared['selection_resolution'] = deepcopy(template['selection_resolution'])
        prepared['selection_resolution']['state'] = state
        prepared['finalized'] = False
        digest = _signature(prepared, self._metadata)
        prepared['source_guard'] = _FrameGuard(self, state, digest)
        prepared['source_signature'], prepared['signature_kind'] = digest, FAST_SIGNATURE_KIND
        return prepared

    def _fresh(self, state):
        template = self._template
        structure = bridge._read_structure(self.selection_a, self.selection_b, state,
                                          self.water_selection, allow_overlap=False)
        return dict(zip(('atoms', 'bonds', 'ids_a', 'ids_b', 'object_states', 'nonzero_scopes'), structure))

    def begin_validation(self):
        self._assert_thread()
        self._batch_valid = False
        if not self.fast:
            return True, ''
        try:
            with _pause_undo():
                if not self._identity_valid() or any(cmd.count_states(bridge._model_selection(obj)) != count
                                                    for obj, count in self._counts.items()):
                    return False, _REASON
                current = self._fresh(self._template['state'])
                if _metadata(current) != self._metadata:
                    return False, _REASON
            self._batch_valid = True
            return True, ''
        except Exception as error:
            return False, _REASON + str(error)

    def validate(self, state, digest):
        self._assert_thread()
        try:
            if not str(digest).startswith(_PREFIX):
                with _pause_undo():
                    if int(state) not in self._legacy_objects:
                        return False, '该构象没有来源校验记录。'
                    if not self._identity_valid(self._legacy_objects.get(int(state), ())):
                        return False, _REASON
                    resolution = bridge.resolve_analysis_targets(self.selection_a, self.selection_b,
                                                                 int(state), self.overlap_mode)
                    current = bridge._read_structure(self.selection_a, self.selection_b, int(state),
                        self.water_selection, allow_overlap=resolution['active'])
                    current_digest = _fingerprint(current)
                return (True, '') if current_digest == digest else (False, '该构象的坐标、化学信息或选区已变化。')
            with _pause_undo():
                if self._batch_valid:
                    template = self._template
                    coords = self._coordinates(int(state))
                    current = dict(template,
                        object_states={obj: 1 if self._counts[obj] == 1 else int(state) for obj in self._objects})
                    current_digest = _signature(current, self._metadata, coordinates=coords)
                else:
                    if not self._identity_valid():
                        return False, _REASON
                    current_digest = prepared_signature(self._fresh(int(state)))
            return (True, '') if current_digest == digest else (False, '该构象的坐标、化学信息或选区已变化。')
        except Exception as error:
            return False, '无法核对构象来源：' + str(error)

    def end_validation(self):
        """Recheck global metadata after the coordinate pass; fail all if edited."""
        self._assert_thread()
        return self.begin_validation()

    def close(self):
        if threading.get_ident() != self._thread:
            raise RuntimeError('轨迹读取器须在创建它的线程中关闭。')
        if self.closed:
            return
        for guard in self._identity_guards:
            guard.close()
        self._identity_guards.clear()
        self._legacy_objects.clear()
        if self._guard is not None:
            self._guard.close()
        self.closed = True

