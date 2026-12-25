"""Track the complete molecular input behind a recorded analysis.

All PyMOL calls run on the thread that captured the input.  A private atom
selection tracks object identity, including a same-name, identical reload;
the binary digest tracks coordinates, chemistry and selection membership.
"""

from collections import defaultdict
from contextlib import contextmanager
import hashlib
from itertools import count
import json
import math
from operator import itemgetter
import re
import struct
import threading

from pymol import cmd


_active = {}
_serial = count(1)
_NUMPY_UNKNOWN = object()
_NUMPY = _NUMPY_UNKNOWN
_NATIVE_GET_COORDS = getattr(cmd, "get_coords", None)

_NATIVE_ATOM_FIELDS = (
    "id", "object", "index", "segi", "chain", "resi", "resn", "name",
    "elem", "alt", "formal_charge", "occupancy", "is_protein",
    "bridge_water", "water_scope_selected", "donor", "acceptor",
)
_NATIVE_ATOM_KEYS = frozenset(_NATIVE_ATOM_FIELDS) | {"coord"}
_NATIVE_ATOM_GETTER = itemgetter(*_NATIVE_ATOM_FIELDS)
_COORD_PACK = struct.Struct("<3d").pack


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


@contextmanager
def _pause_undo():
    # Native temporary selections and even iterate_state can create Undo
    # entries. Pause only an enabled manager; respect a disabled/paused user
    # mode and let PyMOL's own context manager restore it on every exit path.
    if cmd.undo_get_mode() in (cmd.UndoMode.Enable, cmd.UndoMode.Unpause):
        with cmd.UndoPauseCM():
            yield
    else:
        yield


def private_selections():
    return {guard.scope for guard in _active.values() if not guard.closed}


def _model_selection(obj):
    return 'model "{}"'.format(str(obj).replace("\\", "\\\\").replace('"', '\\"'))


_SAFE_MODEL_NAME_RE = re.compile(r"^[A-Za-z0-9_.\-]+$")


def _safe_count_states(obj):
    name = str(obj)
    if _SAFE_MODEL_NAME_RE.fullmatch(name):
        return cmd.count_states(name)
    return cmd.count_states(_model_selection(name))


def _unpack(structure):
    if isinstance(structure, dict):
        return tuple(structure[key] for key in (
            "atoms", "bonds", "ids_a", "ids_b", "object_states", "nonzero_scopes"))
    if len(structure) != 6:
        raise ValueError("结构来源快照缺少必要信息。")
    return structure


def _range_expression(indices):
    ordered = sorted(indices)
    if not ordered:
        return ""
    spans = []
    start = last = ordered[0]
    for index in ordered[1:]:
        if index != last + 1:
            spans.append(str(start) if start == last else "{}-{}".format(start, last))
            start = index
        last = index
    spans.append(str(start) if start == last else "{}-{}".format(start, last))
    return "+".join(spans)


def _indices(atoms):
    groups = defaultdict(set)
    for atom in atoms:
        groups[str(atom["object"])].add(int(atom["index"]))
    parts = []
    for obj, indices in sorted(groups.items()):
        quoted = obj.replace("\\", "\\\\").replace('"', '\\"')
        parts.append('(model "{}" and index {})'.format(quoted, _range_expression(indices)))
    return " or ".join(parts) or "none"


def _identity(scope):
    atoms = []
    cmd.iterate("%" + scope, "atoms.append((model,rank,index))", space={"atoms": atoms})
    return tuple(sorted(atoms))


def raw_coord_bytes(selection, state, *, float64=True):
    """Return contiguous IEEE-754 coordinate bytes for a PyMOL selection/state.

    Returns ``b""`` when the selection has no coordinates in ``state``.
    Uses PyMOL's C-level ``cmd.get_coords`` when available (optional NumPy)
    and falls back cleanly to ``cmd.iterate_state`` + ``struct.pack``.
    """
    state = int(state)
    np = _numpy()
    if _NATIVE_GET_COORDS is not None:
        coords = _NATIVE_GET_COORDS(selection, state=state)
        if coords is None or len(coords) == 0:
            return b""
        if np is not None:
            dtype = "<f8" if float64 else "<f4"
            arr = np.ascontiguousarray(coords, dtype=dtype)
            if not np.isfinite(arr).all():
                raise ValueError("原子坐标包含非有限数值。")
            return arr.tobytes()
        pack = _COORD_PACK if float64 else struct.Struct("<3f").pack
        buf = bytearray()
        for pt in coords:
            x, y, z = float(pt[0]), float(pt[1]), float(pt[2])
            if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                raise ValueError("原子坐标包含非有限数值。")
            buf.extend(pack(x, y, z))
        return bytes(buf)
    pts = []
    cmd.iterate_state(state, selection, "pts.append((x,y,z))", space={"pts": pts})
    if not pts:
        return b""
    pack = _COORD_PACK if float64 else struct.Struct("<3f").pack
    buf = bytearray()
    for x, y, z in pts:
        fx, fy, fz = float(x), float(y), float(z)
        if not (math.isfinite(fx) and math.isfinite(fy) and math.isfinite(fz)):
            raise ValueError("原子坐标包含非有限数值。")
        buf.extend(pack(fx, fy, fz))
    return bytes(buf)


def _coords_to_bytes(coords_seq):
    if not coords_seq:
        return b""
    np = _numpy()
    if np is not None:
        arr = np.asarray(coords_seq, dtype="<f8")
        if arr.ndim != 2 or arr.shape[1] != 3 or not np.isfinite(arr).all():
            raise ValueError("原子坐标无效。")
        return np.ascontiguousarray(arr, dtype="<f8").tobytes()
    buf = bytearray()
    isfinite = math.isfinite
    for pt in coords_seq:
        if len(pt) != 3:
            raise ValueError("原子坐标无效。")
        x, y, z = float(pt[0]), float(pt[1]), float(pt[2])
        if not (isfinite(x) and isfinite(y) and isfinite(z)):
            raise ValueError("原子坐标无效。")
        buf.extend(_COORD_PACK(x, y, z))
    return bytes(buf)


def _object_matrices(object_states):
    return [(obj, state, tuple(cmd.get_object_matrix(obj, state=state) or ()))
            for obj, state in sorted(object_states.items())]


def _hash_native_columns(meta_rows, coord_bytes, bonds, ids_a, ids_b,
                         object_states, matrices, nonzero_scopes):
    hasher = hashlib.sha256()
    hasher.update(b"ii-guard-v1\0native\0")
    hasher.update(repr(meta_rows).encode("utf-8"))
    hasher.update(b"\0coords\0")
    hasher.update(struct.pack("<Q", len(coord_bytes)))
    hasher.update(coord_bytes)
    hasher.update(b"\0bonds\0")
    normalized_bonds = sorted((second, first, order) if second < first else (first, second, order)
                              for first, second, order in bonds)
    hasher.update(repr(normalized_bonds).encode("utf-8"))
    hasher.update(b"\0sel\0")
    hasher.update(repr((sorted(ids_a), sorted(ids_b),
                        sorted(object_states.items()),
                        matrices,
                        sorted(nonzero_scopes))).encode("utf-8"))
    return hasher.hexdigest()


def _is_native_atoms(atoms):
    if not atoms:
        return True
    first = atoms[0]
    if type(first) is not dict or first.keys() != _NATIVE_ATOM_KEYS:
        return False
    return all(type(a) is dict and a.keys() == _NATIVE_ATOM_KEYS for a in atoms)


def _binary_digest(structure, *, matrices=None):
    """Exact binary SHA-256 over all analytical fields, coordinates, bonds and matrices."""
    atoms, bonds, ids_a, ids_b, object_states, nonzero_scopes = _unpack(structure)
    if matrices is None:
        matrices = _object_matrices(object_states)
    if _is_native_atoms(atoms):
        ordered = sorted(atoms, key=lambda a: (a["object"], a["index"]))
        getter = _NATIVE_ATOM_GETTER
        meta_rows = []
        for a in ordered:
            row = getter(a)
            # Normalize chempy float formal_charge 0.0 -> int 0 for parity with iterate_state.
            if type(row[10]) is not int:
                row = (*row[:10], int(row[10]), float(row[11]), *row[12:])
            meta_rows.append(row)
        coord_bytes = _coords_to_bytes([a["coord"] for a in ordered])
        return _hash_native_columns(
            meta_rows, coord_bytes, bonds, ids_a, ids_b,
            object_states, matrices, nonzero_scopes,
        )
    hasher = hashlib.sha256()
    hasher.update(b"ii-guard-v1\0generic\0")
    fields = sorted(set().union(*atoms)) if atoms else []
    ordered_atoms = sorted(atoms, key=itemgetter("id"))
    if len(fields) > 1 and all(type(atom) is dict and len(atom) == len(fields)
                               for atom in ordered_atoms):
        values = itemgetter(*fields)
        atom_rows = [values(atom) for atom in ordered_atoms]
    else:
        atom_rows = [[atom.get(field) for field in fields] for atom in ordered_atoms]
    normalized_bonds = sorted((second if second < first else first,
                               second if second > first else first, order)
                              for first, second, order in bonds)
    hasher.update(repr((fields, atom_rows, normalized_bonds,
                        sorted(ids_a), sorted(ids_b),
                        sorted(object_states.items()),
                        matrices,
                        sorted(nonzero_scopes))).encode("utf-8"))
    return hasher.hexdigest()


def compute_receptor_digest(atoms, bonds, ids_a, nonzero_scopes,
                            object_states=None, occupancy_policy="auto", *, matrices=None):
    """Deterministic SHA-256 identifying receptor side A topology, chemistry and coords.

    Includes all atoms belonging to any residue touched by ``ids_a``, every
    bond incident to any atom in ``ids_a`` (including cross-selection covalent
    bonds so covalent ligands never alias non-covalent caches), ``ids_a``,
    ``nonzero_scopes``, ``occupancy_policy``, and receptor object matrices.
    """
    ids_a_set = set(ids_a)
    a_reskeys = set()
    for a in atoms:
        if a["id"] in ids_a_set:
            a_reskeys.add((a.get("object", ""), a.get("segi", ""), a.get("chain", ""),
                           a.get("resi", ""), a.get("resn", "")))
    rec_atoms = [
        a for a in atoms
        if a["id"] in ids_a_set or (
            a.get("object", ""), a.get("segi", ""), a.get("chain", ""),
            a.get("resi", ""), a.get("resn", ""),
        ) in a_reskeys
    ]
    rec_ids = {a["id"] for a in rec_atoms}
    rec_objects = {a.get("object", "") for a in rec_atoms}
    rec_bonds = sorted(
        (v, u, o) if v < u else (u, v, o)
        for u, v, o in bonds
        if u in ids_a_set or v in ids_a_set or (u in rec_ids and v in rec_ids)
    )
    rec_states = ({obj: st for obj, st in sorted((object_states or {}).items()) if obj in rec_objects}
                  if object_states else {})
    if matrices is None:
        rec_matrices = _object_matrices(rec_states) if rec_states else []
    else:
        rec_matrices = [entry for entry in matrices if entry[0] in rec_objects]
    rec_scopes = sorted(
        tuple(s) for s in (nonzero_scopes or ())
        if not s or s[0] in rec_objects
    )
    hasher = hashlib.sha256()
    hasher.update(b"ii-receptor-v1\0")
    if _is_native_atoms(rec_atoms):
        ordered = sorted(rec_atoms, key=lambda a: (a["object"], a["index"]))
        getter = _NATIVE_ATOM_GETTER
        meta_rows = []
        for a in ordered:
            row = getter(a)
            if type(row[10]) is not int:
                row = (*row[:10], int(row[10]), float(row[11]), *row[12:])
            meta_rows.append(row)
        coord_bytes = _coords_to_bytes([a["coord"] for a in ordered])
        hasher.update(repr(meta_rows).encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(coord_bytes)
    else:
        ordered = sorted(rec_atoms, key=itemgetter("id"))
        fields = sorted(set().union(*ordered)) if ordered else []
        rows = [[a.get(f) for f in fields] for a in ordered]
        hasher.update(repr((fields, rows)).encode("utf-8"))
    hasher.update(b"\0")
    hasher.update(repr((rec_bonds, sorted(ids_a_set), rec_scopes,
                        str(occupancy_policy or "auto").strip().lower(),
                        sorted(rec_states.items()), rec_matrices)).encode("utf-8"))
    return hasher.hexdigest()


def _fingerprint(structure):
    """Canonical JSON SHA-256 fingerprint retained for exact legacy compatibility."""
    atoms, bonds, ids_a, ids_b, object_states, nonzero_scopes = _unpack(structure)
    # _read_structure already exposes exactly the engine's analytical fields.
    # Sorting removes API iteration-order differences without rounding away an
    # actual coordinate or charge change. Label/representation settings are
    # deliberately absent from these detached atom dictionaries.
    normalized_bonds = sorted((second if second < first else first,
                               second if second > first else first, order)
                              for first, second, order in bonds)
    matrices = _object_matrices(object_states)
    fields = sorted(set().union(*atoms))
    ordered_atoms = sorted(atoms, key=itemgetter("id"))
    # Native snapshots have the same exact-dict schema on every atom. The
    # union plus equal lengths proves all fields are present, so extracting
    # them in C preserves the original JSON arrays without per-field get().
    # Foreign/heterogeneous mappings keep their get()/missing-field behavior.
    if len(fields) > 1 and all(type(atom) is dict and len(atom) == len(fields)
                               for atom in ordered_atoms):
        values = itemgetter(*fields)
        atom_rows = [values(atom) for atom in ordered_atoms]
    else:
        atom_rows = [[atom.get(field) for field in fields] for atom in ordered_atoms]
    payload = {
        "atom_fields": fields,
        "atoms": atom_rows,
        "bonds": normalized_bonds,
        "a": sorted(ids_a), "b": sorted(ids_b),
        "object_states": sorted(object_states.items()),
        "object_matrices": matrices,
        "nonzero_scopes": sorted(nonzero_scopes),
    }
    encoded = json.dumps(payload, sort_keys=True, ensure_ascii=False,
                         allow_nan=False, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _expr_fast_hash(hasher, expression, state, static_objects):
    """Hash selection membership and coordinates for ``expression`` in C (~1-2 ms)."""
    from contextlib import ExitStack
    from .bridge import _selection_snapshot

    if state <= 1:
        wrapped = "({})".format(expression)
        objs = sorted(cmd.get_object_list(wrapped))
        hasher.update(repr(objs).encode("utf-8"))
        hasher.update(b"\0")
        cb = raw_coord_bytes(wrapped, 1, float64=False)
        hasher.update(struct.pack("<Q", len(cb)))
        hasher.update(cb)
        hasher.update(b"\0")
        return
    with ExitStack() as stack:
        snap, ids = _selection_snapshot(expression, state, static_objects, stack)
        hasher.update(repr(sorted(ids)).encode("utf-8"))
        hasher.update(b"\0")
        objs = sorted(cmd.get_object_list("%" + snap))
        for obj in objs:
            cnt = _safe_count_states(obj)
            eff = 1 if cnt == 1 else state
            cb = raw_coord_bytes("(%{}) and ({})".format(snap, _model_selection(obj)), eff, float64=False)
            hasher.update(obj.encode("utf-8"))
            hasher.update(struct.pack("<qQ", eff, len(cb)))
            hasher.update(cb)
        hasher.update(b"\0")


def _fast_state_digest(scope, selection_a, selection_b, state, water_selection, object_states):
    """Fast tiered digest: expression membership + scope coords + object matrices."""
    if not object_states:
        return None
    from .bridge import _static_objects
    hasher = hashlib.sha256()
    hasher.update(b"ii-fast-v1\0")
    static = _static_objects(state)
    _expr_fast_hash(hasher, selection_a, state, static)
    _expr_fast_hash(hasher, selection_b, state, static)
    if water_selection:
        _expr_fast_hash(hasher, water_selection, state, static)
    else:
        hasher.update(b"no-water\0")
    sorted_items = sorted(object_states.items())
    if len(sorted_items) == 1:
        obj, st = sorted_items[0]
        cnt = _safe_count_states(obj)
        cb = raw_coord_bytes("%" + scope, st, float64=False)
        mat = tuple(cmd.get_object_matrix(obj, state=st) or ())
        chains = tuple(cmd.get_chains("%" + scope))
        hasher.update(repr((obj, st, cnt, mat, chains)).encode("utf-8"))
        hasher.update(struct.pack("<Q", len(cb)))
        hasher.update(cb)
    else:
        for obj, st in sorted_items:
            cnt = _safe_count_states(obj)
            sel = "(%{}) and ({})".format(scope, _model_selection(obj))
            cb = raw_coord_bytes(sel, st, float64=False)
            mat = tuple(cmd.get_object_matrix(obj, state=st) or ())
            chains = tuple(cmd.get_chains(sel))
            hasher.update(repr((obj, st, cnt, mat, chains)).encode("utf-8"))
            hasher.update(struct.pack("<Q", len(cb)))
            hasher.update(cb)
    return hasher.hexdigest()


class StructureSignature:
    def __init__(self, selection_a, selection_b, state, water_selection, structure,
                 allow_overlap=False, *, context_scope=None, binary_digest=None):
        self.selection_a, self.selection_b = str(selection_a), str(selection_b)
        self.state = int(state)
        self.water_selection = str(water_selection or "").strip() or None
        # A chain-region run keeps the original overlapping inputs solely for
        # provenance. Analytical inputs remain disjoint after normalization.
        self.allow_overlap = bool(allow_overlap)
        self._thread = threading.get_ident()
        self.closed = False
        self.scope = None
        atoms, _bonds, _ids_a, _ids_b, object_states, _nonzero = _unpack(structure)
        self._atom_count = len(atoms)
        self._object_states = dict(object_states)
        self._legacy_digest = None
        self._deferred_structure = structure
        with _pause_undo():
            self.binary_digest = (binary_digest if binary_digest is not None
                                  else _binary_digest(structure))
            self.scope = cmd.get_unused_name("_ia_guard_{}".format(next(_serial)), alwaysnumber=0)
            try:
                reused = False
                if context_scope and context_scope in cmd.get_names("selections"):
                    cmd.select(self.scope, "%" + context_scope, enable=0, state=0)
                    if cmd.count_atoms("%" + self.scope) == self._atom_count:
                        self._identity = _identity(self.scope)
                        reused = len(self._identity) == self._atom_count
                if not reused:
                    cmd.select(self.scope, _indices(atoms), enable=0)
                    self._identity = _identity(self.scope)
                    if len(self._identity) != self._atom_count:
                        raise ValueError("读取期间结构原子发生变化，请重新分析。")
                self._fast_digest = None
                if self._object_states:
                    try:
                        self._fast_digest = _fast_state_digest(
                            self.scope, self.selection_a, self.selection_b,
                            self.state, self.water_selection, self._object_states,
                        )
                    except Exception:
                        self._fast_digest = None
                _active[self.scope] = self
            except BaseException:
                if self.scope in cmd.get_names("selections"):
                    cmd.delete(self.scope)
                self.closed = True
                self._deferred_structure = None
                raise

    @property
    def digest(self):
        """Canonical legacy JSON digest, materialized lazily for exact replay."""
        if self._legacy_digest is None:
            if self._deferred_structure is not None:
                with _pause_undo():
                    self._legacy_digest = _fingerprint(self._deferred_structure)
                self._deferred_structure = None
            else:
                return self.binary_digest
        return self._legacy_digest

    def _release_deferred(self):
        self._deferred_structure = None

    def _assert_thread(self):
        if threading.get_ident() != self._thread:
            raise RuntimeError("结构来源检查须在读取结构的线程中执行。")

    def close(self):
        """Release the private atom-identity selection, safely and repeatedly."""
        self._assert_thread()
        if self.closed:
            return
        with _pause_undo():
            self.closed = True
            _active.pop(self.scope, None)
            if self.scope in cmd.get_names("selections"):
                cmd.delete(self.scope)


def capture_signature(selection_a, selection_b, state, water_selection=None, structure=None,
                      allow_overlap=False, *, context_scope=None, binary_digest=None):
    """Capture on the PyMOL caller thread, optionally reusing detached input."""
    with _pause_undo():
        if structure is None:
            from .bridge import _read_structure_with_context
            with _read_structure_with_context(
                selection_a, selection_b, int(state), water_selection,
                allow_overlap=allow_overlap,
            ) as (read_structure, live_ctx, live_digest):
                return StructureSignature(
                    selection_a, selection_b, state, water_selection, read_structure,
                    allow_overlap=allow_overlap, context_scope=live_ctx,
                    binary_digest=live_digest,
                )
        return StructureSignature(
            selection_a, selection_b, state, water_selection, structure,
            allow_overlap=allow_overlap, context_scope=context_scope,
            binary_digest=binary_digest,
        )


def check_signature(signature, *, fast=False):
    """Return ``(unchanged, reason)`` without changing molecular appearances.

    When ``fast=False`` (default), verifies atom identity and every analytical
    field, coordinate, bond, selection membership and object matrix.
    When ``fast=True`` (tiered UI timer check), verifies selection scope atom
    count, A/B expression membership, raw coordinate bytes and object matrices.
    """
    try:
        signature._assert_thread()
        if signature.closed:
            return False, "结构来源检查已结束，请重新分析。"
        with _pause_undo():
            if signature.scope not in cmd.get_names("selections"):
                return False, "分析来源的原子记录已失效，请重新分析。"
            if cmd.count_atoms("%" + signature.scope) != signature._atom_count:
                return False, "原结构中的原子已删除、重排或对象已被替换，请重新分析。"
            if fast and signature._fast_digest is not None:
                current_fast = _fast_state_digest(
                    signature.scope, signature.selection_a, signature.selection_b,
                    signature.state, signature.water_selection, signature._object_states,
                )
                if current_fast != signature._fast_digest:
                    return False, "结构坐标、化学信息或选区内容已变化，请重新分析。"
                return True, ""
            if _identity(signature.scope) != signature._identity:
                return False, "原结构中的原子已删除、重排或对象已被替换，请重新分析。"
            from .bridge import _live_binary_digest
            current_digest = _live_binary_digest(
                signature.selection_a, signature.selection_b,
                signature.state, signature.water_selection,
                allow_overlap=signature.allow_overlap,
            )
            if current_digest != signature.binary_digest:
                return False, "结构坐标、化学信息或选区内容已变化，请重新分析。"
    except Exception as error:
        return False, "无法核对分析来源，请重新分析。" + str(error)
    return True, ""
