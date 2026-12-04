"""Track the complete molecular input behind a recorded analysis.

All PyMOL calls run on the thread that captured the input.  A private atom
selection tracks object identity, including a same-name, identical reload;
the digest tracks coordinates, chemistry and selection membership.
"""

from collections import defaultdict
from contextlib import contextmanager
import hashlib
from itertools import count
import json
from operator import itemgetter
import threading

from pymol import cmd


_active = {}
_serial = count(1)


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


def _unpack(structure):
    if isinstance(structure, dict):
        return tuple(structure[key] for key in (
            "atoms", "bonds", "ids_a", "ids_b", "object_states", "nonzero_scopes"))
    if len(structure) != 6:
        raise ValueError("结构来源快照缺少必要信息。")
    return structure


def _indices(atoms):
    groups = defaultdict(set)
    for atom in atoms:
        groups[str(atom["object"])].add(int(atom["index"]))
    parts = []
    for obj, indices in sorted(groups.items()):
        quoted = obj.replace("\\", "\\\\").replace('"', '\\"')
        parts.append('(model "{}" and index {})'.format(
            quoted, "+".join(str(index) for index in sorted(indices))))
    return " or ".join(parts) or "none"


def _identity(scope):
    atoms = []
    cmd.iterate("%" + scope, "atoms.append((model,rank,index))", space={"atoms": atoms})
    return tuple(sorted(atoms))


def _fingerprint(structure):
    atoms, bonds, ids_a, ids_b, object_states, nonzero_scopes = _unpack(structure)
    # _read_structure already exposes exactly the engine's analytical fields.
    # Sorting removes API iteration-order differences without rounding away an
    # actual coordinate or charge change. Label/representation settings are
    # deliberately absent from these detached atom dictionaries.
    normalized_bonds = sorted((second if second < first else first,
                               second if second > first else first, order)
                              for first, second, order in bonds)
    matrices = [(obj, state, tuple(cmd.get_object_matrix(obj, state=state) or ()))
                for obj, state in sorted(object_states.items())]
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


class StructureSignature:
    def __init__(self, selection_a, selection_b, state, water_selection, structure,
                 allow_overlap=False):
        self.selection_a, self.selection_b = str(selection_a), str(selection_b)
        self.state = int(state)
        self.water_selection = str(water_selection or "").strip() or None
        # A chain-region run keeps the original overlapping inputs solely for
        # provenance. Analytical inputs remain disjoint after normalization.
        self.allow_overlap = bool(allow_overlap)
        self._thread = threading.get_ident()
        self.closed = False
        self.scope = None
        atoms = _unpack(structure)[0]
        with _pause_undo():
            self.digest = _fingerprint(structure)
            self.scope = cmd.get_unused_name("_ia_guard_{}".format(next(_serial)), alwaysnumber=0)
            try:
                cmd.select(self.scope, _indices(atoms), enable=0)
                self._identity = _identity(self.scope)
                if len(self._identity) != len(atoms):
                    raise ValueError("读取期间结构原子发生变化，请重新分析。")
                _active[self.scope] = self
            except BaseException:
                if self.scope in cmd.get_names("selections"):
                    cmd.delete(self.scope)
                self.closed = True
                raise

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
                      allow_overlap=False):
    """Capture on the PyMOL caller thread, optionally reusing detached input."""
    with _pause_undo():
        if structure is None:
            from .bridge import _read_structure
            structure = _read_structure(selection_a, selection_b, int(state), water_selection,
                                        allow_overlap=allow_overlap)
        return StructureSignature(selection_a, selection_b, state, water_selection, structure,
                                  allow_overlap=allow_overlap)


def check_signature(signature):
    """Return ``(unchanged, reason)`` without changing molecular appearances."""
    try:
        signature._assert_thread()
        if signature.closed:
            return False, "结构来源检查已结束，请重新分析。"
        with _pause_undo():
            if signature.scope not in cmd.get_names("selections"):
                return False, "分析来源的原子记录已失效，请重新分析。"
            if _identity(signature.scope) != signature._identity:
                return False, "原结构中的原子已删除、重排或对象已被替换，请重新分析。"
            from .bridge import _read_structure
            current = _read_structure(signature.selection_a, signature.selection_b,
                                      signature.state, signature.water_selection,
                                      allow_overlap=signature.allow_overlap)
            if _fingerprint(current) != signature.digest:
                return False, "结构坐标、化学信息或选区内容已变化，请重新分析。"
    except Exception as error:
        return False, "无法核对分析来源，请重新分析。" + str(error)
    return True, ""
