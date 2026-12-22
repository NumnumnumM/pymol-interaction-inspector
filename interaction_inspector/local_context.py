"""Reversible local environment for an inspected contact.

Only per-atom transparency settings are changed. Source atom representations,
colors, coordinates and labels stay intact, including selections based on
``rep sticks``. Neighbouring residues are drawn as separate CGO geometry.
"""

from collections import defaultdict
from contextlib import ExitStack
from itertools import count
from math import isfinite
from threading import get_ident

from pymol import cgo, cmd, setting

from .engine import _H, _NB_ELEMENTS, _WATER, _prepare, _reskey
from .structure_guard import _pause_undo


_serial = count(1)
_active = {}
_leases = {}
# Unique atom settings survive cleanup across native coordinate Undo; object
# and bond settings are cloned into its molecular snapshot and would return.
# Stick transparency is bond-only, so existing user sticks retain their style.
_SOFTEN = {setting.index_dict[name]: (name, value) for name, value in (
    ("cartoon_transparency", .82), ("sphere_transparency", .90), ("transparency", .88))}
_SOFTEN_LIST = tuple((idx, name, float(target)) for idx, (name, target) in _SOFTEN.items())
_CONTEXT_COLOR = (.58, .64, .69)
_TOLERANCE = 1e-6
_INDEX_TOKEN_CHUNK = 200

_ACQUIRE_EXPR = (
    "hits.append((model,index,(rank,segi,chain,resi,resn,name,alt),"
    "s[{0}] if {0} in s else None,"
    "s[{1}] if {1} in s else None,"
    "s[{2}] if {2} in s else None)) "
    "if ({0} in s or {1} in s or {2} in s) else None"
).format(_SOFTEN_LIST[0][0], _SOFTEN_LIST[1][0], _SOFTEN_LIST[2][0])


def _model(name):
    return 'model "{}"'.format(name.replace("\\", "\\\\").replace('"', '\\"'))


def private_selections():
    return set(_active)


def _scope_objects(scope):
    if scope not in cmd.get_names("selections"):
        return set()
    return set(cmd.get_object_list("%" + scope))


def _obj_selection(scope, objects, all_scope_objects):
    obj_set = set(objects)
    if obj_set == all_scope_objects:
        return "%" + scope
    return "(%{}) and ({})".format(scope, " or ".join(_model(obj) for obj in sorted(obj_set)))


def _range_chunks(indices, limit=_INDEX_TOKEN_CHUNK):
    ordered = sorted(set(indices))
    if not ordered:
        return ()
    tokens = []
    start = prev = ordered[0]
    for idx in ordered[1:]:
        if idx == prev + 1:
            prev = idx
        else:
            tokens.append("{}-{}".format(start, prev) if start != prev else str(start))
            start = prev = idx
    tokens.append("{}-{}".format(start, prev) if start != prev else str(start))
    return tuple("+".join(tokens[i:i + limit]) for i in range(0, len(tokens), limit))


def _set_atom_indices(scope, obj, name, value, indices):
    model_sel = "(%{}) and ({})".format(scope, _model(obj))
    for chunk in _range_chunks(indices):
        cmd.set(name, value, "{} and index {}".format(model_sel, chunk), quiet=1)


def _lease_is_alive(obj, lease, scope_cache):
    owners = lease["owners"]
    if not owners:
        return False
    selections = scope_cache.setdefault("_selections", set(cmd.get_names("selections")))
    dead = []
    for owner in owners:
        if owner not in selections:
            dead.append(owner)
            continue
        objs = scope_cache.get(owner)
        if objs is None:
            objs = scope_cache[owner] = set(cmd.get_object_list("%" + owner))
        if obj not in objs:
            dead.append(owner)
    for owner in dead:
        owners.discard(owner)
    return bool(owners)


def _acquire(scope, objects, live_objects, leased_set):
    if not objects:
        return
    scope_cache = {}
    new_objs = []
    for obj in objects:
        lease = _leases.get(obj)
        if lease is not None and _lease_is_alive(obj, lease, scope_cache):
            lease["owners"].add(scope)
            leased_set.add(obj)
        else:
            _leases.pop(obj, None)
            new_objs.append(obj)
    if not new_objs:
        return

    hits = []
    cmd.iterate(_obj_selection(scope, new_objs, live_objects), _ACQUIRE_EXPR, space={"hits": hits})
    hits_by_obj = defaultdict(list)
    for item in hits:
        hits_by_obj[item[0]].append(item)

    bulk_by_setting = defaultdict(list)
    grouped_sets = defaultdict(list)

    for obj in new_objs:
        obj_sel = "(%{}) and ({})".format(scope, _model(obj))
        atom_count = cmd.count_atoms(obj_sel)
        inherited = {idx: cmd.get_setting_float(name, obj) for idx, name, _target in _SOFTEN_LIST}
        bulk_applied = {idx: target for idx, _name, target in _SOFTEN_LIST
                        if inherited[idx] < target - _TOLERANCE}
        rare_leased = {}
        rare_keys = {}

        for _model_name, atom_index, key, v0, v1, v2 in hits_by_obj.get(obj, ()):
            for (idx, name, target), old in zip(_SOFTEN_LIST, (v0, v1, v2)):
                if old is None:
                    continue
                if old <= target + _TOLERANCE:
                    # Record smaller originals (upgraded to target) and equal
                    # unique originals (so release restores rather than unsets).
                    rare_leased.setdefault(idx, {})[atom_index] = (old, target)
                    rare_keys[atom_index] = key
                    if old < target - _TOLERANCE and idx not in bulk_applied:
                        grouped_sets[(obj, name, target)].append(atom_index)
                elif idx in bulk_applied:
                    grouped_sets[(obj, name, old)].append(atom_index)

        _leases[obj] = {
            "owners": {scope},
            "atom_count": atom_count,
            "bulk_applied": bulk_applied,
            "rare_leased": rare_leased,
            "rare_keys": rare_keys,
        }
        leased_set.add(obj)
        for idx, name, target in _SOFTEN_LIST:
            if idx in bulk_applied:
                bulk_by_setting[(idx, name, target)].append(obj)

    for (_idx, name, target), objs in bulk_by_setting.items():
        cmd.set(name, target, _obj_selection(scope, objs, live_objects), quiet=1)
    for (obj, name, value), indices in grouped_sets.items():
        _set_atom_indices(scope, obj, name, value, indices)


def _remap_rare_if_needed(scope, obj, lease):
    obj_sel = "(%{}) and ({})".format(scope, _model(obj))
    current_count = cmd.count_atoms(obj_sel)
    if current_count == lease["atom_count"]:
        return current_count
    rare_keys = lease["rare_keys"]
    if not rare_keys:
        return current_count
    key_to_old_idx = {key: old_idx for old_idx, key in rare_keys.items()}
    remapped_idx = {}
    cmd.iterate(
        obj_sel,
        "found.__setitem__(key_map[k], index) if (k := (rank,segi,chain,resi,resn,name,alt)) in key_map else None",
        space={"found": remapped_idx, "key_map": key_to_old_idx},
    )
    new_rare = {}
    for idx, entries in lease["rare_leased"].items():
        updated = {remapped_idx[old_idx]: pair for old_idx, pair in entries.items() if old_idx in remapped_idx}
        if updated:
            new_rare[idx] = updated
    lease["rare_leased"] = new_rare
    lease["atom_count"] = current_count
    return current_count


def _release(scope, objects, live_objects):
    if not objects:
        return
    to_restore = {}
    for obj in sorted(objects):
        lease = _leases.get(obj)
        if lease is None or scope not in lease["owners"]:
            continue
        lease["owners"].discard(scope)
        if lease["owners"]:
            continue
        _leases.pop(obj)
        if obj in live_objects:
            to_restore[obj] = lease
    if not to_restore:
        return

    groups = defaultdict(list)
    for obj, lease in to_restore.items():
        atom_count = _remap_rare_if_needed(scope, obj, lease)
        if not lease["bulk_applied"] and not any(lease["rare_leased"].values()):
            continue
        if atom_count <= 0:
            continue
        mask = tuple(idx in lease["bulk_applied"] for idx, _name, _target in _SOFTEN_LIST)
        groups[mask].append((obj, lease))

    unset_by_name = defaultdict(list)
    grouped_sets = defaultdict(list)

    for mask, items in groups.items():
        group_objs = [obj for obj, _lease in items]
        hits_by_obj = defaultdict(list)
        if any(mask):
            parts = []
            space = {"hits": []}
            for pos, ((idx, _name, target), is_bulk) in enumerate(zip(_SOFTEN_LIST, mask)):
                if is_bulk:
                    parts.append("{} not in s or abs(s[{}]-{!r})>=1e-6".format(idx, idx, target))
                else:
                    rare_map = {obj: set(lease["rare_leased"][idx])
                                for obj, lease in items if lease["rare_leased"].get(idx)}
                    if rare_map:
                        rname = "rare_{}".format(pos)
                        space[rname] = rare_map
                        parts.append("(index in {}.get(model,()) and {} in s and abs(s[{}]-{!r})<1e-6)".format(
                            rname, idx, idx, target))
            expr = (
                "hits.append((model,index,"
                "s[{0}] if {0} in s else None,"
                "s[{1}] if {1} in s else None,"
                "s[{2}] if {2} in s else None)) "
                "if ({cond}) else None"
            ).format(_SOFTEN_LIST[0][0], _SOFTEN_LIST[1][0], _SOFTEN_LIST[2][0], cond=" or ".join(parts))
            cmd.iterate(_obj_selection(scope, group_objs, live_objects), expr, space=space)
            for item in space["hits"]:
                hits_by_obj[item[0]].append(item[1:])
        else:
            for obj, lease in items:
                rare_union = set()
                for entries in lease["rare_leased"].values():
                    rare_union.update(entries)
                if not rare_union:
                    continue
                hits = []
                expr = (
                    "hits.append((index,"
                    "s[{0}] if {0} in s else None,"
                    "s[{1}] if {1} in s else None,"
                    "s[{2}] if {2} in s else None))"
                ).format(_SOFTEN_LIST[0][0], _SOFTEN_LIST[1][0], _SOFTEN_LIST[2][0])
                model_sel = "(%{}) and ({})".format(scope, _model(obj))
                for chunk in _range_chunks(rare_union):
                    cmd.iterate("{} and index {}".format(model_sel, chunk), expr, space={"hits": hits})
                hits_by_obj[obj] = hits

        for obj, lease in items:
            obj_hits = hits_by_obj.get(obj, ())
            atom_count = lease["atom_count"]
            for pos, (idx, name, target) in enumerate(_SOFTEN_LIST):
                rare = lease["rare_leased"].get(idx, {})
                if idx in lease["bulk_applied"]:
                    edited_none = set()
                    keep_values = {}
                    for entry in obj_hits:
                        atom_index = entry[0]
                        cur = entry[pos + 1]
                        if cur is None:
                            edited_none.add(atom_index)
                        elif abs(cur - target) >= _TOLERANCE:
                            keep_values[atom_index] = cur
                    if len(edited_none) + len(keep_values) >= atom_count:
                        continue
                    unset_by_name[name].append(obj)
                    for atom_index, cur in keep_values.items():
                        grouped_sets[(obj, name, cur)].append(atom_index)
                    for atom_index, (old, _applied) in rare.items():
                        if atom_index not in edited_none and atom_index not in keep_values:
                            grouped_sets[(obj, name, old)].append(atom_index)
                elif rare:
                    hit_map = {entry[0]: entry[pos + 1] for entry in obj_hits}
                    for atom_index, (old, applied) in rare.items():
                        cur = hit_map.get(atom_index)
                        if cur is not None and abs(cur - applied) < _TOLERANCE:
                            grouped_sets[(obj, name, old)].append(atom_index)

    for name, objs in unset_by_name.items():
        cmd.unset(name, _obj_selection(scope, objs, live_objects), quiet=1)
    for (obj, name, value), indices in grouped_sets.items():
        _set_atom_indices(scope, obj, name, value, indices)


def _radius(value):
    value = float(value)
    if not isfinite(value) or not 2 <= value <= 12:
        raise ValueError("局部环境半径须在 2–12 Å 之间。")
    return value


class LocalContext:
    """Supply local CGO and hold reversible background transparency leases.

    ``update`` returns ``graphics``, ``bounds`` and ``residue_count``. Bounds
    include complete accepted endpoint residues and locally connected
    neighbouring residue fragments;
    the count and neutral geometry exclude endpoint residues. No CGO object
    is loaded here: the caller owns the returned drawing and its lifecycle.
    """

    def __init__(self, result, radius=5.0, soften=True):
        self.result = result
        self._thread = get_ident()
        self.radius = _radius(radius)
        self.soften = bool(soften)
        self.closed = False
        self.scope = None
        self._leased = set()
        self.objects = tuple(sorted(result["object_states"]))
        self.bounds = []
        self.residue_count = 0
        with _pause_undo():
            self.scope = cmd.get_unused_name("_ia_context_{}".format(next(_serial)), alwaysnumber=0)
            try:
                cmd.select(self.scope, " or ".join(_model(obj) for obj in self.objects) or "none", enable=0)
                if not cmd.count_atoms("%" + self.scope):
                    raise ValueError("局部环境的来源对象已不存在，请重新分析。")
                _active[self.scope] = self
            except BaseException:
                if self.scope in cmd.get_names("selections"):
                    cmd.delete(self.scope)
                self.closed = True
                raise

    def _geometry(self, row):
        rows = (row,) if isinstance(row, dict) else tuple(row)
        if not rows:
            raise ValueError("局部环境需要至少一条接触记录。")
        atoms, bonds = [], []
        protein = set(cmd.index("(%{}) and polymer.protein".format(self.scope)))
        for obj in self.objects:
            state = self.result["object_states"][obj]
            model = cmd.get_model("(%{}) and ({})".format(self.scope, _model(obj)), state)
            ids = []
            for atom in model.atom:
                aid = "{}`{}".format(obj, atom.index)
                ids.append(aid)
                atoms.append(dict(id=aid, object=obj, index=atom.index, segi=atom.segi,
                                  chain=atom.chain, resi=atom.resi, resn=atom.resn,
                                  name=atom.name, elem=atom.symbol, alt=atom.alt,
                                  coord=atom.coord, occupancy=atom.q,
                                  is_protein=(obj, atom.index) in protein))
            bonds.extend((ids[bond.index[0]], ids[bond.index[1]], bond.order) for bond in model.bond)
        # Match explicit alternate selections for neighbouring target residues,
        # including static objects displayed alongside a trajectory state.
        from .bridge import _selection_snapshot, _static_objects
        present = {atom["id"] for atom in atoms}
        with ExitStack() as stack:
            static = _static_objects(self.result["state"])
            _, a = _selection_snapshot(self.result["selection_a"], self.result["state"], static, stack)
            _, b = _selection_snapshot(self.result["selection_b"], self.result["state"], static, stack)
        a, b = a & present, b & present
        focused_ids = {aid for entry in rows for side in ("a_ids", "b_ids") for aid in entry[side]}
        water = {entry["water_id"] for entry in rows if entry.get("water_id")}
        for atom in atoms:
            atom["water_scope_selected"] = atom["id"] in water
        accepted, graph = _prepare(atoms, bonds, a, b, [],
                                   self.result["parameters"]["occupancy_policy"], ())
        focused = {_reskey(self.result["atoms"][aid]) for aid in focused_ids | water}
        heavy = {aid: atom for aid, atom in accepted.items()
                 if atom["elem"] not in _H and atom["elem"] in _NB_ELEMENTS}
        seeds = [atom["coord"] for atom in heavy.values() if _reskey(atom) in focused]
        if not seeds:
            raise ValueError("当前接触的原子已失效，请重新分析。")
        near = set()
        nearby_atoms = set()
        radius2 = self.radius * self.radius
        for atom in heavy.values():
            residue = _reskey(atom)
            if residue in focused or atom["resn"] in _WATER:
                continue
            if any(sum((x-y)**2 for x, y in zip(atom["coord"], point)) <= radius2 for point in seeds):
                near.add(residue)
                nearby_atoms.add(atom["id"])
        # Complete the local covalent fragment, rather than every atom sharing
        # a residue identifier. Broken input residues can contain an oxygen at
        # the interface and their remaining atoms tens of Angstroms away.
        # Such remote fragments must not expand a local camera fit. Endpoint
        # residues, including the complete ligand, remain fully represented.
        connected = set(nearby_atoms)
        pending = list(nearby_atoms)
        while pending:
            aid = pending.pop()
            first = heavy[aid]
            for bid in graph[aid]:
                if bid in connected or bid not in heavy:
                    continue
                second = heavy[bid]
                if (_reskey(first) != _reskey(second)
                        or sum((x-y)**2 for x,y in zip(first["coord"],second["coord"])) > 9):
                    continue
                connected.add(bid)
                pending.append(bid)
        neighbours = {aid: heavy[aid] for aid in connected}
        bounds = [atom["coord"] for atom in heavy.values() if _reskey(atom) in focused]
        bounds.extend(atom["coord"] for atom in neighbours.values())
        graphics = [cgo.ALPHA, .64, cgo.COLOR, *_CONTEXT_COLOR]
        connected = set()
        for aid, atom in neighbours.items():
            for bid in graph[aid]:
                if bid <= aid or bid not in neighbours:
                    continue
                second = neighbours[bid]
                if _reskey(atom) != _reskey(second):
                    continue
                graphics.extend([cgo.CYLINDER, *atom["coord"], *second["coord"], .075,
                                 *_CONTEXT_COLOR, *_CONTEXT_COLOR])
                connected.update((aid, bid))
        for aid in neighbours.keys() - connected:
            graphics.extend([cgo.SPHERE, *neighbours[aid]["coord"], .11])
        graphics.extend([cgo.ALPHA, 1.0])
        return {"graphics": graphics, "bounds": bounds, "residue_count": len(near)}

    def update(self, row, radius=None, soften=None):
        """Build neighbour geometry and update the reversible background fade."""
        return self._update(row, radius, soften, geometry=True)

    def update_background(self, row=None, radius=None, soften=None):
        """Hold only background leases, without reading or searching neighbours.

        The endpoint-only focus display owns its geometry and camera bounds.
        ``radius`` remains accepted for CLI/API compatibility, but this path
        deliberately performs no spatial search or discarded CGO construction.
        """
        return self._update(row, radius, soften, geometry=False)

    def _update(self, row, radius, soften, geometry):
        self._assert_thread()
        if self.closed:
            raise ValueError("局部环境已经关闭。")
        if radius is not None:
            self.radius = _radius(radius)
        if soften is not None:
            self.soften = bool(soften)
        with _pause_undo():
            drawing = self._geometry(row) if geometry else {
                "graphics": [], "bounds": [], "residue_count": 0}
            try:
                live_objects = _scope_objects(self.scope)
                wanted = live_objects if self.soften else set()
                stale = self._leased - live_objects
                if stale:
                    _release(self.scope, stale, live_objects)
                    self._leased.difference_update(stale)
                to_release = self._leased - wanted
                if to_release:
                    _release(self.scope, to_release, live_objects)
                    self._leased.difference_update(to_release)
                to_acquire = [obj for obj in sorted(wanted)
                              if obj not in self._leased or obj not in _leases
                              or self.scope not in _leases[obj]["owners"]]
                if to_acquire:
                    _acquire(self.scope, to_acquire, live_objects, self._leased)
            except BaseException:
                self.close()
                raise
            self.bounds, self.residue_count = drawing["bounds"], drawing["residue_count"]
            return drawing

    def close(self):
        self._assert_thread()
        if self.closed:
            return
        first_error = None
        with _pause_undo():
            try:
                try:
                    _release(self.scope, self._leased, _scope_objects(self.scope))
                except Exception as error:
                    first_error = first_error or error
                self._leased.clear()
            finally:
                self.closed = True
                _active.pop(self.scope, None)
                if self.scope in cmd.get_names("selections"):
                    cmd.delete(self.scope)
        if first_error is not None:
            raise first_error

    def _assert_thread(self):
        if get_ident() != self._thread:
            raise RuntimeError("局部展示须在创建它的 PyMOL 线程中更新。")
