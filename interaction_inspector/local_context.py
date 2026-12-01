"""Reversible local environment for an inspected contact.

Only per-atom transparency settings are changed. Source atom representations,
colors, coordinates and labels stay intact, including selections based on
``rep sticks``. Neighbouring residues are drawn as separate CGO geometry.
"""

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
_CONTEXT_COLOR = (.58, .64, .69)


def _model(name):
    return 'model "{}"'.format(name.replace("\\", "\\\\").replace('"', '\\"'))


def private_selections():
    return set(_active)


def _live(scope):
    values = {}
    if scope not in cmd.get_names("selections"):
        return values
    def read(settings):
        return {i: settings[i] for i in _SOFTEN if i in settings}
    cmd.iterate("%"+scope,
                "values[(model,rank,segi,chain,resi,resn,name,alt)] = ((model,index),read(s))",
                space={"values": values, "read": read})
    return values


def _change(scope, changes):
    if not changes or scope not in cmd.get_names("selections"):
        return
    def apply(model, rank, segi, chain, resi, resn, name, alt, settings):
        for index, value in changes.get((model,rank,segi,chain,resi,resn,name,alt), {}).items():
            if value is None:
                if index in settings:
                    del settings[index]
            else:
                settings[index] = value
    cmd.alter("%"+scope, "apply(model,rank,segi,chain,resi,resn,name,alt,s)", space={"apply": apply})
    # Atom.s writes update unique settings but do not invalidate cached cartoon
    # (or surface/sphere) geometry. Rebuild only after an actual style change.
    cmd.rebuild("%"+scope, "everything")


def _release(scope, keys, live):
    changes = {}
    for key in keys:
        lease = _leases.get(key)
        if lease is None or scope not in lease["owners"]:
            continue
        lease["owners"].remove(scope)
        if lease["owners"]:
            continue
        _leases.pop(key)
        if key not in live:
            continue
        current = live[key][1]
        restore = {index: previous for index, (previous, applied) in lease["settings"].items()
                   if index in current and abs(current[index]-applied) < 1e-6}
        if restore:
            changes[key] = restore
    _change(scope, changes)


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
            live = _live(self.scope)
            wanted = set(live) if self.soften else set()
            _release(self.scope, self._leased-wanted, live)
            self._leased.intersection_update(wanted)
            try:
                alive = {scope: set(_live(scope)) for scope in _active}
                inherited = {obj: {index: cmd.get_setting_float(name, obj)
                                   for index, (name, _target) in _SOFTEN.items()}
                             for obj in self.objects if obj in cmd.get_names("objects")}
                changes = {}
                for key in wanted-self._leased:
                    lease = _leases.get(key)
                    if lease is not None and not any(key in alive.get(owner, ()) for owner in lease["owners"]):
                        _leases.pop(key)
                        lease = None
                    if lease is None:
                        lease = _leases[key] = {"owners": set(), "settings": {}}
                        current = live[key][1]
                        for index, (_name, target) in _SOFTEN.items():
                            old = current.get(index)
                            previous = inherited[key[0]][index] if old is None else old
                            applied = max(float(previous), target)
                            if abs(applied-previous) > 1e-6:
                                lease["settings"][index] = (old, applied)
                                changes.setdefault(key, {})[index] = applied
                    lease["owners"].add(self.scope)
                    self._leased.add(key)
                _change(self.scope, changes)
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
                    _release(self.scope, self._leased, _live(self.scope))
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
