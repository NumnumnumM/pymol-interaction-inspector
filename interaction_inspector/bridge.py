"""Read PyMOL selections, run the analysis, and manage its scene objects."""

from collections import defaultdict
from copy import deepcopy
from contextlib import ExitStack
from functools import wraps
from math import ceil, isfinite, sqrt
import re

from pymol import cgo, cmd

from .engine import _WATER, analyze
from .report import referenced_atom_ids
from . import __version__
from .residue_scene import LABEL_MODES, ResidueScene, private_selections as _scene_selections
from .local_context import LocalContext, private_selections as _context_selections
from .focus_display import FocusDisplay


COLORS = {
    "hbond": (0.30, 0.79, 0.86),
    "hydrophobic": (0.92, 0.66, 0.30),
    "salt_bridge": (0.76, 0.54, 0.85),
    "pi_stacking": (0.345, 0.537, 0.847),
    "cation_pi": (0.769, 0.365, 0.471),
    "water_bridge": (0.196, 0.624, 0.522),
    "halogen_bond": (0.90, 0.45, 0.32),
    "metal_coordination": (0.58, 0.78, 0.28),
}
_RESULTS = {}
_FOCI = {}
_CLASH_CGO = {}
_COVALENT_CGO = {}
_SCENES = {}
_RESULTS_GUARDS = {}
_FOCUS_DISPLAYS = {}
_CONTEXTS = {}
_SUSPENDED = set()
_PRESENTATIONS = {}
DEFAULT_LINE_RADIUS = 0.08
MIN_LINE_RADIUS = 0.03
MAX_LINE_RADIUS = 0.20
_SNAPSHOT_SCALARS = frozenset((str, int, float, bool, type(None)))


class SourceChangedError(ValueError):
    """The detached input no longer matches the molecular scene."""


def display_selections():
    from .structure_guard import private_selections
    from .project_scene import private_copy_selections
    # A surface tool may not have been imported yet; avoid pulling its Qt
    # controls into every lightweight source read.
    from sys import modules
    surface = modules.get(__package__+".interface_area_dialog")
    surface_selections = surface.private_surface_selections() if surface is not None else set()
    stage = modules.get(__package__+".stage_controls")
    stage_selections = stage.private_stage_selections() if stage is not None else set()
    return (_scene_selections() | _context_selections() | private_selections()
            | private_copy_selections() | surface_selections | stage_selections)


def result_guard(result):
    """Return the live, main-thread-only source guard for this recorded run."""
    if result and _RESULTS.get(result.get("name")) is result:
        return _RESULTS_GUARDS.get(result["name"])
    return None


def is_suspended(result):
    """Whether a retained run has released its molecular presentation."""
    return bool(result and _RESULTS.get(result.get("name")) is result
                and result["name"] in _SUSPENDED)


def is_active(result):
    """Whether this recorded run currently owns a residue scene."""
    return bool(result and _RESULTS.get(result.get("name")) is result
                and result["name"] in _SCENES and result["name"] not in _SUSPENDED)


def _read_without_undo(function):
    """Keep analytical snapshots out of the user's native Undo history.

    PyMOL records temporary select/delete and even readonly iterate_state
    through its native undo layer. Only an enabled manager needs a local
    pause; disabled or already-paused modes remain untouched. UndoPauseCM
    restores the exact prior mode on success and failure.
    """
    @wraps(function)
    def read(*args, **kwargs):
        if cmd.undo_get_mode() in (cmd.UndoMode.Enable, cmd.UndoMode.Unpause):
            with cmd.UndoPauseCM():
                return function(*args, **kwargs)
        return function(*args, **kwargs)
    return read


def _atom_id(obj, index):
    return "{}`{}".format(obj, index)


def _model_selection(obj):
    return 'model "{}"'.format(obj.replace("\\", "\\\\").replace('"', '\\"'))


def _static_objects(state):
    if state <= 1:
        return ""
    return " or ".join(_model_selection(obj) for obj in cmd.get_object_list("(all)")
                       if cmd.count_states(_model_selection(obj)) == 1)


def _selection_snapshot(expression, state, static_objects, stack):
    if not str(expression).strip():
        raise ValueError("目标选择表达式不能为空。")
    name = cmd.get_unused_name("_ia_selection")
    stack.callback(cmd.delete, name)
    state_expression = str(expression)
    if state > 1:
        # PyMOL raises "invalid model" for an exact model clause if that
        # object has no coordinates in this state. Private all-state leases
        # keep its exact identity resolvable, allowing an empty state-specific
        # selection and the static fallback below. Never rely on bare object
        # selector registration, which may be absent after native commands.
        from .region_selection import rewrite_model_clauses
        objects, scopes = {}, {}
        for obj in cmd.get_object_list("(all)"):
            objects[_model_selection(obj).split(" ", 1)[1]] = obj
            single = "'" + obj.replace("\\", "\\\\").replace("'", "\\'") + "'"
            objects[single] = obj
            if not re.search(r"[\s()\"']", obj):
                objects[obj] = obj

        def lease(value):
            obj = objects.get(value)
            if obj is None:
                return None
            if obj not in scopes:
                scope = cmd.get_unused_name("_ia_model")
                stack.callback(cmd.delete, scope)
                cmd.select(scope, _model_selection(obj), enable=0, state=0)
                scopes[obj] = "%" + scope
            return scopes[obj]
        state_expression = rewrite_model_clauses(state_expression, lease)
    cmd.select(name, "({})".format(state_expression), enable=0, state=state)
    # A one-state object has no coordinates in state 2+, even when PyMOL is
    # displaying it alongside a trajectory. Evaluate its membership at state 1.
    if static_objects:
        static_name = cmd.get_unused_name("_ia_static")
        stack.callback(cmd.delete, static_name)
        cmd.select(static_name, "({}) and ({})".format(state_expression, static_objects),
                   enable=0, state=1)
        # merge=1 at state 1 discards state-2 members in discrete objects.
        # Combine the two snapshots in the all-state atom domain instead.
        cmd.select(name, "(%{} or %{})".format(name, static_name), enable=0, state=0)
    indices = cmd.index("%" + name)
    return name, {_atom_id(obj, index) for obj, index in indices}


@_read_without_undo
def selection_counts(selection_a, selection_b, state=None):
    """Return counts for the same state-specific selections used by analysis."""
    state = int(state or cmd.get_state())
    static = _static_objects(state)
    with ExitStack() as stack:
        _, a = _selection_snapshot(selection_a, state, static, stack)
        _, b = _selection_snapshot(selection_b, state, static, stack)
        return len(a), len(b), len(a & b)


@_read_without_undo
def resolve_analysis_targets(selection_a, selection_b, state=None, mode="auto"):
    """Preview exactly the same chain-region normalization used by analysis.

    No molecular attributes or user selections are changed. Exclusions use
    exact state-specific model/index members, including all selected A atoms
    in each B residue; the original B expression is never widened.
    """
    from .region_selection import resolve_membership
    requested = int(state or 0)
    if requested < 0:
        raise ValueError("state 必须是正整数或 0（当前状态）。")
    state = requested or int(cmd.get_state())
    selection_a, selection_b = str(selection_a), str(selection_b)
    static = _static_objects(state)
    with ExitStack() as stack:
        a, ids_a = _selection_snapshot(selection_a, state, static, stack)
        b, ids_b = _selection_snapshot(selection_b, state, static, stack)
        records = []
        cmd.iterate("(%{} or %{})".format(a, b),
                    "records.append((model,index,segi,chain,resi,resn))",
                    space={"records": records})
        atoms = {_atom_id(obj, index): dict(object=obj, index=index, segi=segi,
                                            chain=chain, resi=resi, resn=resn)
                 for obj, index, segi, chain, resi, resn in records}
        effective_a, resolution = resolve_membership(atoms, ids_a, ids_b, mode)
        effective = selection_a
        if resolution["active"]:
            by_object = defaultdict(list)
            for aid in sorted(ids_a - effective_a):
                atom = atoms[aid]
                by_object[atom["object"]].append(atom["index"])
            excluded = " or ".join("({} and index {})".format(
                _model_selection(obj), "+".join(str(index) for index in sorted(indices)))
                for obj, indices in sorted(by_object.items()))
            effective = "({}) and not ({})".format(selection_a, excluded)
    resolution.update(selection_a=effective, selection_b=selection_b,
                      requested_selection_a=selection_a, requested_selection_b=selection_b,
                      state=state)
    return resolution


@_read_without_undo
def _read_structure(selection_a, selection_b, state, water_selection=None, allow_overlap=False):
    atoms, bonds, object_states = [], [], {}
    nonzero_scopes = set()
    if state > cmd.count_states("all"):
        raise ValueError("当前场景没有状态 {}。".format(state))
    static = _static_objects(state)
    with ExitStack() as stack:
        a, ids_a = _selection_snapshot(selection_a, state, static, stack)
        b, ids_b = _selection_snapshot(selection_b, state, static, stack)
        if not ids_a or not ids_b:
            raise ValueError("至少一个目标在指定状态中没有原子坐标。")
        targets = "(%{} or %{})".format(a, b)
        objects = cmd.get_object_list(targets)
        selected_water_atoms = set()
        if water_selection:
            water_snapshot, selected_water_atoms = _selection_snapshot(water_selection, state, static, stack)
            water_source = "%" + water_snapshot
        else:
            water_source = " or ".join(_model_selection(obj) for obj in objects)
        water_context = "(byres (({}) and resn {}))".format(water_source, "+".join(sorted(_WATER)))
        waters = set(cmd.index(water_context))
        # Classify with complete residues and bonded neighbors, even when the
        # user selected just a side-chain atom. Only the original targets count.
        residues = "(byres {})".format(targets)
        context = "({0} or (neighbor {0}) or {1})".format(residues, water_context)
        context_name = cmd.get_unused_name("_ia_context")
        stack.callback(cmd.delete, context_name)
        # All queries use the same atom-domain context. Resolving byres and
        # bonded neighbors once avoids reparsing it for every classification
        # and per-object model read; state 0 retains discrete/static members.
        cmd.select(context_name, context, enable=0, state=0)
        context = "%" + context_name
        donors = set(cmd.index("{} and donors".format(context)))
        acceptors = set(cmd.index("{} and acceptors".format(context)))
        protein = set(cmd.index("{} and polymer.protein".format(context)))
        for obj in cmd.get_object_list(context):
            count = cmd.count_states(_model_selection(obj))
            effective_state = 1 if count == 1 else state
            if effective_state > count:
                raise ValueError("对象 {} 没有状态 {}。".format(obj, state))
            object_states[obj] = effective_state
            model = cmd.get_model("({}) and {}".format(_model_selection(obj), context),
                                  effective_state)
            if any(atom.q == 0 for atom in model.atom):
                # Query the entire object at this state, even for an atom-only
                # input selection. One observed atom disqualifies its scope.
                space = {"scopes": nonzero_scopes}
                cmd.iterate_state(effective_state, _model_selection(obj),
                                  "scopes.add((model,)) if q != 0 else None", space=space)
                cmd.iterate_state(effective_state, _model_selection(obj) + " and polymer.protein",
                                  "scopes.add((model, segi.strip(), chain.strip())) if q != 0 else None", space=space)
            local_ids = []
            for atom in model.atom:
                key = (obj, atom.index)
                aid = _atom_id(*key)
                local_ids.append(aid)
                atoms.append({
                    "id": aid, "object": obj, "index": atom.index,
                    "segi": atom.segi, "chain": atom.chain, "resi": atom.resi,
                    "resn": atom.resn, "name": atom.name, "elem": atom.symbol,
                    "alt": atom.alt, "coord": list(atom.coord),
                    "formal_charge": atom.formal_charge, "occupancy": atom.q,
                    "is_protein": key in protein, "bridge_water": key in waters,
                    "water_scope_selected": key in waters and aid in selected_water_atoms,
                    "donor": key in donors, "acceptor": key in acceptors,
                })
            for bond in model.bond:
                first, second = bond.index
                bonds.append((local_ids[first], local_ids[second], bond.order))

    present = {atom["id"] for atom in atoms}
    ids_a.intersection_update(present)
    ids_b.intersection_update(present)
    if not ids_a or not ids_b:
        raise ValueError("至少一个目标在指定状态中没有原子坐标。")
    if ids_a.intersection(ids_b) and not allow_overlap:
        raise ValueError("A 与 B 包含相同原子，请选择互不重叠的两个目标。")
    return atoms, bonds, ids_a, ids_b, object_states, nonzero_scopes


def _unused_group(name):
    if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", str(name)):
        raise ValueError("结果组名可使用英文字母、数字和下划线，首位不能是数字。")
    group = cmd.get_unused_name(name, alwaysnumber=0)
    serial = 1
    while group in _RESULTS:
        group = cmd.get_unused_name("{}_{}".format(name, serial), alwaysnumber=0)
        serial += 1
    return group


def _dashes(graphics, start, end, candidate, radius, color):
    delta = [b - a for a, b in zip(start, end)]
    length = sqrt(sum(d * d for d in delta))
    if length <= 0.0001:
        return
    segments = max(1, ceil(length / (0.29 if candidate else 0.42)))
    width = 0.40 if candidate else 0.64
    for i in range(segments):
        left = (i + (1 - width) / 2) / segments
        right = (i + (1 + width) / 2) / segments
        graphics.extend([cgo.CYLINDER, *(a + d * left for a, d in zip(start, delta)),
                         *(a + d * right for a, d in zip(start, delta)), radius, *color, *color])


def _drop_scene(group, objects):
    existing = set(cmd.get_names("all"))
    for child in objects.values():
        if child in existing and cmd.get_type(child) == "object:cgo":
            cmd.delete(child)
    if group in existing and cmd.get_type(group) == "object:group":
        # Preserve any user-owned object the user added to the result group.
        cmd.group(group, action="excise")


def _draw_category(result, kind, rows, child, radius):
    color = COLORS[kind]
    data, markers = [], set()
    for row in rows:
        start, end = row["a_point"], row["b_point"]
        if kind == "water_bridge":
            center = row["water_point"]
            for side, endpoint in (("leg_a", start), ("leg_b", end)):
                candidate = row["geometry"][side]["status"] == "candidate"
                _dashes(data, endpoint, center, candidate, radius, color)
            markers.add(tuple(center))
        else:
            _dashes(data, start, end, row["status"] == "candidate", radius, color)
            if kind in ("pi_stacking", "cation_pi", "metal_coordination"):
                markers.update((tuple(start), tuple(end)))
    if markers:
        data.extend([cgo.COLOR, *color])
        for center in sorted(markers):
            data.extend([cgo.SPHERE, *center, 0.18 if kind == "water_bridge" else 0.13])
    cmd.load_cgo(data or [cgo.STOP], child, state=result["state"], zoom=0)
    cmd.set("static_singletons", 0, child, quiet=1)


def _draw(result, radius):
    group = result["name"]
    objects = result["scene_objects"]
    try:
        cmd.group(group)
        for kind in COLORS:
            rows = [r for r in result["interactions"] if r["type"] == kind]
            if not rows:
                continue
            child = cmd.get_unused_name("{}_{}".format(group, kind), alwaysnumber=0)
            objects[kind] = child
            _draw_category(result, kind, rows, child, radius)
            cmd.group(group, child)
    except Exception:
        _drop_scene(group, objects)
        raise


def _line_radius(value):
    value = float(value)
    if not isfinite(value) or not MIN_LINE_RADIUS <= value <= MAX_LINE_RADIUS:
        raise ValueError("线半径须在 {:.2f} 至 {:.2f} Å 之间。".format(MIN_LINE_RADIUS, MAX_LINE_RADIUS))
    return value


@_read_without_undo
def set_row_filter(result, indices):
    """Restrict overview geometry to the residue and evidence filters."""
    group = result["name"]
    if _RESULTS.get(group) is not result:
        return
    rows = result["interactions"]
    by_kind = defaultdict(list)
    for i in indices:
        by_kind[rows[i]["type"]].append(i)
    if is_suspended(result):
        _PRESENTATIONS[group]["row_indices"] = dict(by_kind)
        return
    scene = _SCENES.get(group)
    if scene is None:
        return
    changed = [k for k in result["scene_objects"] if scene.row_indices[k] != by_kind[k]]
    if not changed:
        return
    existing = set(cmd.get_names("objects"))
    enabled = set(cmd.get_names("objects", enabled_only=1))
    for kind in changed:
        child = result["scene_objects"][kind]
        if child in existing and cmd.get_type(child) == "object:cgo":
            if group not in _FOCI and scene.row_indices[kind]:
                (scene.overview_enabled.add if child in enabled else scene.overview_enabled.discard)(kind)
            _draw_category(result, kind, (rows[i] for i in by_kind[kind]), child, scene.radius)
            show = group not in _FOCI and kind in scene.overview_enabled and by_kind[kind]
            (cmd.enable if show else cmd.disable)(child)
        scene.row_indices[kind] = by_kind[kind]
    display = _FOCUS_DISPLAYS.get(group)
    if display is not None:
        display.set_row_filter(i for members in by_kind.values() for i in members)
    scene.update()


@_read_without_undo
def set_line_width(result, radius):
    """Change the cylindrical dash radius (Å) without changing the measured contacts."""
    radius = _line_radius(radius)
    group = result["name"]
    if _RESULTS.get(group) is not result:
        return
    if is_suspended(result):
        _PRESENTATIONS[group]["radius"] = radius
        return
    scene = _SCENES.get(group)
    if scene is None:
        return
    if radius == scene.radius:
        return
    for kind, child in result["scene_objects"].items():
        if child not in cmd.get_names("objects") or cmd.get_type(child) != "object:cgo":
            continue
        if not scene.row_indices[kind]:
            continue
        was_enabled = child in cmd.get_names("objects", enabled_only=1)
        rows = (result["interactions"][i] for i in scene.row_indices[kind])
        _draw_category(result, kind, rows, child, radius)
        if not was_enabled or kind not in scene.visible or group in _FOCI:
            cmd.disable(child)
    active = _FOCI.get(group)
    if active and active[2] in cmd.get_names("objects") and cmd.get_type(active[2]) == "object:measurement":
        cmd.set("dash_radius", radius * 1.3, active[2], quiet=1)
    if group in _FOCUS_DISPLAYS:
        _FOCUS_DISPLAYS[group].set_radius(radius)
    scene.radius = radius


def _label_mode(mode):
    if mode not in LABEL_MODES:
        raise ValueError("总览残基标签模式须为 auto、all 或 focus。")
    return mode


@_read_without_undo
def set_label_mode(result, mode):
    """Change overview residue names while retaining active contact details."""
    mode = _label_mode(mode)
    if _RESULTS.get(result["name"]) is result:
        if is_suspended(result):
            _PRESENTATIONS[result["name"]]["label_mode"] = mode
            return
        scene = _SCENES.get(result["name"])
        if scene is None:
            return
        scene.label_mode = mode
        scene.update()


@_read_without_undo
def refresh_overview_labels(result):
    if is_active(result):
        _SCENES[result["name"]].refresh_overview_labels()
        display = _FOCUS_DISPLAYS.get(result["name"])
        if display is not None:
            display.refresh()


@_read_without_undo
def refresh_focus_labels(result):
    """Synchronize only contact captions with the rendered camera."""
    if is_active(result):
        display = _FOCUS_DISPLAYS.get(result["name"])
        if display is not None:
            return display.refresh()
    return False


def prepare_analysis(selection_a, selection_b, settings=None, state=None, name="ia_result",
                     water_selection=None, line_width=DEFAULT_LINE_RADIUS, label_mode="auto",
                     overlap_mode="auto"):
    """Read one detached input snapshot on the PyMOL caller thread."""
    from .structure_guard import capture_signature
    radius = _line_radius(line_width)
    label_mode = _label_mode(label_mode)
    requested = int(state or 0)
    if requested < 0:
        raise ValueError("state 必须是正整数或 0（当前状态）。")
    state = requested or int(cmd.get_state())
    if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", str(name)):
        raise ValueError("结果组名可使用英文字母、数字和下划线，首位不能是数字。")
    water_selection = str(water_selection or "").strip() or None
    resolution = resolve_analysis_targets(selection_a, selection_b, state, overlap_mode)
    selection_a, selection_b = resolution["selection_a"], resolution["selection_b"]
    atoms, bonds, ids_a, ids_b, object_states, nonzero_scopes = _read_structure(
        selection_a, selection_b, state, water_selection)
    prepared = dict(atoms=atoms, bonds=bonds, ids_a=ids_a, ids_b=ids_b,
                    settings=dict(settings or {}), nonzero_scopes=nonzero_scopes,
                    selection_a=selection_a, selection_b=selection_b,
                    requested_selection_a=resolution["requested_selection_a"],
                    requested_selection_b=resolution["requested_selection_b"],
                    selection_resolution=resolution, overlap_mode=resolution["mode"],
                    water_selection=water_selection, state=state, name_base=name,
                    object_states=object_states, radius=radius, label_mode=label_mode,
                    finalized=False)
    # Guard the requested chain as well as B. An atom added to an excluded
    # residue, or an edit outside the effective remainder, changes the source
    # of the normalization and must invalidate its historical measurements.
    prepared["source_guard"] = capture_signature(
        resolution["requested_selection_a"], resolution["requested_selection_b"], state,
        water_selection, structure=None if resolution["active"] else prepared,
        allow_overlap=resolution["active"])
    return prepared


def compute_analysis(prepared, progress=None, cancel=None):
    """Compute without touching PyMOL, Qt, source guards or mutable scene state."""
    return analyze(prepared["atoms"], prepared["bonds"], prepared["ids_a"], prepared["ids_b"],
                   prepared["settings"], prepared["nonzero_scopes"], progress=progress, cancel=cancel)


def discard_analysis(prepared):
    """Release an uncommitted input guard; call on its capturing thread."""
    if prepared and not prepared.get("finalized"):
        guard = prepared.get("source_guard")
        if guard is not None:
            guard.close()


def _copy_chemical_atoms(atoms):
    """Detach native flat records; preserve deepcopy for richer callers.

    Native reads contain plain dicts, scalar metadata and independent lists
    of scalar coordinates. Copying just those mutable containers avoids a
    recursive dispatch for every scalar. Shared records/coordinates, custom
    mappings, nested metadata and non-native containers retain deepcopy's
    alias and subclass semantics.
    """
    if type(atoms) is not list:
        return deepcopy(atoms)
    seen, copied = set(), []
    for atom in atoms:
        if type(atom) is not dict or id(atom) in seen:
            return deepcopy(atoms)
        seen.add(id(atom))
        coord = atom.get("coord")
        if type(coord) not in (list, tuple) or id(coord) in seen:
            return deepcopy(atoms)
        seen.add(id(coord))
        if not all(type(key) is str and (key == "coord" or type(value) in _SNAPSHOT_SCALARS)
                   for key, value in atom.items()):
            return deepcopy(atoms)
        if not all(type(value) in _SNAPSHOT_SCALARS for value in coord):
            return deepcopy(atoms)
        record = atom.copy()
        record["coord"] = list(coord) if type(coord) is list else coord
        copied.append(record)
    return copied


def finalize_analysis(prepared, result):
    """Validate and publish a completed computation on the PyMOL caller thread."""
    from .structure_guard import check_signature
    if prepared.get("finalized"):
        raise ValueError("这次分析已经发布，不能重复提交。")
    guard = prepared["source_guard"]
    unchanged, reason = check_signature(guard)
    if not unchanged:
        discard_analysis(prepared)
        raise SourceChangedError(reason or "结构已变化，请重新分析。")
    group = _unused_group(prepared["name_base"])
    atoms, ids_a, ids_b = (prepared[k] for k in ("atoms", "ids_a", "ids_b"))
    involved = referenced_atom_ids(result["interactions"])
    result.update({
        "schema_version": 2, "plugin_version": __version__, "rules_version": "1.1.0",
        "selection_a": prepared["selection_a"], "selection_b": prepared["selection_b"],
        "requested_selection_a": prepared["requested_selection_a"],
        "requested_selection_b": prepared["requested_selection_b"],
        "selection_resolution": deepcopy(prepared["selection_resolution"]),
        "overlap_mode": prepared["overlap_mode"],
        "target_objects": {side: sorted({atom["object"] for atom in atoms if atom["id"] in selected})
                           for side, selected in (("A", ids_a), ("B", ids_b))},
        "water_selection": prepared["water_selection"],
        "state": prepared["state"], "object_states": prepared["object_states"], "name": group,
        "atoms": {a["id"]: a for a in atoms if a["id"] in involved},
        # Retain the complete detached residue/bond context, including atoms
        # that are not contact endpoints. 2D diagrams and batch exports must
        # never infer missing chemistry from the live, potentially edited scene.
        "chemical_structure": {
            "atoms": _copy_chemical_atoms(atoms),
            "bonds": [list(bond) for bond in prepared["bonds"]],
            "ids_a": sorted(ids_a), "ids_b": sorted(ids_b),
            "nonzero_scopes": [list(scope) for scope in sorted(prepared["nonzero_scopes"])],
        },
        "scene_objects": {},
        "source_validation": {"status": "current", "signature": guard.digest},
    })
    try:
        _draw(result, prepared["radius"])
        scene = ResidueScene(result, atoms, ids_a, ids_b, prepared["nonzero_scopes"],
                             prepared["label_mode"])
    except Exception:
        _drop_scene(group, result["scene_objects"])
        discard_analysis(prepared)
        raise
    scene.radius = prepared["radius"]
    _SCENES[group] = scene
    _RESULTS[group] = result
    _RESULTS_GUARDS[group] = guard
    _PRESENTATIONS[group] = _capture_presentation(result, scene)
    prepared["finalized"] = True
    return result


def publish_analysis(prepared, result, *, radius=None, label_mode=None,
                     focus_mode=None, focus_radius=5.0, lock_camera=False, atom_labels=True):
    """Apply display preferences, finalize a prepared computation, and configure focus."""
    if radius is not None:
        radius = _line_radius(radius)
    if label_mode is not None:
        label_mode = _label_mode(label_mode)
    if focus_mode is not None:
        if focus_mode not in ("local", "contact"):
            raise ValueError("局部展示模式须为 local 或 contact。")
        focus_radius = float(focus_radius)
        if not isfinite(focus_radius) or not 3.0 <= focus_radius <= 10.0:
            raise ValueError("局部环境半径须在 3–10 Å 之间。")
    if radius is not None:
        prepared["radius"] = radius
    if label_mode is not None:
        prepared["label_mode"] = label_mode
    published = finalize_analysis(prepared, result)
    if focus_mode is not None:
        try:
            configure_focus(published, mode=focus_mode, radius=focus_radius,
                            lock_camera=lock_camera, atom_labels=atom_labels, refresh=False)
        except BaseException:
            clear_result(published)
            raise
    return published


def run_analysis(selection_a, selection_b, settings=None, state=None, name="ia_result",
                 water_selection=None, line_width=DEFAULT_LINE_RADIUS, label_mode="auto",
                 overlap_mode="auto"):
    """Synchronous CLI-compatible prepare, compute and publish pipeline."""
    prepared = prepare_analysis(selection_a, selection_b, settings, state, name,
                                water_selection, line_width, label_mode, overlap_mode)
    try:
        return finalize_analysis(prepared, compute_analysis(prepared))
    except BaseException:
        discard_analysis(prepared)
        raise


@_read_without_undo
def set_visible(result, kind, visible):
    """Toggle a category in the live result group."""
    group = result["name"]
    if kind not in COLORS:
        raise ValueError("未知的相互作用类型：{}".format(kind))
    if _RESULTS.get(result["name"]) is not result:
        return
    if is_suspended(result):
        presentation = _PRESENTATIONS[group]
        for key in ("visible", "overview_enabled"):
            (presentation[key].add if visible else presentation[key].discard)(kind)
        return
    child = result["scene_objects"].get(kind)
    active = _FOCI.get(result["name"])
    scene = _SCENES.get(group)
    if scene is None:
        return
    names = [] if active or not scene.row_indices.get(kind) else [(child, "object:cgo")]
    display = _FOCUS_DISPLAYS.get(group)
    if active and active[0] == kind and display is None:
        names.extend(((active[1], "object:cgo"), (active[2], "object:measurement")))
    existing = set(cmd.get_names("objects"))
    for scene_object, expected_type in names:
        if scene_object in existing and cmd.get_type(scene_object) == expected_type:
            (cmd.enable if visible else cmd.disable)(scene_object)
    (scene.visible.add if visible else scene.visible.discard)(kind)
    (scene.overview_enabled.add if visible else scene.overview_enabled.discard)(kind)
    if display is not None:
        display.set_kinds(scene.visible)
    scene.update()


def _close_focus(group):
    """Release focus geometry and background leases even after source removal."""
    for store in (_CLASH_CGO, _COVALENT_CGO):
        obj = store.pop(group, None)
        if obj and obj in cmd.get_names("objects"):
            try:
                cmd.delete(obj)
            except Exception:
                pass
    active = _FOCI.pop(group, None)
    display = _FOCUS_DISPLAYS.pop(group, None)
    context = _CONTEXTS.pop(group, None)
    error = None
    for item in (display, context):
        if item is not None:
            try:
                item.close()
            except Exception as exc:
                error = error or exc
    if display is None and active:
        try:
            _delete_focus(active[1], active[2])
        except Exception as exc:
            error = error or exc
    if error is not None:
        raise error


def _capture_presentation(result, scene):
    """Keep only presentation choices; focus/camera are restored by the host."""
    overview_enabled = set(scene.overview_enabled)
    if result["name"] not in _FOCI:
        enabled = set(cmd.get_names("objects", enabled_only=1))
        for kind, obj in result["scene_objects"].items():
            if scene.row_indices[kind]:
                (overview_enabled.add if obj in enabled else overview_enabled.discard)(kind)
    return {
        "radius": scene.radius,
        "label_mode": scene.label_mode,
        "visible": set(scene.visible),
        "overview_enabled": overview_enabled,
        "row_indices": {kind: list(indices) for kind, indices in scene.row_indices.items()},
        "focus_mode": getattr(scene, "focus_mode", "local"),
        "focus_radius": getattr(scene, "focus_radius", 5.0),
        "lock_camera": getattr(scene, "lock_camera", False),
        "atom_labels": getattr(scene, "atom_labels", True),
    }


@_read_without_undo
def suspend_result(result):
    """Release this run's graphics/styles while retaining its data and guard.

    Named source objects and their visibility belong to the caller. Keeping
    the original guard alive lets resume reject same-name structure reloads.
    """
    if not result or _RESULTS.get(result.get("name")) is not result or is_suspended(result):
        return False
    group = result["name"]
    scene = _SCENES.pop(group, None)
    if scene is not None:
        _PRESENTATIONS[group] = _capture_presentation(result, scene)
    _SUSPENDED.add(group)
    try:
        try:
            _close_focus(group)
        finally:
            if scene is not None:
                scene.close()
    finally:
        try:
            _drop_scene(group, result["scene_objects"])
        finally:
            # These names are free again. A later clear must never delete a
            # user object that has since acquired one of those names.
            result["scene_objects"] = {}
    return True


@_read_without_undo
def resume_result(result):
    """Validate the original source and rebuild a retained run's overview.

    A user may claim the old group name while this run is suspended. Build
    under a free name first and publish all registry changes together only
    after drawing and style acquisition have succeeded.
    """
    from .structure_guard import check_signature
    guard = result_guard(result)
    validation = result.get("source_validation", {}) if result else {}
    if guard is None:
        raise SourceChangedError("本次分析的结构来源记录已清除，请重新分析。")
    unchanged, reason = check_signature(guard)
    if validation.get("status") == "changed":
        unchanged, reason = False, validation.get("reason") or "结构已变化，请重新分析。"
    if not unchanged:
        result["source_validation"] = dict(validation, status="changed", reason=reason)
        raise SourceChangedError(reason or "结构已变化，请重新分析。")
    if is_active(result):
        return result
    old_group = result["name"]
    if not is_suspended(result):
        raise SourceChangedError("本次分析的三维结果记录已清除，请重新分析。")
    presentation = _PRESENTATIONS[old_group]
    group = old_group if old_group not in cmd.get_names("all") else _unused_group(old_group)
    staged = dict(result, name=group, scene_objects={})
    chemical = result["chemical_structure"]
    scene = None
    try:
        _draw(staged, presentation["radius"])
        scene = ResidueScene(staged, chemical["atoms"], set(chemical["ids_a"]),
                             set(chemical["ids_b"]),
                             {tuple(scope) for scope in chemical["nonzero_scopes"]},
                             presentation["label_mode"])
        for key in ("radius", "label_mode", "focus_mode", "focus_radius", "lock_camera", "atom_labels"):
            setattr(scene, key, presentation[key])
        scene.visible = set(presentation["visible"])
        scene.overview_enabled = set(presentation["overview_enabled"])
        scene.row_indices = defaultdict(list, {kind: list(indices)
                                               for kind, indices in presentation["row_indices"].items()})
        for kind, child in staged["scene_objects"].items():
            indices = scene.row_indices[kind]
            _draw_category(staged, kind, (result["interactions"][i] for i in indices), child, scene.radius)
            show = indices and kind in scene.visible and kind in scene.overview_enabled
            (cmd.enable if show else cmd.disable)(child)
        scene.update()
    except BaseException:
        try:
            if scene is not None:
                scene.close()
        finally:
            _drop_scene(group, staged["scene_objects"])
        raise
    if group != old_group:
        _RESULTS.pop(old_group)
        _RESULTS_GUARDS.pop(old_group)
        _PRESENTATIONS.pop(old_group)
    result["name"] = group
    result["scene_objects"] = staged["scene_objects"]
    _RESULTS[group] = result
    _RESULTS_GUARDS[group] = guard
    _PRESENTATIONS[group] = presentation
    _SCENES[group] = scene
    _SUSPENDED.discard(old_group)
    return result


@_read_without_undo
def clear_result(result, *, cleanup_project=True):
    """Remove this run's graphics and release the corresponding cached result."""
    if not result:
        return
    group = result["name"]
    if _RESULTS.get(group) is result:
        scene = _SCENES.pop(group, None)
        guard = _RESULTS_GUARDS.pop(group, None)
        try:
            try:
                _close_focus(group)
            finally:
                if scene is not None:
                    scene.close()
        finally:
            try:
                if group not in _SUSPENDED:
                    _drop_scene(group, result["scene_objects"])
            finally:
                _RESULTS.pop(group, None)
                _PRESENTATIONS.pop(group, None)
                _SUSPENDED.discard(group)
                if guard is not None:
                    guard.close()
    if cleanup_project and result.get("project_owned_objects"):
        from .project_scene import cleanup_copies
        cleanup_copies(result)


@_read_without_undo
def retire_stale_result(result):
    """Remove invalidated plugin graphics without burying the user's edit.

    This is automatic source-monitor cleanup, unlike an explicit user clear.
    The same scoped native Undo pause restores the user's original mode and
    preserves their existing molecular edit as the next undoable operation.
    """
    clear_result(result, cleanup_project=False)


@_read_without_undo
def clear_focus(result):
    """Remove the selected contact and restore the filtered residue overview."""
    group = result["name"]
    if _RESULTS.get(group) is not result:
        return
    if group in _FOCI or group in _CONTEXTS or group in _FOCUS_DISPLAYS:
        try:
            _close_focus(group)
        finally:
            scene = _SCENES.get(group)
            if scene is not None:
                scene.focus_index = None
                scene.focus_indices = None
                scene.focus_annotations = False
                scene.update()
                _overview_lines(result, True)


def _overview_lines(result, enabled):
    scene = _SCENES[result["name"]]
    existing = set(cmd.get_names("objects"))
    for kind, obj in result["scene_objects"].items():
        if obj in existing and cmd.get_type(obj) == "object:cgo":
            show = enabled and kind in scene.overview_enabled and scene.row_indices[kind]
            (cmd.enable if show else cmd.disable)(obj)


def _delete_focus(graphics, measurement):
    existing = set(cmd.get_names("objects"))
    for name, expected in ((graphics, "object:cgo"), (measurement, "object:measurement")):
        if name in existing and cmd.get_type(name) == expected:
            cmd.delete(name)


def focus_options(result):
    scene = _SCENES.get(result.get("name")) if result else None
    if is_suspended(result):
        presentation = _PRESENTATIONS[result["name"]]
        return {"mode": presentation["focus_mode"], "radius": presentation["focus_radius"],
                "lock_camera": presentation["lock_camera"], "atom_labels": presentation["atom_labels"]}
    return {"mode": getattr(scene, "focus_mode", "local"),
            "radius": getattr(scene, "focus_radius", 5.0),
            "lock_camera": getattr(scene, "lock_camera", False),
            "atom_labels": getattr(scene, "atom_labels", True)}


@_read_without_undo
def configure_focus(result, mode="local", radius=5.0, lock_camera=False, *, atom_labels=True, refresh=True):
    """Adjust presentation without changing the analytical input or camera."""
    if mode not in ("local", "contact"):
        raise ValueError("局部展示模式须为 local 或 contact。")
    radius = float(radius)
    if not isfinite(radius) or not 3.0 <= radius <= 10.0:
        raise ValueError("局部环境半径须在 3–10 Å 之间。")
    group = result["name"]
    if _RESULTS.get(group) is not result:
        return
    if is_suspended(result):
        _PRESENTATIONS[group].update(focus_mode=mode, focus_radius=radius,
                                     lock_camera=bool(lock_camera), atom_labels=bool(atom_labels))
        return
    scene = _SCENES.get(group)
    if scene is None:
        return
    previous = (getattr(scene, "focus_mode", "local"), getattr(scene, "focus_radius", 5.0),
                getattr(scene, "lock_camera", False), getattr(scene, "atom_labels", True))
    changed = (mode, radius, bool(atom_labels)) != (previous[0], previous[1], previous[3])
    scene.focus_mode, scene.focus_radius = mode, radius
    scene.lock_camera = bool(lock_camera)
    scene.atom_labels = bool(atom_labels)
    if changed and refresh and group in _FOCUS_DISPLAYS:
        try:
            display = _FOCUS_DISPLAYS[group]
            return focus(result, display.index, indices=display.indices, move_camera=False)
        except BaseException:
            scene.focus_mode, scene.focus_radius, scene.lock_camera, scene.atom_labels = previous
            raise


@_read_without_undo
def focus(result, index, *, indices=None, move_camera=True):
    """Inspect an element-colored contact and its reversible local environment."""
    group = result["name"]
    if _RESULTS.get(group) is not result or group not in cmd.get_names("group_objects"):
        raise ValueError("本次分析的三维结果组已清除，请重新分析。")
    scene = _SCENES[group]
    members = tuple(sorted(set(indices if indices is not None else (index,))))
    if not members or index not in members or any(i < 0 or i >= len(result["interactions"]) for i in members):
        raise ValueError("当前接触选择已失效，请重新选择记录。")
    row = result["interactions"][index]
    rows = [result["interactions"][i] for i in members]
    local = getattr(scene, "focus_mode", "local") == "local"
    previous_context = _CONTEXTS.get(group)
    context = previous_context if local and not getattr(previous_context, "closed", False) else None
    previous_display = _FOCUS_DISPLAYS.get(group)
    previous_focus = _FOCI.get(group)
    previous_scene = scene.focus_index, scene.focus_indices, scene.focus_annotations, set(scene.overview_enabled)
    previous_view, previous_state = cmd.get_view(), cmd.get_state()
    previous_context_data = ((context.radius, context.bounds, context.residue_count) if context else None)
    display = None
    try:
        if local and context is None:
            context = LocalContext(result, radius=getattr(scene, "focus_radius", 5.0))
        if context is not None:
            # Retain the reversible background fade. Neighbouring residues
            # no longer contribute sticks or expand the detailed camera fit.
            context.update_background(rows, radius=getattr(scene, "focus_radius", 5.0))
        display = FocusDisplay(result, index, scene, COLORS, indices=members)
        if previous_focus is None:
            enabled = set(cmd.get_names("objects", enabled_only=1))
            for kind, obj in result["scene_objects"].items():
                if scene.row_indices[kind]:
                    (scene.overview_enabled.add if obj in enabled else scene.overview_enabled.discard)(kind)
        scene.focus_index = index
        scene.focus_indices = members
        scene.focus_annotations = True
        scene.update()
        _overview_lines(result, False)
        display.set_visible(bool(display.displayed_indices))
        if result["state"] != cmd.get_state():
            cmd.set("state", result["state"])
        if move_camera and not getattr(scene, "lock_camera", False):
            # Fit only the complete endpoint residues (and the bridge water,
            # when present). Camera-facing annotations never affect bounds.
            cmd.zoom(display.geometry_name, buffer=2.5, complete=1, state=result["state"], animate=0)
        display.refresh(force=True)
    except BaseException:
        for item in (display, context if context is not previous_context else None):
            if item is not None:
                try:
                    item.close()
                except Exception:
                    pass
        if context is not None and previous_context_data is not None:
            context.radius, context.bounds, context.residue_count = previous_context_data
        scene.focus_index, scene.focus_indices, scene.focus_annotations, scene.overview_enabled = previous_scene
        try:
            scene.update()
            _overview_lines(result, previous_focus is None)
        finally:
            if cmd.get_state() != previous_state:
                cmd.set("state", previous_state)
            cmd.set_view(previous_view, animate=0)
        raise
    # Publish after all fallible drawing, native styling and camera operations.
    # Until this point, the previous display remains a usable rollback target.
    _FOCUS_DISPLAYS[group] = display
    _FOCI[group] = row["type"], display.geometry_name, display.measurement_name
    if context is not None:
        _CONTEXTS[group] = context
    else:
        _CONTEXTS.pop(group, None)
    cleanup_error = None
    for item in (previous_display, previous_context if previous_context is not context else None):
        if item is not None:
            try:
                item.close()
            except Exception as exc:
                cleanup_error = cleanup_error or exc
    if previous_display is None and previous_focus:
        try:
            _delete_focus(previous_focus[1], previous_focus[2])
        except Exception as exc:
            cleanup_error = cleanup_error or exc
    if cleanup_error is not None:
        # The new view is already committed. Let the caller keep its Return
        # action usable while reporting the cleanup problem separately.
        return "新的局部视图已显示，清理上次标注时遇到问题 · " + str(cleanup_error)


def inter_analyze(selection_a, selection_b, name="ia_result", state=0, output="",
                  hbond_distance=None, hbond_angle=None, hydrophobic_distance=None,
                  salt_distance=None, occupancy_policy="auto", ring_distance=None,
                  ring_angle=None, ring_offset=None, cation_pi_distance=None,
                  cation_pi_offset=None, water_distance=None, water_min_angle=None,
                  water_max_angle=None, halogen_distance=None, halogen_angle=None,
                  metal_distance=None, water_selection=None, line_width=DEFAULT_LINE_RADIUS,
                  label_mode="auto", overlap_mode="auto"):
    """inter_analyze selection_a, selection_b [, name [, state [, output]]]

    Cutoffs in angstroms or degrees: hbond_distance, hbond_angle, hydrophobic_distance,
    salt_distance, ring_distance, ring_angle, ring_offset, cation_pi_distance,
    cation_pi_offset, water_distance, water_min_angle, water_max_angle,
    halogen_distance, halogen_angle and metal_distance.
    water_selection: optional solvent selection; defaults to the target objects.
    occupancy_policy: auto (default) or strict.
    line_width: radius of the dashed interaction indicators in angstroms.
    label_mode: auto (compact overview), all or focus (only when inspecting a contact).
    overlap_mode: auto (exclude a contained region's residues from one chain) or strict.
    """
    options = {"hbond_distance": hbond_distance, "hbond_angle": hbond_angle,
               "hydrophobic_distance": hydrophobic_distance, "salt_distance": salt_distance,
               "ring_distance": ring_distance, "ring_angle": ring_angle, "ring_offset": ring_offset,
               "cation_pi_distance": cation_pi_distance, "cation_pi_offset": cation_pi_offset,
               "water_distance": water_distance, "water_min_angle": water_min_angle,
               "water_max_angle": water_max_angle, "halogen_distance": halogen_distance,
               "halogen_angle": halogen_angle, "metal_distance": metal_distance}
    settings = {key: float(value) for key, value in options.items()
                if value is not None and value != ""}
    settings["occupancy_policy"] = occupancy_policy
    result = run_analysis(selection_a, selection_b, settings=settings, state=state, name=name,
                          water_selection=water_selection, line_width=line_width,
                          label_mode=label_mode, overlap_mode=overlap_mode)
    print("{}: {} interactions (state {}).".format(result["name"],
          len(result["interactions"]), result["state"]))
    for warning in result["warnings"]:
        print("  {}".format(warning))
    if output:
        from .report import export_result
        export_result(result, output)
    return result["name"]


def inter_export(path, name="", csv_mode="concise"):
    """inter_export path [, result_group_name [, csv_mode]]

    CSV defaults to concise residue/atom names. Use csv_mode=detailed for the
    complete CSV including analytical parameters. JSON retains full data.
    """
    from .report import export_result
    from .structure_guard import check_signature
    if not name and _RESULTS:
        name = next(reversed(_RESULTS))
    if name not in _RESULTS:
        raise ValueError("找不到本次会话中的分析结果：{}".format(name))
    result = _RESULTS[name]
    guard = result_guard(result)
    validation = dict(result.get("source_validation") or {})
    if guard is not None:
        unchanged, reason = check_signature(guard)
        if not unchanged:
            validation.update(status="changed", reason=reason or "结构已变化，请重新分析。")
    elif validation.get("status") != "changed":
        # Imported/legacy records have no live identity guard. Preserve their
        # historical measurements without claiming validation against the scene.
        validation.update(status="unknown", reason="没有可用的实时结构来源校验。")
    if validation:
        result["source_validation"] = validation
    export_result(result, path, csv_mode=csv_mode)


@_read_without_undo
def focus_clash(result, clash, *, lock_camera=False):
    """Highlight a steric clash pair (< 1.5 Å) in 3D PyMOL with a reversible red CGO marker."""
    group = result["name"]
    if _RESULTS.get(group) is not result or is_suspended(result):
        return False
    prev = _CLASH_CGO.pop(group, None)
    if prev and prev in cmd.get_names("objects"):
        cmd.delete(prev)
    start = clash.get("a_point")
    end = clash.get("b_point")
    if not start or not end or len(start) != 3 or len(end) != 3:
        return False
    red = (0.95, 0.25, 0.25)
    data = []
    _dashes(data, start, end, False, 0.09, red)
    data.extend([cgo.COLOR, *red, cgo.SPHERE, *start, 0.24, cgo.SPHERE, *end, 0.24])
    name = cmd.get_unused_name("{}_clash".format(group), alwaysnumber=0)
    cmd.load_cgo(data, name, state=result["state"], zoom=0)
    cmd.set("static_singletons", 0, name, quiet=1)
    if group in cmd.get_names("group_objects"):
        cmd.group(group, name)
    _CLASH_CGO[group] = name
    if not lock_camera:
        cmd.zoom(name, buffer=4.5, animate=0.3)
    return True


@_read_without_undo
def focus_covalent_bond(result, bond, *, lock_camera=False):
    """Highlight a cross-selection covalent bond (e.g., covalent warhead / disulfide) in 3D PyMOL."""
    group = result["name"]
    if _RESULTS.get(group) is not result or is_suspended(result):
        return False
    prev = _COVALENT_CGO.pop(group, None)
    if prev and prev in cmd.get_names("objects"):
        cmd.delete(prev)
    start = bond.get("a_point")
    end = bond.get("b_point")
    if not start or not end or len(start) != 3 or len(end) != 3:
        return False
    gold = (0.98, 0.78, 0.22)
    data = [
        cgo.CYLINDER, *start, *end, 0.13, *gold, *gold,
        cgo.COLOR, *gold, cgo.SPHERE, *start, 0.26, cgo.SPHERE, *end, 0.26,
    ]
    name = cmd.get_unused_name("{}_covalent".format(group), alwaysnumber=0)
    cmd.load_cgo(data, name, state=result["state"], zoom=0)
    cmd.set("static_singletons", 0, name, quiet=1)
    if group in cmd.get_names("group_objects"):
        cmd.group(group, name)
    _COVALENT_CGO[group] = name
    if not lock_camera:
        cmd.zoom(name, buffer=5.0, animate=0.3)
    return True
