"""Manage reversible native PyMOL sticks and one atom-anchored name per residue."""

from collections import Counter, defaultdict
from itertools import count
from math import radians, tan

from pymol import cmd, setting
from pymol.constants import repmasks

from .engine import _prepare, _reskey


_active = {}
_scope_serial = count(1)
_original_sticks = {}
_original_labels = {}
_anchor_styles = {}
_object_styles = {}
LABEL_MODES = ("auto", "all", "focus")
_LABEL_SIZE = 12

# Native label glyph size, font and depth testing are object-level settings.
# Position, text color, and background are valid per-atom settings.
_ATOM_STYLE = {setting.index_dict[name]: value for name, value in (
    ("label_color", 0), ("label_bg_transparency", 1.0),
    ("label_position", (0, 1.15, 1.5)),
)}
_OBJECT_STYLE = {"label_size": _LABEL_SIZE, "label_font_id": 7,
                 "label_outline_color": "black", "float_labels": 1}


def _indices(keys):
    groups = defaultdict(list)
    for obj, index in keys:
        groups[obj].append(str(index))
    parts = []
    for obj, indices in groups.items():
        quoted = obj.replace("\\", "\\\\").replace('"', '\\"')
        parts.append('(model "{}" and index {})'.format(quoted, "+".join(indices)))
    return " or ".join(parts) or "none"


def private_selections():
    return {scene.scope for scene in _active.values()}


def _camera():
    return (cmd.get_view(4), cmd.get_viewport(0), cmd.get_setting_float("field_of_view"),
            cmd.get_setting_int("orthoscopic"), cmd.get_setting_float("display_scale_factor"))


def _live(scope):
    # Atom rank survives sorting. The named selection follows the original
    # atoms, and becomes empty if the user replaces a structure of the same name.
    atoms = {}
    cmd.iterate(scope, "atoms[(model,rank,segi,chain,resi,resn,name,alt)] = "
                "((model,index), reps, label)", space={"atoms": atoms})
    return atoms


def _set_rep(rep, enabled, indices):
    if indices:
        (cmd.show if enabled else cmd.hide)(rep, _indices(indices))


def _label_objects(wanted, live):
    # Preserve the appearance of user-annotated structures. Only provide
    # defaults on objects without existing labels or explicit size/font.
    in_scene = {key[0] for key in live}
    for obj in set(_object_styles) - wanted:
        old = _object_styles.pop(obj)
        if obj in in_scene:
            for name, applied in old.items():
                if cmd.get(name, obj) == applied:
                    cmd.unset(name, obj)
    for obj in wanted - _object_styles.keys():
        explicit = {setting.name_dict.get(i) for i, _type, _value in (cmd.get_object_settings(obj) or [])}
        saved = _object_styles[obj] = {}
        if explicit.intersection(("label_size", "label_font_id")):
            continue
        quoted = obj.replace("\\", "\\\\").replace('"', '\\"')
        if cmd.count_atoms('(model "{}") and rep labels'.format(quoted)):
            continue
        for name, value in _OBJECT_STYLE.items():
            if name not in explicit:
                cmd.set(name, value, obj, quiet=1)
                saved[name] = cmd.get(name, obj)


def _label_anchors(add, remove):
    def change(obj, index, settings):
        tag = (obj, index)
        if tag in add:
            key, below = add[tag]
            recorded = _anchor_styles[key] = {}
            defined = set(settings)
            for name, value in _ATOM_STYLE.items():
                if name not in defined:
                    settings[name] = (0, -1.15, 1.5) if below and name == setting.index_dict["label_position"] else value
                    recorded[name] = settings[name]
        else:
            for name, applied in remove[tag].items():
                if name in set(settings) and settings[name] == applied:
                    del settings[name]
    if add or remove:
        cmd.alter(_indices(add.keys() | remove.keys()), "apply(model,index,s)", space={"apply": change})


def _sync(retiring=None):
    present = set(cmd.get_names("selections"))
    scopes = [s for s in _active.values() if s.scope in present]
    wanted, names = set(), {}
    lower_anchors = set()
    for s in scopes:
        wanted.update(s.sticks)
        names.update(s.labels)
        lower_anchors.update(s.lower_anchors)
    if retiring and retiring.scope in present:
        scopes.append(retiring)
    live = _live(" or ".join("%" + s.scope for s in scopes)) if scopes else {}
    show, hide, show_labels, hide_labels, rename = [], [], [], [], {}
    style_add, style_remove = {}, {}
    for key in set(_original_sticks) | wanted:
        atom = live.get(key)
        if key in wanted and atom:
            if key not in _original_sticks:
                was_on = bool(atom[1] & repmasks["sticks"])
                _original_sticks[key] = was_on
                if not was_on:
                    show.append(atom[0])
        elif not _original_sticks.pop(key, True) and atom:
            hide.append(atom[0])
    for key in set(_original_labels) | names.keys():
        atom = live.get(key)
        if key in names and atom:
            if key not in _original_labels:
                _original_labels[key] = (atom[2], bool(atom[1] & repmasks["labels"]), names[key])
                rename[atom[0]] = names[key]
                show_labels.append(atom[0])
                if not (atom[1] & repmasks["labels"]):
                    style_add[atom[0]] = (key, key in lower_anchors)
        else:
            old = _original_labels.pop(key, None)
            added_settings = _anchor_styles.pop(key, {})
            if atom and added_settings:
                style_remove[atom[0]] = added_settings
            if atom and old and atom[2] == old[2]:
                rename[atom[0]] = old[0]
                if not old[1]:
                    hide_labels.append(atom[0])
    _label_objects({key[0] for key in names if key in live}, live)
    _label_anchors(style_add, style_remove)
    _set_rep("sticks", True, show)
    _set_rep("sticks", False, hide)
    if rename:
        cmd.alter(_indices(rename), "label=names[(model,index)]", space={"names": rename})
    _set_rep("labels", True, show_labels)
    _set_rep("labels", False, hide_labels)


class ResidueScene:
    def __init__(self, result, atoms, selected_a, selected_b, nonzero, label_mode, *, update=True):
        self.group = result["name"]
        # The Qt host may still be retiring a selection from the previous run.
        # A reused result group must acquire a fresh atom-ownership selection.
        self.scope = cmd.get_unused_name("_ia_display_{}".format(next(_scope_serial)), alwaysnumber=0)
        self.rows = []
        self.row_indices = defaultdict(list)
        for i, row in enumerate(result["interactions"]):
            self.row_indices[row["type"]].append(i)
        self.visible = set(self.row_indices)
        self.overview_enabled = set(self.visible)
        self.focus_index = None
        self.focus_indices = None
        self.focus_annotations = False
        self.label_mode = label_mode
        self._overview_counts = None
        self._layout_view = self._pending_view = None
        self.sticks, self.labels = set(), {}
        self.members = defaultdict(set)
        self.anchors = {}
        self.lower_anchors = set()
        self.anchor_positions = {}
        self.roles = {}
        included = set()
        for row in result["interactions"]:
            ids = row["a_ids"] + row["b_ids"]
            if row.get("water_id"):
                ids = ids + [row["water_id"]]
            residues = set()
            for aid in ids:
                atom = result["atoms"][aid]
                residue = _reskey(atom)
                residues.add(residue)
                included.add(residue)
            self.rows.append((row["type"], residues))
        candidates = [a for a in atoms if _reskey(a) in included]
        keys = {a["id"] for a in candidates}
        # Use the same conformer/occupancy policy as the contact engine even
        # when its endpoints were only a small subset of the selected residue.
        accepted, _ = _prepare(candidates, [], keys & selected_a, keys & selected_b,
                               [], result["parameters"]["occupancy_policy"], nonzero)
        heavy = [a for a in accepted.values() if a["elem"] not in ("H", "D")]
        self.heavy_indices = {(a["object"], a["index"]) for a in heavy}
        cmd.select(self.scope, _indices(self.heavy_indices), enable=0)
        try:
            stable = {current[0]: key for key, current in _live("%" + self.scope).items()}
            spatial = defaultdict(list)
            for a in heavy:
                residue = _reskey(a)
                key = stable[(a["object"], a["index"])]
                self.members[residue].add(key)
                spatial[residue].append((a, key))
            captions = defaultdict(set)
            for residue in spatial:
                obj, segi, chain, resi, resn = residue
                caption = "{}{}{}".format(resn, resi, " (" + chain + ")" if chain else "")
                captions[caption].add(residue)
            for caption, residues in captions.items():
                for residue in residues:
                    coordinates = [a["coord"] for a, _key in spatial[residue]]
                    center = tuple(sum(axis) / len(coordinates) for axis in zip(*coordinates))
                    # Prefer protein CA; for a ligand choose an outer atom.
                    # Its anchor is independent of the contact and category.
                    def preference(item):
                        a, _key = item
                        distance2 = sum((x - y) ** 2 for x, y in zip(a["coord"], center))
                        return (a["is_protein"] and a["name"] == "CA", distance2, -a["index"])
                    anchor_atom, anchor = max(spatial[residue], key=preference)
                    role = ("B" if any(a["id"] in selected_b for a, _ in spatial[residue]) else
                            "A" if any(a["id"] in selected_a for a, _ in spatial[residue]) else "water")
                    self.roles[residue] = role
                    self.anchor_positions[residue] = anchor_atom["coord"]
                    if role == "B":
                        self.lower_anchors.add(anchor)
                    name = caption if len(residues) == 1 else "{}/{} {}".format(residue[0], residue[1], caption)
                    self.anchors[residue] = (anchor, name)
            # Prune orphaned ownership before a subsequently loaded structure
            # with the same identifiers acquires its own labels.
            if _original_sticks or _original_labels or _anchor_styles or _object_styles:
                _sync()
            _active[self.group] = self
            if update:
                self.update()
        except Exception:
            self.close()
            raise

    def update(self):
        selected = Counter()
        candidates = self.focus_indices
        if candidates is None:
            candidates = (self.focus_index,) if self.focus_index is not None else ()
        focused = []
        for index in candidates:
            kind, residues = self.rows[index]
            if kind in self.visible and index in self.row_indices[kind]:
                focused.append(index)
                selected.update(residues)
        focus = focused[0] if focused else None
        if focus is None:
            for kind in self.visible:
                for index in self.row_indices[kind]:
                    selected.update(self.rows[index][1])
        self.sticks = {atom for residue in selected for atom in self.members[residue]}
        names = selected.keys() & self.anchors.keys()
        if focus is not None and self.focus_annotations:
            # The independent focus geometry provides element-colored sticks
            # and camera-facing labels. Release only plugin-added native
            # representations; _sync preserves the user's original styles.
            self.sticks = set()
            names = set()
        self._overview_counts = self._pending_view = None
        if focus is None and self.label_mode == "focus":
            names = set()
        elif focus is None and self.label_mode == "auto" and len(names) > 6:
            self._overview_counts = {r: selected[r] for r in sorted(names)}
            self._layout_view = _camera()
            names = self._overview_labels(self._layout_view)
        self.labels = dict(self.anchors[r] for r in names)
        _sync()

    def refresh_overview_labels(self):
        if self._overview_counts is None:
            return
        view = _camera()
        if view == self._layout_view:
            self._pending_view = None
        elif view != self._pending_view:
            self._pending_view = view
        else:
            # Two matching samples mean rotation/zoom has stopped. Avoid any
            # writes to the scene when the same anchors still fit.
            labels = dict(self.anchors[r] for r in self._overview_labels(view))
            self._layout_view, self._pending_view = view, None
            if labels != self.labels:
                self.labels = labels
                _sync()

    def _overview_labels(self, camera):
        # Project residue anchors into the current camera. The generous caption
        # bounds allow for native font metrics and per-side label offsets.
        view, (width, height), fov, ortho, display_scale = camera
        focal = min(width, height) / (2 * tan(radians(max(1.0, min(179.0, fov))) / 2))
        font_px = _LABEL_SIZE * max(1.0, display_scale)
        boxes = {}
        for residue in self._overview_counts:
            delta = [p - o for p, o in zip(self.anchor_positions[residue], view[12:15])]
            x, y, z = (view[9+i] + sum(delta[j] * view[3*j+i] for j in range(3)) for i in range(3))
            if -z < max(0.001, view[15]) or -z > view[16]:
                continue
            scale = focal / max(0.001, -view[11] if ortho else -z)
            cx, cy = width / 2 + x * scale, height / 2 - y * scale
            cy += font_px if self.roles[residue] == "B" else -font_px
            rx = font_px * (.42 * len(self.anchors[residue][1]) + 1)
            ry = font_px * 1.2
            if rx <= cx <= width-rx and ry <= cy <= height-ry:
                boxes[residue] = (cx, cy, rx, ry)

        # The first anchor participates in the most contacts. Subsequent
        # choices cover both targets and favour well-separated captions.
        chosen = []
        roles = set()
        while boxes and len(chosen) < 4:
            best, best_score = None, None
            for residue, (x, y, rx, ry) in boxes.items():
                gap = min((max(abs(x-px)/(rx+prx), abs(y-py)/(ry+pry))
                           for _, (px, py, prx, pry) in chosen), default=1.)
                if gap < 1:
                    continue
                role = self.roles[residue]
                score = (role != "water", role not in roles, gap, self._overview_counts[residue])
                if best_score is None or score > best_score:
                    best, best_score = residue, score
            if best is None:
                break
            chosen.append((best, boxes.pop(best)))
            roles.add(self.roles[best])
        return {residue for residue, _ in chosen}

    def close(self):
        _active.pop(self.group, None)
        try:
            _sync(self)
        finally:
            if self.scope in cmd.get_names("selections"):
                cmd.delete(self.scope)
