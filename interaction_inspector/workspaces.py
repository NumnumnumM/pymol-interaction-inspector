"""Small workspace identities and reversible molecular visibility leases."""

try:
    from pymol import cmd as _PYMOL_CMD
except ImportError:
    _NATIVE_GET_NAMES = None
else:
    _NATIVE_GET_NAMES = getattr(_PYMOL_CMD, "get_names", None)


def source_objects(result):
    targets = result.get("target_objects", {})
    return set(result.get("object_states", {})) | {
        name for side in ("A", "B") for name in targets.get(side, ())}


def workspace_identity(result):
    """Reanalysing the same selected atoms updates that system's record."""
    structure = result.get("chemical_structure", {})
    return (int(result.get("state", 1)),
            tuple(sorted(structure.get("ids_a", ()))) or (result.get("selection_a", ""),),
            tuple(sorted(structure.get("ids_b", ()))) or (result.get("selection_b", ""),))


def workspace_title(result):
    targets = result.get("target_objects", {})
    names = list(dict.fromkeys(name for side in ("A", "B") for name in targets.get(side, ())))
    name = " + ".join(names) or result.get("name", "分析记录")
    structure = result.get("chemical_structure", {})
    atoms = structure.get("atoms", [])
    if isinstance(atoms, dict):
        atoms = list(atoms.values())
    selected = set(structure.get("ids_b", ()))
    residues = sorted({(a.get("resn", ""), a.get("resi", ""), a.get("chain", ""))
                       for a in atoms if a.get("id") in selected and not a.get("is_protein", False)
                       and a.get("resn", "").upper() not in {"HOH", "WAT", "SOL", "DOD", "H2O"}})
    if len(residues) == 1:
        resn, resi, chain = residues[0]
        name += " · {} {}{}".format(resn, resi, " ("+chain+")" if chain else "")
    else:
        selections = [set(structure.get("ids_"+side, ())) for side in ("a", "b")]
        chains = [sorted({a.get("chain") or "-" for a in atoms if a.get("id") in ids})
                  for ids in selections]
        if all(chains):
            name += " · {} ↔ {}".format("/".join(chains[0]), "/".join(chains[1]))
    if result.get("state", 1) != 1:
        name += " · 构象 {}".format(result["state"])
    return name


class SourceVisibility:
    """Touch only molecular objects explicitly used by workspace results.

    Original flags are restored only while they still match our last write,
    preserving subsequent manual user changes. Deleted objects are not recreated.
    """

    def __init__(self, command):
        self.cmd = command
        self.original = {}
        self.applied = {}

    def molecular_objects(self):
        get_by_type = getattr(self.cmd, "get_names_of_type", None)
        if (get_by_type is not None
                and _NATIVE_GET_NAMES is not None
                and getattr(self.cmd, "get_names", None) is _NATIVE_GET_NAMES):
            return set(get_by_type("object:molecule", public=0))
        return {name for name in self.cmd.get_names("objects")
                if self.cmd.get_type(name) == "object:molecule"}

    def enabled(self):
        return set(self.cmd.get_names("objects", enabled_only=1))

    def observe(self, result):
        present, enabled = self.molecular_objects(), self.enabled()
        for name in source_objects(result) & present:
            self.original.setdefault(name, name in enabled)

    def snapshot(self, result):
        present, enabled = self.molecular_objects(), self.enabled()
        self._learn_manual(enabled)
        return {name: name in enabled for name in source_objects(result) & present}

    def _learn_manual(self, enabled):
        for name, applied in self.applied.items():
            if name in self.original and (name in enabled) != applied:
                self.original[name] = name in enabled

    def forget(self, result):
        """Drop leases for stale/replaced sources without touching replacements."""
        for name in source_objects(result):
            self.original.pop(name, None)
            self.applied.pop(name, None)

    def activate(self, result, visibility=None):
        from .structure_guard import _pause_undo
        self.observe(result)
        wanted = source_objects(result)
        visibility = visibility or {name: True for name in wanted}
        present, enabled = self.molecular_objects(), self.enabled()
        self._learn_manual(enabled)
        with _pause_undo():
            for name in self.original.keys() & present:
                value = bool(visibility.get(name, True)) if name in wanted else False
                if (name in enabled) != value:
                    (self.cmd.enable if value else self.cmd.disable)(name)
                self.applied[name] = value

    def draft(self):
        """Make room for a newly loaded, unmanaged structure in a blank draft."""
        from .structure_guard import _pause_undo
        self._learn_manual(self.enabled())
        with _pause_undo():
            for name in self.original.keys() & self.molecular_objects():
                self.cmd.disable(name)
                self.applied[name] = False

    def restore(self):
        from .structure_guard import _pause_undo
        present, enabled = self.molecular_objects(), self.enabled()
        with _pause_undo():
            for name, original in self.original.items():
                if name in present and name in self.applied and (name in enabled) == self.applied[name]:
                    (self.cmd.enable if original else self.cmd.disable)(name)
        self.original.clear()
        self.applied.clear()
