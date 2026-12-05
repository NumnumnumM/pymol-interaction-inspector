"""Suggest readable export filenames from the original molecular objects."""

import hashlib
import json
import unicodedata


_MAX_STEM_UNITS = 150
_FORBIDDEN = frozenset('<>:"/\\|?*')
_DEVICES = frozenset(("CON", "PRN", "AUX", "NUL", "CONIN$", "CONOUT$")) | {
    prefix + digit for prefix in ("COM", "LPT") for digit in "123456789¹²³"
}


def _names(value):
    if isinstance(value, str):
        value = (value,)
    try:
        return sorted({name for name in value if isinstance(name, str) and name.strip()},
                      key=lambda name: (name.casefold(), name))
    except TypeError:
        return []


def _source_names(result):
    """Prefer explicit A/B ownership, including zero-row filtered snapshots."""
    targets = result.get("target_objects")
    if isinstance(targets, dict):
        names = _names(targets.get("A", ())) + _names(targets.get("B", ()))
        if names:
            return list(dict.fromkeys(names))

    atoms = result.get("atoms", {})
    rows = result.get("interactions", ())
    by_side = {"a": set(), "b": set()}
    for row in rows:
        for side in by_side:
            for atom_id in row.get(side + "_ids", ()):
                atom = atoms.get(atom_id, {})
                name = atom.get("object")
                if isinstance(name, str) and name.strip():
                    by_side[side].add(name)
    names = _names(by_side["a"]) + _names(by_side["b"])
    if names:
        return list(dict.fromkeys(names))

    # Older zero-contact records do not store target ownership. Use their
    # recorded molecular sources, excluding recognized plugin drawing names.
    # Selection expressions are deliberately never interpreted as filenames.
    excluded = set(result.get("scene_objects", {}).values()) | {result.get("name")}
    return [name for name in _names(result.get("object_states", ()))
            if name not in excluded and not name.startswith("_ia_")]


def _sanitize(name):
    name = "".join("_" if character in _FORBIDDEN or
                   unicodedata.category(character) in ("Cc", "Cf", "Cs") else character
                   for character in name)
    name = name.rstrip(" .")
    if not name:
        name = "structure"
    if name.split(".", 1)[0].rstrip(" ").upper() in _DEVICES:
        name = "_" + name
    return name


def _units(text):
    return len(text.encode("utf-16-le")) // 2


def _truncate(text, units):
    """Cut a Windows filename without splitting an astral Unicode character."""
    kept, used = [], 0
    for character in text:
        width = 2 if ord(character) > 0xffff else 1
        if used + width > units:
            break
        kept.append(character)
        used += width
    return "".join(kept)


def suggested_export_stem(result, filtered=False, stale=False, map_image=False):
    """Return a filename stem; the caller chooses and appends its extension.

    Sources follow target A then B, deduplicating a shared object. New records
    preserve that ownership in ``target_objects`` even if a filter has no rows.
    Valid ordinary object names are used unchanged. Unsafe names and long
    combinations get a deterministic hash, so sanitization cannot silently
    collapse different structures onto the same suggested filename.
    """
    names = _source_names(result)
    clean = [_sanitize(name) for name in names]
    stem = "__".join(clean) or "interactions"
    suffix = ("_stale" if stale else "") + ("_filtered" if filtered else "")
    suffix += "_interaction_map" if map_image else ""
    changed = any(original != safe for original, safe in zip(names, clean))
    if changed or _units(stem + suffix) > _MAX_STEM_UNITS:
        identity = json.dumps(names, ensure_ascii=False, separators=(",", ":"))
        digest = hashlib.sha256(identity.encode("utf-8", "surrogatepass")).hexdigest()[:10]
        budget = _MAX_STEM_UNITS - _units(suffix) - len(digest) - 1
        stem = _truncate(stem, budget).rstrip(" ._") or "structure"
        stem += "_" + digest
    return stem + suffix


_SCENE_TYPES = {
    "hbond": "HBOND", "hydrophobic": "HYDROPHOBIC", "salt_bridge": "SALT",
    "pi_stacking": "PISTACK", "cation_pi": "CATIONPI", "water_bridge": "WBRIDGE",
    "halogen_bond": "HALOGEN", "metal_coordination": "METAL",
}


def _residue_identity(atom):
    return tuple(str(atom.get(key) or "").strip()
                 for key in ("object", "segi", "chain", "resi", "resn"))


def _scene_pair(result, row):
    """Read endpoint identities from atoms, not potentially stale row labels."""
    atoms = result.get("atoms", {})
    return tuple(tuple(sorted({_residue_identity(atoms[atom_id])
                               for atom_id in row.get(side + "_ids", ())
                               if atom_id in atoms})) for side in ("a", "b"))


def _scene_residue_token(residue):
    _obj, _segi, chain, resi, resn = residue
    separator = "-" if resn[-1:].isdigit() and resi[:1].isdigit() else ""
    return (chain + "-" if chain else "") + resn + separator + resi


def _scene_row_identity(result, row):
    atoms = result.get("atoms", {})
    # Atom identity is used only in an ambiguity hash, never in the readable
    # residue name. This distinguishes two H bonds between the same residues.
    def atom_identity(atom_id):
        atom = atoms.get(atom_id, {})
        return (str(atom_id),) + _residue_identity(atom) + tuple(
            str(atom.get(key) or "") for key in ("name", "alt"))
    return {
        "type": str(row.get("type") or "contact"),
        "a": sorted(atom_identity(i) for i in row.get("a_ids", ())),
        "b": sorted(atom_identity(i) for i in row.get("b_ids", ())),
        "water": atom_identity(row["water_id"]) if row.get("water_id") else None,
        "hydrogen": str(row.get("hydrogen_id") or ""),
        "donor_side": str(row.get("donor_side") or ""),
        "status": str(row.get("status") or ""),
    }


def _bounded_scene_stem(names, description, identity, ambiguous=False):
    clean = [_sanitize(name) for name in names]
    source = "__".join(clean) or "interactions"
    safe_description = _sanitize(description)
    changed = clean != names or safe_description != description
    stem = source + "_" + safe_description
    if not (changed or ambiguous or _units(stem) > _MAX_STEM_UNITS):
        return stem
    encoded = json.dumps(identity, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(encoded.encode("utf-8", "surrogatepass")).hexdigest()[:10]
    budget = _MAX_STEM_UNITS - len(digest) - 1
    # Retain the informative contact suffix when a source object has a very
    # long name. Unusually long residue identities still retain a source and
    # a stable hash within the Windows filename limit.
    description_budget = budget - min(32, _units(source)) - 1
    safe_description = _truncate(safe_description, description_budget).rstrip(" ._")
    source = _truncate(source, budget - _units(safe_description) - 1).rstrip(" ._")
    return source + "_" + safe_description + "_" + digest


def suggested_scene_export_stem(result, indices=None, *, detail=False):
    """Suggest a readable filename for the current 3D overview or detail.

    Callers pass the live display's ``displayed_indices`` with ``detail=True``
    at Save time. ``None`` then means all rows; an empty subset is explicitly
    named ``contacts_0``. Overview names always end in ``overview``. A detail
    with one residue pair includes types, both residue names/numbers and any
    nonempty chains. Candidate H bonds use the same HBOND abbreviation.

    Ambiguous individual contacts and multi-pair selections receive a stable
    hash. Neither row order nor the caller's index order changes the name.
    The existing table/JSON/map filename helper remains independent.
    """
    names = _source_names(result)
    if not detail:
        return _bounded_scene_stem(names, "overview", {"sources": names, "view": "overview"})
    interactions = result.get("interactions", ())
    if indices is None:
        indices = range(len(interactions))
    selected = sorted({i for i in indices
                       if isinstance(i, int) and not isinstance(i, bool) and 0 <= i < len(interactions)})
    rows = [interactions[i] for i in selected]
    identities = [_scene_row_identity(result, row) for row in rows]
    identities.sort(key=lambda item: json.dumps(item, sort_keys=True))
    identity = {"sources": names, "view": "detail", "contacts": identities}
    pairs = {_scene_pair(result, row) for row in rows}
    pair = next(iter(pairs)) if len(pairs) == 1 else None
    complete = pair and all(len(side) == 1 and side[0][3] and side[0][4] for side in pair)
    if not complete:
        return _bounded_scene_stem(names, "contacts_{}".format(len(rows)), identity, ambiguous=bool(rows))
    kinds = sorted({str(row.get("type") or "contact") for row in rows})
    types = "+".join(_SCENE_TYPES.get(kind, kind.upper()) for kind in kinds)
    description = "{}_{}_{}".format(types, *(_scene_residue_token(side[0]) for side in pair))
    if len(rows) == 1 and rows[0].get("water_id"):
        water = result.get("atoms", {}).get(rows[0]["water_id"], {})
        residue = _residue_identity(water)
        if residue[3] and residue[4]:
            description += "_via-" + _scene_residue_token(residue)
    if len(rows) > 1:
        description += "_contacts{}".format(len(rows))
    # A readable residue pair can also occur in another object/segment, or a
    # selected single row can be one of several atom contacts of the same type.
    # Hash only when that omission would make two selectable details collide.
    visible_pair = tuple(_scene_residue_token(side[0]) for side in pair)
    peers = []
    for row in interactions:
        candidate = _scene_pair(result, row)
        if all(len(side) == 1 for side in candidate) and tuple(
                _scene_residue_token(side[0]) for side in candidate) == visible_pair and str(
                    row.get("type") or "contact") in kinds:
            if len(rows) == 1 and rows[0].get("water_id"):
                water = result.get("atoms", {}).get(row.get("water_id"), {})
                selected_water = result.get("atoms", {}).get(rows[0]["water_id"], {})
                if _scene_residue_token(_residue_identity(water)) != _scene_residue_token(
                        _residue_identity(selected_water)):
                    continue
            peers.append(row)
    ambiguous = len(peers) > len(rows)
    return _bounded_scene_stem(names, description, identity, ambiguous=ambiguous)
