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
