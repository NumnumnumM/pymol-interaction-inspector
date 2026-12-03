"""Replay saved analysis coordinates into new, explicitly owned PyMOL objects."""
from collections import defaultdict
from copy import deepcopy
import re

from pymol import cmd
from chempy import Atom, Bond
from chempy.models import Indexed

from . import bridge, __version__
from .projects import ProjectError, validate_result
from .structure_guard import _pause_undo, check_signature

_META = ("b", "ss", "vdw", "partial_charge", "text_type", "numeric_type", "hetatm", "flags", "formal_charge")
_COPY_LEASES = {}


def private_copy_selections():
    return {lease for lease, _count in _COPY_LEASES.values()}


def capture_atom_metadata(result):
    """Optional display/typing fields; never mix changed live data into a snapshot."""
    guard = bridge.result_guard(result)
    if guard is None or not check_signature(guard)[0]:
        return {}
    atoms = result["chemical_structure"]["atoms"]
    wanted = {a["id"] for a in atoms}
    metadata = {}
    with _pause_undo():
        for obj, state in result.get("object_states", {}).items():
            quoted = obj.replace("\\", "\\\\").replace('"', '\\"')
            for atom in cmd.get_model('model "'+quoted+'"', state).atom:
                aid = obj+"`"+str(atom.index)
                if aid in wanted:
                    metadata[aid] = {key: getattr(atom, key) for key in _META
                                     if isinstance(getattr(atom, key, None), (str, int, float, bool))}
    return metadata if check_signature(guard)[0] else {}


def remap_data(value, replacements):
    """Replace complete known identities, including occurrences, in one pass."""
    keys = sorted((key for key in replacements if key), key=lambda v: (-len(v), v))
    pattern = re.compile("|".join(re.escape(key) for key in keys)) if keys else None
    def walk(item):
        if isinstance(item, str):
            return pattern.sub(lambda match: replacements[match.group()], item) if pattern else item
        if isinstance(item, dict):
            return {walk(key): walk(val) for key, val in item.items()}
        if isinstance(item, (list, tuple)):
            return [walk(val) for val in item]
        return deepcopy(item)
    return walk(value)


def _residue(atom):
    return "/".join((atom["object"], atom.get("segi") or "-", atom.get("chain") or "-",
                     atom["resn"]+" "+atom["resi"]))


def _target_labels(saved):
    """Keep readable source identities instead of exposing replay index lists."""
    labels = saved.get("target_labels")
    if isinstance(labels, (list, tuple)) and len(labels) == 2 and all(isinstance(s, str) for s in labels):
        return list(labels)
    structure = saved["chemical_structure"]
    labels = []
    for side in ("a", "b"):
        ids = set(structure["ids_"+side])
        atoms = [atom for atom in structure["atoms"] if atom["id"] in ids]
        objects = sorted({atom["object"] for atom in atoms})
        residues = {(_residue(atom), atom["resn"], atom["resi"]) for atom in atoms}
        chains = sorted({atom.get("chain") or "空链" for atom in atoms})
        target = " / ".join((" + ".join(objects), "、".join(c+" 链" if c != "空链" else c for c in chains)))
        if len(residues) == 1:
            _, resn, resi = next(iter(residues))
            target += " / "+resn+" "+resi
        else:
            target += " · {} 残基".format(len(residues))
        labels.append(target)
    return labels


def restore_scene(saved, metadata=None):
    """Return (live result, identity remapping, owned copies), with rollback.

    The saved measured contacts are reused. Original structures are neither
    loaded from paths nor replaced. Each restored workspace gets coordinate
    copies at state 1; the original state and atom identity mapping are kept
    in explicit project provenance.
    """
    validate_result(saved)
    structure = saved["chemical_structure"]
    metadata = metadata or {}
    groups = defaultdict(list)
    for atom in structure["atoms"]:
        groups[atom["object"]].append(atom)
    object_map, atom_map, residue_map, owned = {}, {}, {}, []
    prepared, published = None, None
    try:
        with _pause_undo():
            for original, atoms in groups.items():
                suffix = re.sub(r"[^A-Za-z0-9_]", "_", original)[:36] or "structure"
                name = cmd.get_unused_name("ii_project_"+suffix, alwaysnumber=1)
                model, local = Indexed(), {}
                ordered = sorted(atoms, key=lambda a: (a["index"], a["id"]))
                for ordinal, source in enumerate(ordered, 1):
                    atom = Atom()
                    for field in _META:
                        if field in metadata.get(source["id"], {}):
                            setattr(atom, field, metadata[source["id"]][field])
                    for field in ("name", "resn", "resi", "segi", "chain", "alt"):
                        setattr(atom, field, str(source.get(field, "")))
                    atom.symbol = source["elem"]
                    atom.coord = list(source["coord"])
                    atom.q = float(source.get("occupancy", 1.))
                    atom.formal_charge = int(source.get("formal_charge", 0))
                    atom.hetatm = int(not source.get("is_protein", False))
                    atom.id = ordinal  # Unique replay token, independent of PDB serials.
                    local[source["id"]] = len(model.atom)
                    model.atom.append(atom)
                for first, second, order in structure["bonds"]:
                    if first in local and second in local:
                        bond = Bond()
                        bond.index = [local[first], local[second]]
                        bond.order = 4 if order == 1.5 else int(order)
                        model.bond.append(bond)
                cmd.load_model(model, name, state=1, zoom=0, quiet=1)
                owned.append(name)
                lease = cmd.get_unused_name("_ia_project_copy", alwaysnumber=1)
                cmd.select(lease, 'model "'+name+'"', enable=0)
                _COPY_LEASES[name] = (lease, len(ordered))
                object_map[original] = name
                indices = {}
                cmd.iterate('model "'+name+'"', 'project_indices[rank] = index', space={"project_indices": indices})
                if len(indices) != len(ordered) or set(indices) != set(range(len(ordered))):
                    raise ProjectError("无法核对项目副本中的原子对应关系。")
                for ordinal, atom in enumerate(ordered, 1):
                    atom_map[atom["id"]] = name+"`"+str(indices[ordinal-1])
                    copy = dict(atom, object=name)
                    residue_map[_residue(atom)] = _residue(copy)
                protein = 'model "'+name+'" and polymer.protein'
                cmd.hide("everything", 'model "'+name+'"')
                if cmd.count_atoms(protein):
                    cmd.show("cartoon", protein)
                    cmd.color("gray70", protein)
                cmd.show("sticks", 'model "'+name+'" and not polymer.protein and not solvent')

        replacement = {**residue_map, **atom_map}
        for atom in structure["atoms"]:
            old_chain = (atom["object"], atom.get("segi") or "", atom.get("chain") or "")
            new_chain = (object_map[atom["object"]], old_chain[1], old_chain[2])
            for side in ("A", "B"):
                replacement["peptide:{}:{}".format(side, repr(old_chain))] = "peptide:{}:{}".format(side, repr(new_chain))
        translated = remap_data(saved, replacement)
        def selection(ids):
            by_object = defaultdict(list)
            for aid in ids:
                obj, index = aid.rsplit("`", 1)
                by_object[obj].append(int(index))
            return " or ".join('(model "{}" and index {})'.format(obj, "+".join(map(str, sorted(indexes))))
                               for obj, indexes in sorted(by_object.items()))
        a = selection(translated["chemical_structure"]["ids_a"])
        b = selection(translated["chemical_structure"]["ids_b"])
        water_ids = [atom_map[a["id"]] for a in structure["atoms"]
                     if a.get("bridge_water") and a.get("water_scope_selected")]
        water = selection(water_ids) if saved.get("water_selection") and water_ids else None
        prepared = bridge.prepare_analysis(a, b, settings=saved["parameters"], state=1,
            name="ia_project", water_selection=water, overlap_mode=saved.get("overlap_mode", "auto"))
        # Saved chemistry is historical evidence; replaying coordinates does
        # not silently rerun or upgrade candidate hydrogen bonds.
        published = bridge.finalize_analysis(prepared, translated)
        published["target_labels"] = _target_labels(saved)
        for key in ("plugin_version", "rules_version"):
            published[key] = saved.get(key) or "unknown"
        old_atoms = {atom_map[a["id"]]: a for a in structure["atoms"]}
        type_changes = sum(any(a.get(key) != old_atoms[a["id"]].get(key)
                              for key in ("donor", "acceptor", "is_protein"))
                           for a in published["chemical_structure"]["atoms"] if a["id"] in old_atoms)
        published["project_origin"] = dict(original_name=saved.get("name"),
            original_state=saved["state"], original_selections=[saved.get("selection_a"), saved.get("selection_b")],
            object_map=object_map, atom_map=atom_map, typing_changes=type_changes,
            saved_plugin_version=saved.get("plugin_version"), saved_rules_version=saved.get("rules_version"),
            measured_contacts_reused=True)
        published["project_origin"]["restored_with_version"] = __version__
        published["project_owned_objects"] = list(owned)
        if type_changes:
            published["warnings"].append("项目副本有 {} 处 PyMOL 类型与保存时不同；当前显示已保存的测量结果，重新分析将使用副本的当前类型。".format(type_changes))
        if saved["state"] != 1:
            published["warnings"].append("项目副本使用构象 1 复现原构象 {} 的保存坐标。".format(saved["state"]))
        return published, replacement, owned
    except BaseException:
        if published is not None:
            bridge.clear_result(published)
        elif prepared is not None:
            bridge.discard_analysis(prepared)
        with _pause_undo():
            cleanup_copies({"project_owned_objects": owned})
        raise


def cleanup_copies(result):
    with _pause_undo():
        for name in result.get("project_owned_objects", ()):
            references = [record for record in bridge._RESULTS.values() if record is not result
                          and name in record.get("object_states", {})]
            if references:
                owners = references[0].setdefault("project_owned_objects", [])
                if name not in owners:
                    owners.append(name)
                continue
            lease, count = _COPY_LEASES.pop(name, (None, 0))
            selections = cmd.get_names("selections")
            if (lease in selections and cmd.count_atoms("%"+lease) == count
                    and cmd.get_object_list("%"+lease) == [name]
                    and name in cmd.get_names("objects") and cmd.get_type(name) == "object:molecule"):
                cmd.delete(name)
            if lease in selections:
                cmd.delete(lease)
