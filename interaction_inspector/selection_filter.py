"""Resolve PyMOL selections to exact residue identities in a saved result."""

from collections import defaultdict
from contextlib import ExitStack

from pymol import cmd

from . import bridge
from .engine import _WATER
from .targets import _instances


RESIDUE_FIELDS = ("object", "segi", "chain", "resi", "resn")


def residue_key(atom):
    values = [str(atom.get(field) or "").strip() for field in RESIDUE_FIELDS]
    values[-1] = values[-1].upper()
    return tuple(values)


def _ligand_copies(snapshot, state, picked):
    # Expand only picked non-polymer residues. A click on an uninvolved atom of
    # a ligand must still find contacts made by other atoms of the same copy.
    region = "(byres (%{} and not polymer and not solvent)) and not polymer and not solvent".format(snapshot)
    details = {}
    for obj in cmd.get_object_list("(" + region + ")"):
        model = bridge._model_selection(obj)
        effective = 1 if cmd.count_states(model) == 1 else state
        structure = cmd.get_model(model + " and (" + region + ")", effective)
        groups = defaultdict(list)
        for atom in structure.atom:
            key = (obj.strip(), atom.segi.strip(), atom.chain.strip(), atom.resi.strip(), atom.resn.strip().upper())
            groups[key].append(atom)
        repeated = {k: atoms for k, atoms in groups.items() if k in picked and k[-1] not in _WATER
                    and len({(a.name, a.alt) for a in atoms}) < len(atoms)}
        if not repeated:
            continue
        neighbors = defaultdict(list)
        for bond in structure.bond:
            a, b = (structure.atom[i].index for i in bond.index)
            neighbors[a].append(b)
            neighbors[b].append(a)
        for key, atoms in repeated.items():
            copies = _instances(atoms, neighbors)
            if not copies:
                details[key] = {"unresolved_copies": True}
            elif len(copies) > 1:
                chosen = []
                for copy in copies:
                    if any(a.index in picked[key] for a in copy):
                        chosen.extend(a.index for a in copy)
                details[key] = {"copy_atom_indices": sorted(chosen)}
    return details


def read_selection(name):
    """Freeze residue membership without changing the user's selection or view."""
    if name not in cmd.get_names("selections") or name in bridge.display_selections():
        raise ValueError("该 PyMOL 选区已不存在，请重新选择。")
    state = cmd.get_state()
    picked = defaultdict(set)
    with ExitStack() as stack:
        selection, _ids = bridge._selection_snapshot(
            "%" + name, state, bridge._static_objects(state), stack)
        cmd.iterate("%" + selection, "picked[(model.strip(), segi.strip(), chain.strip(),"
                    "resi.strip(), resn.strip().upper())].add(index)", space={"picked": picked})
        copies = _ligand_copies(selection, state, picked)
    if not picked:
        raise ValueError("选区为空，请在三维窗选中残基，或选择其他命名选区。")
    return {"name": name, "state": state,
            "residues": [dict(zip(RESIDUE_FIELDS, key), **copies.get(key, {})) for key in sorted(picked)]}


def matching_indices(result, scope):
    residues = {residue_key(item): item for item in scope["residues"]}
    instances = {key: set(item["copy_atom_indices"]) for key, item in residues.items() if "copy_atom_indices" in item}
    unresolved = {key for key, item in residues.items() if item.get("unresolved_copies")}
    if unresolved:
        shared = unresolved.intersection(residue_key(atom) for atom in result["atoms"].values())
        if shared:
            key = min(shared)
            raise ValueError("同标配体 {} {} 的键连接不足以区分副本，请分配不同的链或残基号后重新分析。".format(key[-1], key[-2]))

    def matches(atom):
        key = residue_key(atom)
        if key not in residues:
            return False
        return key not in instances or atom["index"] in instances[key]

    indices = set()
    for i, row in enumerate(result["interactions"]):
        ids = row["a_ids"] + row["b_ids"]
        if row.get("water_id"):
            ids.append(row["water_id"])
        if any(matches(result["atoms"][aid]) for aid in ids):
            indices.add(i)
    return indices
