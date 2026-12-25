"""Reversible, zero-mutation 3D stage helpers (pocket surface, white stage, ensemble hotspots).

All generated PyMOL representations live strictly on plugin-owned copy objects
tracked by private selection leases. Original user coordinates, B-factors,
colors, selections, and undo history are never mutated.
"""
from uuid import uuid4

from pymol import cmd

from .structure_guard import _pause_undo, check_signature


_STAGE_LEASES = {}


def private_stage_selections():
    """Return private PyMOL selection names currently leased by stage copy objects."""
    return {lease for lease, _count in _STAGE_LEASES.values()}


def private_stage_objects():
    """Return plugin-owned 3D stage copy object names currently tracked by leases."""
    return set(_STAGE_LEASES.keys())


def _release_copy_objects(names):
    with _pause_undo():
        for name in list(names):
            lease, count = _STAGE_LEASES.pop(name, (None, 0))
            present = cmd.get_names("objects")
            selections = cmd.get_names("selections")
            owned = (
                lease in selections and name in present
                and cmd.count_atoms("%" + lease) == count
                and cmd.count_atoms('model "' + name + '"') == count
                and cmd.count_atoms('(%' + lease + ') and model "' + name + '"') == count
            )
            if owned:
                cmd.delete(name)
            if lease in selections:
                cmd.delete(lease)
    names.clear()


def _quote(text):
    return str(text).replace("\\", "\\\\").replace('"', '\\"')


class PocketSurfaceController:
    """Create and cleanly remove a semi-transparent binding pocket surface copy."""

    DEFAULT_TRANSPARENCY = 0.40

    def __init__(self):
        self._objects = []
        self._token = uuid4().hex[:10]
        self._transparency = self.DEFAULT_TRANSPARENCY

    @property
    def active(self):
        return bool(self._objects)

    @property
    def transparency(self):
        return self._transparency

    def set_transparency(self, transparency):
        """Update transparency (0.0 opaque – 0.90 very faint) live without rebuilding geometry."""
        val = max(0.0, min(0.90, float(transparency)))
        self._transparency = val
        if not self._objects:
            return val
        with _pause_undo():
            present = set(cmd.get_names("objects"))
            for name in self._objects:
                if name in present:
                    cmd.set("transparency", val, name, quiet=1)
            cmd.refresh()
        return val

    def enable(self, result, *, guard=None, transparency=None, radius=5.0):
        """Build a detached copy of receptor-A pocket atoms around observed contacts."""
        self.disable()
        if transparency is not None:
            self._transparency = max(0.0, min(0.90, float(transparency)))
        transparency = self._transparency
        if not result:
            raise ValueError("请先完成一次相互作用分析。")
        if guard is not None:
            valid, reason = check_signature(guard)
            if not valid:
                raise ValueError("结构已变化，无法生成口袋表面：" + str(reason))
        interactions = result.get("interactions") or ()
        if not interactions:
            raise ValueError("当前分析没有接触记录，无法界定结合口袋。")
        from .ligand_layout import prepare_chemical_structure
        structure = result.get("chemical_structure") or {}
        if structure.get("atoms"):
            prepared = prepare_chemical_structure(structure, result.get("parameters"))
            raw_atoms = prepared.get("atoms") or []
        else:
            fallback_atoms = list((result.get("atoms") or {}).values())
            if fallback_atoms:
                present_ids = {a["id"] for a in fallback_atoms}
                ids_a_fb = [aid for aid in (structure.get("ids_a") or ()) if aid in present_ids]
                ids_b_fb = [aid for aid in (structure.get("ids_b") or ()) if aid in present_ids]
                prepared = prepare_chemical_structure(
                    dict(structure, atoms=fallback_atoms, ids_a=ids_a_fb, ids_b=ids_b_fb),
                    result.get("parameters"),
                )
                raw_atoms = prepared.get("atoms") or []
            else:
                raw_atoms = []
        if not raw_atoms:
            raise ValueError("缺少结构原子信息，无法生成口袋表面。")

        # Collect contact endpoint centers on B and all receptor-A residues within radius
        b_centers = [tuple(row["b_point"]) for row in interactions if row.get("b_point")]
        a_ids_set = set(structure.get("ids_a") or ())
        if not a_ids_set:
            a_ids_set = {aid for row in interactions for aid in row.get("a_ids", ())}
        by_id = {atom["id"]: atom for atom in raw_atoms}
        r2 = float(radius) * float(radius)

        def reskey(atom):
            return (atom.get("object", ""), atom.get("segi", ""), atom.get("chain", ""),
                    atom.get("resi", ""), atom.get("resn", ""))

        pocket_residues = {
            reskey(by_id[aid]) for row in interactions
            for aid in row.get("a_ids", ()) if aid in by_id
        }
        for aid in a_ids_set:
            atom = by_id.get(aid)
            if atom is None:
                continue
            cx, cy, cz = atom["coord"]
            for bx, by, bz in b_centers:
                dx, dy, dz = cx - bx, cy - by, cz - bz
                if dx * dx + dy * dy + dz * dz <= r2:
                    pocket_residues.add(reskey(atom))
                    break

        included = [
            atom for atom in raw_atoms
            if atom["id"] in a_ids_set and reskey(atom) in pocket_residues
            and str(atom.get("elem") or "").upper() not in {"H", "D", "T"}
        ]
        if not included:
            raise ValueError("未能筛选出可绘制口袋表面的受体原子。")

        from chempy import Atom, Bond
        from chempy.models import Indexed

        model, idx_map = Indexed(), {}
        for raw in included:
            a = Atom()
            for key in ("name", "elem", "resn", "resi", "chain", "segi", "alt"):
                setattr(a, "symbol" if key == "elem" else key, str(raw.get(key) or ""))
            a.coord = list(raw["coord"])
            a.q = float(raw.get("occupancy") if raw.get("occupancy") is not None else 1.0)
            a.formal_charge = int(raw.get("formal_charge") or 0)
            idx_map[raw["id"]] = len(model.atom)
            model.atom.append(a)
        for u, v, order in structure.get("bonds", ()):
            if u in idx_map and v in idx_map:
                bond = Bond()
                bond.index, bond.order = [idx_map[u], idx_map[v]], order
                model.bond.append(bond)

        name = "_ia_pocket_" + self._token
        while name in cmd.get_names("objects"):
            self._token = uuid4().hex[:10]
            name = "_ia_pocket_" + self._token
        try:
            with _pause_undo():
                cmd.load_model(model, name, state=1, zoom=0)
                self._objects.append(name)
                lease = cmd.get_unused_name("_ia_pocket_copy", alwaysnumber=1)
                cmd.select(lease, 'model "' + name + '"', enable=0)
                _STAGE_LEASES[name] = (lease, len(model.atom))
                cmd.hide("everything", name)
                cmd.show("surface", name)
                cmd.set("transparency", float(transparency), name)
                cmd.set("surface_quality", 1, name)
                cmd.color("gray85", name)
                cmd.color("marine", 'model "{}" and elem N'.format(name))
                cmd.color("salmon", 'model "{}" and elem O'.format(name))
                cmd.color("paleyellow", 'model "{}" and elem S'.format(name))
            return name, len(pocket_residues)
        except Exception:
            self.disable()
            raise

    def disable(self):
        if self._objects:
            _release_copy_objects(self._objects)


class WhiteStageController:
    """Reversible white publication stage preset for instant presentations & screenshots."""

    _SETTINGS = (
        "bg_rgb", "bg_gradient", "depth_cue", "ray_shadows",
        "ambient", "direct", "spec_reflect", "opaque_background", "ray_opaque_background",
    )

    def __init__(self):
        self._saved = None

    @property
    def active(self):
        return self._saved is not None

    def enable(self):
        if self._saved is not None:
            return
        with _pause_undo():
            self._saved = {name: cmd.get(name) for name in self._SETTINGS}
            cmd.set("bg_gradient", 0, quiet=1)
            cmd.bg_color("white")
            cmd.set("depth_cue", 0, quiet=1)
            cmd.set("ray_shadows", 0, quiet=1)
            cmd.set("ambient", 0.45, quiet=1)
            cmd.set("direct", 0.55, quiet=1)
            cmd.set("spec_reflect", 0.25, quiet=1)
            cmd.set("opaque_background", 1, quiet=1)
            cmd.set("ray_opaque_background", 1, quiet=1)

    def disable(self):
        if self._saved is None:
            return
        saved, self._saved = self._saved, None
        with _pause_undo():
            for name, value in saved.items():
                try:
                    cmd.set(name, value, quiet=1)
                except Exception:
                    pass
            cmd.refresh()


class EnsembleHotspotController:
    """Map multi-state residue contact occupancy (0–100%) onto a detached 3D copy.

    Temporarily disables the original receptor object(s) to eliminate Z-fighting
    without mutating their coordinates, styles, colors, or B-factors, and restores
    them identically on clear().
    """

    def __init__(self):
        self._objects = []
        self._hidden_originals = []
        self._token = uuid4().hex[:10]

    @property
    def active(self):
        return bool(self._objects)

    @staticmethod
    def residue_occupancies(rows):
        """Return max contact frequency per receptor-A residue tuple ``(obj, segi, chain, resi, resn)``."""
        scores = {}
        for row in rows:
            freq = row.get("frequency")
            if freq is None:
                continue
            key = tuple(row["a_residue"])
            prev = scores.get(key, 0.0)
            if float(freq) > prev:
                scores[key] = float(freq)
        return scores

    def map_hotspots(self, rows, selection_a, *, selection_b=None, state=1, zoom=True):
        """Create a detached receptor heatmap copy (gray 0% -> yellow -> orange -> red 100%)."""
        self.clear()
        scores = self.residue_occupancies(rows)
        if not scores:
            raise ValueError("当前筛选结果没有可映射的接触残基。")
        if not str(selection_a).strip():
            raise ValueError("缺少受体选区，无法创建三维热力图。")
        name = "_ia_hotspot_" + self._token
        while name in cmd.get_names("objects"):
            self._token = uuid4().hex[:10]
            name = "_ia_hotspot_" + self._token
        try:
            with _pause_undo():
                enabled_before = set(cmd.get_names("objects", enabled_only=1))
                objs_a = set(cmd.get_object_list("({})".format(selection_a)))
                objs_b = set(cmd.get_object_list("({})".format(selection_b))) if selection_b and str(selection_b).strip() else set()

                obj_copies = {}
                receptor_copies = []
                for idx, orig_obj in enumerate(sorted(objs_a)):
                    copy_name = name if idx == 0 else "{}_{}".format(name, idx)
                    while copy_name in cmd.get_names("objects"):
                        self._token = uuid4().hex[:10]
                        copy_name = "_ia_hotspot_{}_{}".format(self._token, idx)
                    orig_states = cmd.count_states('model "{}"'.format(_quote(orig_obj)))
                    eff_state = 1 if orig_states == 1 else int(state)
                    src_sel = '({}) and model "{}"'.format(selection_a, _quote(orig_obj))
                    cmd.create(copy_name, src_sel, eff_state, 1)
                    count = cmd.count_atoms('model "{}"'.format(copy_name))
                    if count <= 0:
                        if copy_name in cmd.get_names("objects"):
                            cmd.delete(copy_name)
                        continue
                    self._objects.append(copy_name)
                    receptor_copies.append(copy_name)
                    obj_copies[orig_obj] = copy_name
                    lease = cmd.get_unused_name("_ia_hotspot_copy", alwaysnumber=1)
                    cmd.select(lease, 'model "{}"'.format(copy_name), enable=0)
                    _STAGE_LEASES[copy_name] = (lease, count)

                if not receptor_copies:
                    raise ValueError("构象 {} 中未能读取到受体 A 原子。".format(state))
                primary_name = receptor_copies[0]

                # If ligand B shares an object with receptor A, spawn a clean detached ligand
                # sticks copy per shared object so disabling the original complex never hides ligand B
                # without duplicating separate ligand objects or mismatching single-state objects.
                shared_objs = objs_a & objs_b
                if shared_objs and selection_b and str(selection_b).strip():
                    for lidx, shared_obj in enumerate(sorted(shared_objs)):
                        lig_name = ("_ia_hotspot_lig_" + self._token if lidx == 0
                                    else "_ia_hotspot_lig_{}_{}".format(self._token, lidx))
                        while lig_name in cmd.get_names("objects"):
                            self._token = uuid4().hex[:10]
                            lig_name = "_ia_hotspot_lig_{}_{}".format(self._token, lidx)
                        lig_states = cmd.count_states('model "{}"'.format(_quote(shared_obj)))
                        lig_eff_state = 1 if lig_states == 1 else int(state)
                        lig_sel = '({}) and model "{}"'.format(selection_b, _quote(shared_obj))
                        cmd.create(lig_name, lig_sel, lig_eff_state, 1)
                        lig_count = cmd.count_atoms('model "{}"'.format(lig_name))
                        if lig_count > 0:
                            self._objects.append(lig_name)
                            lig_lease = cmd.get_unused_name("_ia_hotspot_lig", alwaysnumber=1)
                            cmd.select(lig_lease, 'model "{}"'.format(lig_name), enable=0)
                            _STAGE_LEASES[lig_name] = (lig_lease, lig_count)
                            cmd.hide("everything", lig_name)
                            cmd.show("sticks", lig_name)
                            cmd.color("palegreen", lig_name)
                            cmd.util.cnc(lig_name)
                        elif lig_name in cmd.get_names("objects"):
                            cmd.delete(lig_name)

                # Temporarily disable original receptor object(s) to completely eliminate Z-fighting.
                for orig in sorted(objs_a & enabled_before):
                    cmd.disable(orig)
                    self._hidden_originals.append(orig)

                copy_scores = {copy_name: {} for copy_name in receptor_copies}
                copy_any_resn = {copy_name: {} for copy_name in receptor_copies}
                hot_clauses = []
                ranked = sorted(scores.items(), key=lambda kv: (-kv[1], kv[0]))
                for (orig_obj, segi, chain, resi, resn), freq in ranked:
                    target_copy = obj_copies.get(orig_obj)
                    if target_copy is None:
                        if len(receptor_copies) == 1:
                            target_copy = primary_name
                        else:
                            continue
                    segi_val = "" if (not segi or segi == "-") else str(segi)
                    chain_val = "" if (not chain or chain == "-") else str(chain)
                    resi_val = str(resi)
                    resn_val = str(resn) if resn else ""
                    pct = round(max(0.0, min(1.0, freq)) * 100.0, 2)
                    if resn_val:
                        copy_scores[target_copy].setdefault(
                            (segi_val, chain_val, resi_val, resn_val), pct
                        )
                    else:
                        copy_any_resn[target_copy].setdefault(
                            (segi_val, chain_val, resi_val), pct
                        )
                    if pct > 0.0:
                        parts = [
                            'model "{}"'.format(target_copy),
                            'segi "{}"'.format(_quote(segi_val)),
                            'chain "{}"'.format(_quote(chain_val)),
                            'resi "{}"'.format(_quote(resi_val)),
                        ]
                        if resn_val:
                            parts.append('resn "{}"'.format(_quote(resn_val)))
                        hot_clauses.append((" and ".join(parts), resn, resi, pct))

                for copy_name in receptor_copies:
                    exact_map = copy_scores[copy_name]
                    any_resn_map = copy_any_resn[copy_name]
                    if any_resn_map:
                        cmd.alter(
                            'model "{}"'.format(copy_name),
                            "b = _scores.get((segi, chain, resi, resn), _any_resn.get((segi, chain, resi), 0.0))",
                            space={"_scores": exact_map, "_any_resn": any_resn_map},
                        )
                    else:
                        cmd.alter(
                            'model "{}"'.format(copy_name),
                            "b = _scores.get((segi, chain, resi, resn), 0.0)",
                            space={"_scores": exact_map},
                        )

                for copy_name in receptor_copies:
                    cmd.hide("everything", copy_name)
                    cmd.show("cartoon", copy_name)
                    # Uncontacted backbone (b == 0): quiet light-gray translucent backdrop
                    cmd.color("gray75", copy_name)
                    cmd.set("cartoon_transparency", 0.48, copy_name)
                    cmd.set("label_color", "white", copy_name)
                    cmd.set("label_outline_color", "black", copy_name)
                    cmd.set("label_size", 13, copy_name)
                if hot_clauses:
                    hot_sel = " or ".join('(model "{}" and b > 0)'.format(c) for c in receptor_copies)
                    cmd.set("cartoon_transparency", 0.0, hot_sel)
                    cmd.show("sticks", hot_sel)
                    cmd.spectrum("b", "paleyellow_yellow_orange_red", hot_sel, minimum=0.0, maximum=100.0)
                    for sel, resn, resi, pct in hot_clauses[:6]:
                        if pct >= 25.0:
                            ca_sel = "({}) and name CA".format(sel)
                            if cmd.count_atoms(ca_sel) <= 0:
                                ca_sel = "first ({})".format(sel)
                            cmd.label(ca_sel, '"{}{} {:.0f}%"'.format(resn, resi, pct))
                    if zoom:
                        cmd.zoom(hot_sel, buffer=6.0, animate=0.3)
            return primary_name, len(scores)
        except Exception:
            self.clear()
            raise

    def clear(self):
        if self._objects:
            _release_copy_objects(self._objects)
        if self._hidden_originals:
            with _pause_undo():
                present = set(cmd.get_names("objects"))
                for orig in self._hidden_originals:
                    if orig in present:
                        cmd.enable(orig)
            self._hidden_originals.clear()
