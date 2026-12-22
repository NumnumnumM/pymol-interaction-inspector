"""Geometry and chemistry for two disjoint selections, with no PyMOL dependencies."""

from collections import defaultdict
from contextvars import ContextVar
from itertools import product
import math


class AnalysisCancelled(Exception):
    """A requested cancellation; no partial result is returned."""


_CONTROL = ContextVar("interaction_inspector_analysis_control", default=None)
_CHEMISTRY_CACHE = ContextVar("interaction_inspector_trajectory_chemistry", default=None)


def _check_cancel():
    control = _CONTROL.get()
    if control is not None and control[1] is not None and control[1]():
        raise AnalysisCancelled("分析已取消。")


def _report(percent, stage):
    _check_cancel()
    control = _CONTROL.get()
    if control is not None and control[0] is not None:
        percent = max(0, min(100, int(percent)))
        if percent > control[2] or stage != control[3]:
            control[2], control[3] = percent, stage
            control[0](percent, stage)
    _check_cancel()


DEFAULTS = {
    "hbond_distance": 3.5,
    "hbond_angle": 130.0,
    "hydrophobic_distance": 4.0,
    "salt_distance": 5.5,
    "ring_distance": 5.5,
    "ring_angle": 30.0,
    "ring_offset": 2.0,
    "cation_pi_distance": 6.0,
    "cation_pi_offset": 2.0,
    "water_distance": 3.5,
    "water_min_angle": 75.0,
    "water_max_angle": 140.0,
    "halogen_distance": 3.7,
    "halogen_angle": 140.0,
    "metal_distance": 2.8,
}

_AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HID HIE HIP HSD HSE HSP ASH GLH LYN CYX CYM".split())
_HIS = {"HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP"}
_WATER = {"HOH", "WAT", "SOL", "DOD", "H2O", "TIP3", "TIP3P"}
MIN_WATER_DISTANCE = 2.4
_H = {"H", "D", "T"}
_NB_ELEMENTS = {"C", "N", "O", "P", "S", "F", "CL", "BR", "I", "B", "SE"}
_HALOGENS = frozenset({"CL", "BR", "I"})
_HALOGEN_ACCEPTORS = frozenset({"O", "N", "S"})
_METALS = frozenset({
    "ZN", "MG", "FE", "CA", "MN", "CU", "CO", "NI", "CD", "HG", "PT", "AU",
    "RU", "OS", "IR", "RH", "PD", "MO", "W", "V", "CR", "AL", "GA", "IN",
    "SR", "BA", "NA", "K",
})
_METAL_DONORS = frozenset({"N", "O", "S", "SE"})
_OFFSETS = tuple(product((-1, 0, 1), repeat=3))
_SIDE_DONORS = {
    "ARG": {"NE", "NH1", "NH2"}, "ASN": {"ND2"}, "GLN": {"NE2"},
    "LYS": {"NZ"}, "LYN": {"NZ"}, "SER": {"OG"}, "THR": {"OG1"},
    "TRP": {"NE1"}, "TYR": {"OH"},
}
_SIDE_ACCEPTORS = {
    "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}, "ASN": {"OD1"},
    "GLN": {"OE1"}, "LYN": {"NZ"}, "SER": {"OG"}, "THR": {"OG1"},
    "TYR": {"OH"},
}
_IONS = {
    "ARG": (1, ("NE", "NH1", "NH2")), "LYS": (1, ("NZ",)),
    "ASP": (-1, ("OD1", "OD2")), "GLU": (-1, ("OE1", "OE2")),
    "HIP": (1, ("ND1", "NE2")), "HSP": (1, ("ND1", "NE2")),
}
_AROMATIC_AA = frozenset({"PHE", "TYR", "TRP"} | _HIS)
_CHARGE_AA = frozenset(_IONS) | {"HIS"}


def _parameters(settings):
    settings = dict(settings or {})
    policy = str(settings.pop("occupancy_policy", "auto")).strip().lower()
    if policy not in {"auto", "strict"}:
        raise ValueError("occupancy_policy 须为 auto 或 strict。")
    unknown = set(settings) - set(DEFAULTS)
    if unknown:
        raise ValueError("不支持的分析参数：" + ", ".join(sorted(unknown)))
    values = dict(DEFAULTS)
    for key, value in settings.items():
        value = float(value)
        if not math.isfinite(value) or value <= 0 or (key.endswith("angle") and value > 180):
            raise ValueError("参数超出有效范围：" + key)
        values[key] = value
    if values["ring_angle"] > 45:
        raise ValueError("芳香环取向角容差须大于 0° 且不超过 45°。")
    if values["water_min_angle"] > values["water_max_angle"]:
        raise ValueError("水桥的最小 A–Ow–B 角不能超过最大角。")
    if values["water_distance"] < MIN_WATER_DISTANCE:
        raise ValueError("水桥单段最大距离至少为 {} Å。".format(MIN_WATER_DISTANCE))
    return dict(values, occupancy_policy=policy)


def _reskey(atom):
    return (atom["object"], atom["segi"], atom["chain"], atom["resi"], atom["resn"])


def _label(key):
    obj, segi, chain, resi, resn = key
    return "{}/{}/{}/{} {}".format(obj, segi or "-", chain or "-", resn, resi)


def _center(coords):
    return [sum(axis) / len(coords) for axis in zip(*coords)]


def _protein_chain(atom):
    if atom.get("is_protein", atom["resn"] in _AA):
        return (atom["object"], atom["segi"], atom["chain"])
    return None


_NATIVE_PREPARE_KEYS = frozenset((
    "id", "object", "index", "segi", "chain", "resi", "resn", "name",
    "elem", "alt", "coord", "formal_charge", "occupancy", "is_protein",
    "bridge_water", "water_scope_selected", "donor", "acceptor",
))


def _prepare(atoms, bonds, a, b, warnings, policy, nonzero_scopes, filter_counts=None,
             *, return_reskeys=False):
    by_id = {}
    reskeys = {}
    # The bridge includes evidence from unselected atoms in the same object.
    # Standalone callers may supply the complete structure directly in atoms.
    nonzero = set(nonzero_scopes or ())
    alternatives = defaultdict(lambda: defaultdict(list))
    selected_alts = defaultdict(set)
    water_scope_alts = defaultdict(set)
    isfinite = math.isfinite
    water_resn = _WATER
    aa_resn = _AA
    norm_str = {}
    norm_upper = {}
    native_keys = _NATIVE_PREPARE_KEYS
    for n, raw in enumerate(atoms):
        if n & 255 == 0:
            _check_cancel()
        if type(raw) is dict and raw.keys() == native_keys:
            i = raw["id"]
            if i in by_id:
                raise ValueError("原子 ID 重复：" + str(i))
            raw_obj = raw["object"]
            try:
                obj = norm_str[raw_obj]
            except KeyError:
                obj = raw_obj.strip() if type(raw_obj) is str else (str(raw_obj).strip() if raw_obj else "")
                if type(raw_obj) is str:
                    norm_str[raw_obj] = obj
            raw_segi = raw["segi"]
            try:
                segi = norm_str[raw_segi]
            except KeyError:
                segi = raw_segi.strip() if type(raw_segi) is str else (str(raw_segi).strip() if raw_segi else "")
                if type(raw_segi) is str:
                    norm_str[raw_segi] = segi
            raw_chain = raw["chain"]
            try:
                chain = norm_str[raw_chain]
            except KeyError:
                chain = raw_chain.strip() if type(raw_chain) is str else (str(raw_chain).strip() if raw_chain else "")
                if type(raw_chain) is str:
                    norm_str[raw_chain] = chain
            raw_resi = raw["resi"]
            try:
                resi = norm_str[raw_resi]
            except KeyError:
                resi = raw_resi.strip() if type(raw_resi) is str else (str(raw_resi).strip() if raw_resi else "")
                if type(raw_resi) is str:
                    norm_str[raw_resi] = resi
            raw_alt = raw["alt"]
            try:
                alt = norm_str[raw_alt]
            except KeyError:
                alt = raw_alt.strip() if type(raw_alt) is str else (str(raw_alt).strip() if raw_alt else "")
                if type(raw_alt) is str:
                    norm_str[raw_alt] = alt
            raw_resn = raw["resn"]
            try:
                resn = norm_upper[raw_resn]
            except KeyError:
                resn = raw_resn.strip().upper() if type(raw_resn) is str else (str(raw_resn).strip().upper() if raw_resn else "")
                if type(raw_resn) is str:
                    norm_upper[raw_resn] = resn
            raw_name = raw["name"]
            try:
                name = norm_upper[raw_name]
            except KeyError:
                name = raw_name.strip().upper() if type(raw_name) is str else (str(raw_name).strip().upper() if raw_name else "")
                if type(raw_name) is str:
                    norm_upper[raw_name] = name
            raw_elem = raw["elem"]
            try:
                elem = norm_upper[raw_elem]
            except KeyError:
                elem = raw_elem.strip().upper() if type(raw_elem) is str else (str(raw_elem).strip().upper() if raw_elem else "")
                if type(raw_elem) is str:
                    norm_upper[raw_elem] = elem
            raw_coord = raw["coord"]
            if len(raw_coord) != 3:
                raise ValueError("原子坐标无效：" + str(i))
            cx, cy, cz = raw_coord
            if type(cx) is not float:
                cx = float(cx)
            if type(cy) is not float:
                cy = float(cy)
            if type(cz) is not float:
                cz = float(cz)
            if not (isfinite(cx) and isfinite(cy) and isfinite(cz)):
                raise ValueError("原子坐标无效：" + str(i))
            fc = raw["formal_charge"]
            fc_int = int(fc) if fc else 0
            occupancy = raw["occupancy"]
            occ = 1.0 if occupancy is None else (occupancy if type(occupancy) is float else float(occupancy))
            if not isfinite(occ):
                raise ValueError("原子占有率无效：" + str(i))
            is_prot = raw["is_protein"]
            w_sel = raw["water_scope_selected"]
            atom = {
                "id": i, "object": obj, "index": raw["index"],
                "segi": segi, "chain": chain, "resi": resi,
                "resn": resn, "name": name, "elem": elem,
                "alt": alt, "coord": (cx, cy, cz),
                "formal_charge": fc_int, "occupancy": occ,
                "is_protein": is_prot, "bridge_water": raw["bridge_water"],
                "water_scope_selected": w_sel,
                "donor": raw["donor"], "acceptor": raw["acceptor"],
            }
            by_id[i] = atom
            rkey = (obj, segi, chain, resi, resn)
            reskeys[i] = rkey
            if alt and w_sel and resn in water_resn:
                water_scope_alts[rkey].add(alt)
            if occ != 0.0:
                nonzero.add((obj,))
                if is_prot:
                    nonzero.add((obj, segi, chain))
            continue
        atom = dict(raw)
        i = atom["id"]
        if i in by_id:
            raise ValueError("原子 ID 重复：" + str(i))
        raw_obj = atom.get("object")
        obj = raw_obj.strip() if type(raw_obj) is str else (str(raw_obj).strip() if raw_obj else "")
        raw_segi = atom.get("segi")
        segi = raw_segi.strip() if type(raw_segi) is str else (str(raw_segi).strip() if raw_segi else "")
        raw_chain = atom.get("chain")
        chain = raw_chain.strip() if type(raw_chain) is str else (str(raw_chain).strip() if raw_chain else "")
        raw_resi = atom.get("resi")
        resi = raw_resi.strip() if type(raw_resi) is str else (str(raw_resi).strip() if raw_resi else "")
        raw_alt = atom.get("alt")
        alt = raw_alt.strip() if type(raw_alt) is str else (str(raw_alt).strip() if raw_alt else "")
        raw_resn = atom.get("resn")
        resn = raw_resn.strip().upper() if type(raw_resn) is str else (str(raw_resn).strip().upper() if raw_resn else "")
        raw_name = atom.get("name")
        name = raw_name.strip().upper() if type(raw_name) is str else (str(raw_name).strip().upper() if raw_name else "")
        raw_elem = atom.get("elem")
        elem = raw_elem.strip().upper() if type(raw_elem) is str else (str(raw_elem).strip().upper() if raw_elem else "")
        atom["object"] = obj
        atom["segi"] = segi
        atom["chain"] = chain
        atom["resn"] = resn
        atom["resi"] = resi
        atom["name"] = name
        atom["elem"] = elem
        atom["alt"] = alt
        raw_coord = atom["coord"]
        if len(raw_coord) != 3:
            raise ValueError("原子坐标无效：" + str(i))
        cx, cy, cz = raw_coord
        if type(cx) is not float:
            cx = float(cx)
        if type(cy) is not float:
            cy = float(cy)
        if type(cz) is not float:
            cz = float(cz)
        if not (isfinite(cx) and isfinite(cy) and isfinite(cz)):
            raise ValueError("原子坐标无效：" + str(i))
        atom["coord"] = (cx, cy, cz)
        fc = atom.get("formal_charge")
        atom["formal_charge"] = int(fc) if fc else 0
        occupancy = atom.get("occupancy", 1)
        occ = 1.0 if occupancy is None else (occupancy if type(occupancy) is float else float(occupancy))
        if not isfinite(occ):
            raise ValueError("原子占有率无效：" + str(i))
        atom["occupancy"] = occ
        by_id[i] = atom
        rkey = (obj, segi, chain, resi, resn)
        reskeys[i] = rkey
        if alt and atom.get("water_scope_selected") and resn in water_resn:
            water_scope_alts[rkey].add(alt)
        if occ != 0.0:
            nonzero.add((obj,))
            if atom.get("is_protein", resn in aa_resn):
                nonzero.add((obj, segi, chain))
    eligible = {}
    fallback = {}
    has_alt = False
    for n, (i, atom) in enumerate(by_id.items()):
        if n & 255 == 0:
            _check_cancel()
        occ = atom["occupancy"]
        if occ <= 0.0:
            if policy == "strict" or occ != 0.0:
                continue
            obj_scope = (atom["object"],)
            scope = obj_scope if obj_scope not in nonzero else _protein_chain(atom)
            if scope is None or scope in nonzero:
                continue
            fallback[i] = scope
        eligible[i] = atom
        alt = atom["alt"]
        if alt:
            has_alt = True
            key = reskeys[i]
            alternatives[key][alt].append(occ)
            if i in a or i in b:
                selected_alts[key].add(alt)
    if (a | b) - by_id.keys():
        raise ValueError("选择包含当前结构中不存在的原子。")
    keep_alt = {}
    if has_alt:
        for key, options in alternatives.items():
            if key in water_scope_alts:
                # By-residue expansion supplies the water hydrogens. It must not
                # bring back an alternate the explicit water selection excluded.
                labels = options.keys() & water_scope_alts[key]
            else:
                labels = selected_alts[key] or options.keys()
            if labels:
                keep_alt[key] = min(labels, key=lambda x: (-sum(options[x]) / len(options[x]), x != "A", x))
        if keep_alt:
            active = {
                i: atom for i, atom in eligible.items()
                if not atom["alt"] or atom["alt"] == keep_alt.get(reskeys[i])
            }
        else:
            active = {i: atom for i, atom in eligible.items() if not atom["alt"]}
    else:
        active = eligible
    if filter_counts is not None:
        for side, selected in (("A", a), ("B", b)):
            filter_counts[side] = {
                "selected": len(selected),
                "excluded_occupancy": len(selected - eligible.keys()),
                "excluded_alt": len(selected.intersection(eligible) - active.keys()),
                "auto_recovered": len(selected.intersection(active, fallback)),
            }
    recovered = defaultdict(int)
    for i in (a | b).intersection(active, fallback):
        recovered[fallback[i]] += 1
    for scope, count in sorted(recovered.items()):
        label = ("对象 " + scope[0] if len(scope) == 1 else
                 "{} 的蛋白链 {}（segi {}）".format(scope[0], scope[2] or "空", scope[1] or "空"))
        warnings.append("{} 的占有率全部为 0。自动模式将其视为未提供占有率，保留所选的 {} 个原子坐标。"
                        "若零值有实验含义，可选择严格模式。".format(label, count))
    removed = len((a | b) - active.keys())
    if removed:
        warnings.append("选择中有 {} 个原子因替代构象或非正占有率被排除。".format(removed))
    graph = {i: {} for i in active}
    graph_get = graph.get
    for n, (i, j, order) in enumerate(bonds):
        if n & 255 == 0:
            _check_cancel()
        if i != j:
            gi = graph_get(i)
            if gi is not None:
                gj = graph_get(j)
                if gj is not None:
                    gi[j] = gj[i] = order
    if return_reskeys:
        return active, graph, reskeys
    return active, graph


def _selected_endpoints(selected, atoms, counts):
    """Partition conformer-eligible selected atoms into exclusive endpoint categories."""
    endpoints = set()
    counts.update(excluded_hydrogen=0, excluded_element=0, excluded_water=0, analyzable_metal=0)
    for i in selected.intersection(atoms):
        atom = atoms[i]
        if atom["elem"] in _H:
            counts["excluded_hydrogen"] += 1
        elif atom["elem"] in _METALS:
            counts["analyzable_metal"] += 1
        elif atom["elem"] not in _NB_ELEMENTS:
            counts["excluded_element"] += 1
        elif atom["resn"] in _WATER:
            counts["excluded_water"] += 1
        else:
            endpoints.add(i)
    counts["analyzable_heavy"] = len(endpoints)
    return endpoints


def _nearby(first, second, cutoff, scan_progress=None):
    """Yield exact endpoint distances, scanning the smaller selection."""
    from .spatial import nearby
    yield from nearby(first, second, cutoff, scan_progress, _check_cancel)


def _short_paths(i, graph):
    # Exclude 1–2, 1–3, and 1–4 pairs even when an intervening atom is unselected.
    seen = {i}
    frontier = {i}
    for _ in range(3):
        frontier = {j for k in frontier for j in graph[k]} - seen
        seen.update(frontier)
    return seen


def _histidine_roles(atoms, graph, residues):
    result = {}
    for key, members in residues.items():
        _check_cancel()
        resn = key[-1]
        if resn not in _HIS:
            continue
        ring = {i: atoms[i]["name"] for i in members if atoms[i]["name"] in {"ND1", "NE2"}}
        explicit = {name for i, name in ring.items() if any(atoms[j]["elem"] in _H for j in graph[i])}
        if resn in {"HSP", "HIP"} or any(atoms[i]["formal_charge"] > 0 for i in ring):
            protonated = {"ND1", "NE2"}
        elif explicit:
            protonated = explicit
        elif resn in {"HID", "HSD"}:
            protonated = {"ND1"}
        elif resn in {"HIE", "HSE"}:
            protonated = {"NE2"}
        else:
            protonated = set()
        for i, name in ring.items():
            # A bare HIS without a specified tautomer can play either role.
            result[i] = (not protonated or name in protonated, name not in protonated, not protonated)
    return result


def _acid_hydroxyl(i, atoms, graph):
    """A protonated carboxyl OH is a donor only, including in generic ligands."""
    atom = atoms[i]
    if atom["elem"] != "O" or not any(atoms[j]["elem"] in _H for j in graph[i]):
        return False
    if (atom["resn"] in {"ASP", "ASH", "GLU", "GLH"}
            and atom["name"] in {"OD1", "OD2", "OE1", "OE2"}):
        return True
    if atom["name"] == "OXT" and atom["resn"] in _AA:
        return True
    for j in graph[i]:
        if atoms[j]["elem"] == "C" and any(
            k != i and atoms[k]["elem"] == "O" and order == 2 for k, order in graph[j].items()
        ):
            return True
    return False


def _roles(i, atoms, graph, histidines):
    atom = atoms[i]
    elem = atom["elem"]
    if elem not in ("N", "O", "S"):
        return False, False, [], False
    name, resn = atom["name"], atom["resn"]
    neighbors = graph[i]
    hydrogens = [j for j in neighbors if atoms[j]["elem"] in _H]
    charge = atom["formal_charge"]
    if i in histidines:
        donor, acceptor, ambiguous = histidines[i]
        return donor, acceptor, hydrogens, ambiguous
    if resn in _AA:
        donor = bool(hydrogens) or (name == "N" and resn != "PRO") or name in _SIDE_DONORS.get(resn, ())
        acceptor = name in {"O", "OXT"} or name in _SIDE_ACCEPTORS.get(resn, ())
        if resn in {"ASH", "GLH"} and name in {"OD1", "OD2", "OE1", "OE2"}:
            other_oh = any(
                atoms[c]["elem"] == "C" and any(
                    j != i and atoms[j]["elem"] == "O" and _acid_hydroxyl(j, atoms, graph)
                    for j in graph[c]
                )
                for c in neighbors
            )
            donor = bool(hydrogens) or (not other_oh and name.endswith("2"))
            acceptor = not donor
    else:
        # PyMOL chemical typing, if supplied, takes precedence over conservative
        # fallbacks. Missing hydrogens on a ligand N do not establish amine type.
        donor = bool(hydrogens) or bool(atom.get("donor"))
        if atom.get("acceptor") is not None:
            acceptor = bool(atom["acceptor"])
        else:
            has_heavy = any(atoms[j]["elem"] not in _H for j in neighbors)
            acceptor = charge < 0 or (elem == "O" and has_heavy and charge == 0)
    return donor, acceptor and charge <= 0 and not _acid_hydroxyl(i, atoms, graph), hydrogens, False


def _hydrophobic(i, atoms, graph):
    atom = atoms[i]
    if atom["elem"] != "C" or atom["formal_charge"]:
        return False
    neighbors = graph[i]
    if not neighbors:
        return False
    for j in neighbors:
        el = atoms[j]["elem"]
        if el != "C" and el not in _H:
            return False
    return True


def _angle(d, h, a):
    vx = d[0] - h[0]
    vy = d[1] - h[1]
    vz = d[2] - h[2]
    wx = a[0] - h[0]
    wy = a[1] - h[1]
    wz = a[2] - h[2]
    denominator = math.sqrt((vx * vx + vy * vy + vz * vz) * (wx * wx + wy * wy + wz * wz))
    if not denominator:
        return None
    cosine = (vx * wx + vy * wy + vz * wz) / denominator
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _row(kind, status, a_ids, b_ids, atoms, distance, notes, pairs, angle=None, side=None):
    return {
        "type": kind, "status": status, "a_ids": a_ids, "b_ids": b_ids,
        "a_residue": _label(_reskey(atoms[a_ids[0]])),
        "b_residue": _label(_reskey(atoms[b_ids[0]])),
        "distance": distance, "angle": angle, "donor_side": side, "notes": notes,
        "atom_pairs": pairs, "a_point": _center([atoms[i]["coord"] for i in a_ids]),
        "b_point": _center([atoms[i]["coord"] for i in b_ids]),
    }


def _hbonds(i, j, distance, roles, atoms, min_angle):
    confirmed = []
    uncertain_acceptor = []
    pending = []
    for d, a, side in ((i, j, "A"), (j, i, "B")):
        if not roles[d][0] or not roles[a][1]:
            continue
        hs = roles[d][2]
        if not hs:
            pending.append(side)
            continue
        best = None
        for h in hs:
            angle = _angle(atoms[d]["coord"], atoms[h]["coord"], atoms[a]["coord"])
            if angle is not None and (best is None or angle > best[0]):
                best = (angle, h)
        if best and best[0] >= min_angle:
            note = "D–H···A 角使用结构中的氢 {}。".format(best[1])
            uncertain = roles[a][3]
            if uncertain:
                note += "受体 HIS 的互变异构状态未定。"
            row = _row("hbond", "candidate" if uncertain else "matched", [i], [j], atoms,
                       distance, note, [[i, j, distance]], best[0], side)
            row["hydrogen_id"] = best[1]
            (uncertain_acceptor if uncertain else confirmed).append(row)
    if confirmed or not pending:
        return confirmed or uncertain_acceptor
    if uncertain_acceptor:
        return uncertain_acceptor
    side = pending[0] if len(pending) == 1 else None
    note = "供体无已连接的显式氢，无法验证 D–H···A 角。"
    if side is None:
        note += "两种供受方向均可能。"
    return [_row("hbond", "candidate", [i], [j], atoms, distance, note, [[i, j, distance]], side=side)]


def _is_lewis_base_donor(i, atoms, graph, histidines):
    """Return True when atom ``i`` plausibly has an accessible lone pair (not cationic/hypervalent)."""
    atom = atoms[i]
    if atom["formal_charge"] > 0:
        return False
    elem = atom["elem"]
    resn, name = atom["resn"], atom["name"]
    neighbors = graph[i]
    # Exclude direct CONECT metal links when counting covalent valence/coordination.
    cov_neighbors = [j for j in neighbors if atoms[j]["elem"] not in _METALS]
    cov_heavy = [j for j in cov_neighbors if atoms[j]["elem"] not in _H]
    if elem == "N":
        if i in histidines and not histidines[i][1]:
            return False
        if resn == "LYS" and name == "NZ":
            return False
        if resn == "ARG" and name in {"NE", "NH1", "NH2"}:
            return False
        if resn in {"HIP", "HSP"} and name in {"ND1", "NE2"}:
            return False
        if len(cov_neighbors) >= 4:
            return False
        terminal_oxygens = sum(
            1 for j in cov_heavy
            if atoms[j]["elem"] == "O"
            and sum(1 for k in graph[j] if atoms[k]["elem"] not in _H and atoms[k]["elem"] not in _METALS) == 1
        )
        if terminal_oxygens >= 2 and len(cov_heavy) >= 3:
            return False
        eff_order = sum(1.5 if neighbors[j] == 4 else float(neighbors[j]) for j in cov_neighbors)
        if eff_order >= 4.0:
            return False
    elif elem in ("S", "SE"):
        if len(cov_heavy) >= 3:
            return False
    elif elem == "O":
        if len(cov_neighbors) >= 3:
            return False
    return True


def _halogen_bonds(i, j, distance, atoms, graph, min_angle, halogen_acceptors=None):
    """Detect C–X···Y (X=Cl/Br/I, Y=O/N/S) sigma-hole halogen bonds."""
    found = []
    for x, y, side in ((i, j, "A"), (j, i, "B")):
        elem_x = atoms[x]["elem"]
        elem_y = atoms[y]["elem"]
        if elem_x not in _HALOGENS or elem_y not in _HALOGEN_ACCEPTORS:
            continue
        if atoms[y]["resn"] in _WATER:
            continue
        if halogen_acceptors is not None:
            if y not in halogen_acceptors:
                continue
        elif not _is_lewis_base_donor(y, atoms, graph, {}):
            continue
        carbons = [c for c in graph[x] if atoms[c]["elem"] == "C"]
        if carbons:
            best = None
            for c in carbons:
                theta = _angle(atoms[c]["coord"], atoms[x]["coord"], atoms[y]["coord"])
                if theta is not None and (best is None or theta > best[0]):
                    best = (theta, c)
            if best and best[0] >= min_angle:
                note = "C–{}···{} 卤键，∠C–X···Y 使用碳原子 {}。".format(elem_x, elem_y, best[1])
                row = _row("halogen_bond", "matched", [i], [j], atoms,
                           distance, note, [[i, j, distance]], best[0], side)
                row["geometry"] = {"cx_angle": best[0], "halogen": elem_x, "carbon_id": best[1]}
                found.append(row)
        elif not graph[x]:
            note = "卤素原子 {} 缺少键连接，无法验证 C–X···Y 角。".format(elem_x)
            row = _row("halogen_bond", "candidate", [i], [j], atoms,
                       distance, note, [[i, j, distance]], side=side)
            row["geometry"] = {"halogen": elem_x}
            found.append(row)
    return found


def _metal_coordinations(metals, donors, metal_side, atoms, coordinate, max_distance, excluded=None):
    """Detect metal-ion coordination bonds M···(N/O/S/Se)."""
    if not metals or not donors:
        return []
    m_points = [(m, coordinate(m)) for m in sorted(metals)]
    d_points = [(d, coordinate(d)) for d in sorted(donors)]
    found = []
    for m, d, distance in _nearby(m_points, d_points, max_distance):
        if m == d or (excluded is not None and excluded(m, d)):
            continue
        a_ids, b_ids = ([m], [d]) if metal_side == "A" else ([d], [m])
        pairs = [[m, d, distance]] if metal_side == "A" else [[d, m, distance]]
        note = "金属 {} 与配位原子 {} 距离 {:.2f} Å。".format(
            atoms[m]["elem"], atoms[d]["name"], distance)
        row = _row("metal_coordination", "matched", a_ids, b_ids, atoms,
                   distance, note, pairs, side=metal_side)
        row["geometry"] = {
            "metal_side": metal_side,
            "metal_element": atoms[m]["elem"],
            "ligand_element": atoms[d]["elem"],
        }
        found.append(row)
    return found


def _resonance_group(i, atoms, graph):
    """Merge common formally charged ligand motifs across equivalent endpoints."""
    atom = atoms[i]
    charge, elem = atom["formal_charge"], atom["elem"]
    for center in sorted(graph[i]):
        el = atoms[center]["elem"]
        if charge < 0 and elem == "O" and el in {"C", "S", "P"}:
            group = [
                j for j in graph[center] if atoms[j]["elem"] == "O"
                and len(graph[j]) == 1
                and (atoms[j]["formal_charge"] < 0 or graph[center][j] == 2)
            ]
            if i in group and len(group) >= 2:
                return sorted(group)
        if charge > 0 and elem == "N" and el == "C":
            group = [j for j in graph[center] if atoms[j]["elem"] == "N"]
            if len(group) >= 2 and any(graph[center][j] == 2 for j in group):
                return sorted(group)
    return [i]


def _charge_groups(atoms, graph, selected, residues, warnings, *, reskeys=None):
    groups = []
    if reskeys is not None:
        selected_keys = sorted({reskeys[i] for i in selected})
    else:
        selected_keys = sorted({_reskey(atoms[i]) for i in selected})
    for key in selected_keys:
        _check_cancel()
        resn = key[-1]
        members = residues[key]
        motif = _IONS.get(resn)
        if motif is None and resn != "HIS":
            if not any(atoms[i]["formal_charge"] for i in members):
                continue
        by_name = {atoms[i]["name"]: i for i in members}
        handled = set()

        def add(ids, sign, note):
            handled.update(ids)
            if selected.issuperset(ids):
                groups.append((ids, sign, _center([atoms[i]["coord"] for i in ids]), note))
            elif selected.intersection(ids):
                warnings.add(_label(key) + "：选择仅含电荷基团的一部分，已跳过该基团的盐桥和阳离子–π 判定。")

        if resn == "HIS" and {"ND1", "NE2"} <= by_name.keys():
            nitrogens = [by_name["ND1"], by_name["NE2"]]
            if (any(atoms[i]["formal_charge"] > 0 for i in nitrogens)
                    or all(any(atoms[j]["elem"] in _H for j in graph[i]) for i in nitrogens)):
                motif = (1, ("ND1", "NE2"))
            elif selected.intersection(nitrogens) and not any(
                atoms[j]["elem"] in _H for i in nitrogens for j in graph[i]
            ):
                warnings.add(_label(key) + "：未指明组氨酸互变异构或质子化状态，两个环氮的供受体角色仅作候选，未推定带正电。")
        if motif:
            sign, names = motif
            ids = [by_name[name] for name in names if name in by_name]
            if len(ids) == len(names):
                # An explicitly protonated carboxyl oxygen overrides the residue default.
                if sign < 0 and any(atoms[j]["elem"] in _H for i in ids for j in graph[i]):
                    handled.update(ids)
                else:
                    add(ids, sign, "按残基电荷基团识别")
            elif selected.intersection(ids):
                handled.update(ids)
                warnings.add(_label(key) + "：电荷基团坐标不完整，已跳过。")
        for i in sorted(members):
            charge = atoms[i]["formal_charge"]
            if i in handled or not charge or atoms[i]["elem"] not in _NB_ELEMENTS:
                continue
            ids = _resonance_group(i, atoms, graph)
            if all((reskeys[j] if reskeys is not None else _reskey(atoms[j])) == key for j in ids):
                add(ids, 1 if charge > 0 else -1, "按显式形式电荷识别")
    return groups


def summarize(interactions):
    totals = {}
    for row in interactions:
        key = row["a_residue"], row["b_residue"]
        if key not in totals:
            totals[key] = {"a_residue": key[0], "b_residue": key[1], "hbond": 0,
                           "hbond_candidate": 0, "hydrophobic": 0, "salt_bridge": 0,
                           "pi_stacking": 0, "cation_pi": 0, "water_bridge": 0,
                           "water_bridge_candidate": 0, "halogen_bond": 0,
                           "halogen_bond_candidate": 0, "metal_coordination": 0,
                           "hydrophobic_atom_pairs": 0, "min_distance": row["distance"]}
        totals[key]["min_distance"] = min(totals[key]["min_distance"], row["distance"])
        kind = row["type"]
        column = kind + "_candidate" if row["status"] == "candidate" else kind
        totals[key][column] += 1
        if kind == "hydrophobic":
            totals[key]["hydrophobic_atom_pairs"] += len(row["atom_pairs"])
    return [totals[key] for key in sorted(totals)]


def _applicability(rows, selected_residues, uncharged, waters, metals_present=False, metals_by_side=None):
    """Report input limitations independently of the evidence observed in any row."""
    kinds = ("hbond", "hydrophobic", "salt_bridge", "pi_stacking", "cation_pi",
             "water_bridge", "halogen_bond", "metal_coordination")
    result = {kind: {"status": "available", "matched": 0, "candidate": 0, "reasons": []}
              for kind in kinds}
    for row in rows:
        result[row["type"]][row["status"]] += 1
    if metals_by_side is None:
        metals_by_side = {"A": bool(metals_present), "B": bool(metals_present)}
    any_metals = bool(metals_present or any(metals_by_side.values()))
    for side, keys in selected_residues.items():
        if not keys:
            side_has_metal = bool(metals_by_side.get(side))
            reason = {"code": "no_active_target_atoms", "side": side,
                      "message": "目标 {} 在本次过滤后没有可分析的重原子。".format(side)}
            for kind, entry in result.items():
                if kind == "metal_coordination":
                    if side_has_metal:
                        continue
                    entry["status"] = "unavailable"
                    entry["reasons"].append({
                        "code": "no_active_target_atoms", "side": side,
                        "message": "目标 {} 在本次过滤后没有可分析的重原子或金属离子。".format(side),
                    })
                    continue
                entry["status"] = "unavailable"
                entry["reasons"].append(dict(reason))
        residues = [_label(key) for key in sorted(keys & uncharged)]
        if residues:
            examples = "、".join(residues[:5])
            if len(residues) > 5:
                examples += " 等 {} 个残基".format(len(residues))
            for kind, role, label in (("salt_bridge", "charged_group", "带电基团"),
                                      ("cation_pi", "cation", "阳离子")):
                entry = result[kind]
                if entry["status"] == "available":
                    entry["status"] = "limited"
                entry["reasons"].append({
                    "code": "no_nonzero_formal_charge", "side": side, "role": role,
                    "residues": residues,
                    "message": "目标 {} 的 {} 未读到非零形式电荷，无法据此确定这些残基是否提供{}。".format(
                        side, examples, label),
                })
    if not waters:
        result["water_bridge"]["status"] = "unavailable"
        result["water_bridge"]["reasons"].append({
            "code": "no_water_oxygen", "message": "本次水分子范围内没有可用水氧坐标。"})
    if not any_metals:
        result["metal_coordination"]["status"] = "unavailable"
        result["metal_coordination"]["reasons"].append({
            "code": "no_metal_ion", "message": "所选目标中不包含配位金属离子。"})
    return result


def analyze(atoms, bonds, ids_a, ids_b, settings=None, nonzero_scopes=None, *, progress=None, cancel=None):
    """Analyze detached inputs, with optional cooperative progress/cancellation.

    Callbacks run in the calling thread. A caller may pass Event.is_set as
    ``cancel``; cancellation always raises AnalysisCancelled, never partial data.
    Context-local control also reaches ring/water helpers without global state
    leaking between concurrent runs.
    """
    token = _CONTROL.set([progress, cancel, -1, None])
    try:
        return _analyze(atoms, bonds, ids_a, ids_b, settings, nonzero_scopes)
    finally:
        _CONTROL.reset(token)


def _chemical_plan(atoms, bonds, a, b, p, nonzero_scopes, *, shell_only=False):
    """Coordinate-independent chemistry, also used by the trajectory cache.

    Atom normalization validates the first frame. Later cached frames still
    validate every coordinate before substituting their fresh coordinates.
    Geometry-derived aromatic warnings are deliberately absent from this plan.
    """
    warnings = []
    filter_counts = {}
    atoms, graph, reskeys = _prepare(atoms, bonds, a, b, warnings, p["occupancy_policy"],
                                     nonzero_scopes, filter_counts, return_reskeys=True)
    _report(15, "识别化学角色")
    raw_a, raw_b = a, b
    metals_a = {i for i in raw_a.intersection(atoms) if atoms[i]["elem"] in _METALS}
    metals_b = {i for i in raw_b.intersection(atoms) if atoms[i]["elem"] in _METALS}
    a = _selected_endpoints(raw_a, atoms, filter_counts["A"])
    b = _selected_endpoints(raw_b, atoms, filter_counts["B"])
    if not (a or metals_a) or not (b or metals_b):
        warnings.append("过滤水、氢及不可用构象后，至少一侧无可分析的重原子或金属离子。")
    residues = defaultdict(list)
    objects = {}
    for n, (i, atom) in enumerate(atoms.items()):
        if n & 255 == 0:
            _check_cancel()
        rk = reskeys[i]
        objects[i] = atom["object"]
        residues[rk].append(i)
    selected_residues = {"A": {reskeys[i] for i in a}, "B": {reskeys[i] for i in b}}
    nonstandard = {key for key in selected_residues["A"] | selected_residues["B"] if key[-1] not in _AA}
    uncharged = {key for key in nonstandard if not any(atoms[i]["formal_charge"] for i in residues[key])}
    if nonstandard:
        warnings.append("非标准残基与配体的氢键依赖输入原子类型和键连接，盐桥和阳离子–π 的带电基团依赖显式形式电荷。")
        if uncharged:
            examples = "、".join(_label(key) for key in sorted(uncharged)[:5])
            warnings.append("有 {} 个非标准残基未读到非零形式电荷，无法据此判断其溶液电荷状态。"
                            "请核对配体质子化和键级。涉及残基：{}。".format(len(uncharged), examples))
    if any(not graph[i] for i in a | b):
        warnings.append("部分原子缺少键连接，其疏水性质和氢键几何可能无法判定。")

    from .water import water_oxygens
    water_ids = tuple(i for i, _ in water_oxygens(atoms))
    water_h = {
        w: tuple(h for h in graph[w] if atoms[h]["elem"] in _H and reskeys[h] == reskeys[w])
        for w in water_ids
    }
    ordered_a = tuple(sorted(a))
    ordered_b = tuple(sorted(b))

    # Dynamic interface-shell perception (P3): ONLY for single cold analyze()
    # when shell_only=True (never under TrajectoryChemistryCache). Derives the
    # exact shell radius from active settings, falls back to full perception
    # whenever the shell exceeds 50% of endpoints or cutoffs are very large,
    # and preserves every whole-set warning, applicability entry, and count.
    perceive_ids = None
    prefetched_direct = None
    if shell_only and (len(a) + len(b)) >= 512 and (a or metals_a) and (b or metals_b):
        direct_cutoff = max(p["hbond_distance"], p["hydrophobic_distance"], p["halogen_distance"])
        water_span = (math.nextafter(2.0 * p["water_distance"] * (1.0 + 1e-12), math.inf)
                      if water_ids else 0.0)
        shell_ab_radius = max(direct_cutoff, water_span)
        # Skip shell prefilter when water expansion makes the wider grid scan
        # costlier than direct perception on small complexes (e.g. ~1k atoms).
        min_shell_atoms = 2048 if (water_ids and water_span > direct_cutoff) else 512
        if (len(a) + len(b)) >= min_shell_atoms and math.isfinite(shell_ab_radius) and shell_ab_radius <= 20.0:
            half_total = (len(a) + len(b)) // 2
            shell_a, shell_b = set(), set()
            direct_pairs = []
            exceeded = False
            first_pts = [(i, atoms[i]["coord"]) for i in ordered_a]
            second_pts = [(j, atoms[j]["coord"]) for j in ordered_b]
            if first_pts and second_pts:
                scan_radius = math.nextafter(shell_ab_radius * (1.0 + 1e-12), math.inf)
                for i, j, distance in _nearby(first_pts, second_pts, scan_radius):
                    shell_a.add(i)
                    shell_b.add(j)
                    if distance <= direct_cutoff:
                        direct_pairs.append((i, j, distance))
                    if len(shell_a) + len(shell_b) > half_total:
                        exceeded = True
                        break
            if not exceeded and metals_a and second_pts:
                m_radius = math.nextafter(p["metal_distance"] * (1.0 + 1e-12), math.inf)
                if math.isfinite(m_radius):
                    m_pts = [(m, atoms[m]["coord"]) for m in sorted(metals_a)]
                    for _m, j, _d in _nearby(m_pts, second_pts, m_radius):
                        shell_b.add(j)
                        if len(shell_a) + len(shell_b) > half_total:
                            exceeded = True
                            break
            if not exceeded and metals_b and first_pts:
                m_radius = math.nextafter(p["metal_distance"] * (1.0 + 1e-12), math.inf)
                if math.isfinite(m_radius):
                    m_pts = [(m, atoms[m]["coord"]) for m in sorted(metals_b)]
                    for i, _m, _d in _nearby(first_pts, m_pts, m_radius):
                        shell_a.add(i)
                        if len(shell_a) + len(shell_b) > half_total:
                            exceeded = True
                            break
            if not exceeded:
                perceive_ids = shell_a | shell_b
                prefetched_direct = direct_pairs

    if perceive_ids is None:
        histidines = _histidine_roles(atoms, graph, residues)
        target_ids = a | b
    else:
        his_keys = {reskeys[i] for i in perceive_ids if reskeys[i][-1] in _HIS}
        histidines = _histidine_roles(atoms, graph, {k: residues[k] for k in his_keys}) if his_keys else {}
        target_ids = perceive_ids

    roles, hydrophobic = {}, set()
    halogen_acceptors = set()
    metal_donors_a, metal_donors_b = set(), set()
    for n, i in enumerate(target_ids):
        if n & 255 == 0:
            _check_cancel()
        roles[i] = _roles(i, atoms, graph, histidines)
        if _hydrophobic(i, atoms, graph):
            hydrophobic.add(i)
        elem = atoms[i]["elem"]
        if elem in _HALOGEN_ACCEPTORS or elem in _METAL_DONORS:
            if _is_lewis_base_donor(i, atoms, graph, histidines):
                if elem in _HALOGEN_ACCEPTORS and atoms[i]["resn"] not in _WATER:
                    halogen_acceptors.add(i)
                if elem in _METAL_DONORS:
                    if i in a:
                        metal_donors_a.add(i)
                    if i in b:
                        metal_donors_b.add(i)
    polar_a = tuple(i for i in ordered_a if i in roles and (roles[i][0] or roles[i][1]))
    polar_b = tuple(j for j in ordered_b if j in roles and (roles[j][0] or roles[j][1]))
    from .aromatic import _ring_specs, _pi_members
    group_warnings = set()
    ga = _charge_groups(atoms, graph, a, residues, group_warnings, reskeys=reskeys)
    gb = _charge_groups(atoms, graph, b, residues, group_warnings, reskeys=reskeys)
    ring_a = {i for i in a if reskeys[i][-1] not in _AA or reskeys[i][-1] in _AROMATIC_AA}
    ring_b = {i for i in b if reskeys[i][-1] not in _AA or reskeys[i][-1] in _AROMATIC_AA}
    ring_specs = (_ring_specs(atoms, graph, ring_a, residues=residues) if ring_a else (),
                  _ring_specs(atoms, graph, ring_b, residues=residues) if ring_b else ())
    return dict(atoms=atoms, graph=graph, a=a, b=b, warnings=warnings,
                ordered_a=ordered_a, ordered_b=ordered_b,
                polar_a=polar_a, polar_b=polar_b,
                objects=objects,
                reskeys=reskeys,
                water_ids=water_ids, water_h=water_h,
                prefetched_direct=prefetched_direct,
                filter_counts=filter_counts, selected_residues=selected_residues,
                uncharged=uncharged, roles=roles, hydrophobic=hydrophobic,
                exclusions={}, group_warnings=sorted(group_warnings),
                charge_a=[(tuple(ids), sign, note) for ids, sign, _, note in ga],
                charge_b=[(tuple(ids), sign, note) for ids, sign, _, note in gb],
                ring_specs=ring_specs,
                pi_members=(_pi_members(ring_specs[0], ga, atoms),
                            _pi_members(ring_specs[1], gb, atoms)),
                metals_a=metals_a, metals_b=metals_b,
                halogen_acceptors=halogen_acceptors,
                metal_donors_a=metal_donors_a, metal_donors_b=metal_donors_b)


def _analyze(atoms, bonds, ids_a, ids_b, settings=None, nonzero_scopes=None):
    """Return interaction rows, residue summaries, warnings and reproducible cutoffs."""
    _report(0, "准备原子与构象")
    p = _parameters(settings)
    a, b = set(ids_a), set(ids_b)
    if not a or not b:
        raise ValueError("A、B 两个选择都必须包含原子。")
    if a & b:
        raise ValueError("A、B 选择包含重叠原子，请使用互不重叠的选择。")
    cache = _CHEMISTRY_CACHE.get()
    if cache is None:
        plan = _chemical_plan(atoms, bonds, a, b, p, nonzero_scopes, shell_only=True)
        atoms = plan["atoms"]
    else:
        plan, atoms = cache.prepare(atoms, bonds, a, b, p, nonzero_scopes)
    _report(15, "识别化学角色")
    graph, a, b = plan["graph"], plan["a"], plan["b"]
    warnings = list(plan["warnings"])
    filter_counts = {side: dict(counts) for side, counts in plan["filter_counts"].items()}
    selected_residues, uncharged = plan["selected_residues"], plan["uncharged"]
    roles, hydrophobic, exclusions = plan["roles"], plan["hydrophobic"], plan["exclusions"]
    objects, reskeys = plan['objects'], plan['reskeys']
    coord_fn = getattr(atoms, 'coordinate', None)
    coordinate = coord_fn if coord_fn is not None else (lambda aid: atoms[aid]['coord'])

    def excluded(i, j):
        _check_cancel()
        if objects[i] != objects[j]:
            return False
        if i not in exclusions:
            exclusions[i] = _short_paths(i, graph)
        return j in exclusions[i]

    rows = []
    contacts = defaultdict(list)
    cutoff = max(p["hbond_distance"], p["hydrophobic_distance"], p["halogen_distance"])
    very_close = 0
    clashes = []
    _report(25, "计算氢键、卤键与疏水接触")
    prefetched = plan.get("prefetched_direct") if cache is None else None
    if prefetched is not None:
        pair_iter = prefetched
    else:
        points = getattr(atoms, 'points', None)
        if points is None:
            if coord_fn is None:
                first = [(i, atoms[i]['coord']) for i in plan['ordered_a']]
                second = [(j, atoms[j]['coord']) for j in plan['ordered_b']]
            else:
                first = [(i, coord_fn(i)) for i in plan['ordered_a']]
                second = [(j, coord_fn(j)) for j in plan['ordered_b']]
        else:
            first = points(plan['ordered_a'], plan.get('indices_a'))
            second = points(plan['ordered_b'], plan.get('indices_b'))
        pair_iter = _nearby(first, second, cutoff,
                            lambda fraction: _report(25 + 35*fraction, "计算氢键、卤键与疏水接触"))
    for i, j, distance in pair_iter:
        if excluded(i, j):
            continue
        if distance < 1.5:
            very_close += 1
            clashes.append({
                "a_id": i, "b_id": j,
                "a_residue": _label(reskeys[i]), "b_residue": _label(reskeys[j]),
                "a_atom": atoms[i]["name"], "b_atom": atoms[j]["name"],
                "a_elem": atoms[i]["elem"], "b_elem": atoms[j]["elem"],
                "distance": round(distance, 3),
                "a_point": list(coordinate(i)), "b_point": list(coordinate(j)),
            })
        if i in hydrophobic and j in hydrophobic and distance <= p["hydrophobic_distance"]:
            contacts[(reskeys[i], reskeys[j])].append([i, j, distance])
        if distance <= p["hbond_distance"]:
            rows.extend(_hbonds(i, j, distance, roles, atoms, p["hbond_angle"]))
        if distance <= p["halogen_distance"]:
            rows.extend(_halogen_bonds(i, j, distance, atoms, graph, p["halogen_angle"],
                                       plan.get("halogen_acceptors")))
    if prefetched is not None:
        _report(60, "计算氢键、卤键与疏水接触")
    clashes.sort(key=lambda item: (item["distance"], item["a_id"], item["b_id"]))
    if very_close:
        warnings.append("有 {} 对非共价重原子距离小于 1.5 Å；请检查对象叠合、键连接及异常坐标。".format(very_close))
    for pairs in contacts.values():
        _check_cancel()
        pairs.sort(key=lambda v: (v[2], v[0], v[1]))
        i, j, distance = pairs[0]
        rows.append(_row("hydrophobic", "matched", [i], [j], atoms, distance,
                         "显示最近原子对；所有命中原子对保存在明细中。", pairs))
    _report(62, "计算盐桥")
    def positioned_groups(groups):
        return [(list(ids), sign, _center([coordinate(i) for i in ids]), note)
                for ids, sign, note in groups]
    ga, gb = positioned_groups(plan["charge_a"]), positioned_groups(plan["charge_b"])
    warnings.extend(plan["group_warnings"])
    gpoints_a = [(k, g[2]) for k, g in enumerate(ga)]
    gpoints_b = [(k, g[2]) for k, g in enumerate(gb)]
    for ka, kb, distance in _nearby(gpoints_a, gpoints_b, p["salt_distance"]):
        ia, sa, _, na = ga[ka]
        ib, sb, _, nb = gb[kb]
        if sa == sb or any(excluded(i, j) for i in ia for j in ib):
            continue
        pairs = [[i, j, math.dist(coordinate(i), coordinate(j))] for i in ia for j in ib]
        sign_label = {1: "正", -1: "负"}
        note = "异号基团中心距离。A（{}）{}，B（{}）{}。".format(sign_label[sa], na, sign_label[sb], nb)
        row = _row("salt_bridge", "matched", ia, ib, atoms, distance, note, pairs)
        row.update(a_charge_sign=sa, b_charge_sign=sb)
        rows.append(row)
    from .aromatic import aromatic_interactions
    from .water import water_interactions
    waters = [(aid, coordinate(aid)) for aid in plan['water_ids']]
    _report(74, "计算芳香环相互作用")
    rows.extend(aromatic_interactions(atoms, graph, a, b, ga, gb, p, excluded, warnings,
                                      ring_specs=plan["ring_specs"], pi_members=plan['pi_members']))
    _report(88, "计算单水桥与金属配位")
    rows.extend(water_interactions(atoms, graph, a, b, roles, p, excluded, warnings,
                                   waters=waters, water_h=plan.get("water_h"),
                                   polar_a=plan.get("polar_a"), polar_b=plan.get("polar_b")))
    def metal_excluded(m, d):
        _check_cancel()
        if objects[m] != objects[d]:
            return False
        # Direct 1–2 CONECT between metal and donor represents a coordination bond;
        # exclude only 1–3 and 1–4 covalent neighbors within the same object.
        if d in graph[m]:
            return False
        return excluded(m, d)

    metals_a, metals_b = plan.get("metals_a", ()), plan.get("metals_b", ())
    rows.extend(_metal_coordinations(metals_a, plan.get("metal_donors_b", ()), "A", atoms, coordinate,
                                     p["metal_distance"], excluded=metal_excluded))
    rows.extend(_metal_coordinations(metals_b, plan.get("metal_donors_a", ()), "B", atoms, coordinate,
                                     p["metal_distance"], excluded=metal_excluded))
    _report(98, "汇总接触与证据")
    covalent_bonds = []
    seen_cov = set()
    for i in sorted(a):
        for j, order in graph[i].items():
            if j in b and (i, j) not in seen_cov:
                seen_cov.add((i, j))
                dist = math.dist(coordinate(i), coordinate(j))
                is_ss = atoms[i]["elem"] == "S" and atoms[j]["elem"] == "S"
                covalent_bonds.append({
                    "a_id": i, "b_id": j,
                    "a_residue": _label(reskeys[i]), "b_residue": _label(reskeys[j]),
                    "a_atom": atoms[i]["name"], "b_atom": atoms[j]["name"],
                    "a_elem": atoms[i]["elem"], "b_elem": atoms[j]["elem"],
                    "order": order,
                    "kind": "二硫键" if is_ss else "共价键",
                    "distance": round(dist, 3),
                    "a_point": list(coordinate(i)), "b_point": list(coordinate(j)),
                })
    covalent_bonds.sort(key=lambda item: (item["distance"], item["a_id"], item["b_id"]))
    rows.sort(key=lambda r: (r["a_residue"], r["b_residue"], r["type"], r["status"],
                             r["distance"], r["a_ids"], r["b_ids"], r.get("water_id", "")))
    result = {"interactions": rows, "summary": summarize(rows), "warnings": warnings, "parameters": p,
            "applicability": _applicability(rows, selected_residues, uncharged, waters,
                                            bool(metals_a or metals_b),
                                            metals_by_side={"A": metals_a, "B": metals_b}),
            "atom_filter": filter_counts, "clashes": clashes, "covalent_bonds": covalent_bonds}
    _report(100, "计算完成")
    return result
