"""Detached peptide/protein chemistry for a shape-and-contact drawing.

Only the supplied snapshot is read. The CA contour is a rigid PCA projection;
chemical fragments use the existing graph layout, never experimental distances
to guess missing bonds. Callers pass ``prepare_chemical_structure`` output so
the drawing and the analysis share their conformer/occupancy policy.
"""

from collections import Counter, defaultdict
from copy import deepcopy
import math
import re

from .ligand_layout import _AA, _H, layout_molecule, residue_key


def _atoms(structure):
    source = structure.get("atoms", []) if isinstance(structure, dict) else []
    return list(source.values()) if isinstance(source, dict) else list(source)


def _heavy(atom):
    return str(atom.get("elem", "")).upper() not in _H


def _protein(atom):
    return bool(atom.get("is_protein")) or str(atom.get("resn", "")).upper() in _AA


def _chain(atom):
    return tuple(str(atom.get(key) or "") for key in ("object", "segi", "chain"))


def _natural_resi(value):
    match = re.fullmatch(r"([+-]?\d+)(.*)", str(value))
    return (0, int(match[1]), match[2]) if match else (1, 0, str(value))


def _residue_sort(members):
    # PyMOL atom indices retain the source residue order, including insertion
    # codes and unusual/nonmonotonic numbering. Natural numbering is a fallback
    # only for synthetic/legacy snapshots without source atom indices.
    indices = [a["index"] for a in members
               if isinstance(a.get("index"), int) and not isinstance(a["index"], bool)]
    first = members[0]
    return ((0, min(indices), "") if indices else
            (1, _natural_resi(first.get("resi", "")), str(first.get("resn", ""))))


def _group_residues(atoms):
    grouped = defaultdict(list)
    for atom in atoms:
        if _heavy(atom):
            grouped[residue_key(atom)].append(atom)
    return dict(grouped)


def peptide_candidates(structure, *, include_atoms=True):
    """Selected multi-residue protein chains, complete within the snapshot.

    Target B candidates precede target A candidates. Identity includes object,
    segment, chain and target side: chains called ``A`` in distinct complexes
    cannot accidentally share a contour. Unselected context residues are not
    added to a partially selected target.

    The selector only needs chain identity and residue order. It can omit atom
    copies until a drawing is requested; model construction reads chemistry
    from its independently detached structure, never from candidate atoms.
    """
    if not isinstance(structure, dict):
        return []
    source = _atoms(structure)
    grouped = _group_residues(source)
    result = []
    for side in ("B", "A"):
        selected = {str(key) for key in structure.get("ids_" + side.lower(), [])}
        selected_residues = {residue_key(a) for a in source if str(a.get("id")) in selected}
        chains = defaultdict(list)
        for key, members in grouped.items():
            if key in selected_residues and any(_protein(a) for a in members):
                chains[_chain(members[0])].append(key)
        for identity, keys in sorted(chains.items()):
            if len(keys) < 2:
                continue
            keys.sort(key=lambda key: (_residue_sort(grouped[key]), key))
            obj, segi, chain = identity
            segment = " · 片段 " + segi if segi and segi != chain else ""
            label = "{} · {}链{} · {} 残基 · 目标 {}".format(
                obj, (chain + " ") if chain else "未命名", segment, len(keys), side)
            candidate = {"key": "peptide:{}:{}".format(side, repr(identity)),
                         "label": label, "kind": "peptide", "side": side,
                         "object": obj, "segi": segi, "chain": chain,
                         "residue_keys": keys}
            if include_atoms:
                candidate["atoms"] = [deepcopy(a) for key in keys for a in grouped[key]]
            result.append(candidate)
    return result


def _order_map(grouped):
    chains = defaultdict(list)
    for key, members in grouped.items():
        if any(_protein(a) for a in members):
            chains[_chain(members[0])].append(key)
    order = {}
    for keys in chains.values():
        keys.sort(key=lambda key: (_residue_sort(grouped[key]), key))
        order.update((key, index) for index, key in enumerate(keys))
    return order


def _peptide_bond(a, b, order, sequence):
    if _chain(a) != _chain(b) or order != 1:
        return False
    ka, kb = residue_key(a), residue_key(b)
    if ka not in sequence or kb not in sequence:
        return False
    return ((a.get("name") == "C" and b.get("name") == "N" and sequence[kb] - sequence[ka] == 1)
            or (a.get("name") == "N" and b.get("name") == "C" and sequence[ka] - sequence[kb] == 1))


def _components(atoms, bonds):
    graph = {str(a["id"]): set() for a in atoms}
    for a, b, _order in bonds:
        graph[a].add(b)
        graph[b].add(a)
    remaining, components = set(graph), []
    while remaining:
        pending = [min(remaining)]
        component = set(pending)
        while pending:
            for other in graph[pending.pop()]:
                if other not in component:
                    component.add(other)
                    pending.append(other)
        remaining -= component
        components.append(sorted(component))
    return sorted(components, key=lambda component: (-len(component), component[0]))


def _fragment(key, members, bonds, by_id, sequence):
    atom_ids = {str(a["id"]) for a in members}
    internal = [list(bond) for bond in bonds if bond[0] in atom_ids and bond[1] in atom_ids]
    drawing = layout_molecule(members, internal)
    ports, other = [], []
    for a, b, order in bonds:
        if (a in atom_ids) == (b in atom_ids):
            continue
        inside_id, outside_id = (a, b) if a in atom_ids else (b, a)
        inside, outside = by_id[inside_id], by_id[outside_id]
        connection = {"inside": inside_id, "outside": deepcopy(outside), "order": order}
        if _peptide_bond(inside, outside, order, sequence):
            ports.append(connection)
        else:
            sulfur = (inside.get("elem") == outside.get("elem") == "S"
                      and inside.get("name") == outside.get("name") == "SG" and order == 1)
            connection.update(classification=("disulfide_source_connection" if sulfur
                                              else "other_external_source_connection"),
                              insideAtom=deepcopy(inside))
            other.append(connection)
    warnings = [{"code": "chemical_layout", "message": text} for text in drawing["warnings"]]
    if drawing["isolated"]:
        warnings.append({"code": "isolated_atoms", "atomIds": list(drawing["isolated"])})
    first = members[0]
    return {"atoms": deepcopy(members), "bonds": internal,
            "positions": dict(drawing["positions"]), "ports": ports,
            "otherExternalConnections": other, "isolated": list(drawing["isolated"]),
            "components": _components(members, internal), "warnings": warnings,
            "rings": deepcopy(drawing["rings"]), "backend": drawing["backend"],
            "residueKey": key, "resn": first.get("resn", ""), "resi": first.get("resi", ""),
            "object": first.get("object", ""), "segi": first.get("segi", ""),
            "chain": first.get("chain", "")}


def _projection(coords):
    """Return [minor, major] PCA coordinates without an optional numpy import."""
    if not coords:
        return [], [0., 0.]
    mean = [sum(p[i] for p in coords) / len(coords) for i in range(3)]
    centered = [[p[i] - mean[i] for i in range(3)] for p in coords]
    covariance = [[sum(p[i] * p[j] for p in centered) for j in range(3)] for i in range(3)]
    vectors = [[float(i == j) for j in range(3)] for i in range(3)]
    for _iteration in range(48):
        p, q = max(((0, 1), (0, 2), (1, 2)), key=lambda pair: abs(covariance[pair[0]][pair[1]]))
        if abs(covariance[p][q]) < 1e-12:
            break
        angle = .5 * math.atan2(2 * covariance[p][q], covariance[q][q] - covariance[p][p])
        co, si = math.cos(angle), math.sin(angle)
        pp, qq, pq = covariance[p][p], covariance[q][q], covariance[p][q]
        for k in range(3):
            if k not in (p, q):
                kp, kq = covariance[k][p], covariance[k][q]
                covariance[k][p] = covariance[p][k] = co * kp - si * kq
                covariance[k][q] = covariance[q][k] = si * kp + co * kq
            vp, vq = vectors[k][p], vectors[k][q]
            vectors[k][p], vectors[k][q] = co * vp - si * vq, si * vp + co * vq
        covariance[p][p] = co * co * pp - 2 * co * si * pq + si * si * qq
        covariance[q][q] = si * si * pp + 2 * co * si * pq + co * co * qq
        covariance[p][q] = covariance[q][p] = 0.
    order = sorted(range(3), key=lambda i: (-covariance[i][i], i))
    basis = [[vectors[i][j] for i in range(3)] for j in (order[1], order[0])]
    # Canonical signs make the picture stable across tiny solver differences.
    for vector in basis:
        largest = max(range(3), key=lambda i: abs(vector[i]))
        if vector[largest] < 0:
            vector[:] = [-v for v in vector]
    projection = [[sum(p[i] * vector[i] for i in range(3)) for vector in basis] for p in centered]
    if len(projection) > 1 and projection[-1][1] < projection[0][1]:
        for point in projection:
            point[1] = -point[1]
    total = sum(max(0., covariance[i][i]) for i in range(3))
    variance = [max(0., covariance[j][j]) / total if total else 0. for j in order[:2]]
    return projection, variance


def _finite_coord(atom):
    try:
        coord = [float(v) for v in atom.get("coord", [])]
    except (ValueError, TypeError):
        return None
    return coord if len(coord) == 3 and all(math.isfinite(v) for v in coord) else None


def _outline(keys, grouped, bonds, by_id, sequence):
    connections = set()
    for a, b, order in bonds:
        if _peptide_bond(by_id[a], by_id[b], order, sequence):
            connections.add(frozenset((residue_key(by_id[a]), residue_key(by_id[b]))))
    outline, warnings, previous, segment = [], [], None, -1
    for key in keys:
        members = grouped[key]
        choices = [a for a in members if a.get("name") == "CA" and a.get("elem") == "C"
                   and _finite_coord(a) is not None]
        if not choices:
            warnings.append({"code": "missing_ca", "residueKey": key,
                             "message": "{} 缺少可用 Cα；轮廓在此断开。".format(key)})
            previous = None
            continue
        choices.sort(key=lambda a: (a.get("index", 0), str(a["id"])))
        if len(choices) > 1:
            warnings.append({"code": "multiple_ca", "residueKey": key,
                             "message": "同一残基有多个 Cα，轮廓使用源序号最小者。"})
        atom = choices[0]
        disconnected = previous is None or frozenset((previous, key)) not in connections
        if disconnected:
            segment += 1
            if previous is not None:
                warnings.append({"code": "chain_break", "from": previous, "to": key,
                                 "message": "相邻残基没有源肽键，轮廓不跨越该间断。"})
        first = members[0]
        outline.append({"key": key, "residueKey": key, "resn": first.get("resn", ""),
                        "resi": first.get("resi", ""), "chain": first.get("chain", ""),
                        "coord": _finite_coord(atom), "atom_id": str(atom["id"]),
                        "segment": segment, "break_before": disconnected})
        previous = key
    projection, variance = _projection([entry["coord"] for entry in outline])
    for entry, point in zip(outline, projection):
        entry["point"] = point
    if outline and not any(variance):
        warnings.append({"code": "degenerate_projection", "message": "Cα 坐标重合，无法形成可辨的主链轮廓。"})
    return outline, variance, warnings


def build_peptide_model(structure, rows, candidate, visible_indices=None):
    """Build all chemical fragments and exact source-indexed peptide contacts.

    Stable contact numbers are assigned *before* the visible-index filter.
    ``ligand_atom_pairs`` always uses (ligand, receptor, distance), independent
    of whether the chosen peptide is analysis target A or B. Source row fields
    remain unchanged. Missing endpoint chemistry raises rather than dropping a
    contact or inventing a substitute atom.
    """
    if not isinstance(structure, dict) or candidate.get("side") not in ("A", "B"):
        raise ValueError("多肽结构快照或目标身份无效。")
    # Only the ID is normalized in this temporary index. Retained fragments
    # and external atom references are detached below; copying every nested
    # coordinate in the unretained protein context would do that work twice.
    source = [dict(a) for a in _atoms(structure) if _heavy(a)]
    for atom in source:
        atom["id"] = str(atom["id"])
    by_id = {a["id"]: a for a in source}
    if len(by_id) != len(source):
        raise ValueError("多肽结构快照包含重复原子 ID。")
    grouped = _group_residues(source)
    keys = list(candidate.get("residue_keys", []))
    if len(keys) < 2 or len(set(keys)) != len(keys) or any(key not in grouped for key in keys):
        raise ValueError("多肽候选的残基已缺失或不完整，请重新分析。")
    identities = {_chain(grouped[key][0]) for key in keys}
    if len(identities) != 1:
        raise ValueError("一个多肽轮廓不能合并不同对象、片段或链。")
    keys.sort(key=lambda key: (_residue_sort(grouped[key]), key))
    keyset, key_order = set(keys), {key: index for index, key in enumerate(keys)}
    sequence = _order_map(grouped)
    bonds = [(str(b[0]), str(b[1]), b[2]) for b in structure.get("bonds", [])
             if len(b) >= 3 and str(b[0]) in by_id and str(b[1]) in by_id and str(b[0]) != str(b[1])]
    side = candidate["side"].lower()
    other = "a" if side == "b" else "b"
    selected = []
    for index, original in enumerate(rows):
        ligand_key = original.get(side + "_residue")
        if ligand_key not in keyset:
            continue
        receptor_key = original.get(other + "_residue")
        if receptor_key not in grouped:
            raise ValueError("接触 {} 缺少受体残基化学快照，请重新分析。".format(index + 1))
        row = deepcopy(original)
        row.update(index=index, id=index, aFragment=row["a_residue"], bFragment=row["b_residue"],
                   ligandFragment=ligand_key, receptorFragment=receptor_key,
                   ligand_ids=[str(i) for i in row.get(side + "_ids", [])],
                   receptor_ids=[str(i) for i in row.get(other + "_ids", [])], ligand_side=candidate["side"])
        for prefix, key in (("ligand", ligand_key), ("receptor", receptor_key)):
            expected = {a["id"] for a in grouped[key]}
            if not row[prefix + "_ids"] or not set(row[prefix + "_ids"]) <= expected:
                raise ValueError("接触 {} 的原子与来源残基不一致，请重新分析。".format(index + 1))
        row["ligand_atom_pairs"] = [[str(pair[1] if side == "b" else pair[0]),
                                     str(pair[0] if side == "b" else pair[1]),
                                     *deepcopy(list(pair[2:]))]
                                    for pair in row.get("atom_pairs", []) if len(pair) >= 2]
        if any(pair[0] not in {a["id"] for a in grouped[ligand_key]}
               or pair[1] not in {a["id"] for a in grouped[receptor_key]}
               for pair in row["ligand_atom_pairs"]):
            raise ValueError("接触 {} 的原子对与来源残基不一致，请重新分析。".format(index + 1))
        selected.append(row)
    selected.sort(key=lambda row: (key_order[row["ligandFragment"]],
                  row["receptorFragment"],
                  ("hbond", "hydrophobic", "salt_bridge", "pi_stacking", "cation_pi",
                   "water_bridge", "halogen_bond", "metal_coordination").index(row["type"])
                  if row.get("type") in ("hbond", "hydrophobic", "salt_bridge", "pi_stacking",
                                         "cation_pi", "water_bridge", "halogen_bond", "metal_coordination") else 99,
                  row["index"]))
    for number, row in enumerate(selected, 1):
        row["number"] = number
    visible = None if visible_indices is None else set(visible_indices)
    shown = [row for row in selected if visible is None or row["index"] in visible]
    required = {row[field] for row in shown for field in ("ligandFragment", "receptorFragment")}
    fragments = {key: _fragment(key, grouped[key], bonds, by_id, sequence) for key in sorted(required)}
    for fragment in fragments.values():
        fragment["isolatedContactReferences"] = [
            {"atomId": atom_id, "atom": deepcopy(by_id[atom_id]),
             "contactIds": [row["index"] for row in shown
                            if atom_id in row["ligand_ids"] + row["receptor_ids"]
                            or any(atom_id in pair[:2] for pair in row["ligand_atom_pairs"])],
             "status": "no_supplied_internal_residue_bond"}
            for atom_id in fragment["isolated"]]
    outline, variance, warnings = _outline(keys, grouped, bonds, by_id, sequence)
    for fragment in fragments.values():
        # A single-atom ion has no internal bond by definition. In contrast,
        # an isolated contact atom inside a larger residue must stay explicit
        # and visible; neither the drawing nor the caption repairs its graph.
        references = [r for r in fragment["isolatedContactReferences"] if r["contactIds"]]
        if len(fragment["atoms"]) <= 1 or not references:
            continue
        names = "/".join(r["atom"].get("name", str(r["atomId"])) for r in references)
        message = "{} {} 的 {} 在多原子片段中没有残基内源连接；接触已保留，未补造化学键。".format(
            fragment["resn"], fragment["resi"], names)
        carbon = next((a for a in fragment["atoms"] if a.get("name") == "C"), None)
        distances = []
        for ref in references:
            atom = ref["atom"]
            if atom.get("name") == "O" and carbon is not None:
                c, o = _finite_coord(carbon), _finite_coord(atom)
                if c is not None and o is not None:
                    distance = math.sqrt(sum((a - b) ** 2 for a, b in zip(c, o)))
                    if distance > 10:
                        distances.append({"a": carbon["id"], "b": atom["id"], "distance": distance})
                        message += " 原结构中同残基 C–O 距离为 {:.2f} Å，请核对来源坐标。".format(distance)
        contact_ids = sorted({i for ref in references for i in ref["contactIds"]})
        warnings.append({"code": "isolated_contact_endpoint", "residueKey": fragment["residueKey"],
                         "atomIds": [r["atomId"] for r in references], "contactIndices": contact_ids,
                         "sourceDistances": distances, "message": message})
        for row in shown:
            if row["index"] in contact_ids:
                row["source_warning"] = True
                row.setdefault("source_warnings", []).append(message)
    sites = [{"key": key, "residueKey": key, "resi": grouped[key][0].get("resi", ""),
              "resn": grouped[key][0].get("resn", ""),
              "rows": [row["index"] for row in shown if row["ligandFragment"] == key]}
             for key in keys if any(row["ligandFragment"] == key for row in shown)]
    return {"candidate": deepcopy(candidate), "outline": outline, "projection": "CA PCA 2D",
            "variance": variance, "fragments": fragments, "rows": shown, "sites": sites,
            "residueToFragment": {key: key for key in required}, "warnings": warnings,
            "all_contact_indices": [row["index"] for row in selected],
            "summary": {"interactions": len(shown), "totalInteractions": len(selected),
                        "residuePairs": len({(row["a_residue"], row["b_residue"]) for row in shown}),
                        "peptideSites": len(sites), "peptideResidues": len(keys),
                        "receptorResidues": len({row["receptorFragment"] for row in shown}),
                        "types": dict(Counter(row["type"] for row in shown))}}
