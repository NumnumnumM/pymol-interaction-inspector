"""Detached, receptor-centred contact comparison. No Qt or PyMOL dependency.

One feature is (object, segi, chain, resi, resn, interaction type, evidence
status). Ligand identifiers deliberately do not occur in that key. A feature
can contain several records; counts and the minimum *reported* distance are
kept separately. These are contact descriptions, never affinity scores.
"""

from collections import Counter
from copy import deepcopy
import csv
import hashlib
import json
from math import isfinite
import os
from pathlib import Path
import tempfile


DISTANCE_DEFINITIONS = {
    "hbond": "donor_acceptor", "hydrophobic": "closest_atom_pair",
    "salt_bridge": "charge_centers", "pi_stacking": "ring_centroids",
    "cation_pi": "cation_center_ring_centroid", "water_bridge": "endpoint_A_endpoint_B",
    "halogen_bond": "halogen_acceptor", "metal_coordination": "metal_donor",
}


class ComparisonError(ValueError):
    """Inputs cannot be compared without an explicit structural mapping."""


def chemical_structure(prepared):
    """Retain all chemistry, including non-contact ligand atoms and bonds."""
    return {"atoms": deepcopy(prepared["atoms"]),
            "bonds": [list(bond) for bond in prepared["bonds"]],
            "ids_a": sorted(prepared["ids_a"]), "ids_b": sorted(prepared["ids_b"]),
            "nonzero_scopes": [list(scope) for scope in sorted(prepared.get("nonzero_scopes", ()))]}


def completed_record(prepared, computed, label):
    """Build a JSON-safe batch record without publishing a PyMOL scene."""
    record = deepcopy(computed)
    record.update(status="complete", label=str(label), state=prepared["state"],
                  selection_a=prepared["selection_a"], selection_b=prepared["selection_b"],
                  water_selection=prepared.get("water_selection"),
                  chemical_structure=chemical_structure(prepared))
    return record


def _atoms(record):
    structure = record.get("chemical_structure") or {}
    atoms = structure.get("atoms")
    if not isinstance(atoms, list):
        raise ComparisonError("缺少完整的受体原子快照，无法核对共同受体。")
    mapping = {atom["id"]: atom for atom in atoms}
    ids = set(structure.get("ids_a", ()))
    if not ids or not ids.issubset(mapping):
        raise ComparisonError("受体选区的原子身份不完整，无法比较。")
    if len(mapping) != len(atoms):
        raise ComparisonError("结构快照包含重复原子身份。")
    return structure, mapping, ids


def receptor_scope(record):
    """Exact source identity, chemistry and coordinates; no guessed alignment.

    Atom IDs are intentionally retained. A reloaded/renumbered receptor must
    be analysed again, even if residue names happen to look identical.
    """
    structure, atoms, ids = _atoms(record)
    selected = [atoms[aid] for aid in sorted(ids)]
    bonds = sorted((min(a, b), max(a, b), order)
                   for a, b, order in structure.get("bonds", ()) if a in ids and b in ids)
    payload = {"state": record.get("state"), "atoms": selected, "bonds": bonds}
    try:
        encoded = json.dumps(payload, ensure_ascii=False, sort_keys=True,
                             allow_nan=False, separators=(",", ":")).encode("utf-8")
    except (TypeError, ValueError) as error:
        raise ComparisonError("受体快照包含无效数据。") from error
    return hashlib.sha256(encoded).hexdigest()


def contact_fingerprint(record):
    """Aggregate original row indices by receptor residue, kind and status."""
    _structure, atoms, selected = _atoms(record)
    if not isinstance(record.get("interactions"), (list, tuple)):
        raise ComparisonError("缺少完整接触记录，不能视为零接触结果。")
    groups = {}
    for index, row in enumerate(record["interactions"]):
        kind, status = row["type"], row["status"]
        if status not in ("matched", "candidate"):
            raise ComparisonError("接触记录的证据状态无效。")
        ids = row.get("a_ids") or ()
        if not ids or any(aid not in atoms for aid in ids):
            raise ComparisonError("接触记录缺少受体原子身份。")
        receptor_ids = set(ids) & selected
        if not receptor_ids:
            raise ComparisonError("接触记录不属于共同的受体 A 选区。")
        residues = {tuple(str(atoms[aid].get(field, "")) for field in
                          ("object", "segi", "chain", "resi", "resn")) for aid in receptor_ids}
        distance = row.get("distance")
        if not isinstance(distance, (int, float)) or not isfinite(distance) or distance < 0:
            raise ComparisonError("接触记录的距离无效。")
        for residue in residues:
            key = residue + (str(kind), str(status))
            group = groups.setdefault(key, {"count": 0, "nearest_distance": None, "rows": []})
            group["count"] += 1
            group["rows"].append(index)
            nearest = group["nearest_distance"]
            group["nearest_distance"] = float(distance) if nearest is None else min(nearest, float(distance))
    return groups


def build_comparison(records, reference_index=0):
    """Compare completed tasks, retaining errors/cancellations as missing data.

    A changed receptor or rule set marks that task incomparable; it is never
    interpreted as a ligand with zero contacts. A failed reference raises.
    """
    if not 0 <= reference_index < len(records):
        raise ComparisonError("请选择一个已完成的参考配体。")
    reference = records[reference_index]
    if reference.get("status") != "complete":
        raise ComparisonError("参考配体尚未成功完成，无法比较。")
    scope = receptor_scope(reference)
    reference_groups = contact_fingerprint(reference)
    reference_keys = set(reference_groups)
    entries, all_keys = [], set(reference_keys)
    for index, record in enumerate(records):
        entry = {"index": index, "label": record.get("label", str(index + 1)),
                 "status": record.get("status", "error"), "comparable": False,
                 "reason": record.get("error", ""), "fingerprint": {},
                 "retained": [], "new": [], "lost": []}
        if entry["status"] == "complete":
            try:
                groups = contact_fingerprint(record)
                counts = Counter(row["status"] for row in record.get("interactions", ()))
                entry.update(matched_rows=counts["matched"], candidate_rows=counts["candidate"],
                             matched_sites=sum(key[-1] == "matched" for key in groups),
                             candidate_sites=sum(key[-1] == "candidate" for key in groups))
                if receptor_scope(record) != scope:
                    raise ComparisonError("受体 A 的对象、原子身份、选区、状态或坐标不同；未进行结构对齐。")
                if record.get("parameters") != reference.get("parameters"):
                    raise ComparisonError("分析参数不同，无法直接比较。")
                keys = set(groups)
                entry.update(comparable=True, fingerprint=groups,
                             retained=sorted(keys & reference_keys), new=sorted(keys - reference_keys),
                             lost=sorted(reference_keys - keys))
                all_keys.update(keys)
            except (ComparisonError, KeyError, TypeError, ValueError) as error:
                entry["reason"] = str(error)
        entries.append(entry)
    return {"reference_index": reference_index, "entries": entries,
            "keys": sorted(all_keys), "reference_fingerprint": reference_groups}


def unreferenced_comparison(records, reason="没有成功完成的参考配体。"):
    """A summary remains exportable even when every task failed/cancelled."""
    entries = []
    for index, record in enumerate(records):
        entry = dict(index=index, label=record.get("label", str(index + 1)),
                     status=record.get("status", "error"), comparable=False,
                     reason=record.get("error") or reason, fingerprint={}, retained=[], new=[], lost=[])
        if entry["status"] == "complete":
            try:
                groups = contact_fingerprint(record)
                counts = Counter(row["status"] for row in record.get("interactions", ()))
                entry.update(matched_rows=counts["matched"], candidate_rows=counts["candidate"],
                             matched_sites=sum(key[-1] == "matched" for key in groups),
                             candidate_sites=sum(key[-1] == "candidate" for key in groups))
            except (ComparisonError, KeyError, TypeError, ValueError) as error:
                entry["reason"] = str(error)
        entries.append(entry)
    return dict(reference_index=None, entries=entries, keys=[], reference_fingerprint={})


def _distance(value):
    return "" if value is None else format(value, ".4f")


def _write_detailed_summary_csv(records, comparison, stream):
    fields = ("task", "ligand", "task_status", "comparable", "error", "reference",
              "matched_records", "candidate_records", "matched_features", "candidate_features",
              "retained_features", "new_features", "lost_features", "state", "receptor_selection",
              "ligand_selection", "parameters_json")
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    for entry, record in zip(comparison["entries"], records):
        valid = entry["comparable"]
        writer.writerow(dict(task=entry["index"] + 1, ligand=entry["label"], task_status=entry["status"],
                             comparable=valid, error=entry["reason"],
                             reference=entry["index"] == comparison["reference_index"],
                             matched_records=entry.get("matched_rows", ""),
                             candidate_records=entry.get("candidate_rows", ""),
                             matched_features=entry.get("matched_sites", ""),
                             candidate_features=entry.get("candidate_sites", ""),
                             retained_features=len(entry["retained"]) if valid else "",
                             new_features=len(entry["new"]) if valid else "",
                             lost_features=len(entry["lost"]) if valid else "",
                             state=record.get("state", ""), receptor_selection=record.get("selection_a", ""),
                             ligand_selection=record.get("selection_b", ""),
                             parameters_json=json.dumps(record.get("parameters", {}), ensure_ascii=False, sort_keys=True)))


def _write_detailed_matrix_csv(records, comparison, stream):
    """Feature matrix: absent=0 only for successful, comparable tasks.

    Header task numbers disambiguate duplicate labels. Each feature reports
    its distance definition: a water-bridge distance is endpoint separation,
    and a salt-bridge distance is a centre distance, not a nearest atom pair.
    """
    fields = ["object", "segi", "chain", "resi", "resn", "interaction_type", "evidence_status", "distance_definition"]
    suffixes = ("label", "task_status", "comparison_status", "record_count", "minimum_reported_distance_A", "change")
    for entry in comparison["entries"]:
        fields.extend("task_{}_{}".format(entry["index"] + 1, suffix) for suffix in suffixes)
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    for key in comparison["keys"]:
        row = dict(zip(fields[:7], key))
        row["distance_definition"] = DISTANCE_DEFINITIONS.get(key[-2], "reported_contact_distance")
        for entry in comparison["entries"]:
            prefix = "task_{}_".format(entry["index"] + 1)
            row[prefix + "label"] = entry["label"]
            row[prefix + "task_status"] = entry["status"]
            row[prefix + "comparison_status"] = "comparable" if entry["comparable"] else entry["reason"] or "unavailable"
            if entry["comparable"]:
                feature = entry["fingerprint"].get(key)
                row[prefix + "record_count"] = feature["count"] if feature else 0
                row[prefix + "minimum_reported_distance_A"] = _distance(feature["nearest_distance"]) if feature else ""
                row[prefix + "change"] = ("retained" if key in entry["retained"] else
                                            "new" if key in entry["new"] else "lost" if key in entry["lost"] else "absent")
        writer.writerow(row)


def write_summary_csv(records, comparison, stream, detailed=False):
    """Compact task counts by default; detailed mode retains source settings."""
    if detailed:
        return _write_detailed_summary_csv(records, comparison, stream)
    fields = ("ligand", "status", "reference", "matched_records", "candidate_records",
              "retained_features", "new_features", "lost_features", "error")
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    for entry in comparison["entries"]:
        valid = entry["comparable"]
        status = entry["status"]
        if status == "complete" and not valid:
            status = "incomparable"
        writer.writerow(dict(ligand=entry["label"], status=status,
                             reference=entry["index"] == comparison["reference_index"],
                             matched_records=entry.get("matched_rows", ""),
                             candidate_records=entry.get("candidate_rows", ""),
                             retained_features=len(entry["retained"]) if valid else "",
                             new_features=len(entry["new"]) if valid else "",
                             lost_features=len(entry["lost"]) if valid else "",
                             error=entry["reason"]))


def _identity_columns(keys):
    """Add scope columns only when short residue/chain identity collides."""
    objects, segments = {}, {}
    for obj, segi, chain, resi, resn, _kind, _status in keys:
        objects.setdefault((chain, resi, resn), set()).add(obj)
        segments.setdefault((obj, chain, resi, resn), set()).add(segi)
    return (["object"] if any(len(values) > 1 for values in objects.values()) else []) + \
           (["segi"] if any(len(values) > 1 for values in segments.values()) else [])


def _task_column(entry, reference_index):
    return "{} · {}{}".format(entry["index"] + 1, entry["label"],
                             " [reference]" if entry["index"] == reference_index else "")


def _unavailable_value(entry):
    if entry["status"] == "complete":
        return "INCOMPARABLE"
    return {"error": "ERROR", "cancelled": "CANCELLED", "pending": "PENDING",
            "running": "RUNNING"}.get(entry["status"], "UNAVAILABLE")


def write_matrix_csv(records, comparison, stream, detailed=False):
    """One integer count per ligand, with missing tasks explicitly marked.

    Evidence statuses have distinct rows. Object/segment names appear only
    when a short residue label and chain cannot distinguish receptor residues.
    Full geometry, distance definitions and task provenance remain available
    through the detailed export.
    """
    if detailed:
        return _write_detailed_matrix_csv(records, comparison, stream)
    scope_fields = _identity_columns(comparison["keys"])
    task_fields = [_task_column(entry, comparison["reference_index"]) for entry in comparison["entries"]]
    fields = ["residue", "chain", *scope_fields, "interaction_type", "evidence_status", *task_fields]
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    for key in comparison["keys"]:
        obj, segi, chain, resi, resn, kind, status = key
        row = dict(residue="{} {}".format(resn, resi).strip(), chain=chain,
                   interaction_type=kind, evidence_status=status)
        if "object" in scope_fields:
            row["object"] = obj
        if "segi" in scope_fields:
            row["segi"] = segi
        for entry, field in zip(comparison["entries"], task_fields):
            if entry["comparable"]:
                feature = entry["fingerprint"].get(key)
                row[field] = feature["count"] if feature else 0
            else:
                row[field] = _unavailable_value(entry)
        writer.writerow(row)


def export_comparison(records, comparison, path, matrix=False, detailed=False):
    """Replace only after a complete UTF-8/BOM CSV has been written safely."""
    target = Path(path).expanduser().absolute()
    if target.suffix.lower() != ".csv":
        raise ValueError("请选择 .csv 文件。")
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8-sig", newline="",
                                         dir=target.parent, delete=False) as stream:
            temporary = stream.name
            (write_matrix_csv if matrix else write_summary_csv)(records, comparison, stream,
                                                               detailed=detailed)
        os.replace(temporary, target)
    finally:
        if temporary and os.path.exists(temporary):
            os.unlink(temporary)
    return str(target)
