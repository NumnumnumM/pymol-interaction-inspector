"""Portable, explicit JSON projects. No pickle, scripts or external file loading."""
from datetime import datetime, timezone
import hashlib
import json
from math import isfinite
import os
from pathlib import Path
import tempfile

from .engine import _parameters

FORMAT = "interaction-inspector-project"
SCHEMA = 1
SCHEMA_V2 = 2
MAX_BYTES = 128 * 1024 * 1024
KINDS = {"hbond", "hydrophobic", "salt_bridge", "pi_stacking", "cation_pi",
         "water_bridge", "halogen_bond", "metal_coordination"}
_PLAIN_IMMUTABLE = {str, bool, int, type(None)}
_ATOM_ID_KEYS = ("object", "elem", "name", "resn", "resi", "chain", "segi")


class ProjectError(ValueError):
    pass


def json_data(value, depth=0):
    """Convert sets/tuples while rejecting live objects and nonfinite values."""
    if depth > 80:
        raise ProjectError("项目数据嵌套过深。")
    kind = type(value)
    if kind in _PLAIN_IMMUTABLE:
        return value
    if kind is float:
        if not isfinite(value):
            raise ProjectError("项目包含非有限数值。")
        return value
    if kind is dict:
        out = {}
        for k, v in value.items():
            if type(k) is not str:
                raise ProjectError("项目字典键必须是字符串。")
            out[k] = json_data(v, depth + 1)
        return out
    if kind in (list, tuple, set, frozenset):
        items = sorted(value, key=repr) if kind in (set, frozenset) else value
        return [json_data(v, depth + 1) for v in items]
    if isinstance(value, bool):
        return bool(value)
    if isinstance(value, int):
        return int(value)
    if isinstance(value, float):
        if not isfinite(value):
            raise ProjectError("项目包含非有限数值。")
        return float(value)
    if isinstance(value, str):
        return str(value)
    if isinstance(value, dict):
        if not all(isinstance(k, str) for k in value):
            raise ProjectError("项目字典键必须是字符串。")
        return {k: json_data(v, depth + 1) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        items = sorted(value, key=repr) if isinstance(value, (set, frozenset)) else value
        return [json_data(v, depth + 1) for v in items]
    raise ProjectError("项目不能保存运行时对象：" + type(value).__name__)


def _verify_json_safe(value, depth=0):
    """Zero-allocation verification that ``value`` is plain finite JSON data."""
    if depth > 80:
        raise ProjectError("项目数据嵌套过深。")
    kind = type(value)
    if kind in _PLAIN_IMMUTABLE:
        return
    if kind is float:
        if not isfinite(value):
            raise ProjectError("项目包含非有限数值。")
        return
    if kind is dict:
        for k, v in value.items():
            if type(k) is not str:
                raise ProjectError("项目字典键必须是字符串。")
            _verify_json_safe(v, depth + 1)
        return
    if kind in (list, tuple, set, frozenset):
        for v in value:
            _verify_json_safe(v, depth + 1)
        return
    if isinstance(value, (bool, int, str)):
        return
    if isinstance(value, float):
        if not isfinite(value):
            raise ProjectError("项目包含非有限数值。")
        return
    if isinstance(value, dict):
        for k, v in value.items():
            if not isinstance(k, str):
                raise ProjectError("项目字典键必须是字符串。")
            _verify_json_safe(v, depth + 1)
        return
    if isinstance(value, (list, tuple, set, frozenset)):
        for v in value:
            _verify_json_safe(v, depth + 1)
        return
    raise ProjectError("项目不能保存运行时对象：" + type(value).__name__)


def _point(value, count=3):
    if type(value) not in (list, tuple) or len(value) != count:
        if not isinstance(value, (list, tuple)) or len(value) != count:
            return False
    for v in value:
        tv = type(v)
        if tv is int:
            continue
        if tv is float:
            if not isfinite(v):
                return False
            continue
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not isfinite(v):
            return False
    return True


def validate_result(result):
    if not isinstance(result, dict):
        raise ProjectError("缺少分析结果。")
    if (not isinstance(result.get("parameters"), dict)
            or any(not isinstance(result.get(key), str) or not result[key] for key in ("name", "selection_a", "selection_b"))
            or not isinstance(result.get("warnings"), list)
            or not all(isinstance(value, str) for value in result["warnings"])
            or not isinstance(result.get("summary"), list)):
        raise ProjectError("项目缺少完整的参数、来源或结果摘要。")
    structure = result.get("chemical_structure", {})
    atoms, bonds = structure.get("atoms"), structure.get("bonds")
    if not isinstance(atoms, list) or not atoms or len(atoms) > 300000:
        raise ProjectError("项目原子快照为空或超过上限。")
    ids = set()
    id_keys = _ATOM_ID_KEYS
    for atom in atoms:
        if type(atom) is not dict and not isinstance(atom, dict):
            raise ProjectError("项目原子身份重复或坐标无效。")
        aid = atom.get("id")
        if type(aid) is not str or not aid or aid in ids or not _point(atom.get("coord")):
            raise ProjectError("项目原子身份重复或坐标无效。")
        if not all(type(atom.get(k)) is str for k in id_keys):
            raise ProjectError("项目原子缺少必要的结构身份。")
        idx = atom.get("index")
        if type(idx) is not int or idx <= 0:
            if isinstance(idx, bool) or not isinstance(idx, int) or idx <= 0:
                raise ProjectError("项目原子序号无效。")
        ids.add(aid)
    ids_a = structure.get("ids_a")
    ids_b = structure.get("ids_b")
    if not isinstance(ids_a, list) or not ids_a or not isinstance(ids_b, list) or not ids_b:
        raise ProjectError("项目目标原子身份无效。")
    set_a = set(ids_a)
    set_b = set(ids_b)
    if not (set_a <= ids and set_b <= ids):
        raise ProjectError("项目目标原子身份无效。")
    if set_a & set_b:
        raise ProjectError("项目分析目标不能重叠。")
    if not isinstance(bonds, list):
        raise ProjectError("项目缺少输入化学键。")
    for bond in bonds:
        if (type(bond) not in (list, tuple) and not isinstance(bond, (list, tuple))) or len(bond) != 3:
            raise ProjectError("项目包含无效的化学键。")
        b0, b1, b2 = bond[0], bond[1], bond[2]
        if b0 not in ids or b1 not in ids or b0 == b1:
            raise ProjectError("项目包含无效的化学键。")
        tb2 = type(b2)
        if tb2 is float:
            if not isfinite(b2) or b2 < 0:
                raise ProjectError("项目包含无效的化学键。")
        elif tb2 is int:
            if b2 < 0:
                raise ProjectError("项目包含无效的化学键。")
        elif isinstance(b2, bool) or not isinstance(b2, (int, float)) or not isfinite(b2) or b2 < 0:
            raise ProjectError("项目包含无效的化学键。")
    rows = result.get("interactions")
    if not isinstance(rows, list) or len(rows) > 1000000:
        raise ProjectError("项目接触记录无效。")
    side_sets = (("a_ids", set_a), ("b_ids", set_b))
    for row in rows:
        if type(row) is not dict and not isinstance(row, dict):
            raise ProjectError("项目接触类型、状态或距离无效。")
        dist_v = row.get("distance")
        if (row.get("type") not in KINDS or row.get("status") not in {"matched", "candidate"}
                or isinstance(dist_v, bool) or not isinstance(dist_v, (int, float))
                or not isfinite(dist_v) or dist_v < 0):
            raise ProjectError("项目接触类型、状态或距离无效。")
        for key, side_set in side_sets:
            endpoints = row.get(key)
            if not isinstance(endpoints, list) or not endpoints or not set(endpoints) <= side_set:
                raise ProjectError("项目接触端点不存在。")
    try:
        _parameters(result.get("parameters"))
    except (TypeError, ValueError) as error:
        raise ProjectError("项目分析参数无效：" + str(error)) from error
    if not isinstance(result.get("state"), int) or isinstance(result["state"], bool) or result["state"] < 1:
        raise ProjectError("项目构象编号无效。")
    if result.get("overlap_mode", "auto") not in {"auto", "strict"}:
        raise ProjectError("项目选区处理模式无效。")
    for key in ("plugin_version", "rules_version"):
        if key in result and not isinstance(result[key], str):
            raise ProjectError("项目版本溯源无效。")
    return result


def validate_project(project):
    if not isinstance(project, dict) or project.get("format") != FORMAT or project.get("schema") != SCHEMA:
        raise ProjectError("不支持的项目格式或版本。请选择本插件导出的 .iiproj 文件。")
    entries = project.get("workspaces")
    if not isinstance(entries, list) or not entries or len(entries) > 100:
        raise ProjectError("项目应包含 1–100 个分析体系。")
    for entry in entries:
        if not isinstance(entry, dict):
            raise ProjectError("项目体系记录无效。")
        validate_result(entry.get("result"))
        if not isinstance(entry.get("ui", {}), dict):
            raise ProjectError("项目界面状态无效。")
        ui = entry.get("ui", {})
        for key in ("line_width", "radius"):
            if key in ui and (not isinstance(ui[key], (int, float)) or isinstance(ui[key], bool) or not isfinite(ui[key])):
                raise ProjectError("项目显示参数无效。")
        for key in ("indices", "visible_indices", "selection_indices", "types"):
            if ui.get(key) is not None and not isinstance(ui[key], list):
                raise ProjectError("项目筛选状态无效。")
        diagram = ui.get("ligand_diagram") or {}
        if not isinstance(diagram, dict):
            raise ProjectError("项目结构图状态无效。")
        if "center" in diagram and not _point(diagram["center"], 2):
            raise ProjectError("项目结构图取景无效。")
        if "scale" in diagram and (not isinstance(diagram["scale"], (float, int)) or isinstance(diagram["scale"], bool)
                                   or not isfinite(diagram["scale"]) or diagram["scale"] <= 0):
            raise ProjectError("项目结构图缩放无效。")
        editors = diagram.get("layout_editor") or {}
        if not isinstance(editors, dict):
            raise ProjectError("项目排布状态无效。")
        for editor in editors.values():
            if not isinstance(editor, dict) or not isinstance(editor.get("offsets", {}), dict) or not isinstance(editor.get("locked", []), list):
                raise ProjectError("项目残基位置状态无效。")
            if not all(_point(value, 2) for value in editor.get("offsets", {}).values()):
                raise ProjectError("项目残基偏移无效。")
        if entry.get("view") is not None and not _point(entry["view"], 18):
            raise ProjectError("项目三维取景无效。")
    active = project.get("active", 0)
    if not isinstance(active, int) or isinstance(active, bool) or not 0 <= active < len(entries):
        raise ProjectError("项目当前体系无效。")
    _verify_json_safe(project)
    return project


def make_project(entries, active=0, version="2.11.0"):
    project = dict(format=FORMAT, schema=SCHEMA, plugin_version=version,
                   created_utc=datetime.now(timezone.utc).isoformat(),
                   active=int(active), workspaces=json_data(entries))
    return validate_project(project)


def atomic_text(path, text):
    destination = Path(path).expanduser().resolve()
    if not destination.parent.is_dir():
        raise ProjectError("目标文件夹不存在。")
    descriptor, temporary = tempfile.mkstemp(prefix=".ii-project-", suffix=".tmp", dir=destination.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as stream:
            stream.write(text)
        os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    return destination


def _receptor_digest(rec_atoms, rec_bonds, ids_a):
    payload = {"atoms": rec_atoms, "bonds": rec_bonds, "ids_a": ids_a}
    raw = json.dumps(payload, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _deduplicate_project(project):
    """Build schema=2 wire document deduplicating shared receptor atoms/bonds."""
    entries = project["workspaces"]
    if len(entries) <= 1:
        return project
    shared_receptors = {}
    compact_entries = []
    for entry in entries:
        result = entry["result"]
        cs = result["chemical_structure"]
        atoms = cs["atoms"]
        bonds = cs["bonds"]
        ids_a = cs["ids_a"]
        ids_b = cs["ids_b"]
        b_set = set(ids_b)
        rec_atoms = []
        b_atoms = []
        b_indices = []
        for idx, atom in enumerate(atoms):
            if atom["id"] in b_set:
                b_atoms.append(atom)
                b_indices.append(idx)
            else:
                rec_atoms.append(atom)
        if not rec_atoms or not b_atoms:
            return project
        rec_ids = {atom["id"] for atom in rec_atoms}
        rec_bonds = []
        b_bonds = []
        for bond in bonds:
            if bond[0] in rec_ids and bond[1] in rec_ids:
                rec_bonds.append(bond)
            else:
                b_bonds.append(bond)
        key = _receptor_digest(rec_atoms, rec_bonds, ids_a)
        if key not in shared_receptors:
            shared_receptors[key] = {"atoms": rec_atoms, "bonds": rec_bonds, "ids_a": ids_a}
        compact_cs = {
            "shared_receptor": key,
            "b_atoms": b_atoms,
            "b_bonds": b_bonds,
            "ids_b": ids_b,
            "nonzero_scopes": cs.get("nonzero_scopes", []),
        }
        if b_indices != list(range(len(rec_atoms), len(atoms))):
            compact_cs["b_indices"] = b_indices
        compact_result = dict(result, chemical_structure=compact_cs)
        compact_entries.append(dict(entry, result=compact_result))
    if len(shared_receptors) >= len(entries):
        return project
    doc = dict(project)
    doc["schema"] = SCHEMA_V2
    doc["shared_receptors"] = shared_receptors
    doc["workspaces"] = compact_entries
    return doc


def _rehydrate_project(value):
    """Expand schema=2 deduplicated wire document back into canonical schema=1 project."""
    if not isinstance(value, dict) or value.get("format") != FORMAT:
        raise ProjectError("不支持的项目格式或版本。请选择本插件导出的 .iiproj 文件。")
    schema = value.get("schema")
    if schema == SCHEMA:
        return value
    if schema != SCHEMA_V2:
        raise ProjectError("不支持的项目格式或版本。请选择本插件导出的 .iiproj 文件。")
    shared = value.get("shared_receptors")
    entries = value.get("workspaces")
    if not isinstance(shared, dict) or not isinstance(entries, list):
        raise ProjectError("项目共享受体结构无效。")
    hydrated = []
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("result"), dict):
            raise ProjectError("项目体系记录无效。")
        result = dict(entry["result"])
        cs = result.get("chemical_structure")
        if not isinstance(cs, dict) or "shared_receptor" not in cs:
            raise ProjectError("项目缺少共享受体引用。")
        ref_key = cs["shared_receptor"]
        if not isinstance(ref_key, str) or ref_key not in shared:
            raise ProjectError("项目共享受体索引不存在。")
        rec = shared[ref_key]
        if (not isinstance(rec, dict) or not isinstance(rec.get("atoms"), list)
                or not isinstance(rec.get("bonds"), list) or not isinstance(rec.get("ids_a"), list)):
            raise ProjectError("项目共享受体结构无效。")
        b_atoms = cs.get("b_atoms")
        b_bonds = cs.get("b_bonds")
        ids_b = cs.get("ids_b")
        if not isinstance(b_atoms, list) or not isinstance(b_bonds, list) or not isinstance(ids_b, list):
            raise ProjectError("项目配体结构无效。")
        rec_atoms = [dict(a) if isinstance(a, dict) else a for a in rec["atoms"]]
        b_copy = [dict(a) if isinstance(a, dict) else a for a in b_atoms]
        b_indices = cs.get("b_indices")
        if b_indices is None:
            atoms = rec_atoms + b_copy
        else:
            total = len(rec_atoms) + len(b_copy)
            if (not isinstance(b_indices, list) or len(b_indices) != len(b_copy)
                    or any(type(i) is not int or not 0 <= i < total for i in b_indices)
                    or len(set(b_indices)) != len(b_indices)):
                raise ProjectError("项目原子顺序索引无效。")
            atoms = [None] * total
            b_iter = iter(b_copy)
            for i in b_indices:
                atoms[i] = next(b_iter)
            r_iter = iter(rec_atoms)
            for i in range(total):
                if atoms[i] is None:
                    atoms[i] = next(r_iter)
        result["chemical_structure"] = {
            "atoms": atoms,
            "bonds": [list(b) if isinstance(b, (list, tuple)) else b for b in rec["bonds"]]
                     + [list(b) if isinstance(b, (list, tuple)) else b for b in b_bonds],
            "ids_a": list(rec["ids_a"]),
            "ids_b": list(ids_b),
            "nonzero_scopes": cs.get("nonzero_scopes", []),
        }
        hydrated.append(dict(entry, result=result))
    out = {k: v for k, v in value.items() if k != "shared_receptors"}
    out["schema"] = SCHEMA
    out["workspaces"] = hydrated
    return out


def write_project(project, path, *, schema_version=SCHEMA_V2):
    if schema_version not in (SCHEMA, SCHEMA_V2):
        raise ProjectError("不支持的项目输出版本。")
    validate_project(project)
    wire = _deduplicate_project(project) if schema_version == SCHEMA_V2 else project
    text = json.dumps(wire, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    if len(text.encode("utf-8")) > MAX_BYTES:
        raise ProjectError("项目超过 128 MB，请分批保存体系。")
    return atomic_text(path, text + "\n")


def read_project(path):
    source = Path(path).expanduser().resolve()
    if source.stat().st_size > MAX_BYTES:
        raise ProjectError("项目超过 128 MB 上限。")
    try:
        text = source.read_text(encoding="utf-8-sig")
        value = json.loads(text, parse_constant=lambda value: (_ for _ in ()).throw(ProjectError("项目包含非有限数值。")))
        value = _rehydrate_project(value)
        return validate_project(value)
    except (UnicodeError, json.JSONDecodeError, RecursionError) as error:
        raise ProjectError("项目不是有效的 UTF-8 JSON：" + str(error)) from error
