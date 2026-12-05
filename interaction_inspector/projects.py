"""Portable, explicit JSON projects. No pickle, scripts or external file loading."""
from copy import deepcopy
from datetime import datetime, timezone
import json
from math import isfinite
import os
from pathlib import Path
import tempfile

from .engine import _parameters

FORMAT = "interaction-inspector-project"
SCHEMA = 1
MAX_BYTES = 128 * 1024 * 1024
KINDS = {"hbond", "hydrophobic", "salt_bridge", "pi_stacking", "cation_pi",
         "water_bridge", "halogen_bond", "metal_coordination"}


class ProjectError(ValueError):
    pass


def json_data(value, depth=0):
    """Convert sets/tuples while rejecting live objects and nonfinite values."""
    if depth > 80:
        raise ProjectError("项目数据嵌套过深。")
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        if not isfinite(value):
            raise ProjectError("项目包含非有限数值。")
        return value
    if isinstance(value, dict):
        if not all(isinstance(k, str) for k in value):
            raise ProjectError("项目字典键必须是字符串。")
        return {k: json_data(v, depth+1) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        items = sorted(value, key=repr) if isinstance(value, (set, frozenset)) else value
        return [json_data(v, depth+1) for v in items]
    raise ProjectError("项目不能保存运行时对象："+type(value).__name__)


def _point(value, count=3):
    return (isinstance(value, (list, tuple)) and len(value) == count
            and all(isinstance(v, (int, float)) and not isinstance(v, bool)
                    and isfinite(v) for v in value))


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
    for atom in atoms:
        if (not isinstance(atom, dict) or not isinstance(atom.get("id"), str)
                or not atom["id"] or atom["id"] in ids or not _point(atom.get("coord"))):
            raise ProjectError("项目原子身份重复或坐标无效。")
        if not all(isinstance(atom.get(k), str) for k in ("object", "elem", "name", "resn", "resi", "chain", "segi")):
            raise ProjectError("项目原子缺少必要的结构身份。")
        if not isinstance(atom.get("index"), int) or isinstance(atom["index"], bool) or atom["index"] <= 0:
            raise ProjectError("项目原子序号无效。")
        ids.add(atom["id"])
    for side in ("a", "b"):
        members = structure.get("ids_"+side)
        if not isinstance(members, list) or not members or not set(members) <= ids:
            raise ProjectError("项目目标原子身份无效。")
    if set(structure["ids_a"]) & set(structure["ids_b"]):
        raise ProjectError("项目分析目标不能重叠。")
    if not isinstance(bonds, list):
        raise ProjectError("项目缺少输入化学键。")
    for bond in bonds:
        if (not isinstance(bond, (list, tuple)) or len(bond) != 3
                or bond[0] not in ids or bond[1] not in ids or bond[0] == bond[1]
                or not isinstance(bond[2], (int, float)) or not isfinite(bond[2]) or bond[2] < 0):
            raise ProjectError("项目包含无效的化学键。")
    rows = result.get("interactions")
    if not isinstance(rows, list) or len(rows) > 1000000:
        raise ProjectError("项目接触记录无效。")
    for row in rows:
        if (not isinstance(row, dict) or row.get("type") not in KINDS
                or row.get("status") not in {"matched", "candidate"}
                or not isinstance(row.get("distance"), (int, float))
                or not isfinite(row["distance"]) or row["distance"] < 0):
            raise ProjectError("项目接触类型、状态或距离无效。")
        for side in ("a", "b"):
            endpoints = row.get(side+"_ids")
            if not isinstance(endpoints, list) or not endpoints or not set(endpoints) <= set(structure["ids_"+side]):
                raise ProjectError("项目接触端点不存在。")
    try:
        _parameters(result.get("parameters"))
    except (TypeError, ValueError) as error:
        raise ProjectError("项目分析参数无效："+str(error)) from error
    if not isinstance(result.get("state"), int) or result["state"] < 1:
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
        if "scale" in diagram and (not isinstance(diagram["scale"], (float, int)) or not isfinite(diagram["scale"]) or diagram["scale"] <= 0):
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
    json_data(project)
    return project


def make_project(entries, active=0, version="2.11.0"):
    project = dict(format=FORMAT, schema=SCHEMA, plugin_version=version,
                   created_utc=datetime.now(timezone.utc).isoformat(),
                   active=int(active), workspaces=json_data(deepcopy(entries)))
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


def write_project(project, path):
    validate_project(project)
    text = json.dumps(project, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    if len(text.encode("utf-8")) > MAX_BYTES:
        raise ProjectError("项目超过 128 MB，请分批保存体系。")
    return atomic_text(path, text+"\n")


def read_project(path):
    source = Path(path).expanduser().resolve()
    if source.stat().st_size > MAX_BYTES:
        raise ProjectError("项目超过 128 MB 上限。")
    try:
        text = source.read_text(encoding="utf-8-sig")
        value = json.loads(text, parse_constant=lambda value: (_ for _ in ()).throw(ProjectError("项目包含非有限数值。")))
        return validate_project(value)
    except (UnicodeError, json.JSONDecodeError, RecursionError) as error:
        raise ProjectError("项目不是有效的 UTF-8 JSON："+str(error)) from error
