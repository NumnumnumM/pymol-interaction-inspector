"""Resolve a selected region against the remainder of one molecular chain.

This module operates on detached membership only. PyMOL expressions and state
handling stay in bridge, so the preview and analytical input share one rule.
"""

import re


_QUOTED = r'"(?:\\.|[^"\\])*"' + "|" + r"'(?:\\.|[^'\\])*'"
_MODEL_TOKENS = re.compile(
    r"(?P<literal>" + _QUOTED + r")|"
    r"(?<![^\s(])(?i:model)\s+(?P<value>" + _QUOTED + r"|[^\s()]+)")


def rewrite_model_clauses(expression, replace_value):
    """Rewrite model operators while preserving quoted values and selectors.

    ``replace_value`` receives the original, possibly quoted model operand,
    and returns a complete replacement selection or None. Quoted literals
    are consumed as one token before an operator can match within them.
    """
    def rewrite(match):
        value = match.group("value")
        replacement = replace_value(value) if value is not None else None
        return match.group(0) if replacement is None else replacement
    return _MODEL_TOKENS.sub(rewrite, str(expression))


_REASONS = {
    "disjoint": "两个目标互不重叠。",
    "normalized": "已从受体 A 中排除目标 B 所在的完整残基。",
    "strict_overlap": "已关闭同链区域自动排除，两个目标仍有重叠。",
    "identical_targets": "两个目标完全相同，请为目标 B 选择链内的残基或区域。",
    "partial_overlap": "目标 B 仅部分位于受体 A 内，请使用链内完整包含的目标区域。",
    "cross_scope_overlap": "自动排除仅适用于同一对象、片段和链内的目标区域。",
    "empty_remainder": "排除目标 B 所在的完整残基后，受体 A 没有剩余原子。",
    "empty_target": "至少一个目标在指定状态中没有原子坐标。",
}


def resolve_membership(atoms, ids_a, ids_b, mode="auto"):
    """Return effective A membership and a serializable resolution summary.

    Residues are identified by all of object/segi/chain/resi/resn. Alternate
    conformers belong to the same residue. Atom indices alone, stripped chain
    names and PyMOL byres expansion are deliberately not used for identity.
    """
    mode = str(mode).strip().lower()
    if mode not in ("auto", "strict"):
        raise ValueError("overlap_mode 必须是 auto 或 strict。")
    ids_a, ids_b = set(ids_a), set(ids_b)
    overlap = ids_a & ids_b
    excluded, residues = set(), []
    reason = "disjoint"
    if not ids_a or not ids_b:
        reason = "empty_target"
    elif overlap:
        if mode == "strict":
            reason = "strict_overlap"
        elif ids_a == ids_b:
            reason = "identical_targets"
        elif not ids_b < ids_a:
            reason = "partial_overlap"
        else:
            selected = {aid: atoms[aid] for aid in ids_a | ids_b}
            scopes = {(atom["object"], atom["segi"], atom["chain"])
                      for atom in selected.values()}
            if len(scopes) != 1:
                reason = "cross_scope_overlap"
            else:
                fields = ("object", "segi", "chain", "resi", "resn")
                residue_key = lambda atom: tuple(atom[field] for field in fields)
                keys = {residue_key(selected[aid]) for aid in ids_b}
                candidate = {aid for aid in ids_a if residue_key(selected[aid]) in keys}
                if candidate == ids_a:
                    reason = "empty_remainder"
                else:
                    excluded = candidate
                    residues = [dict(zip(fields, key)) for key in sorted(keys)]
                    reason = "normalized"
    effective_a = ids_a - excluded
    return effective_a, {
        "mode": mode, "active": bool(excluded),
        "counts_a": len(effective_a), "counts_b": len(ids_b),
        "requested_counts_a": len(ids_a), "requested_counts_b": len(ids_b),
        "overlap": len(effective_a & ids_b), "requested_overlap": len(overlap),
        "excluded_atoms": len(excluded), "excluded_residues": residues,
        "excluded_residue_count": len(residues),
        "reason_code": reason, "reason": _REASONS[reason],
    }
