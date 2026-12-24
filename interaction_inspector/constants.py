"""Qt-free interaction metadata and pure residue-matching helpers.

Keeping these definitions outside Qt widget modules lets headless analysis,
reporting, and CLI modules import interaction metadata without pulling PyQt.
"""

import re


KINDS = {
    "hbond": ("氢键", "#4CC9DC"),
    "hydrophobic": ("疏水接触", "#EAA94C"),
    "salt_bridge": ("盐桥", "#C18AD9"),
    "pi_stacking": ("π–π 堆积", "#5889D8"),
    "cation_pi": ("阳离子–π", "#C45D78"),
    "water_bridge": ("水桥", "#329F85"),
    "halogen_bond": ("卤键", "#E56B4E"),
    "metal_coordination": ("金属配位", "#7FB038"),
}

KIND_ORDER = (
    "hbond",
    "hydrophobic",
    "salt_bridge",
    "water_bridge",
    "pi_stacking",
    "cation_pi",
    "halogen_bond",
    "metal_coordination",
)

SHORT_KIND_NAMES = {
    "hbond": "氢键",
    "hydrophobic": "疏水",
    "salt_bridge": "盐桥",
    "water_bridge": "水桥",
    "pi_stacking": "π–π",
    "cation_pi": "阳离子–π",
    "halogen_bond": "卤键",
    "metal_coordination": "金属配位",
}

_TOKEN = r'(?:"([^"\\]*)"|([\w.-]+))'
_MODEL_CHAIN = re.compile(r"(?:model\s+)?" + _TOKEN + r"\s+and\s+chain\s+" + _TOKEN, re.I)

_LABEL_PREFIXES = ("蛋白链 · ", "配体 · ", "命名选区 · ", "整个对象 · ", "整条链 · ")


def _short_residue(value):
    _model, _segi, chain, residue = value.rsplit("/", 3)
    return (chain + ":" if chain != "-" else "") + residue.replace(" ", "")


short_residue = _short_residue


def _matches_residue(value, query):
    """Match a chain, residue name, residue number (including insertion code), or combination."""
    _model, _segi, chain, residue = value.casefold().rsplit("/", 3)
    resn, _, resi = residue.rpartition(" ")
    prefix, separator, term = query.partition(":")
    if separator:
        if prefix != chain:
            return False
        if not term:
            return True
    else:
        term = prefix
        if term == chain:
            return True
    return term in (resn, resi, resn + resi)


matches_residue = _matches_residue


def _strip_role_prefix(text):
    for prefix in _LABEL_PREFIXES:
        if text.startswith(prefix):
            return text[len(prefix):]
    return text


strip_role_prefix = _strip_role_prefix
