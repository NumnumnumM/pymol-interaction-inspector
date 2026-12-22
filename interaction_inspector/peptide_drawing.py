"""Qt rendering of detached peptide drawing plans.

No PyMOL calls or chemistry perception occur here. The scene contains the same
items for interactive viewing, PNG and vector SVG export, including every
individual source contact in an overview.
"""

from collections import defaultdict
from html import escape
import math

from .i18n import tr
from .qt_compat import QtCore, QtGui, QtWidgets

from .theme import _legible, _luminance


_QT = QtCore.Qt
_NAMES = {"hbond": "氢键", "hydrophobic": "疏水接触", "salt_bridge": "盐桥",
          "pi_stacking": "π–π 堆积", "cation_pi": "阳离子–π", "water_bridge": "水桥",
          "halogen_bond": "卤键", "metal_coordination": "金属配位"}
_SHORT_NAMES = dict(_NAMES, hydrophobic="疏水", pi_stacking="π–π", cation_pi="阳离子π",
                    metal_coordination="金属")
_ELEMENTS = {"N": "#97c2ff", "O": "#fa9f96", "S": "#ebd58b", "P": "#e9b87a",
             "F": "#88c69a", "CL": "#88c69a", "BR": "#c6a180", "I": "#c9addb"}
_ELEMENTS_LIGHT = {
    "N": "#1d4ed8", "O": "#dc2626", "S": "#b45309", "P": "#c2410c",
    "F": "#059669", "CL": "#15803d", "BR": "#9a3412", "I": "#7e22ce",
    "B": "#b45309", "SE": "#b45309",
}
_ELEMENTS_DARK = {
    "N": "#60a5fa", "O": "#f87171", "S": "#facc15", "P": "#fb923c",
    "F": "#34d399", "CL": "#4ade80", "BR": "#fb923c", "I": "#c084fc",
    "B": "#fb923c", "SE": "#facc15",
}
_RESIDUE_PROP = {
    "ASP": "acidic", "GLU": "acidic", "ASH": "acidic", "GLH": "acidic",
    "LYS": "basic", "ARG": "basic", "HIS": "basic", "HID": "basic",
    "HIE": "basic", "HIP": "basic", "HSD": "basic", "HSE": "basic",
    "HSP": "basic", "LYN": "basic",
    "PHE": "aromatic", "TYR": "aromatic", "TRP": "aromatic",
    "ALA": "hydrophobic", "VAL": "hydrophobic", "LEU": "hydrophobic",
    "ILE": "hydrophobic", "MET": "hydrophobic", "PRO": "hydrophobic",
    "SER": "polar", "THR": "polar", "ASN": "polar", "GLN": "polar",
    "CYS": "polar", "CYX": "polar", "CYM": "polar", "GLY": "polar",
    "HOH": "water", "WAT": "water", "SOL": "water", "DOD": "water",
    "H2O": "water", "TIP3": "water", "TIP3P": "water",
}
_PROP_LIGHT = {
    "acidic":      ("#fef2f2", "#ef4444", "#991b1b"),
    "basic":       ("#eff6ff", "#3b82f6", "#1e40af"),
    "aromatic":    ("#fffbeb", "#f59e0b", "#92400e"),
    "hydrophobic": ("#f0fdf4", "#22c55e", "#166534"),
    "polar":       ("#f0fdfa", "#14b8a6", "#115e59"),
    "water":       ("#eff6ff", "#0ea5e9", "#0369a1"),
    "ligand":      ("#eff6ff", "#0284c7", "#0369a1"),
    "default":     ("#f1f5f9", "#64748b", "#334155"),
}
_PROP_DARK = {
    "acidic":      ("#352126", "#f87171", "#fecaca"),
    "basic":       ("#1e2b3e", "#60a5fa", "#bfdbfe"),
    "aromatic":    ("#342a1d", "#fbbf24", "#fde68a"),
    "hydrophobic": ("#1c3025", "#4ade80", "#bbf7d0"),
    "polar":       ("#1b3032", "#2dd4bf", "#99f6e4"),
    "water":       ("#1a2d3e", "#38bdf8", "#bae6fd"),
    "ligand":      ("#1c2d3e", "#38bdf8", "#7dd3fc"),
    "default":     ("#2a2f3a", "#94a3b8", "#e2e8f0"),
}


def _is_dark(owner):
    return _luminance(owner.theme.values.get("base", "#333333")) < 0.179


def _surface_bg(owner):
    scene = getattr(owner, "scene", None)
    if scene is not None:
        brush = scene.backgroundBrush()
        if brush.style() != _QT.NoBrush and brush.color().alpha() > 0:
            return QtGui.QColor(brush.color())
    return QtGui.QColor(owner.theme.values.get("base", "#333333"))


def _elem_color(owner, element):
    palette = _ELEMENTS_DARK if _is_dark(owner) else _ELEMENTS_LIGHT
    raw = palette.get(element, owner.theme.values["text"])
    return _legible(raw, (_surface_bg(owner).name(),))


def _prop_style(owner, prop):
    table = _PROP_DARK if _is_dark(owner) else _PROP_LIGHT
    return table.get(prop, table["default"])


def _dash_pattern(kind, status):
    if status == "candidate":
        return None  # uses Qt.DotLine for explicit candidate semantics
    if kind in ("hbond", "water_bridge"):
        return [4.5, 3.4]
    if kind == "salt_bridge":
        return [6.0, 3.0, 1.8, 3.0]
    if kind in ("pi_stacking", "cation_pi"):
        return [3.5, 3.0]
    if kind == "halogen_bond":
        return [5.0, 3.0]
    if kind == "hydrophobic":
        return [2.2, 3.2]
    return [4.5, 3.2]


def _draw_arrowhead(painter, tip, from_pt, color, size=8.0, wing=3.9):
    dx, dy = tip.x() - from_pt.x(), tip.y() - from_pt.y()
    length = math.hypot(dx, dy)
    if length < 1e-4:
        return
    ux, uy = dx / length, dy / length
    nx, ny = -uy, ux
    poly = QtGui.QPolygonF([
        tip,
        QtCore.QPointF(tip.x() - ux * size + nx * wing, tip.y() - uy * size + ny * wing),
        QtCore.QPointF(tip.x() - ux * size * 0.72, tip.y() - uy * size * 0.72),
        QtCore.QPointF(tip.x() - ux * size - nx * wing, tip.y() - uy * size - ny * wing),
    ])
    painter.setPen(_QT.NoPen)
    painter.setBrush(QtGui.QColor(color))
    painter.drawPolygon(poly)


def _point(value):
    if isinstance(value, QtCore.QPointF):
        return value
    if not value or len(value) != 2 or not all(math.isfinite(float(n)) for n in value):
        raise ValueError("多肽图包含无效的二维坐标。")
    return QtCore.QPointF(float(value[0]), float(value[1]))


def _font(owner, size=12):
    font = QtGui.QFont(owner.font())
    font.setPixelSize(int(size))
    font.setWeight(QtGui.QFont.Normal)
    return font


def _color(owner, token="text"):
    return QtGui.QColor(owner.theme.values.get(token, token))


def _charge(atom):
    try:
        value = float(atom.get("formal_charge", 0))
    except (ValueError, TypeError):
        return ""
    if not value or not math.isfinite(value):
        return ""
    magnitude = "" if abs(value) == 1 else format(abs(value), "g")
    return magnitude + ("+" if value > 0 else "−")


def _tooltip(lines):
    return "<div>" + "<br>".join(escape(tr(str(s))) for s in lines if str(s)) + "</div>"


def _contact_text(row, number):
    kind = _NAMES.get(row.get("type"), row.get("type", "接触"))
    if row.get("status") == "candidate":
        kind = "候选" + kind
    distance = float(row.get("distance", 0))
    measure = "带电基团中心距离" if row.get("type") == "salt_bridge" else "三维分析距离"
    lines = ["接触 " + str(number), row.get("a_residue", "") + " ↔ " + row.get("b_residue", ""),
             kind + " · {:.2f} Å".format(distance), measure,
             "点击仅查看这一条接触；原始记录编号 {}。".format(int(row.get("index", row.get("id", 0))) + 1)]
    if row.get("type") == "water_bridge":
        legs = _water_distances(row)
        lines.extend(["经水桥接示意；不表示两端直接氢键。",
                      "桥水：" + str(row.get("water_residue") or row.get("water_id") or "未提供身份"),
                      "A–水 {:.2f} Å / 水–B {:.2f} Å".format(*legs) if legs else "两段水桥距离未提供。",
                      "两端原子间距 {:.2f} Å（非两段水桥长度）".format(distance)])
    return _tooltip(lines)


def _water_distances(row):
    geometry = row.get("geometry") or {}
    try:
        values = (float(geometry["leg_a"]["distance"]), float(geometry["leg_b"]["distance"]))
        return values if all(math.isfinite(v) and v >= 0 for v in values) else None
    except (KeyError, TypeError, ValueError):
        return None


class _LabelItem(QtWidgets.QGraphicsItem):
    """Baseline-positioned text; placement and reserved bounds share units."""

    def __init__(self, owner, text, point, size=12, anchor="middle", color="text", z=5, background=False):
        super().__init__()
        self.owner, self.text, self.font = owner, str(text), _font(owner, size)
        self._display_text = tr(self.text)
        self.color, self.background = color, background
        metric = QtGui.QFontMetricsF(self.font)
        width = metric.horizontalAdvance(self._display_text)
        self.offset = -width/2 if anchor in ("middle", "center") else -width if anchor in ("end", "right") else 0.
        self.bounds = metric.boundingRect(self._display_text).translated(self.offset, 0).adjusted(-1, -1, 1, 1)
        self.setPos(_point(point))
        self.setZValue(z)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_text")

    def boundingRect(self):
        return self.bounds

    def paint(self, painter, option, widget=None):
        if self.background:
            painter.fillRect(self.bounds, _surface_bg(self.owner))
        painter.setFont(self.font)
        painter.setPen(_color(self.owner, self.color))
        painter.drawText(QtCore.QPointF(self.offset, 0), self._display_text)


class _ResidueTitleItem(_LabelItem):
    """B1 frameless minimalist floating physicochemical residue pill."""

    def __init__(self, owner, text, point, size=12, anchor="middle", color="text", z=5, *,
                 fragment=None, role="receptor", regional=False, analysis_side=None,
                 show_role_prefix=False):
        super().__init__(owner, text, point, size=size, anchor=anchor, color=color, z=z, background=False)
        self.fragment = fragment or {}
        self.role = role
        self.regional = regional
        self.analysis_side = analysis_side
        self.show_role_prefix = show_role_prefix
        self.anchor = anchor
        self._build_pill()

    def _display_parts(self):
        resn = str(self.fragment.get("resn", "")).strip()
        resi = str(self.fragment.get("resi", "")).strip()
        chain = str(self.fragment.get("chain", "")).strip()
        if not resn:
            return self.text, "", "default"
        core = f"{resn} {resi}".strip()
        if self.show_role_prefix and self.analysis_side in ("A", "B"):
            prefix = "B选取" if self.analysis_side == "B" else "A受体"
            label = f"{prefix} · {core}"
            if chain:
                return label, f"{chain}链", "ligand" if self.analysis_side == "B" else "default"
            return label, "", "ligand" if self.analysis_side == "B" else "default"
        if self.role == "ligand":
            suffix = f" · {chain}链 (配体)" if chain else " (配体)"
            return core + suffix, "", "ligand"
        prop = _RESIDUE_PROP.get(resn.upper(), "default")
        return core, chain, prop

    def _build_pill(self):
        label, chain_badge, prop = self._display_parts()
        label = tr(label)
        chain_badge = tr(chain_badge) if chain_badge else ""
        self._pill_label = label
        self._chain_badge = chain_badge
        self._prop = prop
        font = _font(self.owner, 11.5)
        font.setWeight(QtGui.QFont.Bold)
        self._pill_font = font
        tw = QtGui.QFontMetricsF(font).horizontalAdvance(label)
        has_dot = self.role != "ligand" and not self.show_role_prefix
        dot_space = 14.0 if has_dot else 8.0
        chain_w = 0.0
        if chain_badge:
            cf = _font(self.owner, 9.5)
            cf.setWeight(QtGui.QFont.Bold)
            self._chain_font = cf
            chain_w = max(15.0, QtGui.QFontMetricsF(cf).horizontalAdvance(chain_badge) + 7.0) + 6.0
        else:
            self._chain_font = None
        pw = dot_space + tw + chain_w + 9.0
        ph = 21.0
        x0 = -pw / 2.0 if self.anchor in ("middle", "center") else -pw if self.anchor in ("end", "right") else 0.0
        # Position pill neatly centered around the baseline area (above y=0)
        self._pill_rect = QtCore.QRectF(x0, -ph + 4.5, pw, ph)
        self._has_dot = has_dot
        self._dot_space = dot_space
        self._chain_w = chain_w
        self.bounds = self._pill_rect.adjusted(-1.5, -1.5, 1.5, 1.5)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        rect = self._pill_rect
        if self.show_role_prefix and self.analysis_side in ("A", "B"):
            ink_col = _color(self.owner, self.color)
            fill_col = QtGui.QColor(ink_col)
            fill_col.setAlpha(24 if not _is_dark(self.owner) else 34)
            border_col = QtGui.QColor(ink_col)
            border_col.setAlpha(135)
            dot_col = ink_col
        elif self.role == "ligand":
            fill_hex, border_hex, ink_hex = _prop_style(self.owner, "ligand")
            fill_col = QtGui.QColor(fill_hex)
            border_col = QtGui.QColor(border_hex)
            border_col.setAlpha(115)
            ink_col = QtGui.QColor(ink_hex)
            dot_col = border_col
        else:
            fill_hex, border_hex, ink_hex = _prop_style(self.owner, self._prop)
            fill_col = QtGui.QColor(fill_hex)
            border_col = QtGui.QColor(border_hex)
            border_col.setAlpha(150)
            ink_col = QtGui.QColor(ink_hex)
            dot_col = QtGui.QColor(border_hex)

        painter.setPen(QtGui.QPen(border_col, 1.0))
        painter.setBrush(fill_col)
        painter.drawRoundedRect(rect, rect.height() / 2.0, rect.height() / 2.0)

        if self._has_dot:
            painter.setPen(_QT.NoPen)
            painter.setBrush(dot_col)
            painter.drawEllipse(QtCore.QPointF(rect.left() + 8.5, rect.center().y()), 3.1, 3.1)

        painter.setFont(self._pill_font)
        painter.setPen(ink_col)
        text_rect = QtCore.QRectF(rect.left() + self._dot_space, rect.top(),
                                  rect.width() - self._dot_space - self._chain_w - 4.0, rect.height())
        painter.drawText(text_rect, _QT.AlignLeft | _QT.AlignVCenter, self._pill_label)

        if self._chain_badge and self._chain_font is not None:
            cw = self._chain_w - 6.0
            crect = QtCore.QRectF(rect.right() - cw - 4.5, rect.top() + 3.2, cw, rect.height() - 6.4)
            cb = QtGui.QColor(dot_col)
            cb.setAlpha(38)
            painter.setPen(_QT.NoPen)
            painter.setBrush(cb)
            painter.drawRoundedRect(crect, 4.0, 4.0)
            painter.setFont(self._chain_font)
            painter.setPen(ink_col)
            painter.drawText(crect, _QT.AlignCenter, self._chain_badge)


class _AtomItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, atom, degree, *, detail=False, selected=False, isolated=False,
                 analysis_role=None, is_ligand=True, is_active=True, contact_kind=None, hidden=False):
        super().__init__()
        self.owner, self.atom = owner, atom
        self._hidden = bool(hidden)
        self.is_ligand, self.is_active = bool(is_ligand), bool(is_active)
        self.contact_kind = contact_kind
        self.size = 16 if detail else (14.5 if is_ligand else (12.5 if is_active else 11.5))
        self.selected, self.isolated = selected, isolated
        element = str(atom.get("elem", "?")).upper()
        self.label = element.title() if element != "C" or not degree or _charge(atom) else ""
        self.element = element
        font = _font(owner, self.size)
        font.setWeight(QtGui.QFont.Bold if is_ligand or detail else QtGui.QFont.DemiBold)
        width = QtGui.QFontMetricsF(font).horizontalAdvance(self.label)
        self.main = QtCore.QRectF(-width/2-1.5, -self.size*.64, width+3, self.size*1.24)
        charge_text = _charge(atom)
        charge_w = max(10.5, QtGui.QFontMetricsF(_font(owner, 9.5)).horizontalAdvance(charge_text) + 4.0) if charge_text else 0.0
        self.charge_rect = QtCore.QRectF(width/2 + 1.5, -self.size*.88, charge_w, 10.5)
        self.bounds = self.main.united(self.charge_rect) if charge_text else self.main
        halo_r = 13.0 if (selected or isolated) else (12.0 if (contact_kind and self.label) else (8.5 if contact_kind else 0.0))
        if halo_r > 0:
            self.bounds = self.bounds.united(QtCore.QRectF(-halo_r, -halo_r, halo_r*2, halo_r*2))
        if not self.label and not selected and not isolated and not contact_kind:
            self.bounds = QtCore.QRectF(-5, -5, 10, 10)
        if self._hidden:
            self.bounds = QtCore.QRectF()
            self.setVisible(False)
        self.setZValue(4)
        self.setAcceptedMouseButtons(_QT.NoButton)
        lines = [str(atom.get("resn", "")) + " " + str(atom.get("resi", "")),
                 str(atom.get("chain", "")) + " 链 · " + str(atom.get("name", "")),
                 "元素 " + element, "输入形式电荷 " + str(atom.get("formal_charge", 0)),
                 "未提供残基内连接；未补造化学键。" if isolated else "", atom.get("id", "")]
        if analysis_role:
            lines.insert(0, analysis_role)
        self.setToolTip("" if self._hidden else _tooltip(lines))
        self.setData(0, "peptide_atom")
        self.setData(1, str(atom.get("id", "")))

    def boundingRect(self):
        return QtCore.QRectF() if self._hidden else self.bounds.adjusted(-1, -1, 1, 1)

    def paint(self, painter, option, widget=None):
        if self._hidden:
            return
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        if self.contact_kind and not self.selected and not self.isolated:
            hcol = QtGui.QColor(self.owner.kind_color(self.contact_kind))
            rad = (11.5 if self.is_ligand else 10.5) if self.label else 7.2
            hfill = QtGui.QColor(hcol)
            hfill.setAlpha(28)
            hring = QtGui.QColor(hcol)
            hring.setAlpha(120)
            painter.setPen(QtGui.QPen(hring, 1.05))
            painter.setBrush(hfill)
            painter.drawEllipse(QtCore.QPointF(), rad, rad)
        if self.selected or self.isolated:
            col = _color(self.owner, "accent" if self.selected else "#d5b677")
            pen = QtGui.QPen(col, 1.25 if self.selected else 1.0)
            if self.isolated:
                pen.setStyle(_QT.DashLine)
            painter.setPen(pen)
            if self.selected:
                fill = QtGui.QColor(col)
                fill.setAlpha(26)
                painter.setBrush(fill)
            else:
                painter.setBrush(_QT.NoBrush)
            painter.drawEllipse(QtCore.QPointF(), 12, 12)
        if not self.label:
            return
        color = QtGui.QColor(_elem_color(self.owner, self.element))
        if not self.is_ligand and not self.is_active:
            color.setAlpha(170)
        font = _font(self.owner, self.size)
        font.setWeight(QtGui.QFont.Bold if self.is_ligand else (QtGui.QFont.DemiBold if self.is_active else QtGui.QFont.Normal))
        painter.setFont(font)
        painter.setPen(color)
        painter.drawText(self.main, _QT.AlignCenter, self.label)
        charge = _charge(self.atom)
        if charge:
            c_font = _font(self.owner, 9.5)
            c_font.setWeight(QtGui.QFont.Bold)
            painter.setFont(c_font)
            c_fill = QtGui.QColor(color)
            c_fill.setAlpha(30)
            painter.setPen(QtGui.QPen(color, 0.95))
            painter.setBrush(c_fill)
            r = min(self.charge_rect.width(), self.charge_rect.height()) / 2.0
            painter.drawRoundedRect(self.charge_rect, r, r)
            painter.setPen(color)
            painter.drawText(self.charge_rect, _QT.AlignCenter, charge)


class _BondItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, start, end, order, *, port=False, disulfide=False,
                 ring_center=None, is_ligand=True, is_active=True, trim_start=0.0, trim_end=0.0):
        super().__init__()
        self.owner, self.start, self.end, self.order = owner, _point(start), _point(end), order
        self.port, self.disulfide = port, disulfide
        self.ring_center = _point(ring_center) if ring_center is not None else None
        self.is_ligand, self.is_active = bool(is_ligand), bool(is_active)
        self.trim_start, self.trim_end = float(trim_start), float(trim_end)
        self.setZValue(2)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setToolTip("源结构键级：{}".format(order))
        self.setData(0, "peptide_bond")
        self.setData(1, order)

    def boundingRect(self):
        return QtCore.QRectF(self.start, self.end).normalized().adjusted(-10, -10, 10, 10)

    def _draw_wavy_cut(self, painter, p_from, p_to, color, width):
        dx, dy = p_to.x() - p_from.x(), p_to.y() - p_from.y()
        length = math.hypot(dx, dy) or 1.0
        ux, uy = dx / length, dy / length
        nx, ny = -uy, ux
        path = QtGui.QPainterPath()
        steps = 12
        span = 6.8
        amp = 2.1
        for i in range(steps + 1):
            t = -1.0 + 2.0 * i / steps
            px = p_to.x() + nx * (t * span) + ux * (math.sin(t * math.pi) * amp)
            py = p_to.y() + ny * (t * span) + uy * (math.sin(t * math.pi) * amp)
            if i == 0:
                path.moveTo(px, py)
            else:
                path.lineTo(px, py)
        wpen = QtGui.QPen(QtGui.QColor(color), width, _QT.SolidLine, _QT.RoundCap)
        painter.setPen(wpen)
        painter.setBrush(_QT.NoBrush)
        painter.drawPath(path)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        if self.disulfide:
            token = "#ebd58b" if _is_dark(self.owner) else "#b45309"
        elif self.port or (not self.is_ligand and not self.is_active):
            token = "muted"
        else:
            token = "text"
        color = _legible(self.owner.theme.values.get(token, token), (_surface_bg(self.owner).name(),))
        base_width = 2.35 if self.is_ligand else (1.7 if self.is_active else 1.35)
        if self.port and not self.disulfide:
            base_width = 1.3
        pen = QtGui.QPen(QtGui.QColor(color), base_width)
        pen.setCapStyle(_QT.RoundCap)
        pen.setJoinStyle(_QT.RoundJoin)
        try:
            order = float(self.order)
        except (TypeError, ValueError):
            order = 0.
        vector = self.end - self.start
        length = math.hypot(vector.x(), vector.y()) or 1.0
        ux, uy = vector.x() / length, vector.y() / length
        normal = QtCore.QPointF(-uy, ux)

        t1, t2 = self.trim_start, self.trim_end
        if t1 + t2 >= length - 3.5:
            scale = max(0.0, (length - 3.5) / max(t1 + t2, 1e-6)) * 0.75
            t1, t2 = t1 * scale, t2 * scale
        a = QtCore.QPointF(self.start.x() + ux * t1, self.start.y() + uy * t1)
        b = QtCore.QPointF(self.end.x() - ux * t2, self.end.y() - uy * t2)

        if order not in (1, 2, 3, 1.5, 4):
            pen.setStyle(_QT.DotLine)
        painter.setPen(pen)

        if order == 2 and self.ring_center is not None:
            # ChemDraw-grade inner-offset shortened ring double bond
            painter.drawLine(a, b)
            mid = QtCore.QPointF((self.start.x() + self.end.x()) / 2.0, (self.start.y() + self.end.y()) / 2.0)
            to_c = self.ring_center - mid
            sign = 1.0 if (to_c.x() * normal.x() + to_c.y() * normal.y()) >= 0 else -1.0
            off = (4.6 if self.is_ligand else 3.6) * sign
            in1 = max(t1, length * 0.16)
            in2 = max(t2, length * 0.16)
            if in1 + in2 < length - 3.0:
                ia = QtCore.QPointF(self.start.x() + ux * in1 + normal.x() * off,
                                   self.start.y() + uy * in1 + normal.y() * off)
                ib = QtCore.QPointF(self.end.x() - ux * in2 + normal.x() * off,
                                   self.end.y() - uy * in2 + normal.y() * off)
                inner_pen = QtGui.QPen(QtGui.QColor(color), base_width * 0.86, _QT.SolidLine, _QT.RoundCap)
                painter.setPen(inner_pen)
                painter.drawLine(ia, ib)
        elif order == 2:
            off = 2.35 if self.is_ligand else 1.8
            painter.drawLine(a + normal * off, b + normal * off)
            painter.drawLine(a - normal * off, b - normal * off)
        elif order == 3:
            off = 3.6 if self.is_ligand else 2.8
            for shift in (-off, 0.0, off):
                painter.drawLine(a + normal * shift, b + normal * shift)
        else:
            painter.drawLine(a, b)
            if order in (1.5, 4):
                # Explicit aromatic bond: draw inner-facing dashed stroke (never protruding outside ring)
                sign = 1.0
                if self.ring_center is not None:
                    mid = QtCore.QPointF((self.start.x() + self.end.x()) / 2.0, (self.start.y() + self.end.y()) / 2.0)
                    to_c = self.ring_center - mid
                    sign = 1.0 if (to_c.x() * normal.x() + to_c.y() * normal.y()) >= 0 else -1.0
                off = (4.2 if self.is_ligand else 3.3) * sign
                in1 = max(t1, length * 0.16)
                in2 = max(t2, length * 0.16)
                if in1 + in2 < length - 3.0:
                    ar_pen = QtGui.QPen(QtGui.QColor(color), max(1.0, base_width * 0.56), _QT.DashLine, _QT.RoundCap)
                    painter.setPen(ar_pen)
                    painter.drawLine(
                        QtCore.QPointF(self.start.x() + ux * in1 + normal.x() * off,
                                       self.start.y() + uy * in1 + normal.y() * off),
                        QtCore.QPointF(self.end.x() - ux * in2 + normal.x() * off,
                                       self.end.y() - uy * in2 + normal.y() * off),
                    )
        if self.port and not self.disulfide:
            self._draw_wavy_cut(painter, a, b, color, 1.25)


def _rounded_path(points):
    points = [_point(p) for p in points]
    if not points:
        raise ValueError("多肽图接触缺少路径。")
    path = QtGui.QPainterPath(points[0])
    for index in range(1, len(points)-1):
        a, b, c = points[index-1:index+2]
        ab = math.hypot((b-a).x(), (b-a).y()) or 1.
        bc = math.hypot((c-b).x(), (c-b).y()) or 1.
        radius = min(14., ab*.35, bc*.35)
        before, after = b-(b-a)*(radius/ab), b+(c-b)*(radius/bc)
        path.lineTo(before)
        path.quadTo(b, after)
    if len(points) > 1:
        path.lineTo(points[-1])
    return path


def _smooth_contact_geometry(points, trim_start=11.0, trim_end=11.0):
    """Build a silky quadratic Bezier (or rounded) path trimmed cleanly off atom labels.

    Returns (path, start_pt, start_tangent_from, end_pt, end_tangent_from).
    """
    pts = [_point(p) for p in points]
    if not pts:
        raise ValueError("多肽图接触缺少路径。")
    if len(pts) == 1:
        return QtGui.QPainterPath(pts[0]), pts[0], pts[0], pts[0], pts[0]

    def _step(origin, toward, dist):
        dx, dy = toward.x() - origin.x(), toward.y() - origin.y()
        seg = math.hypot(dx, dy)
        if seg < 1e-4:
            return origin
        d = min(dist, seg * 0.28)
        return QtCore.QPointF(origin.x() + dx * (d / seg), origin.y() + dy * (d / seg))

    s = _step(pts[0], pts[1], trim_start)
    e = _step(pts[-1], pts[-2], trim_end)
    if len(pts) == 2:
        path = QtGui.QPainterPath(s)
        path.lineTo(e)
        return path, s, e, e, s

    if len(pts) == 3:
        m = pts[1]
        d1 = math.hypot(m.x() - s.x(), m.y() - s.y())
        d2 = math.hypot(e.x() - m.x(), e.y() - m.y())
        total = d1 + d2
        chord = math.hypot(e.x() - s.x(), e.y() - s.y())
        if total < 1e-4 or chord < 1e-4:
            path = QtGui.QPainterPath(s)
            path.lineTo(e)
            return path, s, e, e, s
        # Collapse near-collinear 3-point polylines into exact zero-bend straight segments.
        perp = abs((m.x() - s.x()) * (e.y() - s.y()) - (m.y() - s.y()) * (e.x() - s.x())) / chord
        if perp < 1.5:
            path = QtGui.QPainterPath(s)
            path.lineTo(e)
            return path, s, e, e, s
        # Restrained quadratic Bezier: avoid 2x inverse-interpolation overshoot bowing.
        t = max(0.32, min(0.68, d1 / total))
        denom = 2.0 * (1.0 - t) * t
        cx = (m.x() - ((1.0 - t) ** 2) * s.x() - (t ** 2) * e.x()) / denom
        cy = (m.y() - ((1.0 - t) ** 2) * s.y() - (t ** 2) * e.y()) / denom
        ox, oy = cx - m.x(), cy - m.y()
        olen = math.hypot(ox, oy)
        limit = min(max(6.0, perp * 1.05), 16.0, min(d1, d2) * 0.50)
        if olen > limit and olen > 1e-6:
            cx, cy = m.x() + ox * (limit / olen), m.y() + oy * (limit / olen)
        ctrl = QtCore.QPointF(cx, cy)
        path = QtGui.QPainterPath(s)
        path.quadTo(ctrl, e)
        return path, s, ctrl, e, ctrl

    trimmed = [s] + pts[1:-1] + [e]
    return _rounded_path(trimmed), s, pts[1], e, pts[-2]


def _make_number_leader(owner,edge,points):
    leader=QtWidgets.QGraphicsPathItem(_rounded_path(points))
    color=QtGui.QColor(owner.kind_color(edge.kind));color.setAlpha(120)
    pen=QtGui.QPen(color,.85);pen.setCapStyle(_QT.RoundCap)
    leader.setPen(pen);leader.setZValue(.5)
    leader.setAcceptedMouseButtons(_QT.NoButton)
    leader.setData(0,'peptide_number_leader');leader.setData(1,edge.index)
    leader.setToolTip('接触标注对应引线，不代表额外相互作用。')
    owner.scene.addItem(leader);edge.number_leader=leader
    return leader


class PeptideContactItem(QtWidgets.QGraphicsPathItem):
    """One source record, never a residue-pair/channel aggregate."""

    def __init__(self, owner, contact):
        super().__init__()
        self.owner, self.row = owner, contact["row"]
        self.index = int(contact["index"])
        self.number = str(contact["number"])
        self.kind = self.row["type"]
        self.status = self.row.get("status", "candidate")
        self.indices, self.hovered = (self.index,), False
        self.pair = (self.row["a_residue"], self.row["b_residue"])
        self.labels = []
        self._arrow_to_start = False
        self._arrow_to_end = False
        self._ring_start = False
        self._ring_end = False
        self._raw_start = QtCore.QPointF()
        self._raw_end = QtCore.QPointF()
        self._end_geom = None
        self._configure_semantics()
        self._apply_points(contact["points"])
        self.setZValue(0)
        self.setCursor(_QT.PointingHandCursor)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setAcceptHoverEvents(True)
        self.setToolTip(_contact_text(self.row, self.number))
        self.setData(0, "peptide_contact")
        self.setData(1, self.index)
        self.refresh()

    def _configure_semantics(self):
        kind = self.kind
        donor = str(self.row.get("donor_side") or "").upper()
        lig_side = str(self.row.get("ligand_side") or "").upper()
        if kind in ("hbond", "halogen_bond") and donor in ("A", "B") and lig_side in ("A", "B"):
            self._arrow_to_end = (donor == lig_side)
            self._arrow_to_start = (donor != lig_side)
        if kind == "pi_stacking":
            self._ring_start = True
            self._ring_end = True
        elif kind == "cation_pi":
            lig_ids = self.row.get("ligand_ids") or ()
            rec_ids = self.row.get("receptor_ids") or ()
            self._ring_start = len(lig_ids) >= 5
            self._ring_end = len(rec_ids) >= 5

    def _apply_points(self, points):
        pts = [_point(p) for p in points]
        if not pts:
            raise ValueError("多肽图接触缺少路径。")
        self._raw_start, self._raw_end = pts[0], pts[-1]
        # Keep exact atom-to-atom endpoints in self.path() for drag/geometry contracts,
        # while rendering the cleanly trimmed Bezier curve self._draw_path visually.
        full_path, *_ = _smooth_contact_geometry(pts, 0.0, 0.0)
        trim_s = 5.5 if self._ring_start else 11.5
        trim_e = 5.5 if self._ring_end else 11.5
        draw_path, s, s_from, e, e_from = _smooth_contact_geometry(pts, trim_s, trim_e)
        self._draw_path = draw_path
        self._end_geom = (s, s_from, e, e_from)
        self.setPath(full_path)

    def set_geometry(self, contact):
        """Update only path/number items during a drag; no scene reconstruction."""
        self._apply_points(contact['points'])
        for label in self.labels:
            if label.mode in ('number', 'detail'):
                label.setPos(_point(contact['label']))
        leader = getattr(self, 'number_leader', None)
        points = contact.get('number_leader')
        if leader is None and points:
            leader = _make_number_leader(self.owner, self, points)
        if leader is not None:
            leader.setVisible(bool(points))
            if points:
                leader.setPath(_rounded_path(points))

    def shape(self):
        stroker = QtGui.QPainterPathStroker()
        stroker.setWidth(10.)
        return stroker.createStroke(self.path())

    def boundingRect(self):
        return super().boundingRect().adjusted(-12, -12, 12, 12)

    def refresh(self):
        selected = self.index == getattr(self.owner, "_selected_index", None)
        base_w = 1.45 if self.kind == "hydrophobic" else (1.9 if self.kind == "salt_bridge" else 1.7)
        pen = QtGui.QPen(self.owner.kind_color(self.kind), (base_w + 0.75) if selected or self.hovered else base_w)
        # Keep canonical DotLine / DashLine semantics on self.pen().style()
        pen.setStyle(_QT.DotLine if self.status == "candidate" else _QT.DashLine)
        pen.setCapStyle(_QT.RoundCap)
        self.setPen(pen)
        self.setZValue(1 if selected or self.hovered else 0)
        for label in self.labels:
            label.update()

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        draw_pen = QtGui.QPen(self.pen())
        pattern = _dash_pattern(self.kind, self.status)
        if pattern is not None:
            draw_pen.setDashPattern(pattern)
        painter.setPen(draw_pen)
        painter.setBrush(_QT.NoBrush)
        painter.drawPath(getattr(self, "_draw_path", self.path()))
        color = self.pen().color()
        if self._ring_start or self._ring_end:
            rfill = QtGui.QColor(color)
            rfill.setAlpha(45)
            painter.setPen(QtGui.QPen(color, 1.35))
            painter.setBrush(rfill)
            if self._ring_start:
                painter.drawEllipse(self._raw_start, 4.6, 4.6)
            if self._ring_end:
                painter.drawEllipse(self._raw_end, 4.6, 4.6)
        if self._end_geom is not None:
            s, s_from, e, e_from = self._end_geom
            if self._arrow_to_end:
                _draw_arrowhead(painter, e, e_from, color)
            if self._arrow_to_start:
                _draw_arrowhead(painter, s, s_from, color)

    def activate(self):
        self.owner.activate_peptide_contact(self.index)

    def hoverEnterEvent(self, event):
        self.hovered = True
        self.refresh()
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self.hovered = False
        self.refresh()
        super().hoverLeaveEvent(event)

    def mousePressEvent(self, event):
        self._pressed = QtCore.QPointF(event.scenePos())
        event.accept()

    def mouseReleaseEvent(self, event):
        if (event.scenePos()-getattr(self, "_pressed", event.scenePos())).manhattanLength() < 6:
            # The callback may rebuild/clear the entire scene. Defer deletion
            # of this item until Qt has finished dispatching its mouse event.
            QtCore.QTimer.singleShot(0, lambda owner=self.owner, index=self.index: owner.activate_peptide_contact(index))
        event.accept()


class PeptideContactLabel(QtWidgets.QGraphicsItem):
    def __init__(self, owner, edge, position, *, mode="number", width=145, height=22, radius=14):
        super().__init__()
        self.owner, self.edge, self.mode, self.width, self.height = owner, edge, mode, float(width), float(height)
        self.inline_text = self._format_inline_text()
        num_font = _font(owner, 11.5)
        num_font.setWeight(QtGui.QFont.DemiBold)
        self._inline_font = num_font
        self.radius = max(float(radius), QtGui.QFontMetricsF(_font(owner, 12)).horizontalAdvance(edge.number)/2+5)
        if mode == "number":
            tw = QtGui.QFontMetricsF(num_font).horizontalAdvance(self.inline_text)
            pw = max(tw + 10.0, 32.0)
            ph = 17.5
            self.label_rect = QtCore.QRectF(-pw / 2.0, -ph / 2.0, pw, ph)
            bx = max(pw / 2.0 + 2.0, self.radius + 2.0)
            by = max(ph / 2.0 + 2.0, self.radius + 2.0 if radius > 16 else ph / 2.0 + 2.5)
            self.bounds = QtCore.QRectF(-bx, -by, bx * 2.0, by * 2.0)
        elif mode == "detail":
            self.bounds = QtCore.QRectF(-72, -27, 144, 54)
            self.label_rect = self.bounds
        else:
            self.bounds = QtCore.QRectF(0, 0, self.width, self.height)
            self.label_rect = self.bounds
        self.setPos(_point(position))
        self.setZValue(7)
        self.setAcceptHoverEvents(True)
        self.setCursor(_QT.PointingHandCursor)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setToolTip(edge.toolTip())
        self.setData(0, "peptide_" + mode)
        self.setData(1, edge.index)
        edge.labels.append(self)

    def _format_inline_text(self):
        row = self.edge.row
        if self.edge.kind == "water_bridge":
            legs = _water_distances(row)
            return "H₂O {:.2f}/{:.2f} Å".format(*legs) if legs else "H₂O"
        try:
            dist = float(row["distance"])
            if math.isfinite(dist) and dist > 0:
                return "{:.2f} Å".format(dist)
        except (KeyError, TypeError, ValueError):
            pass
        return self.edge.number

    def boundingRect(self):
        return self.bounds.adjusted(-1, -1, 1, 1)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        color = self.owner.kind_color(self.edge.kind)
        selected = self.edge.hovered or self.edge.index == getattr(self.owner, "_selected_index", None)
        if self.mode == "number":
            # B1 frameless minimalist inline distance badge (clean gap in dashed arc)
            rect = self.label_rect
            if selected:
                sfill = QtGui.QColor(color)
                sfill.setAlpha(32)
                painter.setPen(QtGui.QPen(color, 1.25))
                painter.setBrush(_surface_bg(self.owner))
                painter.drawRoundedRect(rect, rect.height() / 2.0, rect.height() / 2.0)
                painter.setPen(_QT.NoPen)
                painter.setBrush(sfill)
                painter.drawRoundedRect(rect, rect.height() / 2.0, rect.height() / 2.0)
            else:
                painter.setPen(_QT.NoPen)
                painter.setBrush(_surface_bg(self.owner))
                painter.drawRoundedRect(rect, 4.5, 4.5)
            font = QtGui.QFont(self._inline_font)
            if selected:
                font.setWeight(QtGui.QFont.Bold)
            painter.setFont(font)
            painter.setPen(color)
            painter.drawText(rect, _QT.AlignCenter, self.inline_text)
            return
        if self.mode == "detail":
            bcol = QtGui.QColor(color)
            bcol.setAlpha(155)
            painter.setPen(QtGui.QPen(bcol, 1.2))
            painter.setBrush(_surface_bg(self.owner))
            painter.drawRoundedRect(self.bounds, 8, 8)
            head_font = _font(self.owner, 12.5)
            head_font.setWeight(QtGui.QFont.DemiBold)
            painter.setFont(head_font)
            painter.setPen(color)
            name = _NAMES.get(self.edge.kind, self.edge.kind)
            if self.edge.kind == "water_bridge":
                name += " · 经水"
            if self.edge.status == "candidate":
                name = "候选" + name
            painter.drawText(QtCore.QRectF(-72, -25, 144, 22), _QT.AlignCenter, tr(name))
            val_font = _font(self.owner, 14 if self.edge.kind == "water_bridge" else 17)
            val_font.setWeight(QtGui.QFont.Bold)
            painter.setFont(val_font)
            painter.setPen(_color(self.owner))
            legs = _water_distances(self.edge.row) if self.edge.kind == "water_bridge" else None
            value = "{:.2f} / {:.2f} Å".format(*legs) if legs else tr("未提供两段距离") if self.edge.kind == "water_bridge" else "{:.2f} Å".format(float(self.edge.row["distance"]))
            painter.drawText(QtCore.QRectF(-72, -1, 144, 26), _QT.AlignCenter, value)
            return
        if selected:
            painter.setPen(_QT.NoPen)
            painter.setBrush(_color(self.owner, "selected"))
            painter.drawRoundedRect(self.bounds, 5, 5)
        swatch_pen = QtGui.QPen(color, 2.0)
        pattern = _dash_pattern(self.edge.kind, self.edge.status)
        if pattern is None:
            swatch_pen.setStyle(_QT.DotLine)
        else:
            swatch_pen.setDashPattern([3.2, 2.4])
        swatch_pen.setCapStyle(_QT.RoundCap)
        painter.setPen(swatch_pen)
        cy = self.height / 2.0
        painter.drawLine(QtCore.QPointF(2, cy), QtCore.QPointF(15, cy))
        if self.edge.kind in ("hbond", "halogen_bond"):
            _draw_arrowhead(painter, QtCore.QPointF(17, cy), QtCore.QPointF(10, cy), color, size=5.2, wing=2.6)
        painter.setFont(_font(self.owner, 11.5))
        painter.setPen(_color(self.owner, "muted"))
        number_width = max(22., QtGui.QFontMetricsF(_font(self.owner, 11.5)).horizontalAdvance(self.edge.number)+6.)
        painter.drawText(QtCore.QRectF(21, 0, number_width, self.height), _QT.AlignLeft | _QT.AlignVCenter, self.edge.number)
        name = _SHORT_NAMES.get(self.edge.kind, self.edge.kind)
        if self.edge.kind == "water_bridge":
            name = "经水"
        name = tr(name)
        if self.edge.row.get("source_warning") or self.edge.row.get("uncertain"):
            name += "†"
        painter.setPen(_color(self.owner))
        water = self.edge.kind == "water_bridge"
        distance_width = 68 if water else 44
        name_x = 21 + number_width + 2
        painter.drawText(QtCore.QRectF(name_x, 0, max(0., self.width-distance_width-name_x-5), self.height), _QT.AlignLeft | _QT.AlignVCenter, name)
        d_font = _font(self.owner, 11 if water else 11.5)
        d_font.setWeight(QtGui.QFont.DemiBold)
        painter.setFont(d_font)
        painter.setPen(color)
        legs = _water_distances(self.edge.row) if water else None
        value = "{:.2f}/{:.2f}".format(*legs) if legs else tr("未测") if water else "{:.2f} Å".format(float(self.edge.row["distance"]))
        painter.drawText(QtCore.QRectF(self.width-distance_width-4, 0, distance_width, self.height), _QT.AlignRight | _QT.AlignVCenter, value)

    def hoverEnterEvent(self, event):
        self.edge.hovered = True
        self.edge.refresh()
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self.edge.hovered = False
        self.edge.refresh()
        super().hoverLeaveEvent(event)

    def mousePressEvent(self, event):
        self._pressed = QtCore.QPointF(event.scenePos())
        event.accept()

    def mouseReleaseEvent(self, event):
        if (event.scenePos()-getattr(self, "_pressed", event.scenePos())).manhattanLength() < 6:
            QtCore.QTimer.singleShot(0, lambda owner=self.owner, index=self.edge.index: owner.activate_peptide_contact(index))
        event.accept()


def _trace_curve(points):
    points = [_point(p) for p in points]
    path = QtGui.QPainterPath(points[0])
    for i in range(len(points)-1):
        a, b, c, d = points[max(0, i-1)], points[i], points[i+1], points[min(len(points)-1, i+2)]
        path.cubicTo(b+(c-a)/6., c-(d-b)/6., c)
    return path


class _FragmentGroup(QtWidgets.QGraphicsItemGroup):
    """Move a complete detached fragment, never individual chemical atoms."""
    def __init__(self,owner,entry):
        super().__init__()
        self.owner=owner
        self.occurrence=str(entry.get("occurrence",entry["key"]))
        self.source_result=getattr(owner,"result",None)
        self.editor=getattr(owner,"_editor",None)
        self._dragging = self._invalid_preview = self._overlap_preview = False
        self._outline=QtGui.QPainterPath()
        editing=bool(getattr(owner,"_editing_enabled",False))
        self.locked=bool(self.editor and self.occurrence in self.editor.locked)
        self.setData(0,"peptide_fragment_edit")
        self.setData(1,self.occurrence)
        selected=self.occurrence in getattr(owner,'_selected_fragments',()) or getattr(owner,'_selected_fragment',None)==self.occurrence
        self.setZValue(6 if selected else 4)
        self.setFlag(QtWidgets.QGraphicsItem.ItemIsMovable,editing and not self.locked)
        self.setFlag(QtWidgets.QGraphicsItem.ItemIsSelectable,editing)
        self.setFlag(QtWidgets.QGraphicsItem.ItemIsFocusable,editing)
        self.setAcceptedMouseButtons(_QT.LeftButton if editing else _QT.NoButton)
        if editing:
            self.setCursor(_QT.ForbiddenCursor if self.locked else _QT.OpenHandCursor)
            self.setToolTip(entry["title"]["text"]+(" · 位置已锁定" if self.locked else " · 拖动整个残基图；布局菜单可锁定或撤销"))
        if entry.get("inactive"):
            self.setOpacity(.22)

    def refresh_outline(self):
        outline=QtGui.QPainterPath()
        outline.setFillRule(_QT.WindingFill)
        for item in self.childItems():
            if not item.isVisible():
                continue
            part=QtGui.QPainterPath()
            if isinstance(item,_BondItem):
                line=QtGui.QPainterPath(item.start);line.lineTo(item.end)
                stroke=QtGui.QPainterPathStroker();stroke.setWidth(8.)
                stroke.setCapStyle(_QT.RoundCap);part=stroke.createStroke(line)
            elif isinstance(item,_AtomItem):
                part.addEllipse(item.boundingRect().adjusted(-2,-2,2,2))
            elif isinstance(item,_LabelItem):
                part.addRoundedRect(item.boundingRect().adjusted(-2,-2,2,2),2.,2.)
            else:continue
            outline.addPath(item.mapToParent(part))
        self._outline=outline

    def shape(self):
        # Transparent corners between a title and its molecule must not steal
        # clicks from other fragments when the drawing is freely overlapped.
        return self._outline

    def paint(self,painter,option,widget=None):
        # scene.render (PNG/SVG/HTML) supplies no viewport widget. Selection
        # decorations belong only to live views, never the scientific figure.
        if widget is None or not getattr(self.owner,'_editing_enabled',False):return
        if self._dragging or self.isSelected() or self.occurrence in getattr(self.owner,'_selected_fragments',()) or getattr(self.owner,'_selected_fragment',None)==self.occurrence:
            color=_color(self.owner,'#e6b65c' if self._overlap_preview else 'accent')
            fill=QtGui.QColor(color);fill.setAlpha(23)
            color.setAlpha(115);pen=QtGui.QPen(color,1.)
            painter.setPen(pen);painter.setBrush(fill)
            painter.drawPath(self._outline)

    def mousePressEvent(self,event):
        self.owner._selected_fragment=self.occurrence
        for group in self.owner.fragment_groups.values():
            group.setZValue(6 if group is self else 4);group.update()
        self.owner._sync_layout_actions()
        if self.locked:
            self.owner.hint.setText("这个残基已锁定；在布局菜单中解锁后可移动。")
            event.accept(); return
        self.scene().clearSelection()
        self.setFocus(_QT.MouseFocusReason)
        super().mousePressEvent(event)
        self._dragging = self.owner.begin_fragment_drag(self)

    def mouseMoveEvent(self,event):
        if not self._dragging:
            event.accept(); return
        super().mouseMoveEvent(event)
        self.owner.preview_fragment_move(self,self.pos().x(),self.pos().y())

    def keyPressEvent(self,event):
        if event.key() == _QT.Key_Escape and self._dragging:
            self.owner.cancel_fragment_preview()
            event.accept(); return
        super().keyPressEvent(event)

    def sceneEvent(self,event):
        if event.type() == QtCore.QEvent.UngrabMouse and self._dragging:
            self._dragging=False
            self.owner.finish_fragment_drag(self)
        return super().sceneEvent(event)

    def mouseReleaseEvent(self,event):
        dragging, self._dragging = self._dragging, False
        super().mouseReleaseEvent(event)
        if dragging:
            self.owner.finish_fragment_drag(self)


_KIND_PRIORITY = {
    "metal_coordination": 8,
    "salt_bridge": 7,
    "hbond": 6,
    "halogen_bond": 5,
    "water_bridge": 4,
    "pi_stacking": 3,
    "cation_pi": 2,
    "hydrophobic": 1,
}


def _collect_contact_semantics(contacts):
    """Map interacting atom IDs -> highest-priority interaction kind for B1 halos."""
    atom_kinds = {}
    all_contact_atoms = set()
    for contact in contacts:
        row = contact["row"]
        kind = row.get("type", "")
        prio = _KIND_PRIORITY.get(kind, 0)
        for side in ("a_ids", "b_ids"):
            for aid in row.get(side, ()):
                all_contact_atoms.add(str(aid))
        for pair in row.get("atom_pairs", ()):
            for aid in pair[:2]:
                all_contact_atoms.add(str(aid))
        if kind in ("pi_stacking",):
            # Aromatic stacking uses crisp ring-centroid anchors instead of 6 atom halos
            continue
        if kind == "cation_pi":
            # Only put atom halo on the cation endpoint(s), not all 6 aromatic carbons
            target_ids = []
            for side in ("a_ids", "b_ids"):
                ids = [str(i) for i in row.get(side, ())]
                if 0 < len(ids) < 5:
                    target_ids.extend(ids)
        else:
            pairs = row.get("atom_pairs") or ()
            if pairs:
                if kind == "hydrophobic":
                    # Only highlight the primary anchor carbon pair where the dashed line lands
                    target_ids = [str(aid) for aid in pairs[0][:2]]
                else:
                    target_ids = [str(aid) for pair in pairs for aid in pair[:2]]
            else:
                target_ids = [str(i) for side in ("a_ids", "b_ids") for i in row.get(side, ())]
        for aid in target_ids:
            prev = atom_kinds.get(aid)
            if prev is None or prio > _KIND_PRIORITY.get(prev, 0):
                atom_kinds[aid] = kind
    return atom_kinds, all_contact_atoms


def _ring_bond_centers(fragment, positions):
    centers = {}
    for cycle in fragment.get("rings", ()):
        ids = [str(aid) for aid in cycle if str(aid) in positions]
        if len(ids) < 3:
            continue
        cx = sum(float(positions[aid][0]) for aid in ids) / len(ids)
        cy = sum(float(positions[aid][1]) for aid in ids) / len(ids)
        centroid = (cx, cy)
        n = len(ids)
        for i in range(n):
            u, v = ids[i], ids[(i + 1) % n]
            key = (u, v) if u < v else (v, u)
            centers.setdefault(key, centroid)
    return centers


def _active_fragment_atoms(entry, fragment, atoms, all_contact_atoms, detail):
    if detail or entry.get("role") == "ligand":
        return set(atoms)
    seed = {str(i) for i in entry.get("highlight_ids", ()) if str(i) in atoms}
    seed |= (set(atoms) & all_contact_atoms)
    if not seed:
        return set(atoms)
    active = set(seed)
    # Keep entire contacting rings crisp and whole
    for cycle in fragment.get("rings", ()):
        ring_set = {str(aid) for aid in cycle if str(aid) in atoms}
        if ring_set & seed:
            active |= ring_set
    # Expand 1 bond around seed so functional groups (e.g. COO-, NH-C=O, CH2-NH3+) stay cohesive
    first_ring = set()
    for a, b, _order in fragment.get("bonds", ()):
        a, b = str(a), str(b)
        if a in seed and b in atoms:
            active.add(b)
            first_ring.add(b)
        if b in seed and a in atoms:
            active.add(a)
            first_ring.add(a)
    # Include sibling heteroatoms on the same terminal carbon (e.g. both O in COO-, both N in guanidinium)
    for a, b, _order in fragment.get("bonds", ()):
        a, b = str(a), str(b)
        if a in first_ring and b in atoms and str(atoms[b].get("elem", "")).upper() != "C":
            active.add(b)
        if b in first_ring and a in atoms and str(atoms[a].get("elem", "")).upper() != "C":
            active.add(a)
    return active


def _atom_trim(atom, degree, is_ligand):
    elem = str(atom.get("elem", "?")).upper()
    if elem == "C" and degree and not _charge(atom):
        return 0.0
    base = 11.5 if is_ligand else 10.0
    return base + (2.0 if len(elem) >= 2 else 0.0)


def render_peptide_scene(owner, plan):
    """Add a plan to ``owner.scene`` and return LigandDiagram-compatible maps.

    The caller clears the scene before rendering. Returned atom keys include
    occurrence identity because one receptor fragment can occur at several
    peptide sites. Contact dictionaries always retain original source indices.
    """
    scene = owner.scene
    regional = bool(plan.get("diagram_regions"))
    role_labels = dict(A="受体区域 A", B="选取区域 B")
    role_labels.update(plan.get("region_labels") or {})
    same_chain_region = regional and any(
        "选取" in str(entry.get("title", {}).get("text", ""))
        for entry in plan.get("fragments", ())
    )
    trace_side = plan.get("trace_side") if regional else None
    trace_color = "side_" + trace_side.lower() if trace_side in ("A", "B") else "muted" if regional else "side_b"
    atom_items, node_items, number_items, fragment_groups = {}, {}, {}, {}
    pair_indices, pair_edges = defaultdict(list), defaultdict(list)
    detail = plan.get("view") == "detail" or plan.get("detail_index") is not None
    contacts = list(plan.get("contacts", []))
    indices = [int(c["index"]) for c in contacts]
    if len(set(indices)) != len(indices):
        raise ValueError("多肽图出现重复的接触记录编号。")
    contact_atom_kinds, all_contact_atoms = _collect_contact_semantics(contacts)
    edges = {}
    for contact in contacts:
        edge = PeptideContactItem(owner, contact)
        if regional:
            edge.setToolTip(_tooltip([role_labels["A"] + " ↔ " + role_labels["B"]]) + edge.toolTip())
        scene.addItem(edge)
        edges[edge.index] = edge
        pair_indices[edge.pair].append(edge.index)
        pair_edges[edge.pair].append(edge)

    trace_segments = []
    for point in plan.get("trace", []):
        if not trace_segments or point.get("break_before") or point.get("segment") != trace_segments[-1][-1].get("segment"):
            trace_segments.append([])
        trace_segments[-1].append(point)
    for segment in trace_segments:
        if len(segment) > 1:
            item = scene.addPath(_trace_curve([p["point"] for p in segment]), QtGui.QPen(_color(owner, trace_color), 2.8))
            item.setData(0, "peptide_contour")
            if trace_side in ("A", "B"):
                item.setData(1, trace_side)
                item.setToolTip(_tooltip([role_labels[trace_side], "所显示区域的主链轮廓"]))
            item.setZValue(1)
            item.setAcceptedMouseButtons(_QT.NoButton)
    for label in plan.get("trace_labels", []):
        if label.get("from") is not None:
            a, b = _point(label["from"]), _point(label["point"])
            b.setY(b.y()-5 if b.y() > a.y() else b.y()+5)
            line = scene.addLine(QtCore.QLineF(a, b), QtGui.QPen(_color(owner, "border"), .8))
            line.setAcceptedMouseButtons(_QT.NoButton)
            line.setZValue(1)
            marker = scene.addEllipse(a.x()-2.7, a.y()-2.7, 5.4, 5.4, QtGui.QPen(_color(owner, "base"), .7), QtGui.QBrush(_color(owner, trace_color)))
            marker.setZValue(2)
            if regional:
                marker.setData(0, "peptide_region_trace_marker")
                marker.setData(1, trace_side)
        scene.addItem(_LabelItem(owner, label["text"], label["point"], int(label.get("size", 12)),
                                 label.get("anchor", "middle"), trace_color if regional else label.get("color", "side_b")))

    selected_ids = set()
    if detail and contacts:
        row = contacts[0]["row"]
        selected_ids.update(str(i) for side in ("a_ids", "b_ids") for i in row.get(side, []))
        selected_ids.update(str(i) for pair in row.get("atom_pairs", []) for i in pair[:2])
    for entry in plan.get("fragments", []):
        fragment_items = []
        fragment = entry["fragment"]
        role = entry.get("role", "receptor")
        is_ligand = (role == "ligand") or detail
        analysis_side = entry.get("analysis_side", fragment.get("analysis_side")) if regional else None
        analysis_role = role_labels.get(analysis_side) if analysis_side in ("A", "B") else None
        title_color = "side_" + analysis_side.lower() if analysis_side in ("A", "B") else "text"
        occurrence = entry.get("occurrence", entry["key"])
        positions = {str(k): p for k, p in entry["positions"].items()}
        atoms = {str(a["id"]): a for a in fragment.get("atoms", []) if str(a.get("elem", "")).upper() not in {"H", "D", "T"}}
        if set(atoms)-set(positions):
            raise ValueError("多肽图缺少残基原子的二维位置。")
        hidden_ids = set() if detail else {str(i) for i in entry.get("hidden_atom_ids", ()) if str(i) in atoms}
        visible_atoms = {aid: atom for aid, atom in atoms.items() if aid not in hidden_ids}
        if not visible_atoms:
            hidden_ids = set()
            visible_atoms = dict(atoms)
        degree = defaultdict(int)
        valid_bonds = []
        for a, b, order in fragment.get("bonds", []):
            a, b = str(a), str(b)
            if a in visible_atoms and b in visible_atoms:
                degree[a] += 1
                degree[b] += 1
                valid_bonds.append((a, b, order))
        ring_centers = _ring_bond_centers(fragment, positions)
        active_atoms = _active_fragment_atoms(entry, fragment, visible_atoms, all_contact_atoms, detail)
        for a, b, order in valid_bonds:
            bkey = (a, b) if a < b else (b, a)
            bond_active = is_ligand or (a in active_atoms and b in active_atoms)
            bond_item = _BondItem(
                owner, positions[a], positions[b], order,
                ring_center=ring_centers.get(bkey),
                is_ligand=is_ligand,
                is_active=bond_active,
                trim_start=_atom_trim(visible_atoms[a], degree[a], is_ligand),
                trim_end=_atom_trim(visible_atoms[b], degree[b], is_ligand),
            )
            scene.addItem(bond_item)
            fragment_items.append(bond_item)
        for port in entry.get("ports", []):
            inside = str(port["inside"])
            if inside not in visible_atoms or inside not in positions:
                continue
            disulfide = bool(port.get("disulfide"))
            outside = port.get("outside", {})
            port_bond = _BondItem(
                owner, positions[inside], port["end"], port.get("order", 1),
                port=True, disulfide=disulfide, is_ligand=False, is_active=disulfide,
                trim_start=_atom_trim(visible_atoms[inside], degree[inside], is_ligand),
                trim_end=9.0 if disulfide else 0.0,
            )
            port_bond.setToolTip(_tooltip(["源二硫键连接" if disulfide else "同链肽键截断 (~)",
                                           str(outside.get("resn", "")) + " " + str(outside.get("resi", "")),
                                           outside.get("name", "")]))
            scene.addItem(port_bond)
            fragment_items.append(port_bond)
            if disulfide:
                point = _point(port["end"])
                label = _LabelItem(owner, "S", (point.x(), point.y()+4), 14,
                                   color="#ebd58b" if _is_dark(owner) else "#b45309", z=4, background=True)
                label.setToolTip(port_bond.toolTip())
                scene.addItem(label)
                fragment_items.append(label)
                ds_label = _LabelItem(owner, str(outside.get("resn", "CYS")) + " " + str(outside.get("resi", "")),
                                      (point.x(), point.y()+20), 11, color="muted")
                scene.addItem(ds_label)
                fragment_items.append(ds_label)
        isolated = {str(i) for i in fragment.get("isolated", [])}
        # Insert visible atoms first so hit-testing and first-atom lookup always land on visible ink,
        # while retaining hidden non-contact backbone atoms in atom_items for source completeness.
        ordered_atoms = list(visible_atoms.items()) + [(aid, atoms[aid]) for aid in atoms if aid in hidden_ids]
        for atom_id, atom in ordered_atoms:
            is_hidden = atom_id in hidden_ids
            item = _AtomItem(
                owner, atom, degree[atom_id],
                detail=detail,
                selected=atom_id in selected_ids,
                isolated=atom_id in isolated,
                analysis_role=analysis_role,
                is_ligand=is_ligand,
                is_active=(atom_id in active_atoms),
                contact_kind=(None if detail or is_hidden else contact_atom_kinds.get(atom_id)),
                hidden=is_hidden,
            )
            if analysis_side in ("A", "B"):
                item.setData(2, analysis_side)
            item.setPos(_point(positions[atom_id]))
            scene.addItem(item)
            fragment_items.append(item)
            atom_items[(occurrence, atom_id)] = item
        title = entry.get("title", {})
        if title:
            item = _ResidueTitleItem(
                owner, title["text"], title["point"], 14 if detail else 13,
                title.get("anchor", "middle"), title_color,
                fragment=fragment, role=role, regional=regional,
                analysis_side=analysis_side, show_role_prefix=same_chain_region,
            )
            item.setData(0, "peptide_residue_title")
            item.setData(1, occurrence)
            residue = str(fragment.get("residueKey", entry["key"]))
            item.setToolTip(_tooltip([analysis_role, residue]) if analysis_role else residue)
            if analysis_side in ("A", "B"):
                item.setData(2, analysis_side)
            scene.addItem(item)
            fragment_items.append(item)
            node_items[occurrence] = item
        if not detail:
            group=_FragmentGroup(owner,entry)
            # Preserve exact creation/stack order in O(k) without O(N^2) scene scans.
            scene.addItem(group)
            for item in fragment_items:
                group.addToGroup(item)
            group.refresh_outline()
            fragment_groups[occurrence]=group
    for contact in contacts:
        edge = edges[int(contact["index"])]
        if contact.get("number_offset") and contact.get("number_leader"):
            # Association only: the coloured dashed interaction itself stays
            # atom-to-atom and smooth. Its badge remains independently
            # clickable, while this quiet leader never captures a mouse hit.
            _make_number_leader(owner,edge,contact['number_leader'])
        label = PeptideContactLabel(owner, edge, contact["label"], mode="detail" if detail else "number", radius=contact.get("radius", 14))
        scene.addItem(label)
        number_items[edge.index] = [label]
    index_entries = list(plan.get("index_entries", []))
    notes = list(plan.get("notes", []))
    if index_entries:
        min_y = min(float(_point(e["position"]).y()) for e in index_entries)
        note_ys = [float(_point(n["point"]).y()) for n in notes
                   if min_y - 45.0 <= float(_point(n["point"]).y()) <= min_y]
        rule_y = max(4.0, (min(note_ys) - 18.0) if note_ys else (min_y - 14.0))
        rule_pen = QtGui.QPen(_color(owner, "divider"), 1.0)
        rule = scene.addLine(QtCore.QLineF(20.0, rule_y, max(40.0, float(plan["width"]) - 20.0), rule_y), rule_pen)
        rule.setZValue(0.2)
        rule.setAcceptedMouseButtons(_QT.NoButton)
        rule.setData(0, "peptide_index_rule")
    for entry in index_entries:
        edge = edges.get(int(entry["index"]))
        if edge is None:
            raise ValueError("多肽图索引引用了不存在的接触记录。")
        item = PeptideContactLabel(owner, edge, entry["position"], mode="index", width=entry.get("width", 145), height=entry.get("height", 22))
        scene.addItem(item)
        number_items.setdefault(edge.index, []).append(item)
    for note in notes:
        scene.addItem(_LabelItem(owner, note["text"], note["point"], int(note.get("size", 12)),
                                 note.get("anchor", "middle"), note.get("color", "muted")))
    scene.setSceneRect(0., 0., float(plan["width"]), float(plan["height"]))
    return dict(atom_items=atom_items, pair_indices=dict(pair_indices), pair_edges=dict(pair_edges),
                node_items=node_items, number_items=number_items, fragment_groups=fragment_groups, fragments=len(plan.get("fragments", [])))
