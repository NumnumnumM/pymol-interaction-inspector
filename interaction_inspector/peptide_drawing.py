"""Qt rendering of detached peptide drawing plans.

No PyMOL calls or chemistry perception occur here. The scene contains the same
items for interactive viewing, PNG and vector SVG export, including every
individual source contact in an overview.
"""

from collections import defaultdict
from html import escape
import math

from .i18n import tr, trf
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


# Interaction layers (render_state["layer"]): contacts outside the active layer are
# dimmed, never dropped, so every source contact stays present in every figure.
LAYER_KINDS = {
    "polar": frozenset(("hbond", "water_bridge", "halogen_bond", "metal_coordination")),
    "hydrophobic": frozenset(("hydrophobic",)),
    "ionic_pi": frozenset(("salt_bridge", "pi_stacking", "cation_pi")),
}
_PILL_MODES = ("pill", "spine_chip", "gap_pill")
_DIM_LAYER = 0.14
_DIM_FOCUS = 0.10
_DIM_FRAGMENT = 0.18


def layer_includes(layer, kind):
    layer = str(layer or "all")
    return layer == "all" or layer not in LAYER_KINDS or kind in LAYER_KINDS[layer]


def hydrophobic_ink(owner):
    """Single sage-green token for every hydrophobic mark (edge, badge, legend)."""
    return QtGui.QColor("#4ade80" if _is_dark(owner) else "#15803d")


def ribbon_colors(dark):
    """Neutral slate N->C gradient: cyan/teal is reserved for H-bond data ink."""
    return (("#7b8799", "#93a0b3", "#aab6c8") if dark
            else ("#64748b", "#7d8da3", "#97a5b8"))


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
    """Frameless minimalist residue label: supports classic pills and editorial PoseView/S1 styles."""

    def __init__(self, owner, text, point, size=12, anchor="middle", color="text", z=5, *,
                 fragment=None, role="receptor", regional=False, analysis_side=None,
                 show_role_prefix=False, editorial_style=None):
        super().__init__(owner, text, point, size=size, anchor=anchor, color=color, z=z, background=False)
        self.fragment = fragment or {}
        self.role = role
        self.regional = regional
        self.analysis_side = analysis_side
        self.show_role_prefix = show_role_prefix
        self.editorial_style = editorial_style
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
        if self.editorial_style == "ribbon_ca":
            return core, "", "ligand"
        if self.editorial_style == "hydrophobic":
            # Ink encodes the residue's own property; the green mark encodes the contact.
            return core, "", _RESIDUE_PROP.get(resn.upper(), "hydrophobic")
        if self.editorial_style == "receptor":
            return core, chain, _RESIDUE_PROP.get(resn.upper(), "default")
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
        is_frameless_ed = (self.editorial_style in ("hydrophobic", "receptor") and not self.show_role_prefix)
        font = _font(self.owner, 12.0 if self.editorial_style == "receptor" else 11.5)
        font.setWeight(QtGui.QFont.Bold)
        self._pill_font = font
        tw = QtGui.QFontMetricsF(font).horizontalAdvance(label)
        has_dot = (self.role != "ligand" and not self.show_role_prefix
                   and self.editorial_style in (None, "receptor"))
        dot_space = 14.0 if has_dot else (4.0 if is_frameless_ed else 9.0)
        chain_w = 0.0
        if chain_badge:
            cf = _font(self.owner, 9.5)
            cf.setWeight(QtGui.QFont.Bold)
            self._chain_font = cf
            chain_w = max(15.0, QtGui.QFontMetricsF(cf).horizontalAdvance(chain_badge) + 6.0) + 5.0
        else:
            self._chain_font = None
        pad_r = 4.0 if is_frameless_ed else 10.0
        pw = dot_space + tw + chain_w + pad_r
        ph = 22.0 if self.editorial_style == "ribbon_ca" else (20.0 if is_frameless_ed else 21.0)
        x0 = -pw / 2.0 if self.anchor in ("middle", "center") else -pw if self.anchor in ("end", "right") else 0.0
        self._pill_rect = QtCore.QRectF(x0, -ph + 4.5, pw, ph)
        self._has_dot = has_dot
        self._dot_space = dot_space
        self._chain_w = chain_w
        self._frameless_editorial = is_frameless_ed
        self.bounds = self._pill_rect.adjusted(-1.5, -1.5, 1.5, 1.5)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        rect = self._pill_rect
        dark = _is_dark(self.owner)

        # Editorial PoseView frameless receptor (colored property dot + tinted ink) & hydrophobic green labels
        if self._frameless_editorial:
            if self.editorial_style == "hydrophobic":
                ink_col = QtGui.QColor(_prop_style(self.owner, self._prop)[2])
                dot_col = None
            else:
                _fill_hex, border_hex, ink_hex = _prop_style(self.owner, self._prop)
                ink_col = QtGui.QColor(ink_hex)
                dot_col = QtGui.QColor(border_hex)
            if self._has_dot and dot_col is not None:
                painter.setPen(_QT.NoPen)
                painter.setBrush(dot_col)
                painter.drawEllipse(QtCore.QPointF(rect.left() + 6.8, rect.center().y()), 3.3, 3.3)
            painter.setFont(self._pill_font)
            painter.setPen(ink_col)
            text_rect = QtCore.QRectF(rect.left() + self._dot_space, rect.top(),
                                      rect.width() - self._dot_space - self._chain_w - 2.0, rect.height())
            painter.drawText(text_rect, _QT.AlignLeft | _QT.AlignVCenter, self._pill_label)
            if self._chain_badge and self._chain_font is not None:
                cw = self._chain_w - 5.0
                crect = QtCore.QRectF(rect.right() - cw - 2.0, rect.top() + 2.5, cw, rect.height() - 5.0)
                badge_col = QtGui.QColor("#94a3b8" if dark else "#475569")
                badge_bg = QtGui.QColor("#334155" if dark else "#e2e8f0")
                badge_bg.setAlpha(180 if dark else 210)
                painter.setPen(_QT.NoPen)
                painter.setBrush(badge_bg)
                painter.drawRoundedRect(crect, 4.0, 4.0)
                painter.setFont(self._chain_font)
                painter.setPen(badge_col)
                painter.drawText(crect, _QT.AlignCenter, self._chain_badge)
            return

        # Editorial S1 real-shape ribbon CA badge (crisp sky-blue ringed pill sitting on the ribbon)
        if self.editorial_style == "ribbon_ca" and not self.show_role_prefix:
            fill_col = QtGui.QColor("#1e293b" if dark else "#f8fafc")
            border_col = QtGui.QColor("#94a3b8" if dark else "#64748b")
            ink_col = QtGui.QColor("#f1f5f9" if dark else "#0f172a")
            painter.setPen(_QT.NoPen)
            painter.setBrush(QtGui.QColor(15, 23, 42, 34 if dark else 18))
            painter.drawRoundedRect(rect.translated(0.0, 1.4), rect.height() / 2.0, rect.height() / 2.0)
            painter.setPen(QtGui.QPen(border_col, 1.4))
            painter.setBrush(fill_col)
            painter.drawRoundedRect(rect, rect.height() / 2.0, rect.height() / 2.0)
            painter.setFont(self._pill_font)
            painter.setPen(ink_col)
            painter.drawText(rect, _QT.AlignCenter, self._pill_label)
            return

        if self.show_role_prefix and self.analysis_side in ("A", "B"):
            ink_col = _color(self.owner, self.color)
            fill_col = QtGui.QColor(ink_col)
            fill_col.setAlpha(24 if not dark else 34)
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


class _RibbonItem(QtWidgets.QGraphicsItem):
    """3D shaded N->C gradient ribbon representing the peptide's genuine 3D CA fold."""

    def __init__(self, owner, points, trace_color="side_b", *, regional=False):
        super().__init__()
        self.owner = owner
        self._pts = [_point(p) for p in points]
        self._path = _trace_curve(self._pts)
        self._trace_color = trace_color
        self._regional = bool(regional)
        self._pen = QtGui.QPen(_color(owner, trace_color), 8.8, _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin)
        self._bounds = self._path.boundingRect().adjusted(-14.0, -14.0, 14.0, 16.0)
        self.setZValue(1)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_contour")

    def pen(self):
        return QtGui.QPen(self._pen)

    def path(self):
        return QtGui.QPainterPath(self._path)

    def boundingRect(self):
        return self._bounds

    def paint(self, painter, option, widget=None):
        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        dark = _is_dark(self.owner)
        # 0. Crisp surface halo keeping nearby lines visually separated from ribbon
        #    (scaffold ink must never outweigh contact data ink: tube 5.8 < contact 2.1x2+).
        halo_col = QtGui.QColor(_surface_bg(self.owner))
        painter.setBrush(_QT.NoBrush)
        painter.setPen(QtGui.QPen(halo_col, 9.2, _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin))
        painter.drawPath(self._path)

        # 1. Soft depth drop shadow
        painter.save()
        painter.translate(0.0, 1.6)
        shadow = QtGui.QPen(QtGui.QColor(15, 23, 42, 36 if dark else 22), 6.4,
                            _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin)
        painter.setPen(shadow)
        painter.setBrush(_QT.NoBrush)
        painter.drawPath(self._path)
        painter.restore()

        # 2. Smooth N->C 3D tube gradient
        grad = QtGui.QLinearGradient(self._pts[0], self._pts[-1])
        if self._regional:
            base_c = _color(self.owner, self._trace_color)
            grad.setColorAt(0.0, base_c.darker(115))
            grad.setColorAt(0.5, base_c)
            grad.setColorAt(1.0, base_c.lighter(118))
        else:
            c0, c1, c2 = ribbon_colors(dark)
            grad.setColorAt(0.0, QtGui.QColor(c0))
            grad.setColorAt(0.5, QtGui.QColor(c1))
            grad.setColorAt(1.0, QtGui.QColor(c2))
        tube_pen = QtGui.QPen(QtGui.QBrush(grad), 5.8, _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin)
        painter.setPen(tube_pen)
        painter.drawPath(self._path)

        # 3. Specular glossy ridge highlight
        painter.save()
        painter.translate(0.0, -1.2)
        hi_pen = QtGui.QPen(QtGui.QColor(255, 255, 255, 70 if dark else 100), 1.4,
                            _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin)
        painter.setPen(hi_pen)
        painter.drawPath(self._path)
        painter.restore()
        painter.restore()


class _GapBridgeItem(QtWidgets.QGraphicsItem):
    """Subtle dashed bridge with residue-span pill for trimmed tails or skipped loops."""

    def __init__(self, owner, start, end, label=""):
        super().__init__()
        self.owner = owner
        self.start = _point(start)
        self.end = _point(end)
        self.label = str(label or "")
        self._font = _font(owner, 10)
        self._font.setWeight(QtGui.QFont.DemiBold)
        mid = QtCore.QPointF((self.start.x() + self.end.x()) * 0.5,
                             (self.start.y() + self.end.y()) * 0.5)
        tw = (QtGui.QFontMetricsF(self._font).horizontalAdvance(self.label) + 12.0) if self.label else 0.0
        self._pill = QtCore.QRectF(mid.x() - tw * 0.5, mid.y() - 9.0, tw, 18.0) if self.label else QtCore.QRectF()
        self._bounds = QtCore.QRectF(self.start, self.end).normalized().united(self._pill).adjusted(-4, -4, 4, 4)
        self.setZValue(0.8)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_trace_gap")

    def boundingRect(self):
        return self._bounds

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        dark = _is_dark(self.owner)
        line_col = QtGui.QColor("#64748b" if dark else "#94a3b8")
        pen = QtGui.QPen(line_col, 1.8, _QT.DashLine, _QT.RoundCap)
        pen.setDashPattern([4.0, 4.8])
        painter.setPen(pen)
        painter.drawLine(self.start, self.end)
        if self.label and not self._pill.isEmpty():
            bg = QtGui.QColor("#1e293b" if dark else "#f8fafc")
            bd = QtGui.QColor("#475569" if dark else "#cbd5e1")
            ink = QtGui.QColor("#cbd5e1" if dark else "#64748b")
            painter.setPen(QtGui.QPen(bd, 1.0))
            painter.setBrush(bg)
            painter.drawRoundedRect(self._pill, 9.0, 9.0)
            painter.setFont(self._font)
            painter.setPen(ink)
            painter.drawText(self._pill, _QT.AlignCenter, self.label)


def _pill_exit_distance(origin, ux, uy, pill_rect, margin=1.2):
    """Exact ray exit distance from ``origin`` along unit ``(ux, uy)`` out of a stadium pill."""
    r = pill_rect.height() * 0.5
    if r <= 1e-4:
        return 0.0
    half_flat = max(0.0, pill_rect.width() * 0.5 - r)
    ox = origin.x() - pill_rect.center().x()
    oy = origin.y() - pill_rect.center().y()
    # Check flat horizontal edges (y = +-r) first.
    if abs(uy) > 1e-6:
        t_y = ((r if uy > 0.0 else -r) - oy) / uy
        if t_y >= 0.0 and abs(ox + ux * t_y) <= half_flat + 1e-6:
            return t_y + margin
    # Otherwise intersect the left or right semicircular endcap.
    sx = 1.0 if (ux > 1e-6 or (abs(ux) <= 1e-6 and ox >= 0.0)) else -1.0
    rx = ox - sx * half_flat
    ry = oy
    b = rx * ux + ry * uy
    c = rx * rx + ry * ry - r * r
    disc = b * b - c
    if disc < 0.0:
        return max(0.0, r + margin)
    t_hit = -b + math.sqrt(disc)
    return max(0.0, t_hit + margin)


def _elliptical_trim(rect, ux, uy, *, pad_x=2.0, pad_y=1.8, lo=7.0, hi=12.5):
    """Directional elliptical clearance outside a centered atom label rect."""
    rx = max(4.0, rect.width() * 0.5 + pad_x)
    ry = max(4.0, rect.height() * 0.5 + pad_y)
    denom = math.hypot(ux / rx, uy / ry)
    if denom <= 1e-6:
        return lo
    return max(lo, min(hi, 1.0 / denom))


def _rect_exit_trim(rect, ux, uy, *, pad_x=2.2, pad_y=1.8, lo=7.0, hi=22.0):
    """Exact ray exit distance from local (0, 0) along unit (ux, uy) out of padded ``rect``."""
    x0, y0 = rect.left() - pad_x, rect.top() - pad_y
    x1, y1 = rect.right() + pad_x, rect.bottom() + pad_y
    ts = []
    if ux > 1e-6 and x1 > 0.0:
        ts.append(x1 / ux)
    elif ux < -1e-6 and x0 < 0.0:
        ts.append(x0 / ux)
    if uy > 1e-6 and y1 > 0.0:
        ts.append(y1 / uy)
    elif uy < -1e-6 and y0 < 0.0:
        ts.append(y0 / uy)
    if not ts:
        return lo
    return max(lo, min(hi, min(ts)))


def _heteroatom_formula(atom, full_bo, full_deg, has_unknown_bo, *, visible_nbr_xs=()):
    """Derive scientifically accurate typographic formula tokens (OH/HO/NH/NH2/NH3/SH) from input valences.

    Uses COMPLETE heavy-atom bond orders (including hidden backbone bonds and external ports)
    so hiding non-contacting backbone atoms never alters a heteroatom's valence or hydrogen count.
    Returns ``(tokens, anchor_idx)`` or ``None`` to fall back to bare element symbol.
    """
    elem = str(atom.get("elem", "")).upper()
    if elem not in ("N", "O", "S") or has_unknown_bo:
        return None
    try:
        raw_q = float(atom.get("formal_charge", 0))
    except (ValueError, TypeError):
        return None
    if not math.isfinite(raw_q) or abs(raw_q - round(raw_q)) > 1e-6:
        return None
    q = int(round(raw_q))
    if q not in (-1, 0, 1):
        return None
    resn = str(atom.get("resn", "")).upper()
    name = str(atom.get("name", "")).upper()
    h_count = 0
    if elem == "N" and q == 0 and resn == "TRP" and name == "NE1" and full_deg == 2:
        # Indole pyrrole-like NE1 has 1 H even when PDB/PyMOL encodes aromatic bonds as 1.5.
        h_count = 1
    else:
        if abs(full_bo - round(full_bo)) > 1e-6:
            return None
        bo_int = int(round(full_bo))
        if elem == "O":
            h_count = max(0, min(2, (2 + q) - bo_int))
        elif elem == "N":
            h_count = max(0, min(3, (3 + q) - bo_int))
        elif elem == "S":
            h_count = 1 if (q == 0 and bo_int == 1) else 0
    if h_count <= 0:
        return None
    # Water is always H2O; terminal heteroatoms whose bond enters from the right write HO / H2N / H3N.
    # Return (tokens, anchor_token_idx, anchor_char_idx) so adjacent base letters share native kerning
    # and SVG text nodes while the bonded heavy atom stays centered dead-on (0, 0).
    if elem == "O" and h_count == 2 and full_deg == 0:
        return ([("H", "base"), ("2", "sub"), ("O", "base")], 2, 0)
    h_left = (len(visible_nbr_xs) == 1 and visible_nbr_xs[0] > 4.0)
    if h_left:
        if h_count == 1:
            return ([("H" + elem, "base")], 0, 1)
        return ([("H", "base"), (str(h_count), "sub"), (elem, "base")], 2, 0)
    if h_count == 1:
        return ([(elem + "H", "base")], 0, 0)
    return ([(elem + "H", "base"), (str(h_count), "sub")], 0, 0)


class _StemItem(QtWidgets.QGraphicsItem):
    """Thin sky-blue dotted tether joining a ribbon CA badge to its explicit Cα atom."""

    def __init__(self, owner, start, end, *, trim_start=0.0, trim_end=0.0):
        super().__init__()
        self.owner = owner
        self.start = _point(start)
        self.end = _point(end)
        self.trim_start = float(trim_start)
        self.trim_end = float(trim_end)
        self.setZValue(1.8)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setToolTip(_tooltip(["主链 Cα 定位引线（非共价键）"]))
        self.setData(0, "peptide_ribbon_stem")

    def boundingRect(self):
        return QtCore.QRectF(self.start, self.end).normalized().adjusted(-4.0, -4.0, 4.0, 4.0)

    def paint(self, painter, option, widget=None):
        dx = self.end.x() - self.start.x()
        dy = self.end.y() - self.start.y()
        length = math.hypot(dx, dy)
        if length < 1e-4:
            return
        ux, uy = dx / length, dy / length
        t1, t2 = self.trim_start, self.trim_end
        if t1 + t2 >= length - 2.0:
            avail = max(0.0, length - 2.0)
            scale = avail / max(t1 + t2, 1e-6)
            t1, t2 = t1 * scale, t2 * scale
        if length - t1 - t2 < 1.5:
            return
        a = QtCore.QPointF(self.start.x() + ux * t1, self.start.y() + uy * t1)
        b = QtCore.QPointF(self.end.x() - ux * t2, self.end.y() - uy * t2)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        dark = _is_dark(self.owner)
        raw_col = "#94a3b8" if dark else "#64748b"
        color = QtGui.QColor(_legible(raw_col, (_surface_bg(self.owner).name(),)))
        color.setAlpha(200 if dark else 190)
        pen = QtGui.QPen(color, 1.35, _QT.DotLine, _QT.RoundCap)
        pen.setDashPattern([0.55, 2.85])
        painter.setPen(pen)
        painter.drawLine(a, b)


class _ArcAnchorItem(QtWidgets.QGraphicsItem):
    """Invisible geometric handle along a PoseView hydrophobic spline for edit dragging."""

    def __init__(self, arc_points):
        super().__init__()
        pts = [_point(p) for p in arc_points]
        self._pts = pts
        self.start = pts[min(1, len(pts) - 1)]
        self.end = pts[max(0, len(pts) - 2)]
        self.setZValue(1)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_arc_anchor")

    def boundingRect(self):
        return QtCore.QRectF(self.start, self.end).normalized().adjusted(-4.0, -4.0, 4.0, 4.0)

    def paint(self, painter, option, widget=None):
        return


class _AtomItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, atom, degree, *, detail=False, selected=False, isolated=False,
                 analysis_role=None, is_ligand=True, is_active=True, contact_kind=None,
                 hidden=False, ca_label=False, formula_tokens=None, anchor_token_idx=0,
                 anchor_char_idx=0, editorial=False):
        super().__init__()
        self.owner, self.atom = owner, atom
        self._hidden = bool(hidden)
        self.ca_label = bool(ca_label) and not self._hidden
        self.editorial = bool(editorial) and not detail
        self.is_ligand, self.is_active = bool(is_ligand), bool(is_active)
        self.contact_kind = contact_kind
        if self.ca_label:
            self.size = 12.5 if self.editorial else 11.0
        elif self.editorial:
            self.size = 15.0 if is_ligand else (14.5 if is_active else 12.5)
        else:
            self.size = 16 if detail else (14.5 if is_ligand else (12.5 if is_active else 11.5))
        self.selected, self.isolated = selected, isolated
        element = str(atom.get("elem", "?")).upper()
        self._tokens = None
        self._token_layout = []
        if self.ca_label:
            self.label = "Cα"
        elif formula_tokens:
            self._tokens = list(formula_tokens)
            self.label = "".join(t for t, _r in self._tokens)
        else:
            self.label = element.title() if element != "C" or not degree or _charge(atom) else ""
        self.element = element
        font = _font(owner, self.size)
        font.setWeight(QtGui.QFont.Bold if (is_ligand or detail or self.ca_label or self.editorial) else QtGui.QFont.DemiBold)
        if self._tokens:
            sub_font = _font(owner, max(8, round(self.size * 0.70)))
            sub_font.setWeight(QtGui.QFont.Bold)
            fm_b = QtGui.QFontMetricsF(font)
            fm_s = QtGui.QFontMetricsF(sub_font)
            widths = [(fm_s.horizontalAdvance(t) if r == "sub" else fm_b.horizontalAdvance(t))
                      for t, r in self._tokens]
            a_idx = max(0, min(len(self._tokens) - 1, int(anchor_token_idx)))
            a_txt, a_role = self._tokens[a_idx]
            a_fm = fm_s if a_role == "sub" else fm_b
            c_idx = max(0, min(len(a_txt) - 1, int(anchor_char_idx)))
            char_prefix = a_fm.horizontalAdvance(a_txt[:c_idx]) if c_idx > 0 else 0.0
            char_w = a_fm.horizontalAdvance(a_txt[c_idx:c_idx + 1])
            anchor_center = sum(widths[:a_idx]) + char_prefix + char_w * 0.5
            x0 = -anchor_center
            cur = x0
            for (txt, role), tw in zip(self._tokens, widths):
                self._token_layout.append((cur, txt, role))
                cur += tw
            total_w = sum(widths)
            self.main = QtCore.QRectF(x0 - 1.5, -self.size * 0.64, total_w + 3.0, self.size * 1.32)
            right_edge = x0 + total_w
        else:
            width = QtGui.QFontMetricsF(font).horizontalAdvance(self.label)
            self.main = QtCore.QRectF(-width/2-1.5, -self.size*.64, width+3, self.size*1.24)
            right_edge = width / 2.0
        charge_text = _charge(atom)
        charge_sz = 10.5 if self.editorial else 9.5
        charge_w = max(11.5 if self.editorial else 10.5,
                       QtGui.QFontMetricsF(_font(owner, charge_sz)).horizontalAdvance(charge_text) + 4.5) if charge_text else 0.0
        charge_h = 11.5 if self.editorial else 10.5
        self.charge_rect = QtCore.QRectF(right_edge + 2.0, -self.size*.88, charge_w, charge_h)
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
        if self.ca_label:
            raw_ca = "#94a3b8" if _is_dark(self.owner) else "#64748b"
            color = QtGui.QColor(_legible(raw_ca, (_surface_bg(self.owner).name(),)))
            color.setAlpha(190)
        else:
            color = QtGui.QColor(_elem_color(self.owner, self.element))
            if not self.is_ligand and not self.is_active:
                color.setAlpha(170)
        font = _font(self.owner, self.size)
        font.setWeight(QtGui.QFont.Bold if (self.is_ligand or self.ca_label or self.editorial) else (QtGui.QFont.DemiBold if self.is_active else QtGui.QFont.Normal))
        painter.setPen(color)
        if self._token_layout:
            sub_font = _font(self.owner, max(8, round(self.size * 0.70)))
            sub_font.setWeight(QtGui.QFont.Bold)
            baseline = self.size * 0.36
            for tx, txt, role in self._token_layout:
                if role == "sub":
                    painter.setFont(sub_font)
                    painter.drawText(QtCore.QPointF(tx, baseline + self.size * 0.24), txt)
                else:
                    painter.setFont(font)
                    painter.drawText(QtCore.QPointF(tx, baseline), txt)
        else:
            painter.setFont(font)
            painter.drawText(self.main, _QT.AlignCenter, self.label)
        charge = _charge(self.atom)
        if charge:
            c_font = _font(self.owner, 10.5 if self.editorial else 9.5)
            c_font.setWeight(QtGui.QFont.Bold)
            painter.setFont(c_font)
            c_fill = QtGui.QColor(color)
            c_fill.setAlpha(30)
            painter.setPen(QtGui.QPen(color, 1.05 if self.editorial else 0.95))
            painter.setBrush(c_fill)
            r = min(self.charge_rect.width(), self.charge_rect.height()) / 2.0
            painter.drawRoundedRect(self.charge_rect, r, r)
            painter.setPen(color)
            painter.drawText(self.charge_rect, _QT.AlignCenter, charge)


class _BondItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, start, end, order, *, port=False, disulfide=False,
                 ring_center=None, is_ligand=True, is_active=True, trim_start=0.0, trim_end=0.0,
                 editorial=False):
        super().__init__()
        self.owner, self.start, self.end, self.order = owner, _point(start), _point(end), order
        self.port, self.disulfide = port, disulfide
        self.ring_center = _point(ring_center) if ring_center is not None else None
        self.is_ligand, self.is_active = bool(is_ligand), bool(is_active)
        self.editorial = bool(editorial)
        self.trim_start, self.trim_end = float(trim_start), float(trim_end)
        self.setZValue(2)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setToolTip(trf("源结构键级：{}", order))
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
        steps = 14
        span = 7.6 if self.editorial else 6.8
        amp = 2.3 if self.editorial else 2.1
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
        if self.editorial and not self.port:
            # Scaffold < data ink: chemistry 1.9/1.4 px vs contact lines >= 2.1 px.
            base_width = 1.9 if (self.is_ligand or self.is_active) else 1.4
        else:
            base_width = 2.35 if self.is_ligand else (1.7 if self.is_active else 1.35)
        if self.port and not self.disulfide:
            base_width = 1.25 if self.editorial else 1.3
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
            off = (4.8 if (self.is_ligand or self.editorial) else 3.6) * sign
            in1 = max(t1, length * 0.17)
            in2 = max(t2, length * 0.17)
            if in1 + in2 < length - 3.0:
                ia = QtCore.QPointF(self.start.x() + ux * in1 + normal.x() * off,
                                   self.start.y() + uy * in1 + normal.y() * off)
                ib = QtCore.QPointF(self.end.x() - ux * in2 + normal.x() * off,
                                   self.end.y() - uy * in2 + normal.y() * off)
                inner_pen = QtGui.QPen(QtGui.QColor(color), base_width * 0.86, _QT.SolidLine, _QT.RoundCap)
                painter.setPen(inner_pen)
                painter.drawLine(ia, ib)
        elif order == 2:
            off = 2.45 if (self.is_ligand or self.editorial) else 1.8
            painter.drawLine(a + normal * off, b + normal * off)
            painter.drawLine(a - normal * off, b - normal * off)
        elif order == 3:
            off = 3.6 if (self.is_ligand or self.editorial) else 2.8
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
                off = (4.4 if (self.is_ligand or self.editorial) else 3.3) * sign
                in1 = max(t1, length * 0.17)
                in2 = max(t2, length * 0.17)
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
            self._draw_wavy_cut(painter, a, b, color, 1.45 if self.editorial else 1.25)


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
    leader.setToolTip(tr('接触标注对应引线，不代表额外相互作用。'))
    owner.scene.addItem(leader);edge.number_leader=leader
    return leader


class PeptideContactItem(QtWidgets.QGraphicsPathItem):
    """One source record, never a residue-pair/channel aggregate."""

    def __init__(self, owner, contact, pill_ends=None):
        super().__init__()
        self.owner, self.row = owner, contact["row"]
        self.index = int(contact["index"])
        self.number = str(contact["number"])
        self.kind = self.row["type"]
        self.status = self.row.get("status", "candidate")
        self.indices, self.hovered = (self.index,), False
        self.pair = (self.row["a_residue"], self.row["b_residue"])
        self.labels = []
        self.layer_dim = False
        self._hyd_conn = bool(contact.get("hydrophobic_connected")) and not contact.get("hydrophobic_arc")
        self._pill_start, self._pill_end = (bool(pill_ends[0]), bool(pill_ends[1])) if pill_ends else (False, False)
        self._arrow_to_start = False
        self._arrow_to_end = False
        self._ring_start = False
        self._ring_end = False
        self._raw_start = QtCore.QPointF()
        self._raw_end = QtCore.QPointF()
        self._end_geom = None
        self._arc_points = None
        self._arc_path = None
        self._trim_start_rect = None
        self._trim_end_rect = None
        self._configure_semantics()
        self._apply_points(contact["points"], contact.get("hydrophobic_arc"))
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

    def _apply_points(self, points, hydrophobic_arc=None):
        pts = [_point(p) for p in points]
        if not pts:
            raise ValueError("多肽图接触缺少路径。")
        self._raw_start, self._raw_end = pts[0], pts[-1]
        # Keep exact atom-to-atom endpoints in self.path() for drag/geometry contracts,
        # while rendering the cleanly trimmed Bezier curve (or PoseView green spline).
        full_path, *_ = _smooth_contact_geometry(pts, 0.0, 0.0)
        if hydrophobic_arc and len(hydrophobic_arc) >= 2:
            self._arc_points = [_point(p) for p in hydrophobic_arc]
            self._arc_path = _trace_curve(self._arc_points)
            self._draw_path = self._arc_path
            self._end_geom = None
        else:
            self._arc_points = None
            self._arc_path = None
            trim_s = 5.5 if self._ring_start else (1.5 if self._pill_start else 11.5)
            trim_e = 5.5 if self._ring_end else (1.5 if self._pill_end else 11.5)
            if len(pts) >= 2:
                if not self._ring_start and not self._pill_start and self._trim_start_rect is not None:
                    dx, dy = pts[1].x() - pts[0].x(), pts[1].y() - pts[0].y()
                    dl = math.hypot(dx, dy)
                    if dl > 1e-4:
                        trim_s = max(trim_s, _rect_exit_trim(
                            self._trim_start_rect, dx / dl, dy / dl, pad_x=3.5, pad_y=3.0, lo=11.5, hi=30.0
                        ))
                if not self._ring_end and not self._pill_end and self._trim_end_rect is not None:
                    dx, dy = pts[-2].x() - pts[-1].x(), pts[-2].y() - pts[-1].y()
                    dl = math.hypot(dx, dy)
                    if dl > 1e-4:
                        trim_e = max(trim_e, _rect_exit_trim(
                            self._trim_end_rect, dx / dl, dy / dl, pad_x=3.5, pad_y=3.0, lo=11.5, hi=30.0
                        ))
            draw_path, s, s_from, e, e_from = _smooth_contact_geometry(pts, trim_s, trim_e)
            self._draw_path = draw_path
            self._end_geom = (s, s_from, e, e_from)
        self.setPath(full_path)

    def set_endpoint_rects(self, start_rect=None, end_rect=None, points=None, hydrophobic_arc=None):
        self._trim_start_rect = start_rect
        self._trim_end_rect = end_rect
        if points is not None:
            self._apply_points(points, hydrophobic_arc)

    def set_geometry(self, contact):
        """Update only path/number items during a drag; no scene reconstruction."""
        self._apply_points(contact['points'], contact.get('hydrophobic_arc'))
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
        stroker.setWidth(12. if self._arc_path is not None else 10.)
        return stroker.createStroke(self._arc_path if self._arc_path is not None else self.path())

    def boundingRect(self):
        if self._arc_path is not None:
            return self._arc_path.boundingRect().adjusted(-12, -12, 12, 12)
        return super().boundingRect().adjusted(-12, -12, 12, 12)

    def refresh(self):
        selected = self.index == getattr(self.owner, "_selected_index", None)
        # Data ink must outweigh scaffold ink: contacts 2.1-2.3 px vs chemistry <= 1.9 px.
        base_w = 2.3 if self._arc_path is not None else (1.8 if self.kind == "hydrophobic" else (2.3 if self.kind == "salt_bridge" else 2.1))
        col = (hydrophobic_ink(self.owner)
               if (self._arc_path is not None or self._hyd_conn) else self.owner.kind_color(self.kind))
        pen = QtGui.QPen(col, (base_w + 0.75) if selected or self.hovered else base_w)
        # Keep canonical DotLine / DashLine semantics on self.pen().style()
        pen.setStyle(_QT.DotLine if self.status == "candidate" else _QT.DashLine)
        pen.setCapStyle(_QT.RoundCap)
        self.setPen(pen)
        self.setZValue(2.5 if self._arc_path is not None else (1 if selected or self.hovered else 0))
        for label in self.labels:
            label.update()

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        if self._arc_path is not None:
            selected = self.index == getattr(self.owner, "_selected_index", None)
            col = self.pen().color()
            glow_col = QtGui.QColor(col)
            glow_col.setAlpha(68 if (selected or self.hovered) else 30)
            glow_pen = QtGui.QPen(glow_col, 8.2 if (selected or self.hovered) else 7.0,
                                  _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin)
            painter.setPen(glow_pen)
            painter.setBrush(_QT.NoBrush)
            painter.drawPath(self._arc_path)
            arc_pen = QtGui.QPen(self.pen())
            if self.status != "candidate":
                arc_pen.setDashPattern([9.5, 4.8])
            painter.setPen(arc_pen)
            painter.drawPath(self._arc_path)
            return
        draw_pen = QtGui.QPen(self.pen())
        pattern = [3.2, 2.4] if (self._hyd_conn and self.status != "candidate") else _dash_pattern(self.kind, self.status)
        if pattern is not None:
            draw_pen.setDashPattern(pattern)
        painter.setPen(draw_pen)
        painter.setBrush(_QT.NoBrush)
        painter.drawPath(getattr(self, "_draw_path", self.path()))
        color = self.pen().color()
        if self._hyd_conn and self._end_geom is not None:
            # Eyelash accent: a short comb of three bristles cradling the receptor border.
            _s, _sf, e, e_from = self._end_geom
            dx, dy = e_from.x() - e.x(), e_from.y() - e.y()
            dl = math.hypot(dx, dy)
            if dl > 1e-4:
                ux, uy = dx / dl, dy / dl
                tx, ty = -uy, ux
                painter.setPen(QtGui.QPen(color, 1.5, _QT.SolidLine, _QT.RoundCap))
                for off in (-5.0, 0.0, 5.0):
                    bx, by = e.x() + tx * off, e.y() + ty * off
                    painter.drawLine(QtCore.QPointF(bx, by), QtCore.QPointF(bx + ux * 5.5, by + uy * 5.5))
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
        apply_focus(self.owner, (self.index,))
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self.hovered = False
        self.refresh()
        apply_focus(self.owner, None)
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
    def __init__(self, owner, edge, position, *, mode="number", width=145, height=22, radius=14,
                 hydrophobic_arc=False, halo=False):
        super().__init__()
        self.owner, self.edge, self.mode, self.width, self.height = owner, edge, mode, float(width), float(height)
        self.hydrophobic_arc = bool(hydrophobic_arc)
        self.halo = bool(halo) and mode == "number"
        self.inline_text = self._format_inline_text()
        num_font = _font(owner, 11.5)
        num_font.setWeight(QtGui.QFont.DemiBold)
        self._inline_font = num_font
        self.radius = max(float(radius), QtGui.QFontMetricsF(_font(owner, 12)).horizontalAdvance(edge.number)/2+5)
        if mode == "number":
            tw = QtGui.QFontMetricsF(num_font).horizontalAdvance(self.inline_text)
            pw = max(tw + 6.0, 30.0) if self.halo else max(tw + 10.0, 32.0)
            ph = 14.0 if self.halo else 17.5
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
            if self.hydrophobic_arc and not selected:
                # PoseView Style B: keep green hydrophobic spline crystal-clear when idle;
                # hover/select reveals distance cleanly and clicks still open contact detail.
                return
            rect = self.label_rect
            if self.hydrophobic_arc or self.edge._hyd_conn:
                color = hydrophobic_ink(self.owner)
            if self.halo and not selected:
                # Canvas-halo chip: crisp text with a 3 px background stroke, no box clutter.
                font = QtGui.QFont(self._inline_font)
                metrics = QtGui.QFontMetricsF(font)
                path = QtGui.QPainterPath()
                path.addText(rect.center().x() - metrics.horizontalAdvance(self.inline_text) / 2.0,
                             rect.center().y() + (metrics.ascent() - metrics.descent()) / 2.0,
                             font, self.inline_text)
                painter.setBrush(_QT.NoBrush)
                painter.setPen(QtGui.QPen(_surface_bg(self.owner), 3.4, _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin))
                painter.drawPath(path)
                painter.setPen(_QT.NoPen)
                painter.setBrush(color)
                painter.drawPath(path)
                return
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
        apply_focus(self.owner, (self.edge.index,))
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self.edge.hovered = False
        self.edge.refresh()
        apply_focus(self.owner, None)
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


def _raised_surface(owner):
    bg = _surface_bg(owner)
    return bg.lighter(114) if _is_dark(owner) else bg.darker(104)


def _slate(owner):
    return QtGui.QColor("#94a3b8" if _is_dark(owner) else "#64748b")


class _PillNodeItem(QtWidgets.QGraphicsItem):
    """L0 typed residue pill / peptide spine chip / collapsed-gap pill.

    Centred on ``node["bounds"]`` (x, y, w, h): contact endpoints that sit on the
    bounds border therefore attach flush to the drawn stadium.
    """

    def __init__(self, owner, entry, *, role="receptor", occurrence=None,
                 color="text", analysis_side=None, show_role_prefix=False):
        super().__init__()
        self.owner, self.entry, self.role = owner, entry, role
        self.color = color
        self.analysis_side = analysis_side
        self.show_role_prefix = bool(show_role_prefix)
        self.mode = str(entry.get("display_mode") or "pill")
        self.occurrence = str(occurrence if occurrence is not None else entry.get("occurrence", entry.get("key", "")))
        fragment = entry.get("fragment") or {}
        title = entry.get("title") or {}
        bounds = entry.get("pill_rect") or entry.get("bounds")
        if bounds is not None and len(bounds) == 4:
            x, y, w, h = (float(v) for v in bounds)
        else:
            px, py = (title.get("point") or (0.0, 0.0))[:2]
            x, y, w, h = float(px) - 42.0, float(py) - 16.0, 84.0, 24.0
        w, h = max(w, 24.0), max(h, 14.0)
        self._rect = QtCore.QRectF(-w / 2.0, -h / 2.0, w, h)
        self.setPos(x + w / 2.0, y + h / 2.0)
        resn = str(fragment.get("resn", "")).strip()
        resi = str(fragment.get("resi", "")).strip()
        chain = str(fragment.get("chain", "")).strip()
        self._tag = ""
        self._chain = ""
        if self.mode == "gap_pill":
            self._text = tr(str(entry.get("label") or title.get("text") or "\u00b7\u00b7\u00b7"))
            self._prop = "gap"
        else:
            core = ("{} {}".format(resn, resi)).strip() or str(title.get("text") or "")
            if self.show_role_prefix and self.analysis_side in ("A", "B") and resn:
                prefix = "B选取" if self.analysis_side == "B" else "A受体"
                core = "{} · {}".format(prefix, core)
            self._text = tr(core)
            self._prop = _RESIDUE_PROP.get(resn.upper(), "default")
            self._tag = str(entry.get("functional_tag") or "")
            if chain and role != "ligand" and self.mode == "pill":
                self._chain = tr(chain)
        fs = max(9.0, min(12.5, h * 0.52))
        self._font = _font(owner, fs)
        self._font.setWeight(QtGui.QFont.Bold)
        self._small = _font(owner, max(8.0, min(10.0, h * 0.4)))
        self._small.setWeight(QtGui.QFont.Bold)
        self._has_dot = self.mode != "gap_pill"
        self._layout_content(w, h)
        self.setZValue(3)
        clickable = (not getattr(owner, "_editing_enabled", False)) and self.mode in ("pill", "spine_chip")
        self.setAcceptedMouseButtons(_QT.LeftButton if clickable else _QT.NoButton)
        if clickable:
            self.setCursor(_QT.PointingHandCursor)
        self.setData(0, "peptide_residue_title")
        self.setData(1, self.occurrence)
        # Compatibility with atom-item consumers (hit tests, refinement loops).
        self._hidden, self.label, self.bounds, self.main = False, "", self._rect, self._rect
        lines = [str(fragment.get("residueKey", "")) or self._text]
        if self._tag:
            lines.append(self._tag)
        self.setToolTip(_tooltip(lines))

    def _layout_content(self, w, h):
        sm = QtGui.QFontMetricsF(self._small)
        pad = max(6.0, h * 0.36)
        dot = (h * 0.5 + 2.0) if self._has_dot else 0.0
        tag_w = (sm.horizontalAdvance(self._tag) + 9.0) if self._tag else 0.0
        chain_w = (max(14.0, sm.horizontalAdvance(self._chain) + 7.0)) if self._chain else 0.0
        avail = w - 2.0 * pad
        base = self._font.pixelSize()

        def sized(px):
            font = QtGui.QFont(self._font)
            font.setPixelSize(int(px))
            return font

        def total(px, with_tag, with_chain):
            return (dot + QtGui.QFontMetricsF(sized(px)).horizontalAdvance(self._text)
                    + (4.0 + tag_w if (with_tag and tag_w) else 0.0)
                    + (4.0 + chain_w if (with_chain and chain_w) else 0.0))
        # Information-preserving fallback ladder: keep tag/chain, then shrink type, then drop, then elide.
        ladder = [(base, True, True), (base, True, False), (max(9, base - 2), True, False), (base, False, False)]
        ladder += [(px, False, False) for px in range(base - 1, 8, -1)]
        px, with_tag, with_chain = ladder[-1]
        for cand in ladder:
            if total(*cand) <= avail:
                px, with_tag, with_chain = cand
                break
        self._font = sized(px)
        label = self._text
        if total(px, with_tag, with_chain) > avail:
            label = QtGui.QFontMetricsF(self._font).elidedText(
                label, _QT.ElideRight, max(12.0, avail - dot - (4.0 + tag_w if (with_tag and tag_w) else 0.0)))
        self._label = label
        self._show_tag, self._show_chain = bool(with_tag and tag_w), bool(with_chain and chain_w)
        self._tag_w, self._chain_w, self._dot_w = tag_w, chain_w, dot
        self._content_w = (dot + QtGui.QFontMetricsF(self._font).horizontalAdvance(label)
                           + (4.0 + tag_w if self._show_tag else 0.0)
                           + (4.0 + chain_w if self._show_chain else 0.0))

    def boundingRect(self):
        return self._rect.adjusted(-2, -2, 2, 2)

    def shape(self):
        path = QtGui.QPainterPath()
        path.addRoundedRect(self._rect, self._rect.height() / 2.0, self._rect.height() / 2.0)
        return path

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        rect, owner, dark = self._rect, self.owner, _is_dark(self.owner)
        radius = rect.height() / 2.0
        slate = _slate(owner)
        if self.mode == "gap_pill":
            pen = QtGui.QPen(slate, 1.2, _QT.DashLine)
            pen.setDashPattern([3.0, 3.0])
            painter.setPen(pen)
            painter.setBrush(_surface_bg(owner))
            painter.drawRoundedRect(rect, radius, radius)
            painter.setFont(self._font)
            painter.setPen(slate)
            painter.drawText(rect, _QT.AlignCenter, self._label)
            return
        fill_hex, border_hex, ink_hex = _prop_style(owner, self._prop)
        ink = QtGui.QColor(ink_hex)
        dot_col = QtGui.QColor(border_hex)
        if self.mode == "spine_chip":
            fill = _raised_surface(owner)
            border = QtGui.QColor(slate)
            border_w = 1.6
            ink = _color(owner, "text")
        elif self.show_role_prefix and self.analysis_side in ("A", "B"):
            ink = _color(owner, self.color)
            fill = QtGui.QColor(ink)
            fill.setAlpha(28 if dark else 22)
            border = QtGui.QColor(ink)
            border.setAlpha(150)
            dot_col = ink
            border_w = 1.1
        else:
            fill = QtGui.QColor(fill_hex)
            border = QtGui.QColor(border_hex)
            border.setAlpha(165)
            border_w = 1.1
        painter.setPen(QtGui.QPen(border, border_w))
        painter.setBrush(fill)
        painter.drawRoundedRect(rect, radius, radius)
        x = -self._content_w / 2.0
        painter.setPen(_QT.NoPen)
        if self._has_dot:
            painter.setBrush(dot_col)
            painter.drawEllipse(QtCore.QPointF(x + rect.height() * 0.25 + 1.0, 0.0), 3.2, 3.2)
            x += self._dot_w
        painter.setFont(self._font)
        painter.setPen(ink)
        label_w = QtGui.QFontMetricsF(self._font).horizontalAdvance(self._label)
        painter.drawText(QtCore.QRectF(x, rect.top(), label_w + 2.0, rect.height()),
                         _QT.AlignLeft | _QT.AlignVCenter, self._label)
        x += label_w + 4.0
        painter.setFont(self._small)
        if self._show_tag:
            trect = QtCore.QRectF(x, -rect.height() * 0.3, self._tag_w, rect.height() * 0.6)
            tint = QtGui.QColor(dot_col)
            tint.setAlpha(46)
            painter.setPen(_QT.NoPen)
            painter.setBrush(tint)
            painter.drawRoundedRect(trect, trect.height() / 2.0, trect.height() / 2.0)
            painter.setPen(ink)
            painter.drawText(trect, _QT.AlignCenter, self._tag)
            x += self._tag_w + 4.0
        if self._show_chain:
            crect = QtCore.QRectF(x, -rect.height() * 0.28, self._chain_w, rect.height() * 0.56)
            chip = QtGui.QColor(slate)
            chip.setAlpha(60)
            painter.setPen(_QT.NoPen)
            painter.setBrush(chip)
            painter.drawRoundedRect(crect, 4.0, 4.0)
            painter.setPen(QtGui.QColor("#cbd5e1" if dark else "#475569"))
            painter.drawText(crect, _QT.AlignCenter, self._chain)

    def mousePressEvent(self, event):
        self._pressed = QtCore.QPointF(event.scenePos())
        event.accept()

    def mouseReleaseEvent(self, event):
        if ((event.scenePos() - getattr(self, "_pressed", event.scenePos())).manhattanLength() < 6
                and hasattr(self.owner, "activate_peptide_fragment")):
            QtCore.QTimer.singleShot(
                0, lambda owner=self.owner, occ=self.occurrence: owner.activate_peptide_fragment(occ)
            )
        event.accept()


class _HydrophobicBadgeItem(QtWidgets.QGraphicsItem):
    """Docked hydrophobic badge: owned by (tethered to) one peptide/ligand atom."""

    def __init__(self, owner, badge, edges):
        super().__init__()
        self.owner, self.badge = owner, badge
        self.indices = tuple(int(i) for i in (badge.get("contact_indices") or ()))
        self.edges = [edges[i] for i in self.indices if i in edges]
        self._text = tr(str(badge.get("text") or ""))
        self._font = _font(owner, 10.5)
        self._font.setWeight(QtGui.QFont.Bold)
        tw = QtGui.QFontMetricsF(self._font).horizontalAdvance(self._text)
        bounds = badge.get("bounds")
        if bounds is not None and len(bounds) == 4:
            x, y, w, h = (float(v) for v in bounds)
            cx, cy = x + w / 2.0, y + h / 2.0
        else:
            pos = badge.get("pos") or (0.0, 0.0)
            cx, cy, w, h = float(pos[0]), float(pos[1]), tw + 26.0, 17.0
        w, h = max(w, 20.0), max(h, 12.0)
        self._rect = QtCore.QRectF(-w / 2.0, -h / 2.0, w, h)
        self.setPos(cx, cy)
        anchor = badge.get("anchor")
        self._anchor = QtCore.QPointF(float(anchor[0]) - cx, float(anchor[1]) - cy) if anchor else None
        self.setZValue(5)
        self.setAcceptHoverEvents(True)
        clickable = not getattr(owner, "_editing_enabled", False)
        self.setAcceptedMouseButtons(_QT.LeftButton if clickable else _QT.NoButton)
        if clickable:
            self.setCursor(_QT.PointingHandCursor)
        self.setData(0, "peptide_hydrophobic_badge")
        self.setData(1, self.indices[0] if self.indices else -1)
        lines = [str(badge.get("text") or "")]
        for value in badge.get("distances") or ():
            try:
                lines.append("{:.2f} \u00c5".format(float(value)))
            except (TypeError, ValueError):
                pass
        self.setToolTip(_tooltip(lines))
        self._hot = False

    def boundingRect(self):
        rect = QtCore.QRectF(self._rect)
        if self._anchor is not None:
            rect = rect.united(QtCore.QRectF(self._anchor.x() - 3, self._anchor.y() - 3, 6, 6))
        return rect.adjusted(-3, -3, 3, 3)

    def shape(self):
        path = QtGui.QPainterPath()
        path.addRoundedRect(self._rect, self._rect.height() / 2.0, self._rect.height() / 2.0)
        return path

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        owner = self.owner
        ink = hydrophobic_ink(owner)
        rect = self._rect
        if self._anchor is not None:
            tether = QtGui.QColor(ink)
            tether.setAlpha(170)
            painter.setPen(QtGui.QPen(tether, 1.2, _QT.SolidLine, _QT.RoundCap))
            painter.drawLine(QtCore.QPointF(0.0, 0.0), self._anchor)
            painter.setPen(_QT.NoPen)
            painter.setBrush(tether)
            painter.drawEllipse(self._anchor, 2.2, 2.2)
        tint = QtGui.QColor(ink)
        tint.setAlpha(46 if self._hot else 30)
        painter.setPen(QtGui.QPen(QtGui.QColor(ink.red(), ink.green(), ink.blue(), 190), 1.4 if self._hot else 1.0))
        painter.setBrush(_surface_bg(owner))
        painter.drawRoundedRect(rect, rect.height() / 2.0, rect.height() / 2.0)
        painter.setPen(_QT.NoPen)
        painter.setBrush(tint)
        painter.drawRoundedRect(rect, rect.height() / 2.0, rect.height() / 2.0)
        # Eyelash glyph: tiny cradle arc + three bristles, the hydrophobic mark.
        gx, gy = rect.left() + rect.height() * 0.62, 0.0
        arc = QtGui.QPainterPath(QtCore.QPointF(gx - 3.6, gy + 2.2))
        arc.quadTo(QtCore.QPointF(gx, gy - 3.4), QtCore.QPointF(gx + 3.6, gy + 2.2))
        painter.setBrush(_QT.NoBrush)
        painter.setPen(QtGui.QPen(ink, 1.5, _QT.SolidLine, _QT.RoundCap))
        painter.drawPath(arc)
        painter.setFont(self._font)
        painter.setPen(QtGui.QColor(_prop_style(owner, "hydrophobic")[2]))
        painter.drawText(QtCore.QRectF(rect.left() + rect.height() * 0.95, rect.top(),
                                       rect.width() - rect.height() * 1.15, rect.height()),
                         _QT.AlignLeft | _QT.AlignVCenter, self._text)

    def hoverEnterEvent(self, event):
        self._hot = True
        self.update()
        apply_focus(self.owner, self.indices)
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self._hot = False
        self.update()
        apply_focus(self.owner, None)
        super().hoverLeaveEvent(event)

    def mousePressEvent(self, event):
        self._pressed = QtCore.QPointF(event.scenePos())
        event.accept()

    def mouseReleaseEvent(self, event):
        if self.edges and (event.scenePos() - getattr(self, "_pressed", event.scenePos())).manhattanLength() < 6:
            nearest = min(self.edges, key=lambda e: (float(e.row.get("distance", 0.0) or 0.0), e.index))
            QtCore.QTimer.singleShot(0, lambda owner=self.owner, index=nearest.index: owner.activate_peptide_contact(index))
        event.accept()


class _SpineItem(QtWidgets.QGraphicsItem):
    """Neutral sequence spine (N->C) with direction chevrons; never competes with contacts."""

    def __init__(self, owner, points, *, closed=False, color=None):
        super().__init__()
        self.owner = owner
        pts = [_point(p) for p in points]
        if closed and len(pts) > 2:
            pts = pts + [pts[0]]
        if len(pts) > 2:
            self._path = _trace_curve(pts)
        else:
            self._path = QtGui.QPainterPath(pts[0])
            for p in pts[1:]:
                self._path.lineTo(p)
        self._color = color
        self.setZValue(1)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_spine")
        self.setToolTip(_tooltip(["多肽序列主脊 (N→C)"]))

    def boundingRect(self):
        return self._path.boundingRect().adjusted(-9, -9, 9, 9)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setBrush(_QT.NoBrush)
        painter.setPen(QtGui.QPen(_surface_bg(self.owner), 8.0, _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin))
        painter.drawPath(self._path)
        color = QtGui.QColor(self._color) if self._color is not None else _slate(self.owner)
        color.setAlpha(235)
        painter.setPen(QtGui.QPen(color, 3.4, _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin))
        painter.drawPath(self._path)
        length = self._path.length()
        if length < 60.0:
            return
        count = max(1, int(length // 240.0))
        for k in range(1, count + 1):
            percent = k / float(count + 1)
            at = self._path.pointAtPercent(percent)
            ang = math.radians(self._path.angleAtPercent(percent))
            ux, uy = math.cos(ang), -math.sin(ang)
            tip = QtCore.QPointF(at.x() + ux * 4.0, at.y() + uy * 4.0)
            _draw_arrowhead(painter, tip, QtCore.QPointF(at.x() - ux * 4.0, at.y() - uy * 4.0),
                            _surface_bg(self.owner), size=6.2, wing=3.4)


class _TopologyArcItem(QtWidgets.QGraphicsItem):
    """Intra-peptide disulfide / cyclic / beta topology link, drawn off the spine."""

    def __init__(self, owner, arc):
        super().__init__()
        self.owner = owner
        self.kind = str(arc.get("kind") or "disulfide")
        start, ctrl, end = _point(arc["start"]), _point(arc["ctrl"]), _point(arc["end"])
        self._path = QtGui.QPainterPath(start)
        self._path.quadTo(ctrl, end)
        self._mid = self._path.pointAtPercent(0.5)
        self._label = str(arc.get("label") or "")
        self._font = _font(owner, 10)
        self._font.setWeight(QtGui.QFont.Bold)
        tw = QtGui.QFontMetricsF(self._font).horizontalAdvance(self._label) if self._label else 0.0
        self._pill = (QtCore.QRectF(self._mid.x() - tw / 2.0 - 5.0, self._mid.y() - 7.5, tw + 10.0, 15.0)
                      if self._label else QtCore.QRectF())
        self.setZValue(1.2)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_topology_arc")
        self.setToolTip(_tooltip(["链内二硫键 / 拓扑连接"]))

    def boundingRect(self):
        return self._path.boundingRect().united(self._pill).adjusted(-6, -6, 6, 6)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        dark = _is_dark(self.owner)
        if self.kind == "disulfide":
            color = QtGui.QColor("#ebd58b" if dark else "#b45309")
            pen = QtGui.QPen(color, 1.9, _QT.SolidLine, _QT.RoundCap)
        else:
            color = _slate(self.owner)
            pen = QtGui.QPen(color, 1.6, _QT.DashLine if self.kind == "cyclic" else _QT.DotLine, _QT.RoundCap)
        painter.setBrush(_QT.NoBrush)
        painter.setPen(pen)
        painter.drawPath(self._path)
        if not self._pill.isEmpty():
            painter.setPen(QtGui.QPen(color, 1.0))
            painter.setBrush(_surface_bg(self.owner))
            painter.drawRoundedRect(self._pill, 7.5, 7.5)
            painter.setFont(self._font)
            painter.setPen(color)
            painter.drawText(self._pill, _QT.AlignCenter, self._label)


class _FoldInsetItem(QtWidgets.QGraphicsItem):
    """Honest raw 3D C-alpha projection inset: orientation only, never carries chemistry."""

    def __init__(self, owner, inset):
        super().__init__()
        self.owner = owner
        x, y, w, h = (float(v) for v in inset["bounds"])
        self._rect = QtCore.QRectF(0.0, 0.0, max(w, 40.0), max(h, 40.0))
        self.setPos(x, y)
        self._title = tr(str(inset.get("title") or "3D C\u03b1 \u539f\u59cb\u6295\u5f71"))
        self._points = [QtCore.QPointF(float(p[0]) - x, float(p[1]) - y) for p in inset.get("points", ())]
        n_pos, c_pos = inset.get("n_pos"), inset.get("c_pos")
        self._n = QtCore.QPointF(float(n_pos[0]) - x, float(n_pos[1]) - y) if n_pos else None
        self._c = QtCore.QPointF(float(c_pos[0]) - x, float(c_pos[1]) - y) if c_pos else None
        self._sites = []
        for site in inset.get("sites", ()):
            self._sites.append((QtCore.QPointF(float(site["x"]) - x, float(site["y"]) - y),
                                str(site.get("label") or ""), str(site.get("resn") or "")))
        self._path = _trace_curve(self._points) if len(self._points) > 2 else None
        self.setZValue(0.4)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_fold_inset")
        self.setToolTip(_tooltip(["3D C\u03b1 \u539f\u59cb\u6295\u5f71"]))

    def boundingRect(self):
        return self._rect.adjusted(-2, -2, 2, 2)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        owner, dark = self.owner, _is_dark(self.owner)
        frame = _color(owner, "divider")
        frame.setAlpha(210)
        painter.setPen(QtGui.QPen(frame, 1.0))
        painter.setBrush(_raised_surface(owner))
        painter.drawRoundedRect(self._rect, 8.0, 8.0)
        title_font = _font(owner, 10)
        title_font.setWeight(QtGui.QFont.DemiBold)
        painter.setFont(title_font)
        painter.setPen(_color(owner, "muted"))
        painter.drawText(QtCore.QPointF(9.0, 15.0), self._title)
        slate = _slate(owner)
        painter.setBrush(_QT.NoBrush)
        painter.setPen(QtGui.QPen(slate, 1.8, _QT.SolidLine, _QT.RoundCap, _QT.RoundJoin))
        if self._path is not None:
            painter.drawPath(self._path)
        elif len(self._points) == 2:
            painter.drawLine(self._points[0], self._points[1])
        marker_font = _font(owner, 10)
        marker_font.setWeight(QtGui.QFont.Bold)
        painter.setFont(marker_font)
        painter.setPen(_color(owner, "text"))
        for pos, text in ((self._n, "N"), (self._c, "C")):
            if pos is not None:
                painter.drawText(QtCore.QPointF(pos.x() - 4.0, pos.y() - 6.0), text)
        site_font = _font(owner, 9)
        for pos, label, resn in self._sites:
            fill_hex, border_hex, ink_hex = _prop_style(owner, _RESIDUE_PROP.get(resn.upper(), "default"))
            painter.setPen(QtGui.QPen(_surface_bg(owner), 1.4))
            painter.setBrush(QtGui.QColor(border_hex))
            painter.drawEllipse(pos, 3.4, 3.4)
            if label:
                painter.setFont(site_font)
                painter.setPen(QtGui.QColor(ink_hex))
                painter.drawText(QtCore.QPointF(pos.x() + 5.0, pos.y() - 4.0), label)


# ---------------------------------------------------------------------------
# Interactive focus / layer opacity. Pure opacity changes: no re-layout, no data
# dropped, and never part of the plan (live-only), so exports stay deterministic.
# ---------------------------------------------------------------------------
def apply_focus(owner, indices):
    """Dim everything not connected to the given source contact indices (None clears)."""
    reg = getattr(owner, "_focus_registry", None)
    if not reg:
        return
    reg["focus"] = frozenset(int(i) for i in indices) if indices else None
    try:
        _apply_opacity(owner)
    except RuntimeError:
        owner._focus_registry = None


def focus_fragment(owner, occurrence):
    reg = getattr(owner, "_focus_registry", None)
    if not reg:
        return
    indices = reg["occ_contacts"].get(str(occurrence))
    if indices:
        apply_focus(owner, indices)


def _apply_opacity(owner):
    reg = owner._focus_registry
    focus = reg["focus"]
    focus_occ = set()
    if focus is not None:
        for i in focus:
            focus_occ.update(reg["contact_occ"].get(i, ()))
    for idx, edge in reg["edges"].items():
        op = _DIM_LAYER if edge.layer_dim else 1.0
        if focus is not None and idx not in focus:
            op = min(op, _DIM_FOCUS)
        if abs(edge.opacity() - op) > 1e-6:
            edge.setOpacity(op)
        for label in edge.labels:
            if abs(label.opacity() - op) > 1e-6:
                label.setOpacity(op)
        leader = getattr(edge, "number_leader", None)
        if leader is not None:
            leader.setOpacity(op)
    for occ, group in reg["groups"].items():
        op = getattr(group, "_base_opacity", 1.0)
        members = [reg["edges"][i] for i in reg["occ_contacts"].get(occ, ()) if i in reg["edges"]]
        if members and all(e.layer_dim for e in members):
            op = min(op, 0.22)
        if focus is not None and occ not in focus_occ:
            op = min(op, _DIM_FRAGMENT)
        if abs(group.opacity() - op) > 1e-6:
            group.setOpacity(op)


# Item classes whose Python ``paint`` the figure exporter must call directly
# (defined at module end once every class exists).


class _FragmentGroup(QtWidgets.QGraphicsItemGroup):
    """Move a complete detached fragment, never individual chemical atoms."""
    def __init__(self,owner,entry):
        super().__init__()
        self.owner=owner
        self._base_opacity = 0.22 if entry.get("inactive") else 1.0
        self.setAcceptHoverEvents(True)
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
            if isinstance(item,(_BondItem,_StemItem)):
                line=QtGui.QPainterPath(item.start);line.lineTo(item.end)
                stroke=QtGui.QPainterPathStroker();stroke.setWidth(8.)
                stroke.setCapStyle(_QT.RoundCap);part=stroke.createStroke(line)
            elif isinstance(item,_AtomItem):
                part.addEllipse(item.boundingRect().adjusted(-2,-2,2,2))
            elif isinstance(item,_LabelItem):
                part.addRoundedRect(item.boundingRect().adjusted(-2,-2,2,2),2.,2.)
            elif isinstance(item,(_PillNodeItem,_HydrophobicBadgeItem)):
                part.addRoundedRect(item._rect.adjusted(-2,-2,2,2),item._rect.height()/2.+2.,item._rect.height()/2.+2.)
            else:continue
            outline.addPath(item.mapToParent(part))
        if getattr(self, "_arc_hit_points", None):
            arc_p = _trace_curve(self._arc_hit_points)
            stroke = QtGui.QPainterPathStroker(); stroke.setWidth(14.)
            stroke.setCapStyle(_QT.RoundCap)
            outline.addPath(stroke.createStroke(arc_p))
        self._outline=outline

    def shape(self):
        # Transparent corners between a title and its molecule must not steal
        # clicks from other fragments when the drawing is freely overlapped.
        return self._outline

    def _hover_is_mine(self,event):
        if getattr(self.owner,"_editing_enabled",False):return False
        scene=self.scene()
        if scene is None:return False
        top=next((i for i in scene.items(event.scenePos()) if i.acceptHoverEvents()),None)
        return top is self

    def hoverEnterEvent(self,event):
        if self._hover_is_mine(event):
            focus_fragment(self.owner,self.occurrence)
        super().hoverEnterEvent(event)

    def hoverMoveEvent(self,event):
        reg=getattr(self.owner,"_focus_registry",None)
        if reg and reg["focus"] is None and self._hover_is_mine(event):
            focus_fragment(self.owner,self.occurrence)
        super().hoverMoveEvent(event)

    def hoverLeaveEvent(self,event):
        apply_focus(self.owner,None)
        super().hoverLeaveEvent(event)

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
    render_state = plan.get("render_state") or {}
    layer = str(render_state.get("layer") or "all")
    pill_occ = {str(e.get("occurrence", e.get("key"))) for e in plan.get("fragments", ())
                if e.get("display_mode") in _PILL_MODES}
    indices = [int(c["index"]) for c in contacts]
    if len(set(indices)) != len(indices):
        raise ValueError("多肽图出现重复的接触记录编号。")
    contact_atom_kinds, all_contact_atoms = _collect_contact_semantics(contacts)
    edges = {}
    for contact in contacts:
        c_row = contact["row"]
        pill_ends = None
        if pill_occ:
            pill_ends = (str(contact.get("ligand_occurrence") or c_row.get("ligandFragment")) in pill_occ,
                         str(contact.get("receptor_occurrence") or c_row.get("receptorFragment")) in pill_occ)
        edge = PeptideContactItem(owner, contact, pill_ends=pill_ends)
        edge.layer_dim = not layer_includes(layer, edge.kind)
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
    editorial = plan.get("diagram_style") == "editorial" or bool(plan.get("spine"))
    ribbon_3d = plan.get("ribbon_style") == "gradient_3d"
    if not plan.get("spine"):
        for gap in plan.get("trace_gaps", ()):
            if gap.get("start") is not None and gap.get("end") is not None:
                scene.addItem(_GapBridgeItem(owner, gap["start"], gap["end"], gap.get("label", "")))
        for segment in trace_segments:
            if len(segment) > 1:
                if ribbon_3d:
                    item = _RibbonItem(owner, [p["point"] for p in segment], trace_color,
                                       regional=same_chain_region)
                    scene.addItem(item)
                else:
                    item = scene.addPath(_trace_curve([p["point"] for p in segment]), QtGui.QPen(_color(owner, trace_color), 2.8))
                    item.setData(0, "peptide_contour")
                    item.setZValue(1)
                    item.setAcceptedMouseButtons(_QT.NoButton)
                if trace_side in ("A", "B"):
                    item.setData(1, trace_side)
                    item.setToolTip(_tooltip([role_labels[trace_side], "所显示区域的主链轮廓"]))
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
            lbl_item = _LabelItem(owner, label["text"], label["point"], int(label.get("size", 12)),
                                  label.get("anchor", "middle"),
                                  trace_color if (regional and not label.get("terminal")) else label.get("color", "side_b"))
            if label.get("terminal"):
                lbl_item.font.setWeight(QtGui.QFont.Bold)
            scene.addItem(lbl_item)

    selected_ids = set()
    inset = plan.get("fold_inset")
    if inset and inset.get("bounds"):
        scene.addItem(_FoldInsetItem(owner, inset))
    spine = plan.get("spine")
    if spine:
        spine_color = _color(owner, trace_color) if regional and trace_side in ("A", "B") else None
        for segment in spine.get("segments", ()):
            if len(segment) > 1:
                if spine.get("style") == "ribbon":
                    scene.addItem(_RibbonItem(owner, list(segment), trace_color, regional=same_chain_region))
                else:
                    scene.addItem(_SpineItem(owner, segment, closed=bool(spine.get("closed")), color=spine_color))
        for gap in spine.get("gaps", ()):
            if gap.get("start") is not None and gap.get("end") is not None:
                scene.addItem(_GapBridgeItem(owner, gap["start"], gap["end"], gap.get("label", "")))
        for key, text in (("n_pos", "N"), ("c_pos", "C")):
            if spine.get(key) is not None:
                end_label = _LabelItem(owner, text, spine[key], 13, "middle", "text")
                end_label.font.setWeight(QtGui.QFont.Bold)
                scene.addItem(end_label)
    for arc in plan.get("topology_arcs", ()):
        scene.addItem(_TopologyArcItem(owner, arc))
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
        display_mode = None if detail else entry.get("display_mode")
        if display_mode in _PILL_MODES:
            pill = _PillNodeItem(
                owner, entry, role=role, occurrence=occurrence,
                color=title_color, analysis_side=analysis_side,
                show_role_prefix=same_chain_region,
            )
            residue = str(fragment.get("residueKey", entry["key"]))
            if analysis_role:
                pill.setToolTip(_tooltip([analysis_role, residue]))
            if analysis_side in ("A", "B"):
                pill.setData(2, analysis_side)
            scene.addItem(pill)
            fragment_items.append(pill)
            node_items[occurrence] = pill
            # Keep hidden _AtomItem instances in atom_items (matching hydrophobic_arc)
            # so callers expecting _AtomItem.atom never crash on _PillNodeItem.
            for aid, atom in atoms.items():
                hidden_atom = _AtomItem(owner, atom, 0, hidden=True)
                hidden_atom.setPos(_point(positions[aid]))
                scene.addItem(hidden_atom)
                fragment_items.append(hidden_atom)
                atom_items[(occurrence, aid)] = hidden_atom
            for badge in entry.get("hydrophobic_badges") or ():
                badge_item = _HydrophobicBadgeItem(owner, badge, edges)
                scene.addItem(badge_item)
                fragment_items.append(badge_item)
            pill_group = _FragmentGroup(owner, entry)
            scene.addItem(pill_group)
            for item in fragment_items:
                pill_group.addToGroup(item)
            pill_group.refresh_outline()
            fragment_groups[occurrence] = pill_group
            continue
        hidden_ids = set() if detail else {str(i) for i in entry.get("hidden_atom_ids", ()) if str(i) in atoms}
        hydrophobic_only = (not detail) and entry.get("poseview_mode") == "hydrophobic_arc"
        visible_atoms = {} if hydrophobic_only else {aid: atom for aid, atom in atoms.items() if aid not in hidden_ids}
        if not visible_atoms and not hydrophobic_only:
            hidden_ids = set()
            visible_atoms = dict(atoms)
        if not detail and hydrophobic_only and entry.get("arc_points") and len(entry["arc_points"]) >= 2:
            arc_handle = _ArcAnchorItem(entry["arc_points"])
            scene.addItem(arc_handle)
            fragment_items.append(arc_handle)
        degree = defaultdict(int)
        valid_bonds = []
        vis_nbrs = defaultdict(list)
        for a, b, order in fragment.get("bonds", []):
            a, b = str(a), str(b)
            if a in visible_atoms and b in visible_atoms:
                degree[a] += 1
                degree[b] += 1
                valid_bonds.append((a, b, order))
                vis_nbrs[a].append(b)
                vis_nbrs[b].append(a)
        # Full heavy-atom bond orders (including hidden atoms + external ports) for exact valence formulas.
        full_bo = defaultdict(float)
        full_deg = defaultdict(int)
        unknown_bo = set()
        if editorial and not detail:
            for a, b, order in fragment.get("bonds", []):
                a, b = str(a), str(b)
                if a in atoms and b in atoms:
                    try:
                        ov = float(order)
                    except (TypeError, ValueError):
                        ov = 0.0
                    if ov in (1.0, 1.5, 2.0, 3.0):
                        full_bo[a] += ov; full_bo[b] += ov
                    else:
                        unknown_bo.add(a); unknown_bo.add(b)
                    full_deg[a] += 1; full_deg[b] += 1
            for ext_list in (fragment.get("ports", ()), fragment.get("otherExternalConnections", ())):
                for conn in ext_list:
                    ins = str(conn.get("inside", ""))
                    if ins in atoms:
                        try:
                            ov = float(conn.get("order", 1))
                        except (TypeError, ValueError):
                            ov = 0.0
                        if ov in (1.0, 1.5, 2.0, 3.0):
                            full_bo[ins] += ov
                        else:
                            unknown_bo.add(ins)
                        full_deg[ins] += 1
        ring_centers = _ring_bond_centers(fragment, positions)
        active_atoms = _active_fragment_atoms(entry, fragment, visible_atoms, all_contact_atoms, detail)
        isolated = {str(i) for i in fragment.get("isolated", [])}
        ca_atom_id = None if detail else entry.get("ribbon_ca_atom_id")
        if ca_atom_id is not None:
            ca_atom_id = str(ca_atom_id)
            if ca_atom_id not in visible_atoms:
                ca_atom_id = None
        ordered_atoms = list(visible_atoms.items()) + [(aid, atoms[aid]) for aid in atoms if aid in hidden_ids]
        built_atoms = []
        atom_by_id = {}
        ca_item = None
        for atom_id, atom in ordered_atoms:
            is_hidden = atom_id in hidden_ids
            is_ca = (atom_id == ca_atom_id) and not is_hidden
            f_tokens, f_anchor, f_char = None, 0, 0
            if editorial and not detail and not is_hidden and not is_ca and atom_id not in isolated:
                p_cur = positions[atom_id]
                nbr_dx = [float(positions[nb][0]) - float(p_cur[0]) for nb in vis_nbrs.get(atom_id, ()) if nb in positions]
                form = _heteroatom_formula(atom, full_bo[atom_id], full_deg[atom_id],
                                           atom_id in unknown_bo, visible_nbr_xs=nbr_dx)
                if form is not None:
                    f_tokens, f_anchor, f_char = form
            item = _AtomItem(
                owner, atom, degree[atom_id],
                detail=detail,
                selected=atom_id in selected_ids,
                isolated=atom_id in isolated,
                analysis_role=analysis_role,
                is_ligand=is_ligand,
                is_active=(atom_id in active_atoms),
                contact_kind=(None if detail or is_hidden or editorial else contact_atom_kinds.get(atom_id)),
                hidden=is_hidden,
                ca_label=is_ca,
                formula_tokens=f_tokens,
                anchor_token_idx=f_anchor,
                anchor_char_idx=f_char,
                editorial=editorial,
            )
            if analysis_side in ("A", "B"):
                item.setData(2, analysis_side)
            item.setPos(_point(positions[atom_id]))
            built_atoms.append((atom_id, item))
            atom_by_id[atom_id] = item
            if is_ca:
                ca_item = item
        title = entry.get("title", {})
        title_item = None
        if title:
            title_item = _ResidueTitleItem(
                owner, title["text"], title["point"], 14 if detail else 13,
                title.get("anchor", "middle"), title_color,
                fragment=fragment, role=role, regional=regional,
                analysis_side=analysis_side, show_role_prefix=same_chain_region,
                editorial_style=(None if detail else title.get("editorial_style")),
            )
            title_item.setData(0, "peptide_residue_title")
            title_item.setData(1, occurrence)
            residue = str(fragment.get("residueKey", entry["key"]))
            title_item.setToolTip(_tooltip([analysis_role, residue]) if analysis_role else residue)
            if analysis_side in ("A", "B"):
                title_item.setData(2, analysis_side)

        if not detail and entry.get("ribbon_stem") and visible_atoms:
            stem_a, stem_b = entry["ribbon_stem"]
            pa, pb = _point(stem_a), _point(stem_b)
            sdx, sdy = pb.x() - pa.x(), pb.y() - pa.y()
            slen = math.hypot(sdx, sdy)
            s_trim_start, s_trim_end = 0.0, 0.0
            if slen > 1e-4:
                sux, suy = sdx / slen, sdy / slen
                if title_item is not None and title_item.editorial_style == "ribbon_ca":
                    pill_scene = title_item._pill_rect.translated(title_item.pos())
                    s_trim_start = _pill_exit_distance(pa, sux, suy, pill_scene, margin=1.5)
                if ca_item is not None:
                    s_trim_end = _elliptical_trim(ca_item.main, sux, suy, pad_x=2.4, pad_y=2.2)
            stem_item = _StemItem(owner, stem_a, stem_b,
                                  trim_start=s_trim_start, trim_end=s_trim_end)
            scene.addItem(stem_item)
            fragment_items.append(stem_item)

        def _bond_endpoint_trim(aid, p_from, p_to):
            a_item = atom_by_id.get(aid)
            if a_item is not None and (aid == ca_atom_id or getattr(a_item, "_tokens", None)):
                vdx = float(p_to[0]) - float(p_from[0])
                vdy = float(p_to[1]) - float(p_from[1])
                vlen = math.hypot(vdx, vdy) or 1.0
                if aid == ca_atom_id:
                    return _elliptical_trim(a_item.main, vdx / vlen, vdy / vlen, pad_x=2.0, pad_y=1.8)
                return _rect_exit_trim(a_item.main, vdx / vlen, vdy / vlen, pad_x=2.4, pad_y=2.0)
            return _atom_trim(visible_atoms[aid], degree[aid], is_ligand or editorial)

        for a, b, order in valid_bonds:
            bkey = (a, b) if a < b else (b, a)
            bond_active = is_ligand or (a in active_atoms and b in active_atoms) or editorial
            bond_item = _BondItem(
                owner, positions[a], positions[b], order,
                ring_center=ring_centers.get(bkey),
                is_ligand=is_ligand,
                is_active=bond_active,
                trim_start=_bond_endpoint_trim(a, positions[a], positions[b]),
                trim_end=_bond_endpoint_trim(b, positions[b], positions[a]),
                editorial=editorial and not detail,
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
                trim_start=_bond_endpoint_trim(inside, positions[inside], port["end"]),
                trim_end=9.0 if disulfide else 0.0,
                editorial=editorial and not detail,
            )
            if port.get("backbone_cut"):
                port_bond.setToolTip(_tooltip(["主链截断示意 (~)"]))
            else:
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
        for atom_id, item in built_atoms:
            scene.addItem(item)
            fragment_items.append(item)
            atom_items[(occurrence, atom_id)] = item
        if title_item is not None:
            scene.addItem(title_item)
            fragment_items.append(title_item)
            node_items[occurrence] = title_item
        if not detail:
            for badge in entry.get("hydrophobic_badges") or ():
                badge_item = _HydrophobicBadgeItem(owner, badge, edges)
                scene.addItem(badge_item)
                fragment_items.append(badge_item)
            group=_FragmentGroup(owner,entry)
            if hydrophobic_only and entry.get("arc_points"):
                group._arc_hit_points = list(entry["arc_points"])
            # Preserve exact creation/stack order in O(k) without O(N^2) scene scans.
            scene.addItem(group)
            for item in fragment_items:
                group.addToGroup(item)
            group.refresh_outline()
            fragment_groups[occurrence]=group
    # Refine contact start/end trimming against actual rendered formula & charge boxes
    # (prevents dashed lines or arrowheads from crossing OH / HO / NH2 / NH3+ labels).
    if editorial and not detail:
        atom_by_id_lookup = defaultdict(list)
        for (_occ, aid), a_item in atom_items.items():
            if not a_item._hidden and a_item.label:
                atom_by_id_lookup[str(aid)].append(a_item)

        def _endpoint_rect_for(pt, cand_ids):
            if not cand_ids:
                return None
            px, py = float(pt[0]), float(pt[1])
            best = None
            for cid in cand_ids:
                for a_item in atom_by_id_lookup.get(str(cid), ()):
                    d = math.hypot(a_item.pos().x() - px, a_item.pos().y() - py)
                    if d <= 2.5 and (best is None or d < best[0]):
                        best = (d, a_item.bounds)
            return best[1] if best is not None else None

        for contact in contacts:
            if contact.get("hydrophobic_arc"):
                continue
            pts = contact.get("points") or ()
            if len(pts) < 2:
                continue
            row = contact["row"]
            lig_ids = row.get("ligand_ids") or row.get("b_ids") or ()
            rec_ids = row.get("receptor_ids") or row.get("a_ids") or ()
            s_rect = _endpoint_rect_for(pts[0], lig_ids)
            e_rect = _endpoint_rect_for(pts[-1], rec_ids)
            if s_rect is not None or e_rect is not None:
                edges[int(contact["index"])].set_endpoint_rects(
                    s_rect, e_rect, pts, contact.get("hydrophobic_arc")
                )

    for contact in contacts:
        edge = edges[int(contact["index"])]
        if contact.get("number_offset") and contact.get("number_leader"):
            # Association only: the coloured dashed interaction itself stays
            # atom-to-atom and smooth. Its badge remains independently
            # clickable, while this quiet leader never captures a mouse hit.
            _make_number_leader(owner,edge,contact['number_leader'])
        label = PeptideContactLabel(
            owner, edge, contact["label"],
            mode="detail" if detail else "number",
            radius=contact.get("radius", 14),
            hydrophobic_arc=bool(not detail and contact.get("hydrophobic_arc")),
            halo=bool(not detail and contact.get("halo_pill")),
        )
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
    contact_occ, occ_contacts = {}, defaultdict(set)
    for contact in contacts:
        c_row, c_idx = contact["row"], int(contact["index"])
        occs = tuple(str(o) for o in (contact.get("ligand_occurrence") or c_row.get("ligandFragment"),
                                      contact.get("receptor_occurrence") or c_row.get("receptorFragment"))
                     if o is not None)
        contact_occ[c_idx] = occs
        for occ in occs:
            occ_contacts[occ].add(c_idx)
    owner._focus_registry = dict(edges=edges, groups=fragment_groups, occ_contacts=dict(occ_contacts),
                                 contact_occ=contact_occ, focus=None, layer=layer)
    _apply_opacity(owner)
    scene.setSceneRect(0., 0., float(plan["width"]), float(plan["height"]))
    return dict(atom_items=atom_items, pair_indices=dict(pair_indices), pair_edges=dict(pair_edges),
                node_items=node_items, number_items=number_items, fragment_groups=fragment_groups, fragments=len(plan.get("fragments", [])))


EXPORT_PAINT_TYPES = (_LabelItem, _AtomItem, _BondItem, _RibbonItem, _StemItem, _GapBridgeItem,
                      PeptideContactItem, PeptideContactLabel, _PillNodeItem,
                      _HydrophobicBadgeItem, _SpineItem, _TopologyArcItem, _FoldInsetItem)