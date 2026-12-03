"""Qt rendering of detached peptide drawing plans.

No PyMOL calls or chemistry perception occur here. The scene contains the same
items for interactive viewing, PNG and vector SVG export, including every
individual source contact in an overview.
"""

from collections import defaultdict
from html import escape
import math

from pymol.Qt import QtCore, QtGui, QtWidgets

from .theme import _legible


_QT = QtCore.Qt
_NAMES = {"hbond": "氢键", "hydrophobic": "疏水接触", "salt_bridge": "盐桥",
          "pi_stacking": "π–π 堆积", "cation_pi": "阳离子–π", "water_bridge": "水桥"}
_SHORT_NAMES = dict(_NAMES, hydrophobic="疏水", pi_stacking="π–π", cation_pi="阳离子π")
_ELEMENTS = {"N": "#97c2ff", "O": "#fa9f96", "S": "#ebd58b", "P": "#e9b87a",
             "F": "#88c69a", "CL": "#88c69a", "BR": "#c6a180", "I": "#c9addb"}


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
    return "<div>" + "<br>".join(escape(str(s)) for s in lines) + "</div>"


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
        self.color, self.background = color, background
        metric = QtGui.QFontMetricsF(self.font)
        width = metric.horizontalAdvance(self.text)
        self.offset = -width/2 if anchor in ("middle", "center") else -width if anchor in ("end", "right") else 0.
        self.bounds = metric.boundingRect(self.text).translated(self.offset, 0).adjusted(-1, -1, 1, 1)
        self.setPos(_point(point))
        self.setZValue(z)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setData(0, "peptide_text")

    def boundingRect(self):
        return self.bounds

    def paint(self, painter, option, widget=None):
        if self.background:
            painter.fillRect(self.bounds, _color(self.owner, "base"))
        painter.setFont(self.font)
        painter.setPen(_color(self.owner, self.color))
        painter.drawText(QtCore.QPointF(self.offset, 0), self.text)


class _AtomItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, atom, degree, *, detail=False, selected=False, isolated=False,
                 analysis_role=None):
        super().__init__()
        self.owner, self.atom = owner, atom
        self.size = 17 if detail else 14
        self.selected, self.isolated = selected, isolated
        element = str(atom.get("elem", "?")).upper()
        self.label = element.title() if element != "C" or not degree or _charge(atom) else ""
        self.element = element
        font = _font(owner, self.size)
        width = QtGui.QFontMetricsF(font).horizontalAdvance(self.label)
        self.main = QtCore.QRectF(-width/2-1.5, -self.size*.64, width+3, self.size*1.24)
        charge_width = QtGui.QFontMetricsF(_font(owner, 11)).horizontalAdvance(_charge(atom))+2
        self.charge_rect = QtCore.QRectF(width/2+.5, -self.size*.95, charge_width, 14)
        self.bounds = self.main.united(self.charge_rect) if _charge(atom) else self.main
        self.bounds = self.bounds.united(QtCore.QRectF(-13, -13, 26, 26)) if selected or isolated else self.bounds
        if not self.label and not selected and not isolated:
            self.bounds = QtCore.QRectF(-5, -5, 10, 10)
        self.setZValue(4)
        self.setAcceptedMouseButtons(_QT.NoButton)
        lines = [str(atom.get("resn", "")) + " " + str(atom.get("resi", "")),
                                  str(atom.get("chain", "")) + " 链 · " + str(atom.get("name", "")),
                                  "元素 " + element, "输入形式电荷 " + str(atom.get("formal_charge", 0)),
                                  "未提供残基内连接；未补造化学键。" if isolated else "", atom.get("id", "")]
        if analysis_role:
            lines.insert(0, analysis_role)
        self.setToolTip(_tooltip(lines))
        self.setData(0, "peptide_atom")
        self.setData(1, str(atom.get("id", "")))

    def boundingRect(self):
        return self.bounds.adjusted(-1, -1, 1, 1)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        if self.selected or self.isolated:
            pen = QtGui.QPen(_color(self.owner, "accent" if self.selected else "#d5b677"), 1.)
            if self.isolated:
                pen.setStyle(_QT.DashLine)
            painter.setPen(pen)
            painter.setBrush(_QT.NoBrush)
            painter.drawEllipse(QtCore.QPointF(), 12, 12)
        if not self.label:
            return
        color = _legible(_ELEMENTS.get(self.element, self.owner.theme.values["text"]), (self.owner.theme.values["base"],))
        painter.fillRect(self.main, _color(self.owner, "base"))
        painter.setFont(_font(self.owner, self.size))
        painter.setPen(QtGui.QColor(color))
        painter.drawText(self.main, _QT.AlignCenter, self.label)
        charge = _charge(self.atom)
        if charge:
            painter.fillRect(self.charge_rect, _color(self.owner, "base"))
            painter.setFont(_font(self.owner, 11))
            painter.drawText(self.charge_rect, _QT.AlignLeft | _QT.AlignVCenter, charge)


class _BondItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, start, end, order, *, port=False, disulfide=False):
        super().__init__()
        self.owner, self.start, self.end, self.order = owner, _point(start), _point(end), order
        self.port, self.disulfide = port, disulfide
        self.setZValue(2)
        self.setAcceptedMouseButtons(_QT.NoButton)
        self.setToolTip("源结构键级：{}".format(order))
        self.setData(0, "peptide_bond")
        self.setData(1, order)

    def boundingRect(self):
        return QtCore.QRectF(self.start, self.end).normalized().adjusted(-6, -6, 6, 6)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        token = "#ebd58b" if self.disulfide else "muted" if self.port else "text"
        color = _legible(self.owner.theme.values.get(token, token), (self.owner.theme.values["base"],))
        pen = QtGui.QPen(QtGui.QColor(color), 1.5)
        pen.setCapStyle(_QT.RoundCap)
        try:
            order = float(self.order)
        except (TypeError, ValueError):
            order = 0.
        vector = self.end-self.start
        length = math.hypot(vector.x(), vector.y()) or 1.
        normal = QtCore.QPointF(-vector.y()/length, vector.x()/length)
        offsets = (-1.7, 1.7) if order == 2 else (-3.2, 0, 3.2) if order == 3 else (0,)
        if order not in (1, 2, 3, 1.5, 4):
            pen.setStyle(_QT.DotLine)
        painter.setPen(pen)
        for offset in offsets:
            painter.drawLine(self.start+normal*offset, self.end+normal*offset)
        if order in (1.5, 4):
            pen.setWidthF(1.)
            pen.setStyle(_QT.DashLine)
            painter.setPen(pen)
            painter.drawLine(self.start+vector*.16+normal*3.2, self.end-vector*.16+normal*3.2)


def _rounded_path(points):
    points = [_point(p) for p in points]
    if not points:
        raise ValueError("多肽图接触缺少路径。")
    path = QtGui.QPainterPath(points[0])
    for index in range(1, len(points)-1):
        a, b, c = points[index-1:index+2]
        ab = math.hypot((b-a).x(), (b-a).y()) or 1.
        bc = math.hypot((c-b).x(), (c-b).y()) or 1.
        radius = min(5., ab*.22, bc*.22)
        before, after = b-(b-a)*(radius/ab), b+(c-b)*(radius/bc)
        path.lineTo(before)
        path.quadTo(b, after)
    if len(points) > 1:
        path.lineTo(points[-1])
    return path


def _make_number_leader(owner,edge,points):
    leader=QtWidgets.QGraphicsPathItem(_rounded_path(points))
    color=QtGui.QColor(owner.kind_color(edge.kind));color.setAlpha(135)
    pen=QtGui.QPen(color,.9);pen.setCapStyle(_QT.RoundCap)
    leader.setPen(pen);leader.setZValue(.5)
    leader.setAcceptedMouseButtons(_QT.NoButton)
    leader.setData(0,'peptide_number_leader');leader.setData(1,edge.index)
    leader.setToolTip('接触编号对应引线，不代表额外相互作用。')
    owner.scene.addItem(leader);edge.number_leader=leader
    return leader


class PeptideContactItem(QtWidgets.QGraphicsPathItem):
    """One source record, never a residue-pair/channel aggregate."""

    def __init__(self, owner, contact):
        super().__init__(_rounded_path(contact["points"]))
        self.owner, self.row = owner, contact["row"]
        self.index = int(contact["index"])
        self.number = str(contact["number"])
        self.kind = self.row["type"]
        self.status = self.row.get("status", "candidate")
        self.indices, self.hovered = (self.index,), False
        self.pair = (self.row["a_residue"], self.row["b_residue"])
        self.labels = []
        self.setZValue(0)
        self.setCursor(_QT.PointingHandCursor)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setAcceptHoverEvents(True)
        self.setToolTip(_contact_text(self.row, self.number))
        self.setData(0, "peptide_contact")
        self.setData(1, self.index)
        self.refresh()

    def set_geometry(self, contact):
        """Update only path/number items during a drag; no scene reconstruction."""
        self.setPath(_rounded_path(contact['points']))
        for label in self.labels:
            if label.mode in ('number', 'detail'):
                label.setPos(_point(contact['label']))
        leader = getattr(self, 'number_leader', None)
        points=contact.get('number_leader')
        if leader is None and points:
            leader=_make_number_leader(self.owner,self,points)
        if leader is not None:
            leader.setVisible(bool(points))
            if points:
                leader.setPath(_rounded_path(points))

    def shape(self):
        stroker = QtGui.QPainterPathStroker()
        stroker.setWidth(10.)
        return stroker.createStroke(self.path())

    def boundingRect(self):
        return super().boundingRect().adjusted(-6, -6, 6, 6)

    def refresh(self):
        selected = self.index == getattr(self.owner, "_selected_index", None)
        pen = QtGui.QPen(self.owner.kind_color(self.kind), 2.2 if selected or self.hovered else 1.5)
        # Keep existing plugin evidence semantics in both live view and exports.
        pen.setStyle(_QT.DotLine if self.status == "candidate" else _QT.DashLine)
        pen.setCapStyle(_QT.RoundCap)
        self.setPen(pen)
        self.setZValue(1 if selected or self.hovered else 0)
        for label in self.labels:
            label.update()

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
        self.radius = max(float(radius), QtGui.QFontMetricsF(_font(owner, 12)).horizontalAdvance(edge.number)/2+5)
        self.bounds = QtCore.QRectF(-self.radius-2, -self.radius-2, self.radius*2+4, self.radius*2+4) if mode == "number" else QtCore.QRectF(0, 0, self.width, self.height)
        if mode == "detail":
            self.bounds = QtCore.QRectF(-68, -26, 136, 52)
        self.setPos(_point(position))
        self.setZValue(7)
        self.setAcceptHoverEvents(True)
        self.setCursor(_QT.PointingHandCursor)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setToolTip(edge.toolTip())
        self.setData(0, "peptide_" + mode)
        self.setData(1, edge.index)
        edge.labels.append(self)

    def boundingRect(self):
        return self.bounds.adjusted(-1, -1, 1, 1)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        color = self.owner.kind_color(self.edge.kind)
        selected = self.edge.hovered or self.edge.index == getattr(self.owner, "_selected_index", None)
        if self.mode == "number":
            painter.setPen(QtGui.QPen(color, 1.8 if selected else 1.1))
            painter.setBrush(_color(self.owner, "base"))
            painter.drawEllipse(QtCore.QPointF(), self.radius, self.radius)
            painter.setFont(_font(self.owner, 12))
            painter.setPen(_color(self.owner))
            painter.drawText(QtCore.QRectF(-self.radius, -11, self.radius*2, 22), _QT.AlignCenter, self.edge.number)
            return
        if self.mode == "detail":
            painter.fillRect(self.bounds, _color(self.owner, "base"))
            painter.setFont(_font(self.owner, 13))
            painter.setPen(color)
            name = _NAMES.get(self.edge.kind, self.edge.kind)
            if self.edge.kind == "water_bridge":
                name += " · 经水"
            if self.edge.status == "candidate":
                name = "候选" + name
            painter.drawText(QtCore.QRectF(-68, -25, 136, 22), _QT.AlignCenter, name)
            painter.setFont(_font(self.owner, 14 if self.edge.kind == "water_bridge" else 17))
            painter.setPen(_color(self.owner))
            legs = _water_distances(self.edge.row) if self.edge.kind == "water_bridge" else None
            value = "{:.2f} / {:.2f} Å".format(*legs) if legs else "未提供两段距离" if self.edge.kind == "water_bridge" else "{:.2f} Å".format(float(self.edge.row["distance"]))
            painter.drawText(QtCore.QRectF(-68, 0, 136, 26), _QT.AlignCenter, value)
            return
        if selected:
            painter.fillRect(self.bounds, _color(self.owner, "selected"))
        painter.setPen(QtGui.QPen(color, 2.))
        painter.drawLine(QtCore.QPointF(2, self.height/2), QtCore.QPointF(9, self.height/2))
        painter.setFont(_font(self.owner, 12))
        painter.setPen(_color(self.owner))
        number_width = max(25., QtGui.QFontMetricsF(_font(self.owner, 12)).horizontalAdvance(self.edge.number)+7.)
        painter.drawText(QtCore.QRectF(14, 0, number_width, self.height), _QT.AlignLeft | _QT.AlignVCenter, self.edge.number)
        name = _SHORT_NAMES.get(self.edge.kind, self.edge.kind)
        if self.edge.kind == "water_bridge":
            name = "经水"
        if self.edge.row.get("source_warning") or self.edge.row.get("uncertain"):
            name += "†"
        painter.setPen(_color(self.owner, "muted"))
        water = self.edge.kind == "water_bridge"
        distance_width = 68 if water else 42
        name_x = 14+number_width+3
        painter.drawText(QtCore.QRectF(name_x, 0, max(0., self.width-distance_width-name_x-5), self.height), _QT.AlignLeft | _QT.AlignVCenter, name)
        painter.setPen(_color(self.owner))
        painter.setFont(_font(self.owner, 11 if water else 12))
        legs = _water_distances(self.edge.row) if water else None
        value = "{:.2f}/{:.2f}".format(*legs) if legs else "未测" if water else "{:.2f}".format(float(self.edge.row["distance"]))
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
    trace_side = plan.get("trace_side") if regional else None
    trace_color = "side_" + trace_side.lower() if trace_side in ("A", "B") else "muted" if regional else "side_b"
    atom_items, node_items, number_items, fragment_groups = {}, {}, {}, {}
    pair_indices, pair_edges = defaultdict(list), defaultdict(list)
    detail = plan.get("view") == "detail" or plan.get("detail_index") is not None
    contacts = list(plan.get("contacts", []))
    indices = [int(c["index"]) for c in contacts]
    if len(set(indices)) != len(indices):
        raise ValueError("多肽图出现重复的接触记录编号。")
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
        before_items=set(scene.items())
        fragment = entry["fragment"]
        analysis_side = entry.get("analysis_side", fragment.get("analysis_side")) if regional else None
        analysis_role = role_labels.get(analysis_side) if analysis_side in ("A", "B") else None
        title_color = "side_" + analysis_side.lower() if analysis_side in ("A", "B") else "text"
        occurrence = entry.get("occurrence", entry["key"])
        positions = {str(k): p for k, p in entry["positions"].items()}
        atoms = {str(a["id"]): a for a in fragment.get("atoms", []) if str(a.get("elem", "")).upper() not in {"H", "D", "T"}}
        if set(atoms)-set(positions):
            raise ValueError("多肽图缺少残基原子的二维位置。")
        degree = defaultdict(int)
        for a, b, order in fragment.get("bonds", []):
            a, b = str(a), str(b)
            if a in atoms and b in atoms:
                degree[a] += 1
                degree[b] += 1
                scene.addItem(_BondItem(owner, positions[a], positions[b], order))
        for port in entry.get("ports", []):
            inside = str(port["inside"])
            if inside not in positions:
                continue
            disulfide = bool(port.get("disulfide"))
            scene.addItem(_BondItem(owner, positions[inside], port["end"], port.get("order", 1), port=True, disulfide=disulfide))
            point = _point(port["end"])
            label = _LabelItem(owner, "S" if disulfide else "…", (point.x(), point.y()+4), 14 if disulfide else 12,
                               color="#ebd58b" if disulfide else "muted", z=4, background=True)
            outside = port.get("outside", {})
            label.setToolTip(_tooltip(["源二硫键连接" if disulfide else "同链肽键接续",
                                       str(outside.get("resn", "")) + " " + str(outside.get("resi", "")), outside.get("name", "")]))
            scene.addItem(label)
            if disulfide:
                scene.addItem(_LabelItem(owner, str(outside.get("resn", "CYS")) + " " + str(outside.get("resi", "")),
                                          (point.x(), point.y()+20), 11, color="muted"))
        isolated = {str(i) for i in fragment.get("isolated", [])}
        for atom_id, atom in atoms.items():
            item = _AtomItem(owner, atom, degree[atom_id], detail=detail, selected=atom_id in selected_ids,
                             isolated=atom_id in isolated, analysis_role=analysis_role)
            if analysis_side in ("A", "B"):
                item.setData(2, analysis_side)
            item.setPos(_point(positions[atom_id]))
            scene.addItem(item)
            atom_items[(occurrence, atom_id)] = item
        title = entry.get("title", {})
        if title:
            item = _LabelItem(owner, title["text"], title["point"], 14 if detail else 13,
                              title.get("anchor", "middle"), title_color)
            item.setData(0, "peptide_residue_title")
            item.setData(1, occurrence)
            residue = str(fragment.get("residueKey", entry["key"]))
            item.setToolTip(_tooltip([analysis_role, residue]) if analysis_role else residue)
            if analysis_side in ("A", "B"):
                item.setData(2, analysis_side)
            scene.addItem(item)
            node_items[occurrence] = item
        if not detail:
            group=_FragmentGroup(owner,entry)
            # Preserve creation/stack order for equal-z bonds, atoms and
            # labels. Iterating a set here made a rebuild change overlap
            # paint order, and therefore exported pixels, nondeterministically.
            added=[item for item in scene.items(_QT.AscendingOrder) if item not in before_items]
            scene.addItem(group)
            for item in added:
                group.addToGroup(item)
            group.refresh_outline()
            fragment_groups[occurrence]=group
    for contact in contacts:
        edge = edges[int(contact["index"])]
        if contact.get("number_offset") and contact.get("number_leader"):
            # Association only: the coloured dashed interaction itself stays
            # atom-to-atom and straight. Its number remains independently
            # clickable, while this quiet leader never captures a mouse hit.
            _make_number_leader(owner,edge,contact['number_leader'])
        label = PeptideContactLabel(owner, edge, contact["label"], mode="detail" if detail else "number", radius=contact.get("radius", 14))
        scene.addItem(label)
        number_items[edge.index] = [label]
    for entry in plan.get("index_entries", []):
        edge = edges.get(int(entry["index"]))
        if edge is None:
            raise ValueError("多肽图索引引用了不存在的接触记录。")
        item = PeptideContactLabel(owner, edge, entry["position"], mode="index", width=entry.get("width", 145), height=entry.get("height", 22))
        scene.addItem(item)
        number_items.setdefault(edge.index, []).append(item)
    for note in plan.get("notes", []):
        scene.addItem(_LabelItem(owner, note["text"], note["point"], int(note.get("size", 12)),
                                 note.get("anchor", "middle"), note.get("color", "muted")))
    scene.setSceneRect(0., 0., float(plan["width"]), float(plan["height"]))
    return dict(atom_items=atom_items, pair_indices=dict(pair_indices), pair_edges=dict(pair_edges),
                node_items=node_items, number_items=number_items, fragment_groups=fragment_groups, fragments=len(plan.get("fragments", [])))
