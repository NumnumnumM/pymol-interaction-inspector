"""Read-only, dock-sized evidence inspection for a recorded interaction."""

from html import escape
from math import cos, radians, sin

from .i18n import language_bus, tr
from .qt_compat import QtCore, QtGui, QtWidgets
from .theme import EVIDENCE_STYLE, PluginTheme, host_background


_NAMES = {
    "hbond": "氢键", "hydrophobic": "疏水接触", "salt_bridge": "盐桥",
    "pi_stacking": "π–π 堆积", "cation_pi": "阳离子–π", "water_bridge": "水桥",
    "halogen_bond": "卤键", "metal_coordination": "金属配位",
}

_CITATION_NAMES = {
    "hbond": "H-bond", "hydrophobic": "Hydrophobic", "salt_bridge": "Salt bridge",
    "pi_stacking": "π–π stacking", "cation_pi": "Cation–π", "water_bridge": "Water bridge",
    "halogen_bond": "Halogen bond", "metal_coordination": "Metal coordination",
}


def _inherits_root_qss(widget):
    win = widget.window()
    return win is not None and win is not widget and (
        win.objectName() == "iiPanel" or bool(win.property("iiDialog"))
    )


def _set_tr_prop(widget, key, zh_text, setter):
    rendered = tr(zh_text)
    widget.setProperty("_ii_src_" + key, zh_text)
    widget.setProperty("_ii_last_" + key, rendered)
    setter(rendered)


def _set_label_palette(label, color):
    """Apply ink via QPalette roles (WindowText + Text for selectable labels) without QSS churn."""
    qc = QtGui.QColor(color)
    pal = label.palette()
    if pal.color(QtGui.QPalette.WindowText) != qc or pal.color(QtGui.QPalette.Text) != qc:
        pal.setColor(QtGui.QPalette.WindowText, qc)
        pal.setColor(QtGui.QPalette.Text, qc)
        label.setPalette(pal)


def format_contact_citation(result, row):
    """Build a concise publication-ready single-line summary for clipboard copy."""
    atoms = (result or {}).get("atoms") or {}
    def fmt_side(side_key):
        ids = row.get(side_key + "_ids") or ()
        if ids and ids[0] in atoms:
            a0 = atoms[ids[0]]
            ch = (a0.get("chain") or "-")
            names = "/".join(atoms[i]["name"] for i in ids if i in atoms)
            return "{}:{}{}({})".format(ch, a0.get("resn", ""), a0.get("resi", ""), names)
        return str(row.get(side_key + "_residue") or "")
    kind = row.get("type", "")
    zh = _NAMES.get(kind, kind)
    en = _CITATION_NAMES.get(kind, kind)
    status = "candidate" if row.get("status") == "candidate" else "matched"
    parts = [
        "{} ··· {}".format(fmt_side("a"), fmt_side("b")),
        "{} / {} ({})".format(zh, en, status),
        "d = {:.2f} Å".format(float(row["distance"])),
    ]
    if row.get("angle") is not None:
        angle_label = "∠C–X···Y" if kind == "halogen_bond" else "∠D–H···A"
        parts.append("{} = {:.1f}°".format(angle_label, float(row["angle"])))
    if kind == "water_bridge":
        g = row.get("geometry") or {}
        if "leg_a" in g and "leg_b" in g:
            parts.append("A–Ow {:.2f} Å, B–Ow {:.2f} Å".format(
                float(g["leg_a"]["distance"]), float(g["leg_b"]["distance"])))
    elif kind == "pi_stacking":
        g = row.get("geometry") or {}
        if "ring_angle_deg" in g:
            parts.append("ring angle {:.1f}°".format(float(g["ring_angle_deg"])))
    return " | ".join(parts)


_SALT_GROUP_NAMES = {
    ("ASP", frozenset(("OD1", "OD2")), -1): "羧酸根⁻",
    ("GLU", frozenset(("OE1", "OE2")), -1): "羧酸根⁻",
    ("ARG", frozenset(("NE", "NH1", "NH2")), 1): "胍基⁺",
    ("LYS", frozenset(("NZ",)), 1): "铵基⁺",
}


def _number(value, angle=False):
    if value is None:
        return "未测"
    return ("{:.1f}°" if angle else "{:.2f} Å").format(value)


def _kind(row):
    return ("候选" if row["status"] == "candidate" else "") + _NAMES[row["type"]]


def _short_residue(atom):
    return "{} {}".format(atom["resn"], atom["resi"])


def _salt_group(members, sign):
    key = (members[0]["resn"].strip().upper(), frozenset(atom["name"].strip().upper() for atom in members), sign)
    return _SALT_GROUP_NAMES.get(key, "正电基团⁺" if sign > 0 else "负电基团⁻")


def _measurements(row):
    k, g = row["type"], row.get("geometry", {})
    if k == "cation_pi":
        return [("中心距", _number(row["distance"])), ("垂直高度", _number(g["height_A"])),
                ("横向偏移", _number(g["offset_A"]))]
    if k == "pi_stacking":
        return [("环中心距", _number(row["distance"])), ("环面夹角", _number(g["ring_angle_deg"], True)),
                ("较小偏移", _number(g["offset_A"]))]
    if k == "water_bridge":
        return [("A 至水氧", _number(g["leg_a"]["distance"])), ("B 至水氧", _number(g["leg_b"]["distance"])),
                ("水氧处夹角", _number(g["water_angle"], True))]
    if k == "hydrophobic":
        return [("最近原子间距", _number(row["distance"])), ("接触原子对", str(len(row["atom_pairs"])))]
    if k == "salt_bridge":
        return [("电荷中心距", _number(row["distance"])),
                ("A 侧 / B 侧", " / ".join("正" if row[s+"_charge_sign"] > 0 else "负" for s in ("a", "b")))]
    if k == "halogen_bond":
        return [("X···Y 间距", _number(row["distance"])), ("C–X···Y", _number(row["angle"], True)),
                ("卤素供体", ("目标 "+row["donor_side"]) if row["donor_side"] else "未定")]
    if k == "metal_coordination":
        return [("配位间距", _number(row["distance"])),
                ("金属", str(g.get("metal_element", "M"))),
                ("配位原子", str(g.get("ligand_element", "L")))]
    return [("供受体间距", _number(row["distance"])), ("D–H···A", _number(row["angle"], True)),
            ("供体", ("目标 "+row["donor_side"]) if row["donor_side"] else "未定")]


def _details(result, row, nearest=None):
    atoms = result["atoms"]

    def identifier(key):
        atom = atoms[key]
        alt = " alt " + atom["alt"] if atom["alt"] else ""
        return "{}{} [{}]".format(atom["name"], alt, key)

    kind, g, limits = row["type"], row.get("geometry", {}), result["parameters"]
    details = []
    atom_ids = []
    for side, key in (("A", "a"), ("B", "b")):
        role = ""
        if kind == "cation_pi":
            role = "正电基团" if row["cation_side"] == side else "芳香环"
        elif kind == "pi_stacking":
            role = "芳香环"
        elif kind == "salt_bridge":
            role = "正电基团" if row[key+"_charge_sign"] > 0 else "负电基团"
        elif kind == "hbond" and row["donor_side"]:
            role = "供体" if row["donor_side"] == side else "受体"
        elif kind == "halogen_bond" and row["donor_side"]:
            role = "卤素供体" if row["donor_side"] == side else "路易斯碱受体"
        elif kind == "metal_coordination" and row["donor_side"]:
            role = "金属中心" if row["donor_side"] == side else "配位供体"
        ids = row[key+"_ids"]
        details.append(("目标 {}  {}".format(side, role).rstrip(), row[key+"_residue"] + "\n" +
                        "  ·  ".join(atoms[i]["name"] for i in ids)))
        atom_ids.extend(ids)
    if kind == "water_bridge":
        details.append(("桥接水", "{}  ·  {}".format(row["water_residue"], identifier(row["water_id"]))))
        for side in ("A", "B"):
            leg = g["leg_"+side.lower()]
            donor = "水氧" if leg["donor"] == "water" else "目标 "+side
            status = "候选" if leg["status"] == "candidate" else "符合判据"
            hydrogen = identifier(leg["hydrogen_id"]) if leg["hydrogen_id"] else "无供体氢坐标"
            details.append((side + "–Ow  " + status, "{}  ·  供体 {}  ·  D–H···A {}\n{}".format(
                _number(leg["distance"]), donor, _number(leg["angle"], True), hydrogen)))
        details.append(("两端重原子间距", _number(row["distance"])))
    elif kind == "hbond" and row.get("hydrogen_id"):
        details.append(("供体氢", identifier(row["hydrogen_id"])))
    elif kind == "pi_stacking":
        subtype = "平行" if row["subtype"] == "parallel" else "T 形"
        details.append(("取向与投影", "{}堆积  ·  A 环面 {}  ·  B 环面 {}".format(
            subtype, _number(g["offset_on_A_A"]), _number(g["offset_on_B_A"]))))
    if nearest:
        details.append(nearest)
    if kind in ("salt_bridge", "hydrophobic"):
        details.append(("原子对距离", "\n".join("{} ↔ {}    {}".format(identifier(a), identifier(b), _number(d))
                                                  for a, b, d in row["atom_pairs"])))
    rules = {
        "hbond": "D···A ≤ {hbond_distance:.2f} Å，D–H···A ≥ {hbond_angle:g}°",
        "hydrophobic": "疏水碳原子间距 ≤ {hydrophobic_distance:.2f} Å",
        "salt_bridge": "异号电荷基团的中心距 ≤ {salt_distance:.2f} Å",
        "pi_stacking": "环中心距 2.50–{ring_distance:.2f} Å，取向容差 {ring_angle:g}°，较小偏移 ≤ {ring_offset:.2f} Å，至少一侧垂直高度 ≥ 2.00 Å",
        "cation_pi": "中心距 2.50–{cation_pi_distance:.2f} Å，垂直高度 ≥ 2.00 Å，横向偏移 ≤ {cation_pi_offset:.2f} Å",
        "water_bridge": "单段 2.40–{water_distance:.2f} Å，A–Ow–B 角为 {water_min_angle:g}°–{water_max_angle:g}°，供体氢角 ≥ {hbond_angle:g}°",
        "halogen_bond": "X···Y ≤ {halogen_distance:.2f} Å（X=Cl/Br/I，Y=O/N/S），C–X···Y ≥ {halogen_angle:g}°",
        "metal_coordination": "金属中心至配位原子（N/O/S/Se）间距 ≤ {metal_distance:.2f} Å",
    }
    details.append(("本次阈值", rules[kind].format(**limits)))
    if row["notes"]:
        details.append(("判定依据", row["notes"]))
    details.append(("两端原子标识", "  ·  ".join(identifier(i) for i in atom_ids)))
    return details


def _compact_details(result, row):
    """Keep endpoint identity and the additional geometry needed in the dock."""
    atoms = result["atoms"]
    sections = []
    for side in ("a", "b"):
        members = [atoms[i] for i in row[side + "_ids"]]
        first = members[0]
        chain = " · " + first["chain"] + " 链" if first["chain"] else ""
        label = "目标 {} · {}{}{}".format(side.upper(), first["resn"], first["resi"], chain)
        sections.append((label, " / ".join(atom["name"] for atom in members)))
    geometry = row.get("geometry", {})
    if row["type"] == "water_bridge":
        water = atoms[row["water_id"]]
        sections.append(("中介水", "{}{} · {}{}".format(
            water["resn"], water["resi"], water["chain"] + " 链 · " if water["chain"] else "", water["name"])))
        for side in ("a", "b"):
            leg = geometry["leg_" + side]
            status = "候选氢键" if leg["status"] == "candidate" else "符合氢键判据"
            donor = "水氧" if leg["donor"] == "water" else "目标 " + side.upper()
            sections.append(("{}–Ow · {}".format(side.upper(), status),
                             "{} · 供体 {} · D–H···A {}".format(
                                 _number(leg["distance"]), donor, _number(leg["angle"], True))))
    elif row["type"] == "pi_stacking":
        subtype = "平行" if row["subtype"] == "parallel" else "T 形"
        sections.append(("{}堆积 · 环面投影".format(subtype), "A {} · B {}".format(
            _number(geometry["offset_on_A_A"]), _number(geometry["offset_on_B_A"]))))
    elif row["type"] == "cation_pi":
        side = row["cation_side"]
        opposite = "B" if side == "A" else "A"
        sections.append(("基团角色", "{} 侧阳离子 · {} 侧芳香环".format(side, opposite)))
    elif row["type"] == "hbond" and row.get("hydrogen_id"):
        sections.append(("供体氢", atoms[row["hydrogen_id"]]["name"]))
    return sections


def _evidence_text(result, row, measures=None, sections=None):
    """Use the same complete evidence text in summary and dock views."""
    a, b = (result["atoms"][row[side][0]] for side in ("a_ids", "b_ids"))
    title = "{}  ↔  {}".format(_short_residue(a), _short_residue(b))
    if measures is None:
        measures = _measurements(row)
    if sections is None:
        nearest = None
        if row["type"] == "salt_bridge" and row["atom_pairs"]:
            a_id, b_id, distance = min(row["atom_pairs"], key=lambda pair: pair[2])
            nearest = ("最近原子对", "{} ↔ {}　{}".format(result["atoms"][a_id]["name"],
                                                     result["atoms"][b_id]["name"], _number(distance)))
        sections = _details(result, row, nearest)
    return "\n".join([title, _kind(row)] +
                     ["{}  {}".format(name, value) for name, value in measures + sections])


class _SummaryEndpoint(QtWidgets.QLabel):
    """Elide a long residue caption without losing its complete identity."""

    def __init__(self, parent=None, theme=None):
        super().__init__(parent)
        self.full_text = ""
        self.setTextFormat(QtCore.Qt.PlainText)
        self.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.setMinimumHeight(20)

    def set_caption(self, text, tooltip):
        rendered = tr(text)
        self.setProperty("_ii_src_fulltext", text)
        self.setProperty("_ii_last_fulltext", rendered)
        self.full_text = rendered
        _set_tr_prop(self, "tip", tooltip, self.setToolTip)
        _set_tr_prop(self, "acc", tooltip, self.setAccessibleName)
        self._fit()

    def _fit(self):
        self.setText(self.fontMetrics().elidedText(self.full_text, QtCore.Qt.ElideMiddle,
                                                  max(1, self.contentsRect().width())))

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit()


class EvidenceSummary(QtWidgets.QWidget):
    """A short, type-aware reading above the complete optional evidence view."""

    layout_changed = QtCore.Signal()

    def __init__(self, parent=None, theme=None):
        super().__init__(parent)
        self.setObjectName("evidenceSummary")
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Maximum)
        self._result, self._indices, self.current_index, self._text = None, [], None, ""
        box = QtWidgets.QVBoxLayout(self)
        box.setContentsMargins(0, 1, 0, 1)
        box.setSpacing(4)
        box.setAlignment(QtCore.Qt.AlignTop)
        self.placeholder = QtWidgets.QLabel()
        self.placeholder.setObjectName("summaryCaption")
        self.placeholder.setWordWrap(True)
        _set_tr_prop(self.placeholder, "text", "选择接触查看几何摘要。", self.placeholder.setText)
        box.addWidget(self.placeholder)
        self.readings = QtWidgets.QWidget()
        row = QtWidgets.QHBoxLayout(self.readings)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(10)
        self.primary = QtWidgets.QLabel()
        self.primary.setObjectName("summaryValue")
        self.primary.setMinimumHeight(26)
        self.primary.setTextFormat(QtCore.Qt.PlainText)
        self.primary.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        row.addWidget(self.primary, 0, QtCore.Qt.AlignVCenter)
        notes = QtWidgets.QWidget()
        notes.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        captions = QtWidgets.QVBoxLayout(notes)
        captions.setContentsMargins(0, 0, 0, 0)
        captions.setSpacing(1)
        self.measurement = QtWidgets.QLabel()
        self.secondary = QtWidgets.QLabel()
        for label in (self.measurement, self.secondary):
            label.setObjectName("summaryCaption")
            label.setTextFormat(QtCore.Qt.PlainText)
            label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
            label.setWordWrap(True)
            label.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
            captions.addWidget(label)
        row.addWidget(notes, 1)
        box.addWidget(self.readings)
        self.endpoints = QtWidgets.QWidget()
        endpoint_row = QtWidgets.QHBoxLayout(self.endpoints)
        endpoint_row.setContentsMargins(0, 0, 0, 0)
        endpoint_row.setSpacing(10)
        self.endpoint_labels = []
        for _ in range(2):
            label = _SummaryEndpoint()
            label.setObjectName("summaryEndpoint")
            endpoint_row.addWidget(label, 1)
            self.endpoint_labels.append(label)
        box.addWidget(self.endpoints)
        self.set_theme(theme or PluginTheme(host_background()))
        self.clear()

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.setAutoFillBackground(False)
        if not _inherits_root_qss(self):
            self.setStyleSheet("""
              QWidget#evidenceSummary {background:transparent; border:0;}
              QLabel {background:transparent; border:0;
                font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
                font-size:13px; font-weight:400;}
              QLabel#summaryValue {font-size:18px; font-weight:600;}
              QLabel#summaryCaption {font-size:12px; font-weight:400;}
              QLabel#summaryEndpoint {font-size:13px; font-weight:500;}
            """)
        for label in self.findChildren(QtWidgets.QLabel):
            ink = "muted" if label.objectName() == "summaryCaption" else "text"
            _set_label_palette(label, theme.values[ink])
        for label in self.endpoint_labels:
            label._fit()
        self.updateGeometry()
        self.layout_changed.emit()

    def clear(self):
        self._result, self._indices, self.current_index, self._text = None, [], None, ""
        self.primary.clear()
        self.measurement.clear()
        self.secondary.clear()
        for label in self.endpoint_labels:
            label.set_caption("", "")
        self.readings.hide()
        self.endpoints.hide()
        self.placeholder.show()
        _set_tr_prop(self, "acc", "几何证据摘要", self.setAccessibleName)
        self.setAccessibleDescription("")
        self.updateGeometry()
        self.layout_changed.emit()

    def toPlainText(self):
        return self._text

    def show_rows(self, result, indices, current_index=None):
        indices = list(indices)
        if not indices:
            self.clear()
            return
        self._result, self._indices = result, indices
        self.current_index = current_index if current_index in indices else indices[0]
        row = result["interactions"][self.current_index]
        kind, geo, limits = row["type"], row.get("geometry", {}), result["parameters"]
        value, caption = _measurements(row)[0][1], _measurements(row)[0][0]
        if kind == "salt_bridge":
            signs = ["正" if row[side + "_charge_sign"] > 0 else "负" for side in ("a", "b")]
            secondary = "判据 ≤ {} · A {} / B {}".format(_number(limits["salt_distance"]), *signs)
        elif kind == "hbond":
            donor = "目标 " + row["donor_side"] if row["donor_side"] else "未定"
            secondary = "D–H···A {} · 供体 {}".format(_number(row["angle"], True), donor)
        elif kind == "hydrophobic":
            secondary = "接触原子对 {} · 判据 ≤ {}".format(len(row["atom_pairs"]), _number(limits["hydrophobic_distance"]))
        elif kind == "pi_stacking":
            caption += " · " + ("平行" if row["subtype"] == "parallel" else "T 形")
            secondary = "环面夹角 {} · 较小偏移 {}".format(_number(geo["ring_angle_deg"], True), _number(geo["offset_A"]))
        elif kind == "cation_pi":
            caption = "阳离子–环中心距 · 阳离子 " + row["cation_side"]
            secondary = "高度 {} · 偏移 {}".format(_number(geo["height_A"]), _number(geo["offset_A"]))
        elif kind == "halogen_bond":
            donor = "目标 " + row["donor_side"] if row.get("donor_side") else "未定"
            secondary = "C–X···Y {} · 卤素供体 {}".format(_number(row.get("angle"), True), donor)
        elif kind == "metal_coordination":
            metal = str(geo.get("metal_element") or "金属")
            lig = str(geo.get("ligand_element") or "配位原子")
            secondary = "{} – {} 配位 · 判据 ≤ {}".format(metal, lig, _number(limits.get("metal_distance", 2.8)))
        else:
            water = result["atoms"][row["water_id"]]
            caption = "A 至水氧 · {}{}".format(water["resn"], water["resi"])
            statuses = ["候选" if geo["leg_" + side]["status"] == "candidate" else "符合" for side in ("a", "b")]
            secondary = "B 至水氧 {} · 水氧角 {} · 两段 {} / {}".format(
                _number(geo["leg_b"]["distance"]), _number(geo["water_angle"], True), *statuses)
        _set_tr_prop(self.primary, "text", value, self.primary.setText)
        _set_tr_prop(self.primary, "acc", caption + " " + value, self.primary.setAccessibleName)
        _set_tr_prop(self.measurement, "text", caption, self.measurement.setText)
        _set_tr_prop(self.secondary, "text", secondary, self.secondary.setText)
        self._text = _evidence_text(result, row)
        for label in (self.primary, self.measurement, self.secondary):
            _set_tr_prop(label, "tip", self._text, label.setToolTip)
        for side, label in zip(("a", "b"), self.endpoint_labels):
            members = [result["atoms"][i] for i in row[side + "_ids"]]
            first = members[0]
            chain = first["chain"] + " 链" if first["chain"] else "空链"
            label.set_caption("{}{} · {}".format(first["resn"], first["resi"], chain),
                              "目标 {} · {}\n{}".format(side.upper(), row[side + "_residue"],
                                                        " / ".join(atom["name"] for atom in members)))
        self.placeholder.hide()
        self.readings.show()
        self.endpoints.show()
        _set_tr_prop(self, "acc", _kind(row) + " · 几何证据摘要", self.setAccessibleName)
        self.setAccessibleDescription(tr(self._text))
        self.updateGeometry()
        self.layout_changed.emit()


class _GeometryView(QtWidgets.QWidget):
    """A measured triangle or a plane-angle schematic for the selected row."""

    def __init__(self, parent=None, theme=None):
        super().__init__(parent)
        self.row = None
        self.setFixedHeight(126)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)

    def paintEvent(self, event):
        if not self.row:
            return
        p = QtGui.QPainter(self)
        p.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        annotation_font = QtGui.QFont()
        annotation_font.setFamilies(["Segoe UI Variable", "Segoe UI", "Microsoft YaHei UI"])
        annotation_font.setPixelSize(12)
        p.setFont(annotation_font)
        c, pt = QtGui.QColor, QtCore.QPointF
        colors = self.colors
        w, h = self.width(), self.height()
        p.setPen(QtGui.QPen(c(colors["border"]), 1.0))
        p.setBrush(c(colors["surface"]))
        p.drawRoundedRect(QtCore.QRectF(1, 1, max(2, w - 2), max(2, h - 2)), 8, 8)
        def line(a, b, ink=colors["accent"], dashed=False):
            pen = QtGui.QPen(c(ink), 2.0)
            pen.setCapStyle(QtCore.Qt.RoundCap)
            if dashed:
                pen.setStyle(QtCore.Qt.DashLine)
            p.setPen(pen)
            p.drawLine(pt(*a), pt(*b))
        def dot(point, ink):
            p.setPen(QtGui.QPen(c(colors["surface"]), 1.6))
            p.setBrush(c(ink))
            p.drawEllipse(pt(*point), 4.2, 4.2)
        def label(x, y, value, align=QtCore.Qt.AlignLeft, width=100):
            p.setPen(c(colors["muted"]))
            p.drawText(QtCore.QRectF(x, y, width, 20), int(align | QtCore.Qt.AlignVCenter), tr(value))

        g, kind = self.row["geometry"], self.row["type"]
        side_colors = {"A": colors["side_a"], "B": colors["side_b"]}
        if kind == "cation_pi":
            label(12, 5, "环面投影示意")
            height, offset = g["height_A"], g["offset_A"]
            scale = min(62 / max(height, 0.01), (w * 0.40) / max(offset, 0.01))
            x, y = (w - offset * scale) * 0.46, h - 27
            foot = (x + offset * scale, y)
            center, top = (x, y), (foot[0], y - height * scale)
            line((18, y), (w - 18, y), colors["muted"])
            line(top, foot, colors["accent"], True)
            line(center, foot, colors["water"])
            line(center, top)
            cation_side = self.row["cation_side"]
            dot(center, side_colors["B" if cation_side == "A" else "A"])
            dot(top, side_colors[cation_side])
            label(x - 45, y + 3, "芳香环中心", QtCore.Qt.AlignHCenter, 90)
            label(top[0] + 8, top[1] - 13, "阳离子中心", width=w - top[0] - 10)
        elif kind == "water_bridge":
            label(12, 5, "单水桥示意")
            half = radians(g["water_angle"]) / 2
            la, lb = g["leg_a"]["distance"], g["leg_b"]["distance"]
            scale = min((w - 80) / ((la + lb) * sin(half)), 54 / max(la * cos(half), lb * cos(half)))
            ox = (w + (la - lb) * sin(half) * scale) * 0.5
            water = (ox, h - 29)
            a = (ox - la * sin(half) * scale, water[1] - la * cos(half) * scale)
            b = (ox + lb * sin(half) * scale, water[1] - lb * cos(half) * scale)
            for endpoint, side in [(a, "A"), (b, "B")]:
                tone = side_colors[side]
                leg = g["leg_" + side.lower()]
                line(endpoint, water, tone, leg["status"] == "candidate")
                dot(endpoint, tone)
                label(endpoint[0] - 24, endpoint[1] - 22, "目标 " + side, QtCore.Qt.AlignHCenter, 48)
            dot(water, colors["water"])
            label(ox - 38, water[1] + 3, "水氧 Ow", QtCore.Qt.AlignHCenter, 76)
        else:
            label(12, 5, "环面夹角示意")
            angle = radians(g["ring_angle_deg"])
            x, y, length = w * 0.5, 74, min(44, w * 0.20)
            dx, dy = length * cos(angle), length * sin(angle)
            line((x - length - 25, y), (x + length + 25, y), side_colors["A"])
            line((x - dx, y + dy), (x + dx, y - dy), side_colors["B"])
            label(x + length + 28, y - 10, "A", width=25)
            label(x + dx + 6, max(0, y - dy - 24), "B", width=25)
        p.end()


class _ResponsiveColumns(QtWidgets.QWidget):
    """Keep endpoint identity readable at both dock widths."""

    layout_changed = QtCore.Signal()

    def __init__(self, columns, parent=None):
        super().__init__(parent)
        self.columns = columns
        self.side_by_side = None
        self.grid = QtWidgets.QGridLayout(self)
        self.grid.setContentsMargins(0, 0, 0, 0)
        self.grid.setHorizontalSpacing(16)
        self.grid.setVerticalSpacing(12)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self._arrange(self.width())

    def _arrange(self, width):
        side_by_side = width >= 255
        if side_by_side == self.side_by_side:
            return
        self.side_by_side = side_by_side
        for column in self.columns:
            self.grid.removeWidget(column)
        for index, column in enumerate(self.columns):
            self.grid.addWidget(column, 0 if side_by_side else index,
                                index if side_by_side else 0)
        self.grid.setColumnStretch(0, 1)
        self.grid.setColumnStretch(1, 1 if side_by_side else 0)
        self.grid.invalidate()
        self.updateGeometry()
        self.layout_changed.emit()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._arrange(event.size().width())


class _Endpoints(_ResponsiveColumns):
    """The two compact endpoint identities; extended evidence stays below."""

    def __init__(self):
        self.labels = []
        self.cards = []
        columns = []
        for idx in range(2):
            column = QtWidgets.QFrame()
            column.setObjectName("evidenceSideA" if idx == 0 else "evidenceSideB")
            layout = QtWidgets.QVBoxLayout(column)
            layout.setContentsMargins(10, 6, 8, 6)
            layout.setSpacing(3)
            labels = []
            for name in ("evidenceCaption", "evidenceEndpoint", "evidenceAtoms"):
                label = QtWidgets.QLabel()
                label.setObjectName(name)
                label.setTextFormat(QtCore.Qt.PlainText)
                label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
                label.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
                label.setWordWrap(True)
                label.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
                layout.addWidget(label)
                labels.append(label)
            layout.addStretch(1)
            self.labels.append(labels)
            self.cards.append(column)
            columns.append(column)
        super().__init__(columns)
        self.grid.setHorizontalSpacing(10)
        self.grid.setVerticalSpacing(8)
        self.setObjectName("evidenceEndpoints")

    def set_theme(self, theme):
        v = theme.values
        if not _inherits_root_qss(self):
            self.setStyleSheet(
                "QFrame#evidenceSideA {background:%(base)s; border:1px solid %(divider)s;"
                " border-left:3px solid %(side_a)s; border-radius:6px;}"
                "QFrame#evidenceSideB {background:%(base)s; border:1px solid %(divider)s;"
                " border-left:3px solid %(side_b)s; border-radius:6px;}"
                "QFrame#evidenceSideA QLabel#evidenceCaption {color:%(side_a)s;}"
                "QFrame#evidenceSideB QLabel#evidenceCaption {color:%(side_b)s;}" % v
            )
        for idx, (caption, residue, names) in enumerate(self.labels):
            _set_label_palette(caption, v["side_a" if idx == 0 else "side_b"])
            _set_label_palette(residue, v["text"])
            _set_label_palette(names, v["muted"])

    def show_row(self, result, row):
        for side, labels in zip(("a", "b"), self.labels):
            role = ""
            if row["type"] == "hbond" and row.get("donor_side"):
                role = "供体" if row["donor_side"] == side.upper() else "受体"
            elif row["type"] == "halogen_bond" and row.get("donor_side"):
                role = "卤素供体" if row["donor_side"] == side.upper() else "卤键受体"
            elif row["type"] == "metal_coordination":
                metal_side = row.get("donor_side") or (row.get("geometry") or {}).get("metal_side")
                if metal_side:
                    role = "金属中心" if metal_side == side.upper() else "配位原子"
            elif row["type"] in ("pi_stacking", "cation_pi"):
                role = "阳离子" if row.get("cation_side") == side.upper() else "芳香环"
            members = [result["atoms"][i] for i in row[side + "_ids"]]
            first = members[0]
            caption, residue, names = labels
            _set_tr_prop(caption, "text", "目标 " + side.upper() + (" · " + role if role else ""), caption.setText)
            chain = " · " + first["chain"] + " 链" if first["chain"] else ""
            _set_tr_prop(residue, "text", "{}{}{}".format(first["resn"], first["resi"], chain), residue.setText)
            names.setText(" / ".join(atom["name"] for atom in members))
            for label in labels:
                label.setToolTip(row[side + "_residue"])


class _SaltColumns(QtWidgets.QWidget):
    """A distance line followed by the two participating charge groups."""

    def __init__(self):
        super().__init__()
        self.setObjectName("evidenceSaltGrid")
        self.setAttribute(QtCore.Qt.WA_StyledBackground, True)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(10)
        self.columns = []
        role_names = (
            ("saltResidue", "saltMuted", "saltMuted"),
            ("saltMuted", "saltDistance", "saltMuted"),
            ("saltResidue", "saltMuted", "saltMuted"),
        )
        for col_idx in range(3):
            labels = []
            for row_idx in range(3):
                label = QtWidgets.QLabel()
                label.setObjectName(role_names[col_idx][row_idx])
                label.setTextFormat(QtCore.Qt.PlainText)
                label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
                label.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
                label.setWordWrap(True)
                label.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
                labels.append(label)
            self.columns.append(labels)
        measurement = QtWidgets.QHBoxLayout()
        measurement.setSpacing(8)
        caption, distance, threshold = self.columns[1]
        for label in (caption, distance, threshold):
            label.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Preferred)
        measurement.addWidget(distance)
        measurement.addWidget(caption)
        measurement.addWidget(threshold, 1)
        layout.addLayout(measurement)
        participant_widgets = []
        for index in (0, 2):
            widget = QtWidgets.QWidget()
            column = QtWidgets.QVBoxLayout(widget)
            column.setContentsMargins(0, 0, 0, 0)
            column.setSpacing(4)
            for label in self.columns[index]:
                column.addWidget(label)
            column.addStretch(1)
            participant_widgets.append(widget)
        self.participants = _ResponsiveColumns(participant_widgets)
        layout.addWidget(self.participants)

    def set_theme(self, theme):
        colors = theme.values
        for index, column in enumerate(self.columns):
            inks = ("muted", "text", "muted") if index == 1 else ("text", "muted", "muted")
            for label, ink in zip(column, inks):
                _set_label_palette(label, colors[ink])

    def show_row(self, result, row):
        atoms = result["atoms"]
        for index, side in ((0, "a"), (2, "b")):
            ids = row[side + "_ids"]
            members = [atoms[i] for i in ids]
            first = members[0]
            chain = first["chain"] + " 链" if first["chain"] else "目标 " + side.upper()
            residue, group, names = self.columns[index]
            _set_tr_prop(residue, "text", "{}{} · {}".format(first["resn"], first["resi"], chain), residue.setText)
            _set_tr_prop(residue, "tip", "目标 {} · {}".format(side.upper(), row[side + "_residue"]), residue.setToolTip)
            _set_tr_prop(group, "text", _salt_group(members, row[side + "_charge_sign"]), group.setText)
            names.setText(" / ".join(atom["name"] for atom in members))
        caption, distance, threshold = self.columns[1]
        _set_tr_prop(caption, "text", "中心距", caption.setText)
        _set_tr_prop(distance, "text", _number(row["distance"]), distance.setText)
        _set_tr_prop(threshold, "text", "判据 ≤ " + _number(result["parameters"]["salt_distance"]), threshold.setText)


class EvidencePanel(QtWidgets.QWidget):
    """Inspect existing result indices. Emits row_changed on user navigation."""

    row_changed = QtCore.Signal(int)
    layout_changed = QtCore.Signal()

    def __init__(self, parent=None, compact=False, theme=None):
        super().__init__(parent)
        self.compact = bool(compact)
        self._result = None
        self._indices = []
        self.current_index = None
        self._text = ""
        self.setObjectName("evidencePanel")
        self.setProperty("compact", self.compact)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.placeholder = QtWidgets.QLabel()
        self.placeholder.setObjectName("evidenceCaption")
        self.placeholder.setWordWrap(True)
        self.placeholder.setMargin(10)
        self.placeholder.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop)
        _set_tr_prop(self.placeholder, "text", "选择一条接触，查看测量值和参与原子。", self.placeholder.setText)
        layout.addWidget(self.placeholder)
        self.scroll = QtWidgets.QScrollArea()
        self.scroll.setObjectName("evidenceScroll")
        self.scroll.setWidgetResizable(True)
        self.scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.scroll.viewport().setObjectName("evidenceViewport")
        self.scroll.viewport().setAutoFillBackground(False)
        layout.addWidget(self.scroll)
        body = QtWidgets.QWidget()
        body.setObjectName("evidenceBody")
        body.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        box = QtWidgets.QVBoxLayout(body)
        if self.compact:
            box.setContentsMargins(0, 4, 0, 4)
        else:
            box.setContentsMargins(8, 8, 8, 8)
        box.setSpacing(8)
        top = self.heading_layout = QtWidgets.QHBoxLayout()
        self.title = QtWidgets.QLabel()
        self.title.setObjectName("evidenceTitle")
        self.title.setTextFormat(QtCore.Qt.PlainText)
        self.title.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.title.setWordWrap(True)
        self.title.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        top.addWidget(self.title, 1)
        self.copy = QtWidgets.QToolButton()
        _set_tr_prop(self.copy, "text", "复制", self.copy.setText)
        _set_tr_prop(self.copy, "tip", "复制当前记录的完整证据", self.copy.setToolTip)
        self.copy.clicked.connect(self._copy)
        top.addWidget(self.copy)
        box.addLayout(top)
        self.kind = QtWidgets.QLabel()
        self.kind.setObjectName("evidenceKind")
        box.addWidget(self.kind)
        self.choices = QtWidgets.QComboBox()
        _set_tr_prop(self.choices, "acc", "此残基对的相互作用记录", self.choices.setAccessibleName)
        self.choices.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.choices.activated[int].connect(self._choose)
        box.addWidget(self.choices)
        self.salt_card = _SaltColumns() if self.compact else None
        if self.salt_card is not None:
            box.addWidget(self.salt_card)
            self.salt_card.hide()
            self.salt_card.participants.layout_changed.connect(self.layout_changed)
        metric_layout = QtWidgets.QHBoxLayout()
        self.metric_cells = []
        for metric in range(3):
            cell = QtWidgets.QWidget()
            column = QtWidgets.QVBoxLayout(cell)
            column.setContentsMargins(0, 4, 0, 4)
            column.setSpacing(4)
            value, caption = QtWidgets.QLabel(), QtWidgets.QLabel()
            value.setObjectName("evidenceValue")
            value.setProperty("primaryMetric", self.compact and metric == 0)
            caption.setObjectName("evidenceCaption")
            for label in (value, caption):
                label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
                column.addWidget(label)
            if self.compact:
                value.setFixedHeight(28)
                value.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
                caption.setWordWrap(True)
                caption.setMinimumHeight(18)
            metric_layout.addWidget(cell, 1)
            self.metric_cells.append((cell, caption, value))
        box.addLayout(metric_layout)
        self.endpoints = _Endpoints() if self.compact else None
        if self.endpoints is not None:
            box.addWidget(self.endpoints)
            self.endpoints.layout_changed.connect(self.layout_changed)
        self.diagram = _GeometryView()
        box.addWidget(self.diagram)
        self.details = QtWidgets.QLabel()
        self.details.setWordWrap(True)
        self.details.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.details.setTextFormat(QtCore.Qt.RichText)
        self.details.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse | QtCore.Qt.TextSelectableByKeyboard)
        self.details_layout = QtWidgets.QHBoxLayout()
        self.details_layout.addWidget(self.details, 1)
        box.addLayout(self.details_layout)
        box.addStretch(1)
        self.scroll.setWidget(body)
        self.clear()
        self.set_theme(theme or PluginTheme(host_background()))
        language_bus().changed.connect(self._on_language_changed, owner=self)

    def _on_language_changed(self, _lang):
        self.diagram.update()
        if self._result is not None and self.current_index is not None:
            self.show_rows(self._result, self._indices, self.current_index)

    def set_theme(self, theme):
        self.theme = theme
        self.diagram.colors = theme.values
        self.setPalette(theme.palette(self.palette()))
        self.setAutoFillBackground(False)
        self.scroll.setAutoFillBackground(False)
        self.scroll.viewport().setAutoFillBackground(False)
        self.scroll.widget().setAutoFillBackground(False)
        # Rely on root PANEL_STYLE when hosted in Inspector/Dialog (0 setStyleSheet calls).
        if not _inherits_root_qss(self):
            self.setStyleSheet(EVIDENCE_STYLE.substitute(theme.values))
        for label in self.findChildren(QtWidgets.QLabel):
            muted = label.objectName() in {"evidenceKind", "evidenceCaption", "evidenceAtoms", "saltMuted"}
            _set_label_palette(label, theme.values["muted" if muted else "text"])
        if self.salt_card is not None:
            self.salt_card.set_theme(theme)
        if self.endpoints is not None:
            self.endpoints.set_theme(theme)
        if self.current_index is not None:
            scroll = self.scroll.verticalScrollBar()
            position = scroll.value()
            self._render()
            scroll.setValue(position)

    def toPlainText(self):
        return self._text

    def _copy(self):
        QtWidgets.QApplication.clipboard().setText(self._text)

    def clear(self):
        self._result, self._indices, self.current_index, self._text = None, [], None, ""
        self.diagram.row = None
        self.choices.clear()
        self.title.clear()
        self.details.clear()
        self.scroll.hide()
        self.placeholder.show()

    def show_rows(self, result, indices, current_index=None):
        indices = list(indices)
        if not indices:
            self.clear()
            return
        self._result, self._indices = result, indices
        self.current_index = current_index if current_index in indices else indices[0]
        self.choices.clear()
        if len(indices) > 1:
            for index in indices:
                row = result["interactions"][index]
                a, b = (result["atoms"][row[side][0]]["name"] for side in ("a_ids", "b_ids"))
                raw_choice = "{}　{} ↔ {}　{}".format(_kind(row), a, b, _number(row["distance"]))
                self.choices.addItem(tr(raw_choice))
                idx = self.choices.count() - 1
                self.choices.setProperty("_ii_src_cb_{}".format(idx), raw_choice)
                self.choices.setProperty("_ii_last_cb_{}".format(idx), self.choices.itemText(idx))
            self.choices.setCurrentIndex(indices.index(self.current_index))
        self.choices.setVisible(len(indices) > 1)
        self.placeholder.hide()
        self.scroll.show()
        self._render()

    def _choose(self, position):
        self.current_index = self._indices[position]
        self._render()
        self.row_changed.emit(self.current_index)

    def _render(self):
        record = self._result
        row = record["interactions"][self.current_index]
        a, b = (record["atoms"][row[s][0]] for s in ("a_ids", "b_ids"))
        title = "{}  ↔  {}".format(_short_residue(a), _short_residue(b))
        compact_salt = self.compact and row["type"] == "salt_bridge"
        self.title.setText(title)
        self.title.setVisible(not self.compact)
        target = self.details_layout if self.compact else self.heading_layout
        if target.indexOf(self.copy) < 0:
            target.addWidget(self.copy)
        _set_tr_prop(self.kind, "text", _kind(row), self.kind.setText)
        self.kind.setVisible(not self.compact)
        measures = _measurements(row)
        if self.salt_card is not None:
            self.salt_card.setVisible(compact_salt)
            if compact_salt:
                self.salt_card.show_row(record, row)
        shown = [] if compact_salt else measures
        for i, (cell, caption, value) in enumerate(self.metric_cells):
            cell.setVisible(i < len(shown))
            if i < len(shown):
                name, number = shown[i]
                _set_tr_prop(caption, "text", name, caption.setText)
                _set_tr_prop(value, "text", number, value.setText)
                missing = number == "未测"
                reason = ("当前记录未提供可用的 {} 测量值。".format(name) +
                          (row.get("notes") or "请在完整证据中核对输入坐标与键连接。")) if missing else ""
                _set_tr_prop(caption, "tip", reason, caption.setToolTip)
                _set_tr_prop(value, "tip", reason, value.setToolTip)
                value.setAccessibleDescription(tr(reason))
                if value.property("missingMetric") != missing:
                    value.setProperty("missingMetric", missing)
                    value.style().unpolish(value)
                    value.style().polish(value)
                _set_label_palette(value, self.theme.values["muted" if self.compact and missing else "text"])
        if self.endpoints is not None:
            self.endpoints.setVisible(not compact_salt)
            if not compact_salt:
                self.endpoints.show_row(record, row)
        self.diagram.row = row
        self.diagram.setVisible(not self.compact and row["type"] in {"pi_stacking", "cation_pi", "water_bridge"})
        self.diagram.update()
        nearest = None
        if row["type"] == "salt_bridge" and row["atom_pairs"]:
            a_id, b_id, distance = min(row["atom_pairs"], key=lambda pair: pair[2])
            nearest = ("最近原子对", "{} ↔ {}　{}".format(record["atoms"][a_id]["name"],
                                                     record["atoms"][b_id]["name"], _number(distance)))
        sections = _details(record, row, nearest)
        paragraphs = []
        if compact_salt:
            if nearest:
                colors = self.theme.values
                paragraphs.append('<table width="100%" cellspacing="0"><tr><td>'
                                  '<span style="color:{}; font-size:12px">{}</span>　{} ↔ {}</td>'
                                  '<td align="right">{}</td></tr></table>'.format(
                                      colors["muted"], escape(tr("最近原子")),
                                      escape(record["atoms"][a_id]["name"]),
                                      escape(record["atoms"][b_id]["name"]),
                                      escape(tr(_number(distance)))))
        else:
            colors = self.theme.values
            is_candidate = row.get("status") == "candidate"
            badge_ink = colors["warn"] if is_candidate else colors["ok"]
            badge_text = tr("候选 · 建议结合加氢/几何复核" if is_candidate else "符合几何判据 ✓")
            paragraphs.append(
                '<p style="margin:2px 0 8px"><span style="color:{}; font-size:12px; font-weight:600">{}</span></p>'.format(
                    badge_ink, escape(badge_text)))
            visible_sections = _compact_details(record, row)[2:] if self.compact else sections
            for name, val in visible_sections:
                content = escape(tr(val)).replace("\n", "<br>")
                paragraphs.append('<p style="margin:4px 0 8px"><span style="color:{}; font-size:12px">{}</span><br>{}</p>'.format(
                    colors["muted"], escape(tr(name)), content))
        rendered_html = "".join(paragraphs)
        self.details.setProperty("_ii_src_text", rendered_html)
        self.details.setProperty("_ii_last_text", rendered_html)
        self.details.setText(rendered_html)
        self._text = _evidence_text(record, row, measures, sections)
        self.scroll.verticalScrollBar().setValue(0)
        if self.compact:
            self.layout_changed.emit()
