"""Type filters with a flat strip or a menu-only presentation."""

from collections import Counter
from string import Template

from .qt_compat import QtCore, QtGui, QtWidgets

from .i18n import is_default_language, retranslate_widget_tree, tr
from .theme import PluginTheme


_SHORT_NAMES = {
    "hbond": "氢键", "hydrophobic": "疏水", "salt_bridge": "盐桥",
    "water_bridge": "水桥", "pi_stacking": "π–π", "cation_pi": "阳离子–π",
    "halogen_bond": "卤键", "metal_coordination": "金属配位",
}

_STYLE = Template("""
QPushButton#iiKind, QPushButton#iiKindAll, QToolButton#iiKindMore {
    border:1px solid $divider; border-radius:11px; background:$surface;
    color:$text; padding:2px 8px; min-height:20px;
    font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    font-size:11.5px; font-weight:500;
}
QPushButton#iiMenuKind, QPushButton#iiEvidenceFilter, QToolButton#iiScope {
    border:0; border-radius:4px; background:transparent;
    color:$text; padding:4px;
    font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    font-size:13px; font-weight:400;
}
QPushButton#iiKind:hover, QPushButton#iiKindAll:hover, QToolButton#iiKindMore:hover {
    background:$hover; border-color:$border_strong;
}
QPushButton#iiMenuKind:hover, QPushButton#iiEvidenceFilter:hover, QToolButton#iiScope:hover {
    background:$hover;
}
QToolButton#iiKindMore {
    border:1px dashed $border; border-radius:11px; color:$muted; background:$surface; padding:2px 7px;
}
QToolButton#iiKindMore:hover {
    background:$hover; color:$text; border-color:$border_strong;
}
QToolButton#iiKindMore::menu-indicator {image:none; width:0; height:0;}
QPushButton#iiKind[excluded="true"] {
    background:transparent; border-color:$divider; color:$muted;
}
QPushButton#iiMenuKind[excluded="true"] {
    color:$muted;
}
QPushButton#iiKindAll:checked {
    background:$accent_bg; border-color:$accent_border; color:$text; font-weight:600;
}
QPushButton#iiEvidenceFilter:checked {
    background:$selected; color:$select_ink; font-weight:600;
}
QPushButton#iiEvidenceFilter, QToolButton#iiScope {
    font-size:12px;
}
QWidget#iiTypeMenu {background:transparent; color:$text;}
QLabel#iiTypeMenuHeading {color:$muted; padding:4px 4px 8px; font-size:12px; font-weight:600;}
QWidget#iiTypeMenu QPushButton#iiKindAll {text-align:left; padding:5px 8px; border-radius:5px; border:0; background:transparent;}
QWidget#iiTypeMenu QPushButton#iiKindAll:checked {background:$selected; color:$select_ink;}
""")


def _dot(color):
    pixmap = QtGui.QPixmap(14, 14)
    pixmap.fill(QtCore.Qt.transparent)
    painter = QtGui.QPainter(pixmap)
    painter.setRenderHint(QtGui.QPainter.Antialiasing)
    painter.setPen(QtCore.Qt.NoPen)
    painter.setBrush(QtGui.QColor(color))
    painter.drawEllipse(2, 2, 10, 10)
    painter.end()
    pixmap.setDevicePixelRatio(2)
    return QtGui.QIcon(pixmap)


class CompactCards(QtWidgets.QWidget):
    _order = ("hbond", "hydrophobic", "salt_bridge", "water_bridge", "pi_stacking",
              "cation_pi", "halogen_bond", "metal_coordination")

    def __init__(self, kinds, on_type, on_evidence, on_scope, parent=None, on_all=None,
                 popup_only=False):
        super().__init__(parent)
        self.popup_only = bool(popup_only)
        self.kinds = kinds
        self.on_type, self.on_evidence, self.on_all = on_type, on_evidence, on_all
        self.filters, self.menu_filters = {}, {}
        self.evidence_buttons, self.scope_buttons = {}, {}
        self._primary = []
        self._rows = []
        self._pattern = ()
        self._evidence_filter = None
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.stack = QtWidgets.QVBoxLayout(self)
        self.stack.setContentsMargins(0, 0, 0, 0)
        self.stack.setSpacing(3)
        self.stack.setSizeConstraint(QtWidgets.QLayout.SetNoConstraint)
        self.all_button = QtWidgets.QPushButton("全部", self)
        self.all_button.setObjectName("iiKindAll")
        self.all_button.setCheckable(True)
        self.all_button.setToolTip("恢复全部类型，并清除符合判据或候选的证据筛选。")
        self.all_button.clicked.connect(self._show_all)
        self.more = QtWidgets.QToolButton(self)
        self.more.setObjectName("iiKindMore")
        self.more.setText("更多")
        self.more.setAccessibleName("更多类型、证据筛选和判定范围")
        self.more.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        # A second, external tool button may present this menu. Keep ownership
        # with the cards so moving the trigger never changes its lifetime.
        self.menu = QtWidgets.QMenu(self)
        self.menu.setAttribute(QtCore.Qt.WA_TranslucentBackground, False)
        self.menu.setAttribute(QtCore.Qt.WA_NoSystemBackground, False)
        self.menu.setAttribute(QtCore.Qt.WA_StyledBackground, True)
        self.menu.setAutoFillBackground(True)
        self.more.setMenu(self.menu)
        body = self.menu_body = QtWidgets.QWidget()
        body.setObjectName("iiTypeMenu")
        contents = QtWidgets.QVBoxLayout(body)
        contents.setContentsMargins(8, 8, 8, 8)
        contents.setSpacing(4)
        heading = QtWidgets.QLabel("显示类型与证据")
        heading.setObjectName("iiTypeMenuHeading")
        contents.addWidget(heading)
        self.menu_all_button = None
        if self.popup_only:
            self.all_button.setMinimumHeight(30)
            contents.addWidget(self.all_button)
        else:
            self.menu_all_button = QtWidgets.QPushButton("恢复全部类型", body)
            self.menu_all_button.setObjectName("iiKindAll")
            self.menu_all_button.setMinimumHeight(28)
            self.menu_all_button.setToolTip("恢复全部类型，并清除符合判据或候选的证据筛选。")
            self.menu_all_button.clicked.connect(self._show_all)
            contents.addWidget(self.menu_all_button)
        for kind in self._order:
            label, color = kinds[kind]
            icon = _dot(color)
            button = QtWidgets.QPushButton(label, self)
            button.setObjectName("iiKind")
            button.setCheckable(True)
            button.setChecked(True)
            button.setIcon(icon)
            button.setIconSize(QtCore.QSize(7, 7))
            button.toggled.connect(lambda visible, k=kind: self._type_changed(k, visible))
            self.filters[kind] = button
            row = QtWidgets.QHBoxLayout()
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(5)
            mirror = QtWidgets.QPushButton(label)
            mirror.setObjectName("iiMenuKind")
            mirror.setCheckable(True)
            mirror.setChecked(True)
            mirror.setIcon(icon)
            mirror.setIconSize(QtCore.QSize(7, 7))
            mirror.setMinimumHeight(36)
            mirror.toggled.connect(button.setChecked)
            row.addWidget(mirror, 1)
            self.menu_filters[kind] = mirror
            if kind in ("hbond", "water_bridge"):
                for status in ("matched", "candidate"):
                    badge = QtWidgets.QPushButton()
                    badge.setObjectName("iiEvidenceFilter")
                    badge.setCheckable(True)
                    badge.clicked.connect(lambda checked=False, k=kind, s=status: self._choose_evidence(k, s))
                    row.addWidget(badge)
                    self.evidence_buttons[kind, status] = badge
            scope = QtWidgets.QToolButton()
            scope.setObjectName("iiScope")
            scope.clicked.connect(lambda checked=False, k=kind: self._choose_scope(k, on_scope))
            row.addWidget(scope)
            self.scope_buttons[kind] = scope
            contents.addLayout(row)
        menu_body = QtWidgets.QWidgetAction(self.menu)
        menu_body.setDefaultWidget(body)
        self.menu.addAction(menu_body)
        self.set_theme(PluginTheme(self.palette().window().color().name()))
        self.show_result(None)

    def _chip_style(self, kind):
        if self._theme is None:
            return ""
        ink, bg, border = self._theme.category_tint(self.kinds[kind][1])
        v = self._theme.values
        return (
            "QPushButton#iiKind {border:1px solid %s; border-radius:11px; background:%s; color:%s; "
            "padding:2px 8px; min-height:20px; font-family:\"Segoe UI Variable\",\"Segoe UI\",\"Microsoft YaHei UI\",sans-serif; "
            "font-size:11.5px; font-weight:500;}"
            "QPushButton#iiKind:hover {background:%s; border-color:%s;}"
            "QPushButton#iiKind[excluded=\"true\"] {background:transparent; border:1px solid %s; color:%s;}"
            % (border, bg, ink, v["hover"], ink, v["divider"], v["muted"])
        )

    def set_theme(self, theme):
        self._theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.menu.setPalette(theme.palette(self.menu.palette()))
        self.menu_body.setPalette(theme.palette(self.menu_body.palette()))
        sheet = _STYLE.substitute(theme.values)
        if self.popup_only:
            sheet += "\nQWidget#iiTypeMenu QPushButton#iiMenuKind {text-align:left; padding:4px 6px;}"
        else:
            sheet += "\nQWidget#iiTypeMenu QPushButton#iiMenuKind {text-align:left; padding:4px 6px;}"
        self.setStyleSheet(sheet)
        self.menu.setStyleSheet(sheet + "\nQMenu {background:%s; color:%s; border:1px solid %s; border-radius:0; padding:8px;}" %
                               (theme.values["surface"], theme.values["text"], theme.values["border"]))
        for kind in self._order:
            dot_icon = _dot(theme.category(self.kinds[kind][1]))
            self.filters[kind].setIcon(dot_icon)
            self.menu_filters[kind].setIcon(dot_icon)
            self.filters[kind].setStyleSheet(self._chip_style(kind))
            self.filters[kind].setPalette(theme.palette(self.filters[kind].palette()))
            self.filters[kind].style().unpolish(self.filters[kind])
            self.filters[kind].style().polish(self.filters[kind])
            self.filters[kind].update()
        controls = ([self.all_button, self.more]
                    + ([self.menu_all_button] if self.menu_all_button is not None else [])
                    + list(self.menu_filters.values()) + list(self.evidence_buttons.values())
                    + list(self.scope_buttons.values()))
        for control in controls:
            control.setStyleSheet(sheet)
            control.setPalette(theme.palette(control.palette()))
            control.style().unpolish(control)
            control.style().polish(control)
            control.update()
        self._align_popup_columns()
        self._reflow()

    def _align_popup_columns(self):
        if not self.popup_only:
            return
        badges = list(self.evidence_buttons.values())
        width = max((button.fontMetrics().horizontalAdvance(button.text()) + 10
                     for button in badges), default=40)
        for button in badges:
            button.setFixedWidth(max(40, width))
        scope_w = max(
            [button.fontMetrics().horizontalAdvance(tr("未评估")) + 8]
            + [button.fontMetrics().horizontalAdvance(button.text()) + 8 for button in self.scope_buttons.values() if button.text()]
        )
        for button in self.scope_buttons.values():
            policy = button.sizePolicy()
            policy.setRetainSizeWhenHidden(True)
            button.setSizePolicy(policy)
            button.setFixedWidth(scope_w)

    def _type_changed(self, kind, visible):
        mirror = self.menu_filters[kind]
        with QtCore.QSignalBlocker(mirror):
            mirror.setChecked(visible)
        self._mark_excluded(kind, visible)
        self._update_all()
        self.on_type(kind, visible)

    def _mark_excluded(self, kind, visible):
        excluded = not visible
        for button in (self.filters[kind], self.menu_filters[kind]):
            if button.property("excluded") == excluded and button.font().strikeOut() == excluded:
                continue
            button.ensurePolished()
            button.setProperty("excluded", excluded)
            font = button.font()
            font.setStrikeOut(excluded)
            button.setFont(font)
            button.style().unpolish(button)
            button.style().polish(button)
            button.update()

    def _choose_evidence(self, kind, status):
        self.menu.close()
        self.on_evidence(kind, status)

    def _choose_scope(self, kind, callback):
        self.menu.close()
        callback(kind)

    def _show_all(self):
        if self.on_all is not None:
            self.on_all()
            return
        if self._evidence_filter is not None:
            self.on_evidence(*self._evidence_filter)
        self._evidence_filter = None
        for badge in self.evidence_buttons.values():
            badge.setChecked(False)
        for button in self.filters.values():
            button.setChecked(True)
        self._update_all()

    def _update_all(self):
        self.all_button.setChecked(self._evidence_filter is None and all(button.isChecked() for button in self.filters.values()))

    def show_result(self, result, evidence_filter=None):
        self._evidence_filter = evidence_filter
        counts = Counter((r["type"], r["status"]) for r in result["interactions"]) if result else Counter()
        scopes = result.get("applicability", {}) if result else {}
        totals = {kind: counts[kind, "matched"] + counts[kind, "candidate"] for kind in self._order}
        self._primary = [kind for kind in self._order if totals[kind] > 0][:3] if result else list(self._order[:3])
        hidden_count = len(self._order) - len(self._primary)
        self.more.setText("+{}".format(hidden_count) if hidden_count > 0 else "更多")
        self.all_button.setText("全部 {}".format(sum(totals.values())) if result else "全部")
        self.setEnabled(result is not None)
        for kind, button in self.filters.items():
            label = self.kinds[kind][0]
            scope = scopes.get(kind, {})
            status = scope.get("status", "available")
            reasons = [item["message"] for item in scope.get("reasons", [])]
            matched, candidate = counts[kind, "matched"], counts[kind, "candidate"]
            show_counts = result is not None and status != "unavailable"
            button.setText("{} {}".format(_SHORT_NAMES[kind], totals[kind]) if show_counts else _SHORT_NAMES[kind])
            summary = label
            if result is not None:
                summary += (" · 符合判据 {} 条，候选 {} 条".format(matched, candidate) if show_counts else " · 未评估")
            tip = "\n".join([summary, "点击显示或隐藏这类接触和三维标注。"] + reasons)
            button.setAccessibleName("显示或隐藏" + summary)
            button.setToolTip(tip)
            mirror = self.menu_filters[kind]
            with QtCore.QSignalBlocker(mirror):
                mirror.setChecked(button.isChecked())
            mirror.setText("{} {}".format(label, totals[kind]) if show_counts else label + (" · 未评估" if result else ""))
            mirror.setAccessibleName(button.accessibleName())
            mirror.setToolTip(tip)
            self._mark_excluded(kind, button.isChecked())
            scope_button = self.scope_buttons[kind]
            caption = {"unavailable": "未评估", "limited": "受限"}.get(status, "说明")
            scope_button.setText(caption)
            scope_button.setAccessibleName(label + " · " + caption + "，查看原因")
            scope_button.setToolTip("\n".join([label + " · " + caption] + reasons))
            scope_button.setVisible(bool(reasons))
            for state, caption, number in (("matched", "符合", matched), ("candidate", "候选", candidate)):
                badge = self.evidence_buttons.get((kind, state))
                if badge is not None:
                    badge.setVisible(show_counts)
                    badge.setChecked(evidence_filter == (kind, state))
                    badge.setText("{} {}".format(caption, number))
                    description = "{} · {} {} 条".format(label, "符合判据" if state == "matched" else caption, number)
                    badge.setAccessibleName(description)
                    badge.setToolTip(description + "\n单击只看这些记录，再次单击恢复原筛选。")
        self._update_all()
        if not is_default_language():
            retranslate_widget_tree(self)
        else:
            self._align_popup_columns()
            self._reflow()

    def _reflow(self):
        if self.popup_only:
            # These remain the authoritative state controls. They must stay
            # hidden even after a result, theme, width or parent changes.
            self.more.hide()
            for button in self.filters.values():
                button.hide()
            self.updateGeometry()
            return
        widgets = [self.all_button] + [self.filters[kind] for kind in self._primary] + [self.more]
        for button in widgets:
            button.ensurePolished()
            extra = 14 if not button.icon().isNull() else 0
            button.setFixedWidth(button.fontMetrics().horizontalAdvance(button.text()) + extra + 18)
        rows, row, width = [], [], 0
        budget = max(180, self.width())
        for button in widgets:
            needed = button.width() + (5 if row else 0)
            if row and width + needed > budget:
                rows.append(row)
                row, width = [], 0
            row.append(button)
            width += button.width() + (5 if len(row) > 1 else 0)
        rows.append(row)
        pattern = tuple(tuple(id(button) for button in row) for row in rows)
        if pattern == self._pattern:
            return
        self._pattern = pattern
        for existing in self._rows:
            while existing.count():
                existing.takeAt(0)
            self.stack.removeItem(existing)
            existing.deleteLater()
        for kind, button in self.filters.items():
            button.setVisible(kind in self._primary)
        self._rows = []
        for buttons in rows:
            layout = QtWidgets.QHBoxLayout()
            layout.setContentsMargins(0, 0, 0, 0)
            layout.setSpacing(5)
            for button in buttons:
                layout.addWidget(button)
            layout.addStretch()
            self.stack.addLayout(layout)
            self._rows.append(layout)
        self.updateGeometry()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._reflow()

    def showEvent(self, event):
        super().showEvent(event)
        self._reflow()
