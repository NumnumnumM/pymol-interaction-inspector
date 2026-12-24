"""Type filters with a dynamic single-row strip or a menu-only presentation."""

from collections import Counter

from .dialog_kit import make_menu, prepare_menu
from .i18n import get_language, tr
from .qt_compat import QtCore, QtGui, QtWidgets
from .theme import PANEL_STYLE, PluginTheme


_SHORT_NAMES = {
    "hbond": "氢键", "hydrophobic": "疏水", "salt_bridge": "盐桥",
    "water_bridge": "水桥", "pi_stacking": "π–π", "cation_pi": "阳离子–π",
    "halogen_bond": "卤键", "metal_coordination": "金属配位",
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
                 popup_only=False, theme=None):
        super().__init__(parent)
        self.popup_only = bool(popup_only)
        self.kinds = kinds
        self.on_type, self.on_evidence, self.on_all = on_type, on_evidence, on_all
        self.filters, self.menu_filters = {}, {}
        self.evidence_buttons, self.scope_buttons = {}, {}
        self._active_kinds = list(self._order[:3])
        self._primary = []
        self._pattern = None
        self._evidence_filter = None
        self._theme = None
        self._last_result_token = None
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)

        self.row_layout = QtWidgets.QHBoxLayout(self)
        self.row_layout.setContentsMargins(0, 0, 0, 0)
        self.row_layout.setSpacing(5)
        self.row_layout.setSizeConstraint(QtWidgets.QLayout.SetNoConstraint)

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
        self.menu = make_menu(self, theme)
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
            self.menu_all_button.setToolTip("恢复全部类型，并清除符合判据或候选的证据筛选。")
            self.menu_all_button.clicked.connect(self._show_all)
            contents.addWidget(self.menu_all_button)
            self.row_layout.addWidget(self.all_button)

        for kind in self._order:
            label, color = kinds[kind]
            icon = _dot(color)
            button = QtWidgets.QPushButton(label, self)
            button.setObjectName("iiKind")
            button.setProperty("kind", kind)
            button.setCheckable(True)
            button.setChecked(True)
            button.setIcon(icon)
            button.setIconSize(QtCore.QSize(7, 7))
            button.toggled.connect(lambda visible, k=kind: self._type_changed(k, visible))
            self.filters[kind] = button
            if not self.popup_only:
                self.row_layout.addWidget(button)
            row = QtWidgets.QHBoxLayout()
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(5)
            mirror = QtWidgets.QPushButton(label)
            mirror.setObjectName("iiMenuKind")
            mirror.setCheckable(True)
            mirror.setChecked(True)
            mirror.setIcon(icon)
            mirror.setIconSize(QtCore.QSize(7, 7))
            mirror.setMinimumHeight(30)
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

        if not self.popup_only:
            self.row_layout.addWidget(self.more)
            self.row_layout.addStretch(1)
        menu_body = QtWidgets.QWidgetAction(self.menu)
        menu_body.setDefaultWidget(body)
        self.menu.addAction(menu_body)
        self.set_theme(theme or PluginTheme(self.palette().window().color().name()))
        self.show_result(None)

    def set_theme(self, theme):
        self._theme = theme
        pal = theme.palette(self.palette())
        self.setPalette(pal)
        prepare_menu(self.menu, theme)
        self.menu_body.setPalette(theme.palette(self.menu_body.palette()))
        # Zero per-widget setStyleSheet calls when hosted inside Inspector/Dialog;
        # standalone instances apply the unified root PANEL_STYLE once.
        if not _inherits_root_qss(self):
            sheet = PANEL_STYLE.substitute(theme.values)
            self.setStyleSheet(sheet)
            self.menu.setStyleSheet(sheet)
        for kind in self._order:
            dot_icon = _dot(theme.category(self.kinds[kind][1]))
            self.filters[kind].setIcon(dot_icon)
            self.menu_filters[kind].setIcon(dot_icon)
            self.filters[kind].update()
        self._align_popup_columns()
        self._pattern = None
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
            + [button.fontMetrics().horizontalAdvance(button.text()) + 8
               for button in self.scope_buttons.values() if button.text()]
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
        self.all_button.setChecked(
            self._evidence_filter is None and all(button.isChecked() for button in self.filters.values())
        )

    def show_result(self, result, evidence_filter=None):
        lang = get_language()
        checked_state = tuple(self.filters[k].isChecked() for k in self._order)
        token = (
            id(result) if result is not None else None,
            len(result["interactions"]) if result is not None else 0,
            evidence_filter,
            lang,
            checked_state,
        )
        if token == self._last_result_token:
            return
        self._last_result_token = token
        self._evidence_filter = evidence_filter
        counts = Counter((r["type"], r["status"]) for r in result["interactions"]) if result else Counter()
        scopes = result.get("applicability", {}) if result else {}
        totals = {kind: counts[kind, "matched"] + counts[kind, "candidate"] for kind in self._order}
        self._active_kinds = (
            [kind for kind in self._order if totals[kind] > 0]
            if result else list(self._order[:3])
        )
        all_zh = "全部 {}".format(sum(totals.values())) if result else "全部"
        _set_tr_prop(self.all_button, "text", all_zh, self.all_button.setText)
        self.setEnabled(result is not None)
        for kind, button in self.filters.items():
            label = self.kinds[kind][0]
            scope = scopes.get(kind, {})
            status = scope.get("status", "available")
            reasons = [item["message"] for item in scope.get("reasons", [])]
            matched, candidate = counts[kind, "matched"], counts[kind, "candidate"]
            show_counts = result is not None and status != "unavailable"
            chip_zh = "{} {}".format(_SHORT_NAMES[kind], totals[kind]) if show_counts else _SHORT_NAMES[kind]
            _set_tr_prop(button, "text", chip_zh, button.setText)
            summary = label
            if result is not None:
                summary += (" · 符合判据 {} 条，候选 {} 条".format(matched, candidate) if show_counts else " · 未评估")
            tip = "\n".join([summary, "点击显示或隐藏这类接触和三维标注。"] + reasons)
            _set_tr_prop(button, "acc", "显示或隐藏" + summary, button.setAccessibleName)
            _set_tr_prop(button, "tip", tip, button.setToolTip)
            mirror = self.menu_filters[kind]
            with QtCore.QSignalBlocker(mirror):
                mirror.setChecked(button.isChecked())
            mirror_zh = "{} {}".format(label, totals[kind]) if show_counts else label + (" · 未评估" if result else "")
            _set_tr_prop(mirror, "text", mirror_zh, mirror.setText)
            _set_tr_prop(mirror, "acc", "显示或隐藏" + summary, mirror.setAccessibleName)
            _set_tr_prop(mirror, "tip", tip, mirror.setToolTip)
            self._mark_excluded(kind, button.isChecked())
            scope_button = self.scope_buttons[kind]
            caption = {"unavailable": "未评估", "limited": "受限"}.get(status, "说明")
            _set_tr_prop(scope_button, "text", caption, scope_button.setText)
            _set_tr_prop(scope_button, "acc", label + " · " + caption + "，查看原因", scope_button.setAccessibleName)
            _set_tr_prop(scope_button, "tip", "\n".join([label + " · " + caption] + reasons), scope_button.setToolTip)
            scope_button.setVisible(bool(reasons))
            for state, cap, number in (("matched", "符合", matched), ("candidate", "候选", candidate)):
                badge = self.evidence_buttons.get((kind, state))
                if badge is not None:
                    badge.setVisible(show_counts)
                    badge.setChecked(evidence_filter == (kind, state))
                    _set_tr_prop(badge, "text", "{} {}".format(cap, number), badge.setText)
                    description = "{} · {} {} 条".format(label, "符合判据" if state == "matched" else cap, number)
                    _set_tr_prop(badge, "acc", description, badge.setAccessibleName)
                    _set_tr_prop(badge, "tip", description + "\n单击只看这些记录，再次单击恢复原筛选。", badge.setToolTip)
        self._update_all()
        self._align_popup_columns()
        self._pattern = None
        self._reflow()

    def _measure_button(self, button, extra_icon=0):
        button.setMinimumWidth(0)
        button.setMaximumWidth(16777215)
        fm = button.fontMetrics()
        text_w = fm.horizontalAdvance(button.text()) + extra_icon + 20
        return max(button.sizeHint().width(), text_w)

    def _reflow(self):
        if self.popup_only:
            # These remain the authoritative state controls. They must stay
            # hidden even after a result, theme, width or parent changes.
            self.more.hide()
            for button in self.filters.values():
                button.hide()
            self.updateGeometry()
            return

        budget = max(200, self.width())
        spacing = self.row_layout.spacing()
        all_w = self._measure_button(self.all_button)
        self.all_button.setFixedWidth(all_w)

        candidates = list(self._active_kinds)
        chip_widths = {k: self._measure_button(self.filters[k], extra_icon=14) for k in candidates}

        # Dynamically fit as many non-zero chips as fit cleanly on 1 single row.
        shown = []
        used = all_w
        total_kinds = len(self._order)
        for idx, kind in enumerate(candidates):
            rem = total_kinds - (idx + 1)
            more_w = 0
            if rem > 0:
                more_txt = "+{}".format(rem)
                more_w = max(self.more.fontMetrics().horizontalAdvance(more_txt) + 18, 36)
            extra_gap = spacing if more_w else 0
            w = chip_widths[kind]
            if used + spacing + w + extra_gap + more_w <= budget:
                shown.append(kind)
                used += spacing + w
            else:
                break

        hidden_count = total_kinds - len(shown)
        more_text = "+{}".format(hidden_count) if hidden_count > 0 else ""
        pattern = (tuple(shown), more_text, all_w, tuple(chip_widths[k] for k in shown))
        if pattern == self._pattern:
            return
        self._pattern = pattern
        self._primary = shown

        shown_set = set(shown)
        for kind, button in self.filters.items():
            vis = kind in shown_set
            if vis:
                button.setFixedWidth(chip_widths[kind])
            button.setVisible(vis)

        if hidden_count > 0:
            self.more.setText(more_text)
            more_w = self._measure_button(self.more)
            self.more.setFixedWidth(more_w)
            self.more.setVisible(True)
        else:
            self.more.setVisible(False)
        self.updateGeometry()

    def minimumSizeHint(self):
        return QtCore.QSize(120, max(24, self.all_button.sizeHint().height()))

    def sizeHint(self):
        return QtCore.QSize(240, max(24, self.all_button.sizeHint().height()))

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._reflow()

    def showEvent(self, event):
        super().showEvent(event)
        self._reflow()
