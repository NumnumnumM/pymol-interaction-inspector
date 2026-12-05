"""Analysis-threshold and 3D display settings dialog mixin for Inspector."""

import os

from . import bridge
from .controls import ChevronDoubleSpinBox, TargetComboBox
from .engine import DEFAULTS
from .i18n import available_languages, get_language, install_live_i18n, language_bus, set_language
from .qt_compat import QtCore, QtWidgets


CRITERION_PRESETS = {
    "default": (
        "默认标准",
        dict(DEFAULTS),
    ),
    "crystal_strict": (
        "晶体高分辨（严格）",
        dict(
            DEFAULTS,
            hbond_distance=3.2,
            hbond_angle=140.0,
            hydrophobic_distance=3.8,
            salt_distance=4.5,
            ring_distance=5.0,
            ring_angle=25.0,
            ring_offset=1.6,
            cation_pi_distance=5.5,
            cation_pi_offset=1.6,
            water_distance=3.3,
            halogen_distance=3.5,
            halogen_angle=150.0,
            metal_distance=2.6,
        ),
    ),
    "docking_relaxed": (
        "对接 / 低分辨（宽松）",
        dict(
            DEFAULTS,
            hbond_distance=3.8,
            hbond_angle=120.0,
            hydrophobic_distance=4.2,
            salt_distance=6.0,
            ring_distance=6.0,
            ring_angle=35.0,
            ring_offset=2.4,
            cation_pi_distance=6.5,
            cation_pi_offset=2.4,
            water_distance=3.8,
            halogen_distance=4.0,
            halogen_angle=130.0,
            metal_distance=3.0,
        ),
    ),
}


_THRESHOLD_TOOLTIPS = {
    "hbond_distance": "重原子供体–受体（D···A）距离上限；常规结构生物学标准为 3.50 Å（高分辨晶体可用 3.20 Å）。",
    "hbond_angle": "D–H···A 线性夹角下限；缺少显式氢原子时仅按 D···A 距离记为「候选」。",
    "hydrophobic_distance": "非极性碳/硫疏水原子对的最短间距上限；常见范围为 3.80–4.20 Å。",
    "salt_distance": "两侧异号带电基团质心间距上限；典型静电盐桥阈值为 4.50–5.50 Å。",
    "ring_distance": "两个芳香环质心间距上限（适用于平行与 T 形 π–π 堆积）。",
    "ring_angle": "芳香环法向量夹角容差：接近 0° 为平行堆积，接近 90° 为 T 形堆积。",
    "ring_offset": "平行 π–π 堆积中一环中心在另一环平面上的横向投影偏移上限。",
    "cation_pi_distance": "正电基团质心至芳香环质心的距离上限。",
    "cation_pi_offset": "阳离子中心投影至芳香环平面的横向偏移上限。",
    "water_distance": "受体/配体端点重原子至桥接水氧（Ow）的距离上限。",
    "water_min_angle": "A–Ow–B 夹角下限，过滤几何不合理的锐角水桥。",
    "water_max_angle": "A–Ow–B 夹角上限，符合水分子四面体配位几何。",
    "halogen_distance": "卤素供体（Cl / Br / I）与受体（O / N / S）间距上限；氟（F）不计入 σ-hole 卤键。",
    "halogen_angle": "C–X···Y σ-hole 方向夹角下限；卤键具有强方向性，推荐 ≥ 140°。",
    "metal_distance": "金属中心（Zn / Mg / Fe / Ca / Mn / Cu 等）至配位原子（N / O / S / Se）键长上限。",
}


class SettingsMixin:
    """Build and synchronize threshold and 3D display controls for Inspector."""

    @staticmethod
    def _persistence_enabled():
        if os.environ.get("II_DISABLE_SETTINGS_PERSISTENCE"):
            return False
        return os.environ.get("QT_QPA_PLATFORM", "").lower() != "offscreen"

    @staticmethod
    def _preferences_store():
        return QtCore.QSettings("PyMOL", "Interaction Inspector")

    def _settings_values(self):
        settings = {key: spin.value() for key, spin in self.thresholds.items()}
        settings["occupancy_policy"] = self.occupancy_policy.currentData()
        return settings

    def apply_criterion_preset(self, preset_key):
        """Apply a named threshold preset cleanly and flag dirty state if changed."""
        spec = CRITERION_PRESETS.get(preset_key)
        if spec is None:
            return
        _title, values = spec
        for key, spin in self.thresholds.items():
            if key in values:
                blocked = spin.blockSignals(True)
                spin.setValue(float(values[key]))
                spin.blockSignals(blocked)
        if preset_key == "default":
            blocked = self.occupancy_policy.blockSignals(True)
            self.occupancy_policy.setCurrentIndex(self.occupancy_policy.findData("auto"))
            self.occupancy_policy.blockSignals(blocked)
        self._update_dirty()

    def reset_default_settings(self):
        """Restore all geometry cutoffs and 3D display options to factory defaults."""
        self.apply_criterion_preset("default")
        if hasattr(self, "settings_preset"):
            blocked = self.settings_preset.blockSignals(True)
            self.settings_preset.setCurrentIndex(0)
            self.settings_preset.blockSignals(blocked)
        for control, value in (
            (self.line_width, bridge.DEFAULT_LINE_RADIUS),
            (self.label_mode, "auto"),
            (self.focus_mode, "local"),
            (self.atom_label_mode, True),
            (self.lock_camera, False),
        ):
            blocked = control.blockSignals(True)
            if isinstance(control, QtWidgets.QComboBox):
                idx = control.findData(value)
                if idx >= 0:
                    control.setCurrentIndex(idx)
            elif isinstance(control, QtWidgets.QCheckBox):
                control.setChecked(bool(value))
            else:
                control.setValue(float(value))
            control.blockSignals(blocked)
        self._line_width_changed(self.line_width.value())
        self._label_mode_changed(self.label_mode.currentIndex())
        self._focus_display_changed()
        if hasattr(self, "pocket_transparency_slider"):
            blocked = self.pocket_transparency_slider.blockSignals(True)
            self.pocket_transparency_slider.setValue(40)
            self.pocket_transparency_slider.blockSignals(blocked)
            self._on_pocket_transparency_changed(40)
        if self._persistence_enabled():
            self.save_user_preferences()

    def save_user_preferences(self, store=None):
        """Persist thresholds and 3D display options to QSettings."""
        store = store or self._preferences_store()
        store.beginGroup("preferences")
        try:
            for key, spin in self.thresholds.items():
                store.setValue("threshold/" + key, float(spin.value()))
            store.setValue("occupancy_policy", str(self.occupancy_policy.currentData() or "auto"))
            store.setValue("display/line_width", float(self.line_width.value()))
            store.setValue("display/label_mode", str(self.label_mode.currentData() or "auto"))
            store.setValue("display/focus_mode", str(self.focus_mode.currentData() or "local"))
            store.setValue("display/atom_labels", bool(self.atom_label_mode.currentData()))
            store.setValue("display/lock_camera", bool(self.lock_camera.isChecked()))
            if hasattr(self, "pocket_transparency_slider"):
                store.setValue("display/pocket_transparency", int(self.pocket_transparency_slider.value()))
        finally:
            store.endGroup()
        store.sync()

    def load_user_preferences(self, store=None):
        """Restore persisted thresholds and 3D display preferences safely."""
        store = store or self._preferences_store()
        store.beginGroup("preferences")
        try:
            for key, spin in self.thresholds.items():
                raw = store.value("threshold/" + key)
                if raw is not None:
                    try:
                        val = float(raw)
                        if spin.minimum() <= val <= spin.maximum():
                            blocked = spin.blockSignals(True)
                            spin.setValue(val)
                            spin.blockSignals(blocked)
                    except (TypeError, ValueError):
                        pass
            policy = store.value("occupancy_policy")
            if policy in ("auto", "strict"):
                idx = self.occupancy_policy.findData(policy)
                if idx >= 0:
                    blocked = self.occupancy_policy.blockSignals(True)
                    self.occupancy_policy.setCurrentIndex(idx)
                    self.occupancy_policy.blockSignals(blocked)
            raw_lw = store.value("display/line_width")
            if raw_lw is not None:
                try:
                    lw = float(raw_lw)
                    if self.line_width.minimum() <= lw <= self.line_width.maximum():
                        blocked = self.line_width.blockSignals(True)
                        self.line_width.setValue(lw)
                        self.line_width.blockSignals(blocked)
                except (TypeError, ValueError):
                    pass
            for control, key in ((self.label_mode, "display/label_mode"),
                                 (self.focus_mode, "display/focus_mode")):
                raw = store.value(key)
                if raw is not None:
                    idx = control.findData(str(raw))
                    if idx >= 0:
                        blocked = control.blockSignals(True)
                        control.setCurrentIndex(idx)
                        control.blockSignals(blocked)
            raw_al = store.value("display/atom_labels")
            if raw_al is not None:
                val = raw_al if isinstance(raw_al, bool) else str(raw_al).lower() in ("true", "1", "yes")
                idx = self.atom_label_mode.findData(val)
                if idx >= 0:
                    blocked = self.atom_label_mode.blockSignals(True)
                    self.atom_label_mode.setCurrentIndex(idx)
                    self.atom_label_mode.blockSignals(blocked)
            raw_lc = store.value("display/lock_camera")
            if raw_lc is not None:
                val = raw_lc if isinstance(raw_lc, bool) else str(raw_lc).lower() in ("true", "1", "yes")
                blocked = self.lock_camera.blockSignals(True)
                self.lock_camera.setChecked(val)
                self.lock_camera.blockSignals(blocked)
            raw_pt = store.value("display/pocket_transparency")
            if raw_pt is not None and hasattr(self, "pocket_transparency_slider"):
                try:
                    pct = max(0, min(85, int(raw_pt)))
                    blocked = self.pocket_transparency_slider.blockSignals(True)
                    self.pocket_transparency_slider.setValue(pct)
                    self.pocket_transparency_slider.blockSignals(blocked)
                    self.pocket_transparency_value.setText("{}%".format(pct))
                    self._pocket_stage.set_transparency(pct / 100.0)
                except (TypeError, ValueError):
                    pass
        finally:
            store.endGroup()

    def _build_settings(self, advanced):
        self.settings_dialog = QtWidgets.QDialog(self)
        self.settings_dialog.setObjectName("iiSettings")
        self.settings_dialog.setWindowTitle("分析与显示设置")
        self.settings_dialog.setMinimumWidth(520)
        settings_layout = QtWidgets.QVBoxLayout(self.settings_dialog)
        settings_layout.setContentsMargins(18, 16, 18, 16)
        settings_layout.setSpacing(12)

        # Crisp Workbench dialog header
        head = QtWidgets.QHBoxLayout()
        head.setSpacing(8)
        dot = QtWidgets.QLabel()
        dot.setObjectName("iiBrandDot")
        head.addWidget(dot, 0, QtCore.Qt.AlignVCenter)
        title_box = QtWidgets.QVBoxLayout()
        title_box.setSpacing(2)
        title_lbl = QtWidgets.QLabel("分析与显示设置")
        title_lbl.setObjectName("iiHeading")
        title_box.addWidget(title_lbl)
        sub_lbl = QtWidgets.QLabel("几何判据修改将在下次分析生效；三维显示选项即时生效，所有偏好自动保存。")
        sub_lbl.setObjectName("iiMuted")
        sub_lbl.setWordWrap(True)
        title_box.addWidget(sub_lbl)
        head.addLayout(title_box, 1)
        settings_layout.addLayout(head)

        # Top preset strip
        preset_bar = QtWidgets.QHBoxLayout()
        preset_bar.setSpacing(8)
        preset_lbl = QtWidgets.QLabel("判据预设")
        preset_lbl.setObjectName("iiStepTitle")
        preset_bar.addWidget(preset_lbl)
        self.settings_preset = TargetComboBox()
        for key, (label, _vals) in CRITERION_PRESETS.items():
            self.settings_preset.addItem(label, key)
        self.settings_preset.setToolTip("快速切换常用几何判据组合；也可在下方逐项微调，重启 PyMOL 后自动保留偏好。")
        self.settings_preset.currentIndexChanged.connect(
            lambda _idx: self.apply_criterion_preset(self.settings_preset.currentData()))
        preset_bar.addWidget(self.settings_preset, 1)
        settings_layout.addLayout(preset_bar)

        thresholds = QtWidgets.QTabWidget()
        self.thresholds = {}
        tab_settings = {
            "基本": (("hbond_distance", "氢键 D···A 上限"), ("hbond_angle", "D–H···A 角下限"),
                    ("hydrophobic_distance", "疏水原子间距上限"), ("salt_distance", "电荷中心距上限")),
            "芳香环": (("ring_distance", "环中心距上限"), ("ring_angle", "平行 / T 形角度容差"),
                     ("ring_offset", "环面投影偏移上限"), ("cation_pi_distance", "阳离子–π 中心距上限"),
                     ("cation_pi_offset", "阳离子投影偏移上限")),
            "水桥": (("water_distance", "端点–水氧距离上限"), ("water_min_angle", "A–Ow–B 角下限"),
                    ("water_max_angle", "A–Ow–B 角上限")),
            "卤键 / 金属": (("halogen_distance", "卤键 X···Y 上限"), ("halogen_angle", "C–X···Y 角下限"),
                         ("metal_distance", "金属配位距离上限")),
        }
        grids = {}
        for title, fields in tab_settings.items():
            page = QtWidgets.QWidget()
            grid = QtWidgets.QGridLayout(page)
            grid.setContentsMargins(16, 16, 16, 14)
            grid.setHorizontalSpacing(14)
            grid.setVerticalSpacing(12)
            grid.setColumnStretch(1, 1)
            grid.setColumnStretch(3, 1)
            grids[title] = grid
            thresholds.addTab(page, title)
            for i, (key, label) in enumerate(fields):
                spin = ChevronDoubleSpinBox()
                angle = key.endswith("angle")
                maximum = 45 if key == "ring_angle" else (180 if angle else 20)
                spin.setRange(2.4 if key == "water_distance" else 0.1, maximum)
                spin.setDecimals(1 if angle else 2)
                spin.setSingleStep(1.0 if angle else 0.1)
                spin.setSuffix("°" if angle else " Å")
                spin.setValue(DEFAULTS[key])
                spin.setMinimumWidth(104)
                tip = _THRESHOLD_TOOLTIPS.get(key, "")
                if tip:
                    spin.setToolTip(tip)
                spin.valueChanged.connect(self._update_dirty)
                self.thresholds[key] = spin
                row, col = divmod(i, 2)
                lbl = QtWidgets.QLabel(label)
                if tip:
                    lbl.setToolTip(tip)
                grid.addWidget(lbl, row, 2 * col)
                grid.addWidget(spin, row, 2 * col + 1)
            grid.setRowStretch(len(fields) + 3, 1)

        special_note = QtWidgets.QLabel(
            "卤键识别 C–X···O/N/S（X = Cl/Br/I）；金属配位识别选区内的常见生物/药化金属离子（Zn/Mg/Fe/Ca/Mn/Cu 等）与 N/O/S/Se 配位原子。"
        )
        special_note.setObjectName("iiMuted")
        special_note.setWordWrap(True)
        grids["卤键 / 金属"].addWidget(special_note, 2, 0, 1, 4)

        self.occupancy_policy = TargetComboBox()
        self.occupancy_policy.addItem("自动（Auto，默认）", "auto")
        self.occupancy_policy.addItem("严格（Strict）", "strict")
        self.occupancy_policy.setMinimumWidth(200)
        self.occupancy_policy.currentIndexChanged.connect(self._update_dirty)
        occupancy_label = QtWidgets.QLabel("零占有率处理")
        occupancy_label.setBuddy(self.occupancy_policy)
        occupancy_help = (
            "自动：仅当整个对象或整条蛋白链的占有率全为零时，将零视为未提供，保留这些原子。"
            "只要同一条蛋白链中有正占有率原子，链内零占有率原子仍会被排除。\n"
            "严格：始终排除占有率为零的原子。"
        )
        self.occupancy_policy.setToolTip(occupancy_help)
        occupancy_label.setToolTip(occupancy_help)
        grids["基本"].addWidget(occupancy_label, 2, 0)
        grids["基本"].addWidget(self.occupancy_policy, 2, 1, 1, 3)
        occ_note = QtWidgets.QLabel("自动模式兼容全零占有率对接/模型结构；严格模式按晶体学惯例始终排除占有率为 0 的原子。")
        occ_note.setObjectName("iiMuted")
        occ_note.setWordWrap(True)
        grids["基本"].addWidget(occ_note, 3, 0, 1, 4)
        self.water_selection = QtWidgets.QLineEdit()
        self.water_selection.setPlaceholderText("留空时使用目标对象内的水")
        self.water_selection.textChanged.connect(self._update_dirty)
        self.water_selection.setToolTip("可输入独立溶剂对象、命名选区或 PyMOL 表达式。程序会识别选区内的水分子。")
        grids["水桥"].addWidget(QtWidgets.QLabel("水选区（可选）"), 2, 0)
        grids["水桥"].addWidget(self.water_selection, 2, 1, 1, 3)

        display = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(display)
        form.setContentsMargins(14, 14, 14, 14)
        form.setHorizontalSpacing(14)
        form.setVerticalSpacing(10)

        self.language_combo = TargetComboBox()
        self.language_combo.setProperty("_ii_skip_i18n", True)
        self.language_combo.setAccessibleName("界面语言")
        self.language_combo.setToolTip("实时切换插件界面、二维结构图、统计图表与论文导出图的语言。")
        for code, label in available_languages():
            self.language_combo.addItem(label, code)
        cur_idx = self.language_combo.findData(get_language())
        if cur_idx >= 0:
            self.language_combo.setCurrentIndex(cur_idx)
        self.language_combo.currentIndexChanged.connect(self._language_combo_changed)
        form.addRow("界面语言", self.language_combo)
        language_bus().changed.connect(self._sync_language_combo)

        self.line_width = ChevronDoubleSpinBox()
        self.line_width.setRange(bridge.MIN_LINE_RADIUS, bridge.MAX_LINE_RADIUS)
        self.line_width.setDecimals(2)
        self.line_width.setSingleStep(0.01)
        self.line_width.setSuffix(" Å")
        self.line_width.setValue(bridge.DEFAULT_LINE_RADIUS)
        self.line_width.setKeyboardTracking(False)
        self.line_width.setAccessibleName("相互作用指示线半径")
        self.line_width.valueChanged.connect(self._line_width_changed)
        form.addRow("接触线半径", self.line_width)

        self.label_mode = TargetComboBox()
        self.label_mode.setAccessibleName("总览残基标签")
        for title, value in (("自动", "auto"), ("全部", "all"), ("仅选中", "focus")):
            self.label_mode.addItem(title, value)
        self.label_mode.setToolTip("自动模式在密集界面中显示少量分散的名称。点选接触可查看两端名称。")
        form.addRow("总览残基标签", self.label_mode)
        self.label_mode.currentIndexChanged.connect(self._label_mode_changed)

        self.focus_mode = TargetComboBox()
        self.focus_mode.setAccessibleName("接触局部展示")
        self.focus_mode.addItem("接触两端 · 淡化主体", "local")
        self.focus_mode.addItem("接触两端 · 保持主体", "contact")
        self.focus_mode.setToolTip("仅显示当前相互作用两端完整残基的 sticks；蛋白–配体接触保留完整配体。淡化模式暂时提高主体透明度，返回总览时恢复。")
        form.addRow("局部展示", self.focus_mode)

        self.focus_radius = ChevronDoubleSpinBox()
        self.focus_radius.setRange(3.0, 10.0)
        self.focus_radius.setDecimals(1)
        self.focus_radius.setSingleStep(0.5)
        self.focus_radius.setSuffix(" Å")
        self.focus_radius.setValue(5.0)
        self.focus_radius.setKeyboardTracking(False)
        self.focus_radius.setAccessibleName("局部环境半径")
        self.focus_radius.setToolTip("以当前接触的完整两端残基为中心，显示该范围内的邻近残基。")
        self.focus_radius.setParent(display)
        self.focus_radius.hide()

        self.atom_label_mode = TargetComboBox()
        self.atom_label_mode.setAccessibleName("关键原子标签")
        self.atom_label_mode.addItem("显示关键原子", True)
        self.atom_label_mode.addItem("隐藏原子名", False)
        self.atom_label_mode.setToolTip("原子名称贴近对应原子显示，与简洁 CSV 对应；密集时优先保留当前接触的标注。")
        form.addRow("关键原子标签", self.atom_label_mode)

        self.lock_camera = QtWidgets.QCheckBox("定位时保持当前取景")
        self.lock_camera.setToolTip("保留当前朝向、位置与缩放，只更新高亮和标注。")
        form.addRow("相机", self.lock_camera)

        focus_help = QtWidgets.QLabel("详情仅显示当前接触两端的完整残基，不显示周围灰色 sticks。原子名贴近原子，距离标在接触线上；N、O、S 等保留元素色。")
        focus_help.setObjectName("iiMuted")
        focus_help.setWordWrap(True)
        form.addRow(focus_help)
        for signal in (self.focus_mode.currentIndexChanged, self.focus_radius.valueChanged,
                       self.lock_camera.toggled, self.atom_label_mode.currentIndexChanged):
            signal.connect(self._focus_display_changed)
        thresholds.addTab(display, "显示")
        settings_layout.addWidget(thresholds)

        footer = QtWidgets.QHBoxLayout()
        footer.setSpacing(8)
        self.reset_defaults_button = QtWidgets.QPushButton("恢复默认")
        self.reset_defaults_button.setObjectName("iiSecondaryBtn")
        self.reset_defaults_button.setToolTip("将所有几何判据与三维显示选项重置为默认值")
        self.reset_defaults_button.clicked.connect(self.reset_default_settings)
        footer.addWidget(self.reset_defaults_button)
        footer.addStretch(1)
        done = QtWidgets.QPushButton("完成")
        done.setObjectName("iiRun")
        done.setMinimumWidth(88)
        done.setDefault(True)
        done.clicked.connect(self._accept_settings)
        footer.addWidget(done)
        settings_layout.addLayout(footer)
        done.setFocus()
        advanced.triggered.connect(self.settings_dialog.open)

        if self._persistence_enabled():
            self.load_user_preferences()
        install_live_i18n(self.settings_dialog)

    def _language_combo_changed(self, index):
        code = self.language_combo.itemData(index)
        if code and code != get_language():
            set_language(code)

    def _sync_language_combo(self, code):
        if not hasattr(self, "language_combo"):
            return
        idx = self.language_combo.findData(code)
        if idx >= 0 and idx != self.language_combo.currentIndex():
            prev = self.language_combo.blockSignals(True)
            try:
                self.language_combo.setCurrentIndex(idx)
            finally:
                self.language_combo.blockSignals(prev)

    def _accept_settings(self):
        if self._persistence_enabled():
            self.save_user_preferences()
        self.settings_dialog.accept()

    def _label_mode_changed(self, _index):
        if self._persistence_enabled():
            self.save_user_preferences()
        if self.result is not None:
            try:
                bridge.set_label_mode(self.result, self.label_mode.currentData())
            except Exception as error:
                self._notice("无法调整残基标签 · " + str(error))

    def _focus_display_changed(self, *_):
        self.focus_radius.setEnabled(self.focus_mode.currentData() == "local")
        if self._persistence_enabled():
            self.save_user_preferences()
        if self.result is not None and not self._source_stale:
            try:
                notice = bridge.configure_focus(
                    self.result,
                    mode=self.focus_mode.currentData(),
                    radius=self.focus_radius.value(),
                    lock_camera=self.lock_camera.isChecked(),
                    atom_labels=self.atom_label_mode.currentData(),
                )
                if notice:
                    self._notice(notice)
            except Exception as error:
                options = bridge.focus_options(self.result)
                for control, value in ((self.focus_mode, options["mode"]),
                                       (self.focus_radius, options["radius"]),
                                       (self.lock_camera, options["lock_camera"]),
                                       (self.atom_label_mode, options["atom_labels"])):
                    blocked = control.blockSignals(True)
                    if control in (self.focus_mode, self.atom_label_mode):
                        control.setCurrentIndex(control.findData(value))
                    elif control is self.focus_radius:
                        control.setValue(value)
                    else:
                        control.setChecked(value)
                    control.blockSignals(blocked)
                self.focus_radius.setEnabled(options["mode"] == "local")
                self._notice("无法调整局部展示 · " + str(error))

    def _line_width_changed(self, radius):
        if self._persistence_enabled():
            self.save_user_preferences()
        if self.result is not None:
            try:
                bridge.set_line_width(self.result, radius)
            except Exception as error:
                self._notice("无法调整指示线 · " + str(error))
