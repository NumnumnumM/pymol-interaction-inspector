"""Analysis-threshold and 3D display settings store and modeless dialog mixin."""

import os

from . import bridge
from .controls import ChevronDoubleSpinBox, StyledCheckBox, TargetComboBox
from .dialog_kit import configure_dialog
from .engine import DEFAULTS
from .i18n import available_languages, get_language, language_bus, set_language
from .qt_compat import QtCore, QtWidgets
from .theme import align_form_labels, apply_dialog_theme, uniform_form_fields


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


def _threshold_bounds(key):
    angle = key.endswith("angle")
    minimum = 2.4 if key == "water_distance" else 0.1
    maximum = 45.0 if key == "ring_angle" else (180.0 if angle else 20.0)
    return minimum, maximum, angle


def _parse_bool(raw, default=False):
    if raw is None:
        return default
    if isinstance(raw, bool):
        return raw
    return str(raw).strip().lower() in ("true", "1", "yes")


class SettingsStore:
    """Single source of truth for cutoffs, display options, and QSettings persistence."""

    def __init__(self):
        self.thresholds = {key: float(val) for key, val in DEFAULTS.items()}
        self.occupancy_policy = "auto"
        self.water_selection = ""
        self.line_width = float(bridge.DEFAULT_LINE_RADIUS)
        self.label_mode = "auto"
        self.focus_mode = "local"
        self.focus_radius = 5.0
        self.atom_labels = True
        self.lock_camera = False
        self.pocket_transparency = 40

    def parameters(self):
        params = {key: float(self.thresholds[key]) for key in DEFAULTS}
        params["occupancy_policy"] = self.occupancy_policy
        return params

    def apply_preset(self, preset_key):
        spec = CRITERION_PRESETS.get(preset_key)
        if spec is None:
            return False
        _title, values = spec
        for key in DEFAULTS:
            if key in values:
                self.thresholds[key] = float(values[key])
        if preset_key == "default":
            self.occupancy_policy = "auto"
        return True

    def reset(self):
        self.apply_preset("default")
        self.line_width = float(bridge.DEFAULT_LINE_RADIUS)
        self.label_mode = "auto"
        self.focus_mode = "local"
        self.focus_radius = 5.0
        self.atom_labels = True
        self.lock_camera = False
        self.pocket_transparency = 40

    def load(self, store):
        """Restore all persisted preferences from QSettings (exact 11 key families)."""
        store.beginGroup("preferences")
        try:
            for key in DEFAULTS:
                raw = store.value("threshold/" + key)
                if raw is not None:
                    try:
                        val = float(raw)
                        lo, hi, _angle = _threshold_bounds(key)
                        if lo <= val <= hi:
                            self.thresholds[key] = val
                    except (TypeError, ValueError):
                        pass
            policy = store.value("occupancy_policy")
            if policy in ("auto", "strict"):
                self.occupancy_policy = str(policy)
            raw_lw = store.value("display/line_width")
            if raw_lw is not None:
                try:
                    lw = float(raw_lw)
                    if bridge.MIN_LINE_RADIUS <= lw <= bridge.MAX_LINE_RADIUS:
                        self.line_width = lw
                except (TypeError, ValueError):
                    pass
            raw_lm = store.value("display/label_mode")
            if raw_lm in ("auto", "all", "focus"):
                self.label_mode = str(raw_lm)
            raw_fm = store.value("display/focus_mode")
            if raw_fm in ("local", "contact"):
                self.focus_mode = str(raw_fm)
            raw_al = store.value("display/atom_labels")
            if raw_al is not None:
                self.atom_labels = _parse_bool(raw_al, True)
            raw_lc = store.value("display/lock_camera")
            if raw_lc is not None:
                self.lock_camera = _parse_bool(raw_lc, False)
            raw_pt = store.value("display/pocket_transparency")
            if raw_pt is not None:
                try:
                    self.pocket_transparency = max(0, min(85, int(raw_pt)))
                except (TypeError, ValueError):
                    pass
        finally:
            store.endGroup()

    def save(self, store):
        """Persist all preferences to QSettings without requiring any dialog widgets."""
        store.beginGroup("preferences")
        try:
            for key in DEFAULTS:
                store.setValue("threshold/" + key, float(self.thresholds[key]))
            store.setValue("occupancy_policy", str(self.occupancy_policy or "auto"))
            store.setValue("display/line_width", float(self.line_width))
            store.setValue("display/label_mode", str(self.label_mode or "auto"))
            store.setValue("display/focus_mode", str(self.focus_mode or "local"))
            store.setValue("display/atom_labels", bool(self.atom_labels))
            store.setValue("display/lock_camera", bool(self.lock_camera))
            store.setValue("display/pocket_transparency", int(self.pocket_transparency))
        finally:
            store.endGroup()
        store.sync()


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

    def _pull_widgets_to_store(self):
        if not getattr(self, "_settings_built", False):
            return
        st = self._settings
        for key, spin in self._thresholds.items():
            st.thresholds[key] = float(spin.value())
        st.occupancy_policy = str(self._occupancy_policy.currentData() or "auto")
        st.water_selection = self._water_selection.text()
        st.line_width = float(self._line_width.value())
        st.label_mode = str(self._label_mode.currentData() or "auto")
        st.focus_mode = str(self._focus_mode.currentData() or "local")
        st.atom_labels = bool(self._atom_label_mode.currentData())
        st.lock_camera = bool(self._lock_camera.isChecked())

    def _push_store_to_widgets(self):
        if not getattr(self, "_settings_built", False):
            return
        st = self._settings
        for key, spin in self._thresholds.items():
            blocked = spin.blockSignals(True)
            spin.setValue(float(st.thresholds[key]))
            spin.blockSignals(blocked)
        for combo, value in (
            (self._occupancy_policy, st.occupancy_policy),
            (self._label_mode, st.label_mode),
            (self._focus_mode, st.focus_mode),
            (self._atom_label_mode, st.atom_labels),
        ):
            idx = combo.findData(value)
            if idx >= 0:
                blocked = combo.blockSignals(True)
                combo.setCurrentIndex(idx)
                combo.blockSignals(blocked)
        blocked = self._line_width.blockSignals(True)
        self._line_width.setValue(float(st.line_width))
        self._line_width.blockSignals(blocked)
        blocked = self._lock_camera.blockSignals(True)
        self._lock_camera.setChecked(bool(st.lock_camera))
        self._lock_camera.blockSignals(blocked)
        blocked = self._water_selection.blockSignals(True)
        self._water_selection.setText(str(st.water_selection or ""))
        self._water_selection.blockSignals(blocked)

    def _settings_values(self):
        self._pull_widgets_to_store()
        return self._settings.parameters()

    def _water_selection_text(self):
        if getattr(self, "_settings_built", False):
            self._settings.water_selection = self._water_selection.text()
        return str(self._settings.water_selection or "")

    def _line_width_val(self):
        if getattr(self, "_settings_built", False):
            self._settings.line_width = float(self._line_width.value())
        return float(self._settings.line_width)

    def _label_mode_val(self):
        if getattr(self, "_settings_built", False):
            self._settings.label_mode = str(self._label_mode.currentData() or "auto")
        return self._settings.label_mode

    def _focus_mode_val(self):
        if getattr(self, "_settings_built", False):
            self._settings.focus_mode = str(self._focus_mode.currentData() or "local")
        return self._settings.focus_mode

    def _focus_radius_val(self):
        return float(self._settings.focus_radius)

    def _atom_labels_val(self):
        if getattr(self, "_settings_built", False):
            self._settings.atom_labels = bool(self._atom_label_mode.currentData())
        return bool(self._settings.atom_labels)

    def _lock_camera_val(self):
        if getattr(self, "_settings_built", False):
            self._settings.lock_camera = bool(self._lock_camera.isChecked())
        return bool(self._settings.lock_camera)

    def _apply_result_to_settings(self, result):
        params = result["parameters"]
        st = self._settings
        for key in DEFAULTS:
            if key in params:
                st.thresholds[key] = float(params[key])
        if "occupancy_policy" in params:
            st.occupancy_policy = str(params["occupancy_policy"])
        st.water_selection = str(result.get("water_selection") or "")
        self._push_store_to_widgets()

    def _restore_workspace_settings(self, settings, ui):
        st = self._settings
        for key in DEFAULTS:
            if key in settings:
                st.thresholds[key] = float(settings[key])
        st.occupancy_policy = str(settings.get("occupancy_policy", "auto"))
        st.label_mode = str(ui.get("label_mode", "auto"))
        st.focus_mode = str(ui.get("focus_mode", "local"))
        st.atom_labels = bool(ui.get("atom_labels", True))
        st.line_width = float(ui.get("line_width", bridge.DEFAULT_LINE_RADIUS))
        st.focus_radius = float(ui.get("radius", 5.0))
        st.lock_camera = bool(ui.get("lock_camera", False))
        st.water_selection = str(ui.get("water", (self.result or {}).get("water_selection") or ""))
        self._push_store_to_widgets()

    @property
    def focus_radius(self):
        return float(self._settings.focus_radius)

    @focus_radius.setter
    def focus_radius(self, value):
        self._settings.focus_radius = max(3.0, min(10.0, float(value)))

    @property
    def settings_dialog(self):
        self._ensure_settings_built()
        return self._settings_dialog

    @property
    def thresholds(self):
        self._ensure_settings_built()
        return self._thresholds

    @property
    def occupancy_policy(self):
        self._ensure_settings_built()
        return self._occupancy_policy

    @property
    def water_selection(self):
        self._ensure_settings_built()
        return self._water_selection

    @property
    def language_combo(self):
        self._ensure_settings_built()
        return self._language_combo

    @property
    def line_width(self):
        self._ensure_settings_built()
        return self._line_width

    @property
    def label_mode(self):
        self._ensure_settings_built()
        return self._label_mode

    @property
    def focus_mode(self):
        self._ensure_settings_built()
        return self._focus_mode

    @property
    def atom_label_mode(self):
        self._ensure_settings_built()
        return self._atom_label_mode

    @property
    def lock_camera(self):
        self._ensure_settings_built()
        return self._lock_camera

    @property
    def settings_preset(self):
        self._ensure_settings_built()
        return self._settings_preset

    @property
    def reset_defaults_button(self):
        self._ensure_settings_built()
        return self._reset_defaults_button

    @property
    def apply_reanalyze_button(self):
        self._ensure_settings_built()
        return self._apply_reanalyze_button

    def apply_criterion_preset(self, preset_key):
        """Apply a named threshold preset cleanly and flag dirty state if changed."""
        if not self._settings.apply_preset(preset_key):
            return
        self._push_store_to_widgets()
        self._update_dirty()

    def reset_default_settings(self):
        """Restore all geometry cutoffs and 3D display options to factory defaults."""
        self._settings.reset()
        self._push_store_to_widgets()
        if getattr(self, "_settings_built", False):
            blocked = self._settings_preset.blockSignals(True)
            self._settings_preset.setCurrentIndex(0)
            self._settings_preset.blockSignals(blocked)
        self._line_width_changed(self._settings.line_width)
        self._label_mode_changed()
        self._focus_display_changed()
        if hasattr(self, "pocket_transparency_slider"):
            pct = int(self._settings.pocket_transparency)
            blocked = self.pocket_transparency_slider.blockSignals(True)
            self.pocket_transparency_slider.setValue(pct)
            self.pocket_transparency_slider.blockSignals(blocked)
            self.pocket_transparency_value.setText("{}%".format(pct))
            self._pocket_stage.set_transparency(pct / 100.0)
        if self._persistence_enabled():
            self.save_user_preferences()

    def _schedule_save_preferences(self):
        if self._persistence_enabled() and hasattr(self, "_prefs_save_timer"):
            self._prefs_save_timer.start()

    def _flush_user_preferences(self):
        if self._persistence_enabled():
            self.save_user_preferences()

    def save_user_preferences(self, store=None):
        """Persist thresholds and 3D display options to QSettings without forcing dialog build."""
        self._pull_widgets_to_store()
        if hasattr(self, "pocket_transparency_slider"):
            self._settings.pocket_transparency = int(self.pocket_transparency_slider.value())
        self._settings.save(store or self._preferences_store())

    def load_user_preferences(self, store=None):
        """Restore persisted thresholds and 3D display preferences safely."""
        self._settings.load(store or self._preferences_store())
        self._push_store_to_widgets()
        if hasattr(self, "pocket_transparency_slider"):
            pct = int(self._settings.pocket_transparency)
            blocked = self.pocket_transparency_slider.blockSignals(True)
            self.pocket_transparency_slider.setValue(pct)
            self.pocket_transparency_slider.blockSignals(blocked)
            self.pocket_transparency_value.setText("{}%".format(pct))
            self._pocket_stage.set_transparency(pct / 100.0)

    def _build_settings(self, advanced):
        self._settings_built = False
        self._settings_building = False
        self._settings_dialog = None
        self._advanced_action = advanced
        self._settings = SettingsStore()
        self._prefs_save_timer = QtCore.QTimer(self)
        self._prefs_save_timer.setSingleShot(True)
        self._prefs_save_timer.setInterval(250)
        self._prefs_save_timer.timeout.connect(self._flush_user_preferences)
        if self._persistence_enabled():
            self._settings.load(self._preferences_store())
        advanced.triggered.connect(self._open_settings_dialog)

    def _open_settings_dialog(self):
        self._ensure_settings_built()
        self._sync_settings_apply_button()
        self._settings_dialog.show()
        self._settings_dialog.raise_()
        self._settings_dialog.activateWindow()

    def _sync_settings_apply_button(self):
        if not getattr(self, "_settings_built", False):
            return
        a, b = (box.currentText().strip() for box in self.selectors)
        can_run = bool(a and b) and not getattr(self, "_busy", False)
        self._apply_reanalyze_button.setEnabled(can_run)

    def _ensure_settings_built(self):
        if self._settings_built or self._settings_building:
            return
        self._settings_building = True
        try:
            self._create_settings_dialog()
            self._settings_built = True
        finally:
            self._settings_building = False

    def _create_settings_dialog(self):
        st = self._settings
        dlg = self._settings_dialog = QtWidgets.QDialog(self)
        theme = getattr(self, "theme", None) or getattr(self, "_initial_theme", None)
        chrome = configure_dialog(
            dlg,
            "分析与显示设置",
            "判据修改下次分析生效；显示选项即时生效并自动保存。",
            theme=theme,
            size=(468, 470),
            min_size=(380, 360),
            object_name="iiSettings",
            margins=(16, 12, 16, 12),
            spacing=10,
            modal=False,
        )
        if theme is not None:
            chrome.apply_theme(theme, extra_qss="QDialog#iiSettings QTabBar::tab {padding:6px 8px;}")
        settings_layout = chrome.layout

        # Top preset strip
        preset_bar = QtWidgets.QHBoxLayout()
        preset_bar.setSpacing(8)
        preset_lbl = QtWidgets.QLabel("判据预设")
        preset_lbl.setObjectName("iiSectionTitle")
        preset_bar.addWidget(preset_lbl)
        self._settings_preset = TargetComboBox()
        self._settings_preset.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._settings_preset.setMinimumContentsLength(10)
        for key, (label, _vals) in CRITERION_PRESETS.items():
            self._settings_preset.addItem(label, key)
        self._settings_preset.setToolTip("快速切换常用几何判据组合；也可在下方逐项微调，重启 PyMOL 后自动保留偏好。")
        self._settings_preset.currentIndexChanged.connect(
            lambda _idx: self.apply_criterion_preset(self._settings_preset.currentData()))
        preset_bar.addWidget(self._settings_preset, 1)
        settings_layout.addLayout(preset_bar)

        thresholds = QtWidgets.QTabWidget()
        self._thresholds = {}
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
        forms = {}
        for title, fields in tab_settings.items():
            page = QtWidgets.QWidget()
            form = QtWidgets.QFormLayout(page)
            form.setContentsMargins(12, 12, 12, 10)
            form.setHorizontalSpacing(12)
            form.setVerticalSpacing(8)
            forms[title] = form
            thresholds.addTab(page, title)
            spins = []
            for key, label in fields:
                spin = ChevronDoubleSpinBox()
                lo, hi, angle = _threshold_bounds(key)
                spin.setRange(lo, hi)
                spin.setDecimals(1 if angle else 2)
                spin.setSingleStep(1.0 if angle else 0.1)
                spin.setSuffix("°" if angle else " Å")
                spin.setValue(float(st.thresholds.get(key, DEFAULTS[key])))
                spin.setMinimumWidth(104)
                tip = _THRESHOLD_TOOLTIPS.get(key, "")
                if tip:
                    spin.setToolTip(tip)
                spin.valueChanged.connect(lambda val, k=key: self._threshold_changed(k, val))
                self._thresholds[key] = spin
                spins.append(spin)
                lbl = QtWidgets.QLabel(label)
                lbl.setBuddy(spin)
                if tip:
                    lbl.setToolTip(tip)
                form.addRow(lbl, spin)
            uniform_form_fields(form, *spins)

        self._occupancy_policy = TargetComboBox()
        self._occupancy_policy.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._occupancy_policy.setMinimumContentsLength(10)
        self._occupancy_policy.addItem("自动（Auto，默认）", "auto")
        self._occupancy_policy.addItem("严格（Strict）", "strict")
        self._occupancy_policy.setMinimumWidth(200)
        pol_idx = self._occupancy_policy.findData(st.occupancy_policy)
        if pol_idx >= 0:
            self._occupancy_policy.setCurrentIndex(pol_idx)
        self._occupancy_policy.currentIndexChanged.connect(self._occupancy_changed)
        occupancy_label = QtWidgets.QLabel("零占有率处理")
        occupancy_label.setBuddy(self._occupancy_policy)
        occupancy_help = (
            "自动：仅当整个对象或整条蛋白链的占有率全为零时，将零视为未提供，保留这些原子。"
            "只要同一条蛋白链中有正占有率原子，链内零占有率原子仍会被排除。\n"
            "严格：始终排除占有率为零的原子。"
        )
        self._occupancy_policy.setToolTip(occupancy_help)
        occupancy_label.setToolTip(occupancy_help)
        forms["基本"].addRow(occupancy_label, self._occupancy_policy)
        uniform_form_fields(forms["基本"], self._occupancy_policy)

        self._water_selection = QtWidgets.QLineEdit()
        self._water_selection.setPlaceholderText("留空时使用目标对象内的水")
        self._water_selection.setText(str(st.water_selection or ""))
        self._water_selection.textChanged.connect(self._water_changed)
        self._water_selection.setToolTip("可输入独立溶剂对象、命名选区或 PyMOL 表达式。程序会识别选区内的水分子。")
        water_label = QtWidgets.QLabel("水选区（可选）")
        water_label.setBuddy(self._water_selection)
        forms["水桥"].addRow(water_label, self._water_selection)
        uniform_form_fields(forms["水桥"], self._water_selection)

        display = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(display)
        form.setContentsMargins(12, 12, 12, 10)
        form.setHorizontalSpacing(12)
        form.setVerticalSpacing(8)

        self._language_combo = TargetComboBox()
        self._language_combo.setProperty("_ii_skip_i18n", True)
        self._language_combo.setAccessibleName("界面语言")
        self._language_combo.setToolTip("实时切换插件界面、二维结构图、统计图表与论文导出图的语言。")
        for code, label in available_languages():
            self._language_combo.addItem(label, code)
        cur_idx = self._language_combo.findData(get_language())
        if cur_idx >= 0:
            self._language_combo.setCurrentIndex(cur_idx)
        self._language_combo.currentIndexChanged.connect(self._language_combo_changed)
        form.addRow("界面语言", self._language_combo)
        language_bus().changed.connect(self._sync_language_combo, owner=dlg)

        self._line_width = ChevronDoubleSpinBox()
        self._line_width.setRange(bridge.MIN_LINE_RADIUS, bridge.MAX_LINE_RADIUS)
        self._line_width.setDecimals(2)
        self._line_width.setSingleStep(0.01)
        self._line_width.setSuffix(" Å")
        self._line_width.setValue(float(st.line_width))
        self._line_width.setKeyboardTracking(False)
        self._line_width.setAccessibleName("相互作用指示线半径")
        self._line_width.valueChanged.connect(self._line_width_changed)
        form.addRow("接触线半径", self._line_width)

        self._label_mode = TargetComboBox()
        self._label_mode.setAccessibleName("总览残基标签")
        for title, value in (("自动", "auto"), ("全部", "all"), ("仅选中", "focus")):
            self._label_mode.addItem(title, value)
        lm_idx = self._label_mode.findData(st.label_mode)
        if lm_idx >= 0:
            self._label_mode.setCurrentIndex(lm_idx)
        self._label_mode.setToolTip("自动模式在密集界面中显示少量分散的名称。点选接触可查看两端名称。")
        form.addRow("总览残基标签", self._label_mode)
        self._label_mode.currentIndexChanged.connect(self._label_mode_changed)

        self._focus_mode = TargetComboBox()
        self._focus_mode.setAccessibleName("接触局部展示")
        self._focus_mode.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._focus_mode.setMinimumContentsLength(12)
        self._focus_mode.addItem("接触两端 · 淡化主体", "local")
        self._focus_mode.addItem("接触两端 · 保持主体", "contact")
        fm_idx = self._focus_mode.findData(st.focus_mode)
        if fm_idx >= 0:
            self._focus_mode.setCurrentIndex(fm_idx)
        self._focus_mode.setToolTip("仅显示当前相互作用两端完整残基的 sticks；蛋白–配体接触保留完整配体。淡化模式暂时提高主体透明度，返回总览时恢复。")
        form.addRow("局部展示", self._focus_mode)

        self._atom_label_mode = TargetComboBox()
        self._atom_label_mode.setAccessibleName("关键原子标签")
        self._atom_label_mode.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._atom_label_mode.setMinimumContentsLength(10)
        self._atom_label_mode.addItem("显示关键原子", True)
        self._atom_label_mode.addItem("隐藏原子名", False)
        al_idx = self._atom_label_mode.findData(bool(st.atom_labels))
        if al_idx >= 0:
            self._atom_label_mode.setCurrentIndex(al_idx)
        self._atom_label_mode.setToolTip("原子名称贴近对应原子显示，与简洁 CSV 对应；密集时优先保留当前接触的标注。")
        form.addRow("关键原子标签", self._atom_label_mode)

        self._lock_camera = StyledCheckBox("定位时保持当前取景")
        self._lock_camera.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self._lock_camera.setChecked(bool(st.lock_camera))
        self._lock_camera.setToolTip("保留当前朝向、位置与缩放，只更新高亮和标注。")
        form.addRow("相机", self._lock_camera)
        uniform_form_fields(
            form, self._language_combo, self._line_width,
            self._label_mode, self._focus_mode, self._atom_label_mode,
        )

        for signal in (self._focus_mode.currentIndexChanged,
                       self._lock_camera.toggled,
                       self._atom_label_mode.currentIndexChanged):
            signal.connect(self._focus_display_changed)
        thresholds.addTab(display, "显示")
        settings_layout.addWidget(thresholds, 1)

        footer = QtWidgets.QHBoxLayout()
        footer.setSpacing(8)
        self._reset_defaults_button = QtWidgets.QPushButton("恢复默认")
        self._reset_defaults_button.setObjectName("iiSecondaryBtn")
        self._reset_defaults_button.setToolTip("将所有几何判据与三维显示选项重置为默认值")
        self._reset_defaults_button.clicked.connect(self.reset_default_settings)
        footer.addWidget(self._reset_defaults_button)
        footer.addStretch(1)
        self._apply_reanalyze_button = QtWidgets.QPushButton("应用并重新分析")
        self._apply_reanalyze_button.setObjectName("iiRun")
        self._apply_reanalyze_button.setToolTip("保存当前设置并立即重新分析")
        self._apply_reanalyze_button.clicked.connect(self._apply_and_reanalyze)
        footer.addWidget(self._apply_reanalyze_button)
        done = QtWidgets.QPushButton("完成")
        done.setObjectName("iiSecondaryBtn")
        done.setMinimumWidth(68)
        done.setDefault(True)
        done.clicked.connect(self._accept_settings)
        footer.addWidget(done)
        settings_layout.addLayout(footer)
        done.setFocus()

        chrome.finalize()
        for f in (*forms.values(), form):
            align_form_labels(f)

    def _threshold_changed(self, key, value):
        self._settings.thresholds[key] = float(value)
        self._update_dirty()

    def _occupancy_changed(self, _index):
        self._settings.occupancy_policy = str(self._occupancy_policy.currentData() or "auto")
        self._update_dirty()

    def _water_changed(self, text):
        self._settings.water_selection = str(text)
        self._update_dirty()

    def _apply_settings_theme(self, theme):
        if not getattr(self, "_settings_built", False) or self._settings_dialog is None:
            return
        apply_dialog_theme(self._settings_dialog, theme, extra_qss="QDialog#iiSettings QTabBar::tab {padding:6px 8px;}")

    def _language_combo_changed(self, index):
        code = self._language_combo.itemData(index)
        if code and code != get_language():
            set_language(code)

    def _sync_language_combo(self, code):
        if not getattr(self, "_settings_built", False):
            return
        idx = self._language_combo.findData(code)
        if idx >= 0 and idx != self._language_combo.currentIndex():
            prev = self._language_combo.blockSignals(True)
            try:
                self._language_combo.setCurrentIndex(idx)
            finally:
                self._language_combo.blockSignals(prev)

    def _accept_settings(self):
        if self._persistence_enabled():
            self.save_user_preferences()
        self.settings_dialog.accept()

    def _apply_and_reanalyze(self):
        if self._persistence_enabled():
            self.save_user_preferences()
        if self._settings_dialog is not None:
            self._settings_dialog.accept()
        if not getattr(self, "_busy", False):
            a, b = (box.currentText().strip() for box in self.selectors)
            if a and b:
                self.analyze()

    def _label_mode_changed(self, _index=0):
        mode = self._label_mode_val()
        if self._persistence_enabled():
            self.save_user_preferences()
        if self.result is not None:
            try:
                bridge.set_label_mode(self.result, mode)
            except Exception as error:
                self._notice("无法调整残基标签 · " + str(error))

    def _focus_display_changed(self, *_):
        mode = self._focus_mode_val()
        radius = self._focus_radius_val()
        lock = self._lock_camera_val()
        atom_labels = self._atom_labels_val()
        if self._persistence_enabled():
            self.save_user_preferences()
        if self.result is not None and not self._source_stale:
            try:
                notice = bridge.configure_focus(
                    self.result,
                    mode=mode,
                    radius=radius,
                    lock_camera=lock,
                    atom_labels=atom_labels,
                )
                if notice:
                    self._notice(notice)
            except Exception as error:
                options = bridge.focus_options(self.result)
                self._settings.focus_mode = options["mode"]
                self._settings.focus_radius = float(options["radius"])
                self._settings.lock_camera = bool(options["lock_camera"])
                self._settings.atom_labels = bool(options["atom_labels"])
                self._push_store_to_widgets()
                self._notice("无法调整局部展示 · " + str(error))

    def _line_width_changed(self, radius):
        self._settings.line_width = float(radius)
        if self._persistence_enabled():
            self.save_user_preferences()
        if self.result is not None:
            try:
                bridge.set_line_width(self.result, radius)
            except Exception as error:
                self._notice("无法调整指示线 · " + str(error))
