"""Comprehensive regressions for Stage B Main Shell Waves 1-4 overhaul."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

PACKAGE_DIR = Path(__file__).resolve().parents[1] / "interaction_inspector"

SHELL_FILES = (
    "ui.py",
    "dock.py",
    "workspace_ui.py",
    "focus_ui.py",
    "navigation.py",
    "targets.py",
    "pair_tree.py",
    "compact_cards.py",
    "project_ui.py",
    "export_ui.py",
    "settings_ui.py",
    "evidence.py",
    "advanced_tools.py",
)

try:
    from pymol import cmd
    from interaction_inspector.qt_compat import QtCore, QtWidgets, import_qt_submodule
    QtTest = import_qt_submodule("QtTest")
    from interaction_inspector import bridge, i18n, targets
    from interaction_inspector.controls import StyledCheckBox
    from interaction_inspector.engine import DEFAULTS
    from interaction_inspector.settings_ui import SettingsStore
    from interaction_inspector.theme import CONTROL_HEIGHT, PluginTheme
    from interaction_inspector.ui import Inspector
except ImportError:
    cmd = None
    QtWidgets = None


class ShellHygieneStaticTests(unittest.TestCase):
    """Pure-stdlib static checks on the 13 main shell modules."""

    def test_zero_legacy_event_filters_or_raw_checkboxes_in_shell_modules(self):
        for name in SHELL_FILES:
            text = (PACKAGE_DIR / name).read_text(encoding="utf-8")
            self.assertNotIn("install_fluent(", text, f"Legacy install_fluent left in {name}")
            self.assertNotIn("install_control_style(", text, f"Legacy install_control_style left in {name}")
            self.assertNotIn("QCheckBox(", text, f"Raw QCheckBox left in {name}; use StyledCheckBox")

    def test_dead_shell_symbols_deleted(self):
        targets_text = (PACKAGE_DIR / "targets.py").read_text(encoding="utf-8")
        self.assertNotIn("class LigandTargetDialog", targets_text)
        focus_text = (PACKAGE_DIR / "focus_ui.py").read_text(encoding="utf-8")
        self.assertNotIn("def open_review", focus_text)
        self.assertNotIn("review_dialog", focus_text)
        ui_text = (PACKAGE_DIR / "ui.py").read_text(encoding="utf-8")
        self.assertNotIn("scope_dialog", ui_text)
        self.assertNotIn("selection_bar", ui_text)
        self.assertNotIn("evidence_hint", ui_text)
        self.assertNotIn('getattr(self, "_focused"', ui_text)
        ws_text = (PACKAGE_DIR / "workspace_ui.py").read_text(encoding="utf-8")
        self.assertNotIn("selection_bar", ws_text)
        adv_text = (PACKAGE_DIR / "advanced_tools.py").read_text(encoding="utf-8")
        self.assertNotIn("compare_tool_button", adv_text)


def _make_rich_result(n_contacts=60):
    kinds = (
        "hbond", "hydrophobic", "salt_bridge", "water_bridge",
        "pi_stacking", "cation_pi", "halogen_bond", "metal_coordination",
    )
    atoms = {}
    interactions = []
    pairs = {}
    for i in range(n_contacts):
        r_idx = i % 20
        aid = f"m`{i * 3 + 1}"
        bid = f"m`{i * 3 + 2}"
        wid = f"m`{i * 3 + 3}"
        a_res = f"m/-/A/ASP {r_idx + 1}"
        b_res = "m/-/L/LIG 1"
        atoms[aid] = {"resn": "ASP", "resi": str(r_idx + 1), "name": "OD1", "chain": "A", "alt": ""}
        atoms[bid] = {"resn": "LIG", "resi": "1", "name": "N1", "chain": "L", "alt": ""}
        atoms[wid] = {"resn": "HOH", "resi": str(300 + i), "name": "O", "chain": "W", "alt": ""}
        kind = kinds[i % len(kinds)]
        dist = 2.7 + (i % 10) * 0.1
        row = {
            "type": kind,
            "status": "matched" if i % 2 == 0 else "candidate",
            "a_residue": a_res,
            "b_residue": b_res,
            "a_ids": [aid],
            "b_ids": [bid],
            "distance": dist,
            "angle": 155.0 if i % 2 == 0 else None,
            "donor_side": "A",
            "atom_pairs": [(aid, bid, dist)],
            "notes": "",
            "geometry": {
                "height_A": 3.4, "offset_A": 0.9, "ring_angle_deg": 12.0,
                "offset_on_A_A": 0.8, "offset_on_B_A": 0.9, "water_angle": 110.0,
                "leg_a": {"distance": 2.8, "angle": 160.0, "donor": "A", "status": "matched", "hydrogen_id": None},
                "leg_b": {"distance": 2.9, "angle": 158.0, "donor": "water", "status": "matched", "hydrogen_id": None},
                "metal_element": "ZN", "ligand_element": "N",
            },
            "a_charge_sign": -1,
            "b_charge_sign": 1,
            "subtype": "parallel",
            "cation_side": "B",
            "water_id": wid,
            "water_residue": f"m/-/W/HOH {300 + i}",
        }
        interactions.append(row)
        pairs[(a_res, b_res)] = pairs.get((a_res, b_res), 0) + 1
    return {
        "name": "overhaul_test",
        "selection_a": "m and chain A",
        "selection_b": "m and chain L",
        "requested_selection_a": "m and chain A",
        "requested_selection_b": "m and chain L",
        "state": 1,
        "parameters": dict(DEFAULTS, occupancy_policy="auto"),
        "overlap_mode": "auto",
        "water_selection": None,
        "interactions": interactions,
        "atoms": atoms,
        "atom_filter": {"A": {"selected": 80}, "B": {"selected": 16}},
        "summary": [{"a_residue": a, "b_residue": b, "count": c} for (a, b), c in pairs.items()],
        "warnings": ["未检测到显式氢原子，建议加氢复核。"],
        "clashes": [
            {"a_residue": "m/-/A/ASP 1", "b_residue": "m/-/L/LIG 1",
             "a_atom": "OD1", "b_atom": "N1", "distance": 1.32,
             "a_point": [0.0, 0.0, 0.0], "b_point": [0.0, 1.32, 0.0]},
        ],
        "covalent_bonds": [],
        "source_validation": {"status": "valid"},
    }


@unittest.skipIf(cmd is None or QtWidgets is None, "Native PyMOL/Qt runtime required")
class ShellOverhaulRuntimeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        cmd.reinitialize()
        i18n.set_language("zh_CN", persist=False)
        self._widgets = []

    def tearDown(self):
        i18n.set_language("zh_CN", persist=False)
        for w in reversed(self._widgets):
            try:
                for tname in ("display_timer", "source_timer", "debounce", "reflow", "_search_timer", "_prefs_save_timer"):
                    t = getattr(w, tname, None)
                    if t is not None:
                        t.stop()
                if hasattr(w, "ligand_diagram"):
                    w.ligand_diagram.cancel_layout()
                if hasattr(w, "_cancel_on_destroy"):
                    w._cancel_on_destroy()
                w.close()
                w.deleteLater()
            except RuntimeError:
                pass
        for _ in range(6):
            self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        cmd.reinitialize()

    def _make_panel(self, size=(420, 800)):
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        panel.display_timer.stop()
        panel.source_timer.stop()
        panel.resize(*size)
        panel.show()
        self._widgets.append(panel)
        for _ in range(6):
            self.app.processEvents()
        return panel

    def test_wave1_escape_focus_qtimer_leak_persistence_guard_and_slider_debounce(self):
        panel = self._make_panel()
        self.assertIsInstance(panel.auto_exclude_region, StyledCheckBox)
        self.assertFalse(hasattr(targets, "LigandTargetDialog"))
        self.assertFalse(hasattr(panel, "review_dialog"))
        self.assertFalse(hasattr(panel, "selection_bar"))
        self.assertFalse(hasattr(panel, "scope_dialog"))
        self.assertFalse(hasattr(panel, "evidence_hint"))
        # Persistence disabled: evidenceHeight starts at 0 and is never written
        self.assertEqual(panel._evidence_height, 0)

        # QTimer leak check across 5x _reset_result_ui()
        timer_before = len(panel.findChildren(QtCore.QTimer))
        ws_timer_id = id(panel._workspace_timer)
        for _ in range(5):
            panel._reset_result_ui()
        self.assertEqual(len(panel.findChildren(QtCore.QTimer)), timer_before)
        self.assertEqual(id(panel._workspace_timer), ws_timer_id)

        # Esc exits focus mode when self._overview is active
        res = _make_rich_result(16)
        panel._display_result(res, scene=False)
        panel._set_evidence([0], 0, False)
        panel._overview = (cmd.get_view(), 1)
        panel._focused_key = panel._current_key()
        panel._focused_indices = (0,)
        panel._escape_focus()
        self.assertIsNone(panel._overview)

        # Expanded detail enforces >= 180px floor even if _evidence_height was stale
        panel._evidence_height = 121
        panel._evidence_collapsed = False
        panel._set_evidence([0], 0, False)
        panel._size_evidence()
        self.app.processEvents()
        self.assertGreaterEqual(panel.evidence_zone.minimumHeight(), 180)
        self.assertGreaterEqual(panel.split.sizes()[1], 180)

        # Dragging pocket_transparency_slider does NOT materialize SettingsDialog or sync per tick
        self.assertFalse(panel._settings_built)
        with patch.object(panel, "save_user_preferences") as saver:
            for pct in range(10, 70, 5):
                panel.pocket_transparency_slider.setValue(pct)
            self.assertFalse(panel._settings_built)
            self.assertEqual(saver.call_count, 0)
            self.assertEqual(panel._settings.pocket_transparency, 65)

    def test_wave2_zero_per_widget_qss_and_debounced_search_zero_retranslate(self):
        panel = self._make_panel((440, 860))
        res = _make_rich_result(60)
        panel._display_result(res, scene=False)
        panel._set_evidence([0], 0, False)
        _ = panel.detail  # Materialize EvidencePanel too
        self.app.processEvents()

        # Shell sub-widgets execute 0 setStyleSheet() calls during refresh_theme()
        qss_targets = []
        orig_set_qss = QtWidgets.QWidget.setStyleSheet

        def spy(widget, qss):
            qss_targets.append(widget.objectName() or type(widget).__name__)
            return orig_set_qss(widget, qss)

        with patch.object(QtWidgets.QWidget, "setStyleSheet", spy), \
             patch("interaction_inspector.ui.host_background", return_value="#f4f5f7"):
            panel.refresh_theme()
        for forbidden in ("iiKind", "iiKindAll", "iiKindMore", "evidencePanel", "evidenceSummary",
                          "evidenceEndpoints", "evidenceSaltGrid", "iiPairTree", "iiViewNavigation",
                          "iiFilterSummary", "iiAutoExclude"):
            self.assertNotIn(forbidden, qss_targets)

        # Idle display_timer does not poll host_background()
        with patch("interaction_inspector.ui.host_background", side_effect=AssertionError("idle theme poll!")):
            panel._refresh_display()
        self.assertEqual(panel.display_timer.interval(), 1000)

        # 6-char interactive search in en_US debounces to 1 set_row_filter and 0 retranslate_widget_tree calls
        i18n.set_language("en_US", persist=False)
        self.app.processEvents()
        retrans = []
        row_filters = []
        with patch("interaction_inspector.ui.retranslate_widget_tree", side_effect=lambda *a, **k: retrans.append(1)), \
             patch.object(bridge, "set_row_filter", side_effect=lambda *a, **k: row_filters.append(1)):
            panel.residue_search.setFocus()
            QtTest.QTest.keyClicks(panel.residue_search, "ASP10")
            self.assertEqual(len(row_filters), 0)
            QtTest.QTest.qWait(120)
            for _ in range(6):
                self.app.processEvents()
        self.assertEqual(len(retrans), 0)
        self.assertEqual(len(row_filters), 1)

    def test_wave3_en_us_dock_fit_dynamic_chips_warnings_clash_wide_split_and_export(self):
        panel = self._make_panel((400, 760))
        res = _make_rich_result(64)
        panel._display_result(res, scene=False)
        panel._set_evidence([0], 0, False)
        i18n.set_language("en_US", persist=False)
        for _ in range(6):
            self.app.processEvents()

        # Icon-only 30x30 filter_button reclaims width; inline 1-click ViewNav & 1-row CompactCards in en_US
        self.assertTrue(panel.filter_button.property("iconOnly"))
        self.assertEqual(panel.filter_button.width(), CONTROL_HEIGHT)
        self.assertEqual(panel.filter_button.height(), CONTROL_HEIGHT)
        self.assertFalse(panel.view_navigation.is_compact)
        self.assertLessEqual(panel.cards.height(), 26)
        self.assertEqual(panel.panel_scroll.verticalScrollBar().maximum(), 0)
        self.assertEqual(panel.split.orientation(), QtCore.Qt.Vertical)

        # Clash panel lives inside Warnings tab (not exterior chrome)
        self.assertTrue(panel.warnings.isAncestorOf(panel.clash_panel))
        panel.tabs.setCurrentWidget(panel.warnings)
        self.assertIs(panel.tabs.currentWidget(), panel.warnings)
        self.assertFalse(panel.clash_panel.isHidden())
        panel.tabs.setCurrentWidget(panel.summary)

        # Wide screen (>=760px) switches to Horizontal master-detail and lifts [:3] chip cap
        panel.resize(1100, 700)
        panel._size_evidence()
        for _ in range(6):
            self.app.processEvents()
        self.assertEqual(panel.split.orientation(), QtCore.Qt.Horizontal)
        visible_chips = sum(1 for btn in panel.cards.filters.values() if btn.isVisible())
        self.assertGreater(visible_chips, 3)

        # HTML report action unified in footer Export menu
        self.assertIn(panel.project_report_action, panel.export_menu.actions())

    def test_wave4_settings_store_and_modeless_single_column_dialog(self):
        with TemporaryDirectory() as tmp:
            ini = Path(tmp) / "store.ini"
            qs = QtCore.QSettings(str(ini), QtCore.QSettings.IniFormat)
            st = SettingsStore()
            st.thresholds["hbond_distance"] = 3.15
            st.occupancy_policy = "strict"
            st.line_width = 0.12
            st.label_mode = "all"
            st.focus_mode = "contact"
            st.atom_labels = False
            st.lock_camera = True
            st.pocket_transparency = 60
            st.save(qs)

            st2 = SettingsStore()
            st2.load(QtCore.QSettings(str(ini), QtCore.QSettings.IniFormat))
            self.assertAlmostEqual(st2.thresholds["hbond_distance"], 3.15)
            self.assertEqual(st2.occupancy_policy, "strict")
            self.assertAlmostEqual(st2.line_width, 0.12)
            self.assertEqual(st2.label_mode, "all")
            self.assertEqual(st2.focus_mode, "contact")
            self.assertFalse(st2.atom_labels)
            self.assertTrue(st2.lock_camera)
            self.assertEqual(st2.pocket_transparency, 60)

        panel = self._make_panel((440, 800))
        self.assertIsInstance(panel.focus_radius, float)
        self.assertEqual(panel.focus_radius, 5.0)
        i18n.set_language("en_US", persist=False)
        panel._open_settings_dialog()
        dlg = panel.settings_dialog
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        self._widgets.append(dlg)
        for _ in range(6):
            self.app.processEvents()
        self.assertFalse(dlg.isModal())
        self.assertIsInstance(panel.lock_camera, StyledCheckBox)
        # All 5 tabs use 1-column QFormLayout (no 2-column QGridLayout blowout)
        tw = dlg.findChild(QtWidgets.QTabWidget)
        self.assertIsNotNone(tw)
        for i in range(tw.count()):
            self.assertIsInstance(tw.widget(i).layout(), QtWidgets.QFormLayout)
        if self.app.platformName() != "offscreen":
            self.assertLessEqual(dlg.minimumSizeHint().width(), 440)
        else:
            self.assertLess(dlg.minimumSizeHint().width(), 680)
        self.assertEqual(panel.apply_reanalyze_button.text(), "Apply and Re-analyze")

        # Clicking "Apply and Re-analyze" invokes analyze() in 1 click when targets are populated
        panel.selectors[0].setCurrentText("rec")
        panel.selectors[1].setCurrentText("lig")
        panel._sync_settings_apply_button()
        self.assertTrue(panel.apply_reanalyze_button.isEnabled())
        with patch.object(panel, "analyze") as runner:
            panel.apply_reanalyze_button.click()
            runner.assert_called_once()

    def test_preanalysis_ensemble_launch_from_valid_targets(self):
        cmd.fragment("ala", "ens_rec")
        cmd.alter("ens_rec", "chain='A'")
        cmd.fragment("benzene", "ens_lig")
        cmd.alter("ens_lig", "resn='UNL'")
        cmd.translate([3.5, 0.0, 0.0], "ens_lig")
        panel = self._make_panel((420, 760))
        self.assertIsNone(panel.result)
        self.assertTrue(panel.run_button.isEnabled())
        self.assertTrue(panel.ensemble_action.isEnabled())
        panel.open_ensemble()
        ens = panel._tool_dialogs.get("ensemble")
        self.assertIsNotNone(ens)
        self._widgets.append(ens)
        self.assertTrue(ens.isVisible())


if __name__ == "__main__":
    unittest.main()
