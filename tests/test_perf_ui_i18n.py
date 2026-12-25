"""Performance, lazy-construction, subtree-filter, and O(1) i18n guardrails."""

import os
import re
import time
import unittest

from interaction_inspector import i18n

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

try:
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets
    from interaction_inspector.ensemble_dialog import EnsembleDialog
    from interaction_inspector.fingerprint_dialog import FingerprintDialog
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.ui import Inspector
except ImportError:
    QtCore = QtWidgets = Inspector = FingerprintDialog = EnsembleDialog = PluginTheme = None


_ZH_RE = re.compile(r"[\u4e00-\u9fff]")


def _make_synthetic_result(n_contacts=3000):
    atoms = {}
    interactions = []
    summary_pairs = {}
    for i in range(n_contacts):
        r_idx = i % 150
        aid = f"m`{i * 2 + 1}"
        bid = f"m`{i * 2 + 2}"
        a_res = f"m/-/A/ASP {r_idx + 1}"
        b_res = f"m/-/L/LIG {1 + (i % 3)}"
        atoms[aid] = {"resn": "ASP", "resi": str(r_idx + 1), "name": "OD1", "chain": "A"}
        atoms[bid] = {"resn": "LIG", "resi": str(1 + (i % 3)), "name": "N1", "chain": "L"}
        kind = "hbond" if i % 3 else "hydrophobic"
        dist = 2.6 + (i % 18) * 0.08
        if kind == "hbond":
            row = {
                "type": "hbond",
                "status": "matched" if i % 2 == 0 else "candidate",
                "a_residue": a_res,
                "b_residue": b_res,
                "a_ids": [aid],
                "b_ids": [bid],
                "distance": dist,
                "angle": 152.0 if i % 2 == 0 else None,
                "donor_side": "A" if i % 2 == 0 else None,
                "atom_pairs": [(aid, bid, dist)],
                "notes": "",
            }
        else:
            row = {
                "type": "hydrophobic",
                "status": "matched",
                "a_residue": a_res,
                "b_residue": b_res,
                "a_ids": [aid],
                "b_ids": [bid],
                "distance": dist,
                "atom_pairs": [(aid, bid, dist)],
                "notes": "",
            }
        interactions.append(row)
        summary_pairs[(a_res, b_res)] = summary_pairs.get((a_res, b_res), 0) + 1
    summary = [
        {"a_residue": a, "b_residue": b, "count": cnt}
        for (a, b), cnt in summary_pairs.items()
    ]
    return {
        "name": "perf_test",
        "selection_a": "m and chain A",
        "selection_b": "m and chain L",
        "requested_selection_a": "m and chain A",
        "requested_selection_b": "m and chain L",
        "state": 1,
        "parameters": {
            "hbond_distance": 3.5, "hbond_angle": 120.0,
            "hydrophobic_distance": 4.0, "salt_distance": 5.5,
            "ring_distance": 5.5, "ring_angle": 30.0, "ring_offset": 2.0,
            "cation_pi_distance": 6.0, "cation_pi_offset": 2.0,
            "water_distance": 3.5, "water_min_angle": 75.0, "water_max_angle": 165.0,
            "halogen_distance": 3.8, "halogen_angle": 140.0, "metal_distance": 2.8,
            "occupancy_policy": "auto",
        },
        "overlap_mode": "auto",
        "water_selection": None,
        "interactions": interactions,
        "atoms": atoms,
        "summary": summary,
        "warnings": ["示例提示：供体缺少显式氢原子。"],
        "clashes": [],
        "covalent_bonds": [],
        "scopes": {},
        "source_validation": {"status": "valid"},
    }


class I18nCorePerfTests(unittest.TestCase):
    def tearDown(self):
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def test_trf_parity_and_cache_retained_across_language_switches(self):
        i18n.set_language("zh_CN", persist=False)
        self.assertEqual(i18n.trf("{} 对疏水原子", 3), "3 对疏水原子")
        self.assertEqual(i18n.trf("原始记录 {}", 7), "原始记录 7")

        i18n.set_language("en_US", persist=False)
        en_hydro = i18n.trf("{} 对疏水原子", 3)
        en_src = i18n.trf("原始记录 {}", 7)
        en_warn = i18n.trf("{} 条提示", 4)
        self.assertFalse(_ZH_RE.search(en_hydro), en_hydro)
        self.assertFalse(_ZH_RE.search(en_src), en_src)
        self.assertFalse(_ZH_RE.search(en_warn), en_warn)
        self.assertIn("3", en_hydro)
        self.assertIn("7", en_src)
        self.assertIn("4", en_warn)

        # Fallback placeholder preservation
        en_fb = i18n.trf("残基距离 {dist:.2f} Å", dist=2.45)
        self.assertIn("2.45", en_fb)

        # Cache must NOT be wiped on set_language()
        _ = i18n.tr("氢键")
        before = i18n._translate_cached.cache_info().currsize
        self.assertGreater(before, 0)
        i18n.set_language("zh_CN", persist=False)
        i18n.set_language("en_US", persist=False)
        after = i18n._translate_cached.cache_info().currsize
        self.assertGreaterEqual(after, before)

    def test_cold_catalog_load_is_lazy_and_fast(self):
        i18n.set_language("en_US", persist=False)
        i18n._catalogs.clear()
        i18n._translate_cached.cache_clear()
        t0 = time.perf_counter()
        catalog = i18n._load_catalog("en_US")
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        self.assertLess(elapsed_ms, 25.0, f"Cold _load_catalog('en_US') took {elapsed_ms:.1f} ms")
        # No regex should be eagerly compiled at load time
        compiled_now = sum(1 for rx in catalog["patterns"]._compiled if rx is not None)
        self.assertEqual(compiled_now, 0)
        # Translating one pattern compiles only the touched candidate(s)
        self.assertEqual(i18n.tr("已用 1.2 秒"), "Elapsed 1.2 s")
        compiled_after = sum(1 for rx in catalog["patterns"]._compiled if rx is not None)
        self.assertGreaterEqual(compiled_after, 1)
        self.assertLess(compiled_after, 10)

    def test_constants_module_is_qt_free(self):
        import subprocess
        import sys
        from pathlib import Path
        out = subprocess.check_output(
            [
                sys.executable,
                "-c",
                "from interaction_inspector import constants; import sys; "
                "assert 'PyQt5' not in sys.modules and 'PyQt6' not in sys.modules; "
                "assert len(constants.KINDS) == 8; "
                "assert constants._short_residue('m/-/A/ASP 9') == 'A:ASP9'; "
                "print('ok')",
            ],
            cwd=str(Path(__file__).resolve().parents[1]),
            text=True,
            timeout=15,
        )
        self.assertEqual(out.strip(), "ok")

    def test_all_compiled_patterns_preserve_anchor_matches(self):
        catalog = i18n._load_catalog("en_US")
        self.assertGreater(len(catalog["patterns"]), 100)
        for rx, _repl, anchors in catalog["patterns"]:
            self.assertIsInstance(anchors, tuple)
            # Every anchored CJK token must not be whitespace-only
            for a in anchors:
                self.assertTrue(len(a.strip()) >= 1)


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt required")
class UiAndEventPerfTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def tearDown(self):
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)
        self.app.processEvents()

    def _clean(self, widget):
        try:
            widget.close()
        except Exception:
            pass
        widget.deleteLater()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.app.processEvents()

    def test_lazy_construction_and_3000_row_contacts_tab_switch(self):
        insp = Inspector()
        self.addCleanup(self._clean, insp)
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        insp.resize(400, 820)
        insp.show()
        self.app.processEvents()

        # Lazy subdialogs/panes must not be eagerly constructed on boot
        self.assertFalse(insp._settings_built)
        self.assertIsNone(insp._detail_panel)

        res = _make_synthetic_result(3000)
        insp._commit_result(res)
        self.app.processEvents()
        self.assertEqual(insp.contacts.rowCount(), 3000)
        self.assertEqual(insp.contacts.item(0, 0).data(QtCore.Qt.UserRole + 1), insp.visible_indices[0])

        # Switching to Contacts tab must NOT re-rebuild and must take < 50 ms
        t0 = time.perf_counter()
        insp.tabs.setCurrentWidget(insp.contacts)
        self.app.processEvents()
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        self.assertLess(elapsed_ms, 50.0, f"Contacts 3000-row tab switch took {elapsed_ms:.1f} ms")
        # 3-column VirtualContactsTable keeps distance column compact (66-84px)
        self.assertGreaterEqual(insp.contacts.columnWidth(2), 66)
        self.assertLessEqual(insp.contacts.columnWidth(2), 84)

        # Numeric sort must still work and keep source_index intact
        insp.contacts.sortItems(2, QtCore.Qt.DescendingOrder)
        top_dist = float(insp.contacts.item(0, 2).text())
        bot_dist = float(insp.contacts.item(2999, 2).text())
        self.assertGreaterEqual(top_dist, bot_dist)

        # Warnings header sync stays accurate without full rebuild
        insp.tabs.setCurrentWidget(insp.warnings)
        self.assertIn("1", insp.result_label.text())

        # Switching to InteractionMap ensures deferred layout builds on reveal
        self.assertTrue(getattr(insp.interaction_map, "_deferred_layout", False))
        insp.tabs.setCurrentWidget(insp.interaction_map)
        self.app.processEvents()
        self.assertFalse(getattr(insp.interaction_map, "_deferred_layout", True))

        # materialize_all builds settings dialog and detail panel cleanly
        insp.materialize_all()
        self.assertTrue(insp._settings_built)
        self.assertIsNotNone(insp._detail_panel)

    def test_foreign_widget_100k_event_overhead_and_host_style_untouched(self):
        foreign = QtWidgets.QWidget()
        self.addCleanup(self._clean, foreign)

        # Measure bare Qt event dispatch baseline
        pos = QtCore.QPointF(1.0, 1.0)
        t0 = time.perf_counter()
        for _ in range(100_000):
            ev = QtGui.QMouseEvent(
                QtCore.QEvent.MouseMove, pos,
                QtCore.Qt.NoButton, QtCore.Qt.NoButton, QtCore.Qt.NoModifier,
            )
            self.app.sendEvent(foreign, ev)
        baseline_s = max(1e-6, time.perf_counter() - t0)

        style_before = self.app.style()
        insp = Inspector()
        self.addCleanup(self._clean, insp)
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        insp.show()
        insp.settings_dialog.show()
        insp.settings_dialog.hide()

        ens = EnsembleDialog(selection_a="none", selection_b="none", theme=PluginTheme("#2b2e34"))
        self.addCleanup(self._clean, ens)
        ens.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        ens.show()
        ens.hide()
        self.app.processEvents()

        self.assertIs(self.app.style(), style_before)
        self.assertIsNone(i18n._app_filter)

        t1 = time.perf_counter()
        for _ in range(100_000):
            ev = QtGui.QMouseEvent(
                QtCore.QEvent.MouseMove, pos,
                QtCore.Qt.NoButton, QtCore.Qt.NoButton, QtCore.Qt.NoModifier,
            )
            self.app.sendEvent(foreign, ev)
        with_plugin_s = time.perf_counter() - t1
        ratio = with_plugin_s / baseline_s
        self.assertLess(
            ratio, 2.0,
            f"Foreign widget 100k dispatch ratio too high: {ratio:.2f}x ({with_plugin_s*1000:.1f}ms vs {baseline_s*1000:.1f}ms)",
        )

    def test_live_language_switch_speed_and_materialized_parity(self):
        insp = Inspector()
        self.addCleanup(self._clean, insp)
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        insp.show()
        res = _make_synthetic_result(600)
        insp._commit_result(res)
        insp.materialize_all()
        self.app.processEvents()

        # Warm catalog first, then time live switch
        i18n.set_language("en_US", persist=False)
        self.app.processEvents()
        i18n.set_language("zh_CN", persist=False)
        self.app.processEvents()

        t0 = time.perf_counter()
        i18n.set_language("en_US", persist=False)
        self.app.processEvents()
        switch_ms = (time.perf_counter() - t0) * 1000.0
        self.assertLess(switch_ms, 500.0, f"Live zh_CN->en_US switch took {switch_ms:.1f} ms")
        self.assertFalse(_ZH_RE.search(insp.contacts.horizontalHeaderItem(1).text()))
        self.assertFalse(_ZH_RE.search(insp.result_label.text()))
        self.assertFalse(_ZH_RE.search(insp.settings_dialog.windowTitle()))

    def test_lazy_detail_and_mapping_dialog_no_leaks_and_force_guard(self):
        from unittest.mock import patch
        from interaction_inspector import ui as ui_mod

        insp = Inspector()
        self.addCleanup(self._clean, insp)
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        insp.show()
        i18n.set_language("en_US", persist=False)
        self.app.processEvents()
        # Materialize lazy detail AFTER switching to English — must have 0 CJK leaks
        insp.materialize_all()
        self.app.processEvents()
        for lbl in insp.detail.findChildren(QtWidgets.QLabel):
            self.assertFalse(_ZH_RE.search(lbl.text()), lbl.text())
        self.assertFalse(_ZH_RE.search(insp.detail.copy.text()))
        self.assertFalse(_ZH_RE.search(insp.detail.copy.toolTip()))

        # FingerprintDialog folds mapping/audit into tab 3 (zero nested QDialogs) and lazy-builds it
        fp = FingerprintDialog(records=[], theme=PluginTheme("#2b2e34"))
        self.addCleanup(self._clean, fp)
        self.assertEqual(len(fp.findChildren(QtWidgets.QDialog)), 0)
        self.assertFalse(fp._mapping_built)
        pane = fp.mapping_dialog
        self.assertTrue(fp._mapping_built)
        self.assertEqual(len(fp.findChildren(QtWidgets.QDialog)), 0)
        fp.materialize_all()
        self.assertEqual(len(fp.findChildren(QtWidgets.QDialog)), 0)
        self.assertIs(fp.mapping_dialog, pane)

        # _check_structure forwards fast=True when polling and fast=False when force=True
        insp.result = {"source_validation": {"status": "valid"}}
        insp._source_guard = object()
        insp._source_stale = False
        calls = []
        with patch.object(ui_mod, "check_signature", side_effect=lambda g, fast=False: calls.append(fast) or (True, "")):
            insp._check_structure(force=False)
            insp._check_structure(force=True)
        self.assertEqual(calls, [True, False])


if __name__ == "__main__":
    unittest.main()
