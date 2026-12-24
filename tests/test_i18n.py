"""Regression tests for multi-language (i18n) support and live switching."""

import json
import os
from pathlib import Path
import re
import tempfile
import time
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

try:
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets, import_qt_submodule
except ImportError:
    QtCore = QtGui = QtWidgets = import_qt_submodule = None

try:
    import pymol  # noqa: F401
    HAS_PYMOL = True
except ImportError:
    HAS_PYMOL = False

from interaction_inspector import i18n

_ZH_RE = re.compile(r"[\u4e00-\u9fff]")


class I18nCoreTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(i18n.set_language, i18n.DEFAULT_LANGUAGE, persist=False)
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def test_default_language_is_zh_cn_and_identity_passthrough(self):
        self.assertEqual(i18n.get_language(), "zh_CN")
        self.assertTrue(i18n.is_default_language())
        self.assertFalse(i18n.is_english())
        self.assertEqual(i18n.tr("相互作用分析"), "相互作用分析")
        self.assertEqual(i18n.tr("氢键"), "氢键")

    def test_available_languages_lists_zh_and_en(self):
        langs = dict(i18n.available_languages())
        self.assertIn("zh_CN", langs)
        self.assertIn("en_US", langs)
        self.assertEqual(langs["zh_CN"], "简体中文")
        self.assertEqual(langs["en_US"], "English")

    def test_en_us_catalog_is_valid_json_and_all_patterns_compile(self):
        path = Path(i18n.__file__).resolve().parent / "locales" / "en_US.json"
        data = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(data["_meta"]["code"], "en_US")
        self.assertTrue(data["exact"])
        for pat, _repl in data["patterns"]:
            re.compile(pat)

    def test_pure_python_i18n_import_does_not_load_qt(self):
        import subprocess
        import sys
        out = subprocess.check_output(
            [
                sys.executable,
                "-c",
                "import interaction_inspector.i18n, sys; "
                "assert 'PyQt5' not in sys.modules and 'PyQt6' not in sys.modules; "
                "print('ok')",
            ],
            cwd=str(Path(__file__).resolve().parents[1]),
            text=True,
            timeout=15,
        )
        self.assertEqual(out.strip(), "ok")

    def test_en_us_catalog_has_no_unescaped_ampersands_and_fixes_spacing(self):
        path = Path(i18n.__file__).resolve().parent / "locales" / "en_US.json"
        data = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual([k for k, v in data["exact"].items() if "&" in v], [])
        self.assertEqual([p for p, r in data["patterns"] if "&" in r], [])
        self.assertEqual([k for k, v in data["phrases"] if "&" in v], [])
        i18n.set_language("en_US", persist=False)
        self.assertEqual(i18n.tr("A受体"), "A Receptor")
        self.assertEqual(i18n.tr("B配体"), "B Ligand")
        self.assertEqual(i18n.tr("← 返回"), "← Back")
        self.assertNotIn("&", i18n.tr("显示类型图例与简洁端点说明"))
        self.assertNotIn("&", i18n.tr("应用出版级光照与轮廓预设（可逆，不修改当前视图）"))
        self.assertEqual(i18n.tr("应用并重新分析"), "Apply and Re-analyze")
        self.assertEqual(i18n.tr("位点对应与核查"), "Site Mapping and Audit")
        self.assertEqual(i18n.tr("图表选项"), "Chart Options")

    def test_tr_translates_exact_patterns_and_composed_segments_in_english(self):
        i18n.set_language("en_US", persist=False)
        self.assertTrue(i18n.is_english())
        self.assertEqual(i18n.tr("相互作用分析"), "Interaction Inspector")
        self.assertEqual(i18n.tr("氢键"), "H-Bond")
        self.assertEqual(i18n.tr("3 体系"), "3 Systems")
        self.assertEqual(i18n.tr("已用 1.2 秒"), "Elapsed 1.2 s")
        composed = i18n.tr("打开时的图形快照 · demo · 紧凑总览 · 4 / 4 条 · 3 处残基结构")
        self.assertFalse(_ZH_RE.search(composed), f"Unexpected CJK in: {composed!r}")


def _scan_widget_cjk_leaks(widget, tag):
    leaks = []
    widgets = [widget] + list(widget.findChildren(QtWidgets.QWidget))
    seen_menus = set()

    def check(w, kind, val):
        if isinstance(val, str) and _ZH_RE.search(val):
            leaks.append((tag, type(w).__name__, kind, val))

    def scan_menu(menu):
        if menu is None or id(menu) in seen_menus or menu.property("_ii_skip_i18n"):
            return
        seen_menus.add(id(menu))
        check(menu, "mtitle", menu.title())
        for act in menu.actions():
            if act.property("_ii_skip_i18n"):
                continue
            check(act, "action", act.text())
            if isinstance(act, QtWidgets.QWidgetAction) and act.defaultWidget() is not None:
                leaks.extend(_scan_widget_cjk_leaks(act.defaultWidget(), tag))
            if act.menu() is not None:
                scan_menu(act.menu())

    for w in widgets:
        if w.property("_ii_skip_i18n"):
            continue
        check(w, "wtitle", w.windowTitle())
        if isinstance(w, QtWidgets.QGroupBox):
            check(w, "gtitle", w.title())
        elif isinstance(w, QtWidgets.QLabel):
            check(w, "text", w.text())
        elif isinstance(w, QtWidgets.QAbstractButton):
            check(w, "text", w.fullText() if hasattr(w, "fullText") else w.text())
            if hasattr(w, "menu") and w.menu() is not None:
                scan_menu(w.menu())
        elif isinstance(w, QtWidgets.QLineEdit):
            check(w, "ph", w.placeholderText())
            check(w, "val", w.text())
        elif isinstance(w, QtWidgets.QPlainTextEdit):
            check(w, "plain", w.toPlainText())
        elif isinstance(w, QtWidgets.QTextBrowser):
            check(w, "browser", w.toPlainText())
        elif isinstance(w, QtWidgets.QTabWidget):
            for i in range(w.count()):
                check(w, f"tab_{i}", w.tabText(i))
                check(w, f"tabtip_{i}", w.tabToolTip(i))
        elif isinstance(w, QtWidgets.QComboBox):
            for i in range(w.count()):
                check(w, f"cb_{i}", w.itemText(i))
        elif isinstance(w, QtWidgets.QListWidget):
            for i in range(w.count()):
                it = w.item(i)
                if it is not None:
                    check(w, f"list_{i}", it.text())
                    check(w, f"listtip_{i}", it.toolTip())
        elif isinstance(w, QtWidgets.QTableWidget):
            for c in range(w.columnCount()):
                hdr = w.horizontalHeaderItem(c)
                if hdr is not None:
                    check(w, f"hdr_{c}", hdr.text())
            for r in range(w.rowCount()):
                for c in range(w.columnCount()):
                    cell = w.item(r, c)
                    if cell is not None:
                        check(w, f"cell_{r}_{c}", cell.text())
                        check(w, f"celltip_{r}_{c}", cell.toolTip())
        elif isinstance(w, QtWidgets.QTableView):
            model = w.model()
            if model is not None:
                cols = min(model.columnCount(), 50)
                rows = min(model.rowCount(), 50)
                for c in range(cols):
                    check(w, f"vhdr_{c}", model.headerData(c, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole))
                for r in range(rows):
                    for c in range(min(cols, 20)):
                        idx = model.index(r, c)
                        check(w, f"vcell_{r}_{c}", model.data(idx, QtCore.Qt.DisplayRole))
                        check(w, f"vcelltip_{r}_{c}", model.data(idx, QtCore.Qt.ToolTipRole))
        elif isinstance(w, QtWidgets.QTreeWidget):
            hdr = w.headerItem()
            if hdr is not None:
                for c in range(w.columnCount()):
                    check(w, f"hdr_{c}", hdr.text(c))
            stack = [w.topLevelItem(i) for i in range(w.topLevelItemCount())]
            while stack:
                node = stack.pop()
                if node is None:
                    continue
                for c in range(w.columnCount()):
                    check(w, f"tree_c{c}", node.text(c))
                    check(w, f"treetip_c{c}", node.toolTip(c))
                for k in range(node.childCount()):
                    stack.append(node.child(k))
        elif isinstance(w, QtWidgets.QMenu):
            scan_menu(w)
        for act in QtWidgets.QWidget.actions(w):
            if act.property("_ii_skip_i18n"):
                continue
            check(act, "action", act.text())
            if act.menu() is not None:
                scan_menu(act.menu())
    return leaks


@unittest.skipIf(QtWidgets is None, "Qt runtime required")
class I18nPureQtHardeningTests(unittest.TestCase):
    """Pure-Qt i18n tests that run on both standalone PyQt5/PyQt6 and PyMOL."""

    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.addCleanup(i18n.set_language, i18n.DEFAULT_LANGUAGE, persist=False)
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def _cleanup_widget(self, w):
        try:
            w.close()
            w.deleteLater()
        except RuntimeError:
            pass
        for _ in range(4):
            self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def test_table_sorting_safe_retranslation_and_lossless_item_tooltip_roundtrip(self):
        container = QtWidgets.QWidget()
        self.addCleanup(self._cleanup_widget, container)
        layout = QtWidgets.QVBoxLayout(container)

        # QTableWidget with sorting enabled
        table = QtWidgets.QTableWidget(2, 2, container)
        table.setHorizontalHeaderLabels(["类型", "说明"])
        table.horizontalHeaderItem(0).setToolTip("相互作用类型")
        table.horizontalHeaderItem(1).setToolTip("几何证据说明")
        rows_data = [
            ("氢键", "氢键供体与受体", "符合判据", "满足距离与角度条件"),
            ("卤键", "卤键供体与受体", "候选", "缺显式氢或需复核"),
        ]
        for r, (c0, t0, c1, t1) in enumerate(rows_data):
            it0 = QtWidgets.QTableWidgetItem(c0)
            it0.setToolTip(t0)
            it1 = QtWidgets.QTableWidgetItem(c1)
            it1.setToolTip(t1)
            table.setItem(r, 0, it0)
            table.setItem(r, 1, it1)
        table.setSortingEnabled(True)
        table.sortItems(0, QtCore.Qt.AscendingOrder)
        layout.addWidget(table)

        # QListWidget with Chinese text and tooltip
        lst = QtWidgets.QListWidget(container)
        li = QtWidgets.QListWidgetItem("金属配位")
        li.setToolTip("排除 · 不支持的元素")
        lst.addItem(li)
        layout.addWidget(lst)

        # QTreeWidget with header & nested child tooltips
        tree = QtWidgets.QTreeWidget(container)
        tree.setHeaderLabels(["类型", "状态"])
        tree.headerItem().setToolTip(0, "相互作用类型")
        tree.headerItem().setToolTip(1, "候选接触")
        top = QtWidgets.QTreeWidgetItem(["盐桥", "符合判据"])
        top.setToolTip(0, "正负电荷中心")
        top.setToolTip(1, "满足距离与角度条件")
        child = QtWidgets.QTreeWidgetItem(["水桥", "候选"])
        child.setToolTip(0, "单水桥示意")
        top.addChild(child)
        tree.addTopLevelItem(top)
        layout.addWidget(tree)

        before_pairs = [(table.item(r, 0).text(), table.item(r, 1).text()) for r in range(2)]
        before_tips = [(table.item(r, 0).toolTip(), table.item(r, 1).toolTip()) for r in range(2)]

        # Switch to English
        i18n.set_language("en_US", persist=False)
        i18n.retranslate_widget_tree(container)
        self.assertTrue(table.isSortingEnabled())
        self.assertEqual(_scan_widget_cjk_leaks(container, "PureQtItems"), [])
        self.assertFalse(_ZH_RE.search(table.horizontalHeaderItem(0).toolTip()))
        self.assertFalse(_ZH_RE.search(tree.headerItem().toolTip(0)))
        self.assertFalse(_ZH_RE.search(li.toolTip()))

        # Switch back to Chinese -> lossless restoration of text, row pairing, and tooltips
        i18n.set_language("zh_CN", persist=False)
        i18n.retranslate_widget_tree(container)
        self.assertTrue(table.isSortingEnabled())
        after_pairs = [(table.item(r, 0).text(), table.item(r, 1).text()) for r in range(2)]
        after_tips = [(table.item(r, 0).toolTip(), table.item(r, 1).toolTip()) for r in range(2)]
        self.assertEqual(sorted(after_pairs), sorted(before_pairs))
        self.assertEqual(sorted(after_tips), sorted(before_tips))
        self.assertEqual(table.horizontalHeaderItem(0).toolTip(), "相互作用类型")
        self.assertEqual(table.horizontalHeaderItem(1).toolTip(), "几何证据说明")
        self.assertEqual(li.text(), "金属配位")
        self.assertEqual(li.toolTip(), "排除 · 不支持的元素")
        self.assertEqual(tree.headerItem().toolTip(0), "相互作用类型")
        self.assertEqual(tree.headerItem().toolTip(1), "候选接触")
        self.assertEqual(top.toolTip(0), "正负电荷中心")
        self.assertEqual(child.toolTip(0), "单水桥示意")

        # Updating a previously translated item to ASCII/numeric text or tooltip in en_US must NOT be clobbered
        i18n.set_language("en_US", persist=False)
        i18n.retranslate_widget_tree(container)
        cell = table.item(0, 0)
        cell.setText("42")
        cell.setToolTip("chain A and resi 10")
        i18n.retranslate_widget_tree(container)
        self.assertEqual(cell.text(), "42")
        self.assertEqual(cell.toolTip(), "chain A and resi 10")

    def test_live_binder_uses_single_top_level_filter_and_skips_layout_request(self):
        from unittest.mock import patch
        w = QtWidgets.QWidget()
        child = QtWidgets.QLabel("氢键", w)
        self.addCleanup(self._cleanup_widget, w)
        i18n.install_live_i18n(w)
        i18n.set_language("en_US", persist=False)
        self.assertEqual(child.text(), "H-Bond")
        calls = []
        with patch.object(i18n, "retranslate_widget_tree", side_effect=lambda obj: calls.append(obj)):
            for _ in range(5):
                self.app.sendEvent(w, QtCore.QEvent(QtCore.QEvent.LayoutRequest))
            self.app.processEvents()
        self.assertEqual(calls, [])

    def test_sync_prop_preserves_ascii_updates_in_english_mode(self):
        lbl = QtWidgets.QLabel("暂无接触")
        self.addCleanup(self._cleanup_widget, lbl)
        i18n.set_language("en_US", persist=False)
        i18n.retranslate_widget_tree(lbl)
        self.assertFalse(_ZH_RE.search(lbl.text()))
        # App code dynamically replaces the label with an ASCII/numeric value
        lbl.setText("42")
        i18n.retranslate_widget_tree(lbl)
        self.assertEqual(lbl.text(), "42")
        # Updating back to a new Chinese string still translates cleanly
        lbl.setText("氢键")
        i18n.retranslate_widget_tree(lbl)
        self.assertEqual(lbl.text(), "H-Bond")

    def test_virtual_table_model_refresh_i18n_clears_sticky_tooltips(self):
        from interaction_inspector.ui_widgets import _ContactsTableModel
        model = _ContactsTableModel(["A ↔ B", "类型", "距离 / Å"])
        model.set_rows([(["A:ASP1 ↔ L:LIG1", "氢键", "2.85"], "氢键供体与受体", "#4CC9DC", 0)])
        idx = model.index(0, 1)
        i18n.set_language("en_US", persist=False)
        en_tip = model.data(idx, QtCore.Qt.ToolTipRole)
        self.assertFalse(_ZH_RE.search(en_tip))
        # Simulate external cached override in _extra (old hover-hook failure mode)
        model.setData(idx, en_tip, QtCore.Qt.ToolTipRole)
        i18n.set_language("zh_CN", persist=False)
        model.refresh_i18n()
        self.assertEqual(model.data(idx, QtCore.Qt.ToolTipRole), "氢键供体与受体")

    def test_qsvggenerator_with_apply_svg_metadata_escapes_xml_once(self):
        from xml.etree import ElementTree as ET
        from interaction_inspector.svg_xml import apply_svg_metadata
        QtSvg = import_qt_submodule("QtSvg")
        buf = QtCore.QBuffer()
        buf.open(QtCore.QIODevice.WriteOnly)
        gen = QtSvg.QSvgGenerator()
        gen.setOutputDevice(buf)
        gen.setSize(QtCore.QSize(40, 40))
        gen.setTitle("")
        gen.setDescription("")
        painter = QtGui.QPainter(gen)
        painter.end()
        del painter
        del gen
        raw_title = "Complex A & B <C> \"1\""
        raw_desc = "hydrogens & stereochemistry </title><script>alert(1)</script>"
        svg_bytes = apply_svg_metadata(buf.data(), title=raw_title, description=raw_desc)
        buf.close()
        svg_text = svg_bytes.decode("utf-8")
        self.assertNotIn("&amp;amp;", svg_text)
        root = ET.fromstring(svg_bytes)
        ns = "{http://www.w3.org/2000/svg}"
        self.assertEqual(root.find(ns + "title").text, raw_title)
        self.assertEqual(root.find(ns + "desc").text, raw_desc)


@unittest.skipIf(QtWidgets is None or not HAS_PYMOL, "Native PyMOL/Qt runtime required")
class I18nQtLiveSwitchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.addCleanup(i18n.set_language, i18n.DEFAULT_LANGUAGE, persist=False)
        i18n.set_language(i18n.DEFAULT_LANGUAGE, persist=False)

    def _sample_result(self):
        from tests.test_small_molecule_diagram import _fixture
        res = _fixture()
        res["warnings"] = ["未检测到显式氢原子，建议加氢复核。"]
        res["parameters"] = {
            "hbond_distance": 3.5, "hbond_angle": 120.0, "hydrophobic_distance": 4.0,
            "salt_distance": 5.0, "ring_distance": 5.5, "ring_angle": 30.0, "ring_offset": 2.0,
            "cation_pi_distance": 6.0, "cation_pi_offset": 2.0, "water_distance": 3.5,
            "water_min_angle": 70.0, "water_max_angle": 170.0, "halogen_distance": 3.8,
            "halogen_angle": 140.0, "metal_distance": 2.8,
        }
        res["interactions"][0].update(angle=None, donor_side="B", notes="")
        res["interactions"][1].update(angle=162.5, donor_side="A", notes="")
        res["interactions"][2].update(notes="")
        res["interactions"][3].update(a_charge_sign=1, b_charge_sign=-1, notes="")
        res["summary"] = [
            {"a_residue": "demo/-/A/ASP 9", "b_residue": "demo/-/L/LIG 1", "count": 2, "min_distance": 3.21, "types": ["hbond"]},
            {"a_residue": "demo/-/A/ARG 12", "b_residue": "demo/-/L/LIG 1", "count": 2, "min_distance": 3.9, "types": ["hydrophobic", "salt_bridge"]},
        ]
        res["counts"] = {"hbond": 2, "hydrophobic": 1, "salt_bridge": 1}
        res["applicability"] = {}
        res["clashes"] = []
        res["atom_count_a"] = 19
        res["atom_count_b"] = 7
        res["state"] = 1
        res["source_validation"] = {"status": "valid"}
        return res

    def test_live_roundtrip_zh_en_zh_and_sync_controls(self):
        from interaction_inspector.ui import Inspector

        insp = Inspector()
        def _clean():
            insp.ligand_diagram.cancel_layout()
            insp.close()
            insp.deleteLater()
            for _ in range(4):
                self.app.processEvents()
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        self.addCleanup(_clean)
        self.assertEqual(insp.windowTitle(), "相互作用分析")
        self.assertEqual(insp.settings_dialog.windowTitle(), "分析与显示设置")
        self.assertEqual(insp.tools_tool_button.text(), "工具")
        self.assertEqual(insp.language_menu.title(), "语言 / Language")
        self.assertEqual(insp.language_combo.currentData(), "zh_CN")

        # Switch via Settings combo -> English
        en_idx = insp.language_combo.findData("en_US")
        self.assertGreaterEqual(en_idx, 0)
        insp.language_combo.setCurrentIndex(en_idx)
        self.assertEqual(i18n.get_language(), "en_US")
        self.assertTrue(insp._language_actions["en_US"].isChecked())
        self.assertEqual(insp.windowTitle(), "Interaction Inspector")
        self.assertEqual(insp.settings_dialog.windowTitle(), "Analysis and Display Settings")
        self.assertEqual(insp.tools_tool_button.text(), "Tools")
        self.assertEqual(insp.language_menu.title(), "语言 / Language")

        # Switch back via options submenu -> Chinese (lossless restoration)
        insp._language_actions["zh_CN"].trigger()
        self.assertEqual(i18n.get_language(), "zh_CN")
        self.assertEqual(insp.language_combo.currentData(), "zh_CN")
        self.assertEqual(insp.windowTitle(), "相互作用分析")
        self.assertEqual(insp.settings_dialog.windowTitle(), "分析与显示设置")
        self.assertEqual(insp.tools_tool_button.text(), "工具")

    def test_english_mode_has_zero_cjk_leaks_across_dialogs_svg_and_html(self):
        from interaction_inspector.about import AboutDialog
        from interaction_inspector.analysis_report import render_report, report_page
        from interaction_inspector.batch_dialog import BatchScreeningDialog
        from interaction_inspector.diagnostics import AtomFilterDialog
        from interaction_inspector.diagram_export import (
            DiagramExportDialog,
            DiagramRenderer,
            capture_diagram,
        )
        from interaction_inspector.diagram_window import DiagramWindow
        from interaction_inspector.ensemble_dialog import EnsembleDialog
        from interaction_inspector.fingerprint_dialog import FingerprintDialog
        from interaction_inspector.interface_area_dialog import InterfaceAreaDialog
        from interaction_inspector.ligand_diagram import LigandDiagram
        from interaction_inspector.scene_export import SceneExportDialog
        from interaction_inspector.theme import PluginTheme
        from interaction_inspector.ui import Inspector

        i18n.set_language("en_US", persist=False)
        res = self._sample_result()

        def _cleanup_widget(w):
            try:
                if hasattr(w, "cancel_layout"):
                    w.cancel_layout()
                if hasattr(w, "ligand_diagram"):
                    w.ligand_diagram.cancel_layout()
                w.close()
                w.deleteLater()
            except Exception:
                pass
            for _ in range(4):
                self.app.processEvents()
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

        insp = Inspector()
        self.addCleanup(_cleanup_widget, insp)
        insp.result = res
        insp._show_results(True)
        insp._edit_targets(False)
        insp.refresh_results()
        if insp.active_indices:
            insp._show_evidence(insp.active_indices, insp.active_indices[0])

        diag = LigandDiagram()
        self.addCleanup(_cleanup_widget, diag)
        diag.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        diag.resize(900, 700)
        diag.set_theme(PluginTheme("#333333"))
        diag.show()
        diag.set_rows(res, range(len(res["interactions"])))
        t0 = time.monotonic()
        while not diag.has_diagram() and time.monotonic() - t0 < 5.0:
            self.app.processEvents()
            time.sleep(0.02)
        self.assertTrue(diag.has_diagram())

        dialogs = [
            ("Inspector", insp),
            ("SettingsDialog", insp.settings_dialog),
            ("AboutDialog", AboutDialog()),
            ("FingerprintDialog", FingerprintDialog()),
            ("EnsembleDialog", EnsembleDialog()),
            ("InterfaceAreaDialog", InterfaceAreaDialog()),
            ("BatchScreeningDialog", BatchScreeningDialog()),
            ("SceneExportDialog", SceneExportDialog(res)),
            ("AtomFilterDialog", AtomFilterDialog()),
            ("DiagramWindow", DiagramWindow(diag)),
            ("DiagramExportDialog", DiagramExportDialog(diag)),
        ]
        leaks = []
        for name, dlg in dialogs:
            if dlg is not insp and dlg is not insp.settings_dialog:
                self.addCleanup(_cleanup_widget, dlg)
            leaks.extend(_scan_widget_cjk_leaks(dlg, name))

        snap = capture_diagram(diag)
        with tempfile.TemporaryDirectory() as td:
            svg_path = os.path.join(td, "diagram_en.svg")
            DiagramRenderer(snap).export(svg_path)
            svg_txt = Path(svg_path).read_text(encoding="utf-8")
            self.assertIn("Ligand Interaction Diagram", svg_txt)
            svg_leaks = re.findall(r"[\u4e00-\u9fff]+", svg_txt)
            self.assertEqual(svg_leaks, [], f"CJK leaks in English 2D SVG: {svg_leaks[:10]}")

            page = report_page(res, "Complex 1", svg_txt, [])
            html = render_report([page])
            self.assertIn('<html lang="en-US">', html)
            html_leaks = re.findall(r"[\u4e00-\u9fff]+", html)
            self.assertEqual(html_leaks, [], f"CJK leaks in English HTML report: {html_leaks[:10]}")

        self.assertEqual(leaks, [], f"CJK leaks in English Qt widgets: {leaks[:15]}")

    def test_live_pymol_interactive_workflows_zero_cjk_leaks_after_switching_to_english(self):
        from pymol import cmd
        from interaction_inspector import bridge
        from interaction_inspector.batch_dialog import BatchScreeningDialog
        from interaction_inspector.diagnostics import AtomFilterDialog
        from interaction_inspector.ensemble_dialog import EnsembleDialog
        from interaction_inspector.fingerprint_dialog import FingerprintDialog
        from interaction_inspector.interface_area_dialog import InterfaceAreaDialog
        from interaction_inspector.theme import PluginTheme
        from interaction_inspector.ui import Inspector

        cmd.reinitialize()
        for name, elem, resn, resi, pos, fc in (
            ("N", "N", "ASP", "9", [0.0, 0.0, 0.0], 0),
            ("CA", "C", "ASP", "9", [1.45, 0.0, 0.0], 0),
            ("OD1", "O", "ASP", "9", [4.1, 0.0, 0.5], 0),
            ("OD2", "O", "ASP", "9", [4.1, -1.6, 1.9], -1),
            ("CA", "C", "ARG", "12", [6.0, 3.0, 0.0], 0),
            ("NE", "N", "ARG", "12", [7.5, 1.0, 0.0], 0),
            ("NH1", "N", "ARG", "12", [8.2, -1.1, 0.0], 1),
        ):
            cmd.pseudoatom("i18n_prot", name=name, elem=elem, resn=resn, resi=resi, chain="A", pos=pos)
            if fc:
                cmd.alter(f"i18n_prot and resi {resi} and name {name}", f"formal_charge={fc}")
        cmd.alter("i18n_prot", "type='ATOM'")
        for st, dx in ((1, 0.0), (2, 0.2)):
            cmd.pseudoatom("i18n_lig1", name="O1", elem="O", resn="LIG", resi="1", chain="L", pos=[6.8 + dx, 0.0, 0.5], state=st)
            cmd.pseudoatom("i18n_lig1", name="C1", elem="C", resn="LIG", resi="1", chain="L", pos=[6.0 + dx, -0.8, 1.2], state=st)
        cmd.alter("i18n_lig1 and name O1", "formal_charge=-1")
        cmd.bond("i18n_lig1 and name O1", "i18n_lig1 and name C1")
        cmd.pseudoatom("i18n_lig2", name="N1", elem="N", resn="LG2", resi="2", chain="M", pos=[6.6, -0.2, 0.6])
        cmd.alter("i18n_lig2 and name N1", "formal_charge=1")

        def _pump(n=6):
            for _ in range(n):
                self.app.processEvents()
                time.sleep(0.01)

        def _clean(w):
            try:
                if hasattr(w, "cancel_layout"):
                    w.cancel_layout()
                if hasattr(w, "ligand_diagram"):
                    w.ligand_diagram.cancel_layout()
                w.close()
                w.deleteLater()
            except Exception:
                pass
            _pump(4)
            QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

        # Start in Chinese, then switch live to English
        insp = Inspector()
        self.addCleanup(_clean, insp)
        insp.setAttribute(QtCore.Qt.WA_DontShowOnScreen, True)
        insp.resize(400, 820)
        insp.show()
        _pump()

        i18n.set_language("en_US", persist=False)
        _pump()
        insp.refresh_targets()
        _pump()

        # Check SearchableTargetCombo popups + Inspector target editor
        leaks = []
        for idx, tag in ((0, "A_Popup"), (1, "B_Popup")):
            insp.selectors[idx].showPopup()
            _pump()
            if insp.selectors[idx]._search_popup is not None:
                leaks.extend(_scan_widget_cjk_leaks(insp.selectors[idx]._search_popup, tag))
                insp.selectors[idx].hidePopup()

        res1 = bridge.run_analysis("i18n_prot and chain A", "i18n_lig1", state=1)
        res2 = bridge.run_analysis("i18n_prot and chain A", "i18n_lig2", state=1)
        insp._commit_result(res1)
        _pump(8)
        if insp.summary.topLevelItemCount() > 0:
            insp.summary.topLevelItem(0).setExpanded(True)
        if insp.active_indices:
            insp._set_evidence(insp.active_indices, insp.active_indices[0])
            insp._toggle_evidence(True)
        for key in ("pair", "contact", "warnings", "map"):
            insp._navigate_view(key)
            _pump(4)
        leaks.extend(_scan_widget_cjk_leaks(insp, "InspectorLive"))

        # Populated dialogs with real PyMOL results
        ad = AtomFilterDialog()
        self.addCleanup(_clean, ad)
        ad.set_result(res1)
        ad.show()
        _pump()
        leaks.extend(_scan_widget_cjk_leaks(ad, "AtomFilterLive"))

        fp = FingerprintDialog(records=[res1, res2], theme=PluginTheme("#2b2e34"))
        self.addCleanup(_clean, fp)
        fp.show()
        _pump(10)
        leaks.extend(_scan_widget_cjk_leaks(fp, "FingerprintLive"))
        leaks.extend(_scan_widget_cjk_leaks(fp.mapping_dialog, "MappingLive"))

        ens = EnsembleDialog(selection_a="i18n_prot and chain A", selection_b="i18n_lig1", theme=PluginTheme("#2b2e34"))
        self.addCleanup(_clean, ens)
        ens.show()
        ens.run()
        t0 = time.monotonic()
        while ens._busy and time.monotonic() - t0 < 8.0:
            self.app.processEvents()
            time.sleep(0.02)
        _pump(8)
        leaks.extend(_scan_widget_cjk_leaks(ens, "EnsembleLive"))
        self.assertEqual(
            ens.heatmap.model().headerData(0, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole),
            "Residue Pair / Type / Status",
        )
        self.assertEqual(
            ens.heatmap._frozen.model().headerData(0, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole),
            "Residue Pair / Type / Status",
        )
        self.assertEqual(
            [ens.frames.model().headerData(c, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole) for c in range(3)],
            ["State", "Status", "Details"],
        )
        if ens.frames.model().rowCount() > 0:
            self.assertEqual(ens.frames.model().data(ens.frames.model().index(0, 1)), "Valid")
        # Verify NA frame error localization & live roundtrip back to zh_CN -> en_US
        ens.frames.set_frames([
            {"state": 1, "status": "complete", "error": ""},
            {"state": 2, "status": "invalid", "error": "原子连接不同"},
            {"state": 3, "status": "cancelled", "error": "尚未分析；批次已取消。"},
        ])
        leaks.extend(_scan_widget_cjk_leaks(ens.frames, "EnsembleFramesNA"))
        self.assertEqual(ens.frames.model().data(ens.frames.model().index(1, 2)), "Atom connectivity differs")
        i18n.set_language("zh_CN", persist=False)
        _pump(4)
        self.assertEqual(
            ens.heatmap._frozen.model().headerData(0, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole),
            "残基对 / 类型 / 证据",
        )
        self.assertEqual(
            [ens.frames.model().headerData(c, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole) for c in range(3)],
            ["构象", "状态", "说明"],
        )
        self.assertEqual(ens.frames.model().data(ens.frames.model().index(0, 1)), "有效")
        i18n.set_language("en_US", persist=False)
        _pump(4)
        self.assertEqual(
            [ens.frames.model().headerData(c, QtCore.Qt.Horizontal, QtCore.Qt.DisplayRole) for c in range(3)],
            ["State", "Status", "Details"],
        )

        ia = InterfaceAreaDialog(result=res1, theme=PluginTheme("#2b2e34"))
        self.addCleanup(_clean, ia)
        ia.show()
        ia.samples.setCurrentIndex(0)
        ia.run()
        t0 = time.monotonic()
        while ia._job is not None and time.monotonic() - t0 < 8.0:
            self.app.processEvents()
            time.sleep(0.02)
        _pump(6)
        leaks.extend(_scan_widget_cjk_leaks(ia, "InterfaceAreaLive"))

        for tag, dlg in (
            ("BatchLive", BatchScreeningDialog(theme=PluginTheme("#2b2e34"))),
        ):
            self.addCleanup(_clean, dlg)
            dlg.show()
            _pump(6)
            leaks.extend(_scan_widget_cjk_leaks(dlg, tag))

        # Verify focus_ui._update_locate_buttons stays ASCII in en_US and roundtrips losslessly to zh_CN
        i18n.set_language("en_US", persist=False)
        _pump(4)
        insp._navigate_view("pair")
        _pump(4)
        if insp.visible_indices:
            first_idx = insp.visible_indices[0]
            insp._set_evidence([first_idx], first_idx)
            insp._update_locate_buttons()
            self.assertEqual(insp.locate.text(), "Locate")
            insp._overview = (cmd.get_view(), 1)
            insp._focused_key = insp._current_key()
            insp._focused_indices = tuple(sorted(insp.active_indices))
            insp._update_locate_buttons()
            self.assertEqual(insp.locate.text(), "Back")
            i18n.set_language("zh_CN", persist=False)
            _pump(4)
            self.assertEqual(insp.locate.text(), "返回")
            insp._return_to_overview()
            self.assertEqual(insp.locate.text(), "定位")
            i18n.set_language("en_US", persist=False)
            _pump(4)
            self.assertEqual(insp.locate.text(), "Locate")

        self.assertEqual(leaks, [], f"Live interactive English CJK leaks: {leaks[:15]}")


if __name__ == "__main__":
    unittest.main()
