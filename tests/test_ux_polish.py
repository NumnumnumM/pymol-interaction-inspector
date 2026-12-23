"""Regression tests for feature-frozen UX, readability, aesthetic, and scientific polish."""
import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["II_DISABLE_SETTINGS_PERSISTENCE"] = "1"

try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
except ImportError:
    QtWidgets = None

if QtWidgets is not None:
    from pymol import cmd
    from interaction_inspector import bridge
    from interaction_inspector.about import AboutDialog
    from interaction_inspector.dock import _DockWidthKeeper, _make_dock
    from interaction_inspector.engine import DEFAULTS
    from interaction_inspector.ensemble_charts import EnsembleReportCanvas
    from interaction_inspector.ensemble_chart_data import build_chart_data, project_chart_data
    from interaction_inspector.stage_controls import EnsembleHotspotController, PocketSurfaceController
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.ui import Inspector
    from interaction_inspector.ui_widgets import _strip_role_prefix
    from tests.test_ensemble_redesign import _sample_statistics
    from tests.test_flagship_features import _COMPLEX_PDB, _LIG1_STATE1


def _destroy(app, widget):
    if widget is None:
        return
    for attr in ("display_timer", "source_timer", "reflow", "timer", "_copy_reset"):
        t = getattr(widget, attr, None)
        if t is not None and hasattr(t, "stop"):
            t.stop()
    try:
        widget.close()
    except Exception:
        pass
    try:
        widget.deleteLater()
    except Exception:
        pass
    app.processEvents()
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
    app.processEvents()


def _sample_result():
    atoms = {
        "m:1": {"id": "m:1", "object": "m", "segi": "", "chain": "A", "resi": "20", "resn": "GLU",
                "name": "OE1", "elem": "O", "coord": [0.0, 0.0, 0.0], "alt": "", "occupancy": 1.0, "formal_charge": 0},
        "m:2": {"id": "m:2", "object": "m", "segi": "", "chain": "A", "resi": "85", "resn": "ASP",
                "name": "O", "elem": "O", "coord": [1.0, 0.0, 0.0], "alt": "", "occupancy": 1.0, "formal_charge": 0},
        "m:3": {"id": "m:3", "object": "m", "segi": "", "chain": "A", "resi": "145", "resn": "PHE",
                "name": "CG", "elem": "C", "coord": [2.0, 0.0, 0.0], "alt": "", "occupancy": 1.0, "formal_charge": 0},
        "l:1": {"id": "l:1", "object": "l", "segi": "", "chain": "B", "resi": "1", "resn": "LIG",
                "name": "N1", "elem": "N", "coord": [0.0, 2.78, 0.0], "alt": "", "occupancy": 1.0, "formal_charge": 0},
        "l:2": {"id": "l:2", "object": "l", "segi": "", "chain": "B", "resi": "1", "resn": "LIG",
                "name": "CL1", "elem": "CL", "coord": [1.0, 3.18, 0.0], "alt": "", "occupancy": 1.0, "formal_charge": 0},
        "l:3": {"id": "l:3", "object": "l", "segi": "", "chain": "B", "resi": "1", "resn": "LIG",
                "name": "C1", "elem": "C", "coord": [2.0, 10.20, 0.0], "alt": "", "occupancy": 1.0, "formal_charge": 0},
    }
    rows = [
        {"a_residue": "m/-/A/PHE 145", "b_residue": "l/-/B/LIG 1", "type": "hydrophobic",
         "status": "matched", "distance": 10.20, "angle": None, "donor_side": None,
         "atom_pairs": [["m:3", "l:3", 10.20]], "a_ids": ["m:3"], "b_ids": ["l:3"],
         "a_point": [2.0, 0.0, 0.0], "b_point": [2.0, 10.20, 0.0], "geometry": {}, "notes": ""},
        {"a_residue": "m/-/A/GLU 20", "b_residue": "l/-/B/LIG 1", "type": "hbond",
         "status": "matched", "distance": 2.78, "angle": 164.0, "donor_side": "B",
         "a_ids": ["m:1"], "b_ids": ["l:1"],
         "a_point": [0.0, 0.0, 0.0], "b_point": [0.0, 2.78, 0.0], "geometry": {}, "notes": ""},
        {"a_residue": "m/-/A/ASP 85", "b_residue": "l/-/B/LIG 1", "type": "halogen_bond",
         "status": "matched", "distance": 3.18, "angle": 162.0, "donor_side": "B",
         "a_ids": ["m:2"], "b_ids": ["l:2"],
         "a_point": [1.0, 0.0, 0.0], "b_point": [1.0, 3.18, 0.0],
         "geometry": {"halogen_angle_deg": 162.0}, "notes": ""},
    ]
    return {
        "name": "ux_polish_test",
        "state": 1,
        "selection_a": "m",
        "selection_b": "l",
        "parameters": dict(DEFAULTS),
        "target_labels": ["蛋白链 · kinase_rec / A 链", "配体 · docked_poses / LIG 1"],
        "atoms": atoms,
        "interactions": rows,
        "summary": {"total": 3, "matched": 3, "candidate": 0,
                    "by_type": {"hydrophobic": 1, "hbond": 1, "halogen_bond": 1}},
        "warnings": ["未检测到显式氢原子，建议加氢复核。", "未检测到结晶水分子。"],
        "clashes": [{"a_residue": "m/-/A/GLU 20", "b_residue": "l/-/B/LIG 1",
                     "a_atom": "OE1", "b_atom": "N1", "distance": 1.35,
                     "a_point": [0, 0, 0], "b_point": [0, 1.35, 0]}],
        "covalent_bonds": [{"a_id": "m:1", "b_id": "l:3", "a_residue": "m/-/A/CYS 481",
                            "b_residue": "l/-/B/LIG 1", "a_atom": "SG", "b_atom": "C1",
                            "kind": "共价键", "distance": 1.82,
                            "a_point": [0, 0, 0], "b_point": [0, 1.82, 0]}],
    }


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt required")
class UXPolishTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def test_contacts_numeric_sort_preserves_source_indices_and_color_dots(self):
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy, self.app, panel)
        res = _sample_result()
        panel._display_result(res, scene=False)

        # Every type cell carries a non-null colored dot icon
        for r in range(panel.contacts.rowCount()):
            self.assertFalse(panel.contacts.item(r, 1).icon().isNull())

        # Sort by distance ascending: 2.78 < 3.18 < 10.20 (numeric, not string "10.20" < "2.78")
        panel.contacts.sortItems(2, QtCore.Qt.AscendingOrder)
        ordered_distances = [panel.contacts.item(r, 2).text() for r in range(panel.contacts.rowCount())]
        self.assertEqual(ordered_distances, ["2.78", "3.18", "10.20"])
        self.assertEqual(panel._contact_row_source(0), 1)
        self.assertEqual(panel._contact_row_source(1), 2)
        self.assertEqual(panel._contact_row_source(2), 0)
        self.assertEqual(panel._contact_source_row(0), 2)

    def test_narrow_dock_footer_density_caption_prefix_strip_and_banner_elision(self):
        self.assertEqual(_strip_role_prefix("蛋白链 · kinase / A 链"), "kinase / A 链")
        self.assertEqual(_strip_role_prefix("配体 · lig / LIG 1"), "lig / LIG 1")

        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        panel.resize(300, 740)
        self.addCleanup(_destroy, self.app, panel)
        panel.show()
        self.app.processEvents()
        res = _sample_result()
        panel._display_result(res, scene=False)
        self.app.processEvents()

        self.assertTrue(panel._compact_footer)
        self.assertLessEqual(panel.save.width(), 64)
        self.assertIn("CYS481", panel.covalent_banner.fullText())
        self.assertNotIn("蛋白链 ·", panel.source_caption.text())

        # Resize wider -> normal full footer restored
        panel.resize(420, 740)
        self.app.processEvents()
        self.assertFalse(panel._compact_footer)

    def test_evidence_side_by_side_and_structured_warnings(self):
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        panel.resize(390, 820)
        self.addCleanup(_destroy, self.app, panel)
        res = _sample_result()
        panel._display_result(res, scene=False)
        panel.show()
        self.app.processEvents()

        # Select halogen bond and expand evidence
        panel._set_evidence([2], 2, False)
        panel._toggle_evidence()
        self.app.processEvents()
        self.assertTrue(panel.detail.endpoints.side_by_side)
        self.assertIn("卤素供体", panel.detail.endpoints.labels[1][0].text())

        # Structured warnings retain full plain text content & compact clash table height
        plain = panel.warnings.toPlainText()
        self.assertIn("显式氢原子", plain)
        self.assertIn("结晶水分子", plain)
        self.assertLessEqual(panel.clash_table.maximumHeight(), 136)

    def test_settings_scientific_tooltips_and_about_copy_feedback(self):
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy, self.app, panel)
        for key, spin in panel.thresholds.items():
            self.assertTrue(bool(spin.toolTip().strip()), "Missing tooltip for " + key)
        self.assertGreaterEqual(panel.occupancy_policy.minimumWidth(), 200)

        dlg = AboutDialog(theme=PluginTheme("#2b2e33"))
        dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy, self.app, dlg)
        self.assertEqual(dlg.github_button.text(), "打开 GitHub")
        dlg.copy_information()
        self.assertIn("已复制", dlg.copy_button.text())

    def test_dock_tabified_right_sidebar_mirrors_width_without_snapback_or_flicker(self):
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        panel.resize(520, 780)
        panel.show()
        self.app.processEvents()
        self.assertEqual(panel.sizeHint().width(), 520)

        # Simulate PyMOL 3's right-hand contentsPanelDockWidget + ContentsPanelFrame._populate()
        class _FakeContentsFrame(QtWidgets.QFrame):
            contentsPanelResizeRequested = QtCore.Signal(int)

            def __init__(self, parent=None):
                super().__init__(parent)
                self.setMinimumWidth(275)
                self.width_offset = 40  # multi-state offset before first populate
                self.stored_width = 275

            def populate(self):
                self.stored_width = self.width() - self.width_offset
                self.width_offset = 0
                self.hide()
                if self.stored_width <= 275 + 40:
                    self.width_offset = 40
                self.contentsPanelResizeRequested.emit(self.stored_width + self.width_offset)
                self.show()

        win = QtWidgets.QMainWindow()
        win.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        win.resize(1360, 820)
        win.setCentralWidget(QtWidgets.QWidget(win))
        win.contentsPanelDockWidget = QtWidgets.QDockWidget("", win)
        win.contentsPanelDockWidget.setTitleBarWidget(QtWidgets.QWidget())
        win.contentsPanelFrame = _FakeContentsFrame(win.contentsPanelDockWidget)
        win.contentsPanelDockWidget.setWidget(win.contentsPanelFrame)
        win.addDockWidget(QtCore.Qt.RightDockWidgetArea, win.contentsPanelDockWidget)
        win.contentsPanelFrame.contentsPanelResizeRequested.connect(
            lambda w: win.resizeDocks([win.contentsPanelDockWidget], [w], QtCore.Qt.Horizontal)
        )
        self.addCleanup(_destroy, self.app, win)
        self.addCleanup(_destroy, self.app, panel)

        win.show()
        self.app.processEvents()
        dock = _make_dock(win, panel)
        self.app.processEvents()

        # Tabified into PyMOL's right sidebar (zero extra 3D viewport column consumed)
        self.assertEqual(win.dockWidgetArea(dock), QtCore.Qt.RightDockWidgetArea)
        self.assertIn(win.contentsPanelDockWidget, win.tabifiedDockWidgets(dock))
        self.assertEqual(win.contentsPanelDockWidget.windowTitle(), "PyMOL 对象")

        # User drags the shared right sidebar wider to 540px
        win.resizeDocks([dock], [540], QtCore.Qt.Horizontal)
        self.app.processEvents()
        width_before = dock.width()
        self.assertGreaterEqual(width_before, 520)
        self.assertEqual(dock._width_keeper.preferred_width, width_before)
        self.assertEqual(win.contentsPanelDockWidget.width(), width_before)

        # Repeated PyMOL _populate() refreshes must trigger ZERO resize events (0 flicker, 0 snap-back)
        seen_widths = []

        class _Watcher(QtCore.QObject):
            def eventFilter(self, obj, ev):
                if obj is dock and ev.type() == QtCore.QEvent.Resize:
                    seen_widths.append(ev.size().width())
                return False

        watcher = _Watcher(dock)
        dock.installEventFilter(watcher)
        for _ in range(8):
            win.contentsPanelFrame.populate()
            self.app.processEvents()

        self.assertEqual(seen_widths, [])
        self.assertEqual(dock.width(), width_before)

        # Switching to PyMOL Objects tab, resizing to 380, and switching back stays consistent
        win.contentsPanelDockWidget.raise_()
        self.app.processEvents()
        win.resizeDocks([win.contentsPanelDockWidget], [380], QtCore.Qt.Horizontal)
        self.app.processEvents()
        dock.raise_()
        self.app.processEvents()
        self.assertEqual(dock.width(), 380)
        self.assertEqual(dock._width_keeper.preferred_width, 380)

        # Reopening after hide preserves preferred width via sizeHint()
        dock.hide()
        self.app.processEvents()
        self.assertEqual(panel.sizeHint().width(), 380)

    def test_pocket_transparency_slider_and_live_update(self):
        cmd.reinitialize()
        self.addCleanup(cmd.reinitialize)
        cmd.read_pdbstr(_COMPLEX_PDB, "rec")
        cmd.read_pdbstr(_LIG1_STATE1, "lig")
        res = bridge.run_analysis("rec", "lig", state=1)
        self.addCleanup(bridge.clear_result, res)

        ctrl = PocketSurfaceController()
        self.addCleanup(ctrl.disable)
        self.assertAlmostEqual(ctrl.transparency, 0.40, places=2)
        obj, _ = ctrl.enable(res)
        self.assertAlmostEqual(float(cmd.get("transparency", obj)), 0.40, places=2)
        ctrl.set_transparency(0.20)
        self.assertAlmostEqual(float(cmd.get("transparency", obj)), 0.20, places=2)

    def test_batch_merged_into_comparison_workbench(self):
        panel = Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy, self.app, panel)
        self.assertFalse(hasattr(panel, "batch_screen_button"))
        self.assertFalse(hasattr(panel, "batch_action"))
        actions = [a.text() for a in panel.analysis_tools_menu.actions() if not a.isSeparator()]
        self.assertEqual(actions, ["配体接触对比…", "多构象接触统计…", "界面埋藏面积…"])
        # Comparison workbench opens cleanly even with 0 workspaces and offers batch button
        self.assertTrue(panel.comparison_action.isEnabled())
        dlg = panel.open_fingerprint()
        self.addCleanup(_destroy, self.app, dlg)
        self.assertTrue(hasattr(dlg, "batch_button"))
        self.assertIn("批量添加配体", dlg.batch_button.text())

    def test_ensemble_report_canvas_caches_base_pixmap_on_hover(self):
        canvas = EnsembleReportCanvas()
        canvas.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        canvas.resize(860, 680)
        self.addCleanup(_destroy, self.app, canvas)
        stats = _sample_statistics()
        base = build_chart_data(stats, stats["rows"], top_n=10, title="cache test")
        model = project_chart_data(base, top_n=10, title="cache test")
        canvas.set_theme(PluginTheme("#2b2e33"))
        canvas.set_data(model)
        canvas.show()
        self.app.processEvents()
        first_pm = canvas._ensure_base_pixmap()
        self.assertIsNotNone(first_pm)
        # Hovering across frames/rows reuses the exact same cached base QPixmap
        canvas._hover_state_idx = 3
        canvas._hover_row = 1
        canvas.repaint()
        self.app.processEvents()
        self.assertIs(canvas._base_pixmap, first_pm)

    def test_hotspot_3d_hides_original_eliminates_zfighting_and_uses_warm_thermal_colors(self):
        cmd.reinitialize()
        self.addCleanup(cmd.reinitialize)
        cmd.read_pdbstr(_COMPLEX_PDB, "rec")
        cmd.read_pdbstr(_LIG1_STATE1, "lig")
        ctrl = EnsembleHotspotController()
        self.addCleanup(ctrl.clear)
        rows = [
            {"a_residue": ("rec", "-", "A", "20", "GLU"), "frequency": 0.90},
            {"a_residue": ("rec", "", "A", "100", "LYS"), "frequency": 0.25},
        ]
        obj, count = ctrl.map_hotspots(rows, "rec", selection_b="lig", state=1, zoom=False)
        self.assertEqual(count, 2)
        # Original receptor temporarily disabled to prevent Z-fighting
        self.assertNotIn("rec", cmd.get_names("objects", enabled_only=1))
        # High-frequency residue (90%) colored warm red-orange (R > 0.85, B < 0.25), never cyan
        c_hot = []
        cmd.iterate('model "{}" and resi 20 and name CA'.format(obj),
                    "c_hot.append((b, cmd.get_color_tuple(color)))",
                    space={"c_hot": c_hot, "cmd": cmd})
        self.assertTrue(c_hot)
        self.assertAlmostEqual(c_hot[0][0], 90.0, places=1)
        r, g, b = c_hot[0][1]
        self.assertGreater(r, 0.85)
        self.assertLess(b, 0.25)
        # Clearing restores original receptor cleanly
        ctrl.clear()
        self.assertIn("rec", cmd.get_names("objects", enabled_only=1))
        self.assertNotIn(obj, cmd.get_names("objects"))

    def test_ligand_diagram_b1_atom_level_beautification(self):
        from interaction_inspector.ligand_diagram import LigandDiagram
        from interaction_inspector.peptide_drawing import _AtomItem, _BondItem, _ResidueTitleItem, PeptideContactItem
        cmd.reinitialize()
        self.addCleanup(cmd.reinitialize)
        cmd.read_pdbstr(_COMPLEX_PDB, "rec")
        cmd.read_pdbstr(_LIG1_STATE1, "lig")
        res = bridge.run_analysis("rec", "lig", state=1)
        self.addCleanup(bridge.clear_result, res)

        diag = LigandDiagram()
        diag.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.addCleanup(_destroy, self.app, diag)
        diag.set_theme(PluginTheme("#ffffff"))
        diag.resize(900, 680)
        diag.set_rows(res, list(range(len(res["interactions"]))))
        self.app.processEvents()

        # Default Editorial PoseView style: frameless labels, minimal active stubs / green hydrophobic arcs
        self.assertEqual(diag._diagram_style, "editorial")
        ed_titles = list(diag.node_items.values())
        self.assertTrue(ed_titles)
        self.assertTrue(all(isinstance(t, _ResidueTitleItem) for t in ed_titles))

        # Switch to Classic full-atom style and verify B1 minimalist pills, halos, and bonds
        diag.set_diagram_style("classic")
        self.app.processEvents()

        # 1. Residue titles use B1 minimalist floating pills with physicochemical classification
        titles = list(diag.node_items.values())
        self.assertTrue(titles)
        self.assertTrue(all(isinstance(t, _ResidueTitleItem) for t in titles))
        self.assertTrue(any(t.role == "ligand" and "配体" in t._pill_label for t in titles))
        self.assertTrue(any(t.role == "receptor" and t._has_dot for t in titles))

        # 2. Central ligand bonds are bold & ring double bonds have ring_center + heteroatom trimming
        bonds = [it for it in diag.scene.items() if isinstance(it, _BondItem)]
        self.assertTrue(any(b.is_ligand for b in bonds))
        self.assertTrue(any(not b.is_ligand for b in bonds))
        self.assertTrue(any(b.trim_start > 0 or b.trim_end > 0 for b in bonds))

        # 3. Contacts display inline distance text & smooth curves directly in overview
        num_labels = [lb for grp in diag.number_items.values() for lb in grp if lb.mode == "number"]
        self.assertTrue(num_labels)
        self.assertTrue(all("Å" in lb.inline_text for lb in num_labels))
        edges = [it for it in diag.scene.items() if isinstance(it, PeptideContactItem)]
        self.assertTrue(edges)
        self.assertTrue(all(e._end_geom is not None for e in edges))
        # Contact atoms carry subtle B1 interaction halos
        atoms = list(diag.atom_items.values())
        self.assertTrue(any(isinstance(a, _AtomItem) and a.contact_kind for a in atoms))


if __name__ == "__main__":
    unittest.main()
