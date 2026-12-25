"""Parity, contract, and O(M) scaling tests for multi-structure target discovery and UI."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("II_DISABLE_SETTINGS_PERSISTENCE", "1")

try:
    from pymol import cmd
    from interaction_inspector.qt_compat import QtCore, QtGui, QtWidgets
    from interaction_inspector import bridge, i18n, targets, ui
    from interaction_inspector.batch_dialog import BatchScreeningDialog
    from interaction_inspector.targets import (
        Target,
        TargetSelectionComboBox,
        available_targets,
        clear_target_cache,
        target_options,
    )
except ImportError:
    cmd = None
    QtWidgets = None


_DUP_LIGAND_PDB = """ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O
ATOM      5  CB  ALA A   1       1.986  -0.760  -1.210  1.00  0.00           C
HETATM    6  C1  UNL L   1      10.000   0.000   0.000  1.00  0.00           C
HETATM    7  N1  UNL L   1      11.400   0.000   0.000  1.00  0.00           N
HETATM    8  C1  UNL L   1      20.000   0.000   0.000  1.00  0.00           C
HETATM    9  N1  UNL L   1      21.400   0.000   0.000  1.00  0.00           N
CONECT    6    7
CONECT    8    9
END
"""


def _make_complex(name, *, chains=("A",), segi="", ligand_resn="LIG", ligand_resi="501",
                  ligand_chain="L", with_metal=False, with_water=False):
    parts = []
    for idx, ch in enumerate(chains):
        tmp = f"_tmp_p_{idx}"
        cmd.fab("AVD", tmp, chain=ch)
        cmd.alter(tmp, f"segi={segi!r}")
        parts.append(tmp)
    cmd.pseudoatom("_tmp_l", name="C1", resn=ligand_resn, resi=ligand_resi,
                   chain=ligand_chain, segi=segi, elem="C", pos=[10.0, 0.0, 0.0])
    cmd.pseudoatom("_tmp_l", name="N1", resn=ligand_resn, resi=ligand_resi,
                   chain=ligand_chain, segi=segi, elem="N", pos=[11.4, 0.0, 0.0])
    cmd.bond("_tmp_l and name C1", "_tmp_l and name N1")
    parts.append("_tmp_l")
    if with_metal:
        cmd.pseudoatom("_tmp_m", name="ZN", resn="ZN", resi="601",
                       chain=ligand_chain, segi=segi, elem="ZN", pos=[14.0, 0.0, 0.0])
        parts.append("_tmp_m")
    if with_water:
        cmd.pseudoatom("_tmp_w", name="O", resn="HOH", resi="701",
                       chain=chains[0], segi=segi, elem="O", pos=[18.0, 0.0, 0.0])
        parts.append("_tmp_w")
    cmd.create(name, " or ".join(parts), zoom=0)
    for tmp in parts:
        cmd.delete(tmp)


def _reference_targets_and_options(state, advanced=False, role=None):
    """Run the per-model fallback path (mocked non-native get_model) as exact oracle."""
    orig_gm = cmd.get_model
    orig_ol = cmd.get_object_list
    with patch.object(cmd, "get_model", side_effect=orig_gm), \
            patch.object(cmd, "get_object_list", side_effect=orig_ol):
        avail = available_targets(state)
        opts = target_options(state, advanced=advanced, role=role)
    return avail, opts


@unittest.skipIf(cmd is None or QtWidgets is None, "Native PyMOL/Qt runtime required")
class MultiStructureTargetPerfTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        cls.settings_type = QtCore.QSettings

    def setUp(self):
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        clear_target_cache()
        i18n.set_language("zh_CN", persist=False)
        self._widgets = []

    def tearDown(self):
        i18n.set_language("zh_CN", persist=False)
        for w in reversed(self._widgets):
            try:
                for tname in ("display_timer", "source_timer", "debounce", "reflow",
                              "_search_timer", "_prefs_save_timer", "_workspace_timer"):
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
        for _ in range(4):
            self.app.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        for res in list(bridge._RESULTS.values()):
            bridge.clear_result(res)
        cmd.reinitialize()

    def _make_inspector(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        settings = self.settings_type(
            str(Path(temp.name) / "settings.ini"), self.settings_type.IniFormat
        )
        p = patch.object(QtCore, "QSettings", return_value=settings)
        p.start()
        self.addCleanup(p.stop)
        panel = ui.Inspector()
        panel.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        panel.display_timer.stop()
        panel.source_timer.stop()
        panel.resize(440, 780)
        panel.show()
        self._widgets.append(panel)
        for _ in range(4):
            self.app.processEvents()
        return panel

    def test_parity_plain_hyphen_dotted_segi_multistate_discrete_and_advanced(self):
        # Plain + hyphenated + dotted + underscore-prefixed + non-empty segi + blank chain + metal + water
        _make_complex("plain_01", chains=("A", "B"), with_metal=True, with_water=True)
        _make_complex("complex-02", chains=("A",), ligand_chain="", with_metal=True)
        _make_complex("site.v3", chains=("A",), segi="PROA", ligand_resn="COF", ligand_resi="10A")
        _make_complex("_user_hidden_08", chains=("A",))
        # Multi-state non-discrete object (2 states)
        _make_complex("traj_04", chains=("A",))
        cmd.create("traj_04", "traj_04", 1, 2)
        cmd.translate([0.5, 0.0, 0.0], "traj_04", state=2)
        # Gap state object (states 1 and 3; state 2 empty)
        _make_complex("gap_05", chains=("A",))
        cmd.create("gap_05", "gap_05", 1, 3)
        # Discrete multi-state object
        cmd.fab("AA", "_d1", chain="A")
        cmd.fab("GG", "_d2", chain="B")
        cmd.create("disc_06", "_d1", 1, 1, discrete=1)
        cmd.create("disc_06", "_d2", 1, 2, discrete=1)
        cmd.delete("_d1")
        cmd.delete("_d2")
        # Empty molecule object (0 states)
        cmd.create("empty_07", "none")
        # User named selections: contained sub-chain + cross-object selection
        cmd.select("sub_region", 'model "plain_01" and chain "A" and resi 1')
        cmd.select("sele", "all")

        for st in (1, 2, 3):
            for adv in (False, True):
                for role in (None, "A", "B"):
                    with self.subTest(state=st, advanced=adv, role=role):
                        fast_avail = available_targets(st)
                        fast_opts = target_options(st, advanced=adv, role=role)
                        ref_avail, ref_opts = _reference_targets_and_options(st, advanced=adv, role=role)
                        self.assertEqual(fast_avail, ref_avail)
                        self.assertEqual(fast_opts, ref_opts)

    def test_negative_resi_not_widened_by_fast_resolved(self):
        cmd.fab("AA", "neg_cpx", chain="A")
        for resi, x in (("-5", 10.0), ("0", 20.0), ("5", 30.0)):
            cmd.pseudoatom("neg_cpx", name="C1", resn="UNL", resi=resi, chain="L", elem="C", pos=[x, 0, 0])
            cmd.pseudoatom("neg_cpx", name="N1", resn="UNL", resi=resi, chain="L", elem="N", pos=[x + 1.4, 0, 0])
            cmd.bond(f'neg_cpx and resi "{resi}" and name C1',
                     f'neg_cpx and resi "{resi}" and name N1')
        opts = target_options(1, role="B")
        neg_opt = next(o for o in opts if o["kind"] == "ligand" and "UNL -5" in o["label"])
        # Must select ONLY the 2 atoms of UNL -5 (not widened to UNL 0 / UNL 5)
        self.assertEqual(cmd.count_atoms(neg_opt["expression"]), 2)
        resis = []
        cmd.iterate(neg_opt["expression"], "resis.append(resi)", space={"resis": resis})
        self.assertEqual(set(resis), {"-5"})

    def test_case_insensitive_resn_resi_chain_segi_collisions_stay_exact(self):
        # (a) Default ignore_case=on: resn 'LIG' vs 'lig' (both non-empty and empty segi),
        #     resi '10A' vs '10a', plus skipped 1-atom 'drg' colliding with 2-atom 'DRG'
        pdb = (
            "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
            "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C\n"
            "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C\n"
            "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O\n"
            "ATOM      5  CB  ALA A   1       1.986  -0.760  -1.210  1.00  0.00           C\n"
            "HETATM    6  C1  LIG L 501      10.000   0.000   0.000  1.00  0.00      PSDO C\n"
            "HETATM    7  N1  LIG L 501      11.400   0.000   0.000  1.00  0.00      PSDO N\n"
            "HETATM    8  C1  lig L 501      20.000   0.000   0.000  1.00  0.00      PSDO C\n"
            "HETATM    9  N1  lig L 501      21.400   0.000   0.000  1.00  0.00      PSDO N\n"
            "HETATM   10  C1  LIG L 502      30.000   0.000   0.000  1.00  0.00           C\n"
            "HETATM   11  N1  LIG L 502      31.400   0.000   0.000  1.00  0.00           N\n"
            "HETATM   12  C1  lig L 502      40.000   0.000   0.000  1.00  0.00           C\n"
            "HETATM   13  N1  lig L 502      41.400   0.000   0.000  1.00  0.00           N\n"
            "HETATM   14  C1  COF L  10A     50.000   0.000   0.000  1.00  0.00           C\n"
            "HETATM   15  N1  COF L  10A     51.400   0.000   0.000  1.00  0.00           N\n"
            "HETATM   16  C1  COF L  10a     60.000   0.000   0.000  1.00  0.00           C\n"
            "HETATM   17  N1  COF L  10a     61.400   0.000   0.000  1.00  0.00           N\n"
            "HETATM   18  C1  DRG L 503      70.000   0.000   0.000  1.00  0.00           C\n"
            "HETATM   19  N1  DRG L 503      71.400   0.000   0.000  1.00  0.00           N\n"
            "HETATM   20  C1  drg L 503      80.000   0.000   0.000  1.00  0.00           C\n"
            "CONECT    6    7\n"
            "CONECT    8    9\n"
            "CONECT   10   11\n"
            "CONECT   12   13\n"
            "CONECT   14   15\n"
            "CONECT   16   17\n"
            "CONECT   18   19\n"
            "END\n"
        )
        cmd.read_pdbstr(pdb, "case_cpx")

        fast_opts = target_options(1, advanced=False, role=None)
        _, ref_opts = _reference_targets_and_options(1, advanced=False, role=None)
        self.assertEqual(fast_opts, ref_opts)
        lig_opts = [o for o in fast_opts if o["kind"] == "ligand"]
        self.assertEqual(len(lig_opts), 7)
        for opt in lig_opts:
            self.assertEqual(cmd.count_atoms(opt["expression"]), 2, opt["label"])

        # (b) ignore_case_chain=on: chain 'A' vs 'a' and segi 'SEG' vs 'seg' (basic + advanced)
        cmd.reinitialize()
        cmd.undo_mode(cmd.UndoMode.Disable)
        cmd.fab("AVD", "_p1", chain="A")
        cmd.alter("_p1", "segi='SEG'")
        cmd.fab("GG", "_p2", chain="a")
        cmd.alter("_p2", "segi='SEG'")
        cmd.fab("AA", "_p3", chain="A")
        cmd.alter("_p3", "segi='seg'")
        cmd.pseudoatom("_w1", name="O", resn="HOH", resi="900", chain="A", segi="SEG", elem="O", pos=[25.0, 0, 0])
        cmd.create("ic_cpx", "_p1 or _p2 or _p3 or _w1", zoom=0)
        for tmp in ("_p1", "_p2", "_p3", "_w1"):
            cmd.delete(tmp)

        cmd.set("ignore_case_chain", 1)
        try:
            for adv in (False, True):
                fast = target_options(1, advanced=adv, role=None)
                _, ref = _reference_targets_and_options(1, advanced=adv, role=None)
                self.assertEqual(fast, ref)
                prot_opts = [o for o in fast if o["kind"] == "protein" and not o["target"].scope]
                self.assertEqual(len(prot_opts), 3)
                for opt in fast:
                    expected_n = len(opt["target"].indices)
                    self.assertEqual(cmd.count_atoms(opt["expression"]), expected_n, opt["label"])
        finally:
            cmd.set("ignore_case_chain", 0)

    def test_lazy_get_bonds_called_only_for_models_with_duplicate_ligand_atoms(self):
        for i in range(6):
            _make_complex(f"clean_{i:02d}", chains=("A",), with_metal=True)

        orig_get_bonds = cmd.get_bonds
        # 1. Zero duplicate-name ligand residues -> 0 get_bonds calls!
        with patch.object(cmd, "get_bonds", wraps=orig_get_bonds) as m_bonds:
            avail_clean = available_targets(1)
            self.assertEqual(m_bonds.call_count, 0)
            self.assertEqual(len(avail_clean[1]), 12)

        # 2. Add ONE model with duplicate UNL 1 copies -> get_bonds called ONLY ONCE!
        cmd.read_pdbstr(_DUP_LIGAND_PDB, "dup_complex")
        with patch.object(cmd, "get_bonds", wraps=orig_get_bonds) as m_bonds:
            fast_avail = available_targets(1)
            self.assertEqual(m_bonds.call_count, 1)
        ref_avail, _ = _reference_targets_and_options(1)
        self.assertEqual(fast_avail, ref_avail)
        dup_ligs = [t for t in fast_avail[1] if t.model == "dup_complex"]
        self.assertEqual(len(dup_ligs), 2)
        self.assertTrue(all("副本" in t.label for t in dup_ligs))

    def test_hyphenated_and_segi_avoid_resolved_avalanche_and_double_membership(self):
        for i in range(10):
            _make_complex(f"complex-{i:02d}", chains=("A", "B"),
                          segi=("PROA" if i == 0 else ""), with_metal=True)
        cmd.select("pocket_a", 'model "complex-01" and chain "A" and resi 1')

        orig_resolved = Target.resolved
        orig_membership = targets._membership
        with patch.object(Target, "resolved", autospec=True, side_effect=orig_resolved) as m_res, \
                patch.object(targets, "_membership", wraps=orig_membership) as m_mem:
            opts = target_options(1, role="B")
        # All targets have safe model/segi/chain/resi/resn literals -> 0 fallback Target.resolved()!
        self.assertEqual(m_res.call_count, 0)
        # User selection %pocket_a must be evaluated by _membership ONCE (not twice!)
        pocket_calls = [c for c in m_mem.call_args_list if c.args and c.args[0] == "%pocket_a"]
        self.assertEqual(len(pocket_calls), 1)
        self.assertTrue(any(o["expression"] == "%pocket_a" for o in opts))
        # Exact parity against reference
        _, ref_opts = _reference_targets_and_options(1, role="B")
        self.assertEqual(opts, ref_opts)

    def test_undo_isolation_during_target_discovery(self):
        _make_complex("undo_cpx", chains=("A",))
        cmd.undo_mode(cmd.UndoMode.Enable)
        before_coord = list(cmd.get_atom_coords("undo_cpx and index 1"))
        cmd.translate([2.0, 0.0, 0.0], "undo_cpx")
        mode_before = cmd.undo_get_mode()

        available_targets(1)
        target_options(1, advanced=True)

        self.assertEqual(cmd.undo_get_mode(), mode_before)
        cmd.undo()
        after_undo = list(cmd.get_atom_coords("undo_cpx and index 1"))
        for a, b in zip(after_undo, before_coord):
            self.assertAlmostEqual(a, b, places=3)

    def test_multi_structure_m30_o_m_call_counts_and_scaling(self):
        # Build 30 co-crystal complexes with 2 protein chains, 1 ligand, 1 metal
        _make_complex("_tpl", chains=("A", "B"), with_metal=True)
        for i in range(30):
            cmd.create(f"complex-{i:02d}", "_tpl", 1, 1, zoom=0)
        cmd.delete("_tpl")

        orig_iter = cmd.iterate_state
        orig_count = cmd.count_atoms
        orig_bonds = cmd.get_bonds
        with patch.object(cmd, "iterate_state", wraps=orig_iter) as m_iter, \
                patch.object(cmd, "count_atoms", wraps=orig_count) as m_catoms, \
                patch.object(cmd, "get_bonds", wraps=orig_bonds) as m_bonds:
            t0 = time.perf_counter()
            opts = target_options(1, advanced=False, role=None)
            dt_ms = (time.perf_counter() - t0) * 1000.0

        # 30 complexes * (2 protein chains + 1 ligand + 1 metal) = 120 targets
        self.assertEqual(len(opts), 120)
        # O(1) global iterate_state (1 nonpoly pass; 0 protein iterate_state on fast path!)
        self.assertLessEqual(m_iter.call_count, 2)
        # O(1) count_atoms (not 360 per-model calls!)
        self.assertLessEqual(m_catoms.call_count, 5)
        # Lazy get_bonds: 0 calls when no duplicate ligand atoms exist
        self.assertEqual(m_bonds.call_count, 0)
        # Generous CI budget well below legacy 1,273-2,193 ms freeze
        self.assertLess(dt_ms, 500.0, f"M=30 target_options took {dt_ms:.1f} ms")

        # Also verify advanced=True stays O(1) iterate_state & exact parity on a subset check
        with patch.object(cmd, "iterate_state", wraps=orig_iter) as m_iter_adv:
            adv_opts = target_options(1, advanced=True, role=None)
        self.assertLessEqual(m_iter_adv.call_count, 3)
        # 120 base + 30 protein scopes + 30 objects + 30 L-chains (each has LIG+ZN) = 210
        self.assertGreater(len(adv_opts), len(opts))

    def test_combo_popup_single_filter_cached_theme_and_live_i18n(self):
        _make_complex("combo_cpx", chains=("A",), with_metal=True)
        combo = TargetSelectionComboBox()
        self._widgets.append(combo)
        combo.set_options(target_options(1))
        combo.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        combo.resize(320, 36)
        combo.show()
        self.app.processEvents()

        # First open + search query
        combo.showPopup()
        self.app.processEvents()
        self.assertEqual(combo.search_list.count(), combo.count())
        combo.search_edit.setText("LIG")
        self.assertEqual(combo.search_list.count(), 1)
        combo.hidePopup()

        # Second open with non-empty search_edit must call _filter_search ONCE (not twice!)
        # and reuse cached popup stylesheet (0 setStyleSheet calls!)
        orig_filter = combo._filter_search
        orig_qss = combo._search_popup.setStyleSheet
        with patch.object(combo, "_filter_search", wraps=orig_filter) as m_flt, \
                patch.object(combo._search_popup, "setStyleSheet", wraps=orig_qss) as m_qss:
            combo.showPopup()
            self.app.processEvents()
        self.assertEqual(m_flt.call_count, 1)
        self.assertEqual(m_qss.call_count, 0)
        self.assertEqual(combo.search_list.count(), combo.count())
        combo.hidePopup()

        # Changing palette background color refreshes cached popup stylesheet
        pal = combo.palette()
        pal.setColor(QtGui.QPalette.Window, QtGui.QColor("#f4f5f7"))
        combo.setPalette(pal)
        with patch.object(combo._search_popup, "setStyleSheet", wraps=orig_qss) as m_qss2:
            combo.showPopup()
            self.app.processEvents()
        self.assertEqual(m_qss2.call_count, 1)
        combo.hidePopup()

        # Live language change without set_options() updates search_list labels
        i18n.set_language("en_US", persist=False)
        combo.showPopup()
        self.app.processEvents()
        en_texts = [combo.search_list.item(i).text() for i in range(combo.search_list.count())]
        self.assertTrue(any("Chain" in t or "Ligand" in t or "Protein" in t for t in en_texts))
        combo.hidePopup()

    def test_batch_dialog_single_refresh_and_zero_get_object_list_per_ligand(self):
        for i in range(5):
            _make_complex(f"batch-{i:02d}", chains=("A",), with_metal=True)
        # Multi-pose ligand
        cmd.create("batch-00", "batch-00", 1, 2)
        cmd.create("batch-00", "batch-00", 1, 3)

        panel = self._make_inspector()

        # 1. First open_batch_screening calls refresh_candidates ONCE (not twice!)
        orig_refresh = BatchScreeningDialog.refresh_candidates
        with patch.object(BatchScreeningDialog, "refresh_candidates", autospec=True,
                          side_effect=orig_refresh) as m_ref:
            dlg = panel.open_batch_screening()
            self._widgets.append(dlg)
            dlg.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
        self.assertEqual(m_ref.call_count, 1)
        # batch-00 has LIG (3 poses) + ZN (3 poses) = 6; batch-01..04 have 2 each = 8 -> 14 total
        self.assertEqual(len(dlg._candidates), 14)

        # 2. Second open_batch_screening (reuse) calls refresh_candidates ONCE
        with patch.object(BatchScreeningDialog, "refresh_candidates", autospec=True,
                          side_effect=orig_refresh) as m_ref2:
            dlg2 = panel.open_batch_screening()
        self.assertIs(dlg2, dlg)
        self.assertEqual(m_ref2.call_count, 1)

        # 3. refresh_candidates does 0 cmd.get_object_list calls for Target ligands
        #    and calls cmd.count_states at most once per unique model (not once per ligand!)
        orig_ol = cmd.get_object_list
        orig_cs = cmd.count_states
        with patch("interaction_inspector.batch_dialog.target_options",
                   return_value=target_options(1, advanced=False, role=None)), \
                patch.object(cmd, "get_object_list", wraps=orig_ol) as m_ol, \
                patch.object(cmd, "count_states", wraps=orig_cs) as m_cs:
            dlg.refresh_candidates()
        self.assertEqual(m_ol.call_count, 0)
        # 5 unique models (10 ligands) -> 5 count_states calls instead of 10!
        self.assertEqual(m_cs.call_count, 5)

        # 4. Fallback still works for synthetic choice with target=None and no membership
        custom_choice = [
            {"kind": "protein", "label": "rec", "expression": 'model "batch-00" and chain "A"', "target": None},
            {"kind": "ligand", "label": "custom_lig", "expression": 'model "batch-00" and resn "LIG"', "target": None},
        ]
        with patch("interaction_inspector.batch_dialog.target_options", return_value=custom_choice):
            dlg.refresh_candidates()
        self.assertEqual(len(dlg._candidates), 3)

    def test_workspace_switch_and_new_workspace_eliminate_redundant_refreshes(self):
        _make_complex("ws_a", chains=("A",))
        _make_complex("ws_b", chains=("A",))
        panel = self._make_inspector()

        res_a = bridge.run_analysis('model "ws_a" and polymer.protein', 'model "ws_a" and resn "LIG"', name="ws_res_a")
        res_b = bridge.run_analysis('model "ws_b" and polymer.protein', 'model "ws_b" and resn "LIG"', name="ws_res_b")
        panel._commit_result(res_a)
        panel._commit_result(res_b)
        self.app.processEvents()
        self.assertTrue(panel.target_editor.isHidden())

        # 1. switch_workspace with hidden target_editor -> 0 refresh_targets calls!
        with patch.object(panel, "refresh_targets", wraps=panel.refresh_targets) as m_ref:
            self.assertTrue(panel.switch_workspace(res_a["name"]))
        self.assertEqual(m_ref.call_count, 0)
        self.assertEqual(panel.selectors[0].currentText(), res_a["selection_a"])
        self.assertEqual(panel.selectors[1].currentText(), res_a["selection_b"])

        # Expanding target editor via change_targets refreshes targets cleanly
        with patch.object(panel, "refresh_targets", wraps=panel.refresh_targets) as m_ref_exp:
            panel.change_targets.setChecked(True)
        self.assertEqual(m_ref_exp.call_count, 1)
        panel._remember_workspace()

        # 2. switch_workspace back to workspace with saved editing=True -> 1 refresh_targets (not 2!)
        self.assertTrue(panel.switch_workspace(res_b["name"]))
        with patch.object(panel, "refresh_targets", wraps=panel.refresh_targets) as m_ref_edit:
            self.assertTrue(panel.switch_workspace(res_a["name"]))
        self.assertEqual(m_ref_edit.call_count, 1)

        # 3. new_workspace with a freshly loaded complex -> 1 target_options, 0 extra available_targets,
        #    1 validate_selections, debounce stopped, and fresh complex auto-selected!
        _make_complex("ws_fresh", chains=("A",))
        with patch.object(ui, "target_options", wraps=target_options) as m_opts, \
                patch.object(targets, "available_targets", wraps=available_targets) as m_avail, \
                patch.object(panel, "validate_selections", wraps=panel.validate_selections) as m_val:
            self.assertTrue(panel.new_workspace())
        self.assertEqual(m_opts.call_count, 1)
        self.assertEqual(m_avail.call_count, 0)
        self.assertEqual(m_val.call_count, 1)
        self.assertFalse(panel.debounce.isActive())
        self.assertIn("ws_fresh", panel.selectors[0].currentText())
        self.assertIn("ws_fresh", panel.selectors[1].currentText())
        self.assertTrue(panel.run_button.isEnabled())

        # 4. new_workspace ignores 0-atom molecules emptied via cmd.remove()
        res_fresh = bridge.run_analysis(
            'model "ws_fresh" and polymer.protein', 'model "ws_fresh" and resn "LIG"', name="ws_res_fresh"
        )
        panel._commit_result(res_fresh)
        self.app.processEvents()
        _make_complex("ws_new_real", chains=("A",))
        cmd.fab("AA", "empty_removed", chain="A")
        cmd.remove("empty_removed")
        self.assertTrue(panel.new_workspace())
        self.assertIn("ws_new_real", panel.selectors[0].currentText())
        self.assertIn("ws_new_real", panel.selectors[1].currentText())
        self.assertTrue(panel.run_button.isEnabled())


if __name__ == "__main__":
    unittest.main()
