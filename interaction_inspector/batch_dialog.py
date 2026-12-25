"""Batch multi-ligand / multi-pose analysis wizard feeding directly into FingerprintDialog."""

from pymol import cmd

from . import bridge
from .controls import ActionButton, StyledCheckBox, TargetComboBox
from .dialog_kit import configure_dialog
from .qt_compat import QtCore, QtGui, QtWidgets
from .science_job import ScienceJob
from .structure_guard import _identity, _pause_undo, capture_signature
from .targets import _count_states, _private_objects, _safe_pause_undo, target_options
from .theme import PluginTheme, apply_dialog_theme, host_background
from .trajectory_engine import ReceptorPlanCache
from .trajectory_reader import _static_selection


_PYMOL_INTERNAL_SELECTIONS = frozenset({
    "pk1", "pk2", "pk3", "pk4", "pkmol", "pkresi", "pkchain", "pksegi", "pkobject", "lb", "rb",
})


def _is_internal_selection(choice, private_objects=None, private_selections=None):
    """Return True if ``choice`` points to a PyMOL internal or plugin-owned selection/object."""
    expr = str(choice.get("expression") or "").strip()
    if choice.get("kind") == "selection" or expr.startswith("%"):
        sel_name = expr[1:] if expr.startswith("%") else expr
        if private_selections and sel_name in private_selections:
            return True
        if sel_name in _PYMOL_INTERNAL_SELECTIONS or sel_name.startswith("_"):
            return True
    target = choice.get("target")
    if private_objects and target is not None and getattr(target, "model", None) in private_objects:
        return True
    return False


def _compute_batch_item(prepared, cache, progress=None, cancel=None):
    with cache.activate():
        return bridge.compute_analysis(prepared, progress=progress, cancel=cancel)


class _BatchCheckDelegate(QtWidgets.QStyledItemDelegate):
    """Draw crisp Workbench checkboxes matching QCheckBox across dark/light themes."""

    def __init__(self, dialog):
        super().__init__(dialog)
        self._dialog = dialog

    def paint(self, painter, option, index):
        opt = QtWidgets.QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        checked = (opt.checkState == QtCore.Qt.Checked)
        v = self._dialog.theme.values if getattr(self._dialog, "theme", None) else {}
        rect = option.rect
        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing, True)
        # Row background (selected / hover / alternating)
        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        hovered = bool(option.state & QtWidgets.QStyle.State_MouseOver)
        if selected:
            bg = QtGui.QColor(v.get("selected", "#264f78"))
        elif hovered:
            bg = QtGui.QColor(v.get("hover", "#353941"))
        elif index.row() % 2 == 1:
            bg = QtGui.QColor(v.get("surface", "#32363c"))
        else:
            bg = QtGui.QColor(v.get("base", "#2b2e33"))
        bg_rect = QtCore.QRectF(rect).adjusted(2, 1, -2, -1)
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(bg)
        painter.drawRoundedRect(bg_rect, 5, 5)
        # Custom anti-aliased checkbox matching QCheckBox
        box = QtCore.QRectF(rect.left() + 10, rect.center().y() - 7.5, 15.0, 15.0)
        if checked:
            accent = QtGui.QColor(v.get("accent", "#2b82e6"))
            painter.setPen(QtGui.QPen(accent, 1.0))
            painter.setBrush(accent)
            painter.drawRoundedRect(box, 3.5, 3.5)
            pen = QtGui.QPen(QtGui.QColor("#ffffff"), 1.8, QtCore.Qt.SolidLine,
                             QtCore.Qt.RoundCap, QtCore.Qt.RoundJoin)
            painter.setPen(pen)
            path = QtGui.QPainterPath()
            path.moveTo(box.left() + 3.4, box.top() + 7.8)
            path.lineTo(box.left() + 6.4, box.top() + 10.8)
            path.lineTo(box.left() + 11.8, box.top() + 4.4)
            painter.drawPath(path)
        else:
            painter.setPen(QtGui.QPen(QtGui.QColor(v.get("border", "#555555")), 1.2))
            painter.setBrush(QtGui.QColor(v.get("base", "#2b2e33")))
            painter.drawRoundedRect(box, 3.5, 3.5)
        # Item label text
        text_rect = rect.adjusted(34, 0, -10, 0)
        ink = QtGui.QColor(v.get("select_ink" if selected else "text", "#e6e8ec"))
        painter.setPen(ink)
        painter.setFont(opt.font)
        from .i18n import tr
        elided = QtGui.QFontMetrics(opt.font).elidedText(tr(opt.text), QtCore.Qt.ElideMiddle, max(20, text_rect.width()))
        painter.drawText(text_rect, QtCore.Qt.AlignVCenter | QtCore.Qt.AlignLeft, elided)
        painter.restore()

    def sizeHint(self, option, index):
        base = super().sizeHint(option, index)
        return QtCore.QSize(base.width() + 28, max(32, base.height() + 6))

    def editorEvent(self, event, model, option, index):
        if event.type() == QtCore.QEvent.MouseButtonRelease and event.button() == QtCore.Qt.LeftButton:
            cur = index.data(QtCore.Qt.CheckStateRole)
            nxt = QtCore.Qt.Unchecked if cur == QtCore.Qt.Checked else QtCore.Qt.Checked
            model.setData(index, nxt, QtCore.Qt.CheckStateRole)
            return True
        return super().editorEvent(event, model, option, index)


class BatchScreeningDialog(QtWidgets.QDialog):
    """Queue multiple ligands or docking poses against one receptor, then open comparison."""
    batch_completed = QtCore.Signal(object)  # emits list of (prepared, computed, label)

    def __init__(self, parent=None, *, settings=None, water_selection=None,
                 overlap_mode="auto", theme=None):
        super().__init__(parent)
        self.settings = dict(settings or {})
        self.water_selection = water_selection
        self.overlap_mode = overlap_mode
        self._busy = False
        self._cancel_requested = False
        self._queue = []
        self._current_index = 0
        self._completed = []
        self._job = None
        self._current_prepared = None
        self._current_label = ""
        self._candidates = []
        self._receptor_plan_cache = ReceptorPlanCache()
        self._receptor_snapshot = None

        scaffold = configure_dialog(
            self,
            "批量配体分析（多配体 / 多对接构象）",
            "选定受体 A 与多个配体/Pose，后台依次分析并自动汇入「配体接触对比」。",
            size=(740, 580),
            min_size=(560, 440),
            object_name="iiBatchScreening",
            margins=(16, 14, 16, 14),
            spacing=10,
            modal=False,
        )
        self.setWindowTitle("批量分析多配体 · 直通指纹对比")
        outer = scaffold.layout

        self.refresh_button = ActionButton("刷新对象")
        self.refresh_button.clicked.connect(self.refresh_candidates)
        if scaffold.title_row is not None:
            scaffold.title_row.addWidget(self.refresh_button, 0, QtCore.Qt.AlignVCenter)

        # Receptor A selector
        rec_row = QtWidgets.QHBoxLayout()
        rec_row.setSpacing(8)
        rec_badge = QtWidgets.QLabel("受体 A")
        rec_badge.setObjectName("iiA")
        rec_row.addWidget(rec_badge)
        self.receptor_combo = TargetComboBox()
        self.receptor_combo.currentIndexChanged.connect(self._sync_selection_summary)
        rec_row.addWidget(self.receptor_combo, 1)
        outer.addLayout(rec_row)

        # Ligand B checklist toolbar (search kept wide; expand_states placed in options row below)
        list_bar = QtWidgets.QHBoxLayout()
        list_bar.setSpacing(8)
        lig_badge = QtWidgets.QLabel("待测配体 / Pose")
        lig_badge.setObjectName("iiB")
        list_bar.addWidget(lig_badge)
        self.search_edit = QtWidgets.QLineEdit()
        self.search_edit.setPlaceholderText("筛选配体名称或对象…")
        self.search_edit.setClearButtonEnabled(True)
        self.search_edit.textChanged.connect(self._apply_search_filter)
        list_bar.addWidget(self.search_edit, 1)
        self.select_all_btn = ActionButton("全选")
        self.select_all_btn.clicked.connect(lambda: self._check_visible(True))
        self.clear_all_btn = ActionButton("全不选")
        self.clear_all_btn.clicked.connect(lambda: self._check_visible(False))
        list_bar.addWidget(self.select_all_btn)
        list_bar.addWidget(self.clear_all_btn)
        outer.addLayout(list_bar)

        self.ligand_list = QtWidgets.QListWidget()
        self.ligand_list.setObjectName("iiBatchList")
        self.ligand_list.setAlternatingRowColors(True)
        self.ligand_list.setItemDelegate(_BatchCheckDelegate(self))
        self.ligand_list.itemChanged.connect(self._sync_selection_summary)
        outer.addWidget(self.ligand_list, 1)

        options_row = QtWidgets.QHBoxLayout()
        options_row.setSpacing(16)
        self.expand_states_check = StyledCheckBox("展开多态对接 Pose")
        self.expand_states_check.setToolTip("若配体对象包含多个构象 state（如 Vina/Glide SDF），自动拆分为独立 Pose 逐个对比")
        self.expand_states_check.setChecked(True)
        self.expand_states_check.toggled.connect(self.refresh_candidates)
        options_row.addWidget(self.expand_states_check)
        self.auto_open_compare = StyledCheckBox("分析完成后自动打开「配体接触对比」矩阵")
        self.auto_open_compare.setChecked(True)
        options_row.addWidget(self.auto_open_compare)
        options_row.addStretch(1)
        outer.addLayout(options_row)

        self.progress = QtWidgets.QProgressBar()
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(5)
        self.progress.hide()
        outer.addWidget(self.progress)

        footer = QtWidgets.QHBoxLayout()
        footer.setSpacing(8)
        self.status_label = QtWidgets.QLabel("请选择受体并勾选至少 2 个待测配体或 Pose。")
        self.status_label.setObjectName("iiMuted")
        self.status_label.setWordWrap(True)
        self.status_label.setMinimumWidth(0)
        footer.addWidget(self.status_label, 1)
        self.cancel_button = ActionButton("取消")
        self.cancel_button.setEnabled(False)
        self.cancel_button.clicked.connect(self.cancel)
        footer.addWidget(self.cancel_button)
        self.run_button = ActionButton("开始批量分析")
        self.run_button.setObjectName("iiRun")
        self.run_button.setDefault(True)
        self.run_button.clicked.connect(self.run_batch)
        footer.addWidget(self.run_button)
        self.close_button = ActionButton("关闭")
        self.close_button.setObjectName("iiSecondaryBtn")
        self.close_button.clicked.connect(self.close)
        footer.addWidget(self.close_button)
        outer.addLayout(footer)

        self.set_theme(theme or PluginTheme(host_background()))
        self.refresh_candidates()
        self.search_edit.setFocus()
        scaffold.finalize()

    def set_theme(self, theme):
        self.theme = theme
        apply_dialog_theme(self, theme)

    def refresh_candidates(self):
        if self._busy:
            return
        try:
            discovered = target_options(advanced=False, role=None)
        except Exception:
            discovered = []
        priv_objs = _private_objects()
        priv_sels = set(bridge.display_selections())
        discovered = [
            c for c in discovered
            if not _is_internal_selection(c, private_objects=priv_objs, private_selections=priv_sels)
        ]
        prev_rec = self.receptor_combo.currentData()
        self.receptor_combo.blockSignals(True)
        self.receptor_combo.clear()
        receptors = [c for c in discovered if c.get("kind") == "protein"] or list(discovered)
        for item in receptors:
            self.receptor_combo.addItem(item["label"], item["expression"])
        if prev_rec:
            idx = self.receptor_combo.findData(prev_rec)
            if idx >= 0:
                self.receptor_combo.setCurrentIndex(idx)
        self.receptor_combo.blockSignals(False)

        # Build ligand / multi-pose candidates
        self.ligand_list.blockSignals(True)
        self.ligand_list.setUpdatesEnabled(False)
        try:
            self.ligand_list.clear()
            self._candidates = []
            expand = self.expand_states_check.isChecked()
            ligand_choices = [c for c in discovered if c.get("kind") != "protein"]
            if not ligand_choices:
                ligand_choices = [c for c in discovered if c.get("expression") != self.receptor_combo.currentData()]
            model_states = {}

            def _model_state_count(model_name):
                count = model_states.get(model_name)
                if count is None:
                    count = _count_states(model_name)
                    model_states[model_name] = count
                return count

            with _safe_pause_undo():
                for choice in ligand_choices:
                    expr = choice["expression"]
                    label = choice["label"]
                    n_states = 1
                    if expand:
                        try:
                            target = choice.get("target")
                            if target is not None and getattr(target, "model", None):
                                n_states = max(1, _model_state_count(target.model))
                            elif choice.get("membership"):
                                objs = {m for m, _st, _idxs in choice["membership"]}
                                n_states = max([_model_state_count(o) for o in objs] or [1])
                            else:
                                objs = cmd.get_object_list("(" + expr + ")")
                                n_states = max([_model_state_count(o) for o in objs] or [1])
                        except Exception:
                            n_states = 1
                    if expand and n_states > 1:
                        cap = min(n_states, 50)
                        for st in range(1, cap + 1):
                            entry = dict(expression=expr, state=st, label="{} · Pose #{}".format(label, st))
                            self._add_candidate_item(entry, checked=(st <= 10))
                    else:
                        entry = dict(expression=expr, state=1, label=label)
                        self._add_candidate_item(entry, checked=True)
        finally:
            self.ligand_list.setUpdatesEnabled(True)
            self.ligand_list.blockSignals(False)
        self._apply_search_filter()
        self._sync_selection_summary()

    def _add_candidate_item(self, entry, *, checked=True):
        idx = len(self._candidates)
        self._candidates.append(entry)
        item = QtWidgets.QListWidgetItem(entry["label"])
        item.setData(QtCore.Qt.UserRole, idx)
        item.setToolTip("{} (state {})".format(entry["expression"], entry["state"]))
        item.setFlags(item.flags() | QtCore.Qt.ItemIsUserCheckable)
        item.setCheckState(QtCore.Qt.Checked if checked else QtCore.Qt.Unchecked)
        self.ligand_list.addItem(item)

    def _apply_search_filter(self, *_):
        query = self.search_edit.text().strip().lower()
        for row in range(self.ligand_list.count()):
            item = self.ligand_list.item(row)
            visible = not query or query in item.text().lower()
            item.setHidden(not visible)

    def _check_visible(self, state):
        self.ligand_list.blockSignals(True)
        for row in range(self.ligand_list.count()):
            item = self.ligand_list.item(row)
            if not item.isHidden():
                item.setCheckState(QtCore.Qt.Checked if state else QtCore.Qt.Unchecked)
        self.ligand_list.blockSignals(False)
        self._sync_selection_summary()

    def checked_entries(self):
        selected = []
        rec_expr = self.receptor_combo.currentData()
        for row in range(self.ligand_list.count()):
            item = self.ligand_list.item(row)
            if item.checkState() == QtCore.Qt.Checked:
                entry = self._candidates[item.data(QtCore.Qt.UserRole)]
                if entry["expression"] != rec_expr:
                    selected.append(entry)
        return selected

    def _sync_selection_summary(self, *_):
        if self._busy:
            return
        rec = self.receptor_combo.currentData()
        picked = self.checked_entries()
        self.run_button.setEnabled(bool(rec) and len(picked) >= 1)
        if not rec:
            self.status_label.setText("未检测到可用受体对象，请先在 PyMOL 中载入复合物结构。")
        elif not picked:
            self.status_label.setText("请至少勾选 1 个配体或对接 Pose。")
        else:
            self.status_label.setText("已选 {} 个配体 / Pose；点击“开始批量分析”排队计算。".format(len(picked)))

    def _set_busy(self, busy):
        self._busy = busy
        for w in (self.receptor_combo, self.ligand_list, self.refresh_button,
                  self.select_all_btn, self.clear_all_btn, self.expand_states_check, self.run_button):
            w.setEnabled(not busy)
        self.cancel_button.setEnabled(busy)
        self.progress.setVisible(busy)

    def run_batch(self):
        if self._busy:
            return
        rec = self.receptor_combo.currentData()
        entries = self.checked_entries()
        if not rec or not entries:
            return
        self._queue = [(rec, entry) for entry in entries]
        self._current_index = 0
        self._completed = []
        self._cancel_requested = False
        self._receptor_plan_cache.clear()
        self._release_receptor_snapshot()
        self._set_busy(True)
        self.progress.setRange(0, len(self._queue))
        self.progress.setValue(0)
        QtCore.QTimer.singleShot(0, self._run_next)

    def _release_receptor_snapshot(self):
        snap = self._receptor_snapshot
        self._receptor_snapshot = None
        if snap is not None:
            lease = snap.get("lease")
            if lease is not None:
                try:
                    lease.close()
                except Exception:
                    pass

    def _capture_receptor_snapshot(self, rec_expr, prepared):
        if prepared["selection_resolution"]["active"] or self.water_selection:
            return None
        objects = set(cmd.get_object_list("(all)"))
        if not _static_selection(rec_expr, objects):
            return None
        if self.water_selection and not _static_selection(self.water_selection, objects):
            return None
        ids_a = prepared["ids_a"]
        rec_objs = sorted({atom["object"] for atom in prepared["atoms"] if atom["id"] in ids_a})
        if len(rec_objs) != 1:
            return None
        rec_obj = rec_objs[0]
        if cmd.count_states(bridge._model_selection(rec_obj)) != 1 or cmd.count_discrete(bridge._model_selection(rec_obj)):
            return None
        rec_atoms = [atom for atom in prepared["atoms"] if atom["object"] == rec_obj]
        rec_atom_ids = {atom["id"] for atom in rec_atoms}
        rec_bonds = [bond for bond in prepared["bonds"] if bond[0] in rec_atom_ids and bond[1] in rec_atom_ids]
        rec_scopes = {tuple(s) for s in prepared["nonzero_scopes"] if s and s[0] == rec_obj}
        with _pause_undo():
            lease = capture_signature(
                rec_expr, rec_expr, 1, None,
                structure=(rec_atoms, rec_bonds, set(ids_a), set(), {rec_obj: 1}, rec_scopes),
                allow_overlap=True,
            )
        return dict(
            rec_expr=rec_expr, rec_obj=rec_obj, lease=lease, identity=lease._identity,
            atoms=rec_atoms, bonds=rec_bonds, ids_a=set(ids_a),
            object_states={rec_obj: 1}, nonzero_scopes=rec_scopes,
            selection_a=prepared["selection_a"],
            requested_selection_a=prepared["requested_selection_a"],
        )

    def _prepare_with_shared_receptor(self, rec_expr, entry):
        snap = self._receptor_snapshot
        lig_expr = entry["expression"]
        state = int(entry["state"])
        if snap is not None and snap["rec_expr"] == rec_expr:
            try:
                with _pause_undo():
                    lease = snap["lease"]
                    if (lease.closed or lease.scope not in cmd.get_names("selections")
                            or _identity(lease.scope) != snap["identity"]
                            or cmd.count_states(bridge._model_selection(snap["rec_obj"])) != 1):
                        self._release_receptor_snapshot()
                        snap = None
                    else:
                        objects = set(cmd.get_object_list("(all)"))
                        lig_objs = set(cmd.get_object_list("({})".format(lig_expr)))
                        if (not _static_selection(lig_expr, objects)
                                or not lig_objs or snap["rec_obj"] in lig_objs
                                or cmd.count_discrete(bridge._model_selection(snap["rec_obj"]))):
                            snap = None
                        else:
                            # Read only ligand-side structure (skipping the whole receptor protein!)
                            lig_atoms, lig_bonds, _, lig_ids_b, lig_obj_states, lig_scopes = bridge._read_structure(
                                lig_expr, lig_expr, state, self.water_selection, allow_overlap=True)
                            if self.water_selection and snap["rec_obj"] in lig_obj_states:
                                snap = None
                            elif snap is not None:
                                # Exclude any receptor-object water overlap if water_selection pulled it in
                                rec_atom_ids = {a["id"] for a in snap["atoms"]}
                                filtered_lig = [a for a in lig_atoms if a["id"] not in rec_atom_ids]
                                filtered_ids = {a["id"] for a in filtered_lig}
                                filtered_bonds = [b for b in lig_bonds if b[0] in filtered_ids and b[1] in filtered_ids]
                                all_atoms = snap["atoms"] + filtered_lig
                                all_bonds = snap["bonds"] + filtered_bonds
                                ids_a = set(snap["ids_a"])
                                ids_b = set(lig_ids_b)
                                if ids_a & ids_b:
                                    raise ValueError("A 与 B 包含相同原子，请选择互不重叠的两个目标。")
                                obj_states = dict(snap["object_states"])
                                obj_states.update(lig_obj_states)
                                scopes = set(snap["nonzero_scopes"]) | set(lig_scopes)
                                resolution = {
                                    "active": False, "mode": self.overlap_mode, "reason": "",
                                    "excluded_residues": [], "excluded_atoms": [],
                                    "selection_a": snap["selection_a"], "selection_b": lig_expr,
                                    "requested_selection_a": snap["requested_selection_a"],
                                    "requested_selection_b": lig_expr, "state": state,
                                }
                                prepared = dict(
                                    atoms=all_atoms, bonds=all_bonds, ids_a=ids_a, ids_b=ids_b,
                                    settings=dict(self.settings), nonzero_scopes=scopes,
                                    selection_a=snap["selection_a"], selection_b=lig_expr,
                                    requested_selection_a=snap["requested_selection_a"],
                                    requested_selection_b=lig_expr,
                                    selection_resolution=resolution, overlap_mode=self.overlap_mode,
                                    water_selection=self.water_selection, state=state,
                                    name_base="ia_result", object_states=obj_states,
                                    radius=bridge.DEFAULT_LINE_RADIUS, label_mode="auto",
                                    finalized=False,
                                )
                                prepared["source_guard"] = capture_signature(
                                    snap["requested_selection_a"], lig_expr, state,
                                    self.water_selection, structure=prepared, allow_overlap=False)
                                return prepared
            except ValueError:
                raise
            except Exception:
                self._release_receptor_snapshot()

        prepared = bridge.prepare_analysis(
            rec_expr, lig_expr, settings=self.settings,
            state=state, water_selection=self.water_selection,
            overlap_mode=self.overlap_mode,
        )
        if self._receptor_snapshot is None:
            try:
                self._receptor_snapshot = self._capture_receptor_snapshot(rec_expr, prepared)
            except Exception:
                self._release_receptor_snapshot()
        return prepared

    def _run_next(self):
        if self._cancel_requested or self._current_index >= len(self._queue):
            self._finish_batch()
            return
        rec_expr, entry = self._queue[self._current_index]
        self._current_label = entry["label"]
        self.status_label.setText("正在分析 ({}/{})：{}…".format(
            self._current_index + 1, len(self._queue), self._current_label))
        try:
            prepared = self._prepare_with_shared_receptor(rec_expr, entry)
            self._current_prepared = prepared
        except Exception as error:
            self._current_index += 1
            self.progress.setValue(self._current_index)
            self.status_label.setText("跳过 {}：{}".format(self._current_label, error))
            QtCore.QTimer.singleShot(0, self._run_next)
            return

        job = self._job = ScienceJob(
            _compute_batch_item,
            {"prepared": prepared, "cache": self._receptor_plan_cache},
            self,
        )
        job.finished.connect(self._on_item_finished)
        job.failed.connect(self._on_item_failed)
        job.cancelled.connect(self._on_item_cancelled)
        job.done.connect(lambda j=job: self._cleanup_job(j))
        job.start()

    def _on_item_finished(self, computed):
        prepared = self._current_prepared
        self._current_prepared = None
        if prepared is not None and not self._cancel_requested:
            self._completed.append((prepared, computed, self._current_label))
        elif prepared is not None:
            bridge.discard_analysis(prepared)
        self._current_index += 1
        self.progress.setValue(self._current_index)
        QtCore.QTimer.singleShot(0, self._run_next)

    def _on_item_cancelled(self):
        if self._current_prepared is not None:
            bridge.discard_analysis(self._current_prepared)
            self._current_prepared = None
        QtCore.QTimer.singleShot(0, self._finish_batch)

    def _on_item_failed(self, message):
        if self._current_prepared is not None:
            bridge.discard_analysis(self._current_prepared)
            self._current_prepared = None
        self._current_index += 1
        self.progress.setValue(self._current_index)
        self.status_label.setText("跳过 {}：{}".format(self._current_label, message))
        QtCore.QTimer.singleShot(0, self._run_next)

    def _cleanup_job(self, job):
        if self._job is job:
            self._job = None
        job.deleteLater()

    def _finish_batch(self):
        self._release_receptor_snapshot()
        self._set_busy(False)
        count = len(self._completed)
        if count:
            payload = dict(
                items=list(self._completed),
                open_comparison=self.auto_open_compare.isChecked(),
            )
            self._completed = []
            self.status_label.setText(
                "批量分析完成：成功 {} / {} 个体系。".format(count, len(self._queue))
                + ("（已取消剩余项）" if self._cancel_requested else "")
            )
            self.batch_completed.emit(payload)
        else:
            self.status_label.setText("批量分析未产生有效结果，请检查选区与结构。")

    def cancel(self):
        self._cancel_requested = True
        self.cancel_button.setEnabled(False)
        if self._job is not None:
            self._job.cancel()

    def cancel_and_release(self):
        self.cancel()
        self._release_receptor_snapshot()
        if self._current_prepared is not None:
            bridge.discard_analysis(self._current_prepared)
            self._current_prepared = None
        for prepared, _computed, _label in self._completed:
            bridge.discard_analysis(prepared)
        self._completed = []

    def closeEvent(self, event):
        self.cancel_and_release()
        super().closeEvent(event)
