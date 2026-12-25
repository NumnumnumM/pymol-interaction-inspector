"""Runtime workspace switching for the native inspector sidebar."""
from copy import deepcopy

from pymol import cmd
from .qt_compat import QtCore

from . import bridge
from .i18n import tr
from .structure_guard import _pause_undo
from .workspaces import source_objects, workspace_title


class WorkspaceMixin:
    def _sync_workspace_selector(self):
        self._workspaces = {entry["result"]["name"]: entry for entry in self._workspaces.values()}
        box = self.workspace_selector
        box.blockSignals(True)
        box.clear()
        box.addItem(tr("新体系 · 选择分析目标"), None)
        for name, entry in self._workspaces.items():
            title = entry.get("title") or workspace_title(entry["result"])
            if entry.get("stale"):
                title += tr(" · 旧快照")
            box.addItem(tr(title), name)
            result = entry["result"]
            box.setItemData(box.count() - 1, tr("{}\nA: {}\nB: {}\n{} 条接触".format(
                title, result["selection_a"], result["selection_b"], len(result["interactions"]))), QtCore.Qt.ToolTipRole)
        target = self.result.get("name") if self.result is not None else None
        box.setCurrentIndex(max(0, box.findData(target)))
        box.blockSignals(False)
        if hasattr(self, "workspace_count_badge"):
            count = len(self._workspaces)
            raw = "{} 体系".format(count)
            rendered = tr(raw)
            self.workspace_count_badge.setProperty("_ii_src_text", raw)
            self.workspace_count_badge.setProperty("_ii_last_text", rendered)
            self.workspace_count_badge.setText(rendered)
            self.workspace_count_badge.setVisible(count > 0)
        if hasattr(self, "workspace_bar"):
            # Progressive disclosure: hide workspace switcher on fresh/single-system sessions.
            count = len(self._workspaces)
            self.workspace_bar.setVisible(count > 1 or (count >= 1 and self.result is None))
        self.clear_workspaces_action.setEnabled(bool(self._workspaces) and not self._busy)
        self._sync_extended_actions()

    def _workspace_selected(self, index):
        name = self.workspace_selector.itemData(index)
        if name is None:
            self.new_workspace()
        else:
            self.switch_workspace(name)

    def _workspace_ui_state(self):
        return dict(selectors=[self.result.get("requested_selection_" + side, self.result["selection_" + side])
                               for side in ("a", "b")],
                    overlap_mode=self.result.get("overlap_mode", "auto"),
                    settings=dict(self.result["parameters"]), water=self.result.get("water_selection") or "",
                    line_width=self._line_width_val(), label_mode=self._label_mode_val(),
                    focus_mode=self._focus_mode_val(), radius=self._focus_radius_val(),
                    lock_camera=self._lock_camera_val(), atom_labels=self._atom_labels_val(),
                    query=self.residue_search.text(), types=[k for k, v in self.filters.items() if v.isChecked()],
                    visible_indices=list(self.visible_indices),
                    evidence=self._evidence_filter, scope=deepcopy(self.selection_scope),
                    selection_indices=None if self._selection_indices is None else set(self._selection_indices),
                    page=self.tabs.currentWidget(), indices=list(self.active_indices), current=self.current_index,
                    pair=self._pair_selected, collapsed=self._evidence_collapsed,
                    evidence_height=self._evidence_height, editing=self.change_targets.isChecked(),
                    target_advanced=self.advanced_targets.isChecked(),
                    ligand_diagram=self.ligand_diagram.view_state())

    def _remember_workspace(self, leaving=False):
        if self.result is None or self._restoring_workspace or self._suspending_workspace:
            return
        entry = next((e for e in self._workspaces.values() if e["result"] is self.result), None)
        if entry is None:
            return
        inventory = self._workspace_visibility.molecular_objects()
        if inventory == entry.get("inventory") or entry.get("view") is None:
            entry["view"] = tuple(cmd.get_view())
            entry["overview"] = deepcopy(self._overview)
            entry["focused"] = self._overview is not None
        # Loading a foreign object can auto-zoom the viewport. Keep this
        # system's preceding camera instead of recording that foreign view.
        entry["ui"] = self._workspace_ui_state()
        entry["stale"] = self._source_stale
        entry["reason"] = self._stale_reason
        entry["source_visibility"] = self._workspace_visibility.snapshot(self.result)

    def _remember_workspace_action(self):
        if self.result is None or self._restoring_workspace or self._suspending_workspace:
            return
        entry = next((e for e in self._workspaces.values() if e["result"] is self.result), None)
        if entry is not None:
            entry["inventory"] = self._workspace_visibility.molecular_objects()
            self._remember_workspace()

    def _suspend_current_workspace(self):
        if self.result is None:
            return
        self._remember_workspace(leaving=True)
        self._suspending_workspace = True
        try:
            self._return_to_overview()
        finally:
            self._suspending_workspace = False
        bridge.suspend_result(self.result)

    def _restore_workspace_ui(self, entry):
        ui = entry.get("ui") or {}
        result = entry["result"]
        advanced = bool(ui.get("target_advanced", False))
        self.advanced_targets.blockSignals(True)
        self.advanced_targets.setChecked(advanced)
        self.advanced_targets.blockSignals(False)
        self._set_target_advanced(advanced, refresh=False)
        self.auto_exclude_region.blockSignals(True)
        self.auto_exclude_region.setChecked(ui.get("overlap_mode", result.get("overlap_mode", "auto")) == "auto")
        self.auto_exclude_region.blockSignals(False)
        requested = [result.get("requested_selection_" + side, result["selection_" + side]) for side in ("a", "b")]
        for box, text in zip(self.selectors, ui.get("selectors", requested)):
            box.blockSignals(True)
            box.setCurrentText(text)
            box.blockSignals(False)
        self._committed_receptor_model = self._selector_model(0)
        self._sync_target_b_scope(reset_scope=True)
        settings = ui.get("settings", result["parameters"])
        self._restore_workspace_settings(settings, ui)
        self.residue_search.blockSignals(True)
        self.residue_search.setText(ui.get("query", ""))
        self.residue_search.blockSignals(False)
        self._evidence_filter = ui.get("evidence")
        self.selection_scope = deepcopy(ui.get("scope"))
        self._selection_indices = ui.get("selection_indices")
        for kind, button in self.filters.items():
            button.blockSignals(True)
            button.setChecked(kind in ui.get("types", self.filters))
            button.blockSignals(False)
            if not self._source_stale:
                bridge.set_visible(result, kind, button.isChecked())
        if not self._source_stale:
            bridge.set_line_width(result, self._line_width_val())
            bridge.set_label_mode(result, self._label_mode_val())
            bridge.configure_focus(result, self._focus_mode_val(), self._focus_radius_val(),
                                   self._lock_camera_val(), atom_labels=self._atom_labels_val(), refresh=False)
        self.tabs.blockSignals(True)
        self.tabs.setCurrentWidget(ui.get("page", self.summary))
        self.tabs.blockSignals(False)
        page = self.tabs.currentWidget()
        self.view_navigation.set_current({self.summary: "pair", self.contacts: "contact",
                                          self.ligand_diagram: "diagram", self.interaction_map: "diagram",
                                          self.warnings: "warnings"}[page])
        if hasattr(self, "_sync_diagram_mode_bar"):
            self._sync_diagram_mode_bar()
        self._evidence_collapsed = ui.get("collapsed", True)
        self._evidence_height = ui.get("evidence_height", self._evidence_height)
        self.current_index = ui.get("current")
        self.active_indices = list(ui.get("indices", ()))
        self._pair_selected = ui.get("pair", False)
        self.refresh_results()
        indices = [i for i in ui.get("indices", ()) if i in self.visible_indices]
        current = ui.get("current")
        self._set_evidence(indices, current, ui.get("pair", False))
        self.ligand_diagram.restore_view_state(ui.get("ligand_diagram"))
        if indices and entry.get("focused") and not self._source_stale:
            self._locate(toggle=False, move_camera=False)
            self._overview = deepcopy(entry.get("overview"))
            self._update_locate_buttons()
        self.change_targets.blockSignals(True)
        self.change_targets.setChecked(ui.get("editing", False))
        self.change_targets.blockSignals(False)
        self._edit_targets(ui.get("editing", False))
        self._update_dirty()

    def switch_workspace(self, name):
        if self._busy:
            self._sync_workspace_selector()
            return False
        entry = self._workspaces.get(name)
        if entry is None:
            return False
        if self.result is entry["result"]:
            self._sync_workspace_selector()
            return True
        try:
            self._suspend_current_workspace()
        except Exception as error:
            self._notice("无法切换体系 · " + str(error))
            self._sync_workspace_selector()
            return False
        self._restoring_workspace = True
        try:
            stale, reason = entry.get("stale", False), entry.get("reason", "")
            if not stale:
                try:
                    bridge.resume_result(entry["result"])
                except Exception as error:
                    stale, reason = True, str(error)
            self._display_result(entry["result"], scene=not stale, refresh=False)
            self._source_stale, self._stale_reason = stale, reason
            entry["stale"], entry["reason"] = stale, reason
            if stale:
                self._source_guard = None
                self._workspace_visibility.forget(entry["result"])
            else:
                self._workspace_visibility.activate(entry["result"], entry.get("source_visibility"))
            self._restore_workspace_ui(entry)
            if not stale and entry.get("view"):
                with _pause_undo():
                    if cmd.get_state() != entry["result"]["state"]:
                        cmd.set("state", entry["result"]["state"])
                    if tuple(cmd.get_view()) != tuple(entry["view"]):
                        cmd.set_view(entry["view"], quiet=1)
                bridge.refresh_focus_labels(self.result)
            if not stale:
                # Once explicitly restored, this system owns the current
                # viewport again even though other complexes remain loaded.
                entry["inventory"] = self._workspace_visibility.molecular_objects()
            if stale:
                self._notice("旧快照 · " + (reason or "来源已变化，请重新分析后再进行三维定位。"))
        finally:
            self._restoring_workspace = False
            self._sync_workspace_selector()
        return True

    def new_workspace(self, _checked=False):
        if self._busy:
            return False
        self._suspend_current_workspace()
        self._reset_result_ui(validate=False)
        self._workspace_visibility.draft()
        for box in self.selectors:
            box.blockSignals(True)
            box.setCurrentText("")
            box.blockSignals(False)
        known = {obj for entry in self._workspaces.values() for obj in source_objects(entry["result"])}
        from .targets import _NATIVE_GET_OBJECT_LIST, available_targets
        if cmd.get_object_list is _NATIVE_GET_OBJECT_LIST and hasattr(cmd, "get_names_of_type"):
            mol_set = set(cmd.get_names_of_type("object:molecule", public=0) or ())
            all_molecules = [obj for obj in cmd.get_object_list("all") if obj in mol_set]
        else:
            all_molecules = [obj for obj in cmd.get_object_list("all") if cmd.get_type(obj) == "object:molecule"]
        fresh = [obj for obj in all_molecules if obj not in known]
        if fresh:
            try:
                obj = fresh[-1]
                cached_options = getattr(self, "_last_target_options", None)
                a_expr = b_expr = a_label = b_label = None
                if cached_options is not None:
                    a_opt = next(
                        (o for o in cached_options
                         if o.get("kind") == "protein" and o.get("target") is not None
                         and not o["target"].scope and o["target"].model == obj),
                        None,
                    )
                    b_opt = next(
                        (o for o in cached_options
                         if o.get("kind") == "ligand" and o.get("target") is not None
                         and o["target"].model == obj),
                        None,
                    )
                    if a_opt is not None and b_opt is not None:
                        a_expr, b_expr = a_opt["expression"], b_opt["expression"]
                        a_label, b_label = a_opt["target"].label, b_opt["target"].label
                else:
                    receptors, ligands, _ = available_targets(cmd.get_state())
                    a = next((t for t in receptors if t.model == obj), None)
                    b = next((t for t in ligands if t.model == obj), None)
                    if a is not None and b is not None:
                        a_expr, b_expr = a.resolved(), b.resolved()
                        a_label, b_label = a.label, b.label
                if a_expr is not None and b_expr is not None:
                    for box, expr in zip(self.selectors, (a_expr, b_expr)):
                        box.blockSignals(True)
                        box.setCurrentText(expr)
                        box.blockSignals(False)
                    self._target_labels.update({a_expr: a_label, b_expr: b_label})
            except (AttributeError, RuntimeError, ValueError):
                pass
        if hasattr(self, "debounce"):
            self.debounce.stop()
        self._sync_workspace_selector()
        self.validate_selections()
        return True

    def clear_all_workspaces(self, _checked=False):
        if self._busy:
            self._clear_all_after_job = True
            self.cancel_analysis()
            return
        self._return_to_overview()
        for entry in list(self._workspaces.values()):
            bridge.clear_result(entry["result"])
        self._workspaces.clear()
        self._workspace_visibility.restore()
        self._reset_result_ui()
        self._sync_workspace_selector()
