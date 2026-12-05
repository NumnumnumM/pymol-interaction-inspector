"""Runtime workspace switching for the native inspector sidebar."""
from copy import deepcopy

from pymol import cmd
from .qt_compat import QtCore

from . import bridge
from .workspaces import source_objects, workspace_title


class WorkspaceMixin:
    def _sync_workspace_selector(self):
        self._workspaces = {entry["result"]["name"]: entry for entry in self._workspaces.values()}
        box = self.workspace_selector
        box.blockSignals(True)
        box.clear()
        box.addItem("新体系 · 选择分析目标", None)
        for name, entry in self._workspaces.items():
            title = entry.get("title") or workspace_title(entry["result"])
            if entry.get("stale"):
                title += " · 旧快照"
            box.addItem(title, name)
            result = entry["result"]
            box.setItemData(box.count()-1, "{}\nA: {}\nB: {}\n{} 条接触".format(
                title, result["selection_a"], result["selection_b"], len(result["interactions"])), QtCore.Qt.ToolTipRole)
        target = self.result.get("name") if self.result is not None else None
        box.setCurrentIndex(max(0, box.findData(target)))
        box.blockSignals(False)
        if hasattr(self, "workspace_count_badge"):
            count = len(self._workspaces)
            self.workspace_count_badge.setText("{} 体系".format(count))
            self.workspace_count_badge.setVisible(count > 0)
        self.clear_workspaces_action.setEnabled(bool(self._workspaces) and not self._busy)
        self._sync_extended_actions()

    def _workspace_selected(self, index):
        name = self.workspace_selector.itemData(index)
        if name is None:
            self.new_workspace()
        else:
            self.switch_workspace(name)

    def _workspace_ui_state(self):
        return dict(selectors=[self.result.get("requested_selection_"+side, self.result["selection_"+side])
                               for side in ("a", "b")],
                    overlap_mode=self.result.get("overlap_mode", "auto"),
                    settings=dict(self.result["parameters"]), water=self.result.get("water_selection") or "",
                    line_width=self.line_width.value(), label_mode=self.label_mode.currentData(),
                    focus_mode=self.focus_mode.currentData(), radius=self.focus_radius.value(),
                    lock_camera=self.lock_camera.isChecked(), atom_labels=self.atom_label_mode.currentData(),
                    query=self.residue_search.text(), types=[k for k,v in self.filters.items() if v.isChecked()],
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
        self._set_target_advanced(advanced)
        self.auto_exclude_region.blockSignals(True)
        self.auto_exclude_region.setChecked(ui.get("overlap_mode", result.get("overlap_mode", "auto")) == "auto")
        self.auto_exclude_region.blockSignals(False)
        requested = [result.get("requested_selection_"+side, result["selection_"+side]) for side in ("a", "b")]
        for box, text in zip(self.selectors, ui.get("selectors", requested)):
            box.blockSignals(True); box.setCurrentText(text); box.blockSignals(False)
        settings = ui.get("settings", result["parameters"])
        for key, spin in self.thresholds.items():
            spin.blockSignals(True); spin.setValue(settings[key]); spin.blockSignals(False)
        for widget, value in ((self.occupancy_policy, settings["occupancy_policy"]),
                              (self.label_mode, ui.get("label_mode", "auto")),
                              (self.focus_mode, ui.get("focus_mode", "local")),
                              (self.atom_label_mode, ui.get("atom_labels", True))):
            widget.blockSignals(True); widget.setCurrentIndex(widget.findData(value)); widget.blockSignals(False)
        for widget, value in ((self.line_width, ui.get("line_width", bridge.DEFAULT_LINE_RADIUS)),
                              (self.focus_radius, ui.get("radius", 5.0))):
            widget.blockSignals(True); widget.setValue(value); widget.blockSignals(False)
        self.lock_camera.blockSignals(True); self.lock_camera.setChecked(ui.get("lock_camera", False)); self.lock_camera.blockSignals(False)
        self.water_selection.blockSignals(True); self.water_selection.setText(ui.get("water", result.get("water_selection") or "")); self.water_selection.blockSignals(False)
        self.residue_search.blockSignals(True); self.residue_search.setText(ui.get("query", "")); self.residue_search.blockSignals(False)
        self._evidence_filter = ui.get("evidence")
        self.selection_scope = deepcopy(ui.get("scope"))
        self._selection_indices = ui.get("selection_indices")
        self.selection_bar.setVisible(self.selection_scope is not None)
        if self.selection_scope is not None:
            self.selection_label.setText("选区 · " + str(self.selection_scope.get("name", "已保存选区")))
        for kind, button in self.filters.items():
            button.blockSignals(True); button.setChecked(kind in ui.get("types", self.filters)); button.blockSignals(False)
            if not self._source_stale:
                bridge.set_visible(result, kind, button.isChecked())
        if not self._source_stale:
            bridge.set_line_width(result, self.line_width.value())
            bridge.set_label_mode(result, self.label_mode.currentData())
            bridge.configure_focus(result, self.focus_mode.currentData(), self.focus_radius.value(),
                                   self.lock_camera.isChecked(), atom_labels=self.atom_label_mode.currentData(), refresh=False)
        self.tabs.blockSignals(True); self.tabs.setCurrentWidget(ui.get("page", self.summary)); self.tabs.blockSignals(False)
        page = self.tabs.currentWidget()
        self.view_actions[page].setChecked(True)
        self.view_navigation.set_current({self.summary:"pair", self.contacts:"contact", self.ligand_diagram:"ligand",
                                          self.interaction_map:"map", self.warnings:"warnings"}[page])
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
        self.change_targets.blockSignals(True); self.change_targets.setChecked(ui.get("editing", False)); self.change_targets.blockSignals(False)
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
            self._notice("无法切换体系 · " + str(error)); self._sync_workspace_selector(); return False
        self._restoring_workspace = True
        try:
            stale, reason = entry.get("stale", False), entry.get("reason", "")
            if not stale:
                try:
                    bridge.resume_result(entry["result"])
                except Exception as error:
                    stale, reason = True, str(error)
            self._display_result(entry["result"], scene=not stale)
            self._source_stale, self._stale_reason = stale, reason
            entry["stale"], entry["reason"] = stale, reason
            if stale:
                self._source_guard = None
                self._workspace_visibility.forget(entry["result"])
            else:
                self._workspace_visibility.activate(entry["result"], entry.get("source_visibility"))
            self._restore_workspace_ui(entry)
            if not stale and entry.get("view"):
                cmd.set("state", entry["result"]["state"])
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
        self._reset_result_ui()
        self._workspace_visibility.draft()
        for box in self.selectors:
            box.blockSignals(True); box.setCurrentText(""); box.blockSignals(False)
        known = {obj for entry in self._workspaces.values() for obj in source_objects(entry["result"])}
        fresh = [obj for obj in cmd.get_object_list("all") if cmd.get_type(obj) == "object:molecule" and obj not in known]
        if fresh:
            try:
                from .targets import available_targets
                receptors, ligands, _ = available_targets(cmd.get_state())
                obj = fresh[-1]
                a = next((t for t in receptors if t.model == obj), None)
                b = next((t for t in ligands if t.model == obj), None)
                if a is not None and b is not None:
                    expression_a, expression_b = a.resolved(), b.resolved()
                    self.selectors[0].setCurrentText(expression_a)
                    self.selectors[1].setCurrentText(expression_b)
                    self._target_labels.update({expression_a:a.label, expression_b:b.label})
            except (AttributeError, RuntimeError, ValueError):
                pass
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
