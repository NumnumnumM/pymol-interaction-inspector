"""Small native entry points; analysis tools stay in dedicated modeless windows."""
from collections import defaultdict
from copy import deepcopy

from .qt_compat import QtWidgets

from . import bridge, __version__
from .report import referenced_atom_ids
from .workspaces import workspace_identity


class AnalysisToolsMixin:
    def _setup_extended_actions(self, options):
        self._tool_dialogs = {}
        project = options.addMenu("项目")
        self.project_open_action = project.addAction("打开分析项目…", self.open_project_dialog)
        self.project_save_action = project.addAction("保存分析项目…", self.save_project_dialog)
        project.addSeparator()
        self.project_report_action = project.addAction("导出离线交互报告…", self.export_report_dialog)
        tools = options.addMenu("分析工具")
        self.analysis_tools_menu = tools
        tools.setToolTipsVisible(True)
        self.comparison_action = tools.addAction("配体接触对比…", self.open_fingerprint)
        self.comparison_action.setToolTip("比较不同配体或对接 Pose：可在窗口内一键批量分析多配体，矩阵总览看分布，差异明细看接触与距离。")
        # Public action names continue to resolve to one menu item and window.
        self.cross_comparison_action = self.fingerprint_action = self.comparison_action
        self.ensemble_action = tools.addAction("多构象接触统计…", self.open_ensemble)
        self.ensemble_action.setToolTip("同一体系的多个已载入 state：统计接触在有效构象中的出现比例。不同配体之间的比较请使用“配体接触对比”。")
        self.interface_area_action = tools.addAction("界面埋藏面积…", self.open_interface_area)
        self.interface_area_action.setToolTip("计算受体 A 与配体／第二蛋白 B 界面的溶剂可及表面遮蔽量，以及每残基埋藏面积。")
        self._sync_extended_actions()

    def _sync_extended_actions(self):
        if not hasattr(self, "project_open_action"):
            return
        idle = not getattr(self, "_busy", False)
        entries = getattr(self, "_workspaces", {})
        diagram_ready = getattr(getattr(self, "ligand_diagram", None), "_layout_job_key", None) is None
        self.project_open_action.setEnabled(idle)
        self.project_save_action.setEnabled(idle and bool(entries) and diagram_ready)
        self.project_report_action.setEnabled(idle and bool(entries) and diagram_ready)
        self.comparison_action.setEnabled(idle)
        self.interface_area_action.setEnabled(idle and self.result is not None)
        # Opening this tool requires a completed, interpretable target pair.
        self.ensemble_action.setEnabled(idle and self.result is not None)
        if hasattr(self, "project_button"):
            self.project_button.setEnabled(idle)
        if hasattr(self, "tools_tool_button"):
            self.tools_tool_button.setEnabled(idle)
        if hasattr(self, "compare_tool_button"):
            self.compare_tool_button.setEnabled(self.comparison_action.isEnabled())
            self.ensemble_tool_button.setEnabled(self.ensemble_action.isEnabled())
            self.area_tool_button.setEnabled(self.interface_area_action.isEnabled())

    def _show_tool(self, key, factory, *, replace=False):
        old = self._tool_dialogs.get(key)
        if old is not None and replace:
            if hasattr(old, "cancel_and_release"):
                old.cancel_and_release()
            old.close()
            self._tool_dialogs.pop(key, None)
            old = None
        if old is None:
            old = factory()
            self._tool_dialogs[key] = old
        old.set_theme(self.theme)
        old.show()
        old.raise_()
        old.activateWindow()
        return old

    def open_batch_screening(self, _checked=False):
        from .batch_dialog import BatchScreeningDialog
        if self._busy:
            return
        settings = self._settings_values() if hasattr(self, "_settings_values") else {}
        water = self.water_selection.text().strip() if hasattr(self, "water_selection") else None
        def build():
            dialog = BatchScreeningDialog(
                self, settings=settings, water_selection=water or None, theme=self.theme)
            dialog.batch_completed.connect(self._on_batch_screening_completed)
            return dialog
        dlg = self._show_tool("batch", build)
        dlg.settings = dict(settings)
        dlg.water_selection = water or None
        dlg.refresh_candidates()
        return dlg

    def _finalize_suspended_batch_item(self, prepared, computed, *, radius, label_mode,
                                       focus_mode, focus_radius, lock_camera, atom_labels):
        """Validate and register a batch result directly in suspended state without 3D/UI churn."""
        from .structure_guard import check_signature
        if prepared.get("finalized"):
            raise ValueError("这次分析已经发布，不能重复提交。")
        guard = prepared["source_guard"]
        unchanged, reason = check_signature(guard)
        if not unchanged:
            bridge.discard_analysis(prepared)
            raise bridge.SourceChangedError(reason or "结构已变化，请重新分析。")
        group = bridge._unused_group(prepared["name_base"])
        atoms, ids_a, ids_b = prepared["atoms"], prepared["ids_a"], prepared["ids_b"]
        involved = referenced_atom_ids(computed["interactions"])
        if (type(atoms) is list and prepared.get("_native_atoms_owner") == (id(atoms), len(atoms))
                and all(type(a) is dict and type(a.get("coord")) is list for a in atoms)):
            copied_atoms = [{**a, "coord": a["coord"][:]} for a in atoms]
        else:
            copied_atoms = bridge._copy_chemical_atoms(atoms)
        signature = getattr(guard, "binary_digest", None) or guard.digest
        structure_digest = prepared.get("structure_digest") or signature
        receptor_digest = prepared.get("receptor_digest")
        chemical_structure = {
            "atoms": copied_atoms,
            "bonds": list(map(list, prepared["bonds"])),
            "ids_a": sorted(ids_a), "ids_b": sorted(ids_b),
            "nonzero_scopes": [list(scope) for scope in sorted(prepared["nonzero_scopes"])],
            "structure_digest": structure_digest,
        }
        if receptor_digest:
            chemical_structure["receptor_digest"] = receptor_digest
        result = computed
        result.update({
            "schema_version": 2, "plugin_version": __version__, "rules_version": "1.1.0",
            "selection_a": prepared["selection_a"], "selection_b": prepared["selection_b"],
            "requested_selection_a": prepared["requested_selection_a"],
            "requested_selection_b": prepared["requested_selection_b"],
            "selection_resolution": deepcopy(prepared["selection_resolution"]),
            "overlap_mode": prepared["overlap_mode"],
            "target_objects": {side: sorted({atom["object"] for atom in atoms if atom["id"] in selected})
                               for side, selected in (("A", ids_a), ("B", ids_b))},
            "water_selection": prepared["water_selection"],
            "state": prepared["state"], "object_states": prepared["object_states"], "name": group,
            "atoms": {a["id"]: a for a in copied_atoms if a["id"] in involved},
            "chemical_structure": chemical_structure,
            "structure_digest": structure_digest,
            "scene_objects": {},
            "source_validation": {"status": "current", "signature": signature},
        })
        if receptor_digest:
            result["receptor_digest"] = receptor_digest
        release_deferred = getattr(guard, "_release_deferred", None)
        if release_deferred is not None:
            release_deferred()
        by_kind = defaultdict(list)
        for i, row in enumerate(result["interactions"]):
            by_kind[row["type"]].append(i)
        presentation = {
            "radius": radius,
            "label_mode": label_mode,
            "visible": set(bridge.COLORS),
            "overview_enabled": set(bridge.COLORS),
            "row_indices": {kind: list(indices) for kind, indices in by_kind.items()},
            "focus_mode": focus_mode,
            "focus_radius": focus_radius,
            "lock_camera": bool(lock_camera),
            "atom_labels": bool(atom_labels),
        }
        bridge._RESULTS[group] = result
        bridge._RESULTS_GUARDS[group] = guard
        bridge._PRESENTATIONS[group] = presentation
        bridge._SUSPENDED.add(group)
        prepared["finalized"] = True
        return result

    def _on_batch_screening_completed(self, payload):
        items = list(payload.get("items") or ())
        if not items:
            return
        if self._busy:
            for prepared, _computed, _label in items:
                bridge.discard_analysis(prepared)
            self._notice("当前分析尚未完成，已放弃入库本次批量结果，请完成后重试。")
            return
        succeeded = 0
        failed = []
        last_result = None
        last_committed = None
        radius = self.line_width.value()
        label_mode = self.label_mode.currentData()
        focus_mode = self.focus_mode.currentData()
        focus_radius = self.focus_radius.value()
        lock_camera = self.lock_camera.isChecked()
        atom_labels = self.atom_label_mode.currentData()
        can_defer = (
            len(items) > 1
            and hasattr(bridge, "_SUSPENDED")
            and hasattr(bridge, "_RESULTS")
            and hasattr(bridge, "_RESULTS_GUARDS")
            and hasattr(bridge, "_PRESENTATIONS")
            and hasattr(self, "_workspaces")
            and hasattr(self, "_suspend_current_workspace")
            and hasattr(self, "_workspace_visibility")
        )
        suspended_previous = False
        molecular_objects = (self._workspace_visibility.molecular_objects()
                             if can_defer else None)
        last_index = len(items) - 1
        for index, (prepared, computed, label) in enumerate(items):
            result = None
            try:
                if can_defer and index < last_index:
                    result = self._finalize_suspended_batch_item(
                        prepared, computed, radius=radius, label_mode=label_mode,
                        focus_mode=focus_mode, focus_radius=focus_radius,
                        lock_camera=lock_camera, atom_labels=atom_labels,
                    )
                    if not suspended_previous:
                        suspended_previous = True
                        if getattr(self, "result", None) is not None:
                            self._suspend_current_workspace()
                    result["label"] = label
                    identity = workspace_identity(result)
                    for name, entry in list(self._workspaces.items()):
                        if workspace_identity(entry["result"]) == identity and entry["result"] is not result:
                            bridge.clear_result(entry["result"])
                            self._workspaces.pop(name, None)
                    self._workspaces[result["name"]] = dict(
                        result=result, title=label, identity=identity,
                        inventory=molecular_objects, view=None, stale=False,
                        reason="", ui=None, focused=False,
                        source_visibility={obj: True for obj in result.get("object_states", {})},
                    )
                else:
                    result = bridge.publish_analysis(
                        prepared, computed, radius=radius,
                        label_mode=label_mode, focus_mode=focus_mode,
                        focus_radius=focus_radius, lock_camera=lock_camera,
                        atom_labels=atom_labels,
                    )
                    result["label"] = label
                    self._commit_result(result)
                    if result["name"] in self._workspaces:
                        self._workspaces[result["name"]]["title"] = label
                    last_committed = result
                last_result = result
                succeeded += 1
            except Exception as error:
                if result is not None and result.get("name") not in self._workspaces:
                    bridge.clear_result(result)
                bridge.discard_analysis(prepared)
                failed.append((str(label), str(error)))
        if can_defer and last_committed is None and last_result is not None:
            self.switch_workspace(last_result["name"])
        def _failure_detail():
            from .i18n import is_default_language, tr
            if is_default_language():
                detail = "；".join("{}（{}）".format(lbl, err) for lbl, err in failed[:3])
                if len(failed) > 3:
                    detail += " 等 {} 项".format(len(failed))
                return detail
            detail = "; ".join("{} ({})".format(tr(lbl), tr(err)) for lbl, err in failed[:3])
            if len(failed) > 3:
                detail += " " + tr("等 {} 项".format(len(failed)))
            return detail

        if last_result is not None:
            self._sync_workspace_selector()
            self._sync_extended_actions()
            if failed:
                self._notice("批量分析已入库 {} 个体系，{} 个失败：{}".format(succeeded, len(failed), _failure_detail()))
            else:
                self._notice("批量分析已入库 {} 个体系。".format(succeeded))
            if payload.get("open_comparison") or self._tool_dialogs.get("fingerprint") is not None:
                self.open_fingerprint()
        elif failed:
            self._notice("批量分析入库失败（{} 个）：{}".format(len(failed), _failure_detail()))

    def open_cross_comparison(self, _checked=False):
        return self.open_fingerprint(_checked, view='details')

    def open_fingerprint(self, _checked=False, *, view=None):
        from .fingerprint_dialog import FingerprintDialog
        if self._busy:
            return
        records = [entry["result"] for entry in self._workspaces.values()]
        def build():
            # set_records below is the single source update on both first open
            # and reuse; auto-generation must not run twice on construction.
            dialog = FingerprintDialog(self, theme=self.theme)
            dialog.contact_requested.connect(self._cross_contact_requested)
            dialog.batch_requested.connect(self.open_batch_screening)
            return dialog
        dialog = self._show_tool("fingerprint", build)
        dialog.set_records(records)
        if view is not None:
            dialog.set_view(view)
        return dialog

    def _cross_contact_requested(self, payload):
        result = payload.get("result")
        entry = self._workspaces.get(result.get("name")) if isinstance(result, dict) else None
        if self._busy or result is None or entry is None or entry.get("result") is not result:
            self._notice("来源体系已关闭或正在分析，请重新打开对比窗口。")
            return
        self.switch_workspace(result["name"])
        index = payload.get("contact_index")
        if isinstance(index, int) and 0 <= index < len(result["interactions"]):
            self._choose_evidence(index)

    def open_ensemble(self, _checked=False):
        from .ensemble_dialog import EnsembleDialog
        if self._busy or self.result is None:
            return
        result = self.result
        args = dict(selection_a=result.get("requested_selection_a", result["selection_a"]),
                    selection_b=result.get("requested_selection_b", result["selection_b"]),
                    settings=dict(result["parameters"]), water_selection=result.get("water_selection"),
                    overlap_mode=result.get("overlap_mode", "auto"), theme=self.theme)
        token = (args["selection_a"], args["selection_b"], repr(sorted(args["settings"].items())), args["water_selection"])
        existing = self._tool_dialogs.get("ensemble")
        if existing is not None and getattr(existing, "_busy", False):
            if getattr(existing, "_workspace_token", None) != token:
                self._notice("多构象工具仍在统计原目标，请先完成或取消，再切换目标。")
            self._show_tool("ensemble", lambda: existing)
            return
        def build():
            dialog = EnsembleDialog(self, **args)
            dialog.frame_requested.connect(self._ensemble_frame_requested)
            dialog._workspace_token = token
            return dialog
        self._show_tool("ensemble", build, replace=existing is not None and getattr(existing, "_workspace_token", None) != token)

    def _ensemble_frame_requested(self, payload):
        if self._busy:
            return
        prepared = None
        try:
            dialog = self._tool_dialogs.get("ensemble")
            record = next(record for record in dialog.records
                          if record.get("state") == payload["state"] and record.get("status") == "complete")
            prepared = bridge.prepare_analysis(payload["selection_a"], payload["selection_b"],
                settings=payload["settings"], state=payload["state"], name="ia_ensemble_view",
                water_selection=payload.get("water_selection"), overlap_mode=payload.get("overlap_mode", "auto"))
            from .trajectory_reader import verify_prepared
            unchanged, _reason = verify_prepared(prepared, payload.get("source_signature"))
            if not unchanged:
                raise ValueError("此构象的来源已变化，请重新统计后再定位。")
            self._use_batch_result(dict(prepared=prepared, computed=deepcopy(dict(record)),
                                       contact_index=payload.get("contact_index")))
        except Exception as error:
            self._notice("未定位多构象记录 · "+str(error))
        finally:
            if prepared is not None:
                bridge.discard_analysis(prepared)

    def open_interface_area(self, _checked=False):
        from .interface_area_dialog import InterfaceAreaDialog
        if self._busy or self.result is None:
            return
        result = self.result
        existing = self._tool_dialogs.get("area")
        if existing is not None and getattr(existing, "_job", None) is not None:
            if existing.result is not result:
                self._notice("界面面积工具仍在计算上一体系，请先完成或取消，再切换目标。")
            self._show_tool("area", lambda: existing)
            return
        self._show_tool("area", lambda: InterfaceAreaDialog(self, result, theme=self.theme),
                        replace=existing is not None and existing.result is not result)

    def _theme_extended_tools(self):
        for dialog in getattr(self, "_tool_dialogs", {}).values():
            dialog.set_theme(self.theme)

    def _close_extended_tools(self):
        for dialog in list(getattr(self, "_tool_dialogs", {}).values()):
            try:
                if hasattr(dialog, "cancel_and_release"):
                    dialog.cancel_and_release()
                dialog.close()
            except RuntimeError:
                pass
        self._tool_dialogs = {}
