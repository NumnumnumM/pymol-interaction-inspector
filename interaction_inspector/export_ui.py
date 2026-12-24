"""Export menu and CSV/JSON/map/scene/diagram/report export workflows for Inspector."""

from pathlib import Path
import sys

from .export_names import suggested_export_stem
from .i18n import get_language, tr
from .qt_compat import QAction, QtCore, QtWidgets, exec_dialog
from .report import export_result as _default_export_result, filtered_result


def _set_tr_prop(obj, key, zh_text, setter):
    rendered = tr(zh_text)
    obj.setProperty("_ii_src_" + key, zh_text)
    obj.setProperty("_ii_last_" + key, rendered)
    setter(rendered)


class ExportMixin:
    """Manage export actions and export dialogs without duplicating state."""

    def _build_export_actions(self):
        """Connect a stable menu once, before any dynamic filter updates."""
        self._export_actions = {}
        self._detailed_actions = {}
        self._export_menu_state = None
        self._export_menu_order = None
        for scope in (True, False):
            for extension in ("csv", "json"):
                action = QAction(self)
                action.triggered.connect(lambda _checked, ext=extension, subset=scope: self.export(ext, subset))
                self._export_actions[scope, extension] = action
            action = QAction(self)
            action.triggered.connect(lambda _checked, subset=scope: self.export("csv", subset, csv_mode="detailed"))
            self._detailed_actions[scope] = action
        self._export_separators = [QAction(self) for _ in range(5)]
        for action in self._export_separators:
            action.setSeparator(True)
        self._export_map_action = QAction("导出二维关系图 · PNG / SVG…（当前筛选）", self)
        self._export_map_action.triggered.connect(self.export_map)
        self._export_diagram_action = QAction("配体结构图出图预览 · PNG / SVG / PDF…", self)
        self._export_diagram_action.triggered.connect(self.export_ligand_diagram)
        self._export_scene_action = QAction("导出当前三维视图 · PNG…", self)
        self._export_scene_action.triggered.connect(self.export_scene)

    def _update_export(self, filtered):
        n = len(self.visible_indices)
        total = len(self.result["interactions"])
        state = (bool(filtered), n, total, self._source_stale, get_language())
        if self._export_menu_state == state:
            return
        self._export_menu_state = state
        _set_tr_prop(self.save, "text", "导出", self.save.setText)
        tip_zh = (
            ("当前导出为结构变化前的旧快照。\n" if self._source_stale else "")
            + "导出当前筛选 {} 条或全部 {} 条记录。CSV 使用简洁表格；JSON 和完整 CSV 保留全部数据。".format(n, total)
        )
        _set_tr_prop(self.save, "tip", tip_zh, self.save.setToolTip)
        if self._export_menu_order != bool(filtered) or not self.export_menu.actions():
            # Actions belong to the Inspector, so removing/reordering them does
            # not destroy their connections or retain an old result closure.
            for action in self.export_menu.actions():
                self.export_menu.removeAction(action)
            for action in self.detailed_export_menu.actions():
                self.detailed_export_menu.removeAction(action)
            for position, scope in enumerate((bool(filtered), not bool(filtered))):
                if position:
                    self.export_menu.addAction(self._export_separators[0])
                for extension in ("csv", "json"):
                    self.export_menu.addAction(self._export_actions[scope, extension])
                self.detailed_export_menu.addAction(self._detailed_actions[scope])
            self.export_menu.addAction(self._export_separators[1])
            self.export_menu.addMenu(self.detailed_export_menu)
            self.export_menu.addAction(self._export_separators[2])
            self.export_menu.addAction(self._export_map_action)
            self.export_menu.addAction(self._export_diagram_action)
            self.export_menu.addAction(self._export_separators[3])
            self.export_menu.addAction(self._export_scene_action)
            if hasattr(self, "project_report_action"):
                self.export_menu.addAction(self._export_separators[4])
                self.export_menu.addAction(self.project_report_action)
            self._export_menu_order = bool(filtered)
        for scope in (filtered, not filtered):
            label = "导出当前筛选" if scope else "导出全部"
            if self._source_stale:
                label += "（旧快照）"
            count = n if scope else total
            for extension in ("csv", "json"):
                format_title = "CSV 简洁表格" if extension == "csv" else "JSON 完整数据"
                act = self._export_actions[scope, extension]
                _set_tr_prop(act, "text", "{} · {}…（{} 条）".format(label, format_title, count), act.setText)
        for scope in (filtered, not filtered):
            title = "当前筛选" if scope else "全部结果"
            if self._source_stale:
                title += "（旧快照）"
            act = self._detailed_actions[scope]
            _set_tr_prop(act, "text", "{}…（{} 条）".format(title, n if scope else total), act.setText)
        _set_tr_prop(self._export_map_action, "text", "导出二维关系图 · PNG / SVG…（当前筛选）", self._export_map_action.setText)
        _set_tr_prop(self._export_diagram_action, "text", "配体结构图出图预览 · PNG / SVG / PDF…", self._export_diagram_action.setText)
        _set_tr_prop(self._export_scene_action, "text", "导出当前三维视图 · PNG…", self._export_scene_action.setText)
        self._export_map_action.setEnabled(bool(self.visible_indices))
        self._export_diagram_action.setEnabled(bool(self.visible_indices))
        self._export_scene_action.setEnabled(not self._source_stale)

    def export_scene(self, _checked=False):
        if self.result is None or not self._check_structure(force=True):
            return
        from .scene_export import SceneExportDialog
        if self.scene_export_dialog is not None:
            self.scene_export_dialog.close()
        self.scene_export_dialog = SceneExportDialog(
            self.result, parent=self, visible_indices=None)
        if hasattr(self.scene_export_dialog, "set_theme"):
            self.scene_export_dialog.set_theme(self.theme)
        self.scene_export_dialog.show()
        self.scene_export_dialog.raise_()
        self.scene_export_dialog.activateWindow()

    def export_ligand_diagram(self, _checked=False):
        if self.result is None or not self.visible_indices:
            return
        if self.ligand_diagram.has_active_drag():
            self._notice("请先完成当前拖动，再打开二维出图预览。")
            return
        self.tabs.setCurrentWidget(self.ligand_diagram)
        self.ligand_diagram.ensure_layout()
        if self.ligand_diagram._layout_job_key is not None:
            self._diagram_export_pending = (id(self.result), tuple(self.visible_indices))
            self._notice("正在排布二维结构图，完成后打开出图预览。")
            return
        self._diagram_export_pending = None
        if hasattr(self.ligand_diagram, "has_diagram") and not self.ligand_diagram.has_diagram():
            self._notice("当前目标没有可绘制的小分子或多肽结构；请检查目标选区。")
            return
        try:
            from .diagram_export import DiagramExportDialog
            dialog = DiagramExportDialog(self.ligand_diagram, parent=self, theme=self.theme)
        except Exception as error:
            self._notice("无法打开二维出图预览 · " + str(error))
            return
        if self.diagram_export_dialog is not None:
            self.diagram_export_dialog.close()
            self.diagram_export_dialog.deleteLater()
        self.diagram_export_dialog = dialog
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()

    def _complete_diagram_export(self):
        token = self._diagram_export_pending
        if token is None:
            return
        self._diagram_export_pending = None
        if (token == (id(self.result), tuple(self.visible_indices))
                and self.tabs.currentWidget() is self.ligand_diagram):
            self.export_ligand_diagram()

    def export_map(self, _checked=False):
        if self.result is None or not self.visible_indices:
            return
        self._check_structure(force=True)
        dialog = QtWidgets.QFileDialog(self, tr("导出二维关系图（当前筛选）"))
        dialog.setAcceptMode(QtWidgets.QFileDialog.AcceptSave)
        dialog.setNameFilter(tr("PNG 图片 (*.png);;SVG 矢量图 (*.svg)"))
        dialog.setDefaultSuffix("png")
        dialog.selectFile(suggested_export_stem(self.result, stale=self._source_stale, map_image=True) + ".png")
        if not exec_dialog(dialog):
            return
        self._check_structure(force=True)
        try:
            filename = Path(dialog.selectedFiles()[0])
            if not filename.suffix:
                ext = ".svg" if "svg" in dialog.selectedNameFilter().lower() else ".png"
                filename = filename.with_suffix(ext)
            if filename.suffix.lower() not in (".png", ".svg"):
                raise ValueError("请选择扩展名为 .png 或 .svg 的文件。")
            if not self.interaction_map.export_image(str(filename)):
                raise ValueError("无法写入二维关系图。")
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, tr("导出失败"), tr(str(error)))
            return
        self.save.setToolTip(str(filename))
        QtWidgets.QToolTip.showText(self.save.mapToGlobal(QtCore.QPoint(0, -8)),
                                   tr("已导出二维关系图") + "\n" + filename.name,
                                   self.save, QtCore.QRect(), 3500)

    def export(self, extension, filtered=False, csv_mode="concise"):
        if self.result is None:
            return
        self._check_structure(force=True)
        file_filter = tr(("CSV 完整表格 (*.csv)" if csv_mode == "detailed" else "CSV 简洁表格 (*.csv)")
                         if extension == "csv" else "JSON 完整结果 (*.json)")
        # Let Qt apply the selected extension before it asks about overwriting.
        dialog = QtWidgets.QFileDialog(self, tr("导出当前筛选" if filtered else "导出全部结果"))
        dialog.setAcceptMode(QtWidgets.QFileDialog.AcceptSave)
        dialog.setNameFilter(file_filter)
        dialog.setDefaultSuffix(extension)
        stem = suggested_export_stem(self.result, filtered=filtered, stale=self._source_stale)
        if extension == "csv" and csv_mode == "detailed":
            stem += "_full"
        dialog.selectFile(stem + "." + extension)
        if not exec_dialog(dialog):
            return
        self._check_structure(force=True)
        try:
            filename = Path(dialog.selectedFiles()[0])
            if filename.suffix.lower() != "." + extension:
                raise ValueError("请选择扩展名为 .{} 的文件。".format(extension))
            data = self.result
            if filtered:
                data = filtered_result(data, self.visible_indices, self.residue_search.text().strip(),
                                       [k for k, button in self.filters.items() if button.isChecked()],
                                       self.evidence_filter_state(), self.selection_scope)
            ui_mod = sys.modules.get(__package__ + ".ui")
            writer = getattr(ui_mod, "export_result", _default_export_result)
            writer(data, filename, csv_mode=csv_mode)
        except Exception as error:
            QtWidgets.QMessageBox.warning(self, tr("导出失败"), tr(str(error)))
            return
        self.save.setToolTip(str(filename))
        message = tr("已导出 {} 条记录".format(len(data["interactions"]))) + "\n" + filename.name
        QtWidgets.QToolTip.showText(self.save.mapToGlobal(QtCore.QPoint(0, -8)), message,
                                   self.save, QtCore.QRect(), 3500)
