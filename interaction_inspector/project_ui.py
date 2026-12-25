"""Project persistence and report export for the native inspector."""
from copy import deepcopy
from importlib import import_module
import math
from pathlib import Path

from pymol import cmd
from .qt_compat import QtCore, QtGui, QtWidgets

from . import bridge, __version__
from .projects import make_project, read_project, write_project, ProjectError, json_data
from .project_scene import capture_atom_metadata, restore_scene, remap_data
from .structure_guard import _pause_undo


class ProjectMixin:
    def _project_page(self, value):
        pages = {"pair": self.summary, "contact": self.contacts, "ligand": self.ligand_diagram,
                 "map": self.interaction_map, "warnings": self.warnings}
        return pages.get(value, self.summary) if isinstance(value, str) else self.summary

    def _project_entries(self):
        if getattr(self.ligand_diagram, "_layout_job_key", None) is not None:
            raise ProjectError("二维图仍在排布，请等待完成后保存或导出报告。")
        self._remember_workspace()
        pages = {self.summary: "pair", self.contacts: "contact", self.ligand_diagram: "ligand",
                 self.interaction_map: "map", self.warnings: "warnings"}
        records, active = [], 0
        for entry in self._workspaces.values():
            result = entry["result"]
            ui = dict(entry.get("ui") or {})
            ui["page"] = pages.get(ui.get("page"), "pair")
            if result is self.result:
                active = len(records)
            records.append(dict(result=deepcopy(result), title=str(entry.get("title") or result["name"]),
                ui=json_data(ui), view=list(entry["view"]) if entry.get("view") else None,
                focused=bool(entry.get("focused")), overview=deepcopy(entry.get("overview")),
                atom_metadata=capture_atom_metadata(result)))
        if not records:
            raise ProjectError("请先完成一次分析，再保存项目。")
        return records, active

    def save_project_file(self, path):
        if self._busy:
            raise ProjectError("请等待当前分析完成，或先取消分析。")
        records, active = self._project_entries()
        project = make_project(records, active, __version__)
        write_project(project, path)
        self._project_path = str(Path(path).resolve())
        self._notice("已保存项目 · {} 个体系（含结构快照与布局）".format(len(records)))
        return project

    def save_project_dialog(self, _checked=False):
        suggested = getattr(self, "_project_path", "") or "interaction-analysis.iiproj"
        from .i18n import tr
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("保存分析项目"), suggested,
                                                       tr("Interaction Inspector 项目 (*.iiproj)"))
        if path:
            try:
                self.save_project_file(path if Path(path).suffix else path+".iiproj")
            except Exception as error:
                self._notice("项目保存失败 · "+str(error))

    def _loaded_ui(self, data, result):
        ui = deepcopy(data or {})
        ui["page"] = self._project_page(ui.get("page"))
        ui["selectors"] = [result.get("requested_selection_"+side, result["selection_"+side])
                           for side in ("a", "b")]
        ui["water"] = result.get("water_selection") or ""
        ui["settings"] = dict(result["parameters"])
        ui["query"] = str(ui.get("query") or "")
        if not isinstance(ui.get("scope"), dict):
            ui["scope"] = None
        for key in ("collapsed", "editing", "target_advanced", "lock_camera", "pair"):
            ui[key] = bool(ui.get(key, key == "collapsed"))
        if not isinstance(ui.get("evidence_height"), (int, float)):
            ui["evidence_height"] = 0
        ui["evidence_height"] = min(10000, max(0, int(ui["evidence_height"])))
        for field, valid, default in (("label_mode", ("auto", "all", "focus"), "auto"),
                ("focus_mode", ("local", "contact"), "local"), ("atom_labels", (True, False), True)):
            if ui.get(field) not in valid:
                ui[field] = default
        ui["indices"] = [i for i in (ui.get("indices") or ())
                         if isinstance(i, int) and 0 <= i < len(result["interactions"])]
        current = ui.get("current")
        if not isinstance(current, int) or not 0 <= current < len(result["interactions"]):
            ui["current"] = None
        return ui

    def load_project_file(self, path, *, restore_structures=True, progress=None):
        """Append project systems transactionally; originals and existing workspaces survive."""
        if self._busy:
            raise ProjectError("请先完成或取消当前分析。")
        project = read_project(path)
        view = tuple(cmd.get_view())
        staged = []
        try:
            for number, saved in enumerate(project["workspaces"]):
                if progress is not None and progress(number, len(project["workspaces"])) is False:
                    raise ProjectError("已取消载入，当前分析未改变。")
                if restore_structures:
                    result, replacements, _copies = restore_scene(saved["result"], saved.get("atom_metadata"))
                    data = remap_data(saved.get("ui") or {}, replacements)
                else:
                    result = deepcopy(saved["result"])
                    result["name"] = cmd.get_unused_name("ia_project_snapshot", alwaysnumber=1)
                    # Names of detached snapshots must also be unique among
                    # other snapshots, which are absent from PyMOL objects.
                    while result["name"] in self._workspaces or any(r[0]["name"] == result["name"] for r in staged):
                        result["name"] += "_copy"
                    result["scene_objects"] = {}
                    result["source_validation"] = {"status": "changed", "reason": "项目离线快照，未恢复三维副本。"}
                    result.pop("project_owned_objects", None)
                    data = deepcopy(saved.get("ui") or {})
                try:
                    saved_ui = self._loaded_ui(data, result)
                except BaseException:
                    bridge.clear_result(result)
                    raise
                staged.append((result, saved_ui, saved))
        except BaseException:
            for result, _ui, _saved in staged:
                bridge.clear_result(result)
            with _pause_undo():
                cmd.set_view(view, quiet=1)
            raise
        self._remember_workspace()
        for result, ui, saved in staged:
            if restore_structures:
                self._commit_result(result)
                entry = self._workspaces[result["name"]]
            else:
                entry = dict(result=result, identity=None, inventory=set(), source_visibility={},
                             stale=True, reason="项目离线快照，未恢复三维副本。")
                self._workspaces[result["name"]] = entry
        for result, ui, saved in staged:
            entry = self._workspaces[result["name"]]
            overview = deepcopy(saved.get("overview"))
            if restore_structures and isinstance(overview, list) and len(overview) == 2:
                overview[1] = 1
            # The three-dimensional focus is created anew on the copies;
            # only the historical return camera is reused.
            entry.update(title=str(saved.get("title") or result["name"]), ui=ui,
                         view=saved.get("view"), overview=overview, focused=bool(saved.get("focused")))
        active = staged[project["active"]][0]
        # Ensure the active entry's saved state is restored even when it was
        # the last committed system and switch_workspace would return early.
        if self.result is active:
            self._restore_workspace_ui(self._workspaces[active["name"]])
            if self._workspaces[active["name"]].get("view") and restore_structures:
                with _pause_undo():
                    cmd.set_view(self._workspaces[active["name"]]["view"], quiet=1)
        else:
            self.switch_workspace(active["name"])
        self._project_path = str(Path(path).resolve())
        self._sync_workspace_selector()
        if progress:
            progress(len(staged), len(staged))
        self._notice("已载入项目 · {} 个体系 · {}".format(len(staged),
            "三维结构为独立副本，原对象未覆盖" if restore_structures else "离线快照，仅恢复二维与表格"))
        return [item[0] for item in staged]

    def open_project_dialog(self, _checked=False):
        from .i18n import tr
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr("打开分析项目"), "",
                                                       tr("Interaction Inspector 项目 (*.iiproj);;JSON (*.json)"))
        if not path:
            return
        progress = QtWidgets.QProgressDialog(tr("恢复项目结构与分析…"), tr("取消"), 0, 100, self)
        progress.setWindowModality(QtCore.Qt.WindowModal)
        progress.setMinimumDuration(0)
        def update(index, count):
            progress.setLabelText(tr("恢复项目 · {} / {} 个体系".format(index, count)))
            progress.setValue(round(index/count*100))
            QtWidgets.QApplication.processEvents()
            return not progress.wasCanceled()
        try:
            self.load_project_file(path, progress=update)
        except Exception as error:
            self._notice("项目未载入 · "+str(error))
        finally:
            progress.close()

    @staticmethod
    def _report_svg(graph):
        QtSvg = import_module(QtCore.__name__.split(".")[0]+".QtSvg")
        rect = graph.scene.sceneRect()
        generator = QtSvg.QSvgGenerator()
        buffer = QtCore.QBuffer()
        buffer.open(QtCore.QIODevice.WriteOnly)
        generator.setOutputDevice(buffer)
        generator.setSize(QtCore.QSize(math.ceil(rect.width()), math.ceil(rect.height())))
        generator.setViewBox(QtCore.QRect(0, 0, math.ceil(rect.width()), math.ceil(rect.height())))
        generator.setTitle("")
        generator.setDescription("")
        painter = QtGui.QPainter(generator)
        try:
            painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
            painter.fillRect(rect, QtGui.QColor(graph.theme.values["base"]))
            graph.render_figure(painter, rect, rect)
        finally:
            painter.end()
        from .svg_xml import apply_svg_metadata
        text = apply_svg_metadata(
            bytes(buffer.data()).decode("utf-8"),
            title="Interaction Inspector · chemical contact diagram",
        )
        buffer.close()
        return text

    def export_report_file(self, path):
        from .analysis_report import report_page, write_report
        from .ligand_diagram import LigandDiagram
        records, _active = self._project_entries()
        pages = []
        for record in records:
            result, ui = record["result"], record["ui"]
            shown = [i for i in ui.get("visible_indices", range(len(result["interactions"])))
                     if isinstance(i, int) and 0 <= i < len(result["interactions"])]
            graph = LigandDiagram()
            try:
                graph.setAttribute(QtCore.Qt.WA_DontShowOnScreen)
                graph.set_theme(self.theme)
                graph.ensurePolished()
                graph.set_rows(result, shown)
                graph.restore_view_state(ui.get("ligand_diagram"))
                if graph._peptide_plan is None:
                    raise ProjectError("体系“{}”的结构图无法生成：{}".format(record["title"], graph.hint.text()))
                pages.append(report_page(result, record["title"], self._report_svg(graph),
                                         graph._peptide_plan["contacts"], shown))
            finally:
                graph.close()
                graph.deleteLater()
        write_report(pages, path)
        self._notice("已导出离线报告 · {} 个体系，可直接用浏览器打开".format(len(pages)))
        return pages

    def export_report_dialog(self, _checked=False):
        from .i18n import tr
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("导出离线交互报告"), "interaction-report.html",
                                                       tr("HTML 离线报告 (*.html)"))
        if path:
            try:
                self.export_report_file(path if Path(path).suffix else path+".html")
            except Exception as error:
                self._notice("报告导出失败 · "+str(error))
