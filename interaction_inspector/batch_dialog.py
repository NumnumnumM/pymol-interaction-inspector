"""Modeless batch analysis: detached work, no scene publication until activation."""

from copy import deepcopy
from pathlib import Path
import weakref

from pymol import cmd
from pymol.Qt import QtCore, QtWidgets

from .analysis_job import AnalysisJob
from .bridge import prepare_analysis, discard_analysis
from .comparison import (ComparisonError, build_comparison, completed_record,
                         export_comparison, unreferenced_comparison, DISTANCE_DEFINITIONS)
from .engine import _parameters
from .export_names import suggested_export_stem
from .controls import install_control_style
from .fluent import install_fluent
from .structure_guard import check_signature
from .targets import available_targets
from .theme import PANEL_STYLE


KINDS = {"hbond": "氢键", "hydrophobic": "疏水接触", "salt_bridge": "盐桥",
         "pi_stacking": "π–π", "cation_pi": "阳离子–π", "water_bridge": "水桥"}
STATUSES = {"matched": "满足规则", "candidate": "候选"}
TASK_STATES = {"pending": "待处理", "running": "计算中", "complete": "完成",
               "error": "失败", "cancelled": "已取消"}
CHANGES = {"retained": "保留", "new": "新增", "lost": "丢失"}


def _table(columns):
    table = QtWidgets.QTableWidget(0, len(columns))
    table.setHorizontalHeaderLabels(columns)
    table.setAlternatingRowColors(True)
    table.verticalHeader().hide()
    table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
    table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    table.horizontalHeader().setStretchLastSection(True)
    return table


def _item(text, data=None):
    item = QtWidgets.QTableWidgetItem(str(text))
    if data is not None:
        item.setData(QtCore.Qt.UserRole, data)
    item.setToolTip(str(text))
    return item


def _residue(key):
    _obj, _segi, chain, resi, resn = key[:5]
    return "{}:{} {}".format(chain or "空链", resn, resi)


def _full_residue(key):
    obj, segi, chain, resi, resn = key[:5]
    return "{} / {}{} / {} {}".format(obj, (segi + ":") if segi else "", chain or "空链", resn, resi)


class BatchComparisonDialog(QtWidgets.QDialog):
    """The caller consumes result_requested synchronously on its GUI thread.

    Signal payload: {'prepared': fresh single-use input/guard, 'computed':
    copied cached engine result, 'contact_index': original row index or None}.
    Only the caller finalizes/commits that snapshot. Batch analysis itself
    never draws scenes, removes a main result or changes the camera/focus.
    """

    result_requested = QtCore.Signal(object)

    def __init__(self, parent=None, settings=None, state=None, water_selection=None):
        super().__init__(parent)
        self.setObjectName("iiSettings")
        self.setWindowTitle("批量分析与配体对比")
        self.setModal(False)
        self.resize(1050, 790)
        self.setMinimumSize(720, 590)
        self.settings = _parameters(settings)
        self.water_selection = str(water_selection or "").strip() or None
        self.records = []
        self.comparison = None
        self._summary_comparison = None
        self._prepared = {}
        self._computed = {}
        self._specs = []
        self._job = None
        self._current_prepared = None
        self._index = -1
        self._busy = False
        self._cancel_requested = False
        self._closing = False
        self._updating_candidates = False
        self._activation = None
        self._build_ui(int(state or cmd.get_state()))
        self._control_style = install_control_style(self)
        self._fluent = install_fluent(self)
        # Molecular object names and errors can resemble markup. Every label
        # in this dialog renders source/user text literally.
        for label in self.findChildren(QtWidgets.QLabel):
            label.setTextFormat(QtCore.Qt.PlainText)
        owner = weakref.ref(self)

        def cleanup(*_args):
            dialog = owner()
            if dialog is not None:
                dialog._dispose()

        self._destroy_cleanup = cleanup
        self.destroyed.connect(cleanup)
        application = QtWidgets.QApplication.instance()
        if application is not None:
            application.aboutToQuit.connect(cleanup)
        self._scan()

    def _build_ui(self, state):
        layout = QtWidgets.QVBoxLayout(self)
        heading = QtWidgets.QLabel("同一受体 · 多个配体")
        heading.setObjectName("iiHeading")
        layout.addWidget(heading)
        caption = QtWidgets.QLabel("A 固定为共同受体，B 逐个分析。对比键为受体残基、接触类型及证据状态；接触数量不能用作亲和力排序。")
        caption.setWordWrap(True)
        caption.setObjectName("iiMuted")
        layout.addWidget(caption)
        form = QtWidgets.QHBoxLayout()
        form.addWidget(QtWidgets.QLabel("受体 A"))
        self.receptor = QtWidgets.QComboBox()
        self.receptor.setEditable(True)
        self.receptor.setAccessibleName("批量分析共同受体选择表达式")
        self.receptor.lineEdit().setPlaceholderText("例如 protein and chain A，或选择已扫描蛋白链")
        form.addWidget(self.receptor, 1)
        form.addWidget(QtWidgets.QLabel("状态"))
        self.state = QtWidgets.QSpinBox()
        self.state.setRange(1, 100000)
        self.state.setValue(state)
        form.addWidget(self.state)
        self.scan_button = QtWidgets.QPushButton("扫描配体")
        self.scan_button.clicked.connect(self._scan)
        form.addWidget(self.scan_button)
        layout.addLayout(form)
        self.settings_label = QtWidgets.QLabel("全批次沿用打开此窗口时的分析参数 · 占有率策略 {}".format(self.settings["occupancy_policy"]))
        self.settings_label.setObjectName("iiMuted")
        self.settings_label.setWordWrap(True)
        self.settings_label.setToolTip("\n".join("{} = {}".format(k, v) for k, v in self.settings.items()) +
                                      "\n水选择：" + (self.water_selection or "自动按目标对象读取"))
        layout.addWidget(self.settings_label)
        self.candidates = _table(("配体名称 B", "选择表达式（可编辑）", "任务状态"))
        self.candidates.setEditTriggers(QtWidgets.QAbstractItemView.DoubleClicked | QtWidgets.QAbstractItemView.EditKeyPressed)
        self.candidates.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.candidates.horizontalHeader().setStretchLastSection(False)
        self.candidates.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeToContents)
        self.candidates.horizontalHeader().setSectionResizeMode(1, QtWidgets.QHeaderView.Stretch)
        self.candidates.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeToContents)
        self.candidates.setMinimumHeight(110)
        self.candidates.setMaximumHeight(220)
        self.candidates.itemChanged.connect(self._candidate_changed)
        layout.addWidget(self.candidates, 1)
        actions = QtWidgets.QHBoxLayout()
        self.add_button = QtWidgets.QPushButton("添加一行")
        self.add_button.clicked.connect(lambda: self._append_candidate("配体 {}".format(self.candidates.rowCount() + 1), ""))
        self.remove_button = QtWidgets.QPushButton("移除所选")
        self.remove_button.clicked.connect(self._remove_candidates)
        actions.addWidget(self.add_button)
        actions.addWidget(self.remove_button)
        actions.addStretch()
        actions.addWidget(QtWidgets.QLabel("参考配体"))
        self.reference = QtWidgets.QComboBox()
        self.reference.setMinimumWidth(180)
        self.reference.currentIndexChanged.connect(self._rebuild_comparison)
        actions.addWidget(self.reference)
        self.run_button = QtWidgets.QPushButton("运行批次")
        self.run_button.setObjectName("iiRun")
        self.run_button.clicked.connect(self._run)
        actions.addWidget(self.run_button)
        self.cancel_button = QtWidgets.QPushButton("取消")
        self.cancel_button.setEnabled(False)
        self.cancel_button.clicked.connect(self.cancel)
        actions.addWidget(self.cancel_button)
        layout.addLayout(actions)
        self.progress = QtWidgets.QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setVisible(False)
        layout.addWidget(self.progress)
        self.message = QtWidgets.QLabel("扫描或手动输入配体；双击名称、表达式即可修改。")
        self.message.setWordWrap(True)
        self.message.setTextFormat(QtCore.Qt.PlainText)
        layout.addWidget(self.message)
        self.results = _table(("配体", "状态", "满足 / 候选记录", "保留特征", "新增特征", "丢失特征"))
        self.results.setMinimumHeight(100)
        self.results.setMaximumHeight(205)
        self.results.horizontalHeader().setStretchLastSection(False)
        self.results.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.results.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        self.results.itemSelectionChanged.connect(self._show_differences)
        self.results.cellDoubleClicked.connect(self._activate_result)
        layout.addWidget(self.results, 1)
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setObjectName("iiResultPages")
        difference_page = QtWidgets.QWidget()
        difference_layout = QtWidgets.QVBoxLayout(difference_page)
        difference_layout.setContentsMargins(0, 4, 0, 0)
        toolbar = QtWidgets.QHBoxLayout()
        toolbar.addWidget(QtWidgets.QLabel("所选配体相对参考"))
        self.change_filter = QtWidgets.QComboBox()
        for text, value in (("全部差异与保留", "all"), ("新增", "new"), ("丢失", "lost"), ("保留", "retained")):
            self.change_filter.addItem(text, value)
        self.change_filter.currentIndexChanged.connect(self._show_differences)
        toolbar.addWidget(self.change_filter)
        toolbar.addStretch()
        difference_layout.addLayout(toolbar)
        self.differences = _table(("变化", "受体残基", "接触类型", "证据", "记录数", "最小记录距离 Å"))
        self.differences.horizontalHeader().setStretchLastSection(False)
        self.differences.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.differences.horizontalHeader().setSectionResizeMode(1, QtWidgets.QHeaderView.Stretch)
        self.differences.itemSelectionChanged.connect(self._difference_selected)
        self.differences.cellDoubleClicked.connect(self._activate_difference)
        difference_layout.addWidget(self.differences)
        self.tabs.addTab(difference_page, "差异明细")
        matrix_page = QtWidgets.QWidget()
        matrix_layout = QtWidgets.QVBoxLayout(matrix_page)
        matrix_layout.setContentsMargins(0, 4, 0, 0)
        self.matrix_caption = QtWidgets.QLabel("每格显示记录数及最小记录距离。")
        self.matrix_caption.setObjectName("iiMuted")
        self.matrix_caption.setWordWrap(True)
        matrix_layout.addWidget(self.matrix_caption)
        self.matrix = _table(("受体残基", "类型", "证据"))
        self.matrix.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectItems)
        self.matrix.cellDoubleClicked.connect(self._activate_matrix)
        self.matrix.itemSelectionChanged.connect(self._matrix_selected)
        matrix_layout.addWidget(self.matrix)
        self.tabs.addTab(matrix_page, "接触矩阵")
        self.tabs.currentChanged.connect(lambda _index: self._update_activation())
        layout.addWidget(self.tabs, 2)
        footnote = QtWidgets.QLabel("特征 = 受体残基 × 类型 × 证据；距离为该类型记录距离的最小值，不能跨类型比较。丢失项在参考配体中定位；双击条目可在主窗口查看 3D。")
        footnote.setWordWrap(True)
        footnote.setObjectName("iiMuted")
        layout.addWidget(footnote)
        bottom = QtWidgets.QHBoxLayout()
        self.export_summary = QtWidgets.QPushButton("导出汇总 CSV")
        self.export_summary.clicked.connect(lambda: self._export(False))
        self.export_matrix = QtWidgets.QPushButton("导出矩阵 CSV")
        self.export_matrix.clicked.connect(lambda: self._export(True))
        bottom.addWidget(self.export_summary)
        bottom.addWidget(self.export_matrix)
        bottom.addStretch()
        self.activate_button = QtWidgets.QPushButton("在主窗口查看 3D")
        self.activate_button.clicked.connect(self._activate_current)
        bottom.addWidget(self.activate_button)
        close = QtWidgets.QPushButton("关闭")
        close.clicked.connect(self.close)
        bottom.addWidget(close)
        layout.addLayout(bottom)
        self._update_activation()

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        values = theme.values
        local_style = """
QHeaderView {background:%(raised)s; color:%(muted)s;}
QSpinBox {background:%(surface)s; color:%(text)s; border:1px solid %(border)s;
    border-radius:2px; padding:6px 8px; selection-background-color:%(selected)s;
    selection-color:%(select_ink)s;}
QSpinBox:focus {border-color:%(focus)s;}
""" % values
        self.setStyleSheet(PANEL_STYLE.substitute(values) + local_style)
        for table in (self.candidates, self.results, self.differences, self.matrix):
            palette = theme.palette(table.palette())
            table.setPalette(palette)
            table.viewport().setPalette(palette)
            for header in (table.horizontalHeader(), table.verticalHeader()):
                header.setPalette(palette)
                header.viewport().setPalette(palette)
                header.viewport().setAutoFillBackground(True)
        self.state.setPalette(theme.palette(self.state.palette()))

    def set_receptor(self, expression):
        """Seed the main window's A target before the first batch run."""
        if not self._busy and not self.records:
            self.receptor.setEditText(str(expression or ""))

    def cancel_and_release(self):
        """Main-window teardown hook; workers never retain these live guards."""
        self._dispose()

    def _scan(self):
        if self._busy:
            return
        try:
            receptors, ligands, unresolved = available_targets(self.state.value())
            expression = self.receptor.currentText()
            self.receptor.clear()
            for target in receptors:
                self.receptor.addItem(target.expression, target)
                self.receptor.setItemData(self.receptor.count() - 1, target.label, QtCore.Qt.ToolTipRole)
            if expression:
                self.receptor.setEditText(expression)
            existing = {self.candidates.item(row, 1).text().strip() for row in range(self.candidates.rowCount())}
            added = 0
            for target in ligands:
                if target.expression not in existing:
                    self._append_candidate(target.label, target.expression, target)
                    existing.add(target.expression)
                    added += 1
            self.message.setText("扫描到 {} 个配体，新加入 {} 个。{}".format(
                len(ligands), added, "有 {} 处重名副本需手动指定选择表达式。".format(len(unresolved)) if unresolved else "可编辑共同受体和每个配体的表达式。"))
            if unresolved:
                self.message.setToolTip("\n".join(unresolved))
        except Exception as error:
            self.message.setText("扫描失败：{}；可手动输入受体和配体选择。".format(error))

    def _append_candidate(self, label, expression, target=None):
        if self._busy:
            return
        self._updating_candidates = True
        row = self.candidates.rowCount()
        self.candidates.insertRow(row)
        self.candidates.setItem(row, 0, _item(label))
        self.candidates.setItem(row, 1, _item(expression, target))
        self._set_task_status(row, "pending")
        self._updating_candidates = False
        self._sync_reference()

    def _set_task_status(self, row, status, reason=""):
        item = _item(TASK_STATES.get(status, status))
        item.setFlags(item.flags() & ~QtCore.Qt.ItemIsEditable)
        item.setToolTip(reason or item.text())
        self.candidates.setItem(row, 2, item)

    def _candidate_changed(self, item):
        if not self._updating_candidates and item.column() in (0, 1):
            self._sync_reference()

    def _sync_reference(self):
        current = max(0, self.reference.currentIndex())
        self.reference.blockSignals(True)
        self.reference.clear()
        labels = ([record["label"] for record in self.records] if self.records else
                  [self.candidates.item(row, 0).text() for row in range(self.candidates.rowCount())])
        for row, label in enumerate(labels):
            self.reference.addItem("{} · {}".format(row + 1, label), row)
        if labels:
            self.reference.setCurrentIndex(min(current, len(labels) - 1))
        self.reference.blockSignals(False)

    def _remove_candidates(self):
        if self._busy:
            return
        rows = {index.row() for index in self.candidates.selectedIndexes()}
        for row in sorted(rows, reverse=True):
            self.candidates.removeRow(row)
        self._sync_reference()

    def _set_busy(self, busy):
        self._busy = busy
        for widget in (self.receptor, self.state, self.scan_button, self.add_button,
                       self.remove_button, self.run_button, self.candidates):
            widget.setEnabled(not busy)
        self.cancel_button.setEnabled(busy and not self._cancel_requested)
        self.progress.setVisible(busy)
        self._update_activation()

    def _run(self):
        if self._busy:
            return
        if not self.candidates.rowCount():
            self.message.setText("请扫描配体或添加一行。")
            return
        try:
            receptor = self.receptor.currentText().strip()
            if not receptor:
                raise ValueError("请填写共同受体 A 的选择表达式。")
            target = self.receptor.currentData()
            if target is not None and receptor == target.expression:
                receptor = target.resolved()
        except Exception as error:
            self.message.setText(str(error))
            return
        self._release_guards()
        self.records, self._computed, self._specs = [], {}, []
        self.comparison = None
        self._run_receptor, self._run_state = receptor, self.state.value()
        for row in range(self.candidates.rowCount()):
            label = self.candidates.item(row, 0).text().strip() or "配体 {}".format(row + 1)
            expression = self.candidates.item(row, 1).text().strip()
            target = self.candidates.item(row, 1).data(QtCore.Qt.UserRole)
            self._specs.append((label, expression, target))
            self.records.append(dict(label=label, status="pending", selection_a=receptor,
                                     selection_b=expression, state=self._run_state))
            self._set_task_status(row, "pending")
        self._sync_reference()
        self.results.setRowCount(0)
        self.differences.setRowCount(0)
        self.matrix.setRowCount(0)
        self._closing = self._cancel_requested = False
        self._index = -1
        self._set_busy(True)
        QtCore.QTimer.singleShot(0, self._next)

    def _next(self):
        if self._cancel_requested or self._closing:
            self._finish_cancelled()
            return
        self._index += 1
        if self._index >= len(self._specs):
            self._finish_batch()
            return
        index = self._index
        label, expression, target = self._specs[index]
        self.message.setText("正在读取 {}/{}：{}".format(index + 1, len(self._specs), label))
        try:
            if target is not None and expression == target.expression:
                expression = target.resolved()
            prepared = prepare_analysis(self._run_receptor, expression, dict(self.settings),
                                        self._run_state, name="ia_batch_result",
                                        water_selection=self.water_selection)
            self._current_prepared = prepared
            self.records[index]["status"] = "running"
            self._set_task_status(index, "running")
            job = AnalysisJob(prepared, self)
            self._job = job
            job.progress.connect(self._progress)
            job.finished.connect(self._completed)
            job.failed.connect(self._failed)
            job.cancelled.connect(self._cancelled_current)
            job.done.connect(self._job_done)
            job.start()
        except Exception as error:
            self._failed(str(error))
            self._job_done()

    def _progress(self, value, stage):
        count = max(1, len(self._specs))
        self.progress.setValue(round((self._index + value / 100) * 100 / count))
        self.message.setText("{}/{} · {} · {}".format(self._index + 1, count, self._specs[self._index][0], stage))

    def _completed(self, computed):
        if self._closing or self._cancel_requested:
            self._cancelled_current()
            return
        prepared = self._current_prepared
        try:
            unchanged, reason = check_signature(prepared["source_guard"])
            if not unchanged:
                raise ValueError(reason or "分析期间结构发生变化，请重新运行。")
            record = completed_record(prepared, computed, self._specs[self._index][0])
            self.records[self._index] = record
            # Retain one detached chemistry copy in the serializable record.
            # A new full prepare is acquired only on explicit 3D activation;
            # guards themselves need no molecular dictionaries after capture.
            self._prepared[self._index] = {key: prepared[key] for key in (
                "selection_a", "selection_b", "settings", "state", "water_selection",
                "source_guard", "finalized", "radius", "label_mode")}
            self._computed[self._index] = computed
            self._current_prepared = None
            self._set_task_status(self._index, "complete")
        except Exception as error:
            self._failed(str(error))

    def _failed(self, error):
        self.records[self._index].update(status="error", error=str(error))
        self._set_task_status(self._index, "error", str(error))
        if self._current_prepared is not None:
            discard_analysis(self._current_prepared)
            self._current_prepared = None

    def _cancelled_current(self):
        if 0 <= self._index < len(self.records):
            self.records[self._index].update(status="cancelled", error="分析已取消，未生成部分结果。")
            self._set_task_status(self._index, "cancelled")
        if self._current_prepared is not None:
            discard_analysis(self._current_prepared)
            self._current_prepared = None

    def _job_done(self):
        job, self._job = self._job, None
        if job is not None:
            job.deleteLater()
        if self._closing:
            self._finish_cancelled()
        else:
            QtCore.QTimer.singleShot(0, self._next)

    def cancel(self):
        if not self._busy:
            return
        self._cancel_requested = True
        self.cancel_button.setEnabled(False)
        self.message.setText("正在取消；已完成任务保留，当前任务不发布部分结果。")
        if self._job is not None:
            self._job.cancel()

    def _finish_cancelled(self):
        for index, record in enumerate(self.records):
            if record["status"] in ("pending", "running"):
                record.update(status="cancelled", error="批次已取消，任务未完成。")
                self._set_task_status(index, "cancelled")
        self._finish_batch(cancelled=True)

    def _finish_batch(self, cancelled=False):
        self._set_busy(False)
        self.progress.setValue(100 if not cancelled else self.progress.value())
        self._rebuild_comparison()
        complete = sum(record["status"] == "complete" for record in self.records)
        errors = sum(record["status"] == "error" for record in self.records)
        self.message.setText("{}：{} / {} 个完成，{} 个失败。{}".format(
            "批次已取消" if cancelled else "批次结束", complete, len(self.records), errors,
            "可选择一个已完成配体作为参考。" if not self.comparison else "双击差异可在主窗口查看对应接触。"))

    def _rebuild_comparison(self, *_args):
        self.comparison = None
        self.results.blockSignals(True)
        self.results.setRowCount(len(self.records))
        error = ""
        if self.records:
            try:
                self.comparison = build_comparison(self.records, max(0, self.reference.currentIndex()))
            except (ComparisonError, KeyError, ValueError) as exception:
                error = str(exception)
        self._summary_comparison = self.comparison or unreferenced_comparison(self.records, error)
        for index, record in enumerate(self.records):
            entry = self._summary_comparison["entries"][index]
            valid = bool(entry and entry["comparable"])
            status = TASK_STATES.get(record["status"], record["status"])
            reason = record.get("error", "")
            if record["status"] == "complete" and not valid:
                status, reason = "不可比", entry["reason"]
            values = (record["label"], status,
                      "{} / {}".format(entry["matched_rows"], entry["candidate_rows"]) if "matched_rows" in entry else "—",
                      len(entry["retained"]) if valid else "—", len(entry["new"]) if valid else "—",
                      len(entry["lost"]) if valid else "—")
            for column, value in enumerate(values):
                item = _item(value, index)
                if reason:
                    item.setToolTip(reason)
                self.results.setItem(index, column, item)
        self.results.blockSignals(False)
        if self.records:
            self.results.selectRow(min(max(0, self.results.currentRow()), len(self.records) - 1))
        self._show_differences()
        self._show_matrix()
        self._update_activation()
        if error:
            self.message.setText(error)

    def _feature_activation(self, index, key, lost=False):
        if not self.comparison:
            return None
        source = self.comparison["reference_index"] if lost else index
        entry = self.comparison["entries"][source]
        feature = entry["fingerprint"].get(key)
        if not feature:
            return None
        contact = min(feature["rows"], key=lambda row: self.records[source]["interactions"][row]["distance"])
        return (source, contact)

    def _show_differences(self, *_args):
        self.differences.setRowCount(0)
        if not self.comparison:
            self._update_activation()
            return
        index = self.results.currentRow()
        if not 0 <= index < len(self.comparison["entries"]):
            return
        entry = self.comparison["entries"][index]
        if not entry["comparable"]:
            return
        selected_filter = self.change_filter.currentData()
        for change in ("new", "lost", "retained"):
            if selected_filter not in ("all", change):
                continue
            for key in entry[change]:
                feature = (self.comparison["reference_fingerprint"] if change == "lost" else entry["fingerprint"])[key]
                row = self.differences.rowCount()
                self.differences.insertRow(row)
                payload = self._feature_activation(index, key, change == "lost")
                values = (CHANGES[change], _residue(key), KINDS.get(key[-2], key[-2]), STATUSES.get(key[-1], key[-1]),
                          feature["count"], "{:.2f}".format(feature["nearest_distance"]))
                for column, value in enumerate(values):
                    item = _item(value, payload)
                    item.setToolTip("{}\n距离定义：{}\n原始记录：{}".format(
                        _full_residue(key), DISTANCE_DEFINITIONS.get(key[-2], "reported_contact_distance"),
                        ", ".join(str(i + 1) for i in feature["rows"])))
                    self.differences.setItem(row, column, item)
        self._update_activation()

    def _show_matrix(self):
        self.matrix.setRowCount(0)
        if not self.comparison:
            return
        # QTableWidget owns a QObject-facing item per cell. Bound the preview
        # for large screens while exports retain the complete computed matrix.
        entries = self.comparison["entries"][:40]
        limit = max(1, 12000 // max(1, len(entries) + 3))
        keys = self.comparison["keys"][:limit]
        self.matrix_caption.setText("每格：记录数 · 最小记录距离。显示 {} / {} 个特征，{} / {} 个配体；CSV 导出始终包含完整矩阵。".format(
            len(keys), len(self.comparison["keys"]), len(entries), len(self.comparison["entries"])))
        labels = ["受体残基", "接触类型", "证据"] + ["{} · {}".format(e["index"] + 1, e["label"]) for e in entries]
        self.matrix.setColumnCount(len(labels))
        self.matrix.setHorizontalHeaderLabels(labels)
        self.matrix.setRowCount(len(keys))
        for row, key in enumerate(keys):
            for column, text in enumerate((_residue(key), KINDS.get(key[-2], key[-2]), STATUSES.get(key[-1], key[-1]))):
                item = _item(text)
                item.setToolTip(_full_residue(key))
                self.matrix.setItem(row, column, item)
            for column, entry in enumerate(entries, 3):
                feature = entry["fingerprint"].get(key)
                text = ("{} · {:.2f} Å".format(feature["count"], feature["nearest_distance"]) if feature else "0") if entry["comparable"] else "—"
                payload = self._feature_activation(entry["index"], key, key in entry["lost"]) if entry["comparable"] else None
                item = _item(text, payload)
                item.setToolTip(entry["reason"] if not entry["comparable"] else
                                "{}\n记录数 · 最小记录距离\n距离定义：{}{}".format(_full_residue(key), DISTANCE_DEFINITIONS.get(key[-2], "reported_contact_distance"),
                                "\n相对参考丢失；双击定位参考配体中的记录。" if key in entry["lost"] else ""))
                self.matrix.setItem(row, column, item)
        self.matrix.resizeColumnsToContents()

    def _difference_selected(self):
        self._update_activation()

    def _matrix_selected(self):
        self._update_activation()

    def _current_activation(self):
        table = self.differences if self.tabs.currentIndex() == 0 else self.matrix
        item = table.currentItem()
        if item is not None:
            payload = item.data(QtCore.Qt.UserRole)
            if payload is not None:
                return tuple(payload)
        index = self.results.currentRow()
        if index in self._prepared:
            return (index, None)
        return None

    def _update_activation(self):
        self._activation = self._current_activation() if hasattr(self, "tabs") else None
        if hasattr(self, "activate_button"):
            self.activate_button.setEnabled(not self._busy and self._activation is not None and
                                            self._activation[0] in self._prepared)
        if hasattr(self, "export_summary"):
            self.export_summary.setEnabled(not self._busy and bool(self.records))
            self.export_matrix.setEnabled(not self._busy and bool(self.comparison))

    def _activate_current(self):
        payload = self._current_activation()
        if payload is not None:
            self._activate(*payload)

    def _activate_result(self, row, _column):
        self._activate(row, None)

    def _activate_difference(self, row, _column):
        item = self.differences.item(row, 0)
        if item is not None and item.data(QtCore.Qt.UserRole) is not None:
            self._activate(*tuple(item.data(QtCore.Qt.UserRole)))

    def _activate_matrix(self, row, column):
        item = self.matrix.item(row, column)
        if item is not None and item.data(QtCore.Qt.UserRole) is not None:
            self._activate(*tuple(item.data(QtCore.Qt.UserRole)))

    def _activate(self, index, contact_index):
        if self._busy or index not in self._prepared:
            self.message.setText("请先完成批次；重新打开的窗口需再次运行以核对来源。")
            return
        cached = self._prepared[index]
        fresh = None
        try:
            unchanged, reason = check_signature(cached["source_guard"])
            if not unchanged:
                raise ValueError(reason or "来源已经改变，请重新分析。")
            fresh = prepare_analysis(cached["selection_a"], cached["selection_b"], cached["settings"],
                                     cached["state"], name="ia_batch_result", water_selection=cached["water_selection"])
            if fresh["source_guard"].digest != cached["source_guard"].digest:
                raise ValueError("读取期间来源发生改变，请重新运行批次。")
            computed = deepcopy(self._computed[index])
            computed["chemical_structure"] = deepcopy(self.records[index]["chemical_structure"])
            self.result_requested.emit({"prepared": fresh, "computed": computed, "contact_index": contact_index})
            if fresh.get("finalized"):
                self.message.setText("已在主窗口打开 {}{}。".format(self.records[index]["label"],
                    " · 原始接触 #{}".format(contact_index + 1) if contact_index is not None else ""))
        except Exception as error:
            self.message.setText("无法显示 3D：{}".format(error))
        finally:
            if fresh is not None and not fresh.get("finalized"):
                discard_analysis(fresh)

    def _export(self, matrix):
        comparison = self.comparison if matrix else self._summary_comparison
        if not comparison or self._busy:
            return
        # Preserve short table cells; molecular object names identify the file.
        receptor_objects = set()
        for record in self.records:
            structure = record.get("chemical_structure", {})
            ids_a = set(structure.get("ids_a", ()))
            receptor_objects.update(atom["object"] for atom in structure.get("atoms", ())
                                    if atom["id"] in ids_a)
            if receptor_objects:
                break
        stem = suggested_export_stem({"target_objects": {"A": sorted(receptor_objects)}})
        stem += "_comparison_" + ("matrix" if matrix else "summary")
        filters = ["简洁 CSV (*.csv)", "完整 CSV（详细追溯） (*.csv)"]
        dialog = QtWidgets.QFileDialog(self, "导出接触{}".format("矩阵" if matrix else "汇总"))
        dialog.setAcceptMode(QtWidgets.QFileDialog.AcceptSave)
        dialog.setNameFilters(filters)
        dialog.selectNameFilter(filters[0])
        dialog.setDefaultSuffix("csv")
        dialog.selectFile(stem + ".csv")
        if not dialog.exec_():
            return
        try:
            path = Path(dialog.selectedFiles()[0])
            detailed = dialog.selectedNameFilter() == filters[1]
            export_comparison(self.records, comparison, path, matrix=matrix, detailed=detailed)
            self.message.setText("已导出：" + str(path))
        except Exception as error:
            self.message.setText("导出失败：" + str(error))

    def _release_guards(self):
        if self._current_prepared is not None:
            discard_analysis(self._current_prepared)
            self._current_prepared = None
        for prepared in self._prepared.values():
            discard_analysis(prepared)
        self._prepared.clear()

    def _dispose(self):
        self._closing = True
        self._cancel_requested = True
        if self._job is not None:
            self._job.cancel()
        self._release_guards()

    def closeEvent(self, event):
        self._dispose()
        if self.records:
            self.message.setText("结果快照已保留，可继续导出。关闭窗口已释放来源检查；再次运行后可查看 3D。")
        self._update_activation()
        super().closeEvent(event)

    def reject(self):
        # Escape follows the same guard/cancellation cleanup as the close button.
        self.close()

