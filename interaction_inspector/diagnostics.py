"""Per-selection audit of the atoms used by a completed analysis."""

from .qt_compat import QtCore, QtWidgets


_ROWS = (
    ("selected", "选中的原子", "分析构象中实际选入该侧的全部原子。"),
    ("excluded_occupancy", "排除 · 占有率", "严格模式排除所有非正占有率。自动模式可在全零的对象或蛋白链中保留零值坐标。"),
    ("excluded_alt", "排除 · 替代构象", "通过占有率筛选后，排除本次未采用的替代构象。"),
    ("excluded_hydrogen", "排除 · 氢、氘、氚", "包括水中的氢。有坐标和键连接的氢仍可用于验证氢键角度。"),
    ("excluded_element", "排除 · 不支持的元素", "未纳入常规相互作用或金属配位判定的其他元素。"),
    ("excluded_water", "排除 · 水的重原子", "水氧可作为水桥中介。此行只统计 A、B 选区内的水。"),
    ("analyzable_metal", "可作金属配位中心的金属离子", "参与金属配位判定的常见生物或药化金属离子（如 Zn、Mg、Fe、Ca 等）。"),
    ("analyzable_heavy", "可作接触端点的重原子", "通过上述筛选的常规重原子端点。具体作用类型还需满足相应判据。"),
    ("auto_recovered", "参考 · 自动保留的零值坐标", "该数涵盖通过构象筛选的全部零占有率原子，可以包含氢，仅作参考。"),
)


class AtomFilterDialog(QtWidgets.QDialog):
    def __init__(self, parent=None, theme=None):
        super().__init__(parent)
        from .dialog_kit import configure_dialog
        from .theme import PluginTheme, build_dialog_header, host_background
        scaffold = configure_dialog(
            self,
            "原子过滤明细",
            size=(500, 450),
            min_size=(360, 280),
            object_name="iiAtomFilter",
            margins=(16, 14, 16, 14),
            spacing=10,
            modal=False,
            build_header=False,
        )
        layout = scaffold.layout
        header, self.context, _sub = build_dialog_header("尚无分析结果", "")
        self.context.setTextFormat(QtCore.Qt.PlainText)
        layout.addLayout(header)

        self.table = QtWidgets.QTableWidget(len(_ROWS), 3)
        self.table.setAccessibleName("目标 A、B 的原子筛选计数")
        self.table.setHorizontalHeaderLabels(("原子统计", "目标 A", "目标 B"))
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setMinimumSectionSize(24)
        self.table.verticalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
        self.table.verticalHeader().setDefaultSectionSize(28)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        header_view = self.table.horizontalHeader()
        header_view.setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeToContents)
        for column in (1, 2):
            header_view.setSectionResizeMode(column, QtWidgets.QHeaderView.Stretch)
        for row, (key, label, tip) in enumerate(_ROWS):
            for column in range(3):
                item = QtWidgets.QTableWidgetItem(label if column == 0 else "")
                item.setToolTip(tip)
                if column:
                    item.setTextAlignment(QtCore.Qt.AlignCenter)
                if key in {"selected", "analyzable_metal", "analyzable_heavy"}:
                    font = item.font()
                    font.setBold(True)
                    item.setFont(font)
                self.table.setItem(row, column, item)
        layout.addWidget(self.table, 1)
        self.note = QtWidgets.QLabel()
        self.note.setObjectName("iiMuted")
        self.note.setTextFormat(QtCore.Qt.PlainText)
        self.note.setWordWrap(True)
        self.note.setMinimumWidth(0)
        layout.addWidget(self.note)
        close = QtWidgets.QPushButton("关闭")
        close.setObjectName("iiSecondaryBtn")
        close.clicked.connect(self.close)
        layout.addWidget(close, 0, QtCore.Qt.AlignRight)
        resolved = theme or getattr(parent, "theme", None) or PluginTheme(host_background())
        self.set_theme(resolved)
        self.set_result(None)
        scaffold.finalize()

    def set_theme(self, theme):
        from .dialog_kit import apply_table_header_style
        from .theme import apply_dialog_theme
        self.theme = theme
        apply_dialog_theme(self, theme)
        apply_table_header_style(self.table, theme, row_height=28, hide_vertical=True, no_frame=False)

    def set_result(self, result):
        result = result or {}
        data = result.get("atom_filter") or {}
        present = all(isinstance(data.get(side), dict) for side in ("A", "B"))
        self.table.setVisible(present)
        if not present:
            self.context.setText("未记录逐侧原子统计" if result else "尚无分析结果")
            self.note.setText("运行一次分析即可查看两侧的原子过滤明细。")
            return
        policy = result.get("parameters", {}).get("occupancy_policy")
        mode = {"auto": "自动", "strict": "严格"}.get(policy, "未记录")
        self.context.setText("构象 {}　·　占有率策略 {}".format(result.get("state", "—"), mode))
        for column, side in enumerate(("A", "B"), 1):
            self.table.horizontalHeaderItem(column).setToolTip(result.get("selection_" + side.lower(), ""))
            for row, (key, _, _) in enumerate(_ROWS):
                self.table.item(row, column).setText(str(data[side].get(key, "—")))
        self.note.setText("五项排除及配位金属与重原子按表中顺序互斥计数，每个原子只归入一项。自动保留的零值坐标单独列示，"
                          "其中可能包含氢。氢和水仍可用于氢键角度与水桥判定。")
