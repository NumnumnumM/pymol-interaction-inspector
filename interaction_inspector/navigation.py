"""Small native view navigation and an explicit summary of active filters."""

from .qt_compat import QtCore, QtGui, QtWidgets


_VIEWS = (("pair", "残基对"), ("contact", "接触"), ("diagram", "二维图"))
_TITLES = dict(_VIEWS, warnings="结构提示")
_ALIASES = {"ligand": "diagram", "map": "diagram"}


class ViewNavigation(QtWidgets.QWidget):
    """Expose result views directly whenever their measured text fits."""

    changed = QtCore.Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiViewNavigation")
        self.setAccessibleName("结果视图切换")
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
        self.current_key = "pair"
        self.is_compact = False
        self.buttons, self.actions = {}, {}
        self._theme = None
        self._syncing = False

        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.inline = QtWidgets.QFrame(self)
        self.inline.setObjectName("iiSegTrack")
        row = QtWidgets.QHBoxLayout(self.inline)
        row.setContentsMargins(2, 2, 2, 2)
        row.setSpacing(2)
        self.button_group = QtWidgets.QButtonGroup(self)
        self.button_group.setExclusive(True)
        for key, title in _VIEWS:
            button = QtWidgets.QPushButton(title, self.inline)
            button.setObjectName("iiViewChoice")
            button.setCheckable(True)
            button.setAccessibleName(title + "视图")
            button.setToolTip("切换到" + title + "视图")
            button.setCursor(QtCore.Qt.PointingHandCursor)
            button.installEventFilter(self)
            button.clicked.connect(lambda _checked=False, value=key: self._activate(value))
            self.button_group.addButton(button)
            self.buttons[key] = button
            row.addWidget(button, 1)
        layout.addWidget(self.inline)

        self.compact = QtWidgets.QWidget(self)
        compact_row = QtWidgets.QHBoxLayout(self.compact)
        compact_row.setContentsMargins(0, 0, 0, 0)
        compact_row.setSpacing(0)
        self.compact_button = QtWidgets.QToolButton(self.compact)
        self.compact_button.setObjectName("iiViewButton")
        self.compact_button.setToolButtonStyle(QtCore.Qt.ToolButtonTextOnly)
        self.compact_button.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.compact_button.setAccessibleName("选择结果视图")
        self.compact_button.setToolTip("切换残基对、接触、二维图或结构提示")
        self.menu = QtWidgets.QMenu(self.compact_button)
        self.menu.setAttribute(QtCore.Qt.WA_TranslucentBackground, False)
        self.menu.setAutoFillBackground(True)
        self.action_group = QtWidgets.QActionGroup(self)
        self.action_group.setExclusive(True)
        for key, title in list(_VIEWS) + [("warnings", _TITLES["warnings"])]:
            action = self.menu.addAction(title)
            action.setCheckable(True)
            action.triggered.connect(lambda _checked=False, value=key: self._activate(value))
            self.action_group.addAction(action)
            self.actions[key] = action
        self.compact_button.setMenu(self.menu)
        compact_row.addWidget(self.compact_button)
        compact_row.addStretch(1)
        layout.addWidget(self.compact)
        self.set_current("pair")

    def inline_width(self):
        """The measured space needed by the four segmented labels."""
        return sum(button.sizeHint().width() for button in self.buttons.values()) + 2 * max(0, len(self.buttons) - 1) + 6

    def sizeHint(self):
        return QtCore.QSize(self.inline_width(), self._height())

    def minimumSizeHint(self):
        return QtCore.QSize(64, self._height())

    def _height(self):
        return max([28] + [button.sizeHint().height() + 4 for button in self.buttons.values()])

    def set_current(self, key):
        """Synchronise from an existing page without emitting a navigation request."""
        key = _ALIASES.get(key, key)
        if key not in _TITLES:
            raise ValueError("未知的结果视图：" + str(key))
        self.current_key = key
        self.button_group.setExclusive(False)
        self.action_group.setExclusive(False)
        try:
            for value, button in self.buttons.items():
                button.setChecked(value == key)
            for value, action in self.actions.items():
                action.setChecked(value == key)
        finally:
            self.button_group.setExclusive(True)
            self.action_group.setExclusive(True)
        self.compact_button.setText(_TITLES[key])
        self.setAccessibleDescription("当前视图：" + _TITLES[key])
        self._sync_mode()

    def set_enabled(self, enabled):
        self.setEnabled(bool(enabled))
        for action in self.actions.values():
            action.setEnabled(bool(enabled))

    def _activate(self, key):
        if not self.isEnabled() or key == self.current_key:
            return
        self.set_current(key)
        self.changed.emit(key)

    def _sync_mode(self):
        if self._syncing:
            return
        self._syncing = True
        try:
            compact = self.current_key == "warnings" or self.width() < self.inline_width()
            self.is_compact = compact
            self.inline.setVisible(not compact)
            self.compact.setVisible(compact)
            natural = self.compact_button.sizeHint().width()
            self.compact_button.setFixedWidth(max(1, min(natural, self.width())))
        finally:
            self._syncing = False

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._sync_mode()

    def changeEvent(self, event):
        super().changeEvent(event)
        if event.type() in (QtCore.QEvent.FontChange, QtCore.QEvent.StyleChange):
            self._sync_mode()
            self.updateGeometry()

    def eventFilter(self, watched, event):
        if event.type() == QtCore.QEvent.KeyPress and watched in self.buttons.values():
            key = event.key()
            if key in (QtCore.Qt.Key_Left, QtCore.Qt.Key_Right, QtCore.Qt.Key_Home, QtCore.Qt.Key_End):
                names = [value for value, _title in _VIEWS]
                current = next(value for value, button in self.buttons.items() if button is watched)
                position = names.index(current)
                if key == QtCore.Qt.Key_Home:
                    position = 0
                elif key == QtCore.Qt.Key_End:
                    position = len(names) - 1
                else:
                    direction = -1 if key == QtCore.Qt.Key_Left else 1
                    if self.layoutDirection() == QtCore.Qt.RightToLeft:
                        direction *= -1
                    position = (position + direction) % len(names)
                self._activate(names[position])
                self.buttons[names[position]].setFocus(QtCore.Qt.TabFocusReason)
                return True
        return super().eventFilter(watched, event)

    def set_theme(self, theme):
        self._theme = theme
        values = theme.values
        self.setPalette(theme.palette(self.palette()))
        self.menu.setPalette(theme.palette(self.menu.palette()))
        self.setStyleSheet("""
            QWidget#iiViewNavigation {background:transparent;}
            QFrame#iiSegTrack {background:%(canvas)s; border:1px solid %(divider)s; border-radius:7px;}
            QPushButton#iiViewChoice {background:transparent; color:%(muted)s;
                font:12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
                border:0; border-radius:5px; min-height:22px; max-height:22px; padding:0 8px;}
            QPushButton#iiViewChoice:hover:!checked {color:%(text)s; background:%(hover)s;}
            QPushButton#iiViewChoice:checked {background:%(raised)s; color:%(text)s; font-weight:600;
                border:1px solid %(border)s;}
            QPushButton#iiViewChoice:disabled {color:%(disabled_ink)s; background:transparent; border:0;}
            QToolButton#iiViewButton {background:%(surface)s; color:%(text)s;
                font:12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
                border:1px solid %(border)s; border-radius:6px; min-height:24px; max-height:24px; padding:0 20px 0 8px;}
            QToolButton#iiViewButton:hover {color:%(text)s; background:%(hover)s; border-color:%(border_strong)s;}
            QToolButton#iiViewButton:disabled {color:%(disabled_ink)s; background:%(base)s; border-color:%(divider)s;}
            QMenu {background:%(surface)s; color:%(text)s; border:1px solid %(border)s;
                border-radius:0; padding:5px;}
            QMenu::item {padding:6px 14px; border-radius:4px; border-left:3px solid transparent;}
            QMenu::item:selected {background:%(selected)s; color:%(select_ink)s;}
        """ % values)
        self.ensurePolished()
        for button in self.buttons.values():
            button.ensurePolished()
        self.compact_button.ensurePolished()
        self._sync_mode()
        self.updateGeometry()


class _ElidedLabel(QtWidgets.QLabel):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.full_text = ""
        self.setTextFormat(QtCore.Qt.PlainText)
        self.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.setMinimumWidth(0)

    def set_full_text(self, text):
        self.full_text = str(text)
        self.setAccessibleName(self.full_text)
        self._fit()

    def _fit(self):
        self.setText(self.fontMetrics().elidedText(self.full_text, QtCore.Qt.ElideRight, max(0, self.width())))

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._fit()

    def changeEvent(self, event):
        super().changeEvent(event)
        if event.type() in (QtCore.QEvent.FontChange, QtCore.QEvent.StyleChange):
            self._fit()


class FilterSummary(QtWidgets.QWidget):
    """Keep combined filter conditions visible without adding a card or pill."""

    reset_requested = QtCore.Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiFilterSummary")
        self.setAccessibleName("当前筛选条件")
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
        layout = QtWidgets.QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(8)
        self.label = _ElidedLabel(self)
        self.label.setObjectName("iiFilterSummaryText")
        layout.addWidget(self.label, 1)
        self.reset_button = QtWidgets.QPushButton("重置", self)
        self.reset_button.setObjectName("iiFilterReset")
        self.reset_button.setAccessibleName("重置全部筛选")
        self.reset_button.setToolTip("清除搜索、作用类型、证据状态和选区筛选，显示全部结果。")
        self.reset_button.setCursor(QtCore.Qt.PointingHandCursor)
        self.reset_button.clicked.connect(self.reset_requested)
        layout.addWidget(self.reset_button)
        self.hide()

    def set_summary(self, text, tooltip=""):
        text = str(text or "")
        self.label.set_full_text(text)
        self.label.setToolTip(str(tooltip or text))
        self.setToolTip(str(tooltip or text))
        self.setAccessibleDescription(str(tooltip or text))
        self.setVisible(bool(text))

    def set_theme(self, theme):
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet("""
            QWidget#iiFilterSummary {background:transparent;}
            QLabel#iiFilterSummaryText {background:transparent; color:%(muted)s;
                font:12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
            QPushButton#iiFilterReset {background:transparent; color:%(accent)s; border:0;
                border-radius:5px; padding:3px 8px;
                font:600 12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
            QPushButton#iiFilterReset:hover {background:%(hover)s; color:%(text)s;}
            QPushButton#iiFilterReset:disabled {color:%(disabled_ink)s;}
        """ % theme.values)
        self.ensurePolished()
        self.label.ensurePolished()
        self.label._fit()

