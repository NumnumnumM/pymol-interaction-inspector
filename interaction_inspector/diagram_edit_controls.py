"""Shared, compact mode controls for the dock and the independent diagram."""
from .i18n import tr
from .qt_compat import QtCore, QtGui, QtWidgets


class DiagramEditControls(QtWidgets.QWidget):
    def __init__(self, owner, parent=None, *, compact_toolbar=False):
        super().__init__(parent)
        self.owner = owner
        self.compact_toolbar = bool(compact_toolbar)
        self.setObjectName('iiDiagramEditControls')
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)

        self.mode_switch = QtWidgets.QFrame(self)
        self.mode_switch.setObjectName('iiModeSwitch')
        mode_layout = QtWidgets.QHBoxLayout(self.mode_switch)
        mode_layout.setContentsMargins(2, 2, 2, 2)
        mode_layout.setSpacing(2)
        self.browse = QtWidgets.QPushButton('浏览', self.mode_switch)
        self.edit = QtWidgets.QPushButton('编辑', self.mode_switch)
        self.browse.setObjectName('iiModeLeft')
        self.edit.setObjectName('iiModeRight')
        for button in (self.browse, self.edit):
            button.setCheckable(True)
            button.setMinimumWidth(40 if self.compact_toolbar else 50)
            button.setCursor(QtCore.Qt.PointingHandCursor)
            mode_layout.addWidget(button)
        self.browse.setToolTip('浏览：点击接触查看详情，拖动空白平移')
        self.edit.setToolTip('编辑：拖动结构；Ctrl＋点击选择多个残基进行局部整理')
        self.browse.clicked.connect(lambda: owner.set_editing(False))
        self.edit.clicked.connect(lambda: owner.set_editing(True))

        self.selection = QtWidgets.QLabel()
        self.selection.setObjectName('iiEditSelection')
        self.selection.setMinimumWidth(0)
        self.selection.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.selection.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)

        self.tools = QtWidgets.QFrame(self)
        self.tools.setObjectName('iiEditStrip')
        tools = QtWidgets.QHBoxLayout(self.tools)
        tools.setContentsMargins(6, 4, 8, 4)
        tools.setSpacing(4)
        self.buttons = {}
        for key, text, action in (
            ('undo', '撤销', owner.undo_action),
            ('redo', '重做', owner.redo_action),
            ('lock', '锁定', owner.lock_action),
            ('arrange', '局部整理', owner.arrange_action),
        ):
            button = QtWidgets.QPushButton(text, self.tools)
            button.setObjectName('iiEditPrimary' if key == 'arrange' else 'iiEditAction')
            button.clicked.connect(action.trigger)
            button.setMinimumWidth(0)
            button.setToolTip(action.text())
            button.setCursor(QtCore.Qt.PointingHandCursor)
            tools.addWidget(button)
            self.buttons[key] = button
        if self.compact_toolbar:
            tools.addWidget(self.selection, 1)
            layout.addWidget(self.tools)
        else:
            modes = QtWidgets.QHBoxLayout()
            modes.setContentsMargins(0, 0, 0, 0)
            modes.setSpacing(8)
            modes.addWidget(self.mode_switch)
            modes.addStretch(1)
            modes.addWidget(self.selection, 1)
            layout.addLayout(modes)
            tools.addStretch(1)
            layout.addWidget(self.tools)
        self.sync()

    def sync(self):
        owner = self.owner
        editing = owner._editing_enabled
        for button, checked in ((self.browse, not editing), (self.edit, editing)):
            button.blockSignals(True)
            button.setChecked(checked)
            button.blockSignals(False)
        can_edit = owner.edit_action.isEnabled()
        self.edit.setEnabled(can_edit)
        show_tools = editing and can_edit
        self.tools.setVisible(show_tools)
        if self.compact_toolbar:
            self.setVisible(show_tools)
        selected = getattr(owner, '_selected_fragments', set())
        self.selection.setText(tr('已选 {} · Ctrl＋点击多选'.format(len(selected))) if editing else '')
        for key, action in (
            ('undo', owner.undo_action),
            ('redo', owner.redo_action),
            ('lock', owner.lock_action),
            ('arrange', owner.arrange_action),
        ):
            button = self.buttons[key]
            button.setEnabled(action.isEnabled())
            button.setToolTip(tr(action.text()))
        editor = owner._editor
        all_locked = bool(selected and editor and selected <= editor.locked)
        self.buttons['lock'].setText(tr('解锁' if all_locked else '锁定'))
        theme = owner.theme
        if theme and getattr(self, '_theme_token', None) != tuple(sorted(theme.values.items())):
            self._theme_token = tuple(sorted(theme.values.items()))
            v = theme.values
            switch_style = '''
                QFrame#iiModeSwitch {background:%(canvas)s; border:1px solid %(border)s; border-radius:6px;}
                QPushButton#iiModeLeft, QPushButton#iiModeRight {
                    padding:0 8px; min-height:22px; max-height:22px; border:0; border-radius:4px;
                    background:transparent; color:%(muted)s; font-size:%(font_small)spx; font-weight:500;
                }
                QPushButton#iiModeLeft:checked, QPushButton#iiModeRight:checked {
                    background:%(primary)s; color:%(button_ink)s; font-weight:600;
                }
                QPushButton#iiModeLeft:hover:!checked, QPushButton#iiModeRight:hover:!checked {
                    background:%(hover)s; color:%(text)s;
                }
                QPushButton#iiModeLeft:disabled, QPushButton#iiModeRight:disabled {
                    color:%(disabled_ink)s; background:transparent;
                }
            ''' % v
            self.mode_switch.setStyleSheet(switch_style)
            strip_style = '''
                QFrame#iiEditStrip {
                    background:%(accent_bg)s; border:1px solid %(accent_border)s; border-radius:7px;
                }
                QPushButton#iiEditAction {
                    padding:0 8px; min-height:%(compact_inner_h)spx; max-height:%(compact_inner_h)spx; border:1px solid %(border)s;
                    border-radius:5px; background:%(surface)s; color:%(text)s; font-size:%(font_small)spx;
                }
                QPushButton#iiEditAction:hover {background:%(hover)s; border-color:%(accent)s;}
                QPushButton#iiEditAction:disabled {color:%(disabled_ink)s; background:%(base)s; border-color:%(divider)s;}
                QPushButton#iiEditPrimary {
                    padding:0 9px; min-height:%(compact_inner_h)spx; max-height:%(compact_inner_h)spx; border:1px solid %(accent_border)s;
                    border-radius:5px; background:%(selected)s; color:%(select_ink)s; font-size:%(font_small)spx; font-weight:600;
                }
                QPushButton#iiEditPrimary:hover {background:%(hover)s; border-color:%(accent)s;}
                QPushButton#iiEditPrimary:disabled {color:%(disabled_ink)s; background:%(base)s; border-color:%(divider)s;}
                QLabel#iiEditSelection {color:%(accent)s; background:transparent; font-size:%(font_micro)spx;}
            ''' % v
            self.setStyleSheet(strip_style)
            self.tools.setStyleSheet(strip_style)
            for key in ('undo', 'redo'):
                pixmap = QtGui.QPixmap(28, 28)
                pixmap.fill(QtCore.Qt.transparent)
                painter = QtGui.QPainter(pixmap)
                painter.setRenderHint(QtGui.QPainter.Antialiasing)
                painter.scale(2, 2)
                pen = QtGui.QPen(QtGui.QColor(v['text']), 1.2)
                pen.setCapStyle(QtCore.Qt.RoundCap)
                pen.setJoinStyle(QtCore.Qt.RoundJoin)
                painter.setPen(pen)
                if key == 'redo':
                    painter.translate(14, 0)
                    painter.scale(-1, 1)
                path = QtGui.QPainterPath(QtCore.QPointF(3, 5))
                path.lineTo(7, 5)
                path.cubicTo(12, 5, 12, 11, 7, 11)
                painter.drawPath(path)
                painter.drawPolyline(QtGui.QPolygonF([QtCore.QPointF(5.5, 2.5), QtCore.QPointF(3, 5), QtCore.QPointF(5.5, 7.5)]))
                painter.end()
                pixmap.setDevicePixelRatio(2)
                self.buttons[key].setIcon(QtGui.QIcon(pixmap))
