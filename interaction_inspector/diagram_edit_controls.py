"""Shared, compact mode controls for the dock and the independent diagram."""
from pymol.Qt import QtCore,QtGui,QtWidgets


class DiagramEditControls(QtWidgets.QWidget):
    def __init__(self,owner,parent=None):
        super().__init__(parent);self.owner=owner
        self.setObjectName('iiDiagramEditControls')
        layout=QtWidgets.QVBoxLayout(self);layout.setContentsMargins(0,0,0,0);layout.setSpacing(4)
        modes=QtWidgets.QHBoxLayout();modes.setSpacing(0)
        self.browse=QtWidgets.QPushButton('浏览');self.edit=QtWidgets.QPushButton('编辑')
        for button in (self.browse,self.edit):
            button.setCheckable(True);button.setMinimumWidth(48);modes.addWidget(button)
        self.browse.setToolTip('浏览：点击接触查看详情，拖动空白平移')
        self.edit.setToolTip('编辑：拖动结构；Ctrl＋点击选择多个残基进行局部整理')
        self.browse.clicked.connect(lambda:owner.set_editing(False))
        self.edit.clicked.connect(lambda:owner.set_editing(True))
        modes.addStretch(1);self.selection=QtWidgets.QLabel()
        self.selection.setMinimumWidth(0)
        self.selection.setSizePolicy(QtWidgets.QSizePolicy.Ignored,QtWidgets.QSizePolicy.Preferred)
        self.selection.setAlignment(QtCore.Qt.AlignRight|QtCore.Qt.AlignVCenter)
        modes.addWidget(self.selection,1)
        layout.addLayout(modes)
        self.tools=QtWidgets.QWidget();tools=QtWidgets.QHBoxLayout(self.tools)
        tools.setContentsMargins(0,0,0,0);tools.setSpacing(4)
        self.buttons={}
        for key,text,action in (('undo','撤销',owner.undo_action),('redo','重做',owner.redo_action),
                                ('lock','锁定',owner.lock_action),('arrange','局部整理',owner.arrange_action)):
            button=QtWidgets.QPushButton(text);button.clicked.connect(action.trigger)
            button.setMinimumWidth(0);button.setToolTip(action.text());tools.addWidget(button)
            self.buttons[key]=button
        tools.addStretch(1);layout.addWidget(self.tools)
        self.sync()

    def sync(self):
        owner=self.owner;editing=owner._editing_enabled
        for button,checked in ((self.browse,not editing),(self.edit,editing)):
            button.blockSignals(True);button.setChecked(checked);button.blockSignals(False)
        self.edit.setEnabled(owner.edit_action.isEnabled())
        self.tools.setVisible(editing and owner.edit_action.isEnabled())
        selected=getattr(owner,'_selected_fragments',set())
        self.selection.setText('已选 {} · Ctrl＋点击多选'.format(len(selected)) if editing else '')
        for key,action in (('undo',owner.undo_action),('redo',owner.redo_action),
                           ('lock',owner.lock_action),('arrange',owner.arrange_action)):
            button=self.buttons[key];button.setEnabled(action.isEnabled());button.setToolTip(action.text())
        editor=owner._editor
        all_locked=bool(selected and editor and selected<=editor.locked)
        self.buttons['lock'].setText('解锁' if all_locked else '锁定')
        theme=owner.theme
        if theme and getattr(self,'_theme_token',None)!=tuple(sorted(theme.values.items())):
            self._theme_token=tuple(sorted(theme.values.items()))
            button_style='''QPushButton {padding:3px 7px;min-height:20px;border:1px solid %(border)s;
                border-radius:2px;background:%(surface)s;color:%(text)s;}
                QPushButton:checked {background:%(selected)s;color:%(select_ink)s;border-color:%(accent)s;}
                QPushButton:hover {background:%(hover)s;}
                QPushButton:disabled {color:%(muted)s;background:%(base)s;}'''%theme.values
            for button in (self.browse,self.edit,*self.buttons.values()):button.setStyleSheet(button_style)
            self.setStyleSheet('''QWidget#iiDiagramEditControls QPushButton {padding:3px 7px;min-height:20px;
                border:1px solid %(border)s;border-radius:2px;background:%(surface)s;color:%(text)s;}
                QWidget#iiDiagramEditControls QPushButton:checked {background:%(selected)s;
                color:%(select_ink)s;border-color:%(accent)s;}
                QWidget#iiDiagramEditControls QPushButton:hover {background:%(hover)s;}
                QWidget#iiDiagramEditControls QPushButton:disabled {color:%(muted)s;}
                QWidget#iiDiagramEditControls QLabel {color:%(muted)s;background:transparent;font-size:11px;}
            '''%theme.values)
            for key in ('undo','redo'):
                pixmap=QtGui.QPixmap(28,28);pixmap.fill(QtCore.Qt.transparent)
                painter=QtGui.QPainter(pixmap);painter.setRenderHint(QtGui.QPainter.Antialiasing)
                painter.scale(2,2);pen=QtGui.QPen(QtGui.QColor(theme.values['text']),1.2)
                pen.setCapStyle(QtCore.Qt.RoundCap);pen.setJoinStyle(QtCore.Qt.RoundJoin)
                painter.setPen(pen)
                if key=='redo':painter.translate(14,0);painter.scale(-1,1)
                path=QtGui.QPainterPath(QtCore.QPointF(3,5));path.lineTo(7,5)
                path.cubicTo(12,5,12,11,7,11);painter.drawPath(path)
                painter.drawPolyline(QtGui.QPolygonF([QtCore.QPointF(5.5,2.5),QtCore.QPointF(3,5),QtCore.QPointF(5.5,7.5)]))
                painter.end();pixmap.setDevicePixelRatio(2)
                self.buttons[key].setIcon(QtGui.QIcon(pixmap))
