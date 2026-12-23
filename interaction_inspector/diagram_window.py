"""Readable, modeless chemical drawing window sharing its owner's scene."""

from collections import OrderedDict
import math

from .qt_compat import QtCore, QtGui, QtWidgets

from .controls import DiagramBackButton, ActionButton
from .diagram_edit_controls import DiagramEditControls


_QT = QtCore.Qt


class DiagramProgress(QtWidgets.QWidget):
    """View-only activity and real layout stages, shared by both diagram views."""
    def __init__(self, owner, parent=None):
        super().__init__(parent)
        self.owner = owner
        self.setObjectName('iiDiagramProgress')
        self.setAttribute(_QT.WA_StyledBackground, True)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 3, 0, 5)
        layout.setSpacing(4)
        row = QtWidgets.QHBoxLayout()
        row.setSpacing(8)
        self.stage_label = QtWidgets.QLabel()
        self.stage_label.setTextFormat(_QT.PlainText)
        self.stage_label.setWordWrap(True)
        self.stage_label.setObjectName('iiDiagramProgressStage')
        row.addWidget(self.stage_label, 1)
        self.elapsed_label = QtWidgets.QLabel()
        self.elapsed_label.setTextFormat(_QT.PlainText)
        self.elapsed_label.setObjectName('iiDiagramProgressElapsed')
        self.cancel_button = ActionButton('取消')
        self.cancel_button.setAccessibleName('取消生成配体图')
        self.cancel_button.clicked.connect(owner.cancel_layout)
        row.addWidget(self.elapsed_label)
        row.addWidget(self.cancel_button)
        layout.addLayout(row)
        self.bar = QtWidgets.QProgressBar()
        self.bar.setAccessibleName('配体图生成进度')
        self.bar.setAccessibleDescription('动画表示正在生成，阶段与耗时显示在上方。')
        self.bar.setRange(0, 0)
        self.bar.setTextVisible(False)
        self.bar.setFixedHeight(4)
        layout.addWidget(self.bar)
        owner.progress_changed.connect(self.sync)
        self.sync()

    def apply_theme(self, theme):
        values = theme.values
        for widget in (self,self.stage_label,self.elapsed_label,self.bar,self.cancel_button):
            widget.setPalette(theme.palette(widget.palette()))
        self.setStyleSheet('''
          QWidget#iiDiagramProgress {background:%(base)s; border:0;}
          QLabel#iiDiagramProgressStage {color:%(text)s; background:transparent; font-size:12px; font-weight:500;}
          QLabel#iiDiagramProgressElapsed {color:%(muted)s; background:transparent; font-size:12px;}
          QProgressBar {border:0; border-radius:2px; background:%(border)s;}
          QProgressBar::chunk {background:%(accent)s; border:0; border-radius:2px;}
          QPushButton {background:transparent; color:%(muted)s; border:1px solid transparent;
            border-radius:6px; padding:2px 8px; min-height:20px; font-size:12px;}
          QPushButton:hover {background:%(hover)s; border-color:%(border)s; color:%(text)s;}
        ''' % values)

    def sync(self):
        from .i18n import tr
        state = self.owner.layout_progress_state()
        self.stage_label.setText(tr('正在生成配体图 · ' + state['stage']))
        self.elapsed_label.setText(tr('已用 {:.1f} 秒'.format(state['elapsed'])))
        self.setVisible(state['active'])


def draw_edit_canvas(view,painter,exposed,owner):
    """View-only paper boundary: never becomes part of scene/export geometry."""
    if (not getattr(owner,'_editing_enabled',False) or not owner.has_diagram()
            or getattr(owner,'_peptide_detail_index',None) is not None):return
    paper=owner.scene.sceneRect()
    painter.save()
    outside=QtGui.QPainterPath();outside.addRect(exposed)
    inside=QtGui.QPainterPath();inside.addRect(paper)
    shade=QtGui.QColor('#000000')
    shade.setAlpha(38 if QtGui.QColor(owner.theme.values['base']).lightness()<128 else 14)
    painter.fillPath(outside.subtracted(inside),shade)
    color=QtGui.QColor(owner.theme.values['muted']);color.setAlpha(145)
    pen=QtGui.QPen(color,1.);pen.setCosmetic(True)
    painter.setPen(pen);painter.setBrush(_QT.NoBrush);painter.drawRect(paper)
    # Keep the annotation readable even when a large chemical page is fitted
    # into a narrow dock. Its position follows the page, its font does not zoom.
    corner=view.mapFromScene(paper.topLeft())
    painter.resetTransform()
    font=QtGui.QFont(view.font());font.setPixelSize(11);painter.setFont(font)
    from .i18n import tr
    painter.drawText(QtCore.QPointF(corner.x()+6,corner.y()-5),tr('可编辑画布 · 重叠仅提示'))
    painter.restore()


class EditDragViewMixin:
    """Route editing gestures before Qt item clicks or implicit hand dragging."""
    def mousePressEvent(self,event):
        if self.owner.drag_mouse_press(self,event):
            if event.modifiers()&_QT.ControlModifier:self._edit_selection_press=True
            event.accept();return
        if self.owner.edit_drag_available() and event.button()==_QT.LeftButton:
            # Empty editing space pans. Contact numbers/lines must not silently
            # switch to a detail scene during a layout gesture.
            self._edit_pan_interactive=self.isInteractive()
            self.setInteractive(False)
        super().mousePressEvent(event)

    def mouseMoveEvent(self,event):
        if self.owner.drag_mouse_move(self,event):
            event.accept();return
        before=self.mapToScene(self.viewport().rect().center())
        super().mouseMoveEvent(event)
        if event.buttons()&_QT.LeftButton and self.mapToScene(self.viewport().rect().center())!=before:
            if self is self.owner.view:self.owner._manual_zoom=True
            elif hasattr(self,'mode'):self.mode='manual'

    def mouseReleaseEvent(self,event):
        if getattr(self,'_edit_selection_press',False):
            self._edit_selection_press=False;event.accept();return
        if self.owner.drag_mouse_release(self,event):
            event.accept();return
        super().mouseReleaseEvent(event)
        if hasattr(self,'_edit_pan_interactive'):
            self.setInteractive(self._edit_pan_interactive)
            del self._edit_pan_interactive

    def mouseDoubleClickEvent(self,event):
        if self.owner.edit_drag_available():
            self.owner.drag_mouse_press(self,event)
            event.accept();return
        super().mouseDoubleClickEvent(event)

    def keyPressEvent(self,event):
        if (event.key()==_QT.Key_Escape and self.owner.edit_drag_available()
                and not self.owner.has_active_drag()):
            self.owner.clear_fragment_selection();event.accept();return
        super().keyPressEvent(event)


class DiagramView(EditDragViewMixin,QtWidgets.QGraphicsView):
    scale_changed = QtCore.Signal(float)

    def __init__(self, owner, parent=None):
        super().__init__(owner.scene, parent)
        self.owner=owner
        self.mode = "width"
        self._last_outer_size = None
        self.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        self.setDragMode(QtWidgets.QGraphicsView.ScrollHandDrag)
        self.setTransformationAnchor(QtWidgets.QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QtWidgets.QGraphicsView.AnchorViewCenter)
        self.setAccessibleName("独立窗口配体化学相互作用图")
        self.setAccessibleDescription("滚轮缩放、拖动平移；0适应宽度，1原始大小，F11全屏。")

    @property
    def manual(self):
        return self.mode == "manual"

    def _fit(self, mode):
        self.mode = mode
        self._last_outer_size = self.size()
        bounds = self.sceneRect()
        if bounds.isEmpty():
            return
        scale = max(.03, (self.viewport().width()-24)/bounds.width())
        if mode == "all":
            scale = min(scale, max(.03, (self.viewport().height()-24)/bounds.height()))
        scale = min(2., scale)
        self.resetTransform()
        self.scale(scale, scale)
        if mode == "all":
            self.centerOn(bounds.center())
        else:
            self.centerOn(bounds.center().x(), bounds.top()+self.viewport().height()/scale/2-8)
        self.scale_changed.emit(scale)

    def fit_width(self):
        self._fit("width")

    def fit_all(self):
        self._fit("all")

    def set_scale(self, scale):
        scale = float(scale)
        if not math.isfinite(scale):
            return
        target = max(.1, min(4., scale))
        self.mode = "manual"
        current = self.transform().m11() or 1.
        self.scale(target/current, target/current)
        self.scale_changed.emit(target)

    def actual_size(self):
        self.set_scale(1.)

    def zoom(self, factor):
        self.set_scale(self.transform().m11()*factor)

    def camera(self):
        center = self.mapToScene(self.viewport().rect().center())
        return dict(mode=self.mode, scale=self.transform().m11(), center=(center.x(), center.y()))

    def restore_camera(self, camera):
        mode = camera.get("mode", "width")
        if mode in ("width", "all"):
            self._fit(mode)
            return
        self.set_scale(camera.get("scale", 1.))
        center = camera.get("center")
        if center:
            self.centerOn(*center)

    def wheelEvent(self, event):
        if event.modifiers() & _QT.ShiftModifier:
            super().wheelEvent(event)
        else:
            delta = event.angleDelta().y()
            if delta:
                self.zoom(1.2 if delta > 0 else 1/1.2)
            event.accept()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        outer = self.size()
        if (self.mode in ("width", "all") and not self.owner.has_active_drag()
                and outer != self._last_outer_size):
            self._last_outer_size = outer
            self._fit(self.mode)

    def drawForeground(self,painter,rect):
        super().drawForeground(painter,rect)
        draw_edit_canvas(self,painter,rect,self.owner)

    def keyPressEvent(self, event):
        if event.key() in (_QT.Key_Equal, _QT.Key_Plus):
            self.zoom(1.2)
        elif event.key() == _QT.Key_Minus:
            self.zoom(1/1.2)
        elif event.key() == _QT.Key_0:
            self.fit_width()
        elif event.key() == _QT.Key_1:
            self.actual_size()
        else:
            super().keyPressEvent(event)
            return
        event.accept()


class DiagramWindow(QtWidgets.QDialog):
    """A reusable nonmodal window; closing it never deletes the analysis."""

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self._context = None
        self._context_result = None
        self._pending_camera = None
        self._cameras = OrderedDict()
        self._before_fullscreen = None
        self.setObjectName("iiDiagramWindow")
        self.setWindowTitle("配体相互作用图 · 独立窗口")
        self.setWindowFlags(_QT.Window | _QT.WindowTitleHint | _QT.WindowSystemMenuHint |
                            _QT.WindowMinMaxButtonsHint | _QT.WindowCloseButtonHint)
        self.setWindowModality(_QT.NonModal)
        screen = owner.screen() or QtWidgets.QApplication.primaryScreen()
        area = screen.availableGeometry() if screen else QtCore.QRect(0, 0, 1440, 1000)
        self.resize(min(1360, round(area.width()*.9)), min(960, round(area.height()*.9)))
        self.setMinimumSize(min(640, area.width()), min(440, area.height()))
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(9)
        header = QtWidgets.QHBoxLayout()
        self.overview_button = DiagramBackButton()
        self.overview_button.clicked.connect(lambda: owner.show_peptide_overview(emit=True))
        self.overview_button.hide()
        self.overview_button.setEnabled(False)
        header.addWidget(self.overview_button)
        self.context_label = QtWidgets.QLabel("配体相互作用图")
        self.context_label.setWordWrap(True)
        header.addWidget(self.context_label, 1)
        self.back_shortcut = QtWidgets.QShortcut(QtGui.QKeySequence("Alt+Left"), self)
        self.back_shortcut.setContext(_QT.WidgetWithChildrenShortcut)
        self.back_shortcut.activated.connect(self.overview_button.click)
        self.back_shortcut.setEnabled(False)
        self.fullscreen_button = QtWidgets.QPushButton("全屏")
        self.fullscreen_button.setToolTip("F11 全屏，Esc 返回窗口")
        self.fullscreen_button.clicked.connect(self.toggle_fullscreen)
        self.export_button = QtWidgets.QPushButton('出图预览')
        self.export_button.clicked.connect(owner.export_requested.emit)
        header.addWidget(self.export_button)
        header.addWidget(self.fullscreen_button)
        layout.addLayout(header)
        self.region_legend = QtWidgets.QLabel()
        self.region_legend.setTextFormat(_QT.RichText)
        self.region_legend.setWordWrap(True)
        self.region_legend.setToolTip("A/B 是分析目标身份；链名保留原结构标识，虚线颜色仍表示相互作用类型。")
        self.region_legend.hide()
        layout.addWidget(self.region_legend)
        controls = QtWidgets.QHBoxLayout()
        self.diagram_view = DiagramView(owner, self)
        self.fit_width_button = QtWidgets.QPushButton("适应宽度")
        self.fit_all_button = QtWidgets.QPushButton("查看全图")
        self.actual_size_button = QtWidgets.QPushButton("100%")
        for button, callback in ((self.fit_width_button, self.diagram_view.fit_width),
                                 (self.fit_all_button, self.diagram_view.fit_all),
                                 (self.actual_size_button, self.diagram_view.actual_size)):
            button.clicked.connect(callback)
            controls.addWidget(button)
        self.layout_button=ActionButton("布局")
        self.layout_button.setMinimumWidth(72)
        self.layout_button.setMenu(owner.layout_menu)
        controls.addWidget(self.layout_button)
        controls.addStretch(1)
        self.zoom_out = QtWidgets.QPushButton("−")
        self.zoom_in = QtWidgets.QPushButton("+")
        self.zoom_out.clicked.connect(lambda: self.diagram_view.zoom(1/1.2))
        self.zoom_in.clicked.connect(lambda: self.diagram_view.zoom(1.2))
        self.zoom_slider = QtWidgets.QSlider(_QT.Horizontal)
        self.zoom_slider.setRange(10, 400)
        self.zoom_slider.setValue(100)
        self.zoom_slider.setMinimumWidth(80)
        self.zoom_slider.setMaximumWidth(220)
        self.zoom_slider.setAccessibleName("独立窗口缩放比例")
        self.zoom_slider.valueChanged.connect(lambda value: self.diagram_view.set_scale(value/100.))
        self.zoom_label = QtWidgets.QLabel("100%")
        self.zoom_label.setMinimumWidth(48)
        self.zoom_label.setAlignment(_QT.AlignRight | _QT.AlignVCenter)
        controls.addWidget(self.zoom_out)
        controls.addWidget(self.zoom_slider)
        controls.addWidget(self.zoom_in)
        controls.addWidget(self.zoom_label)
        layout.addLayout(controls)
        self.edit_controls=DiagramEditControls(owner,self)
        layout.addWidget(self.edit_controls)
        self.progress_widget = DiagramProgress(owner,self)
        layout.addWidget(self.progress_widget)
        layout.addWidget(self.diagram_view, 1)
        self.hint = QtWidgets.QLabel("滚轮缩放 · 拖动平移 · F11 全屏 · Esc 返回")
        self.hint.setObjectName("iiDiagramHint")
        self.hint.setWordWrap(True)
        layout.addWidget(self.hint)
        self.diagram_view.scale_changed.connect(self._show_scale)
        self.fullscreen_shortcut = QtWidgets.QShortcut(QtGui.QKeySequence("F11"), self)
        self.fullscreen_shortcut.activated.connect(self.toggle_fullscreen)
        owner.progress_changed.connect(self._sync_progress)
        self.apply_theme()
        from .i18n import install_live_i18n
        install_live_i18n(self)

    def _sync_progress(self):
        self.context_label.setText(self.owner.count_label.text())
        state = self.owner.layout_progress_state()
        self.export_button.setEnabled(self.owner.export_action.isEnabled() and not state['active'])
        if state['status'] in ('cancelled','failed'):
            self.hint.setText(self.owner.hint.text())

    def _show_scale(self, scale):
        percent = round(scale*100)
        self.zoom_label.setText(str(percent)+"%")
        self.zoom_slider.blockSignals(True)
        self.zoom_slider.setValue(max(10, min(400, percent)))
        self.zoom_slider.blockSignals(False)

    def apply_theme(self):
        theme = self.owner.theme
        if theme is None:
            return
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet("""
          QDialog#iiDiagramWindow {background:%(base)s; color:%(text)s;
            font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif; font-size:13px;}
          QGraphicsView {background:%(canvas)s; color:%(text)s; border:1px solid %(divider)s; border-radius:8px;}
          QLabel {background:transparent; color:%(text)s;}
          QLabel#iiDiagramHint {color:%(muted)s; font-size:12px;}
          QPushButton {background:%(surface)s;color:%(text)s;border:1px solid %(border)s;
                       border-radius:6px;padding:0 12px;min-height:28px;max-height:28px;font-size:13px;}
          QPushButton:hover {background:%(hover)s;border-color:%(accent)s;}
          QPushButton:disabled {color:%(disabled_ink)s;background:%(base)s;}
          QSlider::groove:horizontal {height:4px;background:%(border)s;border-radius:2px;}
          QSlider::sub-page:horizontal {background:%(accent)s;border-radius:2px;}
          QSlider::handle:horizontal {width:14px;height:14px;margin:-5px 0;background:%(text)s;
                       border:2px solid %(base)s;border-radius:7px;}
          QSlider::handle:horizontal:hover {background:%(accent)s;}
          QScrollBar:vertical {background:%(canvas)s;width:8px;margin:0;}
          QScrollBar:horizontal {background:%(canvas)s;height:8px;margin:0;}
          QScrollBar::handle:vertical {background:%(border)s;border-radius:4px;min-height:30px;}
          QScrollBar::handle:horizontal {background:%(border)s;border-radius:4px;min-width:30px;}
          QScrollBar::handle:hover {background:%(muted)s;}
          QGraphicsView > QWidget {background:%(canvas)s;}
          QScrollBar::add-line,QScrollBar::sub-line {width:0;height:0;border:0;background:transparent;}
          QScrollBar::add-page,QScrollBar::sub-page {background:transparent;}
        """ % theme.values)
        self.overview_button.apply_theme(theme)
        self.progress_widget.apply_theme(theme)
        self.edit_controls.sync()
        # Native scroll-area containers may keep the Windows light palette
        # despite the dialog's QSS; style these local surfaces explicitly.
        scrollbar_style = """
          QScrollBar:vertical {background:%(base)s;width:8px;margin:0;border:0;}
          QScrollBar:horizontal {background:%(base)s;height:8px;margin:0;border:0;}
          QScrollBar::handle:vertical {background:%(border)s;border-radius:4px;min-height:30px;}
          QScrollBar::handle:horizontal {background:%(border)s;border-radius:4px;min-width:30px;}
          QScrollBar::handle:hover {background:%(muted)s;}
          QScrollBar::add-line,QScrollBar::sub-line {width:0;height:0;border:0;background:transparent;}
          QScrollBar::add-page,QScrollBar::sub-page {background:transparent;}
        """ % theme.values
        for bar in (self.diagram_view.verticalScrollBar(),self.diagram_view.horizontalScrollBar()):
            bar.setPalette(theme.palette(bar.palette()))
            bar.setStyleSheet(scrollbar_style)
            bar.parentWidget().setPalette(theme.palette(bar.parentWidget().palette()))
            bar.parentWidget().setAutoFillBackground(True)

    def before_scene_change(self):
        if self._context is not None and not self.owner.scene.sceneRect().isEmpty():
            camera = self.diagram_view.camera()
            self._pending_camera = (self._context, camera)
            self._cameras[self._context] = (self._context_result, camera)
            self._cameras.move_to_end(self._context)
            while len(self._cameras) > 16:
                self._cameras.popitem(last=False)

    def sync_context(self, token):
        changed = token != self._context
        self._context = token
        self._context_result = self.owner.result
        self.context_label.setText(self.owner.count_label.text())
        region_legend = self.owner.region_legend_html()
        self.region_legend.setText(region_legend)
        self.region_legend.setVisible(bool(region_legend))
        detail = (self.owner._uses_structure_diagram() and self.owner.has_diagram()
                  and self.owner._peptide_detail_index is not None)
        self.overview_button.setVisible(detail)
        self.overview_button.setEnabled(detail)
        self.back_shortcut.setEnabled(detail)
        self.hint.setText(self.owner.hint.text() if self.owner.layout_progress_state()['status'] in ('cancelled','failed') else
                          '编辑布局 · 在边框内自由移动残基，重叠仅提示；Esc 取消当前拖动。'
                          if self.owner._editing_enabled and not detail else
                          '滚轮缩放 · 拖动平移 · F11 全屏 · Esc 返回')
        self.edit_controls.sync()
        self.export_button.setEnabled(self.owner.export_action.isEnabled())
        if changed:
            previous = self._cameras.get(token)
            if previous:
                self.diagram_view.restore_camera(previous[1])
            else:
                (self.diagram_view.fit_all if self.owner._editing_enabled and not detail else
                 self.diagram_view.fit_width)()
        elif self._pending_camera and self._pending_camera[0] == token:
            self.diagram_view.restore_camera(self._pending_camera[1])
        elif not self.diagram_view.manual:
            self.diagram_view._fit(self.diagram_view.mode)
        self._pending_camera = None

    def toggle_fullscreen(self):
        if self.isFullScreen():
            if self._before_fullscreen == _QT.WindowMaximized:
                self.showMaximized()
            else:
                self.showNormal()
            self.fullscreen_button.setText("全屏")
        else:
            self._before_fullscreen = self.windowState() & _QT.WindowMaximized
            self.showFullScreen()
            self.fullscreen_button.setText("退出全屏")

    def keyPressEvent(self, event):
        if event.key() == _QT.Key_Escape and self.isFullScreen():
            self.toggle_fullscreen()
            event.accept()
        else:
            super().keyPressEvent(event)

    def closeEvent(self, event):
        self.before_scene_change()
        super().closeEvent(event)
