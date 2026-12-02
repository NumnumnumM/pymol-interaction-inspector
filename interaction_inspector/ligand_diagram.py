"""A ligand chemical drawing with source-linked residue interactions.

The chemical graph is a detached analysis snapshot. No PyMOL commands or chemical
perception run while painting, filtering, selecting, or exporting the diagram.
"""

from collections import defaultdict
from html import escape
from importlib import import_module
import math
from pathlib import Path

from pymol.Qt import QtCore, QtGui, QtWidgets

from .bridge import COLORS
from .evidence import _NAMES
from .ligand_layout import (layout_molecule, ligand_candidates, prepare_chemical_structure,
                            single_region_candidate)
from .peptide_model import peptide_candidates, build_peptide_model
from .peptide_layout import layout_peptide
from .peptide_drawing import render_peptide_scene
from .small_molecule import build_small_molecule_model, layout_small_molecule
from .diagram_regions import annotate_region_model, annotate_region_plan
from .theme import _legible
from .controls import TargetComboBox, DiagramBackButton
from .diagram_window import DiagramWindow


_QT = QtCore.Qt
_ELEMENT_COLORS = {"N": "#326bc1", "O": "#cf4343", "S": "#aa8500", "P": "#ad6900",
                   "F": "#36834e", "CL": "#36834e", "BR": "#976230", "I": "#8051a5",
                   "B": "#9b6347", "SE": "#aa8500"}
_DISCLAIMER = "二维化学拓扑示意；省略氢及立体构型，化学键及键级来自源结构。"
_PEPTIDE_DISCLAIMER = "轮廓为真实 Cα 二维投影；化学图保留输入键级与电荷，省略氢及立体构型。水桥显示两段水距离。"


def _tooltip(lines):
    return "<div>" + "<br>".join(escape(str(line)) for line in lines) + "</div>"


def _short(key):
    fields = key.rsplit("/", 3)
    return ((fields[-2]+":" if fields[-2] != "-" else "") + fields[-1].replace(" ", "")) if len(fields) == 4 else key


def _charge(atom):
    try:
        value = int(atom.get("formal_charge", 0))
    except (ValueError, TypeError):
        return ""
    return (str(abs(value)) if abs(value) > 1 else "") + ("+" if value > 0 else "−") if value else ""


class _AtomItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, atom, degree):
        super().__init__()
        self.owner, self.atom, self.degree = owner, atom, degree
        element = str(atom.get("elem", "?")).upper()
        self.label = element.title() if element != "C" or not degree or _charge(atom) else ""
        self.setZValue(4)
        self.setToolTip(_tooltip([atom.get("name", ""), "元素 " + element,
                                  "形式电荷 " + str(atom.get("formal_charge", 0)), str(atom["id"])]))

    def boundingRect(self):
        return QtCore.QRectF(-19, -13, 38, 26) if self.label else QtCore.QRectF(-5, -5, 10, 10)

    def paint(self, painter, option, widget=None):
        if not self.label:
            return
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        values = self.owner.theme.values
        element = str(self.atom.get("elem", "")).upper()
        color = _legible(_ELEMENT_COLORS.get(element, values["text"]), (values["base"],))
        font = QtGui.QFont(self.owner.font())
        font.setPixelSize(16)
        font.setWeight(QtGui.QFont.DemiBold)
        painter.setFont(font)
        width = QtGui.QFontMetricsF(font).horizontalAdvance(self.label)
        rect = QtCore.QRectF(-width/2-2, -10, width+4, 20)
        painter.setPen(_QT.NoPen)
        painter.setBrush(QtGui.QColor(values["base"]))
        painter.drawRect(rect)
        painter.setPen(QtGui.QColor(color))
        painter.drawText(rect, _QT.AlignCenter, self.label)
        if _charge(self.atom):
            font.setPixelSize(11)
            painter.setFont(font)
            painter.drawText(QtCore.QRectF(width/2, -17, 22, 16), _QT.AlignLeft | _QT.AlignVCenter, _charge(self.atom))


class _BondItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, a, b, order):
        super().__init__()
        self.owner, self.a, self.b, self.order = owner, a, b, order
        self.setZValue(2)
        self.setToolTip("源结构键级：{}".format(order))

    def boundingRect(self):
        return QtCore.QRectF(self.a, self.b).normalized().adjusted(-9, -9, 9, 9)

    def paint(self, painter, option, widget=None):
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        pen = QtGui.QPen(QtGui.QColor(self.owner.theme.values["text"]), 1.7)
        pen.setCapStyle(_QT.RoundCap)
        painter.setPen(pen)
        vector = self.b-self.a
        length = math.hypot(vector.x(), vector.y()) or 1.
        normal = QtCore.QPointF(-vector.y()/length, vector.x()/length)
        try:
            order = float(self.order)
        except (ValueError, TypeError):
            order = 0
        if order == 2:
            offsets = (-2.6, 2.6)
        elif order == 3:
            offsets = (-4, 0, 4)
        else:
            offsets = (0,)
        if order not in (1, 2, 3, 4, 1.5):
            pen.setStyle(_QT.DotLine)
            painter.setPen(pen)
        for offset in offsets:
            painter.drawLine(self.a+normal*offset, self.b+normal*offset)
        if order in (4, 1.5):
            # Only explicitly supplied aromatic orders get an aromatic stroke.
            pen.setStyle(_QT.DashLine)
            pen.setWidthF(1.1)
            painter.setPen(pen)
            painter.drawLine(self.a+vector*.15+normal*4, self.b-vector*.15+normal*4)


class _ContactItem(QtWidgets.QGraphicsPathItem):
    def __init__(self, owner, pair, kind, status, indices, path):
        super().__init__(path)
        self.owner, self.pair, self.kind, self.status = owner, pair, kind, status
        self.indices, self.hovered = tuple(indices), False
        self.setZValue(0)
        self.setAcceptHoverEvents(True)
        self.setCursor(_QT.PointingHandCursor)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.refresh()

    def shape(self):
        stroke = QtGui.QPainterPathStroker()
        stroke.setWidth(9)
        return stroke.createStroke(self.path())

    def boundingRect(self):
        return super().boundingRect().adjusted(-6, -6, 6, 6)

    def refresh(self):
        chosen = self.pair == self.owner._selected_pair and (self.owner._as_pair or self.owner._selected_index in self.indices)
        color = self.owner.kind_color(self.kind)
        if self.owner._selected_pair is not None and not chosen:
            color.setAlpha(95)
        pen = QtGui.QPen(color, 2.7 if chosen or self.hovered else 1.5)
        pen.setStyle(_QT.DotLine if self.status == "candidate" else _QT.DashLine)
        pen.setCapStyle(_QT.RoundCap)
        self.setPen(pen)
        self.setZValue(1 if chosen or self.hovered else 0)

    def hoverEnterEvent(self, event):
        self.hovered = True
        self.refresh()
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        self.hovered = False
        self.refresh()
        super().hoverLeaveEvent(event)

    def mousePressEvent(self, event):
        self._pressed = QtCore.QPointF(event.scenePos())
        event.accept()

    def mouseReleaseEvent(self, event):
        if (event.scenePos()-getattr(self, "_pressed", event.scenePos())).manhattanLength() < 6:
            self.owner.activate_edge(self)
        event.accept()


class _ResidueItem(QtWidgets.QGraphicsItem):
    def __init__(self, owner, pair, caption, details, width=112):
        super().__init__()
        self.owner, self.pair, self.caption, self.details = owner, pair, caption, details
        self.bounds = QtCore.QRectF(0, 0, width, 44)
        self.setZValue(5)
        self.setAcceptedMouseButtons(_QT.LeftButton)
        self.setCursor(_QT.PointingHandCursor)

    def boundingRect(self):
        return self.bounds.adjusted(-1, -1, 1, 1)

    def paint(self, painter, option, widget=None):
        values = self.owner.theme.values
        selected = self.owner._selected_pair == self.pair
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setPen(QtGui.QPen(QtGui.QColor(values["accent"] if selected else values["border"]), 1))
        painter.setBrush(QtGui.QColor(values["selected"] if selected else values["surface"]))
        painter.drawRoundedRect(self.bounds, 2, 2)
        font = QtGui.QFont(self.owner.font())
        font.setPixelSize(13)
        painter.setFont(font)
        painter.setPen(QtGui.QColor(values["text"]))
        metric = QtGui.QFontMetrics(font)
        caption = metric.elidedText(self.caption, _QT.ElideMiddle, round(self.bounds.width())-12)
        painter.drawText(self.bounds.adjusted(6, 0, -6, -20), _QT.AlignCenter, caption)
        font.setPixelSize(11)
        painter.setFont(font)
        painter.setPen(QtGui.QColor(values["muted"]))
        details = QtGui.QFontMetrics(font).elidedText(self.details, _QT.ElideRight, round(self.bounds.width())-10)
        painter.drawText(self.bounds.adjusted(5, 21, -5, -2), _QT.AlignCenter, details)

    def mousePressEvent(self, event):
        event.accept()

    def mouseReleaseEvent(self, event):
        if self.bounds.contains(event.pos()):
            self.owner.activate_pair(self.pair)
        event.accept()


class _DiagramView(QtWidgets.QGraphicsView):
    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self._last_interactive_click = QtCore.QElapsedTimer()
        self.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        self.setDragMode(QtWidgets.QGraphicsView.ScrollHandDrag)
        self.setTransformationAnchor(QtWidgets.QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QtWidgets.QGraphicsView.AnchorViewCenter)
        self.setAccessibleName("配体二维化学相互作用图")
        self.setAccessibleDescription("点击接触联动三维；双击空白处打开独立窗口。Ctrl 加滚轮缩放，拖动平移。")

    def _interactive_at(self, position):
        item = self.itemAt(position)
        edges = [edge for values in self.owner.pair_edges.values() for edge in values]
        while item is not None:
            if (item.flags() & (QtWidgets.QGraphicsItem.ItemIsSelectable | QtWidgets.QGraphicsItem.ItemIsMovable)
                    or item in edges or isinstance(item, _ResidueItem) or item.data(0) in (
                    "peptide_number", "peptide_index", "peptide_detail")):
                return True
            item = item.parentItem()
        return False

    def mousePressEvent(self, event):
        if self._interactive_at(event.pos()):
            self._last_interactive_click.start()
        super().mousePressEvent(event)

    def mouseDoubleClickEvent(self, event):
        recent = (self._last_interactive_click.isValid() and self._last_interactive_click.elapsed()
                  <= QtWidgets.QApplication.doubleClickInterval()+100)
        if recent or self._interactive_at(event.pos()):
            event.accept()
        elif event.button() == _QT.LeftButton and self.owner.has_diagram():
            QtCore.QTimer.singleShot(0, self.owner.enlarge_diagram)
            event.accept()
        else:
            super().mouseDoubleClickEvent(event)

    def wheelEvent(self, event):
        if event.modifiers() & _QT.ControlModifier:
            self.owner.zoom(1.2 if event.angleDelta().y() > 0 else 1/1.2)
            event.accept()
        else:
            super().wheelEvent(event)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not self.owner._manual_zoom:
            self.owner._fit_timer.start(0)

    def keyPressEvent(self, event):
        if event.key() in (_QT.Key_Down, _QT.Key_Right, _QT.Key_Up, _QT.Key_Left):
            self.owner.step_selection(1 if event.key() in (_QT.Key_Down, _QT.Key_Right) else -1)
        elif event.key() in (_QT.Key_Return, _QT.Key_Enter, _QT.Key_Space):
            if not event.isAutoRepeat():
                members, index, as_pair = self.owner.current_target()
                if members:
                    self.owner.picked.emit(members, index, as_pair, True)
        elif event.key() in (_QT.Key_Equal, _QT.Key_Plus):
            self.owner.zoom(1.2)
        elif event.key() == _QT.Key_Minus:
            self.owner.zoom(1/1.2)
        elif event.key() == _QT.Key_0:
            self.owner.fit_width()
        else:
            super().keyPressEvent(event)
            return
        event.accept()


class LigandDiagram(QtWidgets.QWidget):
    """Chemical ligand depiction, compatible with InteractionMap navigation."""

    picked = QtCore.Signal(object, object, bool, bool)
    overview_requested = QtCore.Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("iiLigandDiagram")
        self.theme = self.result = None
        self.visible_indices = []
        self._structure = None
        self._structure_error = None
        self._candidates = []
        self._ligand_key = None
        self._layout_cache = {}
        self._peptide_models = {}
        self._peptide_layouts = {}
        self._peptide_mode = False
        self._small_molecule_mode = False
        self._peptide_detail_index = None
        self._peptide_last_activated = None
        self._peptide_overview_camera = None
        self._peptide_plan = None
        self._small_molecule_plan = None
        self._expanded_dialog = None
        self.number_items = {}
        self._manual_zoom = False
        self._selected_pair = self._selected_index = None
        self._selected_members, self._as_pair = [], False
        self.pair_indices, self.pair_edges, self.node_items, self.atom_items = {}, {}, {}, {}
        self._fit_timer = QtCore.QTimer(self)
        self._fit_timer.setSingleShot(True)
        self._fit_timer.timeout.connect(self._fit_scene)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        toolbar = QtWidgets.QHBoxLayout()
        toolbar.setSpacing(3)
        self.ligand_selector = TargetComboBox()
        self.ligand_selector.setMinimumWidth(0)
        self.ligand_selector.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
        self.ligand_selector.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.ligand_selector.setMinimumContentsLength(4)
        self.ligand_selector.setAccessibleName("二维图配体残基")
        self.ligand_selector.currentIndexChanged.connect(self._change_ligand)
        toolbar.addWidget(self.ligand_selector, 1)
        self.fit_button = QtWidgets.QPushButton("适应")
        self.fit_button.setAccessibleName("配体图适应画布")
        self.fit_button.clicked.connect(self.fit_width)
        toolbar.addWidget(self.fit_button)
        self.zoom_out, self.zoom_in = QtWidgets.QPushButton("−"), QtWidgets.QPushButton("+")
        for button, factor in ((self.zoom_out, 1/1.2), (self.zoom_in, 1.2)):
            button.setFixedWidth(26)
            button.clicked.connect(lambda _checked=False, f=factor: self.zoom(f))
            toolbar.addWidget(button)
        self.expand_button = QtWidgets.QPushButton("独立窗口")
        self.expand_button.setObjectName("iiOpenDiagramWindow")
        self.expand_button.setToolTip("在可最大化的独立窗口查看；也可双击图中空白处。")
        self.expand_button.setAccessibleName("打开配体图独立窗口")
        self.expand_button.clicked.connect(self.enlarge_diagram)
        toolbar.addWidget(self.expand_button)
        layout.addLayout(toolbar)
        self.peptide_controls = QtWidgets.QWidget()
        peptide_bar = QtWidgets.QHBoxLayout(self.peptide_controls)
        peptide_bar.setContentsMargins(0, 0, 0, 0)
        peptide_bar.setSpacing(6)
        self.overview_button = DiagramBackButton()
        peptide_bar.addWidget(self.overview_button)
        self.navigation_label = QtWidgets.QLabel("全部接触")
        self.navigation_label.setObjectName("iiDiagramViewLabel")
        peptide_bar.addWidget(self.navigation_label)
        peptide_bar.addStretch(1)
        self.overview_button.clicked.connect(lambda: self.show_peptide_overview(emit=True))
        self.back_shortcut = QtWidgets.QShortcut(QtGui.QKeySequence("Alt+Left"), self)
        self.back_shortcut.setContext(_QT.WidgetWithChildrenShortcut)
        self.back_shortcut.activated.connect(self.overview_button.click)
        self.back_shortcut.setEnabled(False)
        self.overview_button.hide()
        self.overview_button.setEnabled(False)
        layout.addWidget(self.peptide_controls)
        self.peptide_controls.hide()
        self.count_label = QtWidgets.QLabel("尚无配体结构")
        self.count_label.setWordWrap(True)
        layout.addWidget(self.count_label)
        self.scene = QtWidgets.QGraphicsScene(self)
        self.view = _DiagramView(self)
        self.view.setMinimumHeight(112)
        self.view.setScene(self.scene)
        layout.addWidget(self.view, 1)
        self.legend = QtWidgets.QLabel()
        self.legend.setWordWrap(True)
        layout.addWidget(self.legend)
        self.hint = QtWidgets.QLabel("点击残基或相互作用线联动三维；Ctrl＋滚轮缩放。")
        self.hint.setWordWrap(True)
        layout.addWidget(self.hint)
        self.disclaimer = QtWidgets.QLabel(_DISCLAIMER)
        self.disclaimer.setWordWrap(True)
        layout.addWidget(self.disclaimer)
        self.setMinimumWidth(0)

    def kind_color(self, kind):
        color = QtGui.QColor.fromRgbF(*COLORS.get(kind, (.5, .5, .5)))
        return QtGui.QColor(_legible(color.name(), (self.theme.values["base"],))) if self.theme else color

    def set_theme(self, theme):
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet("""
          QWidget#iiLigandDiagram {background:%(base)s; color:%(text)s; font-family:"Segoe UI Variable Text","Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
          QWidget#iiLigandDiagram QLabel {background:transparent; color:%(muted)s; font-size:12px;}
          QWidget#iiLigandDiagram QLabel#iiDiagramViewLabel {color:%(text)s; font-size:13px; font-weight:600;}
          QWidget#iiLigandDiagram QPushButton {font-size:12px; padding:3px 5px; min-height:20px;}
          QWidget#iiLigandDiagram QPushButton#iiOpenDiagramWindow {background:%(selected)s;color:%(select_ink)s;border:1px solid %(accent)s;padding:3px 8px;}
          QWidget#iiLigandDiagram QComboBox {font-size:12px; padding:3px 5px; min-height:20px;}
          QWidget#iiLigandDiagram QComboBox[selectorChrome="true"] {padding:3px 30px 3px 8px;}
          QWidget#iiLigandDiagram QComboBox[selectorChrome="true"]::drop-down {width:27px; border:0; background:transparent;}
          QWidget#iiLigandDiagram QComboBox[selectorChrome="true"]::down-arrow {image:none; width:0; height:0;}
          QWidget#iiLigandDiagram QGraphicsView {background:%(base)s; border:0;}
        """ % theme.values)
        self.overview_button.apply_theme(theme)
        self.scene.setBackgroundBrush(QtGui.QColor(theme.values["base"]))
        if self._expanded_dialog is not None:
            self._expanded_dialog.apply_theme()
        self._rebuild()

    def set_rows(self, result, visible_indices):
        indices = list(dict.fromkeys(visible_indices))
        if result is self.result and indices == self.visible_indices:
            return
        same_run = result is self.result
        self.result, self.visible_indices = result, indices
        if not same_run:
            self._structure = result.get("chemical_structure") if result else None
            self._structure_error = None
            if self._structure:
                # Match the analysis conformer and occupancy policy exactly;
                # drawing raw alt A/B context would create a false molecule.
                try:
                    self._structure = prepare_chemical_structure(self._structure, result.get("parameters"))
                except (ValueError, TypeError, KeyError) as error:
                    self._structure = None
                    self._structure_error = str(error)
            self._candidates = ligand_candidates(self._structure)
            if result and result.get("selection_resolution", {}).get("active"):
                region = single_region_candidate(self._structure)
                if region:
                    self._candidates.insert(0, region)
            self._candidates.extend(peptide_candidates(self._structure) if self._structure else [])
            self._layout_cache.clear()
            self._peptide_models.clear()
            self._peptide_layouts.clear()
            self._peptide_detail_index = self._peptide_last_activated = None
            self._peptide_overview_camera = None
            self._selected_pair = self._selected_index = None
            self._selected_members = []
            self._manual_zoom = False
            previous = self._ligand_key
            self.ligand_selector.blockSignals(True)
            self.ligand_selector.clear()
            for candidate in self._candidates:
                self.ligand_selector.addItem(candidate.get("label") or _short(candidate["key"]), candidate["key"])
                self.ligand_selector.setItemData(self.ligand_selector.count()-1, candidate["key"], _QT.ToolTipRole)
            selected = next((n for n, c in enumerate(self._candidates) if c["key"] == previous), 0)
            if result and result.get("selection_resolution", {}).get("active"):
                # A previous receptor contour can have the same chain key in
                # a new regional run. Start from its newly chosen B region;
                # explicit workspace restoration applies saved view state later.
                selected = next((n for n, c in enumerate(self._candidates) if c.get("side") == "B"), selected)
            self.ligand_selector.setCurrentIndex(selected if self._candidates else -1)
            self._ligand_key = self._candidates[selected]["key"] if self._candidates else None
            self.ligand_selector.blockSignals(False)
        self._rebuild()

    def _change_ligand(self, index):
        key = self.ligand_selector.itemData(index) if index >= 0 else None
        if key == self._ligand_key:
            return
        self._ligand_key = key
        self._manual_zoom = False
        self._selected_pair = self._selected_index = None
        self._selected_members = []
        self._peptide_detail_index = self._peptide_last_activated = None
        self._peptide_overview_camera = None
        self._rebuild()

    def _empty(self, message):
        self._sync_navigation()
        self.count_label.setText("尚无配体结构")
        self.legend.clear()
        self.hint.clear()
        if self._expanded_dialog is not None:
            self._expanded_dialog.close()
        font = QtGui.QFont(self.font())
        font.setPixelSize(13)
        text = self.scene.addText(message, font)
        text.setDefaultTextColor(QtGui.QColor(self.theme.values["muted"]))
        text.setTextWidth(270)
        text.setPos(10, 20)
        self.scene.setSceneRect(0, 0, 295, max(150, text.boundingRect().height()+45))
        for button in (self.fit_button, self.zoom_in, self.zoom_out, self.expand_button):
            button.setEnabled(False)
        self._fit_timer.start(0)

    def _rebuild(self):
        center = self.view.mapToScene(self.view.viewport().rect().center())
        if self._expanded_dialog is not None:
            self._expanded_dialog.before_scene_change()
        self.scene.clear()
        self.pair_indices, self.pair_edges, self.node_items, self.atom_items = {}, {}, {}, {}
        self.number_items = {}
        self._peptide_plan = None
        self._peptide_mode = False
        self._small_molecule_mode = False
        self._small_molecule_plan = None
        self._sync_navigation()
        if not self.theme:
            return
        if not self._structure:
            self._empty(("化学结构快照无法读取：\n" + self._structure_error) if self._structure_error else
                        "本次结果没有完整化学结构快照。\n重新分析后可显示配体的二维化学图。")
            return
        candidate = next((c for c in self._candidates if c["key"] == self._ligand_key), None)
        self._peptide_mode = bool(candidate and candidate.get("residue_keys"))
        self._small_molecule_mode = bool(candidate and not self._peptide_mode)
        self.peptide_controls.setVisible(self._uses_structure_diagram())
        self.disclaimer.setText(_PEPTIDE_DISCLAIMER if self._peptide_mode else _DISCLAIMER)
        self.ligand_selector.setEnabled(bool(self._candidates))
        if candidate is None:
            self._empty("目标中没有可绘制的小分子或多肽链。\n请检查目标选区与结构快照。")
            return
        self._build_peptide(candidate, center)

    def _uses_structure_diagram(self):
        return self._peptide_mode or self._small_molecule_mode

    def _sync_navigation(self):
        available = self._uses_structure_diagram() and bool(self.atom_items)
        detail = available and self._peptide_detail_index is not None
        self.peptide_controls.setVisible(available)
        self.overview_button.setVisible(detail)
        self.overview_button.setEnabled(detail)
        self.back_shortcut.setEnabled(detail)
        self.navigation_label.setText("单条详情" if detail else "全部接触")

    @staticmethod
    def _candidate_contains(candidate, residue):
        return residue in candidate.get("residue_keys", (candidate["key"],))

    def _build_peptide(self, candidate, center):
        cache_key = (candidate["key"], tuple(self.visible_indices))
        try:
            if cache_key not in self._peptide_models:
                if len(self._peptide_models) >= 8:
                    self._peptide_models.clear()
                    self._peptide_layouts.clear()
                build_model = build_peptide_model if self._peptide_mode else build_small_molecule_model
                model = build_model(
                    self._structure, self.result.get("interactions", []), candidate,
                    visible_indices=self.visible_indices)
                # Role provenance comes from the complete requested snapshot.
                # The drawing copy may have filtered alternate conformers whose
                # IDs are still present in the original target membership.
                role_structure = self.result.get("chemical_structure") or self._structure
                self._peptide_models[cache_key] = annotate_region_model(
                    model, role_structure)
            model = self._peptide_models[cache_key]
            indices = {row["index"] for row in model.get("rows", ())}
            if self._peptide_detail_index not in indices:
                self._peptide_detail_index = None
            if self._selected_index not in indices and not self._as_pair:
                self._selected_pair = self._selected_index = None
                self._selected_members = []
            plan_key = cache_key + (self._peptide_detail_index,)
            if plan_key not in self._peptide_layouts:
                make_layout = layout_peptide if self._peptide_mode else layout_small_molecule
                self._peptide_layouts[plan_key] = annotate_region_plan(make_layout(
                    model, width=1000, detail_index=self._peptide_detail_index), model)
            plan = self._peptide_layouts[plan_key]
            if len(self._peptide_layouts) > 24:
                self._peptide_layouts = {plan_key: plan}
            self._peptide_plan = plan
            self._small_molecule_plan = plan if self._small_molecule_mode else None
            rendered = render_peptide_scene(self, plan)
            for name in ("pair_indices", "pair_edges", "node_items", "atom_items", "number_items"):
                setattr(self, name, rendered.get(name, {}))
        except (ValueError, TypeError, KeyError) as error:
            self.scene.clear()
            self._peptide_plan = self._small_molecule_plan = None
            self.pair_indices, self.pair_edges, self.node_items, self.atom_items = {}, {}, {}, {}
            self.number_items = {}
            self._empty("化学结构图无法生成：\n" + str(error))
            return
        detail = self._peptide_detail_index is not None
        self._sync_navigation()
        count = len(plan.get("contacts", ()))
        caption = "单条接触" if detail else "紧凑总览"
        snapshot = "旧快照 · " if self.result.get("source_validation", {}).get("status") == "changed" else ""
        self.count_label.setText(snapshot + "{} · {} / {} 条 · {} 处残基结构".format(
            caption, count, len(indices), len(plan.get("fragments", ()))))
        warnings = model.get("warnings", ())
        if detail:
            current_row = next(row for row in model["rows"] if row["index"] == self._peptide_detail_index)
            warnings = current_row.get("source_warnings", ())
        warning_text = [str(w.get("message") or w.get("code") or w) if isinstance(w, dict) else str(w) for w in warnings]
        self._peptide_warning = "；".join(dict.fromkeys(warning_text))
        self.hint.setText(self._peptide_warning or (
            "点击左上方“返回全部接触”或按 Alt＋← 返回总览；Ctrl＋滚轮缩放。" if detail else
            "点击编号、索引或虚线查看单条接触；Ctrl＋滚轮缩放。"))
        kinds = [kind for kind in COLORS if any(row["type"] == kind for row in model.get("rows", ()))]
        type_legend = "　".join("<span style='color:{}'>━ {}</span>".format(
            self.kind_color(kind).name(), escape(_NAMES.get(kind, kind))) for kind in kinds)
        region_legend = self.region_legend_html()
        self.legend.setText((region_legend + "<br>" if region_legend else "") + type_legend
                            + ("<br>长虚线：符合判据　点线：候选" if kinds else ""))
        self.legend.setToolTip("A/B 表示分析目标身份，链名保留原结构标识。标题颜色区分区域，虚线颜色表示相互作用类型。"
                               if region_legend else "")
        for button in (self.fit_button, self.zoom_in, self.zoom_out, self.expand_button):
            button.setEnabled(bool(self.atom_items))
        if self._manual_zoom:
            self.view.centerOn(center)
        else:
            self._fit_timer.start(0)
        self._sync_expanded_context()
        self._update_highlights()

    def region_legend_html(self):
        plan = self._peptide_plan or {}
        if not self.theme or not plan.get("diagram_regions"):
            return ""
        labels = plan.get("region_labels", {"A": "受体区域 A", "B": "选取区域 B"})
        prefix = "区域：" if plan.get("same_chain_regions") else "目标："
        return prefix + "　".join("<span style='color:{}'>■ {}</span>".format(
            self.theme.values["side_" + side.lower()], escape(labels[side])) for side in ("A", "B"))

    def activate_peptide_contact(self, index):
        if not self._uses_structure_diagram() or self.result is None or index not in self.visible_indices:
            return False
        if self._peptide_last_activated == index and self._peptide_detail_index == index:
            self.show_peptide_overview(emit=True)
            return True
        row = self.result["interactions"][index]
        if self._peptide_detail_index is None:
            self._peptide_overview_camera = self.view_state()
        self._selected_pair = (row["a_residue"], row["b_residue"])
        self._selected_index, self._selected_members, self._as_pair = index, [index], False
        self._peptide_detail_index = self._peptide_last_activated = index
        self._manual_zoom = False
        self._rebuild()
        self.picked.emit([index], index, False, True)
        return True

    def show_peptide_overview(self, emit=False):
        if not self._uses_structure_diagram():
            return
        camera = self._peptide_overview_camera
        self._peptide_detail_index = self._peptide_last_activated = None
        self._selected_pair = self._selected_index = None
        self._selected_members, self._as_pair = [], False
        self._manual_zoom = False
        self._rebuild()
        if camera and camera.get("manual"):
            self._restore_camera(camera)
        if emit:
            self.overview_requested.emit()

    def show_peptide_detail(self):
        if self._peptide_detail_index is None and self._selected_index is not None:
            self.activate_peptide_contact(self._selected_index)

    def view_state(self):
        center = self.view.mapToScene(self.view.viewport().rect().center())
        return dict(candidate=self._ligand_key, detail=self._peptide_detail_index,
                    manual=self._manual_zoom, scale=self.view.transform().m11(),
                    center=[center.x(), center.y()])

    def _restore_camera(self, state):
        if state.get("manual"):
            scale = max(.2, min(4., float(state.get("scale", 1))))
            self._manual_zoom = True
            self._fit_timer.stop()
            self.view.resetTransform()
            self.view.scale(scale, scale)
            center = state.get("center", (0, 0))
            self.view.centerOn(float(center[0]), float(center[1]))

    def restore_view_state(self, state):
        if not state or not isinstance(state, dict):
            return
        candidate = next((c for c in self._candidates if c["key"] == state.get("candidate")), None)
        if candidate is not None:
            self.ligand_selector.setCurrentIndex(self.ligand_selector.findData(candidate["key"]))
        index = state.get("detail")
        if isinstance(index, int) and index in self.visible_indices:
            self.select_source(index, as_pair=False)
        elif self._uses_structure_diagram():
            self.show_peptide_overview()
        self._restore_camera(state)

    def enlarge_diagram(self):
        if not self.has_diagram() or not self.theme:
            return
        if self._expanded_dialog is None:
            self._expanded_dialog = DiagramWindow(self)
        dialog = self._expanded_dialog
        dialog.apply_theme()
        if dialog.isMinimized():
            dialog.showNormal()
        dialog.show()
        self._sync_expanded_context()
        dialog.raise_()
        dialog.activateWindow()

    def _sync_expanded_context(self):
        if self._expanded_dialog is not None:
            token = (id(self.result), self._ligand_key, tuple(self.visible_indices),
                     self._peptide_detail_index if self._uses_structure_diagram() else None)
            self._expanded_dialog.sync_context(token)

    def _build_contacts(self, points, rows, channels, anchors, others):
        if not points:
            return
        left, right = min(p.x() for p in points.values()), max(p.x() for p in points.values())
        low, high = min(p.y() for p in points.values()), max(p.y() for p in points.values())
        pair_anchors = {}
        for pair in self.pair_indices:
            items = [point for channel, locations in anchors.items() if channel[0] == pair for point in locations]
            pair_anchors[pair] = QtCore.QPointF(sum(p.x() for p in items)/len(items), sum(p.y() for p in items)/len(items)) if items else QtCore.QPointF()
        # Balance two flanking columns. Assignment follows attachment positions,
        # while each column is sorted vertically to reduce interaction crossings.
        ordered = sorted(self.pair_indices, key=lambda p: (pair_anchors[p].x(), others[p], p))
        split = (len(ordered)+1)//2
        columns = (ordered[:split], ordered[split:])
        for side, pairs in enumerate(columns):
            pairs.sort(key=lambda p: (pair_anchors[p].y(), others[p], p))
            span = max(high-low, (len(pairs)-1)*56)
            for number, pair in enumerate(pairs):
                y = (low+high)/2 - span/2 + (span*number/max(1, len(pairs)-1) if len(pairs)>1 else span/2)
                x = left-158 if side == 0 else right+46
                members = self.pair_indices[pair]
                kinds = list(dict.fromkeys(rows[i]["type"] for i in members))
                detail = (_NAMES.get(kinds[0], kinds[0]) if len(kinds) == 1 else "{} 类接触".format(len(kinds)))
                detail += "·{:.1f}Å".format(min(rows[i]["distance"] for i in members))
                item = _ResidueItem(self, pair, _short(others[pair]), detail)
                item.setPos(x, y-22)
                item.setToolTip(_tooltip([others[pair], "{} 条记录；点击联动整个残基对。".format(len(members)),
                                          "再次点击返回原视图。"] + ["{} · {:.2f} Å · {}".format(_NAMES.get(rows[i]["type"], rows[i]["type"]), rows[i]["distance"], "候选" if rows[i]["status"] == "candidate" else "符合判据") for i in members]))
                self.scene.addItem(item)
                self.node_items[pair] = item
                groups = [channel for channel in channels if channel[0] == pair]
                groups.sort(key=lambda c: (list(COLORS).index(c[1]) if c[1] in COLORS else 99, c[2]))
                self.pair_edges[pair] = []
                for channel_number, channel in enumerate(groups):
                    members = channels[channel]
                    locations = anchors[channel]
                    start = QtCore.QPointF(sum(p.x() for p in locations)/len(locations), sum(p.y() for p in locations)/len(locations)) if locations else QtCore.QPointF()
                    end = QtCore.QPointF(x+112 if side == 0 else x, y+(channel_number-(len(groups)-1)/2)*9)
                    path = QtGui.QPainterPath(start)
                    path.lineTo(end)
                    edge = _ContactItem(self, pair, channel[1], channel[2], members, path)
                    edge.setToolTip(_tooltip([others[pair], _NAMES.get(channel[1], channel[1]) + (" · 候选" if channel[2] == "candidate" else " · 符合判据"),
                                              "{} 条记录；点击定位，再次点击返回。".format(len(members))] + ["{:.2f} Å".format(rows[i]["distance"]) for i in members]))
                    self.scene.addItem(edge)
                    self.pair_edges[pair].append(edge)

    def _update_highlights(self):
        for edges in self.pair_edges.values():
            for edge in edges:
                edge.refresh()
        for node in self.node_items.values():
            node.update()

    def activate_pair(self, pair, toggle=True):
        if pair not in self.pair_indices:
            return False
        self._selected_pair, self._selected_index, self._as_pair = pair, None, True
        self._selected_members = list(self.pair_indices[pair])
        self._update_highlights()
        self.picked.emit(list(self._selected_members), None, True, toggle)
        return True

    def activate_edge(self, edge):
        if edge not in self.pair_edges.get(edge.pair, []):
            return False
        self._selected_pair, self._as_pair = edge.pair, False
        self._selected_members = list(edge.indices)
        if self._selected_index not in edge.indices:
            self._selected_index = min(edge.indices, key=lambda i: (self.result["interactions"][i]["distance"], i))
        self._update_highlights()
        self.picked.emit(list(edge.indices), self._selected_index, False, True)
        return True

    def select_source(self, index, as_pair=False):
        if self.result is None or index not in self.visible_indices:
            return False
        row = self.result["interactions"][index]
        keys = (row["a_residue"], row["b_residue"])
        selected = next((c for c in self._candidates if c["key"] == self._ligand_key), None)
        if selected is None or not any(self._candidate_contains(selected, key) for key in keys):
            candidate = next((c for c in self._candidates if any(self._candidate_contains(c, key) for key in keys)), None)
            if candidate is None:
                return False
            combo_index = self.ligand_selector.findData(candidate["key"])
            self.ligand_selector.setCurrentIndex(combo_index)
        pair = (row["a_residue"], row["b_residue"])
        if self._uses_structure_diagram():
            self._selected_pair, self._selected_index, self._as_pair = pair, None if as_pair else index, as_pair
            desired = None if as_pair else index
            self._selected_members = [i for i in self.visible_indices if
                (self.result["interactions"][i]["a_residue"], self.result["interactions"][i]["b_residue"]) == pair] if as_pair else [index]
            if self._peptide_detail_index != desired:
                if self._peptide_detail_index is None:
                    self._peptide_overview_camera = self.view_state()
                self._peptide_detail_index = desired
                self._peptide_last_activated = None
                self._manual_zoom = False
                self._rebuild()
            else:
                self._update_highlights()
            return True
        if pair not in self.pair_indices:
            return False
        self._selected_pair, self._selected_index, self._as_pair = pair, None if as_pair else index, as_pair
        self._selected_members = list(self.pair_indices[pair]) if as_pair else [index]
        self._update_highlights()
        return True

    def current_target(self):
        if self._selected_pair not in self.pair_indices:
            return [], None, False
        return (list(self.pair_indices[self._selected_pair]), None, True) if self._as_pair else (list(self._selected_members), self._selected_index, False)

    def has_diagram(self):
        return bool(self.atom_items)

    def export_stem(self, stale=False):
        from .export_names import suggested_export_stem, suggested_scene_export_stem
        if self._uses_structure_diagram() and self._peptide_detail_index is not None:
            stem = suggested_scene_export_stem(self.result, [self._peptide_detail_index], detail=True)
            return stem + ("_stale" if stale else "") + "_chemical"
        return suggested_export_stem(self.result, stale=stale) + ("_peptide_overview" if self._peptide_mode else "_ligand")

    def step_selection(self, direction):
        pairs = sorted(self.pair_indices)
        if not pairs:
            return
        position = pairs.index(self._selected_pair) if self._selected_pair in pairs else (-1 if direction > 0 else 0)
        self.activate_pair(pairs[(position+direction) % len(pairs)], toggle=False)

    def pair_point(self, pair):
        edges = self.pair_edges.get(pair, [])
        return edges[0].path().pointAtPercent(.7) if edges else QtCore.QPointF()

    def contact_point(self, source_index):
        for edges in self.pair_edges.values():
            for edge in edges:
                if source_index in edge.indices:
                    for fraction in (.7, .85, .5, .95):
                        point = edge.path().pointAtPercent(fraction)
                        if self.scene.itemAt(point, self.view.transform()) is edge:
                            return point
                    return edge.path().pointAtPercent(.7)
        return QtCore.QPointF()

    def fit_width(self):
        self._manual_zoom = False
        self._fit_scene()

    def _fit_scene(self):
        if not self._manual_zoom and self.scene.items():
            self.view.resetTransform()
            self.view.fitInView(self.scene.sceneRect(), _QT.KeepAspectRatio)
            if self.view.transform().m11() > 1.2:
                self.view.resetTransform()
                self.view.scale(1.2, 1.2)

    def zoom(self, factor):
        current = self.view.transform().m11()
        target = max(.2, min(4., current*factor))
        self._manual_zoom = True
        self.view.scale(target/current, target/current)

    def export_image(self, path):
        if not self.atom_items or self.theme is None:
            raise ValueError("没有可导出的配体化学图；请先分析含配体的目标。")
        bounds = self.scene.sceneRect()
        width = max(420., bounds.width())
        export_font = QtGui.QFont(self.font())
        export_font.setPixelSize(11)
        metric = QtGui.QFontMetrics(export_font)
        kinds = [kind for kind in COLORS if any(edge.kind == kind for edges in self.pair_edges.values() for edge in edges)]
        legend_entries, legend_x, legend_y = [], 16., 0.
        for kind in kinds:
            entry_width = metric.horizontalAdvance(_NAMES[kind])+35
            if legend_x+entry_width > width-16:
                legend_x, legend_y = 16., legend_y+21
            legend_entries.append((kind, legend_x, legend_y))
            legend_x += entry_width
        warning = getattr(self, "_peptide_warning", "") if self._uses_structure_diagram() else (self.hint.text() if self.hint.text() != "点击残基或相互作用线联动三维；Ctrl＋滚轮缩放。" else "")
        disclaimer = _PEPTIDE_DISCLAIMER if self._peptide_mode else _DISCLAIMER
        candidate = next((c for c in self._candidates if c["key"] == self._ligand_key), {})
        caption = candidate.get("label") or _short(self._ligand_key)
        title = ("多肽化学相互作用图 · " if self._peptide_mode else "配体二维化学相互作用图 · ") + caption
        regional = bool((self._peptide_plan or {}).get("diagram_regions"))
        region_labels = (self._peptide_plan or {}).get("region_labels", {"A": "受体区域 A", "B": "选取区域 B"})
        region_height = 24. if regional else 0.
        description = disclaimer + (" A/B 为分析目标身份，链名保留原结构标识。" if regional else "")
        warning_height = metric.boundingRect(QtCore.QRect(0, 0, round(width-32), 1000), _QT.TextWordWrap, warning).height()+7 if warning else 0
        header = 98.+region_height+warning_height
        height = bounds.height()+header+38+legend_y
        suffix = Path(str(path)).suffix.lower()
        if suffix == ".svg":
            try:
                QtSvg = import_module(QtCore.__name__.split(".")[0] + ".QtSvg")
            except ImportError:
                raise ValueError("当前 PyMOL 没有 Qt SVG 组件；请选择 PNG 格式。")
            device = QtSvg.QSvgGenerator()
            svg_buffer = QtCore.QBuffer()
            svg_buffer.open(QtCore.QIODevice.WriteOnly)
            device.setOutputDevice(svg_buffer)
            device.setSize(QtCore.QSize(math.ceil(width), math.ceil(height)))
            device.setViewBox(QtCore.QRect(0, 0, math.ceil(width), math.ceil(height)))
            device.setTitle(title)
            device.setDescription(description)
            scale = 1
        elif suffix == ".png":
            scale = 2
            if width*height*scale*scale > 32000000 or max(width, height)*scale > 16000:
                raise ValueError("配体图超过图片上限；请缩小筛选范围后导出。")
            device = QtGui.QImage(math.ceil(width*scale), math.ceil(height*scale), QtGui.QImage.Format_ARGB32_Premultiplied)
            if device.isNull():
                raise ValueError("无法创建配体图图片；请缩小筛选范围。")
            device.fill(QtGui.QColor(self.theme.values["base"]))
            device.setText("Description", description)
            if self._uses_structure_diagram():
                device.setText("Contact source indices", ",".join(str(c["index"]) for c in (self._peptide_plan or {}).get("contacts", ())))
                device.setText("Diagram scope", "single contact" if self._peptide_detail_index is not None else "all visible contacts")
            device.setText("Ligand", str(self._ligand_key))
            device.setText("Selection A", str(self.result.get("selection_a", "")))
            device.setText("Selection B", str(self.result.get("selection_b", "")))
            if regional:
                device.setText("Region A", region_labels["A"])
                device.setText("Region B", region_labels["B"])
            device.setText("Source status", str(self.result.get("source_validation", {}).get("status", "unknown")))
        else:
            raise ValueError("配体图支持 PNG 或 SVG 格式。")
        painter = QtGui.QPainter(device)
        if not painter.isActive():
            raise ValueError("无法写入配体图；请检查文件路径。")
        selected = (self._selected_pair, self._selected_index, self._as_pair)
        hover = [(edge, edge.hovered) for edges in self.pair_edges.values() for edge in edges]
        try:
            self._selected_pair = self._selected_index = None
            for edge, _ in hover:
                edge.hovered = False
            self._update_highlights()
            painter.scale(scale, scale)
            painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
            painter.fillRect(QtCore.QRectF(0, 0, width, height), QtGui.QColor(self.theme.values["base"]))
            font = QtGui.QFont(self.font())
            font.setPixelSize(15)
            font.setWeight(QtGui.QFont.DemiBold)
            painter.setFont(font)
            painter.setPen(QtGui.QColor(self.theme.values["text"]))
            snapshot = "旧快照 · " if self.result.get("source_validation", {}).get("status") == "changed" else ""
            painter.drawText(QtCore.QRectF(16, 10, width-32, 25), _QT.AlignLeft | _QT.AlignVCenter, snapshot+title)
            font.setPixelSize(11)
            font.setWeight(QtGui.QFont.Normal)
            painter.setFont(font)
            painter.setPen(QtGui.QColor(self.theme.values["muted"]))
            painter.drawText(QtCore.QRectF(16, 37, width-32, 20), _QT.AlignLeft | _QT.AlignVCenter, disclaimer)
            painter.drawText(QtCore.QRectF(16, 60, width-32, 28), _QT.AlignLeft | _QT.AlignVCenter | _QT.TextWordWrap, self.count_label.text()+"　长虚线：符合判据　点线：候选")
            if regional:
                region_x = 16.
                for side in ("A", "B"):
                    color = QtGui.QColor(self.theme.values["side_" + side.lower()])
                    painter.fillRect(QtCore.QRectF(region_x, 94, 7, 7), color)
                    label_width = metric.horizontalAdvance(region_labels[side]) + 4
                    painter.setPen(color)
                    painter.drawText(QtCore.QRectF(region_x+13, 88, label_width, 20),
                                     _QT.AlignLeft | _QT.AlignVCenter, region_labels[side])
                    region_x += label_width+35
                painter.setPen(QtGui.QColor(self.theme.values["muted"]))
            if warning:
                painter.drawText(QtCore.QRectF(16, 88+region_height, width-32, warning_height), _QT.AlignLeft | _QT.AlignTop | _QT.TextWordWrap, warning)
            self.scene.render(painter, QtCore.QRectF((width-bounds.width())/2, header, bounds.width(), bounds.height()), bounds)
            for kind, x, y in legend_entries:
                painter.setPen(QtGui.QPen(self.kind_color(kind), 1.8))
                painter.drawLine(QtCore.QPointF(x, height-19-legend_y+y), QtCore.QPointF(x+14, height-19-legend_y+y))
                painter.setPen(QtGui.QColor(self.theme.values["muted"]))
                caption = _NAMES[kind]
                painter.drawText(QtCore.QRectF(x+19, height-29-legend_y+y, 100, 20), _QT.AlignLeft | _QT.AlignVCenter, caption)
        finally:
            painter.end()
            self._selected_pair, self._selected_index, self._as_pair = selected
            for edge, hovered in hover:
                edge.hovered = hovered
            self._update_highlights()
        if suffix == ".svg":
            data = svg_buffer.data()
            svg_buffer.close()
        else:
            buffer = QtCore.QBuffer()
            buffer.open(QtCore.QIODevice.WriteOnly)
            if not device.save(buffer, "PNG"):
                buffer.close()
                return False
            data = buffer.data()
            buffer.close()
        # Replacing a previous export is atomic even if the destination fails.
        target = QtCore.QSaveFile(str(path))
        if not target.open(QtCore.QIODevice.WriteOnly):
            raise ValueError("无法写入配体图：" + target.errorString())
        if target.write(data) != data.size():
            target.cancelWriting()
            raise ValueError("配体图写入不完整：" + target.errorString())
        if not target.commit():
            raise ValueError("无法保存配体图：" + target.errorString())
        return True
