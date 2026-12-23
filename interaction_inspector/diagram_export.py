"""Frozen, detached chemical-figure rendering and a native export workbench.

Only detached drawing plans are consumed: no source coordinates, live scene,
selection, gesture or host settings are changed while previewing or exporting.
"""
from copy import deepcopy
from dataclasses import dataclass, replace
from importlib import import_module
import math
from pathlib import Path

from .qt_compat import QtCore, QtGui, QtWidgets

from .bridge import COLORS
from .i18n import install_live_i18n, tr
from .controls import TargetComboBox, ChevronSpinBox, ChevronDoubleSpinBox, install_control_style
from .fluent import install_fluent
from .peptide_drawing import (render_peptide_scene, _AtomItem, _BondItem, _LabelItem,
                              _RibbonItem, _StemItem, _GapBridgeItem, _FragmentGroup,
                              PeptideContactItem, PeptideContactLabel, _NAMES,
                              _PillNodeItem, _HydrophobicBadgeItem, EXPORT_PAINT_TYPES,
                              hydrophobic_ink, ribbon_colors, _is_dark,
                              _dash_pattern, _draw_arrowhead)
from .theme import (
    PANEL_STYLE, PluginTheme, _legible, apply_dialog_theme,
    build_dialog_header, make_divider, make_section_title, uniform_form_fields,
)

QT = QtCore.Qt


@dataclass(frozen=True)
class DiagramSnapshot:
    plan: dict
    background: str = '#333333'
    source: str = ''
    caption: str = ''
    disclaimer: str = ''
    warning: str = ''
    stale: bool = False
    font_family: str = 'Microsoft YaHei UI'

    @property
    def indices(self):
        return tuple(int(c['index']) for c in self.plan.get('contacts', ()))


def capture_diagram(graph):
    """Capture committed geometry; never cancel an in-progress gesture."""
    if getattr(graph, 'has_active_drag', lambda: False)():
        raise ValueError('请先松开鼠标完成排版，再打开出图预览。')
    result = getattr(graph, 'result', None)
    plan = getattr(graph, '_peptide_plan', None)
    if (not result or not plan or not getattr(graph, 'atom_items', None)
            or getattr(graph, '_layout_job_key', None) is not None
            or getattr(graph, '_rendered_result', None) is not result
            or tuple(getattr(graph, '_rendered_indices', ())) != tuple(graph.visible_indices)):
        raise ValueError('当前结构图尚未生成；请等待排布完成后打开出图预览。')
    objects = result.get('target_objects') or {}
    source = ' / '.join(dict.fromkeys(str(v) for side in ('A', 'B') for v in objects.get(side, ())))
    graph.ensurePolished()
    family=graph.font().family()
    if family.lower() in ('simsun','宋体','ms shell dlg 2','serif','times new roman'):
        family='Microsoft YaHei UI'
    return DiagramSnapshot(deepcopy(plan), graph.theme.values['base'],
        source or str(result.get('name', '当前体系')), graph.count_label.text(),
        graph.disclaimer.text(), str(getattr(graph, '_peptide_warning', '') or ''),
        result.get('source_validation', {}).get('status') == 'changed', family)


@dataclass(frozen=True)
class ExportOptions:
    width: int = 1800
    height: int = 0  # zero keeps the complete figure's natural aspect ratio
    dpi: int = 300
    background: str = 'white'
    font_scale: float = 1.
    line_scale: float = 1.
    crop: bool = True
    margin: float = 18.

    def validated(self):
        width, height, dpi = int(self.width), int(self.height), int(self.dpi)
        if not 200 <= width <= 16000 or not 0 <= height <= 16000 or not 72 <= dpi <= 1200:
            raise ValueError('图片宽度应为 200–16000 像素；分辨率应为 72–1200 DPI。')
        if self.background not in ('white', 'transparent', 'current'):
            raise ValueError('请选择白色、透明或当前界面背景。')
        if not all(math.isfinite(float(x)) for x in (self.font_scale, self.line_scale, self.margin)):
            raise ValueError('出图字号、线宽和留白必须是有限数值。')
        if not .5 <= self.font_scale <= 2 or not .4 <= self.line_scale <= 3 or not 0 <= self.margin <= 100:
            raise ValueError('字号比例应为 50–200%；线宽比例应为 40–300%。')
        return replace(self, width=width, height=height, dpi=dpi)


class _SceneOwner(QtCore.QObject):
    """Non-visual scene owner; must never be a QWidget child that intercepts dialog clicks."""
    def __init__(self, snapshot, options):
        super().__init__()
        base = snapshot.background if options.background == 'current' else '#ffffff'
        self.theme = PluginTheme(base)
        font=QtGui.QFont(snapshot.font_family)
        font.setStyleHint(QtGui.QFont.SansSerif)
        font.setStyleStrategy(QtGui.QFont.PreferAntialias)
        self._font = font
        self.scene = QtWidgets.QGraphicsScene(self)
        self._selected_index = self._selected_pair = None
        self._editing_enabled = False

    def font(self):
        return QtGui.QFont(self._font)

    def setFont(self, font):
        self._font = QtGui.QFont(font)

    def kind_color(self, kind):
        color = QtGui.QColor.fromRgbF(*COLORS.get(kind, (.5, .5, .5)))
        return QtGui.QColor(_legible(color.name(), (self.theme.values['base'],)))


class _PenProxy:
    """Preserve the canonical Python paint methods while changing pen widths."""
    def __init__(self, painter, options, base):
        self.painter, self.options, self.base = painter, options, QtGui.QColor(base)

    def __getattr__(self, key):
        return getattr(self.painter, key)

    def setPen(self, value):
        if isinstance(value, QtGui.QPen):
            value = QtGui.QPen(value)
            value.setWidthF(value.widthF() * self.options.line_scale)
            if self.options.background == 'transparent' and value.color() == self.base:
                value = QT.NoPen
        self.painter.setPen(value)

    def setBrush(self, value):
        if self.options.background == 'transparent':
            color = value.color() if isinstance(value, QtGui.QBrush) else value if isinstance(value, QtGui.QColor) else None
            if color == self.base:
                value = QT.NoBrush
        self.painter.setBrush(value)

    def fillRect(self, rect, color):
        if self.options.background == 'transparent' and QtGui.QColor(color) == self.base:
            return
        self.painter.fillRect(rect, color)


class _FigureItem(QtWidgets.QGraphicsItem):
    """Noninteractive leaf; text is scaled around its original chemical anchor."""
    def __init__(self, source, options, owner):
        super().__init__()
        self.source, self.options, self.owner = source, options, owner
        self.setAcceptedMouseButtons(QT.NoButton)
        transform = source.sceneTransform()
        self.setTransform(QtGui.QTransform(transform.m11(), transform.m12(), transform.m21(), transform.m22(), 0, 0))
        self.setPos(source.scenePos())
        if isinstance(source, (_AtomItem, _LabelItem, PeptideContactLabel, _PillNodeItem, _HydrophobicBadgeItem)):
            self.setScale(options.font_scale)
        self.setOpacity(source.effectiveOpacity())
        self.mask = None

    def boundingRect(self):
        return self.source.boundingRect().adjusted(-3*self.options.line_scale, -3*self.options.line_scale,
                                                    3*self.options.line_scale, 3*self.options.line_scale)

    def paint(self, painter, option, widget=None):
        source = self.source
        painter.save()
        if self.mask is not None:
            painter.setClipPath(self.mask, QT.IntersectClip)
        proxy = _PenProxy(painter, self.options, self.owner.theme.values['base'])
        if isinstance(source, EXPORT_PAINT_TYPES):
            source.paint(proxy, option, None)
        elif isinstance(source, QtWidgets.QGraphicsPathItem):
            proxy.setPen(source.pen()); proxy.setBrush(source.brush()); painter.drawPath(source.path())
        elif isinstance(source, QtWidgets.QGraphicsLineItem):
            proxy.setPen(source.pen()); painter.drawLine(source.line())
        elif isinstance(source, QtWidgets.QGraphicsEllipseItem):
            proxy.setPen(source.pen()); proxy.setBrush(source.brush()); painter.drawEllipse(source.rect())
        painter.restore()


class DiagramRenderer:
    """The same detached scene and composition paint preview, PNG and SVG."""
    def __init__(self, snapshot, options=None):
        self.snapshot = snapshot
        self.options = (ExportOptions(**options) if isinstance(options, dict) else options or ExportOptions()).validated()
        self.owner = _SceneOwner(snapshot, self.options)
        render_peptide_scene(self.owner, deepcopy(snapshot.plan))
        self.scene = QtWidgets.QGraphicsScene(self.owner)
        self.items = []
        for source in self.owner.scene.items(QT.AscendingOrder):
            if isinstance(source, _FragmentGroup) or not source.isVisible():
                continue
            item = _FigureItem(source, self.options, self.owner)
            item.setZValue(len(self.items)); self.scene.addItem(item); self.items.append(item)
        self.bounds = self.scene.itemsBoundingRect()
        if not self.bounds.isValid() or self.bounds.isEmpty():
            raise ValueError('没有可导出的结构图。')
        if not self.options.crop:
            self.bounds = self.bounds.united(QtCore.QRectF(0, 0, snapshot.plan['width'], snapshot.plan['height']))
        self.bounds = self.bounds.adjusted(-self.options.margin, -self.options.margin,
                                           self.options.margin, self.options.margin)
        self._clip_transparent_bonds()
        self._composition()

    def _clip_transparent_bonds(self):
        if self.options.background != 'transparent':
            return
        masks = QtGui.QPainterPath(); masks.setFillRule(QT.WindingFill)
        for item in self.items:
            source = item.source
            local = QtGui.QPainterPath()
            if isinstance(source, _AtomItem) and source.label:
                local.addRect(source.main)
                if source.atom.get('formal_charge'):
                    local.addRect(source.charge_rect)
            elif isinstance(source, _LabelItem) and source.background:
                local.addRect(source.bounds)
            elif isinstance(source, PeptideContactLabel):
                if source.mode == 'number':
                    local.addRoundedRect(getattr(source, 'label_rect', source.bounds), 4.5, 4.5)
                elif source.mode == 'detail':
                    local.addRoundedRect(source.bounds, 8, 8)
            elif isinstance(source, (_PillNodeItem, _HydrophobicBadgeItem)):
                local.addRoundedRect(source._rect, source._rect.height() / 2.0, source._rect.height() / 2.0)
            masks.addPath(item.mapToScene(local))
        visible = QtGui.QPainterPath(); visible.addRect(self.bounds.adjusted(-100, -100, 100, 100))
        visible = visible.subtracted(masks)
        for item in self.items:
            if isinstance(item.source, (_BondItem, _StemItem, QtWidgets.QGraphicsPathItem, QtWidgets.QGraphicsLineItem)):
                item.mask = item.mapFromScene(visible)

    def _font(self, size):
        font = QtGui.QFont(self.owner.font()); font.setPixelSize(max(6, round(size*self.options.font_scale)))
        return font

    def _composition(self):
        width = max(420., self.bounds.width())
        self.figure_width = width
        stale_mark = tr(' · 旧快照') if self.snapshot.stale else ''
        scope = ' · '.join(part for part in (tr(self.snapshot.source), tr(self.snapshot.caption)) if part)
        self.header_lines = [tr('配体相互作用图') + stale_mark, scope]
        if self.snapshot.warning:
            self.header_lines.append(tr(self.snapshot.warning))
        self.header_rects = []
        y = 14.
        for index, text in enumerate(self.header_lines):
            font = self._font(15 if index == 0 else 11)
            metric = QtGui.QFontMetricsF(font)
            height = metric.boundingRect(QtCore.QRectF(0, 0, width-32, 10000), QT.TextWordWrap, text).height()+5
            self.header_rects.append((text, QtCore.QRectF(16, y, width-32, height), font, index))
            y += height
        regions = self.snapshot.plan.get('region_labels') if self.snapshot.plan.get('diagram_regions') else None
        self.region_entries = []
        if regions:
            for side in ('A', 'B'):
                self.region_entries.append((side, tr(str(regions.get(side, side))), y))
                y += QtGui.QFontMetricsF(self._font(12)).height()+4
        self.diagram_top = y+10
        self.legend_entries = []
        x, y = 16., self.diagram_top+self.bounds.height()+16
        self.legend_rule_y = self.diagram_top + self.bounds.height() + 8
        metric = QtGui.QFontMetricsF(self._font(12))
        plan_ = self.snapshot.plan
        contacts = plan_.get('contacts', ())
        self._dark = _is_dark(self.owner)
        self._has_hydrophobic_arc = any(c.get('hydrophobic_arc') for c in contacts)
        self._has_hydrophobic_conn = any(c.get('hydrophobic_connected') for c in contacts)
        self._has_ribbon_3d = plan_.get('ribbon_style') == 'gradient_3d' and bool(plan_.get('trace'))
        self._has_spine = bool(plan_.get('spine'))
        self._has_topology = bool(plan_.get('topology_arcs'))
        self._has_trace_gaps = bool(plan_.get('trace_gaps')) or bool((plan_.get('spine') or {}).get('gaps'))
        for kind in COLORS:
            count = sum(1 for c in contacts if c['row']['type'] == kind)
            if not count:
                continue
            name = '{} ({})'.format(tr(_NAMES.get(kind, kind)), count)
            needed = metric.horizontalAdvance(name)+52
            if x+needed > width-16 and x > 16.:
                x=16.; y+=metric.height()+10
            self.legend_entries.append((kind, name, x, y)); x+=needed
        if self._has_spine:
            sname = tr('多肽序列主脊 (N→C)')
            needed = metric.horizontalAdvance(sname) + 56
            if x + needed > width - 16 and x > 16.:
                x = 16.; y += metric.height() + 10
            self.legend_entries.append(('__spine__', sname, x, y)); x += needed
        elif self._has_ribbon_3d:
            rname = tr('多肽真实三维投影主链 (N→C)')
            needed = metric.horizontalAdvance(rname) + 56
            if x + needed > width - 16 and x > 16.:
                x = 16.; y += metric.height() + 10
            self.legend_entries.append(('__ribbon_3d__', rname, x, y)); x += needed
        if self._has_topology:
            tname = tr('链内二硫键 / 拓扑连接')
            needed = metric.horizontalAdvance(tname) + 56
            if x + needed > width - 16 and x > 16.:
                x = 16.; y += metric.height() + 10
            self.legend_entries.append(('__topology__', tname, x, y)); x += needed
        if self._has_trace_gaps:
            gname = tr('省略的无接触骨架段')
            needed = metric.horizontalAdvance(gname) + 52
            if x + needed > width - 16 and x > 16.:
                x = 16.; y += metric.height() + 10
            self.legend_entries.append(('__trace_gap__', gname, x, y)); x += needed
        self.figure_height = y+metric.height()+20
        # One quiet footer line replaces the former triple-repeated dash legend prose.
        foot = [tr('长虚线：符合判据\u3000点线：候选\u3000箭头：供体 → 受体')]
        if self.snapshot.disclaimer:
            foot.append(tr(self.snapshot.disclaimer))
        foot_font = self._font(10)
        foot_text = ' · '.join(foot)
        foot_h = QtGui.QFontMetricsF(foot_font).boundingRect(
            QtCore.QRectF(0, 0, width - 32, 10000), QT.TextWordWrap, foot_text).height() + 4
        self.footer = (foot_text, QtCore.QRectF(16, y + metric.height() + 12, width - 32, foot_h), foot_font)
        self.figure_height = y + metric.height() + 12 + foot_h + 14
        pixel_height = self.options.height or round(self.options.width*self.figure_height/width)
        self.pixel_size = QtCore.QSize(self.options.width, max(1, pixel_height))
        if self.pixel_size.width()*self.pixel_size.height()>32000000 or self.pixel_size.height()>16000:
            raise ValueError('图片超过尺寸上限；请减小宽度或缩小筛选范围。')

    def paint(self, painter, target):
        painter.save()
        painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        scale = min(target.width()/self.figure_width, target.height()/self.figure_height)
        painter.translate(target.x()+(target.width()-self.figure_width*scale)/2,
                          target.y()+(target.height()-self.figure_height*scale)/2)
        painter.scale(scale, scale)
        values = self.owner.theme.values
        if self.options.background != 'transparent':
            painter.fillRect(QtCore.QRectF(0, 0, self.figure_width, self.figure_height), QtGui.QColor(values['base']))
        for text, rect, font, index in self.header_rects:
            painter.setFont(font); painter.setPen(QtGui.QColor(values['text' if index==0 else 'muted']))
            painter.drawText(rect, QT.AlignLeft | QT.AlignTop | QT.TextWordWrap, text)
        for side, text, y in self.region_entries:
            color = QtGui.QColor(values['side_'+side.lower()])
            painter.setPen(color); painter.setFont(self._font(12))
            painter.drawText(QtCore.QRectF(16, y, self.figure_width-32, 32), QT.AlignLeft | QT.AlignTop, text)
        self.scene.render(painter, QtCore.QRectF((self.figure_width-self.bounds.width())/2,
                            self.diagram_top, self.bounds.width(), self.bounds.height()), self.bounds)
        if self.legend_entries:
            painter.setPen(QtGui.QPen(QtGui.QColor(values['divider']), 1.0))
            painter.drawLine(QtCore.QPointF(16., self.legend_rule_y),
                             QtCore.QPointF(self.figure_width - 16., self.legend_rule_y))
        for kind, name, x, y in self.legend_entries:
            if kind == '__spine__':
                # Match _SpineItem exact flat slate stroke + background chevron.
                scol = QtGui.QColor('#94a3b8' if self._dark else '#64748b')
                scol.setAlpha(235)
                spen = QtGui.QPen(scol, 3.4 * self.options.line_scale, QT.SolidLine, QT.RoundCap)
                painter.setPen(spen)
                painter.drawLine(QtCore.QPointF(x + 1, y + 8), QtCore.QPointF(x + 23, y + 8))
                _draw_arrowhead(painter, QtCore.QPointF(x + 15, y + 8), QtCore.QPointF(x + 9, y + 8),
                                QtGui.QColor(values['base']), size=5.2 * self.options.line_scale,
                                wing=2.8 * self.options.line_scale)
                painter.setPen(QtGui.QColor(values['text'])); painter.setFont(self._font(12))
                painter.drawText(QtCore.QPointF(x + 31, y + 13), name)
                continue
            if kind == '__ribbon_3d__':
                c0, c1, c2 = ribbon_colors(self._dark)
                grad = QtGui.QLinearGradient(QtCore.QPointF(x, y + 8), QtCore.QPointF(x + 24, y + 8))
                grad.setColorAt(0.0, QtGui.QColor(c0))
                grad.setColorAt(1.0, QtGui.QColor(c2))
                rpen = QtGui.QPen(QtGui.QBrush(grad), 3.4 * self.options.line_scale, QT.SolidLine, QT.RoundCap)
                painter.setPen(rpen)
                painter.drawLine(QtCore.QPointF(x + 1, y + 8), QtCore.QPointF(x + 23, y + 8))
                painter.setPen(QtGui.QColor(values['text'])); painter.setFont(self._font(12))
                painter.drawText(QtCore.QPointF(x + 31, y + 13), name)
                continue
            if kind == '__topology__':
                tpen = QtGui.QPen(QtGui.QColor('#ebd58b' if self._dark else '#b45309'), 1.9 * self.options.line_scale, QT.SolidLine, QT.RoundCap)
                painter.setPen(tpen)
                painter.drawLine(QtCore.QPointF(x + 1, y + 8), QtCore.QPointF(x + 23, y + 8))
                painter.setPen(QtGui.QColor(values['text'])); painter.setFont(self._font(12))
                painter.drawText(QtCore.QPointF(x + 31, y + 13), name)
                continue
            if kind == '__trace_gap__':
                gpen = QtGui.QPen(QtGui.QColor('#94a3b8'), 1.8 * self.options.line_scale, QT.DashLine, QT.RoundCap)
                gpen.setDashPattern([4.0, 4.5])
                painter.setPen(gpen)
                painter.drawLine(QtCore.QPointF(x + 1, y + 8), QtCore.QPointF(x + 23, y + 8))
                painter.setPen(QtGui.QColor(values['text'])); painter.setFont(self._font(12))
                painter.drawText(QtCore.QPointF(x + 31, y + 13), name)
                continue
            if kind == 'hydrophobic' and (self._has_hydrophobic_arc or self._has_hydrophobic_conn):
                gcol = hydrophobic_ink(self.owner)
                if self._has_hydrophobic_arc:
                    arc = QtGui.QPainterPath(QtCore.QPointF(x, y + 12))
                    arc.quadTo(QtCore.QPointF(x + 11, y + 2), QtCore.QPointF(x + 22, y + 12))
                    gpen = QtGui.QPen(gcol, 2.2 * self.options.line_scale, QT.DashLine, QT.RoundCap)
                    gpen.setDashPattern([5.5, 3.0])
                    painter.setPen(gpen)
                    painter.setBrush(QT.NoBrush)
                    painter.drawPath(arc)
                else:
                    gpen = QtGui.QPen(gcol, 1.8 * self.options.line_scale, QT.DashLine, QT.RoundCap)
                    gpen.setDashPattern([3.2, 2.4])
                    painter.setPen(gpen)
                    painter.drawLine(QtCore.QPointF(x, y + 8), QtCore.QPointF(x + 15, y + 8))
                    painter.setPen(QtGui.QPen(gcol, 1.5 * self.options.line_scale, QT.SolidLine, QT.RoundCap))
                    for dy in (-3.5, 0.0, 3.5):
                        painter.drawLine(QtCore.QPointF(x + 16, y + 8), QtCore.QPointF(x + 22, y + 8 + dy))
                painter.setPen(QtGui.QColor(values['text'])); painter.setFont(self._font(12))
                painter.drawText(QtCore.QPointF(x + 29, y + 13), name)
                continue
            kcol = self.owner.kind_color(kind)
            lpen = QtGui.QPen(kcol, 1.9*self.options.line_scale)
            pattern = _dash_pattern(kind, 'matched')
            if pattern is not None:
                lpen.setDashPattern([p * 0.85 for p in pattern])
            lpen.setCapStyle(QT.RoundCap)
            painter.setPen(lpen)
            painter.drawLine(QtCore.QPointF(x, y+8), QtCore.QPointF(x+20, y+8))
            if kind in ('hbond', 'halogen_bond'):
                _draw_arrowhead(painter, QtCore.QPointF(x+22, y+8), QtCore.QPointF(x+14, y+8), kcol,
                                size=5.8*self.options.line_scale, wing=2.8*self.options.line_scale)
            painter.setPen(QtGui.QColor(values['text'])); painter.setFont(self._font(12))
            painter.drawText(QtCore.QPointF(x+29, y+13), name)
        foot_text, foot_rect, foot_font = self.footer
        painter.setFont(foot_font); painter.setPen(QtGui.QColor(values['muted']))
        painter.drawText(foot_rect, QT.AlignLeft | QT.AlignTop | QT.TextWordWrap, foot_text)
        painter.restore()

    def image(self, maximum=None):
        size = self.pixel_size
        if maximum:
            size = size.scaled(QtCore.QSize(*maximum), QT.KeepAspectRatio)
        transparent = self.options.background == 'transparent'
        fmt = QtGui.QImage.Format_ARGB32_Premultiplied if transparent else QtGui.QImage.Format_RGB32
        image = QtGui.QImage(size, fmt)
        if image.isNull():
            raise ValueError('无法创建出图画布，请减小尺寸。')
        image.fill(QT.transparent if transparent else QtGui.QColor(self.owner.theme.values['base']))
        image.setDotsPerMeterX(round(self.options.dpi/0.0254)); image.setDotsPerMeterY(round(self.options.dpi/0.0254))
        image.setText('Contact source indices', ','.join(map(str, self.snapshot.indices)))
        image.setText('Source', tr(self.snapshot.source)); image.setText('Diagram scope', tr(self.snapshot.caption))
        image.setText('Description', tr(self.snapshot.disclaimer))
        painter=QtGui.QPainter(image)
        try:
            self.paint(painter, QtCore.QRectF(image.rect()))
        finally:
            painter.end()
        return image

    def preview(self, maximum=(1000, 780)):
        return self.image(maximum)

    def export(self, path):
        suffix = Path(str(path)).suffix.lower()
        buffer = QtCore.QBuffer(); buffer.open(QtCore.QIODevice.WriteOnly)
        if suffix == '.png':
            if not self.image().save(buffer, 'PNG'):
                raise ValueError('无法编码 PNG 图片。')
        elif suffix == '.svg':
            from .svg_xml import apply_svg_metadata
            QtSvg = import_module(QtCore.__name__.split('.')[0]+'.QtSvg')
            device = QtSvg.QSvgGenerator(); device.setOutputDevice(buffer)
            device.setSize(self.pixel_size); device.setResolution(self.options.dpi)
            device.setViewBox(QtCore.QRect(0, 0, self.pixel_size.width(), self.pixel_size.height()))
            device.setTitle(''); device.setDescription('')
            painter=QtGui.QPainter(device)
            if not painter.isActive():
                raise ValueError('无法创建 SVG 图片。')
            try:
                self.paint(painter, QtCore.QRectF(0,0,self.pixel_size.width(),self.pixel_size.height()))
            finally:
                painter.end()
            svg_title = tr('配体相互作用图') + ' · ' + tr(self.snapshot.source)
            svg_desc = (tr(self.snapshot.caption) + '; source indices: '
                        + ','.join(map(str, self.snapshot.indices)) + '; ' + tr(self.snapshot.disclaimer))
            svg_bytes = apply_svg_metadata(buffer.data(), title=svg_title, description=svg_desc)
            buffer.close()
            data = QtCore.QByteArray(svg_bytes)
        elif suffix == '.pdf':
            writer = QtGui.QPdfWriter(buffer)
            writer.setResolution(int(self.options.dpi))
            width_mm = max(10.0, self.pixel_size.width() * 25.4 / self.options.dpi)
            height_mm = max(10.0, self.pixel_size.height() * 25.4 / self.options.dpi)
            writer.setPageSize(QtGui.QPageSize(QtCore.QSizeF(width_mm, height_mm), QtGui.QPageSize.Millimeter))
            if hasattr(writer, 'setPageMargins'):
                writer.setPageMargins(QtCore.QMarginsF(0, 0, 0, 0), QtGui.QPageLayout.Millimeter)
            writer.setTitle(tr('配体相互作用图') + ' · ' + tr(self.snapshot.source))
            writer.setCreator('Interaction Inspector')
            painter = QtGui.QPainter(writer)
            if not painter.isActive():
                raise ValueError('无法创建 PDF 图片。')
            try:
                page_rect = QtCore.QRectF(0, 0, writer.width(), writer.height())
                self.paint(painter, page_rect)
            finally:
                painter.end()
        else:
            raise ValueError('二维出图支持 PNG、SVG 或 PDF 格式。')
        if suffix != '.svg':
            data=buffer.data(); buffer.close()
        output=QtCore.QSaveFile(str(path))
        if not output.open(QtCore.QIODevice.WriteOnly):
            raise ValueError('无法保存图片：'+output.errorString())
        if output.write(data)!=data.size():
            output.cancelWriting(); raise ValueError('图片写入不完整。')
        if not output.commit():
            raise ValueError('无法保存图片：'+output.errorString())
        return True


class _Preview(QtWidgets.QWidget):
    _checker_brush = None

    @classmethod
    def _checker(cls):
        if cls._checker_brush is None:
            tile = 14
            pixmap = QtGui.QPixmap(tile * 2, tile * 2)
            pixmap.fill(QtGui.QColor('#dedede'))
            tile_painter = QtGui.QPainter(pixmap)
            light = QtGui.QColor('#f4f4f4')
            tile_painter.fillRect(tile, 0, tile, tile, light)
            tile_painter.fillRect(0, tile, tile, tile, light)
            tile_painter.end()
            cls._checker_brush = QtGui.QBrush(pixmap)
        return cls._checker_brush

    def __init__(self):
        super().__init__(); self.image=None; self.setMinimumSize(300,240)
        self.zoom=1.; self.pan=QtCore.QPointF(); self._last=None
        self.setCursor(QT.OpenHandCursor)

    def fit(self):
        self.zoom=1.; self.pan=QtCore.QPointF(); self.update()

    def wheelEvent(self,event):
        old=self.zoom
        self.zoom=max(.5,min(8.,old*(1.2 if event.angleDelta().y()>0 else 1/1.2)))
        anchor=QtCore.QPointF(event.pos())-QtCore.QPointF(self.width()/2,self.height()/2)
        self.pan=anchor+(self.pan-anchor)*(self.zoom/old)
        self.update();event.accept()

    def mousePressEvent(self,event):
        if event.button()==QT.LeftButton:
            self._last=event.pos();self.setCursor(QT.ClosedHandCursor);event.accept()

    def mouseMoveEvent(self,event):
        if self._last is not None:
            self.pan+=QtCore.QPointF(event.pos()-self._last);self._last=event.pos();self.update();event.accept()

    def mouseReleaseEvent(self,event):
        self._last=None;self.setCursor(QT.OpenHandCursor);event.accept()

    def paintEvent(self, event):
        painter=QtGui.QPainter(self)
        painter.fillRect(self.rect(), self._checker())
        if self.image is not None:
            size=self.image.size().scaled(self.size()-QtCore.QSize(20,20),QT.KeepAspectRatio)
            width,height=size.width()*self.zoom,size.height()*self.zoom
            target=QtCore.QRectF((self.width()-width)/2+self.pan.x(),(self.height()-height)/2+self.pan.y(),width,height)
            painter.setRenderHint(QtGui.QPainter.SmoothPixmapTransform)
            painter.drawImage(target,self.image)


class DiagramExportDialog(QtWidgets.QDialog):
    """Modeless workbench for the frozen figure captured on opening."""
    def __init__(self, graph, parent=None, theme=None):
        super().__init__(parent)
        self.snapshot=capture_diagram(graph)
        self.setObjectName('iiSettings'); self.setWindowTitle('二维图出图预览')
        self.setModal(False); self.resize(1100,820); self.setMinimumSize(800,600)
        self._renderer=None; self._updating=False
        self._stem=graph.export_stem() if hasattr(graph,'export_stem') else 'interaction-diagram'
        outer=QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(16, 14, 16, 14)
        outer.setSpacing(10)
        header, _title_lbl, self.source_label = build_dialog_header(
            '二维结构图出图预览',
            '图形快照 · ' + self.snapshot.source + ' · ' + self.snapshot.caption,
        )
        outer.addLayout(header)
        body=QtWidgets.QHBoxLayout()
        body.setSpacing(14)
        outer.addLayout(body,1)
        controls_card=QtWidgets.QFrame()
        controls_card.setObjectName('iiContextCard')
        controls_card.setFixedWidth(296)
        card_layout=QtWidgets.QVBoxLayout(controls_card)
        card_layout.setContentsMargins(14, 12, 14, 12)
        card_layout.setSpacing(10)
        form=QtWidgets.QFormLayout()
        form.setContentsMargins(0, 0, 0, 0)
        form.setVerticalSpacing(8)
        form.setHorizontalSpacing(10)
        form.addRow(make_section_title('尺寸与分辨率'))
        self.preset=TargetComboBox(); self.preset.addItems(['自定义','单栏 · 88 mm','双栏 · 180 mm'])
        form.addRow('尺寸预设',self.preset)
        self.units=TargetComboBox(); self.units.addItems(['像素','毫米']); form.addRow('尺寸单位',self.units)
        self.width_spin=ChevronDoubleSpinBox(); self.width_spin.setRange(1,16000); self.width_spin.setDecimals(0); self.width_spin.setValue(1800)
        self.height_spin=ChevronDoubleSpinBox(); self.height_spin.setRange(1,16000); self.height_spin.setDecimals(0); self.height_spin.setValue(1200)
        form.addRow('宽度',self.width_spin); form.addRow('高度',self.height_spin)
        self.auto_height=QtWidgets.QCheckBox('高度随完整图形自动适配'); self.auto_height.setChecked(True)
        form.addRow(self.auto_height); self.height_spin.setEnabled(False)
        self.dpi=ChevronSpinBox(); self.dpi.setRange(72,1200); self.dpi.setValue(300); self.dpi.setSuffix(' DPI')
        form.addRow('分辨率',self.dpi)
        form.addRow(make_divider())
        form.addRow(make_section_title('外观与比例'))
        self.background=TargetComboBox(); self.background.addItems(['白色','透明','当前界面背景（打开时）'])
        form.addRow('图片背景',self.background)
        self.font_scale=ChevronSpinBox(); self.font_scale.setRange(50,200); self.font_scale.setValue(100); self.font_scale.setSuffix(' %')
        self.font_scale.setToolTip('作用于原子、残基、接触编号与索引文字；增大后可在右侧预览检查遮挡。')
        form.addRow('文字比例',self.font_scale)
        self.line_scale=ChevronSpinBox(); self.line_scale.setRange(40,300); self.line_scale.setValue(100); self.line_scale.setSuffix(' %')
        form.addRow('线宽比例',self.line_scale)
        self.crop=QtWidgets.QCheckBox('裁剪画布外围空白'); self.crop.setChecked(True); form.addRow(self.crop)
        uniform_form_fields(
            form, self.preset, self.units, self.width_spin, self.height_spin,
            self.dpi, self.background, self.font_scale, self.line_scale,
        )
        card_layout.addLayout(form)
        card_layout.addStretch(1)
        body.addWidget(controls_card)
        preview_panel=QtWidgets.QWidget();preview_layout=QtWidgets.QVBoxLayout(preview_panel);preview_layout.setContentsMargins(0,0,0,0)
        preview_layout.setSpacing(8)
        preview_bar=QtWidgets.QHBoxLayout()
        preview_hint=QtWidgets.QLabel('滚轮放大预览 · 拖动平移')
        preview_hint.setObjectName('iiMuted')
        preview_bar.addWidget(preview_hint,1)
        fit_preview=QtWidgets.QPushButton('适应预览');fit_preview.setObjectName('iiSecondaryBtn');fit_preview.setProperty('compact',True)
        preview_bar.addWidget(fit_preview);preview_layout.addLayout(preview_bar)
        self.preview_widget=_Preview();fit_preview.clicked.connect(self.preview_widget.fit)
        preview_layout.addWidget(self.preview_widget,1);body.addWidget(preview_panel,1)
        bottom=QtWidgets.QHBoxLayout(); bottom.setSpacing(8)
        self.message=QtWidgets.QLabel(); self.message.setObjectName('iiMuted'); self.message.setWordWrap(True)
        bottom.addWidget(self.message,1)
        self.copy_button=QtWidgets.QPushButton('复制图片')
        self.copy_button.setObjectName('iiSecondaryBtn')
        self.copy_button.setToolTip('将当前参数渲染的高清图复制到系统剪贴板，可直接粘贴至 PPT / Word')
        self.copy_button.clicked.connect(self.copy_image)
        bottom.addWidget(self.copy_button)
        self.export_button=QtWidgets.QPushButton('导出图片…'); self.export_button.setObjectName('iiExport')
        self.export_button.setToolTip('与预览使用同一套矢量渲染引擎，支持 PNG / SVG / PDF 出版级导出；切换主界面不影响本快照。')
        self.export_button.clicked.connect(self.save_dialog); bottom.addWidget(self.export_button)
        close=QtWidgets.QPushButton('关闭'); close.setObjectName('iiSecondaryBtn'); close.clicked.connect(self.close); bottom.addWidget(close); outer.addLayout(bottom)
        self.timer=QtCore.QTimer(self); self.timer.setSingleShot(True); self.timer.timeout.connect(self.refresh_preview)
        self.preset.currentIndexChanged.connect(self._preset_changed)
        self.units.currentIndexChanged.connect(self._units_changed)
        for spin in (self.width_spin,self.height_spin,self.dpi,self.font_scale,self.line_scale):
            spin.valueChanged.connect(self.schedule_preview)
        for control in (self.background,):control.currentIndexChanged.connect(self.schedule_preview)
        self.crop.toggled.connect(self.schedule_preview)
        self.auto_height.toggled.connect(lambda checked:(self.height_spin.setEnabled(not checked),self.schedule_preview()))
        self.set_theme(theme or graph.theme)
        self._control_style=install_control_style(self); self._fluent=install_fluent(self)
        self.refresh_preview()
        install_live_i18n(self, self.refresh_preview)

    def set_theme(self, theme):
        apply_dialog_theme(self, theme)
        self.theme=theme

    def _preset_changed(self,index):
        if not index:return
        self._updating=True
        self.units.setCurrentIndex(1); self.width_spin.setDecimals(1); self.height_spin.setDecimals(1)
        self.width_spin.setValue(88 if index==1 else 180); self.auto_height.setChecked(True)
        self._updating=False; self.schedule_preview()

    def _units_changed(self,index):
        if self._updating:return
        self._updating=True; factor=self.dpi.value()/25.4
        for spin in (self.width_spin,self.height_spin):
            value=spin.value()/factor if index else spin.value()*factor
            spin.setDecimals(1 if index else 0); spin.setValue(value)
        self._updating=False; self.schedule_preview()

    def options(self):
        factor=self.dpi.value()/25.4 if self.units.currentIndex() else 1
        return ExportOptions(round(self.width_spin.value()*factor),0 if self.auto_height.isChecked() else round(self.height_spin.value()*factor),
            self.dpi.value(),('white','transparent','current')[self.background.currentIndex()],
            self.font_scale.value()/100,self.line_scale.value()/100,self.crop.isChecked()).validated()

    def schedule_preview(self,*_):
        if not self._updating:self.timer.start(140)

    def refresh_preview(self):
        self.timer.stop()
        try:
            renderer=DiagramRenderer(self.snapshot,self.options())
            current_font=QtGui.QFont(renderer.owner.font())
            renderer.owner.setParent(self);renderer.owner.setFont(current_font)
            image=renderer.preview()
        except Exception as error:
            self._renderer=None; self.export_button.setEnabled(False); self.copy_button.setEnabled(False); self.message.setText(str(error)); return
        old=self._renderer; self._renderer=renderer
        if old is not None:old.owner.deleteLater()
        self.preview_widget.image=image; self.preview_widget.update(); self.export_button.setEnabled(True); self.copy_button.setEnabled(True)
        size=renderer.pixel_size
        self.message.setText('{} × {} px · {:.1f} × {:.1f} mm · {} 条接触'.format(size.width(),size.height(),
            size.width()*25.4/self.dpi.value(),size.height()*25.4/self.dpi.value(),len(self.snapshot.indices)))

    def copy_image(self):
        self.refresh_preview()
        if self._renderer is None:
            return False
        try:
            image=self._renderer.image()
            clipboard=QtWidgets.QApplication.clipboard()
            if clipboard is None:
                return False
            clipboard.setImage(image)
            self.message.setText('已复制高清图到剪贴板 · {} × {} px'.format(image.width(), image.height()))
            return True
        except Exception as error:
            self.message.setText('复制失败 · '+str(error))
            return False

    def export(self,path):
        # Pending control edits are rendered synchronously before saving.
        self.refresh_preview()
        if self._renderer is None:raise ValueError(self.message.text())
        return self._renderer.export(path)

    def save_dialog(self):
        path,selected=QtWidgets.QFileDialog.getSaveFileName(
            self,tr('导出二维图'),self._stem+'.png',
            tr('PNG 图片 (*.png);;SVG 矢量图 (*.svg);;PDF 矢量图 (*.pdf)'))
        if not path:return
        if not Path(path).suffix:
            low=selected.lower()
            path+='.pdf' if 'pdf' in low else ('.svg' if 'svg' in low else '.png')
        try:
            self.export(path); self.message.setText('已导出 · '+Path(path).name)
        except Exception as error:self.message.setText('导出失败 · '+str(error))

    def closeEvent(self,event):
        self.timer.stop(); super().closeEvent(event)
