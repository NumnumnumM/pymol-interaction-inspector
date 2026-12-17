"""Native Qt report figures for detached, already calculated ensemble results.

There are no molecular API calls in this module. Pixel summaries are only a
display operation: the original states and values remain in ``model`` and the
existing full CSV/JSON exports are unaffected. Vector exports use Qt's native
SVG/PDF paint devices and need no additional Python plotting dependency.
"""
from bisect import bisect_left
from importlib import import_module
from math import ceil, isfinite, log10
from pathlib import Path

from .i18n import language_bus, tr
from .qt_compat import QtCore, QtGui, QtWidgets
from .ensemble_chart_data import contact_metrics


QT = QtCore.Qt
TYPE_NAMES = {'hbond': '氢键', 'hydrophobic': '疏水', 'salt_bridge': '盐桥',
              'pi_stacking': 'π–π', 'cation_pi': '阳离子–π', 'water_bridge': '水桥',
              'halogen_bond': '卤键', 'metal_coordination': '金属配位'}
LIGHT_COLORS = {'hbond': '#0e8599', 'hydrophobic': '#c2710c', 'salt_bridge': '#8648a8',
                'pi_stacking': '#2f65b5', 'cation_pi': '#c0446b', 'water_bridge': '#1d8f7a',
                'halogen_bond': '#c84b2c', 'metal_coordination': '#5c8a1f'}
DARK_COLORS = {'hbond': '#4dc9db', 'hydrophobic': '#f0b14b', 'salt_bridge': '#c596dc',
               'pi_stacking': '#7aaef0', 'cation_pi': '#eb92ae', 'water_bridge': '#6cd4b8',
               'halogen_bond': '#f27c5e', 'metal_coordination': '#a6d65c'}
PANELS = ('counts', 'ranking', 'timeline')


def _font(pixels=12, weight=QtGui.QFont.Normal):
    font = QtGui.QFont('Microsoft YaHei UI')
    font.setPixelSize(max(8, int(round(pixels))))
    font.setWeight(weight)
    return font


def _number(value):
    if abs(value) >= 1000 and float(value).is_integer():
        return '{:,}'.format(int(value))
    return '{:.5g}'.format(value)


def _nice_max(value):
    if value <= 0:
        return 1
    unit = 10 ** max(0, int(log10(value)))
    ceiling = max(1, ceil(value / unit) * unit)
    return ceiling+1 if ceiling > 1 and ceiling % 2 else ceiling


def _bins(x, values, columns):
    """Summarize proportional x buckets without treating NA as zero.

    Each tuple is (first index, last index, mean, min, max, NA count,
    valid count, positive count). A missing-only bucket has None statistics.
    Groups of states are never manufactured in gaps of an irregular axis.
    """
    columns = max(1, int(columns))
    if not x:
        return ()
    span = x[-1] - x[0]
    normal_gap = min((b-a for a, b in zip(x, x[1:])), default=1.)
    groups = []
    current, start, last = None, 0, 0
    total = valid = missing = positive = 0
    low = high = None
    for i, (xx, value) in enumerate(zip(x, values)):
        key = min(columns-1, int((xx-x[0])*columns/span)) if span else 0
        if current is not None and (key != current or xx-x[last] > normal_gap*(1+1e-9)):
            groups.append((start, last, total/valid if valid else None,
                           low, high, missing, valid, positive))
            total = valid = missing = positive = 0
            low = high = None
            start = i
        current, last = key, i
        if value is None:
            missing += 1
        else:
            valid += 1
            total += value
            positive += bool(value)
            low = value if low is None else min(low, value)
            high = value if high is None else max(high, value)
    groups.append((start, last, total/valid if valid else None,
                   low, high, missing, valid, positive))
    return tuple(groups)


class EnsembleReportCanvas(QtWidgets.QWidget):
    """A report preview and renderer for immutable ensemble chart data.

    ``contact_requested`` carries a timeline row index and an exact state index,
    only when a displayed present interval contains a real occurrence.
    ``row_selected`` carries the clicked contact row index in the current view.
    ``frame_double_clicked`` carries the nearest state index clicked on the curve.
    """
    contact_requested = QtCore.Signal(int, int)
    row_selected = QtCore.Signal(int)
    frame_double_clicked = QtCore.Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.model = None
        self.panels = PANELS
        self.background = 'light'
        self.show_total = False
        self.unified_lower = True
        self._host_colors = None
        self.dpi = 300
        self._cache = {}
        self._hit_rows = []
        self._row_rects = []
        self._counts_plot_rect = None
        self._last_layout = None
        self._selected_row = 0
        self._hover_row = None
        self._hover_state_idx = None
        self._base_pixmap = None
        self._base_key = None
        self._counts_overlay_ctx = None
        self._last_hover_sig = None
        self._x_step = self._state_step = 1.
        self._count_ymax = 1
        self._total_ymax = 1
        self.setMinimumSize(560, 540)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self.setMouseTracking(True)
        self.setAccessibleName('接触变化汇报图')
        import weakref
        canvas_ref = weakref.ref(self)
        def _invalidate_lang(_lang):
            c = canvas_ref()
            if c is not None:
                c._base_pixmap = None
                c.update()
        self._lang_invalidator = _invalidate_lang
        language_bus().changed.connect(_invalidate_lang, owner=self)

    def sizeHint(self):
        return QtCore.QSize(960, self._preferred_height(960))

    def _is_unified(self):
        return bool(self.unified_lower and 'ranking' in self.panels and 'timeline' in self.panels)

    def _preferred_height(self, width):
        if not self.model:
            return 680
        if 'ranking' not in self.panels and 'timeline' not in self.panels:
            return 540
        title_extra = max(0, self._title_height(width-56)-27)
        if self._is_unified():
            entries = self.model.get('timeline', ())
            rows_height = sum(self._unified_row_height(entry, width) for entry in entries)
            rows_height += 68 if entries else 60
            return (max(680, 440+rows_height) if 'counts' in self.panels
                    else max(540, 220+rows_height)) + title_extra
        lower = [name for name in ('ranking', 'timeline') if name in self.panels]
        label_width = (width-84)/2 if len(lower) == 2 else width-56
        rows_height = max((sum(self._entry_height(None, entry, label_width)
                               for entry in self.model.get(name, ())) for name in lower), default=0)
        return (max(680, 540+rows_height) if 'counts' in self.panels
                else max(540, 300+rows_height)) + title_extra

    def _title_height(self, width):
        title = self.model.get('title') or '接触变化' if self.model else '接触变化'
        bounds = QtGui.QFontMetrics(_font(16, QtGui.QFont.DemiBold)).boundingRect(
            QtCore.QRect(0, 0, max(100, int(width)), 10000), int(QT.TextWordWrap), title)
        return max(26, bounds.height())

    def set_selected_row(self, row_index):
        if row_index is None:
            new_row = None
        else:
            count = len(self.model.get('timeline', ())) if self.model else 0
            new_row = row_index if 0 <= row_index < count else (0 if count else None)
        if new_row != self._selected_row:
            self._selected_row = new_row
            self._base_pixmap = None
            self.update()

    def set_data(self, model):
        if model is self.model:
            return
        if model is not None:
            states, x = model.get('states', ()), model.get('x', ())
            if len(states) != len(x):
                raise ValueError('图表的横轴与构象数量不一致。')
            if any(not isfinite(float(v)) for v in x):
                raise ValueError('图表横轴包含非有限值。')
            if any(a >= b for a, b in zip(x, x[1:])):
                raise ValueError('图表横轴必须严格递增。')
            for series in model.get('counts', ()):
                if len(series['values']) != len(x):
                    raise ValueError('接触数量曲线与构象数量不一致。')
            for row in model.get('timeline', ()):
                if len(self._state_values(row)) != len(x):
                    raise ValueError('接触出现分布与构象数量不一致。')
        previous = self.model
        same_x = bool(previous is not None and model is not None and previous['x'] is model['x'])
        same_counts = bool(same_x and previous['counts'] is model['counts'])
        self.model = model
        if model:
            if not same_x:
                self._x_step = min((b-a for a, b in zip(model['x'], model['x'][1:])), default=1.)
            if previous is None or previous['states'] is not model['states']:
                self._state_step = min((b-a for a, b in zip(model['states'], model['states'][1:])), default=1)
            if not same_counts:
                self._count_ymax = _nice_max(max((v for series in model.get('counts', ())
                                                 for v in series['values'] if v is not None), default=0))
                totals = self._total_values(model)
                self._total_ymax = _nice_max(max((v for v in totals if v is not None), default=0))
            entries_count = len(model.get('timeline', ()))
            if self._selected_row is None or not (0 <= self._selected_row < entries_count):
                self._selected_row = 0 if entries_count else None
        else:
            self._selected_row = None
        if not same_counts:
            self._cache.clear()
        else:
            # Top-N changes affect the lower panels, not the already sampled
            # all-group count curves. Keep their cache across view projections.
            self._cache = {key: value for key, value in self._cache.items()
                           if key[0][0] == 'count'}
        self._hit_rows = []
        self._row_rects = []
        self._counts_plot_rect = None
        self._counts_overlay_ctx = None
        self._base_pixmap = None
        self._hover_state_idx = None
        self._hover_row = None
        self._last_hover_sig = None
        self.setMinimumHeight(self._preferred_height(max(720, self.width())))
        self.updateGeometry()
        self.update()

    @staticmethod
    def _total_values(model):
        totals = model.get('total_counts')
        if totals is not None and len(totals) == len(model.get('x', ())):
            return totals
        series = model.get('counts', ())
        valid = model.get('valid_mask')
        if not series or not valid:
            return ()
        return tuple(None if not available else sum(s['values'][i] for s in series)
                     for i, available in enumerate(valid))

    def set_options(self, panels=PANELS, background='light', dpi=300, *,
                    show_total=None, unified_lower=None):
        panels = tuple(name for name in PANELS if name in panels)
        if background not in ('light', 'dark', 'host'):
            raise ValueError('画布背景须为 host、light 或 dark。')
        if not isinstance(dpi, (int, float)) or not isfinite(dpi) or not 72 <= dpi <= 600:
            raise ValueError('图表分辨率须在 72–600 dpi 之间。')
        new_total = self.show_total if show_total is None else bool(show_total)
        new_unified = self.unified_lower if unified_lower is None else bool(unified_lower)
        if (self.panels, self.background, self.dpi, self.show_total, self.unified_lower) == (
                panels, background, int(dpi), new_total, new_unified):
            return
        self.panels = panels
        self.background = background
        self.dpi = int(dpi)
        self.show_total = new_total
        self.unified_lower = new_unified
        self._base_pixmap = None
        self.setMinimumHeight(self._preferred_height(max(720, self.width())))
        self.updateGeometry()
        self.update()

    @staticmethod
    def _state_values(row):
        return row.get('state_values', row.get('row', {}).get('state_values', ()))

    def _palette(self):
        if self.background == 'host':
            if self._host_colors is not None:
                return self._host_colors
            palette = self.palette()
            base, text = palette.window().color(), palette.windowText().color()
            dark = text.lightness() > base.lightness()
            return dict(
                base=base.name(), text=text.name(), muted=text.name(),
                grid=palette.mid().color().name(),
                absent=palette.alternateBase().color().name(),
                surface=palette.alternateBase().color().name(),
                card_border=palette.mid().color().name(),
                accent='#60a5fa' if dark else '#2563eb',
                warn='#f59e0b' if dark else '#d97706',
                total_line='#e2e8f0' if dark else '#334155',
                na=text.name(),
                dark=dark,
                colors=DARK_COLORS if dark else LIGHT_COLORS,
            )
        if self.background == 'dark':
            return dict(
                base='#333333', text='#f2f2f2', muted='#aeb6c2',
                grid='#4d525a', absent='#41454d',
                surface='#2b2e33', card_border='#454a52',
                accent='#60a5fa', warn='#f59e0b', total_line='#e2e8f0',
                na='#9ca3af', dark=True, colors=DARK_COLORS,
            )
        return dict(
            base='#ffffff', text='#1f2937', muted='#64748b',
            grid='#e2e8f0', absent='#eef2f6',
            surface='#f8fafc', card_border='#e2e8f0',
            accent='#2563eb', warn='#d97706', total_line='#334155',
            na='#94a3b8', dark=False, colors=LIGHT_COLORS,
        )

    def set_theme(self, theme):
        """Follow only the owning PyMOL panel; never change QApplication."""
        values = theme.values
        dark = QtGui.QColor(values['text']).lightness() > QtGui.QColor(values['base']).lightness()
        self._host_colors = dict(
            base=values['base'], text=values['text'], muted=values['muted'],
            grid=values['border'], absent=values['raised'],
            surface=values['surface'], card_border=values['border'],
            accent=values['accent'], warn=values.get('warn', '#f59e0b' if dark else '#d97706'),
            total_line='#e2e8f0' if dark else '#334155',
            na=values['muted'], dark=dark,
            colors=DARK_COLORS if dark else LIGHT_COLORS,
        )
        self.setPalette(theme.palette(self.palette()))
        self._base_pixmap = None
        if self.background == 'host':
            self.update()

    @staticmethod
    def _text(painter, rect, text, color, font=None, flags=QT.AlignLeft | QT.AlignVCenter):
        painter.setPen(QtGui.QColor(color))
        painter.setFont(font or _font())
        painter.drawText(QtCore.QRectF(rect), flags, tr(str(text)))

    @staticmethod
    def _pill(painter, x, y, text, fg_color, bg_color, border_color=None, font=None, height=17):
        font = font or _font(10, QtGui.QFont.DemiBold)
        rendered = tr(str(text))
        metrics = QtGui.QFontMetrics(font)
        width = metrics.horizontalAdvance(rendered) + 12
        rect = QtCore.QRectF(x, y, width, height)
        painter.save()
        if border_color:
            painter.setPen(QtGui.QPen(QtGui.QColor(border_color), 0.9))
        else:
            painter.setPen(QT.NoPen)
        painter.setBrush(QtGui.QColor(bg_color))
        painter.drawRoundedRect(rect, 4.0, 4.0)
        painter.setPen(QtGui.QColor(fg_color))
        painter.setFont(font)
        painter.drawText(rect, QT.AlignCenter, rendered)
        painter.restore()
        return width

    def _axis(self, painter, plot, ymax, palette, *, xlabel=True):
        painter.setFont(_font(11))
        steps = (0, 1) if ymax == 1 else (0, ymax/2, ymax)
        for value in steps:
            y = plot.bottom() - value/max(1, ymax)*plot.height()
            grid_pen = QtGui.QPen(QtGui.QColor(palette['grid']), 1.0 if value == 0 else .75)
            if value > 0:
                grid_pen.setStyle(QT.DashLine)
            painter.setPen(grid_pen)
            painter.drawLine(QtCore.QPointF(plot.left(), y), QtCore.QPointF(plot.right(), y))
            self._text(painter, QtCore.QRectF(plot.left()-44, y-9, 36, 18),
                       _number(value), palette['muted'], _font(11), flags=QT.AlignRight | QT.AlignVCenter)
        if xlabel:
            self._x_axis(painter, plot, palette)

    def _x_axis(self, painter, plot, palette):
        x = self.model['x']
        if not x:
            return
        ticks = (0, .5, 1) if plot.width() < 360 else (0, .25, .5, .75, 1)
        if len(x) == 1:
            ticks = (.5,)
        seen = set()
        for frac in ticks:
            value = x[0] + (x[-1]-x[0])*frac
            if self.model['axis_label'] == '构象编号':
                position = min(len(x)-1, bisect_left(x, value))
                if position and abs(x[position-1]-value) < abs(x[position]-value):
                    position -= 1
                value = x[position]
                frac = self._fraction(value)
            if value in seen:
                continue
            seen.add(value)
            xx = plot.left() + plot.width()*frac
            # Small tick mark
            painter.setPen(QtGui.QPen(QtGui.QColor(palette['grid']), 1.0))
            painter.drawLine(QtCore.QPointF(xx, plot.bottom()), QtCore.QPointF(xx, plot.bottom()+4))
            alignment = QT.AlignHCenter
            if frac <= .001:
                alignment = QT.AlignLeft
                rect = QtCore.QRectF(xx, plot.bottom()+6, 86, 18)
            elif frac >= .999:
                alignment = QT.AlignRight
                rect = QtCore.QRectF(xx-86, plot.bottom()+6, 86, 18)
            else:
                rect = QtCore.QRectF(xx-43, plot.bottom()+6, 86, 18)
            self._text(painter, rect, _number(value), palette['muted'], _font(11),
                       flags=alignment | QT.AlignVCenter)
        self._text(painter, QtCore.QRectF(plot.left(), plot.bottom()+24, plot.width(), 17),
                   self.model['axis_label'], palette['muted'], _font(11),
                   flags=QT.AlignRight | QT.AlignVCenter)

    def _fraction(self, value):
        x = self.model['x']
        return (value-x[0])/(x[-1]-x[0]) if len(x) > 1 and x[-1] != x[0] else .5

    def _summary(self, values, columns, identity):
        key = (identity, int(columns))
        if key not in self._cache:
            if len(self._cache) > 64:
                self._cache.clear()
            self._cache[key] = _bins(self.model['x'], values, columns)
        return self._cache[key]

    def _legend(self, painter, rect, palette, series, include_total=False):
        x, y = rect.left(), rect.top()
        font = _font(11.5)
        metrics = QtGui.QFontMetrics(font)
        painter.setFont(font)
        items = list(series)
        if include_total:
            items.append(dict(type='__total__', status='total', label='总接触'))
        for entry in items:
            if entry['type'] == '__total__':
                label = '总接触'
                color_hex = palette['total_line']
                dashed = True
                pen_width = 1.9
            else:
                label = TYPE_NAMES.get(entry['type'], entry['type'])
                if entry['status'] == 'candidate':
                    label += '（候选）'
                color_hex = palette['colors'].get(entry['type'], palette['muted'])
                dashed = entry['status'] == 'candidate'
                pen_width = 2.4
            width = metrics.horizontalAdvance(tr(label)) + 40
            if x + width > rect.right() and x > rect.left():
                x, y = rect.left(), y + 20
            pen = QtGui.QPen(QtGui.QColor(color_hex), pen_width)
            pen.setCapStyle(QT.RoundCap)
            if dashed:
                pen.setStyle(QT.DashLine)
            painter.setPen(pen)
            painter.drawLine(QtCore.QPointF(x, y+9), QtCore.QPointF(x+16, y+9))
            self._text(painter, QtCore.QRectF(x+21, y, width-21, 18), label, palette['muted'], font)
            x += width
        return y + 20

    def _draw_series_curve(self, painter, plot, bins, ymax, color, *, dashed=False,
                           fill_area=False, line_width=2.1, draw_markers=False, palette=None):
        path = QtGui.QPainterPath()
        area_paths = []
        current_area = None
        last_pt = None
        connected = False
        previous_last = None
        marker_pts = []
        x_vals = self.model['x']
        states = self.model['states']

        def close_area():
            nonlocal current_area, last_pt
            if current_area is not None and last_pt is not None:
                current_area.lineTo(last_pt.x(), plot.bottom())
                current_area.closeSubpath()
                area_paths.append(current_area)
            current_area = None

        for first, last, mean, low, high, missing, valid, _ in bins:
            if previous_last is not None and states[first]-states[previous_last] > self._state_step:
                connected = False
                close_area()
            xx = plot.left()+self._fraction((x_vals[first]+x_vals[last])/2)*plot.width()
            if mean is not None:
                low_y = plot.bottom()-low/ymax*plot.height()
                high_y = plot.bottom()-high/ymax*plot.height()
                if high != low:
                    faint = QtGui.QColor(color); faint.setAlpha(85)
                    painter.setPen(QtGui.QPen(faint, 1.0))
                    painter.drawLine(QtCore.QPointF(xx, low_y), QtCore.QPointF(xx, high_y))
                yy = plot.bottom()-mean/ymax*plot.height()
                pt = QtCore.QPointF(xx, yy)
                if connected and not missing:
                    path.lineTo(pt)
                    if fill_area and current_area is not None:
                        current_area.lineTo(pt)
                else:
                    close_area()
                    path.moveTo(pt)
                    if fill_area:
                        current_area = QtGui.QPainterPath()
                        current_area.moveTo(xx, plot.bottom())
                        current_area.lineTo(pt)
                last_pt = pt
                if draw_markers or (first == last and len(x_vals) == 1):
                    marker_pts.append(pt)
                connected = not missing
                if missing:
                    close_area()
            else:
                connected = False
                close_area()
            previous_last = last
        close_area()

        if fill_area and area_paths:
            grad = QtGui.QLinearGradient(0, plot.top(), 0, plot.bottom())
            top_c = QtGui.QColor(color); top_c.setAlpha(38 if not (palette and palette.get('dark')) else 48)
            bot_c = QtGui.QColor(color); bot_c.setAlpha(0)
            grad.setColorAt(0.0, top_c)
            grad.setColorAt(1.0, bot_c)
            painter.setPen(QT.NoPen)
            painter.setBrush(grad)
            for ap in area_paths:
                painter.drawPath(ap)

        pen = QtGui.QPen(color, line_width)
        pen.setCapStyle(QT.RoundCap)
        pen.setJoinStyle(QT.RoundJoin)
        if dashed:
            pen.setStyle(QT.DashLine)
        painter.setPen(pen)
        painter.setBrush(QT.NoBrush)
        painter.drawPath(path)

        if marker_pts:
            halo = QtGui.QColor(palette['base']) if palette else QtGui.QColor('#ffffff')
            for pt in marker_pts:
                painter.setPen(QtGui.QPen(halo, 1.5))
                painter.setBrush(color)
                painter.drawEllipse(pt, 2.9, 2.9)

    def _draw_na_bands(self, painter, plot, bins, palette):
        x_vals = self.model['x']
        warn_tint = QtGui.QColor(palette['warn']); warn_tint.setAlpha(28 if palette.get('dark') else 24)
        hatch = QtGui.QBrush(QtGui.QColor(palette['na']), QT.BDiagPattern)
        na_rects = []
        for first, last, _mean, _low, _high, missing, _valid, _ in bins:
            if not missing:
                continue
            left = self._fraction(x_vals[first])
            right = self._fraction(x_vals[last])
            if len(x_vals) == 1:
                left, right = 0., 1.
            else:
                if first > 0:
                    left = self._fraction(x_vals[first]-min(self._x_step, x_vals[first]-x_vals[first-1])/2)
                if last+1 < len(x_vals):
                    right = self._fraction(x_vals[last]+min(self._x_step, x_vals[last+1]-x_vals[last])/2)
            x0 = plot.left() + left * plot.width()
            w = max(2.0, (right - left) * plot.width())
            band = QtCore.QRectF(x0, plot.top(), w, plot.height())
            painter.fillRect(band, warn_tint)
            painter.fillRect(band, hatch)
            na_rects.append(band)
        # Tiny 'NA' badge on the first wide-enough band (or up to 3 bands)
        if na_rects and len(na_rects) <= 4:
            for band in na_rects:
                if band.width() >= 22:
                    self._text(painter, QtCore.QRectF(band.left(), plot.top()+3, band.width(), 14),
                               'NA', palette['warn'], _font(9.5, QtGui.QFont.DemiBold), flags=QT.AlignCenter)

    def _draw_crosshair(self, painter, plot, palette, series, ymax, draw_total):
        idx = self._hover_state_idx
        if idx is None or self.model is None or not (0 <= idx < len(self.model['x'])):
            return
        x_val = self.model['x'][idx]
        state = self.model['states'][idx]
        xx = plot.left() + self._fraction(x_val) * plot.width()
        painter.save()
        guide_pen = QtGui.QPen(QtGui.QColor(palette['accent']), 1.1)
        guide_pen.setStyle(QT.DashLine)
        painter.setPen(guide_pen)
        painter.drawLine(QtCore.QPointF(xx, plot.top()), QtCore.QPointF(xx, plot.bottom()))

        valid = self.model['valid_mask'][idx]
        lines = []
        if self.model.get('axis_label') == '时间 / ns':
            header = '{} ns · 构象 #{}'.format(_number(x_val), state)
        else:
            header = '构象 #{}'.format(state)
        if not valid:
            lines.append((palette['warn'], 'NA · 不可用构象'))
        else:
            for entry in series:
                val = entry['values'][idx]
                if val is None:
                    continue
                yy = plot.bottom() - val / ymax * plot.height()
                c = QtGui.QColor(palette['colors'].get(entry['type'], palette['muted']))
                painter.setPen(QtGui.QPen(QtGui.QColor(palette['base']), 1.8))
                painter.setBrush(c)
                painter.drawEllipse(QtCore.QPointF(xx, yy), 4.0, 4.0)
                lbl = TYPE_NAMES.get(entry['type'], entry['type'])
                if entry['status'] == 'candidate':
                    lbl += '(候)'
                lines.append((c.name(), '{}：{}'.format(lbl, val)))
            if draw_total:
                totals = self._total_values(self.model)
                tval = totals[idx] if idx < len(totals) else None
                if tval is not None:
                    yy = plot.bottom() - tval / ymax * plot.height()
                    c = QtGui.QColor(palette['total_line'])
                    painter.setPen(QtGui.QPen(QtGui.QColor(palette['base']), 1.8))
                    painter.setBrush(c)
                    painter.drawEllipse(QtCore.QPointF(xx, yy), 3.6, 3.6)
                    lines.append((palette['text'], '总计：{}'.format(tval)))

        # Floating readout card
        font_h = _font(11, QtGui.QFont.DemiBold)
        font_b = _font(11)
        mh = QtGui.QFontMetrics(font_h)
        mb = QtGui.QFontMetrics(font_b)
        card_w = max(mh.horizontalAdvance(header) + 18,
                     max((mb.horizontalAdvance(text) + 28 for _, text in lines), default=90))
        card_h = 26 + len(lines) * 16 + 6
        card_x = xx + 10 if xx + 10 + card_w <= plot.right() else max(plot.left() + 4, xx - 10 - card_w)
        card_y = plot.top() + 6
        box = QtCore.QRectF(card_x, card_y, card_w, card_h)
        bg = QtGui.QColor(palette['surface'])
        bg.setAlpha(242)
        painter.setPen(QtGui.QPen(QtGui.QColor(palette['card_border']), 1.0))
        painter.setBrush(bg)
        painter.drawRoundedRect(box, 6.0, 6.0)
        self._text(painter, QtCore.QRectF(box.left()+9, box.top()+5, box.width()-16, 17),
                   header, palette['text'], font_h)
        row_y = box.top() + 24
        for dot_color, text in lines:
            painter.setPen(QT.NoPen)
            painter.setBrush(QtGui.QColor(dot_color))
            painter.drawEllipse(QtCore.QPointF(box.left()+13, row_y+7), 3.0, 3.0)
            self._text(painter, QtCore.QRectF(box.left()+21, row_y, box.width()-26, 15),
                       text, palette['muted'], font_b)
            row_y += 16
        painter.restore()

    def _counts(self, painter, rect, palette, sample_columns, collect_hits=False, draw_hover=True):
        self._text(painter, QtCore.QRectF(rect.left(), rect.top(), rect.width(), 22),
                   '接触组数量随构象变化', palette['text'], _font(13.5, QtGui.QFont.DemiBold))
        series = self.model.get('counts', ())
        draw_total = bool(self.show_total and len(series) >= 2 and self.model.get('valid_frames'))
        legend_end = self._legend(painter, QtCore.QRectF(rect.left(), rect.top()+25, rect.width(), 52),
                                  palette, series, include_total=draw_total)
        plot = QtCore.QRectF(rect.left()+46, legend_end+10, rect.width()-58,
                             max(48, rect.bottom()-legend_end-54))
        if collect_hits:
            self._counts_plot_rect = QtCore.QRectF(plot)
        # Subtle framed plot background
        painter.save()
        painter.setPen(QtGui.QPen(QtGui.QColor(palette['card_border']), 0.8))
        painter.setBrush(QtGui.QColor(palette['surface']))
        painter.drawRoundedRect(plot.adjusted(-1, -1, 1, 1), 4.0, 4.0)
        painter.restore()
        if not self.model.get('valid_frames'):
            painter.fillRect(plot, QtGui.QBrush(QtGui.QColor(palette['na']), QT.BDiagPattern))
            self._text(painter, plot.adjusted(12, 5, -12, -5), self._empty_message(),
                       palette['text'], flags=QT.AlignCenter)
            self._x_axis(painter, plot, palette)
            return
        ymax = self._total_ymax if (draw_total and self._total_ymax) else self._count_ymax
        self._axis(painter, plot, ymax, palette)
        if not series:
            self._text(painter, plot.adjusted(12, 5, -12, -5), self._empty_message(),
                       palette['muted'], flags=QT.AlignCenter)
        if not self.model['x']:
            return
        columns = min(max(1, int(sample_columns)), max(1, len(self.model['x'])))
        draw_markers = len(self.model['x']) <= 40
        fill_area = len(series) <= 4
        painter.save()
        painter.setClipRect(plot.adjusted(-2, -3, 2, 3))
        # Draw NA shading bands once using the first series (same valid_mask across all series)
        if series:
            first_bins = self._summary(series[0]['values'], columns, ('count', 0))
            self._draw_na_bands(painter, plot, first_bins, palette)
        if draw_total:
            total_vals = self._total_values(self.model)
            total_bins = self._summary(total_vals, columns, ('count', '__total__'))
            self._draw_series_curve(
                painter, plot, total_bins, ymax, QtGui.QColor(palette['total_line']),
                dashed=True, fill_area=False, line_width=1.75, draw_markers=False, palette=palette)
        for index, entry in enumerate(series):
            values = entry['values']
            bins = self._summary(values, columns, ('count', index))
            color = QtGui.QColor(palette['colors'].get(entry['type'], palette['muted']))
            self._draw_series_curve(
                painter, plot, bins, ymax, color,
                dashed=(entry['status'] == 'candidate'),
                fill_area=(fill_area and entry['status'] == 'matched'),
                line_width=2.2, draw_markers=draw_markers, palette=palette)
        painter.restore()
        if collect_hits:
            self._counts_overlay_ctx = (plot, series, ymax, draw_total)
            if draw_hover:
                self._draw_crosshair(painter, plot, palette, series, ymax, draw_total)

    def _entry_height(self, painter, entry, width):
        metrics = QtGui.QFontMetrics(_font(12))
        bounds = metrics.boundingRect(QtCore.QRect(0, 0, max(40, int(width)), 300),
                                      int(QT.TextWordWrap), entry['label'])
        return max(34, bounds.height()+20)

    def _unified_row_height(self, entry, width):
        return 44

    def _empty_message(self):
        return ('没有有效构象；接触统计为 NA。' if not self.model.get('valid_frames')
                else '当前筛选范围无接触。')

    @staticmethod
    def _draw_bar_fill(painter, rect, color, candidate, radius=3.5):
        if rect.width() <= 0:
            return
        r = min(radius, rect.width() / 2.0, rect.height() / 2.0)
        if candidate:
            soft = QtGui.QColor(color); soft.setAlpha(65)
            painter.setBrush(soft)
            painter.setPen(QtGui.QPen(color, 1.25))
            painter.drawRoundedRect(rect.adjusted(0.6, 0.6, -0.6, -0.6), r, r)
        else:
            painter.setPen(QT.NoPen)
            painter.setBrush(color)
            painter.drawRoundedRect(rect, r, r)

    def _draw_strip(self, painter, strip, entry, row_index, columns, palette, collect_hits):
        # Fill with exact canvas base so irregular unobserved gaps stay blank.
        painter.fillRect(strip, QtGui.QColor(palette['base']))
        values = self._state_values(entry)
        bins = self._summary(values, columns, ('timeline', row_index))
        color = QtGui.QColor(palette['colors'].get(entry['type'], palette['muted']))
        x = self.model['x']
        candidate = (entry['status'] == 'candidate')
        for first, last, _mean, _low, _high, missing, valid, present in bins:
            left = self._fraction(x[first])
            right = self._fraction(x[last])
            if len(x) == 1:
                left, right = 0., 1.
            else:
                if first > 0:
                    left = self._fraction(x[first]-min(self._x_step, x[first]-x[first-1])/2)
                if last+1 < len(x):
                    right = self._fraction(x[last]+min(self._x_step, x[last+1]-x[last])/2)
            cell = QtCore.QRectF(strip.left()+left*strip.width(), strip.top(),
                                 max(.5, (right-left)*strip.width()), strip.height())
            painter.fillRect(cell, QtGui.QColor(palette['absent']))
            if present:
                fill = QtGui.QColor(color)
                alpha = round(60 + 195 * present / valid)
                if candidate:
                    fill.setAlpha(round(alpha * 0.42))
                    painter.fillRect(cell, fill)
                    border = QtGui.QColor(color); border.setAlpha(min(255, alpha))
                    painter.setPen(QtGui.QPen(border, 1.0))
                    painter.setBrush(QT.NoBrush)
                    painter.drawRect(cell.adjusted(0.5, 0.5, -0.5, -0.5))
                else:
                    fill.setAlpha(alpha)
                    painter.fillRect(cell, fill)
            if missing:
                painter.fillRect(cell, QtGui.QBrush(QtGui.QColor(palette['na']), QT.BDiagPattern))
        if collect_hits:
            self._hit_rows.append((strip, row_index, bins))
        return bins

    def _unified_lower(self, painter, rect, palette, sample_columns, collect_hits, draw_hover=True):
        # Section header + column headers
        self._text(painter, QtCore.QRectF(rect.left(), rect.top(), rect.width(), 22),
                   '高频接触 · 出现分布与统计（单击查看距离演变，双击分布区间三维定位）',
                   palette['text'], _font(13.5, QtGui.QFont.DemiBold))
        entries = self.model.get('timeline', ())
        y = rect.top() + 28
        if not entries:
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), 45),
                       self._empty_message(), palette['muted'])
            return None

        # Adaptive 3-column layout: [Label ~31%] [Barcode Strip ~47%] [Freq + Median ~22%]
        total_w = rect.width()
        label_w = max(195.0, min(275.0, total_w * 0.32))
        metric_w = max(145.0, min(185.0, total_w * 0.22))
        gap = 14.0
        strip_x = rect.left() + label_w + gap
        strip_w = max(120.0, total_w - label_w - metric_w - gap * 2)
        metric_x = strip_x + strip_w + gap

        # Column headers
        hdr_font = _font(10.5, QtGui.QFont.DemiBold)
        self._text(painter, QtCore.QRectF(rect.left()+8, y, label_w-8, 18), '残基对 · 类型 / 证据', palette['muted'], hdr_font)
        self._text(painter, QtCore.QRectF(strip_x, y, strip_w, 18), '构象出现分布', palette['muted'], hdr_font)
        self._text(painter, QtCore.QRectF(metric_x, y, metric_w-6, 18), '出现率 / 中位距离', palette['muted'], hdr_font,
                   flags=QT.AlignRight | QT.AlignVCenter)
        y += 22
        painter.setPen(QtGui.QPen(QtGui.QColor(palette['card_border']), 0.8))
        painter.drawLine(QtCore.QPointF(rect.left(), y-2), QtCore.QPointF(rect.right(), y-2))

        timeline_columns = min(max(1, int(sample_columns)), max(1, int(strip_w)), max(1, len(self.model['x'])))
        pair_font = _font(11.5, QtGui.QFont.DemiBold)
        sub_font = _font(10.0, QtGui.QFont.DemiBold)
        meta_font = _font(10.0)
        freq_font = _font(11.5, QtGui.QFont.DemiBold)

        for row_index, entry in enumerate(entries):
            row_h = self._unified_row_height(entry, rect.width())
            row_rect = QtCore.QRectF(rect.left(), y, rect.width(), row_h - 4)
            selected = collect_hits and (self._selected_row == row_index)
            hovered = collect_hits and draw_hover and (self._hover_row == row_index)
            if selected or hovered:
                painter.save()
                bg = QtGui.QColor(palette['surface'])
                if selected:
                    painter.setPen(QtGui.QPen(QtGui.QColor(palette['accent']), 1.1))
                else:
                    painter.setPen(QtGui.QPen(QtGui.QColor(palette['card_border']), 0.8))
                painter.setBrush(bg)
                painter.drawRoundedRect(row_rect, 6.0, 6.0)
                if selected:
                    painter.setPen(QT.NoPen)
                    painter.setBrush(QtGui.QColor(palette['accent']))
                    painter.drawRoundedRect(QtCore.QRectF(row_rect.left()+1, row_rect.top()+5, 3.0, row_rect.height()-10), 1.5, 1.5)
                painter.restore()
            elif row_index < len(entries) - 1:
                painter.setPen(QtGui.QPen(QtGui.QColor(palette['card_border']), 0.5))
                painter.drawLine(QtCore.QPointF(rect.left()+6, y+row_h-2), QtCore.QPointF(rect.right()-6, y+row_h-2))

            # Col 1: Residue pair + colored type pill + evidence pill
            color_hex = palette['colors'].get(entry['type'], palette['muted'])
            color = QtGui.QColor(color_hex)
            pair_text = QtGui.QFontMetrics(pair_font).elidedText(entry['pair_label'], QT.ElideMiddle, int(label_w - 14))
            self._text(painter, QtCore.QRectF(rect.left()+9, y+2, label_w-12, 18),
                       pair_text, palette['text'], pair_font)
            pill_bg = QtGui.QColor(color); pill_bg.setAlpha(36 if palette.get('dark') else 26)
            pill_border = QtGui.QColor(color); pill_border.setAlpha(120 if palette.get('dark') else 95)
            pw = self._pill(painter, rect.left()+9, y+21, TYPE_NAMES.get(entry['type'], entry['type']),
                            color_hex, pill_bg, pill_border, sub_font, height=16)
            ev_text = '候选' if entry['status'] == 'candidate' else '符合判据'
            ev_fg = palette['warn'] if entry['status'] == 'candidate' else palette['muted']
            ev_bg = QtGui.QColor(palette['warn'] if entry['status'] == 'candidate' else palette['absent'])
            if entry['status'] == 'candidate':
                ev_bg.setAlpha(36 if palette.get('dark') else 28)
            pw2 = self._pill(painter, rect.left()+9+pw+5, y+21, ev_text, ev_fg, ev_bg, None, sub_font, height=16)
            raw_row = entry.get('row') or {}
            metrics_data = contact_metrics(raw_row) if raw_row else None
            if metrics_data and metrics_data['max_run_fraction'] is not None and label_w - (pw + pw2 + 24) >= 58:
                run_txt = '连续 {:.0%}'.format(metrics_data['max_run_fraction'])
                self._text(painter, QtCore.QRectF(rect.left()+9+pw+pw2+11, y+21, label_w-(pw+pw2+22), 16),
                           run_txt, palette['muted'], meta_font)

            # Col 2: Timeline barcode strip (preserves exact _hit_rows & blank irregular gaps)
            strip = QtCore.QRectF(strip_x, y + (row_h - 4 - 12) / 2.0, strip_w, 12.0)
            self._draw_strip(painter, strip, entry, row_index, timeline_columns, palette, collect_hits)

            # Col 3: Frequency progress bar + percentage + median distance
            bar_w = max(36.0, metric_w - 64.0)
            track = QtCore.QRectF(metric_x, y + 7.5, bar_w, 7.0)
            painter.setPen(QT.NoPen)
            painter.setBrush(QtGui.QColor(palette['absent']))
            painter.drawRoundedRect(track, 3.5, 3.5)
            bar = QtCore.QRectF(track)
            bar.setWidth(track.width() * max(0.0, min(1.0, entry['frequency'])))
            self._draw_bar_fill(painter, bar, color, entry['status'] == 'candidate', radius=3.5)
            self._text(painter, QtCore.QRectF(track.right()+4, y+2, 54, 18),
                       '{:.1%}'.format(entry['frequency']), palette['text'], freq_font,
                       flags=QT.AlignRight | QT.AlignVCenter)
            median = raw_row.get('median')
            if median is not None:
                min_d = raw_row.get('minimum')
                dist_txt = ('中位 {:.2f} Å · 最小 {:.2f}'.format(median, min_d)
                            if min_d is not None and metric_w >= 160
                            else '中位 {:.2f} Å'.format(median))
                self._text(painter, QtCore.QRectF(metric_x, y+21, metric_w-4, 16),
                           dist_txt, palette['muted'], meta_font, flags=QT.AlignRight | QT.AlignVCenter)

            if collect_hits:
                self._row_rects.append((row_rect, row_index))
            y += row_h

        axis = QtCore.QRectF(strip_x, y + 2, strip_w, 0)
        self._x_axis(painter, axis, palette)
        return timeline_columns

    def _ranking(self, painter, rect, palette, collect_hits=False):
        self._text(painter, QtCore.QRectF(rect.left(), rect.top(), rect.width(), 24),
                   '高频接触 · 出现率 / %', palette['text'], _font(13.5, QtGui.QFont.DemiBold))
        y = rect.top()+32
        entries = self.model.get('ranking', ())
        if not entries:
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), 45), self._empty_message(), palette['muted'])
            return
        for row_index, entry in enumerate(entries):
            row_height = self._entry_height(painter, entry, rect.width())
            label_height = row_height-18
            row_rect = QtCore.QRectF(rect.left()-4, y-2, rect.width()+8, row_height-2)
            if collect_hits and self._selected_row == row_index:
                painter.save()
                painter.setPen(QtGui.QPen(QtGui.QColor(palette['accent']), 1.0))
                painter.setBrush(QtGui.QColor(palette['surface']))
                painter.drawRoundedRect(row_rect, 5.0, 5.0)
                painter.restore()
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), label_height),
                       entry['label'], palette['muted'], flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
            track = QtCore.QRectF(rect.left(), y+label_height+2, max(25, rect.width()-55), 7.0)
            painter.setPen(QT.NoPen)
            painter.setBrush(QtGui.QColor(palette['absent']))
            painter.drawRoundedRect(track, 3.5, 3.5)
            bar = QtCore.QRectF(track)
            bar.setWidth(track.width()*max(0, min(1, entry['frequency'])))
            color = QtGui.QColor(palette['colors'].get(entry['type'], palette['muted']))
            self._draw_bar_fill(painter, bar, color, entry['status'] == 'candidate', radius=3.5)
            self._text(painter, QtCore.QRectF(track.right()+4, y+label_height-3, 51, 18),
                       '{:.1%}'.format(entry['frequency']), palette['text'], _font(11.5, QtGui.QFont.DemiBold),
                       flags=QT.AlignRight | QT.AlignVCenter)
            if collect_hits:
                self._row_rects.append((row_rect, row_index))
            y += row_height

    def _timeline(self, painter, rect, palette, sample_columns, collect_hits):
        self._text(painter, QtCore.QRectF(rect.left(), rect.top(), rect.width(), 24),
                   '接触出现分布', palette['text'], _font(13.5, QtGui.QFont.DemiBold))
        y = rect.top()+32
        entries = self.model.get('timeline', ())
        if not entries:
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), 45), self._empty_message(), palette['muted'])
            return
        columns = min(max(1, int(sample_columns)), max(1, len(self.model['x'])))
        for row_index, entry in enumerate(entries):
            row_height = self._entry_height(painter, entry, rect.width())
            label_height = row_height-18
            row_rect = QtCore.QRectF(rect.left()-4, y-2, rect.width()+8, row_height-2)
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), label_height),
                       entry['label'], palette['muted'], flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
            strip = QtCore.QRectF(rect.left(), y+label_height+2, rect.width(), 10)
            self._draw_strip(painter, strip, entry, row_index, columns, palette, collect_hits)
            if collect_hits:
                self._row_rects.append((row_rect, row_index))
            y += row_height
        axis = QtCore.QRectF(rect.left(), y+3, rect.width(), 0)
        self._x_axis(painter, axis, palette)

    def paint_report(self, painter, target, *, sample_columns=None, collect_hits=False, draw_hover=True):
        """Paint into a Qt device. ``target`` coordinates are logical units."""
        target = QtCore.QRectF(target)
        if target.isEmpty():
            return
        palette = self._palette()
        painter.save()
        painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        painter.fillRect(target, QtGui.QColor(palette['base']))
        if collect_hits:
            self._hit_rows = []
            self._row_rects = []
            self._counts_plot_rect = None
            self._counts_overlay_ctx = None
        margin = 24
        inner = target.adjusted(margin, margin, -margin, -margin)
        if self.model is None:
            self._text(painter, inner, '完成构象统计后，在此查看接触变化与汇报图。', palette['muted'],
                       _font(14), flags=QT.AlignCenter | QT.TextWordWrap)
            painter.restore()
            return
        title = self.model.get('title') or '接触变化'
        title_height = self._title_height(inner.width())
        self._text(painter, QtCore.QRectF(inner.left(), inner.top(), inner.width(), title_height),
                   title, palette['text'], _font(16, QtGui.QFont.DemiBold),
                   flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
        invalid = self.model.get('invalid_frames', 0)
        na_part = '（含 {} NA）'.format(invalid) if invalid else ''
        metadata = '{} 有效帧 / {} 所选构象{} · {} 组筛选接触'.format(
            self.model.get('valid_frames', 0), self.model.get('total_frames', 0), na_part,
            self.model.get('displayed_groups', len(self.model.get('ranking', ()))))
        self._text(painter, QtCore.QRectF(inner.left(), inner.top()+title_height+3, inner.width(), 20),
                   metadata, palette['muted'], _font(11.5))
        content_top = inner.top()+title_height+34
        if not self.panels:
            self._text(painter, QtCore.QRectF(inner.left(), content_top, inner.width(), inner.height()-95),
                       '请选择至少一张图表。', palette['muted'], _font(14), flags=QT.AlignCenter)
            painter.restore()
            return
        foot_height = 72
        foot_top = inner.bottom()-foot_height
        columns = max(1, int(sample_columns or max(1, inner.width()-58)))
        lower = [p for p in ('ranking', 'timeline') if p in self.panels]
        if 'counts' in self.panels:
            count_height = min(230, max(185, (foot_top-content_top)*.44)) if lower else foot_top-content_top-14
            self._counts(painter, QtCore.QRectF(inner.left(), content_top, inner.width(), count_height),
                         palette, columns, collect_hits=collect_hits, draw_hover=draw_hover)
            content_top += count_height + 16
        lower_height = max(40, foot_top-content_top-6)
        timeline_columns = None
        if lower:
            if self._is_unified():
                timeline_columns = self._unified_lower(
                    painter, QtCore.QRectF(inner.left(), content_top, inner.width(), lower_height),
                    palette, columns, collect_hits, draw_hover=draw_hover)
            else:
                width = (inner.width()-28)/2 if len(lower) == 2 else inner.width()
                for i, name in enumerate(lower):
                    rect = QtCore.QRectF(inner.left()+i*(width+28), content_top, width, lower_height)
                    if name == 'ranking':
                        self._ranking(painter, rect, palette, collect_hits=collect_hits)
                    else:
                        timeline_columns = min(columns, max(1, int(width)))
                        self._timeline(painter, rect, palette, timeline_columns, collect_hits)
        painter.setPen(QtGui.QPen(QtGui.QColor(palette['grid']), .8))
        painter.drawLine(QtCore.QPointF(inner.left(), foot_top), QtCore.QPointF(inner.right(), foot_top))
        n = len(self.model['states'])
        binned = n > columns or (timeline_columns is not None and n > timeline_columns)
        if binned:
            parts = []
            if 'counts' in self.panels and self.model.get('counts'):
                curve_bins = len(self._summary(self.model['counts'][0]['values'], columns, ('count', 0)))
                parts.append('曲线 {} 区间（均值及范围）'.format(curve_bins))
            if timeline_columns is not None and self.model.get('timeline'):
                timeline_bins = len(self._summary(self._state_values(self.model['timeline'][0]), timeline_columns, ('timeline', 0)))
                parts.append('分布 {} 区间（有效帧出现比例）'.format(timeline_bins))
            bucket_note = '；'.join(parts)+'；完整逐帧数据保留。'
        else:
            bucket_note = '每个数据点对应一个已分析构象；未分析的构象不插值。'
        legend = '实线／实色：符合判据；虚线／空心框：候选；斜纹：含 NA 构象。'
        note = '接触组 = 残基对 × 类型 × 证据状态；出现率分母仅含有效构象。'
        time_note = ('时间 = 起始时间 + (原始构象编号 − 1) × 帧间隔；帧间隔 {} ns。'.format(
            _number(self.model['time_step_ns'])) if self.model.get('time_step_ns') is not None
                    else '横轴使用原始构象编号；构象顺序不一定代表时间。')
        self._text(painter, QtCore.QRectF(inner.left(), foot_top+8, inner.width(), foot_height-4),
                   '\n'.join((legend, bucket_note, note, time_note)), palette['muted'], _font(10.5),
                   flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
        if collect_hits:
            self._last_layout = (QtCore.QRectF(target), inner)
        painter.restore()

    def _ensure_base_pixmap(self):
        w, h = self.width(), self.height()
        if w <= 0 or h <= 0:
            return None
        dpr = float(self.devicePixelRatioF()) if hasattr(self, 'devicePixelRatioF') else 1.0
        palette = self._palette()
        key = (id(self.model), self.panels, self.background, palette['base'], palette['text'],
               w, h, round(dpr, 2), self._selected_row, self.show_total, self.unified_lower)
        if self._base_pixmap is not None and self._base_key == key:
            return self._base_pixmap
        pw, ph = max(1, round(w * dpr)), max(1, round(h * dpr))
        pixmap = QtGui.QPixmap(pw, ph)
        pixmap.setDevicePixelRatio(dpr)
        pixmap.fill(QtGui.QColor(palette['base']))
        p = QtGui.QPainter(pixmap)
        try:
            self.paint_report(p, QtCore.QRectF(0, 0, w, h), collect_hits=True, draw_hover=False)
        finally:
            p.end()
        self._base_pixmap = pixmap
        self._base_key = key
        return pixmap

    def _paint_hover_overlay(self, painter):
        if self.model is None:
            return
        palette = self._palette()
        painter.save()
        painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
        if self._hover_row is not None and self._hover_row != self._selected_row:
            for rect, row_index in self._row_rects:
                if row_index == self._hover_row:
                    tint = QtGui.QColor(palette['accent'])
                    tint.setAlpha(20 if palette.get('dark') else 16)
                    painter.setBrush(tint)
                    painter.setPen(QtGui.QPen(QtGui.QColor(palette['card_border']), 0.9))
                    painter.drawRoundedRect(rect, 6.0, 6.0)
                    break
        if self._hover_state_idx is not None and self._counts_overlay_ctx is not None:
            plot, series, ymax, draw_total = self._counts_overlay_ctx
            self._draw_crosshair(painter, plot, palette, series, ymax, draw_total)
        painter.restore()

    def paintEvent(self, event):
        painter = QtGui.QPainter(self)
        try:
            pixmap = self._ensure_base_pixmap()
            if pixmap is not None:
                painter.drawPixmap(0, 0, pixmap)
                self._paint_hover_overlay(painter)
            else:
                self.paint_report(painter, QtCore.QRectF(self.rect()), collect_hits=True)
        finally:
            painter.end()

    def resizeEvent(self, event):
        self._base_pixmap = None
        needed = self._preferred_height(max(720, event.size().width()))
        if self.minimumHeight() != needed:
            self.setMinimumHeight(needed)
        super().resizeEvent(event)

    def _nearest_x_index(self, rect, x_pos):
        if self.model is None or not self.model['x'] or rect.width() <= 0:
            return None
        x = self.model['x']
        frac = min(1., max(0., (x_pos - rect.left()) / rect.width()))
        target = x[0] + frac * (x[-1] - x[0])
        candidate = bisect_left(x, target)
        candidate = max(0, min(len(x) - 1, candidate))
        if candidate and abs(x[candidate-1] - target) < abs(x[candidate] - target):
            candidate -= 1
        return candidate

    def _find_hit(self, point):
        if self.model is None or not self.model['x']:
            return None
        for rect, row_index, bins in self._hit_rows:
            if not rect.adjusted(0, -3, 0, 3).contains(point):
                continue
            x = self.model['x']
            frac = min(1., max(0., (point.x()-rect.left())/rect.width()))
            target = x[0]+frac*(x[-1]-x[0])
            candidate = bisect_left(x, target)
            candidate = max(0, min(len(x)-1, candidate))
            if candidate and abs(x[candidate-1]-target) < abs(x[candidate]-target):
                candidate -= 1
            if abs(x[candidate]-target) > self._x_step/2*(1+1e-9):
                return None
            values = self._state_values(self.model['timeline'][row_index])
            bucket = next((b for b in bins if b[0] <= candidate <= b[1]), None)
            if bucket is None:
                return None
            present = [i for i in range(bucket[0], bucket[1]+1) if values[i] == 1]
            if not present:
                return None
            return row_index, min(present, key=lambda i: abs(x[i]-target))
        return None

    def _find_row(self, point):
        for rect, row_index in self._row_rects:
            if rect.contains(point):
                return row_index
        return None

    def mousePressEvent(self, event):
        if event.button() == QT.LeftButton and self.model is not None:
            row = self._find_row(QtCore.QPointF(event.pos()))
            if row is not None:
                self._selected_row = row
                self._base_pixmap = None
                self.row_selected.emit(row)
                self.update()
                event.accept()
                return
        super().mousePressEvent(event)

    def mouseDoubleClickEvent(self, event):
        point = QtCore.QPointF(event.pos())
        hit = self._find_hit(point)
        if hit is not None and event.button() == QT.LeftButton:
            self._selected_row = hit[0]
            self._base_pixmap = None
            self.row_selected.emit(hit[0])
            self.contact_requested.emit(*hit)
            self.update()
            event.accept()
            return
        if event.button() == QT.LeftButton and self._counts_plot_rect is not None and self._counts_plot_rect.contains(point):
            idx = self._nearest_x_index(self._counts_plot_rect, point.x())
            if idx is not None:
                self.frame_double_clicked.emit(idx)
                event.accept()
                return
        if event.button() == QT.LeftButton and self.model is not None:
            row = self._find_row(point)
            if row is not None and 0 <= row < len(self.model.get('timeline', ())):
                values = self._state_values(self.model['timeline'][row])
                first_present = next((i for i, v in enumerate(values) if v == 1), None)
                if first_present is not None:
                    self._selected_row = row
                    self._base_pixmap = None
                    self.row_selected.emit(row)
                    self.contact_requested.emit(row, first_present)
                    self.update()
                    event.accept()
                    return
        super().mouseDoubleClickEvent(event)

    def mouseMoveEvent(self, event):
        point = QtCore.QPointF(event.pos())
        new_state_idx = None
        if self._counts_plot_rect is not None and self._counts_plot_rect.contains(point):
            new_state_idx = self._nearest_x_index(self._counts_plot_rect, point.x())
        new_hover_row = self._find_row(point)
        changed = (new_state_idx != self._hover_state_idx) or (new_hover_row != self._hover_row)
        self._hover_state_idx = new_state_idx
        self._hover_row = new_hover_row
        if changed:
            self.update()
        hit = self._find_hit(point) if new_hover_row is not None else None
        hover_sig = (new_state_idx, new_hover_row, hit)
        if hover_sig != self._last_hover_sig:
            self._last_hover_sig = hover_sig
            if hit is not None:
                row, index = hit
                self.setCursor(QT.PointingHandCursor)
                self.setToolTip('{}\n构象 {}：出现；双击定位三维结构。'.format(
                    self.model['timeline'][row]['label'], self.model['states'][index]))
            elif new_state_idx is not None:
                self.setCursor(QT.CrossCursor)
                self.setToolTip('构象 {}；双击可跳转到该构象详情。'.format(self.model['states'][new_state_idx]))
            elif new_hover_row is not None:
                self.setCursor(QT.PointingHandCursor)
                self.setToolTip('单击查看距离演变，双击定位三维接触。')
            else:
                self.unsetCursor()
                self.setToolTip('单击接触行查看距离演变；双击接触分布中的出现区间可定位真实接触构象。')
        super().mouseMoveEvent(event)

    def leaveEvent(self, event):
        self._last_hover_sig = None
        if self._hover_state_idx is not None or self._hover_row is not None:
            self._hover_state_idx = None
            self._hover_row = None
            self.update()
        self.unsetCursor()
        super().leaveEvent(event)

    def _export_size(self, dpi):
        width = 1100
        height = self._preferred_height(width)
        lower = [p for p in ('ranking', 'timeline') if p in self.panels]
        if self._is_unified():
            needed = sum(self._unified_row_height(entry, width) for entry in self.model.get('timeline', ())) + 68
        else:
            available_width = (width-84)/2 if len(lower) == 2 else width-56
            needed = max((sum(self._entry_height(None, entry, available_width)
                              for entry in self.model.get(name, ())) for name in lower), default=0)
        header = 430 if 'counts' in self.panels else 155
        height = max(height, header+needed+80)
        return width, height, QtCore.QSize(round(width*dpi/96), round(height*dpi/96))

    def render_image(self, dpi=220):
        """Render the current report figure into an offscreen QImage (for clipboard copy)."""
        if self.model is None:
            raise ValueError('请先完成构象统计。')
        if not self.panels:
            raise ValueError('请至少选择一种图表。')
        width, height, pixels = self._export_size(int(dpi))
        image = QtGui.QImage(pixels, QtGui.QImage.Format_ARGB32_Premultiplied)
        if image.isNull():
            raise ValueError('无法创建图表图片。')
        image.setDotsPerMeterX(round(dpi / .0254))
        image.setDotsPerMeterY(round(dpi / .0254))
        sample_columns = max(1200, pixels.width() - 160)
        painter = QtGui.QPainter(image)
        try:
            painter.scale(pixels.width() / width, pixels.height() / height)
            self.paint_report(painter, QtCore.QRectF(0, 0, width, height), sample_columns=sample_columns)
        finally:
            painter.end()
        return image

    def export(self, path, dpi=300):
        """Atomically export PNG, SVG or PDF, keeping an existing file on error."""
        if self.model is None:
            raise ValueError('请先完成构象统计。')
        if not self.panels:
            raise ValueError('请至少选择一种图表。')
        if not isinstance(dpi, (int, float)) or not isfinite(dpi) or not 72 <= dpi <= 600:
            raise ValueError('图表分辨率须在 72–600 dpi 之间。')
        target = Path(path).expanduser().absolute()
        suffix = target.suffix.lower()
        if suffix not in ('.png', '.svg', '.pdf'):
            raise ValueError('图表导出支持 PNG、SVG 或 PDF。')
        if not target.parent.is_dir():
            raise ValueError('导出目录不存在。')
        width, height, pixels = self._export_size(int(dpi))
        if pixels.width()*pixels.height() > 100000000:
            raise ValueError('图表尺寸过大，请减少显示接触组数或缩短图表标题。')
        buffer = QtCore.QBuffer()
        if not buffer.open(QtCore.QIODevice.WriteOnly):
            raise ValueError('无法创建图表导出缓冲区。')
        sample_columns = max(1600, pixels.width()-180)
        painter = None
        try:
            if suffix == '.png':
                image = QtGui.QImage(pixels, QtGui.QImage.Format_ARGB32_Premultiplied)
                if image.isNull():
                    raise ValueError('无法创建图表图片，请减小分辨率。')
                image.setDotsPerMeterX(round(dpi/.0254))
                image.setDotsPerMeterY(round(dpi/.0254))
                image.setText('Title', self.model.get('title', '接触变化'))
                image.setText('Description', 'Residue pair × interaction type × evidence; valid-frame denominator; NA retained.')
                painter = QtGui.QPainter(image)
                if not painter.isActive():
                    raise ValueError('无法绘制 PNG 图表。')
                painter.scale(pixels.width()/width, pixels.height()/height)
                self.paint_report(painter, QtCore.QRectF(0, 0, width, height), sample_columns=sample_columns)
                painter.end(); painter = None
                if not image.save(buffer, 'PNG'):
                    raise ValueError('无法编码 PNG 图表。')
            else:
                if suffix == '.svg':
                    QtSvg = import_module(QtCore.__name__.split('.')[0]+'.QtSvg')
                    device = QtSvg.QSvgGenerator()
                    device.setOutputDevice(buffer)
                    device.setSize(QtCore.QSize(width, height))
                    device.setViewBox(QtCore.QRect(0, 0, width, height))
                    device.setResolution(96)
                    device.setTitle('')
                    device.setDescription('')
                else:
                    device = QtGui.QPdfWriter(buffer)
                    device.setResolution(int(dpi))
                    device.setPageSize(QtGui.QPageSize(QtCore.QSizeF(width*25.4/96, height*25.4/96), QtGui.QPageSize.Millimeter))
                    device.setPageMargins(QtCore.QMarginsF(0, 0, 0, 0), QtGui.QPageLayout.Millimeter)
                    device.setTitle(tr(self.model.get('title', '接触变化')))
                    device.setCreator('Interaction Inspector')
                painter = QtGui.QPainter(device)
                if not painter.isActive():
                    raise ValueError('无法创建矢量图表。')
                if suffix == '.pdf':
                    painter.scale(device.width()/width, device.height()/height)
                self.paint_report(painter, QtCore.QRectF(0, 0, width, height), sample_columns=sample_columns)
                painter.end(); painter = None
                if suffix == '.pdf':
                    del device
            if suffix == '.svg':
                from .svg_xml import apply_svg_metadata
                svg_bytes = apply_svg_metadata(
                    buffer.data(),
                    title=tr(self.model.get('title', '接触变化')),
                    description='All selected states retained. Rendered ranges are pixel summaries; NA is distinct from zero.',
                )
                data = QtCore.QByteArray(svg_bytes)
            else:
                data = buffer.data()
            if data.isEmpty():
                raise ValueError('图表导出为空。')
        finally:
            if painter is not None and painter.isActive():
                painter.end()
            buffer.close()
        output = QtCore.QSaveFile(str(target))
        if not output.open(QtCore.QIODevice.WriteOnly):
            raise ValueError('无法保存图表：'+output.errorString())
        if output.write(data) != data.size():
            output.cancelWriting()
            raise ValueError('图表写入不完整。')
        if not output.commit():
            raise ValueError('无法保存图表：'+output.errorString())
        return True
