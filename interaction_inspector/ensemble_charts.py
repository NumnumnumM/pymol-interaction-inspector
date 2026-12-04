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

from pymol.Qt import QtCore, QtGui, QtWidgets


QT = QtCore.Qt
TYPE_NAMES = {'hbond': '氢键', 'hydrophobic': '疏水', 'salt_bridge': '盐桥',
              'pi_stacking': 'π–π', 'cation_pi': '阳离子–π', 'water_bridge': '水桥'}
LIGHT_COLORS = {'hbond': '#18869a', 'hydrophobic': '#b36c14', 'salt_bridge': '#8752a1',
                'pi_stacking': '#3a6baa', 'cation_pi': '#b14e70', 'water_bridge': '#328e7d'}
DARK_COLORS = {'hbond': '#4dc9db', 'hydrophobic': '#efad47', 'salt_bridge': '#c295d3',
               'pi_stacking': '#86afe6', 'cation_pi': '#e69bae', 'water_bridge': '#73c9b3'}
PANELS = ('counts', 'ranking', 'timeline')


def _font(pixels=12, weight=QtGui.QFont.Normal):
    font = QtGui.QFont('Microsoft YaHei UI')
    font.setPixelSize(pixels)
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
    """
    contact_requested = QtCore.Signal(int, int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.model = None
        self.panels = PANELS
        self.background = 'light'
        self._host_colors = None
        self.dpi = 300
        self._cache = {}
        self._hit_rows = []
        self._last_layout = None
        self._x_step = self._state_step = 1.
        self._count_ymax = 1
        self.setMinimumSize(720, 540)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self.setMouseTracking(True)
        self.setAccessibleName('接触变化汇报图')

    def sizeHint(self):
        return QtCore.QSize(1000, self._preferred_height(1000))

    def _preferred_height(self, width):
        if not self.model:
            return 720
        if 'ranking' not in self.panels and 'timeline' not in self.panels:
            return 540
        lower = [name for name in ('ranking', 'timeline') if name in self.panels]
        label_width = (width-84)/2 if len(lower) == 2 else width-56
        rows_height = max((sum(self._entry_height(None, entry, label_width)
                               for entry in self.model.get(name, ())) for name in lower), default=0)
        # Header, curve/legend, row labels, horizontal axis and four footnotes
        # must all fit. The owning scroll area handles a tall top-N figure.
        title_extra = max(0, self._title_height(width-56)-27)
        return (max(680, 540+rows_height) if 'counts' in self.panels
                else max(540, 300+rows_height)) + title_extra

    def _title_height(self, width):
        title = self.model.get('title') or '接触变化' if self.model else '接触变化'
        bounds = QtGui.QFontMetrics(_font(17, QtGui.QFont.DemiBold)).boundingRect(
            QtCore.QRect(0, 0, max(100, int(width)), 10000), int(QT.TextWordWrap), title)
        return max(27, bounds.height())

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
        if not same_counts:
            self._cache.clear()
        else:
            # Top-N changes affect the lower panels, not the already sampled
            # all-group count curves. Keep their cache across view projections.
            self._cache = {key: value for key, value in self._cache.items()
                           if key[0][0] == 'count'}
        self._hit_rows = []
        self.setMinimumHeight(self._preferred_height(max(720, self.width())))
        self.updateGeometry()
        self.update()

    def set_options(self, panels=PANELS, background='light', dpi=300):
        panels = tuple(name for name in PANELS if name in panels)
        if background not in ('light', 'dark', 'host'):
            raise ValueError('画布背景须为 host、light 或 dark。')
        if not isinstance(dpi, (int, float)) or not isfinite(dpi) or not 72 <= dpi <= 600:
            raise ValueError('图表分辨率须在 72–600 dpi 之间。')
        if (self.panels, self.background, self.dpi) == (panels, background, int(dpi)):
            return
        self.panels, self.background, self.dpi = panels, background, int(dpi)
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
            base,text = palette.window().color(),palette.windowText().color()
            return dict(base=base.name(),text=text.name(),muted=text.name(),
                        grid=palette.mid().color().name(),absent=palette.alternateBase().color().name(),
                        na=text.name(),colors=DARK_COLORS if text.lightness()>base.lightness() else LIGHT_COLORS)
        if self.background == 'dark':
            return dict(base='#333333', text='#f2f2f2', muted='#bfc3c6',
                        grid='#595959', absent='#414141', na='#9c9c9c', colors=DARK_COLORS)
        return dict(base='#ffffff', text='#252c32', muted='#626b73',
                    grid='#dfe4e8', absent='#eef1f3', na='#90989f', colors=LIGHT_COLORS)

    def set_theme(self, theme):
        """Follow only the owning PyMOL panel; never change QApplication."""
        values = theme.values
        dark = QtGui.QColor(values['text']).lightness() > QtGui.QColor(values['base']).lightness()
        self._host_colors = dict(base=values['base'],text=values['text'],muted=values['muted'],
            grid=values['border'],absent=values['surface'],na=values['muted'],
            colors=DARK_COLORS if dark else LIGHT_COLORS)
        self.setPalette(theme.palette(self.palette()))
        if self.background == 'host':
            self.update()

    @staticmethod
    def _text(painter, rect, text, color, font=None, flags=QT.AlignLeft | QT.AlignVCenter):
        painter.setPen(QtGui.QColor(color))
        painter.setFont(font or _font())
        painter.drawText(QtCore.QRectF(rect), flags, str(text))

    def _axis(self, painter, plot, ymax, palette, *, xlabel=True):
        painter.setFont(_font(12))
        painter.setPen(QtGui.QPen(QtGui.QColor(palette['grid']), .8))
        for value in ((0, 1) if ymax == 1 else (0, ymax/2, ymax)):
            y = plot.bottom() - value/max(1, ymax)*plot.height()
            painter.setPen(QtGui.QPen(QtGui.QColor(palette['grid']), .8))
            painter.drawLine(QtCore.QPointF(plot.left(), y), QtCore.QPointF(plot.right(), y))
            self._text(painter, QtCore.QRectF(plot.left()-47, y-9, 38, 18),
                       _number(value), palette['muted'], flags=QT.AlignRight | QT.AlignVCenter)
        if xlabel:
            self._x_axis(painter, plot, palette)

    def _x_axis(self, painter, plot, palette):
        x = self.model['x']
        if not x:
            return
        ticks = (0, .5, 1) if plot.width() < 480 else (0, .25, .5, .75, 1)
        if len(x) == 1:
            ticks = (.5,)
        seen = set()
        for frac in ticks:
            value = x[0] + (x[-1]-x[0])*frac
            if self.model['axis_label'] == '构象编号':
                # Select an actually analysed state; no fictitious frame labels.
                position = min(len(x)-1, bisect_left(x, value))
                if position and abs(x[position-1]-value) < abs(x[position]-value):
                    position -= 1
                value = x[position]
                frac = self._fraction(value)
            if value in seen:
                continue
            seen.add(value)
            xx = plot.left() + plot.width()*frac
            alignment = QT.AlignHCenter
            if frac <= .001:
                alignment = QT.AlignLeft
                rect = QtCore.QRectF(xx, plot.bottom()+7, 90, 20)
            elif frac >= .999:
                alignment = QT.AlignRight
                rect = QtCore.QRectF(xx-90, plot.bottom()+7, 90, 20)
            else:
                rect = QtCore.QRectF(xx-45, plot.bottom()+7, 90, 20)
            self._text(painter, rect, _number(value), palette['muted'],
                       flags=alignment | QT.AlignVCenter)
        self._text(painter, QtCore.QRectF(plot.left(), plot.bottom()+28, plot.width(), 18),
                   self.model['axis_label'], palette['muted'],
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

    def _legend(self, painter, rect, palette, series):
        x, y = rect.left(), rect.top()
        font = _font(12)
        metrics = QtGui.QFontMetrics(font)
        painter.setFont(font)
        for entry in series:
            label = TYPE_NAMES.get(entry['type'], entry['type'])
            if entry['status'] == 'candidate':
                label += '（候选）'
            width = metrics.horizontalAdvance(label)+48
            if x+width > rect.right() and x > rect.left():
                x, y = rect.left(), y+21
            pen = QtGui.QPen(QtGui.QColor(palette['colors'].get(entry['type'], palette['muted'])), 2)
            if entry['status'] == 'candidate':
                pen.setStyle(QT.DashLine)
            painter.setPen(pen)
            painter.drawLine(QtCore.QPointF(x, y+9), QtCore.QPointF(x+18, y+9))
            self._text(painter, QtCore.QRectF(x+24, y, width-24, 19), label, palette['muted'], font)
            x += width
        return y+22

    def _counts(self, painter, rect, palette, sample_columns):
        self._text(painter, QtCore.QRectF(rect.left(), rect.top(), rect.width(), 23),
                   '接触组数量随构象变化', palette['text'], _font(14, QtGui.QFont.DemiBold))
        series = self.model.get('counts', ())
        legend_end = self._legend(painter, QtCore.QRectF(rect.left(), rect.top()+28, rect.width(), 52), palette, series)
        plot = QtCore.QRectF(rect.left()+48, legend_end+13, rect.width()-62,
                            max(45, rect.bottom()-legend_end-62))
        if not self.model.get('valid_frames'):
            painter.fillRect(plot,QtGui.QBrush(QtGui.QColor(palette['na']),QT.BDiagPattern))
            self._text(painter,plot.adjusted(12,5,-12,-5),self._empty_message(),
                       palette['text'],flags=QT.AlignCenter)
            self._x_axis(painter,plot,palette)
            return
        ymax = self._count_ymax
        self._axis(painter, plot, ymax, palette)
        if not series:
            self._text(painter, plot.adjusted(12, 5, -12, -5), self._empty_message(),
                       palette['muted'], flags=QT.AlignCenter)
        if not self.model['x']:
            return
        columns = min(max(1, int(sample_columns)), max(1, len(self.model['x'])))
        for index, entry in enumerate(series):
            values = entry['values']
            bins = self._summary(values, columns, ('count', index))
            color = QtGui.QColor(palette['colors'].get(entry['type'], palette['muted']))
            path = QtGui.QPainterPath()
            connected = False
            previous_last = None
            painter.save()
            painter.setClipRect(plot.adjusted(-1, -1, 1, 1))
            for first, last, mean, low, high, missing, valid, _ in bins:
                if previous_last is not None and self.model['states'][first]-self.model['states'][previous_last] > self._state_step:
                    connected = False
                xx = plot.left()+self._fraction((self.model['x'][first]+self.model['x'][last])/2)*plot.width()
                if mean is not None:
                    low_y = plot.bottom()-low/ymax*plot.height()
                    high_y = plot.bottom()-high/ymax*plot.height()
                    if high != low:
                        faint = QtGui.QColor(color); faint.setAlpha(100)
                        painter.setPen(QtGui.QPen(faint, 1))
                        painter.drawLine(QtCore.QPointF(xx, low_y), QtCore.QPointF(xx, high_y))
                    yy = plot.bottom()-mean/ymax*plot.height()
                    if connected and not missing:
                        path.lineTo(xx, yy)
                    else:
                        path.moveTo(xx, yy)
                    if first == last and len(self.model['x']) == 1:
                        painter.setPen(QtGui.QPen(color, 2))
                        painter.drawPoint(QtCore.QPointF(xx, yy))
                    connected = not missing
                else:
                    connected = False
                if missing:
                    hatch = QtGui.QBrush(QtGui.QColor(palette['na']), QT.BDiagPattern)
                    painter.fillRect(QtCore.QRectF(xx-.7, plot.top(), 1.4, plot.height()), hatch)
                previous_last = last
            pen = QtGui.QPen(color, 1.8)
            pen.setCapStyle(QT.RoundCap)
            if entry['status'] == 'candidate':
                pen.setStyle(QT.DashLine)
            painter.setPen(pen)
            painter.setBrush(QT.NoBrush)
            painter.drawPath(path)
            painter.restore()

    def _entry_height(self, painter, entry, width):
        metrics = QtGui.QFontMetrics(_font(12))
        bounds = metrics.boundingRect(QtCore.QRect(0, 0, max(40, int(width)), 300),
                                      int(QT.TextWordWrap), entry['label'])
        return max(32, bounds.height()+19)

    def _empty_message(self):
        return ('没有有效构象；接触统计为 NA。' if not self.model.get('valid_frames')
                else '当前筛选范围无接触。')

    def _ranking(self, painter, rect, palette):
        self._text(painter, QtCore.QRectF(rect.left(), rect.top(), rect.width(), 24),
                   '高频接触 · 出现率 / %', palette['text'], _font(14, QtGui.QFont.DemiBold))
        y = rect.top()+34
        entries = self.model.get('ranking', ())
        if not entries:
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), 45), self._empty_message(), palette['muted'])
            return
        for entry in entries:
            row_height = self._entry_height(painter, entry, rect.width())
            label_height = row_height-18
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), label_height),
                       entry['label'], palette['muted'], flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
            track = QtCore.QRectF(rect.left(), y+label_height+3, max(25, rect.width()-55), 5)
            painter.fillRect(track, QtGui.QColor(palette['absent']))
            bar = QtCore.QRectF(track)
            bar.setWidth(track.width()*max(0, min(1, entry['frequency'])))
            color = QtGui.QColor(palette['colors'].get(entry['type'], palette['muted']))
            if entry['status'] == 'candidate':
                painter.fillRect(bar, QtGui.QBrush(color, QT.Dense4Pattern))
            else:
                painter.fillRect(bar, color)
            self._text(painter, QtCore.QRectF(track.right()+4, y+label_height-3, 51, 18),
                       '{:.1%}'.format(entry['frequency']), palette['text'],
                       flags=QT.AlignRight | QT.AlignVCenter)
            y += row_height

    def _timeline(self, painter, rect, palette, sample_columns, collect_hits):
        self._text(painter, QtCore.QRectF(rect.left(), rect.top(), rect.width(), 24),
                   '接触出现分布', palette['text'], _font(14, QtGui.QFont.DemiBold))
        y = rect.top()+34
        entries = self.model.get('timeline', ())
        if not entries:
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), 45), self._empty_message(), palette['muted'])
            return
        columns = min(max(1, int(sample_columns)), max(1, len(self.model['x'])))
        for row_index, entry in enumerate(entries):
            row_height = self._entry_height(painter, entry, rect.width())
            label_height = row_height-18
            self._text(painter, QtCore.QRectF(rect.left(), y, rect.width(), label_height),
                       entry['label'], palette['muted'], flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
            strip = QtCore.QRectF(rect.left(), y+label_height+2, rect.width(), 9)
            painter.fillRect(strip, QtGui.QColor(palette['base']))
            values = self._state_values(entry)
            bins = self._summary(values, columns, ('timeline', row_index))
            color = QtGui.QColor(palette['colors'].get(entry['type'], palette['muted']))
            x = self.model['x']
            for k, (first, last, mean, low, high, missing, valid, present) in enumerate(bins):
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
                                     max(.4, (right-left)*strip.width()), strip.height())
                painter.fillRect(cell, QtGui.QColor(palette['absent']))
                if present:
                    fill = QtGui.QColor(color)
                    fill.setAlpha(round(50+205*present/valid))
                    painter.fillRect(cell, QtGui.QBrush(fill, QT.Dense4Pattern)
                                     if entry['status'] == 'candidate' else fill)
                if missing:
                    painter.fillRect(cell, QtGui.QBrush(QtGui.QColor(palette['na']), QT.BDiagPattern))
            if collect_hits:
                self._hit_rows.append((strip, row_index, bins))
            y += row_height
        axis = QtCore.QRectF(rect.left(), y+3, rect.width(), 0)
        self._x_axis(painter, axis, palette)

    def paint_report(self, painter, target, *, sample_columns=None, collect_hits=False):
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
        margin = 28
        inner = target.adjusted(margin, margin, -margin, -margin)
        if self.model is None:
            self._text(painter, inner, '完成构象统计后，在此查看接触变化与汇报图。', palette['muted'],
                       _font(14), flags=QT.AlignCenter | QT.TextWordWrap)
            painter.restore()
            return
        title = self.model.get('title') or '接触变化'
        title_height = self._title_height(inner.width())
        self._text(painter, QtCore.QRectF(inner.left(), inner.top(), inner.width(), title_height),
                   title, palette['text'], _font(17, QtGui.QFont.DemiBold),
                   flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
        metadata = '{} 有效帧 / {} 所选构象 · {} 组接触'.format(
            self.model.get('valid_frames', 0), self.model.get('total_frames', 0),
            self.model.get('displayed_groups', len(self.model.get('ranking', ()))))
        self._text(painter, QtCore.QRectF(inner.left(), inner.top()+title_height+4, inner.width(), 22),
                   metadata, palette['muted'])
        content_top = inner.top()+title_height+42
        if not self.panels:
            self._text(painter, QtCore.QRectF(inner.left(), content_top, inner.width(), inner.height()-95),
                       '请选择至少一张图表。', palette['muted'], _font(14), flags=QT.AlignCenter)
            painter.restore()
            return
        foot_height = 75
        foot_top = inner.bottom()-foot_height
        columns = max(1, int(sample_columns or max(1, inner.width()-62)))
        lower = [p for p in ('ranking', 'timeline') if p in self.panels]
        if 'counts' in self.panels:
            count_height = min(220, max(180, (foot_top-content_top)*.47)) if lower else foot_top-content_top-17
            self._counts(painter, QtCore.QRectF(inner.left(), content_top, inner.width(), count_height), palette, columns)
            content_top += count_height+19
        lower_height = max(40, foot_top-content_top-8)
        timeline_columns = None
        if lower:
            width = (inner.width()-28)/2 if len(lower) == 2 else inner.width()
            for i, name in enumerate(lower):
                rect = QtCore.QRectF(inner.left()+i*(width+28), content_top, width, lower_height)
                if name == 'ranking':
                    self._ranking(painter, rect, palette)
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
        legend = '实线／实色：符合判据；虚线／点纹：候选；灰色斜纹：含 NA 构象。'
        note = '接触组 = 残基对 × 类型 × 证据状态；出现率分母仅含有效构象。'
        time_note = ('时间 = 起始时间 + (原始构象编号 − 1) × 帧间隔；帧间隔 {} ns。'.format(
            _number(self.model['time_step_ns'])) if self.model.get('time_step_ns') is not None
                    else '横轴使用原始构象编号；构象顺序不一定代表时间。')
        self._text(painter, QtCore.QRectF(inner.left(), foot_top+10, inner.width(), foot_height-4),
                   '\n'.join((legend, bucket_note, note, time_note)), palette['muted'], _font(11),
                   flags=QT.AlignLeft | QT.AlignTop | QT.TextWordWrap)
        if collect_hits:
            self._last_layout = (QtCore.QRectF(target), inner)
        painter.restore()

    def paintEvent(self, event):
        painter = QtGui.QPainter(self)
        try:
            self.paint_report(painter, QtCore.QRectF(self.rect()), collect_hits=True)
        finally:
            painter.end()

    def resizeEvent(self, event):
        needed = self._preferred_height(max(720, event.size().width()))
        if self.minimumHeight() != needed:
            self.setMinimumHeight(needed)
        super().resizeEvent(event)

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

    def mouseDoubleClickEvent(self, event):
        hit = self._find_hit(QtCore.QPointF(event.pos()))
        if hit is not None and event.button() == QT.LeftButton:
            self.contact_requested.emit(*hit)
            event.accept()
        else:
            super().mouseDoubleClickEvent(event)

    def mouseMoveEvent(self, event):
        hit = self._find_hit(QtCore.QPointF(event.pos()))
        if hit is None:
            self.setToolTip('双击接触分布中的出现区间，可定位该区间的真实接触构象。')
        else:
            row, index = hit
            self.setToolTip('{}\n构象 {}：出现；双击定位。'.format(
                self.model['timeline'][row]['label'], self.model['states'][index]))
        super().mouseMoveEvent(event)

    def _export_size(self, dpi):
        width = 1100
        height = self._preferred_height(width)
        # Account for long labels using the same fonts as the actual figure.
        lower = [p for p in ('ranking', 'timeline') if p in self.panels]
        available_width = (width-84)/2 if len(lower) == 2 else width-56
        needed = max((sum(self._entry_height(None, entry, available_width)
                          for entry in self.model.get(name, ())) for name in lower), default=0)
        header = 430 if 'counts' in self.panels else 155
        height = max(height, header+needed+80)
        return width, height, QtCore.QSize(round(width*dpi/96), round(height*dpi/96))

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
                    device.setTitle(self.model.get('title', '接触变化'))
                    device.setDescription('All selected states retained. Rendered ranges are pixel summaries; NA is distinct from zero.')
                else:
                    device = QtGui.QPdfWriter(buffer)
                    device.setResolution(int(dpi))
                    device.setPageSize(QtGui.QPageSize(QtCore.QSizeF(width*25.4/96, height*25.4/96), QtGui.QPageSize.Millimeter))
                    device.setPageMargins(QtCore.QMarginsF(0, 0, 0, 0), QtGui.QPageLayout.Millimeter)
                    device.setTitle(self.model.get('title', '接触变化'))
                    device.setCreator('Interaction Inspector')
                painter = QtGui.QPainter(device)
                if not painter.isActive():
                    raise ValueError('无法创建矢量图表。')
                if suffix == '.pdf':
                    painter.scale(device.width()/width, device.height()/height)
                self.paint_report(painter, QtCore.QRectF(0, 0, width, height), sample_columns=sample_columns)
                painter.end(); painter = None
                if suffix == '.pdf':
                    # QPdfWriter finalizes its cross-reference on destruction.
                    del device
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
