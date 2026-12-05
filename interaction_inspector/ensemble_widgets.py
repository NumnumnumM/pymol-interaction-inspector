"""Supporting widgets and table delegates for the multi-state ensemble workbench.

Pure presentation helpers: never mutate scientific statistics or touch PyMOL.
"""
from .qt_compat import QtCore, QtGui, QtWidgets
from .ensemble_chart_data import (
    TYPE_NAMES, contact_metrics, distance_threshold, kind_color, residue_pair_label,
)


QT = QtCore.Qt
_ROW_ROLE = QtCore.Qt.UserRole
_FREQ_ROLE = QtCore.Qt.UserRole + 1
_KIND_ROLE = QtCore.Qt.UserRole + 2
_STATUS_ROLE = QtCore.Qt.UserRole + 3
_SORT_ROLE = QtCore.Qt.UserRole + 4


class NumericTableItem(QtWidgets.QTableWidgetItem):
    """QTableWidgetItem that sorts by a stored numeric key rather than formatted text."""

    def __init__(self, text, sort_value):
        super().__init__(str(text))
        self.setData(_SORT_ROLE, sort_value)

    def __lt__(self, other):
        a = self.data(_SORT_ROLE)
        b = other.data(_SORT_ROLE) if isinstance(other, QtWidgets.QTableWidgetItem) else None
        if a is not None and b is not None:
            try:
                return float(a) < float(b)
            except (TypeError, ValueError):
                pass
        return super().__lt__(other)


class TypeBadgeDelegate(QtWidgets.QStyledItemDelegate):
    """Paint a semantic interaction-type dot beside the label in the Contacts table."""

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner

    def sizeHint(self, option, index):
        base = super().sizeHint(option, index)
        return QtCore.QSize(base.width() + 26, base.height())

    def paint(self, painter, option, index):
        kind = index.data(_KIND_ROLE)
        theme = getattr(self.owner, 'theme', None)
        if not kind or theme is None:
            super().paint(painter, option, index)
            return
        v = theme.values
        opt = QtWidgets.QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = opt.text
        opt.text = ''
        style = opt.widget.style() if opt.widget is not None else QtWidgets.QApplication.style()
        style.drawControl(QtWidgets.QStyle.CE_ItemViewItem, opt, painter, opt.widget)

        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        rect = option.rect.adjusted(8, 0, -6, 0)
        color = QtGui.QColor(theme.category(kind_color(kind, theme.dark)))
        painter.setPen(QT.NoPen)
        painter.setBrush(color)
        painter.drawEllipse(QtCore.QPointF(rect.left() + 4.5, rect.center().y()), 4.0, 4.0)
        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        painter.setPen(QtGui.QColor(v['select_ink'] if selected else v['text']))
        painter.setFont(option.font)
        text_rect = QtCore.QRect(rect.left() + 14, rect.top(), max(0, rect.width() - 14), rect.height())
        from .i18n import tr
        painter.drawText(text_rect, QT.AlignLeft | QT.AlignVCenter, tr(text))
        painter.restore()


class FrequencyBarDelegate(QtWidgets.QStyledItemDelegate):
    """Paint a compact semantic horizontal frequency bar beside the percentage readout."""

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner

    def paint(self, painter, option, index):
        ratio = index.data(_FREQ_ROLE)
        theme = getattr(self.owner, 'theme', None)
        if ratio is None or theme is None:
            super().paint(painter, option, index)
            return
        v = theme.values
        opt = QtWidgets.QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = opt.text
        opt.text = ''
        style = opt.widget.style() if opt.widget is not None else QtWidgets.QApplication.style()
        style.drawControl(QtWidgets.QStyle.CE_ItemViewItem, opt, painter, opt.widget)

        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        rect = option.rect.adjusted(8, 0, -8, 0)
        text_width = max(44, option.fontMetrics.horizontalAdvance('100.0%') + 4)
        bar_width = max(24, min(72, rect.width() - text_width - 8))
        bar_y = rect.center().y() - 3.0
        track = QtCore.QRectF(rect.left(), bar_y, bar_width, 6.5)
        painter.setPen(QT.NoPen)
        painter.setBrush(QtGui.QColor(v['raised']))
        painter.drawRoundedRect(track, 3.2, 3.2)

        frac = max(0.0, min(1.0, float(ratio)))
        if frac > 0.0:
            kind = index.data(_KIND_ROLE) or 'hbond'
            status = index.data(_STATUS_ROLE) or 'matched'
            color = QtGui.QColor(theme.category(kind_color(kind, theme.dark)))
            fill = QtCore.QRectF(track.left(), track.top(), max(4.0, track.width() * frac), track.height())
            if status == 'candidate':
                soft = QtGui.QColor(color); soft.setAlpha(68)
                painter.setBrush(soft)
                painter.setPen(QtGui.QPen(color, 1.1))
                painter.drawRoundedRect(fill.adjusted(0.5, 0.5, -0.5, -0.5), 3.0, 3.0)
            else:
                painter.setPen(QT.NoPen)
                painter.setBrush(color)
                painter.drawRoundedRect(fill, 3.2, 3.2)

        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        painter.setPen(QtGui.QColor(v['select_ink'] if selected else v['text']))
        painter.setFont(option.font)
        text_rect = QtCore.QRect(int(track.right()) + 6, rect.top(),
                                 max(0, rect.right() - int(track.right()) - 6), rect.height())
        painter.drawText(text_rect, QT.AlignRight | QT.AlignVCenter, text)
        painter.restore()


class _DistanceSparkline(QtWidgets.QWidget):
    """Mini QPainter distance-vs-state plot with scientific cutoff reference line."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._row = None
        self._states = ()
        self._metrics = None
        self._threshold = None
        self._theme = None
        self.setMinimumHeight(102)
        self.setMaximumHeight(114)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)

    def set_theme(self, theme):
        self._theme = theme
        self.update()

    def set_contact(self, row, states, metrics, threshold):
        self._row = row
        self._states = states or ()
        self._metrics = metrics
        self._threshold = threshold
        self.update()

    def paintEvent(self, event):
        painter = QtGui.QPainter(self)
        try:
            painter.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.TextAntialiasing)
            rect = QtCore.QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5)
            v = self._theme.values if self._theme is not None else {
                'base': '#2b2e33', 'surface': '#24272c', 'raised': '#343840',
                'border': '#444952', 'text': '#eceff4', 'muted': '#9aa4b2',
                'accent': '#60a5fa', 'ok': '#34d399', 'warn': '#f59e0b', 'danger': '#f87171',
            }
            painter.setPen(QtGui.QPen(QtGui.QColor(v['border']), 1.0))
            painter.setBrush(QtGui.QColor(v['base']))
            painter.drawRoundedRect(rect, 6.0, 6.0)

            font_small = QtGui.QFont('Microsoft YaHei UI')
            font_small.setPixelSize(10)
            painter.setFont(font_small)

            if self._row is None or not self._row.get('occurrences') or not self._states:
                from .i18n import tr
                painter.setPen(QtGui.QColor(v['muted']))
                painter.drawText(rect.adjusted(8, 8, -8, -8), QT.AlignCenter | QT.TextWordWrap,
                                 tr('单击画板或表格中的接触行\n查看逐帧距离演变'))
                return

            occurrences = self._row['occurrences']
            occ_by_state = {int(o['state']): float(o['distance']) for o in occurrences}
            dists = [float(o['distance']) for o in occurrences]
            y_min = min(dists)
            y_max = max(dists)
            if self._threshold is not None:
                y_max = max(y_max, self._threshold * 1.04)
            pad = max(0.25, (y_max - y_min) * 0.18)
            y_lo = max(0.0, y_min - pad)
            y_hi = y_max + pad
            if y_hi <= y_lo:
                y_hi = y_lo + 1.0

            plot = rect.adjusted(34, 10, -10, -18)
            if plot.width() < 20 or plot.height() < 20:
                return

            def map_x(state_val):
                if len(self._states) <= 1 or self._states[-1] == self._states[0]:
                    return plot.center().x()
                frac = (state_val - self._states[0]) / float(self._states[-1] - self._states[0])
                return plot.left() + max(0.0, min(1.0, frac)) * plot.width()

            def map_y(dist_val):
                frac = (dist_val - y_lo) / (y_hi - y_lo)
                return plot.bottom() - max(0.0, min(1.0, frac)) * plot.height()

            # Horizontal gridlines (lo, mid, hi)
            grid_pen = QtGui.QPen(QtGui.QColor(v['border']), 0.7)
            grid_pen.setStyle(QT.DotLine)
            for tick in (y_lo, (y_lo + y_hi) / 2.0, y_hi):
                yy = map_y(tick)
                painter.setPen(grid_pen)
                painter.drawLine(QtCore.QPointF(plot.left(), yy), QtCore.QPointF(plot.right(), yy))
            painter.setPen(QtGui.QColor(v['muted']))
            painter.drawText(QtCore.QRectF(rect.left() + 3, plot.top() - 5, 28, 12),
                             QT.AlignRight | QT.AlignVCenter, '{:.1f}'.format(y_hi))
            painter.drawText(QtCore.QRectF(rect.left() + 3, plot.bottom() - 7, 28, 12),
                             QT.AlignRight | QT.AlignVCenter, '{:.1f}'.format(y_lo))

            # Threshold dashed line
            if self._threshold is not None and y_lo <= self._threshold <= y_hi:
                ty = map_y(self._threshold)
                tcolor = QtGui.QColor(v.get('danger', '#ef4444'))
                tcolor.setAlpha(185)
                tpen = QtGui.QPen(tcolor, 1.1)
                tpen.setStyle(QT.DashLine)
                painter.setPen(tpen)
                painter.drawLine(QtCore.QPointF(plot.left(), ty), QtCore.QPointF(plot.right(), ty))
                from .i18n import tr
                painter.setPen(tcolor)
                painter.drawText(QtCore.QRectF(plot.left() + 3, ty - 13, plot.width() - 6, 12),
                                 QT.AlignRight | QT.AlignVCenter, tr('阈值 {:.1f} Å'.format(self._threshold)))

            # Distance curve (breaks cleanly on absent / NA frames; never imputes)
            color = (QtGui.QColor(self._theme.category(kind_color(self._row['type'], self._theme.dark)))
                     if self._theme else QtGui.QColor(v['accent']))
            path = QtGui.QPainterPath()
            connected = False
            pts = []
            state_values = self._row.get('state_values') or ()
            for state, present in zip(self._states, state_values):
                if present == 1 and state in occ_by_state:
                    pt = QtCore.QPointF(map_x(state), map_y(occ_by_state[state]))
                    pts.append((state, pt))
                    if connected:
                        path.lineTo(pt)
                    else:
                        path.moveTo(pt)
                    connected = True
                else:
                    connected = False

            pen = QtGui.QPen(color, 1.7)
            pen.setCapStyle(QT.RoundCap)
            pen.setJoinStyle(QT.RoundJoin)
            painter.setPen(pen)
            painter.setBrush(QT.NoBrush)
            painter.drawPath(path)

            if len(pts) <= 60:
                painter.setPen(QT.NoPen)
                painter.setBrush(color)
                r = 2.4 if len(pts) <= 25 else 1.8
                for _, pt in pts:
                    painter.drawEllipse(pt, r, r)

            # Highlight nearest (green) and median (accent) occurrences
            if self._metrics:
                halo = QtGui.QColor(v['base'])
                for key, dot_col in (('median_occ', v['accent']), ('nearest', v['ok'])):
                    occ = self._metrics.get(key)
                    if occ is not None:
                        pt = QtCore.QPointF(map_x(occ['state']), map_y(float(occ['distance'])))
                        painter.setPen(QtGui.QPen(halo, 1.6))
                        painter.setBrush(QtGui.QColor(dot_col))
                        painter.drawEllipse(pt, 3.6, 3.6)

            # Bottom state span labels
            painter.setPen(QtGui.QColor(v['muted']))
            painter.drawText(QtCore.QRectF(plot.left(), plot.bottom() + 2, 60, 14),
                             QT.AlignLeft | QT.AlignVCenter, '#{}'.format(self._states[0]))
            if len(self._states) > 1:
                painter.drawText(QtCore.QRectF(plot.right() - 60, plot.bottom() + 2, 60, 14),
                                 QT.AlignRight | QT.AlignVCenter, '#{}'.format(self._states[-1]))
        finally:
            painter.end()


class DistanceEvolutionPanel(QtWidgets.QFrame):
    """Compact drawer card showing selected contact's distance evolution & 3D jumps."""
    occurrence_requested = QtCore.Signal(object, object)
    export_requested = QtCore.Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName('iiDistanceCard')
        self._row = None
        self._metrics = None
        self._theme = None

        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(9, 8, 9, 8)
        layout.setSpacing(6)

        head = QtWidgets.QHBoxLayout()
        head.setSpacing(6)
        self.title_label = QtWidgets.QLabel('单接触距离演变')
        self.title_label.setObjectName('iiStepTitle')
        head.addWidget(self.title_label)
        head.addStretch(1)
        self.type_pill = QtWidgets.QLabel('')
        self.type_pill.setObjectName('iiDistTypePill')
        self.type_pill.hide()
        head.addWidget(self.type_pill)
        layout.addLayout(head)

        self.pair_label = QtWidgets.QLabel('尚未选择接触')
        self.pair_label.setObjectName('iiDistPair')
        self.pair_label.setWordWrap(True)
        layout.addWidget(self.pair_label)

        # 3 compact metric tiles (wider middle slot for mean ± SD)
        stats = QtWidgets.QHBoxLayout()
        stats.setSpacing(4)
        self._stat_values = {}
        for key, caption, weight in (('min', '最小', 10), ('mean_sd', '均值±SD', 14), ('run', '最长连续', 11)):
            box = QtWidgets.QFrame()
            box.setObjectName('iiMiniStat')
            box.setMinimumWidth(0)
            bl = QtWidgets.QVBoxLayout(box)
            bl.setContentsMargins(4, 4, 4, 4)
            bl.setSpacing(1)
            cl = QtWidgets.QLabel(caption)
            cl.setObjectName('iiMiniStatLabel')
            cl.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
            vl = QtWidgets.QLabel('—')
            vl.setObjectName('iiMiniStatValue')
            vl.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Fixed)
            bl.addWidget(cl)
            bl.addWidget(vl)
            stats.addWidget(box, weight)
            self._stat_values[key] = vl
        layout.addLayout(stats)

        self.sparkline = _DistanceSparkline()
        layout.addWidget(self.sparkline)

        actions = QtWidgets.QHBoxLayout()
        actions.setSpacing(6)
        self.nearest_button = QtWidgets.QPushButton('定位最近帧')
        self.nearest_button.setObjectName('iiDistAction')
        self.nearest_button.setMinimumWidth(0)
        self.nearest_button.setEnabled(False)
        self.nearest_button.clicked.connect(lambda: self._emit('nearest'))
        self.median_button = QtWidgets.QPushButton('定位中位帧')
        self.median_button.setObjectName('iiDistAction')
        self.median_button.setMinimumWidth(0)
        self.median_button.setEnabled(False)
        self.median_button.clicked.connect(lambda: self._emit('median_occ'))
        actions.addWidget(self.nearest_button, 1)
        actions.addWidget(self.median_button, 1)
        layout.addLayout(actions)

        self.export_csv_button = QtWidgets.QPushButton('导出该接触距离 CSV…')
        self.export_csv_button.setObjectName('iiDistAction')
        self.export_csv_button.setMinimumWidth(0)
        self.export_csv_button.setEnabled(False)
        self.export_csv_button.setToolTip('导出当前接触的逐帧状态与真实观测距离（无接触和 NA 不补值），便于 Prism/Origin 绘图')
        self.export_csv_button.clicked.connect(lambda: self._row is not None and self.export_requested.emit(self._row))
        layout.addWidget(self.export_csv_button)
        self.setMinimumWidth(0)

    def _emit(self, key):
        if self._row is not None and self._metrics is not None and self._metrics.get(key) is not None:
            self.occurrence_requested.emit(self._row, self._metrics[key])

    def set_theme(self, theme):
        self._theme = theme
        self.sparkline.set_theme(theme)
        self._style_type_pill()

    def _style_type_pill(self):
        if self._row is None or self._theme is None:
            return
        kind = self._row['type']
        fg, bg, border = self._theme.category_tint(kind_color(kind, self._theme.dark))
        self.type_pill.setStyleSheet(
            'QLabel#iiDistTypePill {{color:{}; background:{}; border:1px solid {}; '
            'border-radius:4px; padding:1px 6px; font-size:10.5px; font-weight:600;}}'.format(fg, bg, border)
        )

    def set_contact(self, row, states=(), settings=None):
        self._row = row
        if row is None:
            self._metrics = None
            self.type_pill.hide()
            self.pair_label.setText('尚未选择接触')
            for vl in self._stat_values.values():
                vl.setText('—')
            self.nearest_button.setText('定位最近帧')
            self.median_button.setText('定位中位帧')
            self.nearest_button.setEnabled(False)
            self.median_button.setEnabled(False)
            self.export_csv_button.setEnabled(False)
            self.sparkline.set_contact(None, (), None, None)
            return

        self._metrics = contact_metrics(row)
        ev = '候选' if row['status'] == 'candidate' else '符合'
        self.type_pill.setText('{} · {}'.format(TYPE_NAMES.get(row['type'], row['type']), ev))
        self.type_pill.show()
        self._style_type_pill()
        self.pair_label.setText(residue_pair_label(row))
        self._stat_values['min'].setText('{:.2f} Å'.format(row['minimum']))
        if self._metrics['mean'] is not None:
            self._stat_values['mean_sd'].setText('{:.2f}±{:.2f}'.format(self._metrics['mean'], self._metrics['std']))
        else:
            self._stat_values['mean_sd'].setText('—')
        if self._metrics['max_run_fraction'] is not None:
            self._stat_values['run'].setText('{} ({:.0%})'.format(
                self._metrics['max_run'], self._metrics['max_run_fraction']))
        else:
            self._stat_values['run'].setText('—')

        nearest = self._metrics['nearest']
        median_occ = self._metrics['median_occ']
        if nearest is not None:
            self.nearest_button.setText('最近 #{}'.format(nearest['state']))
            self.nearest_button.setToolTip('在 PyMOL 中定位最小距离构象 #{}（{:.2f} Å）'.format(
                nearest['state'], nearest['distance']))
            self.nearest_button.setEnabled(True)
        else:
            self.nearest_button.setText('定位最近帧')
            self.nearest_button.setEnabled(False)
        if median_occ is not None:
            self.median_button.setText('中位 #{}'.format(median_occ['state']))
            self.median_button.setToolTip('在 PyMOL 中定位代表性中位构象 #{}（{:.2f} Å）'.format(
                median_occ['state'], median_occ['distance']))
            self.median_button.setEnabled(True)
        else:
            self.median_button.setText('定位中位帧')
            self.median_button.setEnabled(False)

        self.export_csv_button.setEnabled(True)
        threshold = distance_threshold(row['type'], settings)
        self.sparkline.set_contact(row, states, self._metrics, threshold)
