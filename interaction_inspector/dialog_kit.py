"""Shared dialog scaffolding, menu/header factories, cell delegates, and zoom controls.

Zero per-widget event filters: dialogs register only top-level theme styling and
``install_live_i18n(dialog)``.
"""

from .constants import KINDS
from .i18n import install_live_i18n, retranslate_widget_tree, tr
from .qt_compat import QtCore, QtGui, QtWidgets
from .theme import PluginTheme, apply_dialog_theme, build_dialog_header


def prepare_menu(menu, theme=None):
    """Configure opaque popup corners and theme palette on an existing QMenu."""
    if menu is None:
        return None
    if not menu.property("_ii_menu_prepared"):
        # Opaque popup windows fill their corners before Qt paints items.
        # Rounded translucent windows can expose black backing pixels on Windows.
        menu.setAttribute(QtCore.Qt.WA_TranslucentBackground, False)
        menu.setAttribute(QtCore.Qt.WA_NoSystemBackground, False)
        menu.setAttribute(QtCore.Qt.WA_StyledBackground, True)
        menu.setAutoFillBackground(True)
        menu.clearMask()
        menu.setProperty("_ii_menu_prepared", True)
    if theme is None:
        parent = menu.parentWidget()
        theme = getattr(parent, "theme", None) if parent is not None else None
    if theme is not None:
        palette = menu.palette()
        state = (id(theme), palette.cacheKey())
        if menu.property("_ii_menu_theme_state") != state:
            themed = theme.palette(palette)
            if palette != themed:
                menu.setPalette(themed)
            menu.setProperty("_ii_menu_theme_state", (id(theme), menu.palette().cacheKey()))
    return menu


def make_menu(parent=None, theme=None, title=None):
    """Create a themed QMenu with opaque-corner attributes (replaces FluentController._prepare_menu)."""
    menu = QtWidgets.QMenu(title, parent) if title is not None else QtWidgets.QMenu(parent)
    return prepare_menu(menu, theme=theme)


def apply_table_header_style(
    view,
    theme=None,
    *,
    row_height=30,
    background_key="raised",
    hide_vertical=False,
    no_frame=True,
):
    """Apply Fusion header styling, dark/light palette, and uniform row height.

    Replaces all duplicated ``QStyleFactory.create('Fusion')`` header blocks across
    ensemble, fingerprint, comparison, and interface-area tables.
    """
    is_header = isinstance(view, QtWidgets.QHeaderView)
    header = view if is_header else view.horizontalHeader()
    if header is not None:
        style = getattr(header, "_ii_fusion_style", None)
        if style is None:
            style = QtWidgets.QStyleFactory.create("Fusion")
            if style is not None:
                style.setParent(header)
                header.setStyle(style)
                header._ii_fusion_style = style
    if not is_header:
        if no_frame and hasattr(view, "setFrameShape"):
            view.setFrameShape(QtWidgets.QFrame.NoFrame)
        if row_height is not None and hasattr(view, "verticalHeader"):
            vh = view.verticalHeader()
            if vh is not None:
                vh.setMinimumSectionSize(min(24, int(row_height)))
                vh.setDefaultSectionSize(int(row_height))
                if hide_vertical:
                    vh.hide()
    if theme is not None:
        if not is_header:
            view.setPalette(theme.palette(view.palette()))
            vp = view.viewport() if hasattr(view, "viewport") else None
            if vp is not None:
                vp.setAutoFillBackground(True)
        if header is not None:
            bg = theme.values.get(background_key, theme.values["raised"])
            palette = theme.palette(header.palette())
            palette.setColor(QtGui.QPalette.Window, QtGui.QColor(bg))
            palette.setColor(QtGui.QPalette.Base, QtGui.QColor(bg))
            header.setPalette(palette)
            hvp = header.viewport()
            if hvp is not None:
                hvp.setPalette(palette)
                hvp.setAutoFillBackground(True)
            header.update()
    return header


class DialogScaffold:
    """Lightweight handle returned by ``configure_dialog``."""

    __slots__ = ("dialog", "layout", "header", "title_row", "title_label", "subtitle_label")

    def __init__(self, dialog, layout, header, title_row, title_label, subtitle_label):
        self.dialog = dialog
        self.layout = layout
        self.header = header
        self.title_row = title_row
        self.title_label = title_label
        self.subtitle_label = subtitle_label

    def apply_theme(self, theme, extra_qss=""):
        if theme is None:
            return
        self.dialog.theme = theme
        apply_dialog_theme(self.dialog, theme, extra_qss=extra_qss)

    def finalize(self):
        """Translate newly added children when active language is non-default."""
        retranslate_widget_tree(self.dialog)


def configure_dialog(
    dialog,
    title,
    subtitle="",
    *,
    theme=None,
    size=None,
    min_size=None,
    object_name=None,
    margins=(16, 12, 16, 12),
    spacing=8,
    modal=False,
    dot=True,
    build_header=True,
    on_language_change=None,
):
    """Apply uniform dialog chrome, theme, and top-level live i18n with zero per-widget filters."""
    dialog.setProperty("iiDialog", True)
    if object_name:
        dialog.setObjectName(object_name)
    elif not dialog.objectName():
        dialog.setObjectName("iiDialog")
    dialog.setWindowTitle(title)
    dialog.setModal(bool(modal))
    if size is not None:
        dialog.resize(*size)
    if min_size is not None:
        dialog.setMinimumSize(*min_size)

    layout = dialog.layout()
    if layout is None:
        layout = QtWidgets.QVBoxLayout(dialog)
    layout.setContentsMargins(*margins)
    layout.setSpacing(spacing)

    header = title_row = title_label = subtitle_label = None
    if build_header:
        header, title_label, subtitle_label = build_dialog_header(title, subtitle, dot=dot)
        first = header.itemAt(0)
        title_row = first.layout() if first is not None else None
        layout.addLayout(header)

    if theme is not None:
        dialog.theme = theme
        apply_dialog_theme(dialog, theme)
    install_live_i18n(dialog, on_change=on_language_change)
    return DialogScaffold(dialog, layout, header, title_row, title_label, subtitle_label)


class BarCellDelegate(QtWidgets.QStyledItemDelegate):
    """Unified horizontal progress-bar cell delegate (burial % and occupancy %)."""

    def __init__(
        self,
        owner=None,
        *,
        ratio_role=QtCore.Qt.UserRole + 1,
        color_fn=None,
        status_role=None,
        kind_role=QtCore.Qt.UserRole + 2,
        theme_getter=None,
        bar_height=6.0,
        max_bar_width=72,
    ):
        super().__init__(owner)
        self.owner = owner
        self.ratio_role = int(ratio_role)
        self.color_fn = color_fn
        self.status_role = None if status_role is None else int(status_role)
        self.kind_role = None if kind_role is None else int(kind_role)
        self._theme_getter = theme_getter
        self.bar_height = float(bar_height)
        self.max_bar_width = int(max_bar_width)

    def _resolve_theme(self):
        if self._theme_getter is not None:
            return self._theme_getter()
        return getattr(self.owner, "theme", None)

    def _resolve_fill(self, index, frac, theme):
        if self.color_fn is not None:
            res = self.color_fn(index, frac, theme)
            if isinstance(res, tuple):
                return QtGui.QColor(res[0]), bool(res[1])
            outlined = (
                self.status_role is not None
                and index.data(self.status_role) == "candidate"
            )
            return QtGui.QColor(res), outlined
        kind = index.data(self.kind_role) if self.kind_role is not None else None
        if kind in KINDS:
            color = QtGui.QColor(theme.category(KINDS[kind][1]))
        else:
            color = QtGui.QColor(theme.values["accent"])
        outlined = (
            self.status_role is not None
            and index.data(self.status_role) == "candidate"
        )
        return color, outlined

    def paint(self, painter, option, index):
        ratio = index.data(self.ratio_role)
        theme = self._resolve_theme()
        if ratio is None or theme is None:
            super().paint(painter, option, index)
            return
        v = theme.values
        opt = QtWidgets.QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = opt.text
        opt.text = ""
        style = opt.widget.style() if opt.widget is not None else QtWidgets.QApplication.style()
        style.drawControl(QtWidgets.QStyle.CE_ItemViewItem, opt, painter, opt.widget)

        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        rect = option.rect.adjusted(8, 0, -8, 0)
        text_width = max(44, option.fontMetrics.horizontalAdvance("100.0%") + 4)
        bar_width = max(24, min(self.max_bar_width, rect.width() - text_width - 8))
        bar_y = rect.center().y() - self.bar_height / 2.0
        radius = self.bar_height / 2.0
        track = QtCore.QRectF(rect.left(), bar_y, bar_width, self.bar_height)
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(QtGui.QColor(v["raised"]))
        painter.drawRoundedRect(track, radius, radius)

        frac = max(0.0, min(1.0, float(ratio)))
        if frac > 0.0:
            color, outlined = self._resolve_fill(index, frac, theme)
            fill = QtCore.QRectF(track.left(), track.top(), max(4.0, track.width() * frac), track.height())
            if outlined:
                soft = QtGui.QColor(color)
                soft.setAlpha(68)
                painter.setBrush(soft)
                painter.setPen(QtGui.QPen(color, 1.1))
                painter.drawRoundedRect(fill.adjusted(0.5, 0.5, -0.5, -0.5), radius, radius)
            else:
                painter.setPen(QtCore.Qt.NoPen)
                painter.setBrush(color)
                painter.drawRoundedRect(fill, radius, radius)

        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        painter.setPen(QtGui.QColor(v["select_ink"] if selected else v["text"]))
        painter.setFont(option.font)
        text_rect = QtCore.QRect(
            int(track.right()) + 6,
            rect.top(),
            max(0, rect.right() - int(track.right()) - 6),
            rect.height(),
        )
        painter.drawText(text_rect, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, text)
        painter.restore()


class TypeDotDelegate(QtWidgets.QStyledItemDelegate):
    """Unified semantic interaction-type dot and optional status-pill delegate."""

    def __init__(
        self,
        owner=None,
        *,
        kind_role=QtCore.Qt.UserRole + 2,
        color_fn=None,
        theme_getter=None,
        dot_column=None,
        pill_column=None,
        pill_role=None,
        pill_style_fn=None,
        focus_tracker=None,
    ):
        super().__init__(owner)
        self.owner = owner
        self.kind_role = int(kind_role)
        self.color_fn = color_fn
        self._theme_getter = theme_getter
        self.dot_column = dot_column
        self.pill_column = pill_column
        self.pill_role = None if pill_role is None else int(pill_role)
        self.pill_style_fn = pill_style_fn
        self.focus_tracker = focus_tracker

    def _resolve_theme(self):
        if self._theme_getter is not None:
            return self._theme_getter()
        return getattr(self.owner, "theme", None)

    def _resolve_kind_color(self, kind, theme):
        if self.color_fn is not None:
            return QtGui.QColor(self.color_fn(kind, theme))
        if kind in KINDS:
            return QtGui.QColor(theme.category(KINDS[kind][1]))
        return QtGui.QColor(theme.values["accent"])

    def _default_pill_colors(self, value, theme):
        v = theme.values
        if value == "shared":
            bg = QtGui.QColor(v["ok"])
            bg.setAlpha(34 if theme.dark else 24)
            bd = QtGui.QColor(v["ok"])
            bd.setAlpha(120 if theme.dark else 95)
            return QtGui.QColor(v["ok"]), bg, bd
        if value == "lost":
            return QtGui.QColor(v["side_a"]), QtGui.QColor(v["side_a_bg"]), QtGui.QColor(v["side_a_border"])
        if value == "new":
            return QtGui.QColor(v["side_b"]), QtGui.QColor(v["side_b_bg"]), QtGui.QColor(v["side_b_border"])
        return QtGui.QColor(v["warn"]), QtGui.QColor(v["warn_bg"]), QtGui.QColor(v["warn_border"])

    def sizeHint(self, option, index):
        base = super().sizeHint(option, index)
        if self.dot_column is None or index.column() == self.dot_column:
            if index.data(self.kind_role):
                return QtCore.QSize(base.width() + 26, base.height())
        return base

    def _paint_focus_if_needed(self, painter, option, theme):
        if self.focus_tracker is None:
            return
        if getattr(self.focus_tracker, "keyboard", False) and (option.state & QtWidgets.QStyle.State_HasFocus):
            painter.setPen(QtGui.QPen(QtGui.QColor(theme.values["focus"]), 1))
            painter.setBrush(QtCore.Qt.NoBrush)
            painter.drawRect(QtCore.QRectF(option.rect).adjusted(0.5, 0.5, -0.5, -0.5))

    def paint(self, painter, option, index):
        theme = self._resolve_theme()
        col = index.column()
        is_pill = self.pill_column is not None and col == self.pill_column
        is_dot = (self.dot_column is None or col == self.dot_column) and bool(index.data(self.kind_role))
        if theme is None or (not is_pill and not is_dot):
            if self.focus_tracker is not None and theme is not None:
                opt = QtWidgets.QStyleOptionViewItem(option)
                opt.state &= ~QtWidgets.QStyle.State_HasFocus
                super().paint(painter, opt, index)
                painter.save()
                self._paint_focus_if_needed(painter, option, theme)
                painter.restore()
                return
            super().paint(painter, option, index)
            return

        v = theme.values
        opt = QtWidgets.QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = opt.text
        opt.text = ""
        if self.focus_tracker is not None:
            opt.state &= ~QtWidgets.QStyle.State_HasFocus
        style = opt.widget.style() if opt.widget is not None else QtWidgets.QApplication.style()
        style.drawControl(QtWidgets.QStyle.CE_ItemViewItem, opt, painter, opt.widget)

        painter.save()
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        selected = bool(option.state & QtWidgets.QStyle.State_Selected)

        if is_pill:
            rect = option.rect.adjusted(6, 4, -6, -4)
            val = index.data(self.pill_role) if self.pill_role is not None else None
            if self.pill_style_fn is not None:
                fg, bg, bd = self.pill_style_fn(val, theme)
                fg, bg, bd = QtGui.QColor(fg), QtGui.QColor(bg), QtGui.QColor(bd)
            else:
                fg, bg, bd = self._default_pill_colors(val, theme)
            pill_h = min(22, rect.height())
            pill = QtCore.QRectF(
                rect.left(),
                rect.center().y() - pill_h / 2.0,
                max(48.0, min(rect.width(), 84.0)),
                pill_h,
            )
            painter.setPen(QtGui.QPen(bd, 1.0))
            painter.setBrush(bg)
            painter.drawRoundedRect(pill, 5.0, 5.0)
            font = QtGui.QFont(option.font)
            font.setWeight(QtGui.QFont.DemiBold)
            font.setPixelSize(11)
            painter.setFont(font)
            painter.setPen(QtGui.QColor(v["select_ink"]) if selected else fg)
            painter.drawText(pill, QtCore.Qt.AlignCenter, tr(text))
        else:
            kind = index.data(self.kind_role)
            lines = text.split("\n", 1)
            inner = option.rect.adjusted(8, 0, -6, 0)
            left_x = inner.left()
            cy = inner.center().y()
            dot_c = self._resolve_kind_color(kind, theme)
            painter.setPen(QtCore.Qt.NoPen)
            painter.setBrush(dot_c)
            painter.drawEllipse(QtCore.QPointF(left_x + 4.0, cy), 4.0, 4.0)
            left_x += 14
            top_font = QtGui.QFont(option.font)
            if len(lines) > 1:
                top_font.setWeight(QtGui.QFont.DemiBold)
            painter.setFont(top_font)
            painter.setPen(QtGui.QColor(v["select_ink"] if selected else v["text"]))
            top_label = tr(lines[0])
            w1 = QtGui.QFontMetrics(top_font).horizontalAdvance(top_label)
            painter.drawText(
                QtCore.QRect(left_x, inner.top(), max(0, inner.right() - left_x), inner.height()),
                QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter | QtCore.Qt.TextSingleLine,
                top_label,
            )
            if len(lines) > 1:
                sub_raw = lines[1]
                suffix = " · " + tr("候选" if "候选" in sub_raw else "符合" if "符合" in sub_raw else sub_raw)
                sub_font = QtGui.QFont(option.font)
                sub_font.setPixelSize(11)
                painter.setFont(sub_font)
                sub_color = v["warn"] if "候选" in sub_raw else v["muted"]
                painter.setPen(QtGui.QColor(v["select_ink"] if selected else sub_color))
                sx = left_x + w1 + 2
                avail = max(0, inner.right() - sx)
                if avail > 12:
                    elided = QtGui.QFontMetrics(sub_font).elidedText(suffix, QtCore.Qt.ElideRight, avail)
                    painter.drawText(
                        QtCore.QRect(sx, inner.top(), avail, inner.height()),
                        QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter | QtCore.Qt.TextSingleLine,
                        elided,
                    )

        self._paint_focus_if_needed(painter, option, theme)
        painter.restore()


class ZoomPill(QtWidgets.QFrame):
    """Compact reusable ``− / % / + / Fit`` zoom control widget."""

    zoom_out_requested = QtCore.Signal()
    zoom_in_requested = QtCore.Signal()
    zoom_step_requested = QtCore.Signal(float)
    fit_requested = QtCore.Signal()

    def __init__(
        self,
        parent=None,
        *,
        factor=1.2,
        fit_text="适应",
        show_fit=True,
        object_name="iiZoomPill",
    ):
        super().__init__(parent)
        self.setObjectName(object_name)
        self._factor = float(factor)
        row = QtWidgets.QHBoxLayout(self)
        row.setContentsMargins(4, 2, 4, 2)
        row.setSpacing(2)

        self.zoom_out = QtWidgets.QPushButton("−", self)
        self.zoom_out.setObjectName("iiZoomStep")
        self.zoom_out.setFixedSize(22, 22)
        self.zoom_out.setAccessibleName("缩小视图")
        self.zoom_out.clicked.connect(self._emit_zoom_out)
        row.addWidget(self.zoom_out)

        self.zoom_readout = QtWidgets.QLabel("100%", self)
        self.zoom_readout.setObjectName("iiZoomReadout")
        self.zoom_readout.setAlignment(QtCore.Qt.AlignCenter)
        self.zoom_readout.setMinimumWidth(36)
        self.zoom_label = self.zoom_readout
        row.addWidget(self.zoom_readout)

        self.zoom_in = QtWidgets.QPushButton("+", self)
        self.zoom_in.setObjectName("iiZoomStep")
        self.zoom_in.setFixedSize(22, 22)
        self.zoom_in.setAccessibleName("放大视图")
        self.zoom_in.clicked.connect(self._emit_zoom_in)
        row.addWidget(self.zoom_in)

        self.fit_button = QtWidgets.QPushButton(fit_text, self)
        self.fit_button.setObjectName("iiZoomFit")
        self.fit_button.setFixedHeight(22)
        self.fit_button.setAccessibleName("适应画布")
        self.fit_button.clicked.connect(self.fit_requested.emit)
        self.fit_button.setVisible(bool(show_fit))
        row.addWidget(self.fit_button)

        self.adjustSize()

    def _emit_zoom_out(self):
        self.zoom_out_requested.emit()
        self.zoom_step_requested.emit(1.0 / self._factor)

    def _emit_zoom_in(self):
        self.zoom_in_requested.emit()
        self.zoom_step_requested.emit(self._factor)

    def set_scale(self, scale):
        self.set_percent(round(float(scale) * 100.0))

    def set_percent(self, percent):
        self.zoom_readout.setText("{}%".format(int(percent)))

    def set_controls_enabled(self, enabled):
        flag = bool(enabled)
        self.zoom_out.setEnabled(flag)
        self.zoom_in.setEnabled(flag)
        self.fit_button.setEnabled(flag)

    def position_in_viewport(self, viewport, margin=10):
        """Anchor the pill cleanly inside the bottom-right corner of ``viewport``."""
        if viewport is None:
            return
        self.adjustSize()
        x = max(margin, viewport.width() - self.width() - margin)
        y = max(margin, viewport.height() - self.height() - margin)
        self.move(x, y)
        self.raise_()
