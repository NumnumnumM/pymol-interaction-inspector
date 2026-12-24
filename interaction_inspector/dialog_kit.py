"""Shared dialog scaffolding, screen-fitting engine, menu/header factories, cell delegates, and zoom controls.

Zero per-widget event filters: dialogs register only top-level theme styling,
a single top-level screen-fit show hook, and ``install_live_i18n(dialog)``.
"""

import weakref

from .constants import KINDS
from .i18n import install_live_i18n, retranslate_widget_tree, tr
from .qt_compat import QtCore, QtGui, QtWidgets
from .theme import PluginTheme, apply_dialog_theme, build_dialog_header


_FALLBACK_SCREEN_RECT = (0, 0, 1440, 900)
_OFFSCREEN_STUB_FALLBACK = (0, 0, 1920, 1040)
_DEFAULT_FRAME_MARGINS = (8, 36, 8, 8)  # left, top (titlebar), right, bottom


def _coerce_rect(rect):
    if isinstance(rect, QtCore.QRect):
        return QtCore.QRect(rect)
    if isinstance(rect, (tuple, list)) and len(rect) == 4:
        return QtCore.QRect(int(rect[0]), int(rect[1]), int(rect[2]), int(rect[3]))
    raise TypeError("available_rect must be a QRect or (x, y, width, height) tuple")


def _screen_for_widget(widget, app, *, allow_widget_screen=False):
    if widget is None or app is None:
        return None
    try:
        win = widget.window()
    except RuntimeError:
        return None
    if win is None:
        return None
    try:
        handle = win.windowHandle() if hasattr(win, "windowHandle") else None
        if handle is not None:
            scr = handle.screen()
            if scr is not None:
                return scr
        pos = QtWidgets.QWidget.pos(win)
        if win.isVisible() or not pos.isNull():
            if win.isWindow():
                center = QtWidgets.QWidget.frameGeometry(win).center()
            else:
                center = win.mapToGlobal(QtWidgets.QWidget.rect(win).center())
            if hasattr(app, "screenAt"):
                scr = app.screenAt(center)
                if scr is not None:
                    return scr
        if allow_widget_screen and hasattr(win, "screen") and (win.isVisible() or handle is not None):
            scr = win.screen()
            if scr is not None:
                return scr
    except RuntimeError:
        return None
    return None


def screen_available_geometry(widget=None, parent=None, *, available_rect=None):
    """Return the usable screen QRect (excluding taskbar/dock/menubar) for a dialog.

    Deterministic screen lookup order (PyQt5 & PyQt6 compatible):
    1. Explicit ``available_rect`` override (clean dependency injection for tests).
    2. ``parent`` window's screen (``windowHandle().screen()`` or ``screenAt(center)``).
    3. ``widget`` window's screen (``windowHandle().screen()`` or ``screenAt(center)``).
    4. Screen under the mouse cursor (``QApplication.screenAt(QCursor.pos())``).
    5. ``QApplication.primaryScreen()``, with a safe fallback when headless/no-screen.
    """
    if available_rect is not None:
        return _coerce_rect(available_rect)

    app = QtWidgets.QApplication.instance()
    if app is None:
        return QtCore.QRect(*_FALLBACK_SCREEN_RECT)

    resolved_parent = parent
    if resolved_parent is None and widget is not None:
        try:
            resolved_parent = widget.parentWidget()
        except RuntimeError:
            resolved_parent = None

    screen = _screen_for_widget(resolved_parent, app, allow_widget_screen=True)
    if screen is None:
        screen = _screen_for_widget(widget, app, allow_widget_screen=False)
    if screen is None and hasattr(app, "screenAt"):
        try:
            screen = app.screenAt(QtGui.QCursor.pos())
        except Exception:
            screen = None
    if screen is None:
        try:
            screen = app.primaryScreen()
        except Exception:
            screen = None

    if screen is None:
        return QtCore.QRect(*_FALLBACK_SCREEN_RECT)

    avail = screen.availableGeometry()
    if avail is None or not avail.isValid() or avail.width() <= 0 or avail.height() <= 0:
        return QtCore.QRect(*_FALLBACK_SCREEN_RECT)

    # Qt's built-in headless offscreen QPA plugin synthesizes an unnamed 800x600 stub screen
    # rather than a real display; fall back to a standard desktop rect unless explicitly injected.
    try:
        platform = str(app.platformName() or "").lower()
    except Exception:
        platform = ""
    if (
        platform in ("offscreen", "minimal", "minimalegl")
        and isinstance(screen, QtGui.QScreen)
        and not screen.name()
        and screen.geometry() == QtCore.QRect(0, 0, 800, 600)
        and avail == QtCore.QRect(0, 0, 800, 600)
    ):
        return QtCore.QRect(*_OFFSCREEN_STUB_FALLBACK)

    return QtCore.QRect(avail)


def _window_frame_margins(window):
    """Estimate (left, top, right, bottom) OS window frame overhead in logical px."""
    if window is None:
        return _DEFAULT_FRAME_MARGINS
    if window.windowFlags() & QtCore.Qt.FramelessWindowHint:
        return (0, 0, 0, 0)
    geom = QtWidgets.QWidget.geometry(window)
    frame = QtWidgets.QWidget.frameGeometry(window)
    left = max(0, geom.left() - frame.left())
    top = max(0, geom.top() - frame.top())
    right = max(0, frame.right() - geom.right())
    bottom = max(0, frame.bottom() - geom.bottom())
    if top > 0 or (top + bottom) > 0:
        return (left, top, right, bottom)
    return _DEFAULT_FRAME_MARGINS


def fit_window_to_screen(
    window,
    *,
    preferred_size=None,
    min_size=None,
    parent=None,
    margin=(24, 48),
    max_ratio=0.92,
    center=True,
    available_rect=None,
    only_if_overflow=False,
):
    """Fit and clamp a top-level dialog or window cleanly inside the screen's availableGeometry().

    - Uses ``QWidget`` base methods directly so subclasses that define attributes like ``self.size``
      (e.g. ``SceneExportDialog``) never collide with ``QWidget.size()``.
    - Accounts for OS window frame / titlebar height so both the titlebar and bottom footer
      remain completely on-screen.
    - Clamps ``minimumSize()`` against screen bounds so Qt never refuses to shrink on small
      or high-DPI laptop screens (e.g. 150% DPI 1080p -> 1280x660 available).
    - When ``only_if_overflow=True`` (re-showing an existing cached dialog), preserves any valid
      user resize/position already inside the screen and only clamps when overflowing or off-screen.
    """
    if window is None:
        return QtCore.QRect()

    avail = screen_available_geometry(window, parent=parent, available_rect=available_rect)
    frame_left, frame_top, frame_right, frame_bottom = _window_frame_margins(window)
    frame_w = frame_left + frame_right
    frame_h = frame_top + frame_bottom

    if isinstance(margin, (tuple, list)):
        mx, my = max(0, int(margin[0])), max(0, int(margin[1]))
    else:
        mx = my = max(0, int(margin))

    hard_w = max(120, avail.width() - frame_w)
    hard_h = max(120, avail.height() - frame_h)

    avail_margin_w = max(120, avail.width() - frame_w - mx)
    avail_margin_h = max(120, avail.height() - frame_h - my)
    if max_ratio is not None and 0.0 < float(max_ratio) <= 1.0:
        ratio_w = max(120, int(round(avail.width() * float(max_ratio))) - frame_w)
        ratio_h = max(120, int(round(avail.height() * float(max_ratio))) - frame_h)
        max_w = min(hard_w, avail_margin_w, ratio_w)
        max_h = min(hard_h, avail_margin_h, ratio_h)
    else:
        max_w = min(hard_w, avail_margin_w)
        max_h = min(hard_h, avail_margin_h)

    cur_min = QtWidgets.QWidget.minimumSize(window)
    if min_size is not None:
        req_min_w, req_min_h = max(0, int(min_size[0])), max(0, int(min_size[1]))
    else:
        req_min_w, req_min_h = cur_min.width(), cur_min.height()

    eff_min_w = min(req_min_w, max_w) if req_min_w > 0 else 0
    eff_min_h = min(req_min_h, max_h) if req_min_h > 0 else 0
    if min_size is not None or cur_min.width() > max_w or cur_min.height() > max_h:
        window.setMinimumSize(eff_min_w, eff_min_h)

    cur_sz = QtWidgets.QWidget.size(window)
    cur_w, cur_h = cur_sz.width(), cur_sz.height()

    if only_if_overflow:
        overflow_w = cur_w > hard_w
        overflow_h = cur_h > hard_h
        if overflow_w or overflow_h:
            target_w = max(eff_min_w, min(cur_w, max_w) if overflow_w else cur_w)
            target_h = max(eff_min_h, min(cur_h, max_h) if overflow_h else cur_h)
            window.resize(target_w, target_h)
    else:
        if preferred_size is not None:
            pref_w, pref_h = int(preferred_size[0]), int(preferred_size[1])
        elif window.testAttribute(QtCore.Qt.WA_Resized) and cur_w > 0 and cur_h > 0:
            pref_w, pref_h = cur_w, cur_h
        else:
            lay = window.layout()
            if lay is not None:
                lay.activate()
            sh = QtWidgets.QWidget.sizeHint(window)
            pref_w = max(eff_min_w, sh.width() if sh.isValid() else cur_w)
            pref_h = max(eff_min_h, sh.height() if sh.isValid() else cur_h)
        target_w = max(eff_min_w, min(pref_w, max_w))
        target_h = max(eff_min_h, min(pref_h, max_h))
        window.resize(target_w, target_h)

    actual_sz = QtWidgets.QWidget.size(window)
    actual_w, actual_h = actual_sz.width(), actual_sz.height()
    outer_w = actual_w + frame_w
    outer_h = actual_h + frame_h

    max_fx = avail.left() + max(0, avail.width() - outer_w)
    max_fy = avail.top() + max(0, avail.height() - outer_h)

    def _centered_origin():
        resolved_parent = parent
        if resolved_parent is None:
            try:
                resolved_parent = window.parentWidget()
            except RuntimeError:
                resolved_parent = None
        anchor = None
        if resolved_parent is not None:
            try:
                pwin = resolved_parent.window()
                if pwin is not None and pwin.isVisible():
                    pc = QtWidgets.QWidget.frameGeometry(pwin).center()
                    if avail.contains(pc):
                        anchor = pc
            except RuntimeError:
                anchor = None
        if anchor is None:
            anchor = avail.center()
        return anchor.x() - outer_w // 2, anchor.y() - outer_h // 2

    cur_pos = QtWidgets.QWidget.frameGeometry(window).topLeft()
    if only_if_overflow:
        in_bounds = (avail.left() <= cur_pos.x() <= max_fx) and (avail.top() <= cur_pos.y() <= max_fy)
        if not in_bounds:
            cur_frame = QtCore.QRect(cur_pos.x(), cur_pos.y(), outer_w, outer_h)
            if not avail.intersects(cur_frame):
                fx, fy = _centered_origin()
            else:
                fx, fy = cur_pos.x(), cur_pos.y()
            fx = max(avail.left(), min(fx, max_fx))
            fy = max(avail.top(), min(fy, max_fy))
            window.move(fx, fy)
        else:
            fx, fy = cur_pos.x(), cur_pos.y()
    else:
        if center:
            fx, fy = _centered_origin()
        else:
            fx, fy = cur_pos.x(), cur_pos.y()
        fx = max(avail.left(), min(fx, max_fx))
        fy = max(avail.top(), min(fy, max_fy))
        window.move(fx, fy)

    return QtCore.QRect(fx, fy, actual_w, actual_h)


class _WindowScreenFitter(QtCore.QObject):
    """Single top-level QEvent.Show filter ensuring a dialog always fits its active screen."""

    def __init__(
        self,
        window,
        *,
        preferred_size=None,
        min_size=None,
        parent=None,
        margin=(24, 48),
        max_ratio=0.92,
        center=True,
        available_rect=None,
    ):
        super().__init__(window)
        self._window_ref = weakref.ref(window)
        self._parent_ref = weakref.ref(parent) if parent is not None else None
        self.preferred_size = tuple(preferred_size) if preferred_size is not None else None
        self.min_size = tuple(min_size) if min_size is not None else None
        self.margin = margin
        self.max_ratio = max_ratio
        self.center = bool(center)
        self.available_rect = available_rect
        cur = QtWidgets.QWidget.size(window)
        self._configured_size = (
            (cur.width(), cur.height())
            if window.testAttribute(QtCore.Qt.WA_Resized)
            else self.preferred_size
        )
        self._shown_once = False
        self._fitting = False

    def configure(
        self,
        *,
        preferred_size=None,
        min_size=None,
        parent=None,
        margin=(24, 48),
        max_ratio=0.92,
        center=True,
        available_rect=None,
    ):
        self.preferred_size = tuple(preferred_size) if preferred_size is not None else None
        self.min_size = tuple(min_size) if min_size is not None else None
        self._parent_ref = weakref.ref(parent) if parent is not None else None
        self.margin = margin
        self.max_ratio = max_ratio
        self.center = bool(center)
        self.available_rect = available_rect
        win = self._window_ref()
        if win is not None:
            cur = QtWidgets.QWidget.size(win)
            self._configured_size = (
                (cur.width(), cur.height())
                if win.testAttribute(QtCore.Qt.WA_Resized)
                else self.preferred_size
            )

    def _resolve_override(self):
        return self.available_rect() if callable(self.available_rect) else self.available_rect

    def _resolve_parent(self, window):
        if self._parent_ref is not None:
            p = self._parent_ref()
            if p is not None:
                return p
        try:
            return window.parentWidget()
        except RuntimeError:
            return None

    def fit_now(self, *, only_if_overflow=False, available_rect=None):
        window = self._window_ref()
        if window is None or self._fitting:
            return QtCore.QRect()
        if window.isMaximized() or window.isFullScreen():
            return QtWidgets.QWidget.geometry(window)
        override = available_rect if available_rect is not None else self._resolve_override()
        self._fitting = True
        try:
            pref = self.preferred_size
            if not only_if_overflow and pref is not None:
                cur = QtWidgets.QWidget.size(window)
                if (
                    window.testAttribute(QtCore.Qt.WA_Resized)
                    and self._configured_size is not None
                    and (cur.width(), cur.height()) != self._configured_size
                ):
                    pref = (cur.width(), cur.height())
            return fit_window_to_screen(
                window,
                preferred_size=None if only_if_overflow else pref,
                min_size=self.min_size,
                parent=self._resolve_parent(window),
                margin=self.margin,
                max_ratio=self.max_ratio,
                center=False if only_if_overflow else self.center,
                available_rect=override,
                only_if_overflow=only_if_overflow,
            )
        finally:
            self._fitting = False

    def eventFilter(self, watched, event):
        if event.type() == QtCore.QEvent.Show and watched is self._window_ref():
            if not self._fitting and not watched.isMaximized() and not watched.isFullScreen():
                if not self._shown_once and not event.spontaneous():
                    self.fit_now(only_if_overflow=False)
                    self._shown_once = True
                else:
                    self.fit_now(only_if_overflow=True)
        return super().eventFilter(watched, event)


def fit_on_show(
    window,
    *,
    preferred_size=None,
    min_size=None,
    parent=None,
    margin=(24, 48),
    max_ratio=0.92,
    center=True,
    available_rect=None,
):
    """Install (or update) a single top-level QEvent.Show screen-fitting hook on ``window``."""
    existing = getattr(window, "_ii_screen_fitter", None)
    if isinstance(existing, _WindowScreenFitter):
        existing.configure(
            preferred_size=preferred_size,
            min_size=min_size,
            parent=parent,
            margin=margin,
            max_ratio=max_ratio,
            center=center,
            available_rect=available_rect,
        )
        return existing
    fitter = _WindowScreenFitter(
        window,
        preferred_size=preferred_size,
        min_size=min_size,
        parent=parent,
        margin=margin,
        max_ratio=max_ratio,
        center=center,
        available_rect=available_rect,
    )
    window._ii_screen_fitter = fitter
    window.installEventFilter(fitter)
    return fitter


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
    """Create a themed QMenu with opaque popup corner attributes."""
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
    fit_screen=True,
    margin=(24, 48),
    max_ratio=0.92,
    center=True,
):
    """Apply uniform dialog chrome, screen auto-fit, theme, and top-level live i18n."""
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
    if fit_screen:
        fit_on_show(
            dialog,
            preferred_size=size,
            min_size=min_size,
            parent=dialog.parentWidget(),
            margin=margin,
            max_ratio=max_ratio,
            center=center,
        )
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
