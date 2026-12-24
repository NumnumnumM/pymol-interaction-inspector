"""Local inspector design tokens and stylesheets derived from PyMOL's native Qt surface."""

from string import Template

try:
    from pymol.gui import get_qtwindow
except ImportError:
    def get_qtwindow():
        return None
from .constants import KINDS
from .qt_compat import QtCore, QtGui, QtWidgets


# Unified design tokens (integer px only — crisp at 100%/125%/150%/200% DPI)
FONT_MICRO = 11     # badges, pills, KPI captions
FONT_SMALL = 12     # muted hints, table headers, compact toolbar controls
FONT_BODY = 13      # body text, form labels, inputs, standard buttons, section titles
FONT_TITLE = 15     # window / dialog / panel titles
FONT_METRIC = 18    # KPI figures and primary evidence metrics
CONTROL_HEIGHT = 30 # standard QComboBox / QSpinBox / QLineEdit / QPushButton
COMPACT_HEIGHT = 24 # compact toolbar / chip / inline action controls


def _measure_font_height(font, pixel_size):
    """Return integer line height for ``font`` (or the plugin's UI font at ``pixel_size``)."""
    app = QtWidgets.QApplication.instance()
    if app is None:
        return int(pixel_size)
    if font is None:
        resolved = QtGui.QFont("Segoe UI")
        resolved.setPixelSize(int(pixel_size))
    else:
        resolved = font
    return int(QtGui.QFontMetrics(resolved).height())


def control_height(font=None):
    """Metric-derived height for standard inputs/buttons (30px floor at 100% DPI)."""
    return max(CONTROL_HEIGHT, _measure_font_height(font, FONT_BODY) + 10)


def compact_height(font=None):
    """Metric-derived height for compact chips/toolbar buttons (24px floor at 100% DPI)."""
    return max(COMPACT_HEIGHT, _measure_font_height(font, FONT_SMALL) + 6)


def build_dialog_header(title, subtitle="", *, dot=True):
    """Create a uniform dialog header: brand dot aligned to 15px title row, optional 12px subtitle."""
    header = QtWidgets.QVBoxLayout()
    header.setContentsMargins(0, 0, 0, 0)
    header.setSpacing(2)
    title_row = QtWidgets.QHBoxLayout()
    title_row.setContentsMargins(0, 0, 0, 0)
    title_row.setSpacing(8)
    if dot:
        badge = QtWidgets.QLabel()
        badge.setObjectName("iiBrandDot")
        title_row.addWidget(badge, 0, QtCore.Qt.AlignVCenter)
    title_label = QtWidgets.QLabel(title)
    title_label.setObjectName("iiHeading")
    title_row.addWidget(title_label, 1)
    header.addLayout(title_row)
    subtitle_label = None
    if subtitle is not None:
        subtitle_label = QtWidgets.QLabel(subtitle)
        subtitle_label.setObjectName("iiMuted")
        subtitle_label.setWordWrap(True)
        subtitle_label.setMinimumWidth(0)
        if not subtitle:
            subtitle_label.hide()
        header.addWidget(subtitle_label)
    return header, title_label, subtitle_label


def uniform_form_fields(form, *widgets):
    """Configure a QFormLayout so every non-fixed input spans identical left and right edges."""
    form.setLabelAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
    form.setFieldGrowthPolicy(QtWidgets.QFormLayout.AllNonFixedFieldsGrow)
    for widget in widgets:
        if widget is not None:
            widget.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)


def make_section_title(text):
    label = QtWidgets.QLabel(text)
    label.setObjectName("iiSectionTitle")
    return label


def make_divider():
    line = QtWidgets.QFrame()
    line.setObjectName("iiDivider")
    line.setFrameShape(QtWidgets.QFrame.NoFrame)
    line.setFixedHeight(1)
    return line


def align_form_labels(*forms, min_width=0):
    """Equalize left label widths across one or more QFormLayouts."""
    labels = []
    for form in forms:
        if form is None:
            continue
        for row in range(form.rowCount()):
            item = form.itemAt(row, QtWidgets.QFormLayout.LabelRole)
            widget = item.widget() if item is not None else None
            if isinstance(widget, QtWidgets.QLabel):
                labels.append(widget)
    if not labels:
        return 0
    for lbl in labels:
        lbl.setMinimumWidth(0)
    width = max([int(min_width)] + [lbl.sizeHint().width() for lbl in labels])
    for lbl in labels:
        lbl.setMinimumWidth(width)
    return width


def apply_dialog_theme(dialog, theme, extra_qss=""):
    """Apply the unified PluginTheme palette and stylesheet to a dialog or panel."""
    if theme is None:
        return
    dialog.setPalette(theme.palette(dialog.palette()))
    qss = PANEL_STYLE.substitute(theme.values)
    if extra_qss:
        qss = qss + "\n" + extra_qss
    dialog.setStyleSheet(qss)


def host_background():
    """Read the styled object-panel surface, including when its tab is hidden."""
    window = get_qtwindow()
    if not isinstance(window, QtWidgets.QMainWindow):
        return QtWidgets.QApplication.palette().window().color().name()
    # The contents frame and toolbar have their own PyMOL stylesheets. The
    # surrounding QDockWidget can still report the operating system's palette.
    surface = getattr(window, "contentsPanelFrame", None)
    if not isinstance(surface, QtWidgets.QWidget):
        surface = getattr(window, "topToolBar", None)
    if not isinstance(surface, QtWidgets.QWidget):
        surface = window.findChild(QtWidgets.QToolBar) or window.menuWidget() or window
    surface.ensurePolished()
    return surface.palette().color(surface.backgroundRole()).name()


def _mix(left, right, weight):
    a, b = QtGui.QColor(left), QtGui.QColor(right)
    return QtGui.QColor(*(round(x + (y - x) * weight)
                          for x, y in zip(a.getRgb()[:3], b.getRgb()[:3]))).name()


def _luminance(color):
    channels = QtGui.QColor(color).getRgbF()[:3]
    linear = [v / 12.92 if v <= .04045 else ((v + .055) / 1.055) ** 2.4 for v in channels]
    return sum(channel * weight for channel, weight in zip(linear, (.2126, .7152, .0722)))


def _contrast(a, b):
    lo, hi = sorted((_luminance(a), _luminance(b)))
    return (hi + .05) / (lo + .05)


def _legible(color, backgrounds):
    """Keep the original hue when it has enough contrast on each surface."""
    if all(_contrast(color, bg) >= 4.5 for bg in backgrounds):
        return color
    pole = max(("#000000", "#ffffff"), key=lambda p: min(_contrast(p, bg) for bg in backgrounds))
    for step in range(1, 11):
        candidate = _mix(color, pole, step / 10)
        if all(_contrast(candidate, bg) >= 4.5 for bg in backgrounds):
            return candidate
    return pole


class PluginTheme:
    def __init__(self, base, font=None):
        self.background = base
        dark = _luminance(base) < .179
        opposite = "#ffffff" if dark else "#000000"
        surface = _mix(base, opposite, .058 if dark else .038)
        canvas = _mix(base, "#000000", .16) if dark else "#ffffff"
        raised = _mix(base, opposite, .098 if dark else .070)
        hover = _mix(base, opposite, .145 if dark else .105)
        pressed = _mix(base, opposite, .072 if dark else .140)
        grounds = (base, surface, canvas, raised, hover)
        text = _legible("#f4f5f7" if dark else "#1b1f23", grounds)
        muted = _legible("#adb5bd" if dark else "#57606a", grounds)
        primary = "#1f85e5" if dark else "#0969da"
        primary_hover = "#3394f0" if dark else "#0550ae"
        primary_pressed = "#166ec2" if dark else "#033d8b"
        mint = _legible("#5eb8ff" if dark else primary, grounds)
        accent = mint
        accent_bg = _mix(base, primary, .18 if dark else .11)
        accent_border = _mix(base, accent, .46 if dark else .36)
        side_a = _legible("#f4b678" if dark else "#9a500c", grounds)
        side_b = mint
        side_a_bg = _mix(base, side_a, .16 if dark else .12)
        side_b_bg = _mix(base, side_b, .16 if dark else .12)
        side_a_border = _mix(base, side_a, .38 if dark else .30)
        side_b_border = _mix(base, side_b, .38 if dark else .30)
        warn = _legible("#f3c16e" if dark else "#b45309", grounds)
        warn_bg = _mix(base, warn, .15 if dark else .11)
        warn_border = _mix(base, warn, .38 if dark else .32)
        ok = _legible("#5eead4" if dark else "#0f766e", grounds)
        selected = _mix(base, primary, .22 if dark else .12)
        select_ink = _legible(text, (selected,))
        border = _mix(base, opposite, .17 if dark else .18)
        border_strong = _mix(base, opposite, .29 if dark else .30)
        divider = _mix(base, opposite, .12 if dark else .13)
        ctl_h = control_height(font)
        cmp_h = compact_height(font)
        ctl_inner = max(20, ctl_h - 2)
        cmp_inner = max(18, cmp_h - 2)
        self.dark = dark
        self.control_height = ctl_h
        self.compact_height = cmp_h
        self.values = dict(
            base=base, surface=surface, canvas=canvas, raised=raised, hover=hover, pressed=pressed,
            text=text, muted=muted, mint=mint, accent=accent,
            accent_bg=accent_bg, accent_border=accent_border,
            side_a=side_a, side_b=side_b,
            side_a_bg=side_a_bg, side_b_bg=side_b_bg,
            side_a_border=side_a_border, side_b_border=side_b_border,
            warn=warn, warn_bg=warn_bg, warn_border=warn_border, ok=ok,
            selected=selected, select_ink=select_ink,
            button_ink="#ffffff", primary=primary, primary_hover=primary_hover,
            primary_pressed=primary_pressed, focus=mint,
            water=_legible("#84cef5" if dark else "#1f6c96", grounds),
            border=border, border_strong=border_strong, divider=divider,
            action_fill=primary,
            disabled_ink=_mix(text, base, .40),
            chrome="#e0e4e7",  # native dock glyphs are dark on Windows
            font_micro=FONT_MICRO,
            font_small=FONT_SMALL,
            font_body=FONT_BODY,
            font_title=FONT_TITLE,
            font_metric=FONT_METRIC,
            control_h=ctl_h,
            control_inner_h=ctl_inner,
            compact_h=cmp_h,
            compact_inner_h=cmp_inner,
            spin_btn_h=max(12, ctl_inner // 2),
            spin_btn_compact_h=max(10, cmp_inner // 2),
        )
        self.table_grounds = (base, surface, canvas)
        self._category_colors = {}
        self._category_tints = {}
        for kind, (_label, hex_color) in KINDS.items():
            ink, bg, bd = self.category_tint(hex_color)
            self.values["kind_" + kind + "_ink"] = ink
            self.values["kind_" + kind + "_bg"] = bg
            self.values["kind_" + kind + "_border"] = bd

    def category(self, color):
        if color not in self._category_colors:
            self._category_colors[color] = QtGui.QColor(_legible(color, self.table_grounds)).name()
        return self._category_colors[color]

    def category_tint(self, color):
        """Return (ink, pill_bg, pill_border) adapted to dark or light surfaces."""
        if color not in self._category_tints:
            ink = self.category(color)
            bg = _mix(self.background, color, .16 if self.dark else .11)
            border = _mix(self.background, color, .42 if self.dark else .34)
            self._category_tints[color] = (ink, bg, border)
        return self._category_tints[color]

    def palette(self, palette):
        palette = QtGui.QPalette(palette)
        roles = {"Window": "base", "WindowText": "text", "Base": "base", "AlternateBase": "surface",
                 "Text": "text", "Button": "raised", "ButtonText": "text",
                 "Highlight": "selected", "HighlightedText": "select_ink"}
        for role, key in roles.items():
            palette.setColor(getattr(QtGui.QPalette, role), QtGui.QColor(self.values[key]))
        palette.setColor(QtGui.QPalette.Disabled, QtGui.QPalette.ButtonText,
                         QtGui.QColor(self.values["disabled_ink"]))
        return palette


def _build_kind_chip_rules():
    lines = []
    for kind in KINDS:
        lines.append(
            'QPushButton#iiKind[kind="{k}"] {{'
            'border:1px solid $kind_{k}_border; background:$kind_{k}_bg; color:$kind_{k}_ink;'
            '}}\n'
            'QPushButton#iiKind[kind="{k}"]:hover {{'
            'background:$hover; border-color:$kind_{k}_ink;'
            '}}\n'
            'QPushButton#iiKind[kind="{k}"][excluded="true"] {{'
            'background:transparent; border:1px solid $divider; color:$muted;'
            '}}\n'
            'QPushButton#iiTypeChip[kind="{k}"]:checked, '
            'QPushButton#iiCmpTypeChip[kind="{k}"]:checked {{'
            'color:$kind_{k}_ink; background:$kind_{k}_bg; border:1px solid $kind_{k}_border;'
            '}}'.format(k=kind)
        )
    return "\n".join(lines)


PANEL_STYLE = Template("""
QWidget {
    font-family:"Segoe UI Variable Text","Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    font-size:${font_body}px;
}
QWidget#iiPanel, QWidget#iiPanelContent, QScrollArea#iiPanelScroll,
QDialog#iiDialog, QWidget#iiDialog, QDialog[iiDialog="true"], QWidget[iiDialog="true"],
QDialog#iiSettings, QDialog#iiReview, QDialog#iiDiagramWindow, QDialog#iiAbout,
QWidget#iiLigandDiagram, QWidget#iiInteractionMap {
    background:$base; color:$text;
}
QLabel {color:$text; background:transparent;}
QLabel#iiHeading, QLabel#iiPanelTitle {font-size:${font_title}px; font-weight:600; color:$text;}
QLabel#iiSectionTitle {font-size:${font_body}px; font-weight:600; color:$text; padding:2px 0 0 0;}
QWidget#iiEmptyState {background:transparent;}
QLabel#iiEmptyHeading {font-size:${font_metric}px; font-weight:600; color:$text;}
QLabel#iiStepNumber {
    font-size:${font_micro}px; font-weight:700; color:$accent;
    background:$side_b_bg; border:1px solid $side_b_border;
    border-radius:11px; min-width:22px; max-width:22px; min-height:22px; max-height:22px;
}
QLabel#iiStepTitle {font-size:${font_body}px; font-weight:600; color:$text;}
QFrame#iiTargetCard {
    background:$surface; border:1px solid $border; border-radius:8px;
}
QFrame#iiContextCard, QFrame#iiCard, QFrame#iiKpiCard {
    background:$surface; border:1px solid $divider; border-radius:8px;
}
QFrame#iiDivider, QFrame#iiSectionDivider {
    background:$divider; border:0; min-height:1px; max-height:1px;
}
QLabel#iiKpiLabel, QLabel#iiKpiSub {font-size:${font_micro}px; color:$muted; font-weight:500;}
QLabel#iiKpiValue_ok {font-size:${font_metric}px; font-weight:700; color:$ok;}
QLabel#iiKpiValue_accent {font-size:${font_metric}px; font-weight:700; color:$accent;}
QLabel#iiKpiValue_side_a {font-size:${font_metric}px; font-weight:700; color:$side_a;}
QLabel#iiKpiValue_side_b {font-size:${font_metric}px; font-weight:700; color:$side_b;}
QLabel#iiKpiValue_text {font-size:${font_metric}px; font-weight:700; color:$text;}
QLabel#iiWsBadge {
    font-size:${font_micro}px; font-weight:600; color:$accent;
    background:$accent_bg; border:1px solid $accent_border;
    border-radius:4px; padding:1px 6px;
}
QLabel#iiBrandDot {
    background:$accent; border-radius:4px;
    min-width:8px; max-width:8px; min-height:8px; max-height:8px;
}
QPushButton#iiHeaderIcon, QPushButton#iiMoreButton {
    background:transparent; color:$muted; border:1px solid transparent;
    border-radius:6px; padding:0px;
}
QPushButton#iiHeaderIcon:hover, QPushButton#iiMoreButton:hover {background:$hover; color:$text;}
QPushButton#iiHeaderIcon:pressed, QPushButton#iiMoreButton:pressed {background:$pressed;}
QPushButton#iiHeaderIcon::menu-indicator, QPushButton#iiMoreButton::menu-indicator {width:0; height:0;}
QPushButton, QToolButton {
    background:transparent; color:$text; border:1px solid transparent;
    border-radius:6px; padding:0 10px; font-size:${font_body}px;
}
QPushButton:hover, QToolButton:hover {background:$hover;}
QPushButton:pressed, QToolButton:pressed {background:$pressed;}
QPushButton:disabled, QToolButton:disabled {color:$disabled_ink;}
QDialog QPushButton, QPushButton#iiSecondaryBtn {
    background:$raised; color:$text; border:1px solid $border;
    border-radius:6px; min-height:${control_inner_h}px; max-height:${control_inner_h}px; padding:0 12px;
    font-size:${font_body}px; font-weight:500;
}
QDialog QPushButton:hover, QPushButton#iiSecondaryBtn:hover {
    background:$hover; border-color:$border_strong;
}
QDialog QPushButton:pressed, QPushButton#iiSecondaryBtn:pressed {background:$pressed;}
QDialog QPushButton:disabled, QPushButton#iiSecondaryBtn:disabled {
    color:$disabled_ink; background:$surface; border-color:$divider;
}
QPushButton#iiSecondaryBtn[compact="true"], QDialog QPushButton[compact="true"] {
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 9px; font-size:${font_small}px;
}
QPushButton#iiRun, QPushButton#iiExport,
QDialog QPushButton#iiRun, QDialog QPushButton#iiExport {
    font-size:${font_body}px; font-weight:600; color:$button_ink;
    background:$action_fill; border:1px solid transparent;
    border-radius:6px; min-height:${control_inner_h}px; max-height:${control_inner_h}px; padding:0 14px;
}
QPushButton#iiRun:hover, QPushButton#iiExport:hover,
QDialog QPushButton#iiRun:hover, QDialog QPushButton#iiExport:hover {background:$primary_hover;}
QPushButton#iiRun:pressed, QPushButton#iiExport:pressed,
QDialog QPushButton#iiRun:pressed, QDialog QPushButton#iiExport:pressed {background:$primary_pressed;}
QPushButton#iiRun:disabled, QPushButton#iiExport:disabled,
QDialog QPushButton#iiRun:disabled, QDialog QPushButton#iiExport:disabled {
    background:$surface; color:$disabled_ink; border-color:$border;
}
QPushButton#iiExport::menu-indicator, QPushButton#iiToolPill::menu-indicator {width:0; height:0;}
QPushButton#iiWarnPill {
    background:$surface; color:$muted; border:1px solid $divider;
    border-radius:6px; min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_small}px; font-weight:600;
}
QPushButton#iiWarnPill[hasWarnings="true"] {
    background:$warn_bg; color:$warn; border:1px solid $warn_border;
}
QPushButton#iiWarnPill:hover {background:$hover; border-color:$border_strong; color:$text;}
QPushButton#iiWarnPill[hasWarnings="true"]:hover {border-color:$warn; color:$warn;}
QPushButton#iiWarnPill:disabled {color:$disabled_ink; background:$base; border-color:$divider;}
QFrame#iiFooterBar {
    background:transparent; border:0; border-top:1px solid $divider; border-radius:0;
}
QPushButton#iiToolPill {
    background:$raised; color:$text; border:1px solid $border;
    border-radius:6px; min-height:${control_inner_h}px; max-height:${control_inner_h}px; padding:0 10px;
    font-size:${font_body}px; font-weight:500;
}
QPushButton#iiToolPill[compact="true"] {
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px; font-size:${font_small}px;
}
QPushButton#iiToolPill:hover {background:$hover; border-color:$accent_border; color:$text;}
QPushButton#iiToolPill:pressed {background:$pressed;}
QPushButton#iiToolPill:disabled {color:$disabled_ink; background:$base; border-color:$divider;}
QProgressBar {background:$raised; border:0; border-radius:2px;}
QProgressBar::chunk {background:$primary; border-radius:2px;}
QStackedWidget#iiStatusArea QPushButton#iiTextAction, QPushButton#iiStatusAction {
    font-size:${font_small}px; min-height:${compact_inner_h}px; max-height:${compact_inner_h}px;
    padding:0 8px; color:$muted; border:1px solid transparent; border-radius:5px;
}
QPushButton#iiContextAction {
    font-size:${font_small}px; font-weight:500;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px;
    padding:0 8px; color:$accent;
    background:$accent_bg; border:1px solid transparent; border-radius:5px;
}
QPushButton#iiStatusAction:hover, QPushButton#iiContextAction:hover {
    color:$text; background:$hover; border-color:$accent_border;
}
QToolButton#iiFilterButton {
    font-size:${font_body}px; color:$text; background:$surface; border:1px solid $border;
    border-radius:6px; min-height:${control_inner_h}px; max-height:${control_inner_h}px; padding:0 24px 0 10px;
}
QToolButton#iiFilterButton[iconOnly="true"] {
    padding:0px; min-width:${control_inner_h}px; max-width:${control_inner_h}px;
}
QToolButton#iiFilterButton[iconOnly="true"]::menu-indicator {width:0; height:0; image:none;}
QToolButton#iiFilterButton:hover {background:$hover; border-color:$border_strong;}
QToolButton#iiFilterButton:disabled {color:$disabled_ink; background:$base; border-color:$divider;}
QToolButton#iiFilterButton::menu-indicator {
    subcontrol-origin:padding; subcontrol-position:right center; right:7px; width:10px; height:8px;
}
QLabel#iiMuted {color:$muted; font-size:${font_small}px;}
QLabel#iiA, QLabel#iiB {
    font-size:${font_small}px; font-weight:600; border-radius:6px;
    min-height:${control_inner_h}px; max-height:${control_inner_h}px; padding:0 8px;
}
QLabel#iiA {color:$side_a; background:$side_a_bg; border:1px solid $side_a_border;}
QLabel#iiB {color:$side_b; background:$side_b_bg; border:1px solid $side_b_border;}
QWidget#iiEvidenceZone {
    background:$surface; border:1px solid $border; border-radius:8px;
}
QPushButton#iiReturnView {
    background:$accent_bg; color:$accent; border:1px solid $accent_border;
    border-radius:6px; min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 9px;
    font-size:${font_small}px; font-weight:600;
}
QPushButton#iiReturnView:hover {background:$selected; color:$select_ink; border-color:$accent;}
QPushButton#iiReturnView:disabled {background:$surface; color:$disabled_ink; border-color:$divider;}
QPushButton#iiDisclosure {
    color:$muted; border:1px solid transparent;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_small}px; border-radius:5px;
}
QPushButton#iiDisclosure:hover {color:$text; background:$hover;}
QPushButton#iiDisclosure::menu-indicator {width:0; height:0;}
QPushButton#iiTextAction, QToolButton#iiTextAction {
    color:$muted; border:1px solid transparent;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_small}px; border-radius:5px;
}
QToolButton#iiTextAction[iconOnly="true"] {
    padding:0px; min-width:${compact_inner_h}px;
}
QPushButton#iiTextAction:hover, QToolButton#iiTextAction:hover {color:$text; background:$hover;}
QPushButton#iiTextAction:checked {background:$selected; color:$select_ink;}
QToolButton#iiViewButton {
    color:$muted; border:1px solid transparent;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px;
    padding:0 16px 0 8px; font-size:${font_small}px;
}
QTabWidget#iiResultPages::pane {border:0; background:$base;}

/* CompactCards filter strip & popup menu (unified compact_inner_h -> exact 24px parity) */
QPushButton#iiKind, QPushButton#iiKindAll, QToolButton#iiKindMore {
    border:1px solid $divider; border-radius:11px; background:$surface;
    color:$text; padding:0 8px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px;
    font-size:${font_small}px; font-weight:500;
}
QPushButton#iiKind:hover, QPushButton#iiKindAll:hover, QToolButton#iiKindMore:hover {
    background:$hover; border-color:$border_strong;
}
QToolButton#iiKindMore {
    border:1px dashed $border; color:$muted; padding:0 7px;
}
QToolButton#iiKindMore:hover {background:$hover; color:$text; border-color:$border_strong;}
QToolButton#iiKindMore::menu-indicator {image:none; width:0; height:0;}
QPushButton#iiKind[excluded="true"] {
    background:transparent; border:1px solid $divider; color:$muted;
}
QPushButton#iiKindAll:checked {
    background:$accent_bg; border-color:$accent_border; color:$text; font-weight:600;
}
QWidget#iiTypeMenu {background:transparent; color:$text;}
QLabel#iiTypeMenuHeading {color:$muted; padding:4px 4px 8px; font-size:${font_small}px; font-weight:600;}
QWidget#iiTypeMenu QPushButton#iiKindAll {
    text-align:left; padding:0 8px; border-radius:5px; border:0; background:transparent;
    min-height:${control_inner_h}px; max-height:${control_inner_h}px;
}
QWidget#iiTypeMenu QPushButton#iiKindAll:checked {background:$selected; color:$select_ink;}
QPushButton#iiMenuKind {
    text-align:left; border:0; border-radius:4px; background:transparent;
    color:$text; padding:0 6px; font-size:${font_body}px; font-weight:400;
}
QPushButton#iiMenuKind:hover {background:$hover;}
QPushButton#iiMenuKind[excluded="true"] {color:$muted;}
QPushButton#iiEvidenceFilter {
    background:$base; color:$text; border:0; padding:2px 6px; border-radius:4px; font-size:${font_small}px;
}
QPushButton#iiEvidenceFilter:hover, QToolButton#iiScope:hover {background:$hover;}
QPushButton#iiEvidenceFilter:checked {background:$selected; color:$select_ink; font-weight:600;}
QToolButton#iiScope {
    background:$surface; color:$accent; border:0; padding:2px 6px; border-radius:4px; font-size:${font_small}px;
}

/* EvidencePanel roles (eliminates per-label setStyleSheet storms) */
QWidget#evidencePanel, QWidget#evidenceBody, QScrollArea#evidenceScroll, QWidget#evidenceViewport {
    background:transparent; color:$text;
}
QWidget#evidencePanel QLabel {background:transparent; color:$text; border:0; padding:0; font-size:${font_body}px;}
QWidget#evidencePanel QLabel#evidenceTitle {font-size:${font_title}px; font-weight:600; color:$text;}
QWidget#evidencePanel QLabel#evidenceValue {font-size:${font_metric}px; font-weight:600; color:$text;}
QWidget#evidencePanel QLabel#evidenceKind,
QWidget#evidencePanel QLabel#evidenceCaption,
QWidget#evidencePanel QLabel#evidenceAtoms {color:$muted; font-size:${font_small}px; font-weight:400;}
QWidget#evidencePanel QLabel#evidenceEndpoint {font-size:${font_body}px; font-weight:600; color:$text;}
QWidget#evidencePanel[compact="true"] QLabel#evidenceValue {font-size:${font_title}px; font-weight:600;}
QWidget#evidencePanel[compact="true"] QLabel#evidenceValue[primaryMetric="true"] {font-size:${font_metric}px; font-weight:600;}
QWidget#evidencePanel[compact="true"] QLabel#evidenceValue[missingMetric="true"] {color:$muted; font-size:${font_body}px; font-weight:400;}
QWidget#evidencePanel QToolButton {
    background:transparent; color:$text; border:1px solid transparent; border-radius:6px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 9px;
    font-size:${font_small}px; font-weight:500;
}
QWidget#evidencePanel QToolButton:hover {background:$hover; border-color:$border; color:$text;}
QWidget#evidencePanel[compact="true"] QToolButton {color:$muted; padding:0 8px;}
QWidget#evidencePanel[compact="true"] QToolButton:hover {color:$text;}
QLabel#iiEvidenceTitle {color:$text; font-size:${font_body}px; font-weight:600;}

/* DiagramBackButton, LigandDiagram, DiagramWindow, InteractionMap & ZoomPill */
QPushButton#iiDiagramBack,
QWidget#iiLigandDiagram QPushButton#iiDiagramBack,
QDialog#iiDiagramWindow QPushButton#iiDiagramBack {
    background:$selected; color:$select_ink;
    border:1px solid $accent; border-radius:6px; padding:0 10px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px;
    font-size:${font_small}px; font-weight:600;
}
QPushButton#iiDiagramBack:hover,
QWidget#iiLigandDiagram QPushButton#iiDiagramBack:hover,
QDialog#iiDiagramWindow QPushButton#iiDiagramBack:hover {background:$hover;}
QPushButton#iiDiagramBack:pressed,
QWidget#iiLigandDiagram QPushButton#iiDiagramBack:pressed,
QDialog#iiDiagramWindow QPushButton#iiDiagramBack:pressed {background:$surface;}
QPushButton#iiDiagramBack:focus,
QWidget#iiLigandDiagram QPushButton#iiDiagramBack:focus,
QDialog#iiDiagramWindow QPushButton#iiDiagramBack:focus {border-color:$focus;}
QWidget#iiLigandDiagram QLabel, QWidget#iiInteractionMap QLabel {
    background:transparent; color:$muted; font-size:${font_small}px;
}
QWidget#iiLigandDiagram QLabel#iiDiagramViewLabel {color:$text; font-size:${font_small}px; font-weight:600;}
QWidget#iiLigandDiagram QLabel#iiDiagramDisclaimer,
QLabel#iiDiagramHint {color:$muted; font-size:${font_small}px;}
QWidget#iiLigandDiagram QLabel#iiDiagramDisclaimer {font-size:${font_micro}px;}
QWidget#iiLigandDiagram QPushButton, QWidget#iiInteractionMap QPushButton {
    background:$surface; color:$text; border:1px solid $border;
    border-radius:6px; font-size:${font_small}px; padding:0 8px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px;
}
QWidget#iiLigandDiagram QPushButton:hover, QWidget#iiInteractionMap QPushButton:hover {
    background:$hover; border-color:$accent;
}
QWidget#iiLigandDiagram QPushButton:disabled, QWidget#iiInteractionMap QPushButton:disabled {
    color:$disabled_ink; background:$base; border-color:$divider;
}
QWidget#iiLigandDiagram QPushButton#iiOpenDiagramWindow {
    background:$accent_bg; color:$accent; border:1px solid $accent_border;
    border-radius:6px; padding:0 9px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; font-weight:600;
}
QWidget#iiLigandDiagram QPushButton#iiOpenDiagramWindow:hover {
    background:$selected; color:$select_ink; border-color:$accent;
}
QWidget#iiLigandDiagram QPushButton#iiLayerPill {
    border-radius:11px; padding:0 7px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; font-size:${font_micro}px;
}
QWidget#iiLigandDiagram QPushButton#iiLayerPill:checked {
    background:$selected; color:$select_ink; border-color:$accent; font-weight:600;
}
QWidget#iiLigandDiagram QComboBox {
    font-size:${font_small}px; padding:0 8px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; border-radius:6px;
}
QWidget#iiLigandDiagram QComboBox[selectorChrome="true"] {padding:0 26px 0 8px;}
QWidget#iiLigandDiagram QGraphicsView, QDialog#iiDiagramWindow QGraphicsView {
    background:$canvas; color:$text; border:1px solid $divider; border-radius:8px;
}
QWidget#iiInteractionMap QGraphicsView {background:$base; border:0;}
QDialog#iiDiagramWindow QGraphicsView > QWidget {background:$canvas;}
QFrame#iiZoomOverlay, QFrame#iiZoomPill {
    background:$surface; border:1px solid $border; border-radius:8px;
}
QFrame#iiZoomOverlay QPushButton#iiZoomStep,
QFrame#iiZoomPill QPushButton#iiZoomStep,
QFrame#iiZoomPill QPushButton#iiZoomBtn,
QWidget#iiLigandDiagram QPushButton#iiZoomStep,
QWidget#iiInteractionMap QPushButton#iiZoomBtn {
    background:transparent; color:$text; border:0; border-radius:5px;
    padding:0px; min-height:22px; max-height:22px; min-width:22px;
    font-size:${font_body}px; font-weight:600;
}
QFrame#iiZoomOverlay QPushButton#iiZoomFit,
QFrame#iiZoomPill QPushButton#iiZoomFit,
QWidget#iiLigandDiagram QPushButton#iiZoomFit,
QWidget#iiInteractionMap QPushButton#iiZoomFit {
    background:transparent; color:$text; border:0; border-left:1px solid $divider;
    border-radius:0px; padding:0 7px; min-height:22px; max-height:22px;
    font-size:${font_small}px; font-weight:500;
}
QFrame#iiZoomOverlay QPushButton#iiZoomStep:hover,
QFrame#iiZoomOverlay QPushButton#iiZoomFit:hover,
QFrame#iiZoomPill QPushButton#iiZoomStep:hover,
QFrame#iiZoomPill QPushButton#iiZoomBtn:hover,
QFrame#iiZoomPill QPushButton#iiZoomFit:hover {background:$hover; border-color:transparent;}
QLabel#iiZoomReadout, QLabel#iiZoomPct {
    color:$muted; font-size:${font_micro}px; font-weight:600; padding:0 3px;
}

/* EnsembleDialog, FingerprintDialog, InterfaceAreaDialog, BatchScreeningDialog & AboutDialog */
QWidget#iiReportOptions {background:$base; border-left:1px solid $border;}
QWidget#iiReportOptionsViewport, QWidget#iiReportPreviewViewport, QWidget#iiReportTimeOptions {
    background:$base; color:$text;
}
QFrame#iiGlobalFilterBar {background:$surface; border:1px solid $border; border-radius:8px;}
QLineEdit#iiSearchEdit {
    background:$base; color:$text; border:1px solid $border; border-radius:6px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_small}px;
}
QLineEdit#iiSearchEdit:focus {border-color:$accent;}
QPushButton#iiTypeChip, QPushButton#iiCmpTypeChip {
    background:$base; color:$muted; border:1px solid $divider; border-radius:11px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_micro}px; font-weight:600;
}
QPushButton#iiTypeChip:hover, QPushButton#iiCmpTypeChip:hover {
    border-color:$border_strong; color:$text;
}
QPushButton#iiTypeChip:disabled, QPushButton#iiCmpTypeChip:disabled {
    background:$base; color:$disabled_ink; border-color:$divider;
}
QPushButton#iiSubTabPill {
    background:$surface; color:$muted; border:1px solid $border; border-radius:12px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 10px;
    font-size:${font_small}px; font-weight:500;
}
QPushButton#iiSubTabPill:checked {
    background:$selected; color:$select_ink; border-color:$accent; font-weight:600;
}
QFrame#iiDistanceCard {background:$surface; border:1px solid $border; border-radius:8px;}
QLabel#iiDistPair {font-size:${font_small}px; font-weight:600; color:$text;}
QFrame#iiMiniStat {background:$base; border:1px solid $divider; border-radius:6px;}
QLabel#iiMiniStatLabel {font-size:${font_micro}px; color:$muted;}
QLabel#iiMiniStatValue {font-size:${font_micro}px; font-weight:600; color:$text;}
QPushButton#iiDistAction {
    background:$raised; color:$text; border:1px solid $border; border-radius:6px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_small}px; font-weight:500;
}
QPushButton#iiDistAction:hover {background:$hover; border-color:$accent_border;}
QPushButton#iiDistAction:disabled {background:$base; color:$disabled_ink; border-color:$divider;}
QListWidget#iiFingerprintSystems {
    background:$surface; color:$text; border:1px solid $border; border-radius:6px; padding:2px;
}
QListWidget#iiFingerprintSystems::item {padding:4px 8px; border-radius:4px;}
QListWidget#iiFingerprintSystems::item:selected {background:$selected; color:$select_ink;}
QPushButton#iiComparisonQuiet {
    background:transparent; border:1px solid transparent; border-radius:6px;
    color:$muted; font-size:${font_small}px; font-weight:500;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
}
QPushButton#iiComparisonQuiet:hover {background:$hover; border-color:$border; color:$text;}
QPushButton#iiComparisonQuiet:disabled {background:transparent; border-color:transparent; color:$disabled_ink;}
QPushButton#iiComparisonQuiet:checked {background:$selected; border-color:$accent; color:$select_ink;}
QPushButton#iiCmpKpi_ok {
    background:$surface; color:$ok; border:1px solid $divider; border-radius:11px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_micro}px; font-weight:600;
}
QPushButton#iiCmpKpi_side_a {
    background:$side_a_bg; color:$side_a; border:1px solid $side_a_border; border-radius:11px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_micro}px; font-weight:600;
}
QPushButton#iiCmpKpi_side_b {
    background:$side_b_bg; color:$side_b; border:1px solid $side_b_border; border-radius:11px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_micro}px; font-weight:600;
}
QPushButton#iiCmpKpi_warn {
    background:$warn_bg; color:$warn; border:1px solid $warn_border; border-radius:11px;
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 8px;
    font-size:${font_micro}px; font-weight:600;
}
QStackedWidget#iiComparisonViewTools, QWidget#iiComparisonViewTools {background:transparent;}
QLabel#iiAreaBadge {color:$ok; font-size:${font_small}px; font-weight:600;}
QLabel#iiAreaSummary {
    background:$surface; color:$text; border:1px solid $border;
    border-radius:8px; padding:8px 12px; font-weight:500;
}
QListWidget#iiBatchList {
    background:$base; alternate-background-color:$surface; color:$text;
    border:1px solid $border; border-radius:8px; padding:4px; outline:0;
}
QListWidget#iiBatchList::item {padding:6px 8px; border-radius:5px;}
QListWidget#iiBatchList::item:hover {background:$hover;}
QListWidget#iiBatchList::item:selected {background:$selected; color:$select_ink;}
QLabel#iiAboutTitle {font-size:${font_title}px; font-weight:600; color:$text;}
QLabel#iiAboutCaption {color:$muted; font-size:${font_small}px; font-weight:500;}
QLabel#iiAboutMeta {color:$text; font-size:${font_body}px;}

""" + _build_kind_chip_rules() + """

QComboBox, QDoubleSpinBox, QSpinBox, QLineEdit {
    background:$surface; color:$text; border:1px solid $border;
    border-radius:6px; min-height:${control_inner_h}px; max-height:${control_inner_h}px; padding:0 10px;
    font-size:${font_body}px;
    selection-background-color:$selected; selection-color:$select_ink;
}
QComboBox:hover, QDoubleSpinBox:hover, QSpinBox:hover, QLineEdit:hover {
    border-color:$border_strong;
}
QLineEdit:focus, QComboBox:focus, QDoubleSpinBox:focus, QSpinBox:focus {
    border-color:$focus;
}
QComboBox:disabled, QDoubleSpinBox:disabled, QSpinBox:disabled, QLineEdit:disabled {
    background:$base; color:$disabled_ink; border-color:$divider;
}
QComboBox QLineEdit {background:transparent; border:none; min-height:0; max-height:16777215; padding:0;}
QComboBox[selectorChrome="true"] {padding:0 28px 0 10px;}
QComboBox[selectorChrome="true"]::drop-down {
    subcontrol-origin:border; subcontrol-position:top right;
    width:26px; border:0; background:transparent;
    border-top-right-radius:6px; border-bottom-right-radius:6px;
}
QComboBox[selectorChrome="true"]::drop-down:hover {background:$hover;}
QComboBox[selectorChrome="true"]::down-arrow {image:none; width:0; height:0;}
QSpinBox, QDoubleSpinBox {padding:0 24px 0 10px;}
QSpinBox::up-button, QDoubleSpinBox::up-button {
    subcontrol-origin:border; subcontrol-position:top right;
    width:22px; height:${spin_btn_h}px; border:0; background:transparent;
    border-top-right-radius:6px;
}
QSpinBox::down-button, QDoubleSpinBox::down-button {
    subcontrol-origin:border; subcontrol-position:bottom right;
    width:22px; height:${spin_btn_h}px; border:0; background:transparent;
    border-bottom-right-radius:6px;
}
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover,
QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover {background:$hover;}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow,
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {image:none; width:0; height:0;}
QComboBox[compact="true"], QDoubleSpinBox[compact="true"],
QSpinBox[compact="true"], QLineEdit[compact="true"] {
    min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; font-size:${font_small}px;
}
QComboBox[compact="true"][selectorChrome="true"] {padding:0 26px 0 8px;}
QSpinBox[compact="true"]::up-button, QDoubleSpinBox[compact="true"]::up-button {height:${spin_btn_compact_h}px;}
QSpinBox[compact="true"]::down-button, QDoubleSpinBox[compact="true"]::down-button {height:${spin_btn_compact_h}px;}
QLineEdit#iiResidueSearch {
    background:$surface; border:1px solid $border; border-radius:6px;
    min-height:${control_inner_h}px; max-height:${control_inner_h}px; padding:0 10px;
}
QLineEdit#iiResidueSearch:focus {border-color:$focus;}
QLineEdit#iiResidueSearch QToolButton {background:transparent; border:0; padding:0; min-height:0; max-height:16777215;}
QComboBox QAbstractItemView {
    background:$surface; color:$text; border:1px solid $border; outline:0;
    selection-background-color:$selected; selection-color:$select_ink;
}
QCheckBox {color:$text; spacing:8px; background:transparent; font-size:${font_body}px;}
QMenu {
    background:$surface; color:$text; border:1px solid $border;
    border-radius:0; padding:5px; font-size:${font_body}px;
    selection-background-color:$selected; selection-color:$select_ink;
}
QMenu::item {padding:6px 14px; border-radius:5px; border-left:3px solid transparent;}
QMenu::item:selected {background:$selected; color:$select_ink; border-left-color:$primary;}
QMenu::separator {height:1px; background:$divider; margin:4px 8px;}
QWidget#iiStageSliderBox {background:transparent;}
QSlider::groove:horizontal {height:4px; background:$border; border-radius:2px;}
QSlider::sub-page:horizontal {background:$primary; border-radius:2px;}
QSlider::handle:horizontal {
    width:13px; height:13px; margin:-5px 0; border-radius:7px;
    background:$accent; border:1px solid $base;
}
QSlider::handle:horizontal:hover {background:$primary_hover;}
QTableWidget, QTableView, QPlainTextEdit#iiWarnings, QTextBrowser#iiWarnings {
    background:$canvas; alternate-background-color:$surface;
    color:$text; border:1px solid $divider; border-radius:8px;
    selection-background-color:$selected; selection-color:$select_ink;
}
QPlainTextEdit#iiWarnings, QTextBrowser#iiWarnings {
    background:$surface; border:1px solid $divider; border-radius:8px; padding:10px;
}
QTableWidget::item, QTableView::item {border:0; padding:4px 6px;}
QTableWidget::item:hover, QTableView::item:hover {background:$hover;}
QTableWidget::item:selected, QTableWidget::item:selected:!active,
QTableView::item:selected, QTableView::item:selected:!active {
    background:$selected; color:$select_ink;
}
QListWidget#iiReviewList {
    color:$text; background:$surface; border:1px solid $divider; border-radius:8px; padding:4px;
}
QListWidget#iiReviewList::item {
    padding:7px 8px; border-bottom:1px solid $divider; border-radius:5px;
}
QListWidget#iiReviewList::item:selected {background:$selected; color:$select_ink;}
QHeaderView, QHeaderView::section {
    font:600 ${font_small}px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
QHeaderView {background:$raised; color:$muted;}
QHeaderView::section {
    background:$raised; color:$muted; border:none;
    border-bottom:1px solid $border; padding:5px 8px;
}
QHeaderView::up-arrow, QHeaderView::down-arrow {
    subcontrol-origin:padding; subcontrol-position:right center; right:6px; width:8px; height:8px;
}
QTableCornerButton::section {background:$raised; border:0;}
QTabWidget::pane {border:1px solid $divider; border-radius:6px; background:$base;}
QTabBar::tab {
    padding:6px 12px; color:$muted; background:transparent;
    font-size:${font_body}px; border:none; border-bottom:2px solid transparent; border-radius:0;
}
QTabBar::tab:selected {color:$accent; font-weight:600; border-bottom:2px solid $accent;}
QTabBar::tab:hover:!selected {background:$hover; color:$text;}
QSplitter::handle {background:transparent;}
QSplitter::handle:hover {background:$accent;}
QScrollBar:vertical {width:8px; background:transparent; border:0; margin:2px 0;}
QScrollBar::handle:vertical {background:$border; min-height:26px; border-radius:4px; margin:0 1px;}
QScrollBar::handle:vertical:hover {background:$border_strong;}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {height:0; border:0;}
QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical {background:transparent;}
QScrollBar:horizontal {height:8px; background:transparent; border:0; margin:0 2px;}
QScrollBar::handle:horizontal {background:$border; min-width:26px; border-radius:4px; margin:1px 0;}
QScrollBar::handle:horizontal:hover {background:$border_strong;}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {width:0; border:0;}
QScrollBar::add-page:horizontal, QScrollBar::sub-page:horizontal {background:transparent;}
QToolTip {
    color:$text; background:$raised; border:1px solid $border_strong;
    border-radius:6px; padding:5px 9px; font-size:${font_small}px;
}
""")

DOCK_STYLE = Template("""
QWidget#iiDockTitle {background:$surface; border-bottom:1px solid $divider;}
QLabel#iiBrandDot {
    background:$accent; border-radius:4px;
    min-width:8px; max-width:8px; min-height:8px; max-height:8px;
}
QLabel#iiDockCaption {
    background:transparent; color:$text;
    font:600 ${font_body}px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
QWidget#iiDockTitle QPushButton {
    background:transparent; color:$muted; border:0;
    border-radius:6px; padding:0px;
    font:${font_body}px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
QWidget#iiDockTitle QPushButton:hover {background:$hover; color:$text;}
QWidget#iiDockTitle QPushButton::menu-indicator {width:0px;}
QWidget#iiDockTitle QMenu {background:$surface; color:$text; border:1px solid $border; border-radius:0;}
QWidget#iiDockTitle QMenu::item:selected {background:$selected; color:$select_ink;}
QWidget#iiDockTitle QToolButton {
    background:transparent; color:$muted; border:0; border-radius:6px; padding:0;
}
QWidget#iiDockTitle QToolButton:hover {background:$hover; color:$text;}
""")

EVIDENCE_STYLE = Template("""
QWidget#evidencePanel, QWidget#evidenceBody, QScrollArea#evidenceScroll {background:$surface;}
QLabel {
    background:transparent; color:$text; border:0; padding:0;
    font:${font_body}px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
QLabel#evidenceTitle, QLabel#evidenceValue {font-size:${font_title}px; font-weight:600;}
QLabel#evidenceKind {color:$accent; font-size:${font_small}px; font-weight:600;}
QLabel#evidenceCaption {color:$muted; font-size:${font_small}px;}
QToolButton {
    font:${font_small}px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    color:$text; background:$raised; border:1px solid $border;
    border-radius:6px; min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 9px;
}
QToolButton:hover {background:$hover; border-color:$border_strong;}
QComboBox {
    font:${font_small}px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    color:$text; background:$raised; border:1px solid $border;
    border-radius:6px; min-height:${compact_inner_h}px; max-height:${compact_inner_h}px; padding:0 26px 0 8px;
}
""")

_DIALOG_KIT_EXPORTS = frozenset((
    "make_menu",
    "prepare_menu",
    "apply_table_header_style",
    "configure_dialog",
    "BarCellDelegate",
    "TypeDotDelegate",
    "ZoomPill",
))


def __getattr__(name):
    if name in _DIALOG_KIT_EXPORTS:
        from . import dialog_kit
        return getattr(dialog_kit, name)
    raise AttributeError("module {!r} has no attribute {!r}".format(__name__, name))
