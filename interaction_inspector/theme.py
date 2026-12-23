"""Local inspector design tokens and stylesheets derived from PyMOL's native Qt surface."""

from string import Template

try:
    from pymol.gui import get_qtwindow
except ImportError:
    def get_qtwindow():
        return None
from .qt_compat import QtCore, QtGui, QtWidgets


# Unified design tokens (integer px only — crisp at 100%/125%/150%/200% DPI)
FONT_MICRO = 11     # badges, pills, KPI captions
FONT_SMALL = 12     # muted hints, table headers, compact toolbar controls
FONT_BODY = 13      # body text, form labels, inputs, standard buttons, section titles
FONT_TITLE = 15     # window / dialog / panel titles
FONT_METRIC = 18    # KPI figures and primary evidence metrics
CONTROL_HEIGHT = 30 # standard QComboBox / QSpinBox / QLineEdit / QPushButton
COMPACT_HEIGHT = 26 # compact toolbar / inline action controls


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
    def __init__(self, base):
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
        self.dark = dark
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
        )
        self.table_grounds = (base, surface, canvas)
        self._category_colors = {}
        self._category_tints = {}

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


PANEL_STYLE = Template("""
QWidget {
    font-family:"Segoe UI Variable Text","Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    font-size:13px;
}
QWidget#iiPanel, QWidget#iiPanelContent, QScrollArea#iiPanelScroll,
QDialog#iiDialog, QWidget#iiDialog, QDialog#iiSettings, QDialog#iiReview {
    background:$base; color:$text;
}
QLabel {color:$text; background:transparent;}
QLabel#iiHeading, QLabel#iiPanelTitle {font-size:15px; font-weight:600; color:$text;}
QLabel#iiSectionTitle {font-size:13px; font-weight:600; color:$text; padding:2px 0 0 0;}
QWidget#iiEmptyState {background:transparent;}
QLabel#iiEmptyHeading {font-size:18px; font-weight:600; color:$text;}
QLabel#iiStepNumber {
    font-size:11px; font-weight:700; color:$accent;
    background:$side_b_bg; border:1px solid $side_b_border;
    border-radius:11px; min-width:22px; max-width:22px; min-height:22px; max-height:22px;
}
QLabel#iiStepTitle {font-size:13px; font-weight:600; color:$text;}
QFrame#iiTargetCard {
    background:$surface; border:1px solid $border; border-radius:8px;
}
QFrame#iiContextCard, QFrame#iiCard, QFrame#iiKpiCard {
    background:$surface; border:1px solid $divider; border-radius:8px;
}
QFrame#iiDivider, QFrame#iiSectionDivider {
    background:$divider; border:0; min-height:1px; max-height:1px;
}
QLabel#iiKpiLabel, QLabel#iiKpiSub {font-size:11px; color:$muted; font-weight:500;}
QLabel#iiKpiValue_ok {font-size:18px; font-weight:700; color:$ok;}
QLabel#iiKpiValue_accent {font-size:18px; font-weight:700; color:$accent;}
QLabel#iiKpiValue_side_a {font-size:18px; font-weight:700; color:$side_a;}
QLabel#iiKpiValue_side_b {font-size:18px; font-weight:700; color:$side_b;}
QLabel#iiKpiValue_text {font-size:18px; font-weight:700; color:$text;}
QLabel#iiWsBadge {
    font-size:11px; font-weight:600; color:$accent;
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
    border-radius:6px; padding:0 10px; font-size:13px;
}
QPushButton:hover, QToolButton:hover {background:$hover;}
QPushButton:pressed, QToolButton:pressed {background:$pressed;}
QPushButton:disabled, QToolButton:disabled {color:$disabled_ink;}
QDialog QPushButton, QPushButton#iiSecondaryBtn {
    background:$raised; color:$text; border:1px solid $border;
    border-radius:6px; min-height:28px; max-height:28px; padding:0 12px;
    font-size:13px; font-weight:500;
}
QDialog QPushButton:hover, QPushButton#iiSecondaryBtn:hover {
    background:$hover; border-color:$border_strong;
}
QDialog QPushButton:pressed, QPushButton#iiSecondaryBtn:pressed {background:$pressed;}
QDialog QPushButton:disabled, QPushButton#iiSecondaryBtn:disabled {
    color:$disabled_ink; background:$surface; border-color:$divider;
}
QPushButton#iiSecondaryBtn[compact="true"], QDialog QPushButton[compact="true"] {
    min-height:24px; max-height:24px; padding:0 9px; font-size:12px;
}
QPushButton#iiRun, QPushButton#iiExport,
QDialog QPushButton#iiRun, QDialog QPushButton#iiExport {
    font-size:13px; font-weight:600; color:$button_ink;
    background:$action_fill; border:1px solid transparent;
    border-radius:6px; min-height:28px; max-height:28px; padding:0 14px;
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
    border-radius:6px; min-height:24px; max-height:24px; padding:0 8px;
    font-size:12px; font-weight:600;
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
    border-radius:6px; min-height:28px; max-height:28px; padding:0 10px;
    font-size:13px; font-weight:500;
}
QPushButton#iiToolPill[compact="true"] {
    min-height:24px; max-height:24px; padding:0 8px; font-size:12px;
}
QPushButton#iiToolPill:hover {background:$hover; border-color:$accent_border; color:$text;}
QPushButton#iiToolPill:pressed {background:$pressed;}
QPushButton#iiToolPill:disabled {color:$disabled_ink; background:$base; border-color:$divider;}
QProgressBar {background:$raised; border:0; border-radius:2px;}
QProgressBar::chunk {background:$primary; border-radius:2px;}
QStackedWidget#iiStatusArea QPushButton#iiTextAction, QPushButton#iiStatusAction {
    font-size:12px; min-height:24px; max-height:24px; padding:0 8px; color:$muted; border-radius:5px;
}
QPushButton#iiContextAction {
    font-size:12px; font-weight:500; min-height:24px; max-height:24px; padding:0 8px; color:$accent;
    background:$accent_bg; border:1px solid transparent; border-radius:5px;
}
QPushButton#iiStatusAction:hover, QPushButton#iiContextAction:hover {
    color:$text; background:$hover; border-color:$accent_border;
}
QToolButton#iiFilterButton {
    font-size:13px; color:$text; background:$surface; border:1px solid $border;
    border-radius:6px; min-height:28px; max-height:28px; padding:0 24px 0 10px;
}
QToolButton#iiFilterButton:hover {background:$hover; border-color:$border_strong;}
QToolButton#iiFilterButton:disabled {color:$disabled_ink; background:$base; border-color:$divider;}
QToolButton#iiFilterButton::menu-indicator {
    subcontrol-origin:padding; subcontrol-position:right center; right:7px; width:10px; height:8px;
}
QLabel#iiMuted {color:$muted; font-size:12px;}
QLabel#iiA, QLabel#iiB {
    font-size:12px; font-weight:600; border-radius:6px;
    min-height:28px; max-height:28px; padding:0 8px;
}
QLabel#iiA {color:$side_a; background:$side_a_bg; border:1px solid $side_a_border;}
QLabel#iiB {color:$side_b; background:$side_b_bg; border:1px solid $side_b_border;}
QWidget#iiEvidenceZone {
    background:$surface; border:1px solid $border; border-radius:8px;
}
QPushButton#iiReturnView {
    background:$accent_bg; color:$accent; border:1px solid $accent_border;
    border-radius:6px; min-height:24px; max-height:24px; padding:0 9px;
    font-size:12px; font-weight:600;
}
QPushButton#iiReturnView:hover {background:$selected; color:$select_ink; border-color:$accent;}
QPushButton#iiReturnView:disabled {background:$surface; color:$disabled_ink; border-color:$divider;}
QPushButton#iiDisclosure {
    color:$muted; min-height:24px; max-height:24px; padding:0 8px;
    font-size:12px; border-radius:5px;
}
QPushButton#iiDisclosure:hover {color:$text; background:$hover;}
QPushButton#iiDisclosure::menu-indicator {width:0; height:0;}
QPushButton#iiTextAction, QToolButton#iiTextAction {
    color:$muted; min-height:24px; max-height:24px; padding:0 8px;
    font-size:12px; border-radius:5px;
}
QPushButton#iiTextAction:hover, QToolButton#iiTextAction:hover {color:$text; background:$hover;}
QPushButton#iiTextAction:checked {background:$selected; color:$select_ink;}
QToolButton#iiViewButton {color:$muted; min-height:24px; max-height:24px; padding:0 16px 0 8px; font-size:12px;}
QTabWidget#iiResultPages::pane {border:0; background:$base;}
QPushButton#iiKind {text-align:left; padding:3px 8px; color:$muted; background:$base; border-radius:5px;}
QPushButton#iiKind:checked {background:$raised; color:$text;}
QPushButton#iiKind:hover {background:$hover;}
QPushButton#iiEvidenceFilter {background:$base; color:$text; padding:2px 6px; border-radius:4px; font-size:12px;}
QPushButton#iiEvidenceFilter:hover, QToolButton#iiScope:hover {background:$hover;}
QPushButton#iiEvidenceFilter:checked {background:$selected; color:$select_ink;}
QToolButton#iiScope {background:$surface; color:$accent; padding:2px 6px; border-radius:4px; font-size:12px;}
QComboBox, QDoubleSpinBox, QSpinBox, QLineEdit {
    background:$surface; color:$text; border:1px solid $border;
    border-radius:6px; min-height:28px; max-height:28px; padding:0 10px;
    font-size:13px;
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
    width:22px; height:14px; border:0; background:transparent;
    border-top-right-radius:6px;
}
QSpinBox::down-button, QDoubleSpinBox::down-button {
    subcontrol-origin:border; subcontrol-position:bottom right;
    width:22px; height:14px; border:0; background:transparent;
    border-bottom-right-radius:6px;
}
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover,
QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover {background:$hover;}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow,
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {image:none; width:0; height:0;}
QComboBox[compact="true"], QDoubleSpinBox[compact="true"],
QSpinBox[compact="true"], QLineEdit[compact="true"] {
    min-height:24px; max-height:24px; font-size:12px;
}
QComboBox[compact="true"][selectorChrome="true"] {padding:0 26px 0 8px;}
QSpinBox[compact="true"]::up-button, QDoubleSpinBox[compact="true"]::up-button {height:12px;}
QSpinBox[compact="true"]::down-button, QDoubleSpinBox[compact="true"]::down-button {height:12px;}
QLineEdit#iiResidueSearch {
    background:$surface; border:1px solid $border; border-radius:6px;
    min-height:28px; max-height:28px; padding:0 10px;
}
QLineEdit#iiResidueSearch:focus {border-color:$focus;}
QLineEdit#iiResidueSearch QToolButton {background:transparent; border:0; padding:0; min-height:0; max-height:16777215;}
QComboBox QAbstractItemView {
    background:$surface; color:$text; border:1px solid $border; outline:0;
    selection-background-color:$selected; selection-color:$select_ink;
}
QCheckBox {color:$text; spacing:8px; background:transparent; font-size:13px;}
QMenu {
    background:$surface; color:$text; border:1px solid $border;
    border-radius:0; padding:5px; font-size:13px;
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
    font:600 12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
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
    font-size:13px; border:none; border-bottom:2px solid transparent; border-radius:0;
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
QLabel#iiEvidenceTitle {color:$text; font-size:13px; font-weight:600;}
QToolTip {
    color:$text; background:$raised; border:1px solid $border_strong;
    border-radius:6px; padding:5px 9px; font-size:12px;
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
    font:600 13px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
QWidget#iiDockTitle QPushButton {
    background:transparent; color:$muted; border:0;
    border-radius:6px; padding:0px;
    font:13px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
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
    font:13px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
QLabel#evidenceTitle, QLabel#evidenceValue {font-size:15px; font-weight:600;}
QLabel#evidenceKind {color:$accent; font-size:12px; font-weight:600;}
QLabel#evidenceCaption {color:$muted; font-size:12px;}
QToolButton {
    font:12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    color:$text; background:$raised; border:1px solid $border;
    border-radius:6px; min-height:24px; max-height:24px; padding:0 9px;
}
QToolButton:hover {background:$hover; border-color:$border_strong;}
QComboBox {
    font:12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    color:$text; background:$raised; border:1px solid $border;
    border-radius:6px; min-height:24px; max-height:24px; padding:0 26px 0 8px;
}
""")
