"""Local inspector colors derived from PyMOL's native Qt interface."""

from string import Template

from pymol.gui import get_qtwindow
from pymol.Qt import QtGui, QtWidgets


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
    return QtGui.QColor(*(round(x + (y-x) * weight)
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
        surface = _mix(base, opposite, .045)
        raised = _mix(base, opposite, .07)
        hover = _mix(base, opposite, .10)
        grounds = (base, surface, raised, hover)
        text = _legible("#f3f2f1" if dark else "#201f1e", grounds)
        muted = _legible("#c1c1bf" if dark else "#605e5c", grounds)
        primary = "#0078d4"
        mint = _legible("#69b7f2" if dark else primary, grounds)
        accent = mint
        selected = _mix(base, primary, .18 if dark else .10)
        select_ink = _legible(text, (selected,))
        self.values = dict(
            base=base, surface=surface, raised=raised, hover=hover, text=text, muted=muted,
            mint=mint, accent=accent, side_a=_legible("#f4bb83" if dark else "#915011", grounds),
            side_b=mint, selected=selected, select_ink=select_ink,
            button_ink="#ffffff", primary=primary, primary_hover="#106ebe", focus=mint,
            water=_legible("#93cdef" if dark else "#236a94", grounds),
            border=_mix(base, opposite, .22),
            action_fill=primary,
            disabled_ink=_mix(text, base, .38),
            chrome="#e0e4e7",  # native dock glyphs are dark on Windows
        )
        self.table_grounds = (base, surface)
        self._category_colors = {}

    def category(self, color):
        if color not in self._category_colors:
            self._category_colors[color] = self.values["muted"]
        return self._category_colors[color]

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
QWidget {font-family:"Segoe UI Variable Text","Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif; font-size:14px;}
QWidget#iiPanel, QDialog#iiSettings, QDialog#iiReview {background:$base; color:$text;}
QLabel {color:$text; background:transparent;}
QLabel#iiHeading {font-size:16px; font-weight:600;}
QWidget#iiEmptyState {background:transparent;}
QLabel#iiEmptyHeading {font-size:18px; font-weight:600;}
QLabel#iiStepNumber {font-size:12px; font-weight:600; color:$accent; padding-top:2px;}
QLabel#iiStepTitle {font-size:14px; font-weight:600;}
QProgressBar {background:$raised; border:0; border-radius:2px;}
QProgressBar::chunk {background:$primary; border-radius:2px;}
QStackedWidget#iiStatusArea QPushButton#iiTextAction, QPushButton#iiStatusAction {font-size:12px; padding:0 4px; color:$muted;}
QPushButton#iiContextAction {font-size:12px; padding:0 4px; color:$muted;}
QPushButton#iiStatusAction:hover {color:$text;}
QToolButton#iiFilterButton {font-size:14px; color:$muted; padding:4px 14px 4px 6px;}
QToolButton#iiFilterButton::menu-indicator {subcontrol-origin:padding; subcontrol-position:right center; right:2px; width:10px; height:8px;}
QLabel#iiMuted {color:$muted; font-size:12px;}
QLabel#iiA, QLabel#iiB {font-weight:600; border-radius:2px; padding:0 8px; background:$raised;}
QLabel#iiA {color:$side_a;} QLabel#iiB {color:$side_b;}
QPushButton, QToolButton {background:transparent; color:$text; border:0; border-radius:2px; padding:6px 8px;}
QPushButton:hover, QToolButton:hover {background:$hover;}
QLineEdit:focus, QComboBox:focus, QDoubleSpinBox:focus {border-color:$focus;}
QPushButton:pressed, QToolButton:pressed {background:$surface;}
QPushButton:disabled, QToolButton:disabled {color:$muted;}
QDialog QPushButton {background:$raised; border:1px solid $border;}
QPushButton#iiRun, QPushButton#iiExport {font-size:14px; font-weight:600; color:$button_ink; background:$action_fill; border:1px solid transparent; padding:6px 12px;}
QPushButton#iiRun:hover, QPushButton#iiExport:hover {background:$primary_hover;}
QPushButton#iiRun:pressed, QPushButton#iiExport:pressed {background:$primary_hover;}
QPushButton#iiRun:disabled, QPushButton#iiExport:disabled {background:$surface; color:$disabled_ink; border-color:$border;}
QPushButton#iiExport {padding:6px 12px;}
QPushButton#iiExport::menu-indicator {width:0; height:0;}
QWidget#iiEvidenceZone {background:transparent; border:0; border-top:1px solid $border; border-radius:0;}
QPushButton#iiReturnView {background:$raised; color:$text; border:1px solid $border; border-radius:2px; padding:4px 6px; font-size:12px;}
QPushButton#iiReturnView:hover {background:$hover;}
QPushButton#iiDisclosure {color:$muted; padding:4px; font-size:12px;}
QPushButton#iiTextAction, QToolButton#iiTextAction {color:$muted; padding:4px 8px;}
QToolButton#iiViewButton {color:$muted; padding:4px 16px 4px 0;}
QTabWidget#iiResultPages::pane {border:0; background:$base;}
QPushButton#iiKind {text-align:left; padding:3px 5px; color:$muted; background:$base;}
QPushButton#iiKind:checked {background:$raised; color:$text;}
QPushButton#iiKind:hover {border-color:$mint;}
QPushButton#iiEvidenceFilter {background:$base; color:$text; padding:1px 2px;}
QPushButton#iiEvidenceFilter:hover, QToolButton#iiScope:hover {border-color:$mint;}
QPushButton#iiEvidenceFilter:checked {background:$selected; color:$select_ink; border-color:$mint;}
QToolButton#iiScope {background:$surface; color:$accent; padding:2px;}
QComboBox, QDoubleSpinBox, QLineEdit {background:$surface; color:$text; border:1px solid $border;
    border-radius:2px; padding:6px 8px; selection-background-color:$selected; selection-color:$select_ink;}
QComboBox QLineEdit {background:transparent; border:none; padding:0;}
QComboBox[selectorChrome="true"] {padding:0 30px 0 10px;}
QComboBox[selectorChrome="true"]::drop-down {subcontrol-origin:padding; subcontrol-position:top right;
    width:28px; border:0; background:transparent; border-top-right-radius:2px; border-bottom-right-radius:2px;}
QComboBox[selectorChrome="true"]::drop-down:hover {background:$hover;}
QComboBox[selectorChrome="true"]::down-arrow {image:none; width:0; height:0;}
QLineEdit#iiResidueSearch QToolButton {background:transparent; border:0; padding:0;}
QComboBox QAbstractItemView {background:$surface; color:$text; selection-background-color:$selected; selection-color:$select_ink;}
QMenu {background:$base; color:$text; selection-background-color:$selected; selection-color:$select_ink;}
QMenu::item:selected {background:$selected; color:$select_ink; border-left-color:$primary;}
QMenu {border:1px solid $border; border-radius:0; padding:8px;}
QMenu::item {padding:8px 12px; border-radius:4px; border-left:3px solid transparent;}
QTableWidget, QPlainTextEdit#iiWarnings {background:$base; alternate-background-color:$surface;
    color:$text; border:0; selection-background-color:$selected; selection-color:$select_ink;}
QTableWidget::item {border:0; padding-left:3px; padding-right:3px;}
QTableWidget::item:hover {background:$hover;}
QTableWidget::item:selected, QTableWidget::item:selected:!active {background:$selected; color:$select_ink;}
QListWidget#iiReviewList {color:$text; background:$surface; border:1px solid $border; border-radius:8px;}
QListWidget#iiReviewList::item {padding:7px 5px; border-bottom:1px solid $border;}
QListWidget#iiReviewList::item:selected {background:$selected; color:$select_ink;}
QHeaderView, QHeaderView::section {font:12px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
QHeaderView {background:$raised; color:$muted;}
QHeaderView::section {background:$raised; color:$muted; border:none; border-bottom:1px solid $border; padding:2px;}
QTableCornerButton::section {background:$raised; border:0;}
QTabWidget::pane {border:1px solid $border; background:$base;}
QTabBar::tab {padding:4px 7px; color:$muted; background:$base; border:none;}
QTabBar::tab:selected {color:$mint; border-bottom:2px solid $mint;}
QTabBar::tab:hover {background:$hover;}
QSplitter::handle {background:$border;}
QScrollBar:vertical {width:10px; background:$surface; border:0; margin:0;}
QScrollBar::handle:vertical {background:$border; min-height:22px; border-radius:4px; margin:1px;}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {height:0; border:0;}
QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical {background:transparent;}
QScrollBar:horizontal {height:10px; background:$surface; border:0; margin:0;}
QScrollBar::handle:horizontal {background:$border; min-width:22px; border-radius:4px; margin:1px;}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {width:0; border:0;}
QScrollBar::add-page:horizontal, QScrollBar::sub-page:horizontal {background:transparent;}
QLabel#iiEvidenceTitle {color:$text; font-size:14px; font-weight:600;}
QToolTip {color:$text; background:$raised; border:1px solid $border;}
""")

DOCK_STYLE = Template("""
QWidget#iiDockTitle {background:$base; border-bottom:1px solid $border;}
QLabel#iiDockCaption {background:transparent; color:$text; font:600 14px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
QWidget#iiDockTitle QPushButton {background:transparent; color:$text; border:0;
    border-radius:2px; padding:4px 8px; font:14px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
QWidget#iiDockTitle QPushButton:hover {background:$hover;}
QWidget#iiDockTitle QPushButton::menu-indicator {width:0px;}
QWidget#iiDockTitle QMenu {background:$base; color:$text; border:1px solid $border; border-radius:0;}
QWidget#iiDockTitle QMenu::item:selected {background:$selected; color:$select_ink;}
QWidget#iiDockTitle QToolButton {background:transparent; color:$muted; border:0; border-radius:2px; padding:0; font:16px "Segoe UI",sans-serif;}
QWidget#iiDockTitle QToolButton:hover {background:$hover; color:$text;}
""")

EVIDENCE_STYLE = Template("""
QWidget#evidencePanel, QWidget#evidenceBody, QScrollArea#evidenceScroll {background:$surface;}
QLabel {background:transparent; color:$text; border:0; padding:0; font:14px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;}
QLabel#evidenceTitle, QLabel#evidenceValue {font-size:16px; font-weight:600;}
QLabel#evidenceKind {color:$accent; font-size:12px;}
QLabel#evidenceCaption {color:$muted; font-size:12px;}
QToolButton {font:14px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif; color:$text; background:$raised; border:1px solid $border; border-radius:2px; padding:4px 8px;}
QToolButton:hover {background:$hover;}
QComboBox {font:14px "Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif; color:$text; background:$raised; min-height:28px;}
""")
