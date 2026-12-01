"""Small, modeless project information window for the PyMOL plugin."""

from html import escape
from string import Template
import sys

from pymol.Qt import QtCore, QtGui, QtWidgets

from . import __author__, __url__
from . import theme as theme_module


AUTHOR = __author__
REPOSITORY_URL = __url__
_PACKAGE = sys.modules[__package__]
_DESCRIPTION = "检查非共价相互作用，查看残基与几何证据，并联动三维结构与配体相互作用图。"

_STYLE = Template("""
QDialog#iiAbout {background:$base; color:$text;}
QDialog#iiAbout QWidget {
    font-family:"Segoe UI Variable Text","Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
    font-size:14px;
}
QDialog#iiAbout QLabel {background:transparent; color:$text;}
QDialog#iiAbout QLabel#iiAboutTitle {font-size:20px; font-weight:600;}
QDialog#iiAbout QLabel#iiAboutSubtitle, QDialog#iiAbout QLabel#iiAboutCaption {color:$muted;}
QDialog#iiAbout QFrame#iiAboutDivider {background:$border; border:0;}
QDialog#iiAbout QPushButton {
    background:$raised; color:$text; border:1px solid $border;
    border-radius:2px; padding:6px 10px;
}
QDialog#iiAbout QPushButton:hover {background:$hover;}
QDialog#iiAbout QPushButton:pressed {background:$surface;}
QDialog#iiAbout QPushButton:focus {border-color:$focus;}
""")


def _version():
    """Read the package metadata when needed, including after an upgrade."""
    return str(_PACKAGE.__version__)


class AboutDialog(QtWidgets.QDialog):
    """Reusable information window that does not interact with molecular state."""

    def __init__(self, parent=None, theme=None):
        super().__init__(parent)
        self.setObjectName("iiAbout")
        self.setWindowTitle("关于 Interaction Inspector")
        self.setWindowModality(QtCore.Qt.NonModal)
        self.setModal(False)
        self.setMinimumWidth(320)
        self.resize(480, 360)
        self.setAutoFillBackground(True)

        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(20, 20, 20, 16)
        layout.setSpacing(10)

        self.title_label = self._label("Interaction Inspector", "iiAboutTitle")
        self.subtitle_label = self._label("相互作用分析", "iiAboutSubtitle")
        layout.addWidget(self.title_label)
        layout.addWidget(self.subtitle_label)

        self.description_label = self._label(_DESCRIPTION)
        layout.addWidget(self.description_label)

        divider = QtWidgets.QFrame(self)
        divider.setObjectName("iiAboutDivider")
        divider.setFixedHeight(1)
        layout.addWidget(divider)

        details = QtWidgets.QGridLayout()
        details.setHorizontalSpacing(18)
        details.setVerticalSpacing(7)
        self.version_label = self._label(_version())
        self.author_label = self._label(AUTHOR)
        for row, (caption, value) in enumerate((("版本", self.version_label),
                                               ("作者", self.author_label))):
            caption_label = self._label(caption, "iiAboutCaption")
            caption_label.setSizePolicy(QtWidgets.QSizePolicy.Preferred,
                                        QtWidgets.QSizePolicy.Fixed)
            details.addWidget(caption_label, row, 0)
            details.addWidget(value, row, 1)
        details.setColumnStretch(1, 1)
        layout.addLayout(details)

        layout.addWidget(self._label("GitHub 项目主页", "iiAboutCaption"))
        self.repository_label = self._label("")
        self.repository_label.setTextFormat(QtCore.Qt.RichText)
        self.repository_label.setTextInteractionFlags(
            QtCore.Qt.TextSelectableByMouse | QtCore.Qt.TextSelectableByKeyboard |
            QtCore.Qt.LinksAccessibleByMouse | QtCore.Qt.LinksAccessibleByKeyboard)
        self.repository_label.setOpenExternalLinks(False)
        self.repository_label.setAccessibleName("GitHub 项目地址")
        self.repository_label.setAccessibleDescription(REPOSITORY_URL)
        self.repository_label.linkActivated.connect(self._open_repository_link)
        layout.addWidget(self.repository_label)

        layout.addStretch(1)
        buttons = QtWidgets.QHBoxLayout()
        buttons.setSpacing(8)
        self.github_button = QtWidgets.QPushButton("打开GitHub", self)
        self.copy_button = QtWidgets.QPushButton("复制信息", self)
        self.close_button = QtWidgets.QPushButton("关闭", self)
        self.github_button.clicked.connect(self.open_repository)
        self.copy_button.clicked.connect(self.copy_information)
        self.close_button.clicked.connect(self.close)
        for button in (self.github_button, self.copy_button, self.close_button):
            button.setAutoDefault(False)
            buttons.addWidget(button)
        buttons.setStretch(0, 1)
        buttons.setStretch(1, 1)
        buttons.setStretch(2, 1)
        layout.addLayout(buttons)
        self.apply_theme(theme or theme_module.PluginTheme(theme_module.host_background()))

    def _label(self, text, name=None):
        label = QtWidgets.QLabel(text, self)
        if name:
            label.setObjectName(name)
        label.setWordWrap(True)
        label.setMinimumWidth(0)
        label.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        label.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse |
                                      QtCore.Qt.TextSelectableByKeyboard)
        return label

    def apply_theme(self, theme):
        """Apply the host's current light or dark PluginTheme immediately."""
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet(_STYLE.substitute(theme.values))
        self.repository_label.setText(
            '<a href="{url}" style="color:{color}; text-decoration:underline;">{label}</a>'.format(
                url=escape(REPOSITORY_URL, quote=True), color=theme.values["accent"],
                label=escape(REPOSITORY_URL)))

    def information_text(self):
        """Plain project information, suitable for a clipboard or bug report."""
        return "Interaction Inspector / 相互作用分析\n版本：{}\n作者：{}\nGitHub：{}\n{}".format(
            _version(), AUTHOR, REPOSITORY_URL, _DESCRIPTION)

    def copy_information(self):
        QtWidgets.QApplication.clipboard().setText(self.information_text())

    def open_repository(self):
        """Only the fixed HTTPS project address can leave this dialog."""
        url = QtCore.QUrl(REPOSITORY_URL)
        if url.scheme() == "https" and url.host() == "github.com":
            QtGui.QDesktopServices.openUrl(url)

    def _open_repository_link(self, target):
        if target == REPOSITORY_URL:
            self.open_repository()
