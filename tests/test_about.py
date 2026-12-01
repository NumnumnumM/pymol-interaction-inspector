"""Native Qt checks for the isolated, reusable project information dialog."""

import os
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from pymol.Qt import QtCore, QtGui, QtWidgets
except ImportError:
    QtWidgets = None

if QtWidgets is not None:
    import interaction_inspector
    from interaction_inspector.about import AboutDialog, REPOSITORY_URL
    from interaction_inspector.theme import PluginTheme


@unittest.skipIf(QtWidgets is None, "Native PyMOL/Qt runtime required")
class AboutDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self.owner = QtWidgets.QWidget()
        self.owner.result = {"name": "kept", "interactions": [{"kind": "hydrogen_bond"}]}
        self.owner.show()
        self.dialog = AboutDialog(self.owner, PluginTheme("#333333"))
        self.dialog.show()
        self.pump()

    def tearDown(self):
        self.dialog.close()
        self.owner.close()
        self.owner.deleteLater()
        self.pump()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)

    def pump(self):
        for _ in range(3):
            self.app.processEvents()

    def test_project_metadata_and_modeless_window(self):
        self.assertFalse(hasattr(interaction_inspector, "__author__"))
        self.assertEqual(interaction_inspector.__license__, "MIT")
        self.assertFalse(hasattr(self.dialog, "author_label"))
        self.assertFalse(any("作者" in label.text() for label in self.dialog.findChildren(QtWidgets.QLabel)))
        self.assertEqual(REPOSITORY_URL, "https://github.com/NumnumnumM/pymol-interaction-inspector")
        self.assertEqual(self.dialog.version_label.text(), interaction_inspector.__version__)
        self.assertEqual(self.dialog.title_label.text(), "Interaction Inspector")
        self.assertEqual(self.dialog.subtitle_label.text(), "相互作用分析")
        for caption in self.dialog.findChildren(QtWidgets.QLabel, "iiAboutCaption"):
            self.assertGreater(caption.width(), 0, caption.text())
        self.assertFalse(self.dialog.isModal())
        self.assertEqual(self.dialog.windowModality(), QtCore.Qt.NonModal)
        self.assertTrue(self.dialog.isWindow())

    def test_version_is_read_from_package_metadata_at_creation_and_copy(self):
        with patch.object(interaction_inspector, "__version__", "9.8.7-test"):
            dialog = AboutDialog(theme=PluginTheme("#333333"))
            try:
                self.assertEqual(dialog.version_label.text(), "9.8.7-test")
                self.assertIn("9.8.7-test", dialog.information_text())
            finally:
                dialog.deleteLater()
            self.assertIn("9.8.7-test", self.dialog.information_text())

    def test_copy_button_copies_plain_metadata_and_exact_address(self):
        clipboard = self.app.clipboard()
        before = clipboard.text()
        try:
            self.dialog.copy_button.click()
            self.assertEqual(clipboard.text(), self.dialog.information_text())
            self.assertNotIn("作者", clipboard.text())
            self.assertIn("版本：" + interaction_inspector.__version__, clipboard.text())
            self.assertIn(REPOSITORY_URL, clipboard.text())
            self.assertNotIn("<a", clipboard.text())
        finally:
            clipboard.setText(before)

    def test_button_and_link_only_open_the_fixed_https_repository(self):
        with patch.object(QtGui.QDesktopServices, "openUrl", return_value=True) as opened:
            self.dialog.github_button.click()
            self.dialog.repository_label.linkActivated.emit(REPOSITORY_URL)
            self.assertEqual(opened.call_count, 2)
            for call in opened.call_args_list:
                self.assertEqual(call.args[0].toString(), REPOSITORY_URL)
                self.assertEqual(call.args[0].scheme(), "https")
                self.assertEqual(call.args[0].host(), "github.com")
            for target in ("file:///tmp/test", "javascript:alert(1)", "http://github.com/",
                           REPOSITORY_URL + "/issues", "https://example.com/"):
                self.dialog.repository_label.linkActivated.emit(target)
            self.assertEqual(opened.call_count, 2)
        self.assertFalse(self.dialog.repository_label.openExternalLinks())
        flags = self.dialog.repository_label.textInteractionFlags()
        self.assertTrue(flags & QtCore.Qt.TextSelectableByMouse)
        self.assertTrue(flags & QtCore.Qt.LinksAccessibleByKeyboard)

    def test_close_preserves_the_owner_and_does_not_call_pymol(self):
        result = self.owner.result
        from pymol import cmd
        with patch.object(cmd, "get_view") as get_view, \
                patch.object(cmd, "set_view") as set_view, \
                patch.object(cmd, "delete") as delete:
            self.dialog.close_button.click()
            self.pump()
            self.assertFalse(self.dialog.isVisible())
            self.assertTrue(self.owner.isVisible())
            self.assertIs(self.owner.result, result)
            self.assertEqual(result["interactions"], [{"kind": "hydrogen_bond"}])
            get_view.assert_not_called()
            set_view.assert_not_called()
            delete.assert_not_called()
            self.dialog.show()
            self.pump()
            self.assertTrue(self.dialog.isVisible())

    def test_light_and_dark_theme_update_the_open_window(self):
        for base in ("#f0f0f0", "#242424"):
            with self.subTest(base=base):
                theme = PluginTheme(base)
                self.dialog.apply_theme(theme)
                self.pump()
                self.assertIs(self.dialog.theme, theme)
                self.assertEqual(self.dialog.palette().color(QtGui.QPalette.Window).name(), base)
                self.assertIn(base, self.dialog.styleSheet())
                self.assertIn(theme.values["accent"], self.dialog.repository_label.text())
                self.assertTrue(self.dialog.isVisible())

    def test_narrow_window_keeps_controls_inside_and_address_wrapped(self):
        self.dialog.resize(320, 420)
        self.pump()
        self.assertEqual(self.dialog.width(), 320)
        for widget in (self.dialog.title_label, self.dialog.description_label,
                       self.dialog.repository_label, self.dialog.github_button,
                       self.dialog.copy_button, self.dialog.close_button):
            with self.subTest(widget=widget):
                self.assertTrue(self.dialog.rect().contains(widget.geometry()))
        label = self.dialog.repository_label
        self.assertTrue(label.wordWrap())
        self.assertGreater(label.heightForWidth(label.width()), label.fontMetrics().height())
        self.assertGreaterEqual(label.height(), label.heightForWidth(label.width()))


if __name__ == "__main__":
    unittest.main()
