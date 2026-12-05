"""Repeated result refreshes keep filter styles and tree evidence consistent."""
import os
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
try:
    from pymol.Qt import QtCore, QtWidgets
    from interaction_inspector.compact_cards import CompactCards
    from interaction_inspector.pair_tree import PairTree
    from interaction_inspector.theme import PluginTheme
    from interaction_inspector.ui import KINDS
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, 'Native PyMOL/Qt required')
class FilterPresentationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def result(self):
        return dict(interactions=[dict(type='hydrophobic',status='matched',distance=3.6,
            a_residue='object/-/A/ALA 1',b_residue='object/-/B/LEU 2',
            a_ids=['a'],b_ids=['b'],atom_pairs=[('a','b',3.6)])],
            atoms={'a':dict(resn='ALA',resi='1',name='CB'),
                   'b':dict(resn='LEU',resi='2',name='CG')})

    def test_filter_mirror_and_strikeout_survive_refresh_and_theme_change(self):
        calls = []
        cards = CompactCards(KINDS,lambda *args:calls.append(args),lambda *args:None,
                             lambda *args:None,popup_only=True)
        result = self.result()
        try:
            cards.show_result(result)
            button = cards.filters['hydrophobic']
            button.setChecked(False)
            for theme in (PluginTheme('#333333'),PluginTheme('#eeeeee'),PluginTheme('#333333')):
                cards.set_theme(theme)
                cards.show_result(result)
                cards.show_result(result)
                for control in (button,cards.menu_filters['hydrophobic']):
                    self.assertFalse(control.isChecked())
                    self.assertTrue(control.property('excluded'))
                    self.assertTrue(control.font().strikeOut())
            button.setChecked(True)
            cards.show_result(result)
            for control in (button,cards.menu_filters['hydrophobic']):
                self.assertTrue(control.isChecked())
                self.assertFalse(control.property('excluded'))
                self.assertFalse(control.font().strikeOut())
            self.assertEqual(calls,[('hydrophobic',False),('hydrophobic',True)])
        finally:
            cards.deleteLater()
            QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)

    def test_tree_icons_and_foregrounds_follow_theme_after_filtering(self):
        tree = PairTree()
        result = self.result()
        try:
            for base in ('#333333','#eeeeee','#333333'):
                theme = PluginTheme(base)
                expected = theme.category(KINDS['hydrophobic'][1])
                tree.set_theme(theme)
                tree.set_rows(result,[0])
                group = tree.topLevelItem(0)
                for item in (group,group.child(0)):
                    self.assertEqual(item.foreground(1).color().name(),expected)
                    icon = item.icon(1).pixmap(7,7).toImage()
                    self.assertEqual(icon.pixelColor(3,3).name(),expected)
                self.assertTrue(tree.select_source(0))
                self.assertEqual(tree.current_target(),([0],0,False))
                tree.set_rows(result,[])
                self.assertEqual(tree.topLevelItemCount(),0)
        finally:
            tree.deleteLater()
            QtCore.QCoreApplication.sendPostedEvents(None,QtCore.QEvent.DeferredDelete)


if __name__ == '__main__':
    unittest.main()
