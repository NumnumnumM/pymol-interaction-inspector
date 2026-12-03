"""Large-trajectory kernel policy is context-local and preserves exact pairs."""
from collections import Counter
from threading import Event, Thread
import unittest
from unittest.mock import patch

from interaction_inspector import spatial


class SearchContextTests(unittest.TestCase):
    def test_forced_grid_keeps_exact_pairs_without_loading_search_numpy(self):
        first = [(str(i), (i*.13, 0., 0.)) for i in range(2048)]
        second = [('b', (4., 0., 0.)), ('c', (12., 0., 0.))]
        expected = Counter(spatial._grid(first, second, 4.))
        with spatial.use_backend('grid'), patch.object(spatial, '_numpy', side_effect=AssertionError('search NumPy')):
            self.assertEqual(Counter(spatial.nearby(first, second, 4.)), expected)

    def test_nested_context_and_failure_restore_previous_mode(self):
        self.assertEqual(spatial._SEARCH_BACKEND.get(), 'auto')
        with spatial.use_backend('grid'):
            with self.assertRaises(RuntimeError):
                with spatial.use_backend('auto'):
                    self.assertEqual(spatial._SEARCH_BACKEND.get(), 'auto')
                    raise RuntimeError('cancel')
            self.assertEqual(spatial._SEARCH_BACKEND.get(), 'grid')
        self.assertEqual(spatial._SEARCH_BACKEND.get(), 'auto')
        with self.assertRaises(ValueError):
            with spatial.use_backend('unsupported'):
                pass

    def test_search_policy_is_isolated_between_threads(self):
        entered, release, result = Event(), Event(), []
        def worker():
            with spatial.use_backend('grid'):
                entered.set()
                release.wait(2)
                result.append(spatial._SEARCH_BACKEND.get())
            result.append(spatial._SEARCH_BACKEND.get())
        thread = Thread(target=worker)
        thread.start()
        try:
            self.assertTrue(entered.wait(2))
            self.assertEqual(spatial._SEARCH_BACKEND.get(), 'auto')
        finally:
            release.set()
            thread.join(2)
        self.assertFalse(thread.is_alive())
        self.assertEqual(result, ['grid', 'auto'])


try:
    from pymol import cmd
    from pymol.Qt import QtWidgets
    from interaction_inspector.ensemble_dialog import EnsembleDialog
except ImportError:
    QtWidgets = None


@unittest.skipIf(QtWidgets is None, 'Native Qt required')
class TrajectoryKernelPolicyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def test_policy_uses_loaded_state_count_even_for_short_analysis_range(self):
        cmd.reinitialize()
        cmd.fab('AG', 'policy_source')
        for available, expected in ((100, 'auto'), (2048, 'grid'), (10001, 'grid')):
            with patch.object(cmd, 'count_states', return_value=available):
                dialog = EnsembleDialog(selection_a='policy_source and resi 1', selection_b='policy_source and resi 2')
                dialog.first_state.setValue(1)
                dialog.last_state.setValue(100)
                with patch.object(dialog, '_next'):
                    dialog.run()
                    self.app.processEvents()
                self.assertEqual(dialog._search_backend, expected)
                self.assertEqual(len(dialog.records), 100)
                dialog.close()
                dialog.deleteLater()
                self.app.processEvents()


if __name__ == '__main__':
    unittest.main()
