"""Interaction Inspector, a PyMOL plugin for noncovalent contact analysis."""

import sys

__version__ = "2.17.0"
__license__ = "MIT"
__url__ = "https://github.com/NumnumnumM/pymol-interaction-inspector"


def register_commands():
    """Register the same commands in desktop or headless PyMOL."""
    from pymol import cmd
    from .bridge import inter_analyze, inter_export

    cmd.extend("inter_analyze", inter_analyze)
    cmd.extend("inter_export", inter_export)


def __init_plugin__(app=None):
    register_commands()
    from pymol.plugins import addmenuitemqt

    def open_dialog():
        from .ui import show_dialog
        show_dialog()

    addmenuitemqt("Interaction Inspector（相互作用分析）", open_dialog)


# PyMOL can initialize plugins in command-line mode by import alone. Leave
# the standalone rule engine importable on systems without a PyMOL runtime.
if hasattr(getattr(sys.modules.get("pymol"), "cmd", None), "extend"):
    register_commands()
