"""Transitional no-op shim replacing legacy FluentController event filters.

Stage B removes remaining ``install_fluent`` call sites and Stage C deletes
this module. Menus now configure opaque corners directly via
``dialog_kit.make_menu`` and focus rings rely on native QSS ``:focus`` rules.
"""


def animations_enabled():
    return False


class FluentController:
    """Minimal transitional no-op stub during Stage A."""

    def __init__(self, panel=None):
        self.panel = panel
        self._active = False
        self.keyboard_mode = False
        self.reduced_motion = True

    @property
    def animations_enabled(self):
        return False

    def _deactivate(self):
        self._active = False


def install_fluent(panel=None):
    return None
