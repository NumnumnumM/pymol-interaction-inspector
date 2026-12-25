"""3D focus-view and GL label synchronization mixin."""

import weakref

from pymol import cmd

from . import bridge
from .controls import line_icon
from .i18n import tr
from .structure_guard import _pause_undo


def _set_tr_prop(widget, key, zh_text, setter):
    rendered = tr(zh_text)
    widget.setProperty("_ii_src_" + key, zh_text)
    widget.setProperty("_ii_last_" + key, rendered)
    setter(rendered)


class FocusMixin:
    """Coordinate 3D PyMOL focus display and GL label synchronization."""

    def _attach_focus_render(self):
        """Refresh captions after PyMOL consumes pending camera motion.

        PyMOL may advance its view inside draw(), after a Qt Paint filter.
        Redraw once in the same GL context only when the captions changed;
        the corrected image is presented without waiting for another timer.
        """
        try:
            from pymol.gui import get_qtwindow
            window = get_qtwindow()
            viewport = getattr(window, "pymolwidget", None)
            if viewport is None or not callable(getattr(viewport, "paintGL", None)):
                return False
            if not callable(getattr(getattr(viewport, "pymol", None), "draw", None)):
                return False
            if self._focus_render_hook is not None:
                previous = self._focus_render_hook
                if previous[0] is viewport and viewport.paintGL is previous[1]:
                    return True
                self._detach_focus_render()
            original = viewport.paintGL
            overridden = "paintGL" in viewport.__dict__
            override = viewport.__dict__.get("paintGL")
            owner = weakref.ref(self)

            def synchronized_paint():
                panel = owner()
                if panel is None or panel._focus_render_busy:
                    return original()
                panel._focus_render_busy = True
                try:
                    original()
                    if panel._overview is not None and panel.result is not None:
                        try:
                            if bridge.refresh_focus_labels(panel.result):
                                viewport.pymol.draw()
                        except Exception as error:
                            # Do not let a native Qt paint callback propagate
                            # an exception. Retain the original renderer.
                            panel._focus_render_error = str(error)
                            panel._detach_focus_render()
                finally:
                    panel._focus_render_busy = False

            self._focus_render_hook = (viewport, synchronized_paint, overridden, override)
            viewport.paintGL = synchronized_paint
            return True
        except (AttributeError, RuntimeError):
            return False

    def _detach_focus_render(self):
        hook, self._focus_render_hook = self._focus_render_hook, None
        if hook is None:
            return
        viewport, wrapper, overridden, override = hook
        try:
            # Preserve another plugin's later wrapper instead of replacing it.
            if viewport.paintGL is wrapper:
                if overridden:
                    viewport.paintGL = override
                else:
                    del viewport.paintGL
        except (AttributeError, RuntimeError):
            pass

    def _current_key(self):
        if self.current_index is None:
            return None
        if self._pair_selected:
            row = self.result["interactions"][self.current_index]
            return ("pair", row["a_residue"], row["b_residue"])
        if len(self.active_indices) > 1:
            return ("contacts", tuple(sorted(self.active_indices)))
        return ("contact", self.current_index)

    def _sync_focus_selection(self):
        if self._overview is None:
            return
        if not self.active_indices:
            self._return_to_overview()
            return
        members = tuple(sorted(self.active_indices))
        if members != self._focused_indices:
            self._locate(toggle=False, move_camera=False)
        else:
            self._focused_key = self._current_key()
            self._focused_index = self.current_index
            self._update_locate_buttons()

    def _update_locate_buttons(self):
        can_return = self._overview is not None and self._focused_key == self._current_key()
        _set_tr_prop(self.locate, "text", "返回" if can_return else "定位", self.locate.setText)
        _set_tr_prop(self.locate, "acc", "返回总览" if can_return else "三维定位", self.locate.setAccessibleName)
        tip = (
            "结构已变化，旧快照无法用于三维定位。请重新分析。"
            if self._source_stale
            else ("恢复定位前的三维视角" if can_return else "在三维视窗中定位当前接触")
        )
        _set_tr_prop(self.locate, "tip", tip, self.locate.setToolTip)
        if self.theme is not None:
            self.locate.setIcon(line_icon("return" if can_return else "locate",
                                          self.theme.values["accent"], 14))
        self.locate.setEnabled(not self._source_stale and not self._busy)

    def _return_to_overview(self):
        if self._overview is None:
            return
        view, state = self._overview
        try:
            with _pause_undo():
                if cmd.get_state() != state:
                    cmd.set("state", state)
                cmd.set_view(view, animate=0)
        except Exception as error:
            self._notice("恢复原视图时遇到问题 · " + str(error))
        try:
            bridge.clear_focus(self.result)
        except Exception as error:
            self._notice("清理定位标注时遇到问题 · " + str(error))
        finally:
            self._overview = self._focused_key = self._focused_index = None
            self._focused_indices = ()
            self._detach_focus_render()
            self.display_timer.setInterval(1000)
            self._update_locate_buttons()
            self._remember_workspace_action()

    def locate_current(self):
        self._locate(toggle=True)

    def _locate(self, toggle, *, move_camera=True):
        if not self.active_indices or self.result is None or self._busy:
            return
        if not self._check_structure(force=True):
            return
        try:
            key = self._current_key()
            if toggle and self._focused_key == key:
                self._return_to_overview()
                return
            origin = self._overview or (cmd.get_view(), cmd.get_state())
            bridge.configure_focus(
                self.result,
                mode=self._focus_mode_val(),
                radius=self._focus_radius_val(),
                lock_camera=self._lock_camera_val(),
                atom_labels=self._atom_labels_val(),
                refresh=False,
            )
            notice = bridge.focus(self.result, self.current_index, indices=self.active_indices,
                                  move_camera=move_camera)
            self._overview = origin
            self._focused_key = key
            self._focused_index = self.current_index
            self._focused_indices = tuple(sorted(self.active_indices))
            self._attach_focus_render()
            self.display_timer.setInterval(150)
            self._update_locate_buttons()
            if hasattr(self, "_schedule_remember_workspace"):
                self._schedule_remember_workspace()
            if notice:
                self._notice(notice)
            self._remember_workspace_action()
        except Exception as error:
            self._notice("三维定位提示 · " + str(error))

    def _choose_evidence(self, index):
        self._set_evidence([index], index)
        if self.tabs.currentWidget() is self.summary:
            self.summary.select_source(index, as_pair=False)
        if self.tabs.currentWidget() is self.interaction_map:
            self.interaction_map.select_source(index, as_pair=False)
        if self.tabs.currentWidget() is self.ligand_diagram:
            self.ligand_diagram.select_source(index, as_pair=False)
        self._locate(toggle=False)
