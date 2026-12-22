"""Choose a protein chain and an individual ligand from loaded structures."""

from collections import defaultdict
from dataclasses import dataclass
import re
from typing import NamedTuple

from pymol import cmd
from .qt_compat import QtCore, QtGui, QtWidgets

from . import bridge
from .bridge import _model_selection
from .controls import TargetComboBox
from .engine import _METALS, _WATER
from .i18n import is_default_language, retranslate_widget_tree, tr
from .theme import PluginTheme

_NATIVE_GET_MODEL = cmd.get_model
_PLAIN_LITERAL_RE = re.compile(r'^[A-Za-z0-9_]*$')
_TARGETS_CACHE = {}
_OPTIONS_CACHE = {}
_MAX_CACHE_ENTRIES = 16


class _TargetAtom(NamedTuple):
    index: int
    segi: str
    chain: str
    resi: str
    resn: str
    name: str
    symbol: str
    alt: str


def clear_target_cache():
    """Clear cached target discovery snapshots."""
    _TARGETS_CACHE.clear()
    _OPTIONS_CACHE.clear()


def _is_plain_literal(value):
    return bool(_PLAIN_LITERAL_RE.fullmatch(str(value or '')))


def _scene_signature(state, private):
    """Lightweight exact scene signature for caching target discovery."""
    if cmd.get_model is not _NATIVE_GET_MODEL:
        return None
    entries = []
    for model in sorted(cmd.get_object_list('(all)')):
        if model in private or cmd.get_type(model) != 'object:molecule':
            continue
        model_expr = _model_selection(model)
        count = cmd.count_states(model_expr)
        effective = 1 if count == 1 else state
        if effective > count:
            entries.append((model, count, effective, 0))
            continue
        protein = model_expr + ' and polymer.protein'
        total_atoms = cmd.count_atoms(model_expr)
        prot_atoms = cmd.count_atoms(protein)
        # Non-empty segment IDs on protein atoms bypass the cache for full exactness.
        if prot_atoms and cmd.count_atoms(protein + ' and not segi ""'):
            return None
        chains = tuple(cmd.get_chains(protein)) if prot_atoms else ()
        if any(not _is_plain_literal(c) for c in chains):
            return None
        chain_counts = tuple(
            (c, cmd.count_atoms('{} and chain "{}"'.format(protein, c)))
            for c in chains
        )
        nonpoly_sel = model_expr + ' and not polymer and not solvent'
        nonpoly_atoms = cmd.count_atoms(nonpoly_sel)
        nonpoly_sig = ()
        if nonpoly_atoms:
            recs = []
            cmd.iterate_state(
                effective, nonpoly_sel,
                'recs.append((index,segi,chain,resi,resn,name,elem,alt))',
                space={'recs': recs},
            )
            bonds = tuple(cmd.get_bonds(nonpoly_sel, effective) or ()) if hasattr(cmd, 'get_bonds') else ()
            nonpoly_sig = (tuple(recs), bonds)
        entries.append((model, count, effective, total_atoms, prot_atoms, chain_counts, nonpoly_sig))
    return (int(state), frozenset(private), tuple(entries))


def _field(name, value):
    return '{} "{}"'.format(name, value.replace('\\', '\\\\').replace('"', '\\"'))


def _index_expression(model, indices):
    spans = []
    start = last = indices[0]
    for index in indices[1:]:
        if index != last + 1:
            spans.append(str(start) if start == last else '{}-{}'.format(start, last))
            start = index
        last = index
    spans.append(str(start) if start == last else '{}-{}'.format(start, last))
    return '{} and index {}'.format(_model_selection(model), '+'.join(spans))


@dataclass(frozen=True)
class Target:
    model: str
    label: str
    expression: str
    state: int
    indices: tuple
    scope: bool = False
    metal: bool = False

    def resolved(self):
        # PyMOL treats some quoted identifiers as patterns. Confirm membership
        # against this state's actual coordinates, including discrete states.
        def members(expression):
            atoms = []
            cmd.iterate_state(self.state, expression, 'atoms.append((model, index))',
                              space={'atoms': atoms})
            return set(atoms)

        expected = {(self.model, i) for i in self.indices}
        found = members(self.expression)
        if found == expected:
            return self.expression
        if not found or not expected.issubset(found):
            raise ValueError('结构已改变，请关闭此窗口后重新选择。')
        exact = _index_expression(self.model, self.indices)
        if exact != self.expression and members(exact) == expected:
            return exact
        raise ValueError('结构已改变，请关闭此窗口后重新选择。')


def _instances(atoms, neighbors):
    # Missing ligand bonds alone must not turn each atom into a separate copy.
    keys = {(a.name, a.alt) for a in atoms}
    if len(keys) == len(atoms):
        return [atoms]
    remaining = {a.index: a for a in atoms}
    components = []
    while remaining:
        _, first = remaining.popitem()
        group, stack = [first], [first.index]
        while stack:
            index = stack.pop()
            for other in neighbors[index]:
                if other in remaining:
                    group.append(remaining.pop(other))
                    stack.append(other)
        components.append(group)
    if len(components) == 1:
        return components
    # Repeated complete identifiers can denote distinct bonded copies. When
    # bonds cannot assign their atoms, leave the choice to a manual selection.
    if any(len(c) == 1 or len({(a.name, a.alt) for a in c}) < len(c) for c in components):
        return []
    return sorted(components, key=lambda c: min(a.index for a in c))


def _chain_label(model, segi, chain):
    parts = [model, '{} 链'.format(chain) if chain else '空链']
    if segi:
        parts.append('段 ' + segi)
    return ' / '.join(parts)


def _read_nonpolymer_atoms(selection, effective):
    """Read non-polymer/non-solvent atoms & bonds via C columnar APIs."""
    if cmd.get_model is _NATIVE_GET_MODEL and hasattr(cmd, 'get_bonds'):
        records = []
        cmd.iterate_state(
            effective, selection,
            'records.append((index,segi,chain,resi,resn,name,elem,alt))',
            space={'records': records},
        )
        if not records:
            return [], ()
        atoms = [_TargetAtom(*rec) for rec in records]
        bonds = cmd.get_bonds(selection, effective) or ()
        return atoms, bonds
    structure = cmd.get_model(selection, effective)
    bonds = [(bond.index[0], bond.index[1], bond.order) for bond in structure.bond]
    return list(structure.atom), bonds


def available_targets(state=None):
    """Read protein chains and ligand residues that have coordinates in state."""
    state = int(state or cmd.get_state())
    private = _private_objects()
    sig = _scene_signature(state, private)
    if sig is not None and sig in _TARGETS_CACHE:
        cached_r, cached_l, cached_u = _TARGETS_CACHE[sig]
        return list(cached_r), list(cached_l), list(cached_u)
    receptors, ligands, unresolved = [], [], []
    for model in sorted(cmd.get_object_list('(all)')):
        if model in private or cmd.get_type(model) != 'object:molecule':
            continue
        model_expr = _model_selection(model)
        count = cmd.count_states(model_expr)
        effective = 1 if count == 1 else state
        if effective > count:
            continue
        protein = model_expr + ' and polymer.protein'
        chains = defaultdict(list)
        cmd.iterate_state(effective, protein, 'chains[segi, chain].append(index)',
                          space={'chains': chains})
        for (segi, chain), indices in sorted(chains.items()):
            expr = ' and '.join((protein, _field('segi', segi), _field('chain', chain)))
            receptors.append(Target(model, _chain_label(model, segi, chain), expr, effective,
                                    tuple(sorted(indices))))
        if len(chains) > 1:
            indices = tuple(sorted(i for chain_indices in chains.values() for i in chain_indices))
            receptors.append(Target(model, model + ' / 全部蛋白链', protein, effective, indices, scope=True))

        nonpoly_atoms, nonpoly_bonds = _read_nonpolymer_atoms(
            model_expr + ' and not polymer and not solvent', effective)
        neighbors = defaultdict(list)
        for first_i, second_i, _order in nonpoly_bonds:
            a, b = nonpoly_atoms[first_i].index, nonpoly_atoms[second_i].index
            neighbors[a].append(b)
            neighbors[b].append(a)
        residues = defaultdict(list)
        for atom in nonpoly_atoms:
            if atom.resn.upper() not in _WATER:
                residues[atom.segi, atom.chain, atom.resi, atom.resn].append(atom)
        for (segi, chain, resi, resn), atoms in sorted(residues.items()):
            has_metal = any(a.symbol.upper() in _METALS for a in atoms)
            if (len({a.name for a in atoms}) < 2 and not has_metal) or all(a.symbol.upper() in ('H', 'D') for a in atoms):
                continue
            metal_ion = has_metal and len({a.name for a in atoms}) == 1
            label = '{} / {} {}'.format(_chain_label(model, segi, chain), resn, resi)
            field_expr = ' and '.join((model_expr, _field('segi', segi), _field('chain', chain),
                                       _field('resi', resi), _field('resn', resn), 'not polymer'))
            copies = _instances(atoms, neighbors)
            if not copies:
                unresolved.append(label)
            for number, group in enumerate(copies, 1):
                indices = tuple(sorted(a.index for a in group))
                copy_label = label
                expr = field_expr
                if len(copies) > 1:
                    copy_label += ' · 副本 {}（首原子 #{}）'.format(number, indices[0])
                    expr = _index_expression(model, indices)
                ligands.append(Target(model, copy_label, expr, effective, indices, metal=metal_ion))
    if sig is not None:
        if len(_TARGETS_CACHE) >= _MAX_CACHE_ENTRIES:
            _TARGETS_CACHE.clear()
        _TARGETS_CACHE[sig] = (tuple(receptors), tuple(ligands), tuple(unresolved))
    return receptors, ligands, unresolved


def _private_objects():
    """Known plugin-owned displays and copy objects; never filter user objects by name prefix."""
    from sys import modules
    names = {
        name for result in bridge._RESULTS.values()
        for name in [result.get('name'), *result.get('scene_objects', {}).values()] if name
    }
    names.update(name for name in bridge._CLASH_CGO.values() if name)
    names.update(name for name in bridge._COVALENT_CGO.values() if name)
    stage = modules.get(__package__ + '.stage_controls')
    if stage is not None:
        names.update(stage.private_stage_objects())
    surface = modules.get(__package__ + '.interface_area_dialog')
    if surface is not None:
        names.update(surface.private_surface_objects())
    return names


def _membership(expression, state):
    """Canonical actual membership, including effective state for each object."""
    members = []
    for model in sorted(cmd.get_object_list(expression)):
        if cmd.get_type(model) != 'object:molecule':
            continue
        count = cmd.count_states(_model_selection(model))
        effective = 1 if count == 1 else state
        if effective > count:
            continue
        indices = []
        selection = '(' + expression + ') and (' + _model_selection(model) + ')'
        cmd.iterate_state(effective, selection, 'indices.append(index)', space={'indices': indices})
        if indices:
            members.append((model, effective, tuple(sorted(set(indices)))))
    return tuple(members)


_QUOTED_VALUE_RE = re.compile(r'"([^"]*)"')


def _fast_resolved(target, trusted_fresh):
    """Avoid redundant iterate_state when a freshly built expression has no pattern tokens."""
    if trusted_fresh and _is_plain_literal(target.model):
        literals = _QUOTED_VALUE_RE.findall(target.expression)
        if literals and all(_is_plain_literal(v) for v in literals):
            return target.expression
    return target.resolved()


def target_options(state=None, advanced=False, role=None):
    """Return unique targets, keeping broader scopes behind advanced mode.

    Identity is the actual atom membership in each object's effective state.
    Meaningful protein/ligand names win over identical named/object/chain aliases.
    Different objects or states are never merged. A defaults to protein chains;
    B and an unspecified role include ligands, protein chains and named regions
    wholly contained within one protein chain. Broader scopes stay advanced.
    """
    state = int(state or cmd.get_state())
    private_objects = _private_objects()
    private = bridge.display_selections()
    user_selections = tuple(
        name for name in sorted(cmd.get_names('selections'), key=lambda value: (value != 'sele', value))
        if name not in private
    )
    sig = _scene_signature(state, private_objects)
    opt_key = None
    if sig is not None:
        sel_sig = tuple((name, tuple(cmd.index('%' + name))) for name in user_selections)
        opt_key = (sig, bool(advanced), str(role or '').upper(), sel_sig)
        cached = _OPTIONS_CACHE.get(opt_key)
        if cached is not None:
            return [dict(item) for item in cached]

    receptors, ligands, _unresolved = available_targets(state)
    trusted_fresh = sig is not None
    choices, seen = [], set()
    def append(kind, label, expression, target=None):
        identity = ((target.model, target.state, tuple(sorted(set(target.indices)))),) if target else _membership(expression, state)
        if not identity or identity in seen:
            return
        seen.add(identity)
        choices.append(dict(label=label, expression=expression, kind=kind,
                            target=target, membership=identity))
    for target in receptors:
        if not advanced and target.scope:
            continue
        append('protein', '蛋白链 · ' + target.label, _fast_resolved(target, trusted_fresh), target)
    if advanced or str(role or '').upper() != 'A':
        for target in ligands:
            prefix = '金属 · ' if target.metal else '配体 · '
            append('ligand', prefix + target.label, _fast_resolved(target, trusted_fresh), target)
    chain_members = [((target.model, target.state), set(target.indices))
                     for target in receptors if not target.scope]
    for name in user_selections:
        if not advanced:
            if str(role or '').upper() == 'A':
                continue
            identity = _membership('%' + name, state)
            if len(identity) != 1:
                continue
            model, effective, indices = identity[0]
            if not any((model, effective) == scope and set(indices) < members
                       for scope, members in chain_members):
                continue
        append('selection', '命名选区 · ' + name, '%' + name)
    if not advanced:
        if opt_key is not None:
            if len(_OPTIONS_CACHE) >= _MAX_CACHE_ENTRIES:
                _OPTIONS_CACHE.clear()
            _OPTIONS_CACHE[opt_key] = tuple(dict(item) for item in choices)
        return choices
    for model in sorted(cmd.get_object_list('(all)')):
        if model in private_objects or cmd.get_type(model) != 'object:molecule':
            continue
        expr = _model_selection(model)
        count = cmd.count_states(expr)
        effective = 1 if count == 1 else state
        if effective > count:
            continue
        records = []
        cmd.iterate_state(effective, expr, 'records.append((model,index,chain))', space={'records': records})
        records = [r for r in records if r[0] == model]
        if not records:
            continue
        target = Target(model, '整个对象 · ' + model, expr, effective,
                        tuple(sorted(r[1] for r in records)))
        append('object', target.label, _fast_resolved(target, trusted_fresh), target)
        for chain in sorted({r[2] for r in records}):
            target = Target(model, '整条链 · ' + _chain_label(model, '', chain),
                            expr + ' and ' + _field('chain', chain), effective,
                            tuple(sorted(r[1] for r in records if r[2] == chain)))
            append('chain', target.label, _fast_resolved(target, trusted_fresh), target)
    if opt_key is not None:
        if len(_OPTIONS_CACHE) >= _MAX_CACHE_ENTRIES:
            _OPTIONS_CACHE.clear()
        _OPTIONS_CACHE[opt_key] = tuple(dict(item) for item in choices)
    return choices


class TargetSelectionComboBox(TargetComboBox):
    """Search readable targets in the dropdown; expose only committed selections.

    Search has its own field in the dropdown. It never replaces a committed
    selection or becomes a PyMOL expression. Advanced mode additionally permits
    raw expressions in the main field. Programmatic workspace setters preserve
    custom selections even when the advanced editor is subsequently hidden.
    """
    def __init__(self, parent=None):
        super().__init__(parent)
        self._advanced = False
        self._custom_expression = ''
        self._setting = False
        self._search_popup = None
        self.setEditable(True)
        self.setInsertPolicy(QtWidgets.QComboBox.NoInsert)
        self.setCompleter(None)
        self.lineEdit().setReadOnly(True)
        self.lineEdit().installEventFilter(self)
        self.currentIndexChanged.connect(self._index_changed)

    def displayText(self):
        return super().currentText()

    def currentText(self):
        visible = self.displayText()
        index = self.currentIndex()
        choice = self.itemData(index) if index >= 0 else None
        if isinstance(choice, dict) and visible == self.itemText(index):
            return str(choice['expression'])
        return visible if self._advanced else self._custom_expression

    def _index_changed(self, index):
        if not self._setting and index >= 0:
            self._custom_expression = ''

    def _expression_index(self, expression):
        for index in range(self.count()):
            choice = self.itemData(index)
            if isinstance(choice, dict) and choice.get('expression') == expression:
                return index
        return -1

    def set_advanced(self, enabled):
        saved = self.currentText()
        self.hidePopup()
        self._advanced = bool(enabled)
        self.lineEdit().setReadOnly(not self._advanced)
        self.setEditText(saved)

    def setEditText(self, expression):
        expression = str(expression)
        self._setting = True
        try:
            index = self._expression_index(expression)
            if index >= 0:
                self._custom_expression = ''
                self.setCurrentIndex(index)
                super().setEditText(self.itemText(index))
            else:
                self._custom_expression = expression
                self.setCurrentIndex(-1)
                visible = expression if self._advanced or not expression else tr('已保留的高级选区')
                super().setEditText(visible)
        finally:
            self._setting = False

    def setCurrentText(self, expression):
        self.setEditText(expression)

    def set_options(self, choices):
        saved = self.currentText()
        self.hidePopup()
        blocked = self.blockSignals(True)
        try:
            self.clear()
            for choice in choices:
                data = dict(choice)
                self.addItem(tr(str(data['label'])), data)
                self.setItemData(self.count()-1, str(data['expression']), QtCore.Qt.ToolTipRole)
            self.setEditText(saved)
        finally:
            self.blockSignals(blocked)

    def _make_search_popup(self):
        popup = QtWidgets.QFrame(self, QtCore.Qt.Popup | QtCore.Qt.FramelessWindowHint)
        popup.setObjectName('iiTargetSearchPopup')
        popup.setAttribute(QtCore.Qt.WA_TranslucentBackground, False)
        popup.setAutoFillBackground(True)
        layout = QtWidgets.QVBoxLayout(popup)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(6)
        self.search_edit = QtWidgets.QLineEdit(popup)
        self.search_edit.setAccessibleName('搜索分析目标')
        self.search_edit.setPlaceholderText('搜索对象、链或配体，如 UNL')
        self.search_edit.setClearButtonEnabled(True)
        self.search_list = QtWidgets.QListWidget(popup)
        self.search_list.setAccessibleName('匹配的分析目标')
        self.search_list.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self.search_message = QtWidgets.QLabel(popup)
        self.search_message.setWordWrap(True)
        self.search_message.setTextFormat(QtCore.Qt.PlainText)
        layout.addWidget(self.search_edit)
        layout.addWidget(self.search_list, 1)
        layout.addWidget(self.search_message)
        self.search_edit.textChanged.connect(self._filter_search)
        self.search_edit.returnPressed.connect(self._commit_search)
        self.search_list.itemClicked.connect(self._commit_search_item)
        self.search_list.itemActivated.connect(self._commit_search_item)
        self.search_edit.installEventFilter(self)
        self.search_list.installEventFilter(self)
        self._search_popup = popup

    def _filter_search(self, text):
        query = text.strip().casefold()
        self.search_list.clear()
        for index in range(self.count()):
            choice = self.itemData(index)
            if not isinstance(choice, dict):
                continue
            raw_label = str(choice['label'])
            shown_label = tr(raw_label)
            if query and query not in raw_label.casefold() and query not in shown_label.casefold():
                continue
            item = QtWidgets.QListWidgetItem(shown_label, self.search_list)
            item.setData(QtCore.Qt.UserRole, str(choice['expression']))
            item.setToolTip(str(choice['expression']))
        count = self.search_list.count()
        self.search_list.setCurrentRow(0 if count else -1)
        self.search_message.setText(tr('没有匹配目标，请修改搜索词。') if not count else '')
        self.search_message.setVisible(not count)

    def _commit_search(self):
        self._commit_search_item(self.search_list.currentItem())

    def _commit_search_item(self, item):
        if item is None:
            return
        expression = item.data(QtCore.Qt.UserRole)
        index = self._expression_index(expression)
        if index < 0:
            return
        choice = self.itemData(index)
        try:
            target = choice.get('target')
            if target is not None:
                expression = target.resolved()
            elif choice.get('membership') and _membership(expression, int(cmd.get_state())) != choice['membership']:
                raise ValueError('目标已改变，请刷新目标后重新选择。')
        except Exception as error:
            self.search_message.setText(str(error))
            self.search_message.show()
            return
        self.setCurrentText(expression)
        self.hidePopup()
        self.setFocus(QtCore.Qt.OtherFocusReason)
        # A deliberate choice has the same public activation signal as the
        # native QComboBox popup. The line edit signal handles validation.
        self.activated[int].emit(self.currentIndex())

    def showPopup(self):
        if self._search_popup is None:
            self._make_search_popup()
        popup = self._search_popup
        theme = PluginTheme(self.palette().color(QtGui.QPalette.Window).name())
        popup.setPalette(theme.palette(popup.palette()))
        popup.setStyleSheet("""
          QFrame#iiTargetSearchPopup {background:%(base)s;color:%(text)s;border:1px solid %(border)s;}
          QLineEdit {background:%(surface)s;color:%(text)s;border:1px solid %(border)s;padding:6px;}
          QListWidget {background:%(base)s;color:%(text)s;border:0;outline:0;}
          QListWidget::item {padding:6px 4px;}
          QListWidget::item:selected {background:%(selected)s;color:%(select_ink)s;}
          QLabel {background:transparent;color:%(muted)s;}
        """ % theme.values)
        self.search_edit.clear()
        self._filter_search('')
        screen = self.screen() or QtWidgets.QApplication.primaryScreen()
        area = screen.availableGeometry() if screen else QtCore.QRect(0, 0, 1440, 1000)
        width = min(max(self.width(), 320), max(160, area.width()-16))
        height = min(360, max(130, 76+min(8, max(1, self.count()))*32), max(120, area.height()-16))
        anchor = self.mapToGlobal(QtCore.QPoint(0, self.height()))
        x = min(max(area.left()+4, anchor.x()), area.right()-width-3)
        y = anchor.y() if anchor.y()+height <= area.bottom()-4 else self.mapToGlobal(QtCore.QPoint(0, 0)).y()-height
        y = max(area.top()+4, min(y, area.bottom()-height-3))
        popup.setGeometry(x, y, width, height)
        popup.show()
        popup.raise_()
        self.search_edit.setFocus(QtCore.Qt.PopupFocusReason)

    def hidePopup(self):
        if self._search_popup is not None:
            self._search_popup.hide()
        super().hidePopup()

    def eventFilter(self, watched, event):
        if (watched is self.lineEdit() and not self._advanced
                and event.type() == QtCore.QEvent.MouseButtonPress
                and event.button() == QtCore.Qt.LeftButton):
            self.showPopup()
            return True
        if event.type() == QtCore.QEvent.KeyPress:
            key = event.key()
            if self._search_popup is not None and watched in (self.search_edit, self.search_list):
                if key == QtCore.Qt.Key_Escape:
                    self.hidePopup()
                    self.setFocus(QtCore.Qt.OtherFocusReason)
                    return True
                if key in (QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter):
                    self._commit_search()
                    return True
                if watched is self.search_edit and key in (QtCore.Qt.Key_Down, QtCore.Qt.Key_Up):
                    delta = 1 if key == QtCore.Qt.Key_Down else -1
                    row = min(self.search_list.count()-1, max(0, self.search_list.currentRow()+delta))
                    self.search_list.setCurrentRow(row)
                    return True
            if watched is self.lineEdit() and not self._advanced:
                plain = not (event.modifiers() & (QtCore.Qt.ControlModifier | QtCore.Qt.AltModifier | QtCore.Qt.MetaModifier))
                if key == QtCore.Qt.Key_Down or (plain and event.text().isprintable() and event.text()):
                    self.showPopup()
                    if key != QtCore.Qt.Key_Down:
                        self.search_edit.setText(event.text())
                    return True
        return super().eventFilter(watched, event)


class LigandTargetDialog(QtWidgets.QDialog):
    """Choose both sides of one pair; browsing does not edit the molecular scene."""

    def __init__(self, state, parent=None, selections=None, labels=None):
        super().__init__(parent)
        self.setObjectName('iiSettings')
        self.setWindowTitle('选择受体与配体')
        self.setMinimumWidth(350)
        self.resize(520, 440)
        self._selections = self._labels = None
        self._state = int(state or cmd.get_state())
        self._manual_receptor = False
        self._initializing = True
        self.receptors, ligands, unresolved = available_targets(self._state)
        form = QtWidgets.QVBoxLayout(self)
        form.setContentsMargins(16, 14, 16, 14)
        form.setSpacing(9)
        introduction = QtWidgets.QLabel('设置同一对分析目标：先确认受体 A，再选择配体 B。')
        introduction.setWordWrap(True)
        form.addWidget(introduction)
        self.scroll = QtWidgets.QScrollArea()
        self.scroll.setObjectName('iiTargetScroll')
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        content = QtWidgets.QWidget()
        content.setObjectName('iiTargetContents')
        body = QtWidgets.QVBoxLayout(content)
        body.setContentsMargins(0, 0, 0, 0)
        body.setSpacing(8)
        body.setSizeConstraint(QtWidgets.QLayout.SetMinAndMaxSize)
        receptor_title = QtWidgets.QLabel('1  目标 A · 受体蛋白')
        receptor_title.setObjectName('iiStepTitle')
        body.addWidget(receptor_title)
        self.protein = TargetComboBox()
        self.protein.setAccessibleName('目标 A：受体蛋白链')
        self.protein.addItem('请选择受体蛋白链', None)
        for receptor in self.receptors:
            self.protein.addItem(receptor.label, receptor)
        body.addWidget(self.protein)
        self.receptor_status = QtWidgets.QLabel('待选择受体 A')
        self.receptor_status.setObjectName('iiMuted')
        self.receptor_status.setWordWrap(True)
        body.addWidget(self.receptor_status)
        ligand_title = QtWidgets.QLabel('2  目标 B · 配体实例')
        ligand_title.setObjectName('iiStepTitle')
        body.addWidget(ligand_title)
        self.search = QtWidgets.QLineEdit()
        self.search.setPlaceholderText('搜索配体、对象、链或残基号')
        self.search.setClearButtonEnabled(True)
        body.addWidget(self.search)
        self.ligands = QtWidgets.QListWidget()
        self.ligands.setObjectName('iiTargetLigands')
        self.ligands.setAccessibleName('目标 B：配体实例')
        self.ligands.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        self.ligands.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.ligands.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
        for target in ligands:
            item = QtWidgets.QListWidgetItem(target.label, self.ligands)
            item.setData(QtCore.Qt.UserRole, target)
            item.setToolTip('{} · {} 个原子'.format(target.label, len(target.indices)))
        row_height = max(30, self.ligands.fontMetrics().height()+16)
        self.ligands.setFixedHeight(row_height*max(2, min(5, len(ligands)))+4)
        body.addWidget(self.ligands)
        self.ligand_status = QtWidgets.QLabel('待选择配体 B')
        self.ligand_status.setObjectName('iiMuted')
        self.ligand_status.setWordWrap(True)
        body.addWidget(self.ligand_status)
        self.message = QtWidgets.QLabel()
        self.message.setWordWrap(True)
        self.message.setTextFormat(QtCore.Qt.PlainText)
        self._inventory_message = ''
        if not ligands:
            self._inventory_message = '当前构象没有可选配体。可在主界面 B 行选择蛋白链或输入选区。'
        elif not self.receptors:
            self._inventory_message = '当前构象没有可选受体蛋白链。请载入受体或在主界面 A 行输入选区。'
        if unresolved:
            self._inventory_message += ' 有 {} 处重名残基无法区分副本，请在主界面手动指定。'.format(len(unresolved))
            self.message.setToolTip('\n'.join(unresolved))
        body.addWidget(self.message)
        body.addStretch(1)
        self.scroll.setWidget(content)
        form.addWidget(self.scroll, 1)
        self.summary = QtWidgets.QLabel('需要同时选择受体 A 和配体 B')
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(QtCore.Qt.PlainText)
        form.addWidget(self.summary)
        buttons = QtWidgets.QDialogButtonBox()
        self.apply_button = buttons.addButton('应用到 A / B', QtWidgets.QDialogButtonBox.AcceptRole)
        self.apply_button.setObjectName('iiRun')
        buttons.addButton('取消', QtWidgets.QDialogButtonBox.RejectRole)
        buttons.accepted.connect(self._apply)
        buttons.rejected.connect(self.reject)
        form.addWidget(buttons)
        self.search.textChanged.connect(self._filter)
        self.ligands.currentItemChanged.connect(self._choose_receptor)
        self.protein.currentIndexChanged.connect(self._protein_changed)
        selected = tuple(selections or ())
        if selected:
            index = self._initial_target(selected[0], self.receptors)
            if index >= 0:
                self.protein.setCurrentIndex(index+1)
                self._manual_receptor = True
        if len(selected) > 1:
            index = self._initial_target(selected[1], ligands)
            if index >= 0:
                self.ligands.setCurrentRow(index)
        if self.ligands.currentItem() is None and len(ligands) == 1:
            self.ligands.setCurrentRow(0)
        if self.protein.currentData() is None and len(self.receptors) == 1:
            self.protein.setCurrentIndex(1)
        self._initializing = False
        theme = getattr(parent, 'theme', None) if parent is not None else None
        if theme is None:
            palette = parent.palette() if parent is not None else self.palette()
            theme = PluginTheme(palette.color(QtGui.QPalette.Window).name())
        self.apply_theme(theme)
        self._validate()
        from .i18n import install_live_i18n
        install_live_i18n(self)

    def apply_theme(self, theme):
        self.setPalette(theme.palette(self.palette()))
        self.ligands.setPalette(theme.palette(self.ligands.palette()))
        self.scroll.viewport().setPalette(theme.palette(self.scroll.viewport().palette()))
        self.scroll.widget().setPalette(theme.palette(self.scroll.widget().palette()))
        self.scroll.widget().setAutoFillBackground(True)
        self.setStyleSheet('''
          QDialog#iiSettings, QWidget#iiTargetContents, QScrollArea#iiTargetScroll {
            background:%(base)s;color:%(text)s;border:0;}
          QLabel {background:transparent;color:%(text)s;}
          QLabel#iiMuted {color:%(muted)s;}
          QLabel#iiStepTitle {font-weight:600;}
          QListWidget#iiTargetLigands {background:%(surface)s;color:%(text)s;
            border:1px solid %(border)s;border-radius:6px;padding:2px;
            selection-background-color:%(selected)s;selection-color:%(select_ink)s;}
          QListWidget#iiTargetLigands::item {padding:6px 8px;border-radius:4px;}
          QListWidget#iiTargetLigands::item:selected {background:%(selected)s;color:%(select_ink)s;}
          QComboBox,QLineEdit {background:%(surface)s;color:%(text)s;
            border:1px solid %(border)s;border-radius:6px;padding:6px 10px;}
          QComboBox:hover,QLineEdit:hover {border-color:%(border_strong)s;}
          QComboBox:focus,QLineEdit:focus {border-color:%(focus)s;}
          QComboBox[selectorChrome="true"] {padding:6px 30px 6px 10px;}
          QComboBox[selectorChrome="true"]::drop-down {width:28px;border:0;background:transparent;}
          QComboBox[selectorChrome="true"]::down-arrow {image:none;width:0;height:0;}
          QPushButton {background:%(raised)s;color:%(text)s;border:1px solid %(border)s;
            border-radius:6px;padding:6px 14px;font-weight:500;}
          QPushButton:hover {background:%(hover)s;border-color:%(accent)s;}
          QPushButton#iiRun {background:%(primary)s;color:%(button_ink)s;border:1px solid %(primary)s;font-weight:600;}
          QPushButton#iiRun:hover {background:%(primary_hover)s;border-color:%(primary_hover)s;}
          QPushButton#iiRun:disabled {background:%(surface)s;color:%(disabled_ink)s;border-color:%(border)s;}
        ''' % theme.values)
        # A native QListWidget nested inside a scroll-area viewport can keep
        # its platform Base brush despite the dialog's descendant selector.
        # Style the list itself so dark/light host themes are both explicit.
        self.ligands.setStyleSheet('''
          QListWidget {background:%(surface)s;color:%(text)s;border:1px solid %(border)s;
            border-radius:6px;padding:2px;selection-background-color:%(selected)s;selection-color:%(select_ink)s;}
          QListWidget::item {padding:6px 8px;border-radius:4px;}
          QListWidget::item:selected {background:%(selected)s;color:%(select_ink)s;}
        ''' % theme.values)

    def _initial_target(self, expression, targets):
        if not expression:
            return -1
        for index, target in enumerate(targets):
            if expression == target.expression:
                return index
        # Existing workspaces can contain equivalent hand-written expressions.
        # Resolve those by atom membership, never by a friendly label string.
        for index, target in enumerate(targets):
            try:
                na, nb, common = bridge.selection_counts(expression, target.resolved(), self._state)
                if na == nb == common == len(target.indices):
                    return index
            except Exception:
                continue
        return -1

    def _protein_changed(self, *_):
        if not self._initializing:
            self._manual_receptor = True
        self._validate()

    def _filter(self, text):
        query = text.strip().casefold()
        visible = []
        for i in range(self.ligands.count()):
            item = self.ligands.item(i)
            item.setHidden(query not in item.text().casefold())
            if not item.isHidden():
                visible.append(i)
        current = self.ligands.currentItem()
        if len(visible) == 1:
            self.ligands.setCurrentRow(visible[0])
        elif current and current.isHidden():
            self.ligands.setCurrentRow(-1)
        self._validate()

    def _choose_receptor(self, item, previous):
        # The receptor is a first-class explicit choice. Never silently change
        # one the user chose while browsing ligand rows or switching objects.
        if item and not self._manual_receptor:
            model = item.data(QtCore.Qt.UserRole).model
            same = [i for i, r in enumerate(self.receptors, 1) if r.model == model]
            default = same[0] if len(same) == 1 else 1 if not same and len(self.receptors) == 1 else 0
            blocked = self.protein.blockSignals(True)
            self.protein.setCurrentIndex(default)
            self.protein.blockSignals(blocked)
        self._validate()

    def _validate(self):
        item = self.ligands.currentItem()
        receptor = self.protein.currentData()
        ligand = item.data(QtCore.Qt.UserRole) if item and not item.isHidden() else None
        self.receptor_status.setText('已选择受体 A · {} 个原子'.format(len(receptor.indices)) if receptor else '待选择受体 A')
        self.ligand_status.setText('已选择配体 B · {} 个原子'.format(len(ligand.indices)) if ligand else '待选择配体 B')
        message, enabled = self._inventory_message, bool(receptor and ligand)
        if receptor and ligand and receptor.model == ligand.model and set(receptor.indices) & set(ligand.indices):
            message = '受体 A 与配体 B 有重叠原子，请重新选择。'
            enabled = False
        self.message.setText(message)
        self.message.setVisible(bool(message))
        if enabled:
            self.summary.setText('受体 A 与配体 B 已就绪 · 应用后在主界面点击“分析”')
        elif not receptor and not ligand:
            self.summary.setText('需要同时选择受体 A 和配体 B')
        else:
            self.summary.setText('还需选择{}，两侧就绪后才能应用。'.format('受体 A' if not receptor else '配体 B'))
        self.apply_button.setEnabled(enabled)

    def _apply(self):
        item = self.ligands.currentItem()
        if not self.apply_button.isEnabled() or item is None:
            return
        try:
            receptor, ligand = self.protein.currentData(), item.data(QtCore.Qt.UserRole)
            selections = receptor.resolved(), ligand.resolved()
            na, nb, overlap = bridge.selection_counts(*selections, self._state)
            if not na or not nb or overlap:
                raise ValueError('目标为空或存在重叠，请重新选择受体 A 与配体 B。')
            self._selections = selections
            self._labels = receptor.label, ligand.label
        except Exception as error:
            self.message.setText(str(error))
            self.message.show()
            return
        self.accept()

    def selections(self):
        return self._selections

    def labels(self):
        return self._labels
