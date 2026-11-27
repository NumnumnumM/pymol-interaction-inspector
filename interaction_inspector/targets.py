"""Choose a protein chain and an individual ligand from loaded structures."""

from collections import defaultdict
from dataclasses import dataclass

from pymol import cmd
from pymol.Qt import QtCore, QtWidgets

from .bridge import _model_selection
from .engine import _WATER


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

    def resolved(self):
        # PyMOL treats some quoted identifiers as patterns. Confirm membership
        # against this state's actual coordinates, including discrete states.
        def members(expression):
            atoms = []
            cmd.iterate_state(self.state, expression, 'atoms.append((model, index))',
                              space={'atoms': atoms})
            return set(atoms)

        expected = {(self.model, i) for i in self.indices}
        if members(self.expression) == expected:
            return self.expression
        exact = _index_expression(self.model, self.indices)
        if members(exact) == expected:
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


def available_targets(state=None):
    """Read protein chains and ligand residues that have coordinates in state."""
    state = int(state or cmd.get_state())
    receptors, ligands, unresolved = [], [], []
    for model in sorted(cmd.get_object_list('(all)')):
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
            receptors.append(Target(model, model + ' / 全部蛋白链', protein, effective, indices))

        structure = cmd.get_model(model_expr + ' and not polymer and not solvent', effective)
        neighbors = defaultdict(list)
        for bond in structure.bond:
            a, b = (structure.atom[i].index for i in bond.index)
            neighbors[a].append(b)
            neighbors[b].append(a)
        residues = defaultdict(list)
        for atom in structure.atom:
            if atom.resn.upper() not in _WATER:
                residues[atom.segi, atom.chain, atom.resi, atom.resn].append(atom)
        for (segi, chain, resi, resn), atoms in sorted(residues.items()):
            if len({a.name for a in atoms}) < 2 or all(a.symbol.upper() in ('H', 'D') for a in atoms):
                continue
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
                ligands.append(Target(model, copy_label, expr, effective, indices))
    return receptors, ligands, unresolved


class LigandTargetDialog(QtWidgets.QDialog):
    """Apply returns receptor A and ligand B; browsing does not edit the scene."""

    def __init__(self, state, parent=None):
        super().__init__(parent)
        self.setObjectName('iiSettings')
        self.setWindowTitle('按配体选择目标')
        self.setMinimumWidth(370)
        self.resize(480, 370)
        self._selections = None
        self._labels = None
        self.receptors, ligands, unresolved = available_targets(state)
        form = QtWidgets.QVBoxLayout(self)
        form.addWidget(QtWidgets.QLabel('目标 B · 配体实例'))
        self.search = QtWidgets.QLineEdit()
        self.search.setPlaceholderText('搜索配体、对象、链或残基号')
        self.search.setClearButtonEnabled(True)
        form.addWidget(self.search)
        self.ligands = QtWidgets.QListWidget()
        self.ligands.setObjectName('iiReviewList')
        self.ligands.setAccessibleName('配体实例')
        self.ligands.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollPerPixel)
        for target in ligands:
            item = QtWidgets.QListWidgetItem(target.label, self.ligands)
            item.setData(QtCore.Qt.UserRole, target)
            item.setToolTip('{} · {} 个原子'.format(target.label, len(target.indices)))
        form.addWidget(self.ligands, 1)
        form.addWidget(QtWidgets.QLabel('目标 A · 受体蛋白'))
        self.protein = QtWidgets.QComboBox()
        self.protein.setAccessibleName('受体蛋白链')
        self.protein.addItem('请选择受体蛋白链')
        for receptor in self.receptors:
            self.protein.addItem(receptor.label, receptor)
        form.addWidget(self.protein)
        self.message = QtWidgets.QLabel()
        self.message.setWordWrap(True)
        self.message.setTextFormat(QtCore.Qt.PlainText)
        form.addWidget(self.message)
        if not ligands:
            self.message.setText('此构象中没有可选的配体实例。可返回目标编辑区手动选择。')
        elif not self.receptors:
            self.message.setText('此构象中没有可选的蛋白链。请载入受体或手动指定目标。')
        if unresolved:
            self.message.setText((self.message.text() + ' 有 {} 处重名残基的键连接不足以区分副本，请手动指定。'.format(
                len(unresolved))).strip())
            self.message.setToolTip('\n'.join(unresolved))
        self.message.setVisible(bool(self.message.text()))
        buttons = QtWidgets.QDialogButtonBox()
        self.apply_button = buttons.addButton('应用目标', QtWidgets.QDialogButtonBox.AcceptRole)
        self.apply_button.setObjectName('iiRun')
        self.apply_button.setObjectName('iiRun')
        buttons.addButton('取消', QtWidgets.QDialogButtonBox.RejectRole)
        buttons.accepted.connect(self._apply)
        buttons.rejected.connect(self.reject)
        form.addWidget(buttons)
        self.search.textChanged.connect(self._filter)
        self.ligands.currentItemChanged.connect(self._choose_receptor)
        self.protein.currentIndexChanged.connect(self._validate)
        if len(ligands) == 1:
            self.ligands.setCurrentRow(0)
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
        if item:
            model = item.data(QtCore.Qt.UserRole).model
            if previous and previous.data(QtCore.Qt.UserRole).model == model:
                self._validate()
                return
            same = [i for i, r in enumerate(self.receptors, 1) if r.model == model]
            default = same[0] if len(same) == 1 else 0
            if not same and len(self.receptors) == 1:
                default = 1
            self.protein.setCurrentIndex(default)
        self._validate()

    def _validate(self):
        item = self.ligands.currentItem()
        self.apply_button.setEnabled(bool(item and not item.isHidden() and self.protein.currentData()))

    def _apply(self):
        item = self.ligands.currentItem()
        if not self.apply_button.isEnabled():
            return
        try:
            receptor = self.protein.currentData()
            ligand = item.data(QtCore.Qt.UserRole)
            self._selections = receptor.resolved(), ligand.resolved()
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
