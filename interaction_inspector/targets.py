"""Choose a protein chain and an individual ligand from loaded structures."""

from collections import defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
import re
from typing import NamedTuple

from pymol import cmd
from .qt_compat import QtCore, QtGui, QtWidgets

from . import bridge
from .bridge import _model_selection
from .controls import TargetComboBox
from .engine import _METALS, _WATER
from .i18n import get_language, tr
from .structure_guard import _pause_undo
from .theme import PluginTheme

_NATIVE_GET_MODEL = getattr(cmd, 'get_model', None)
_NATIVE_GET_OBJECT_LIST = getattr(cmd, 'get_object_list', None)
_NATIVE_UNDO_GET_MODE = getattr(cmd, 'undo_get_mode', None)
_SAFE_MODEL_NAME_RE = re.compile(r'^[A-Za-z0-9_.\-]+$')
_PLAIN_LITERAL_RE = re.compile(r'^[A-Za-z0-9_]*$')
_PLAIN_RESI_RE = re.compile(r'^[A-Za-z0-9_]+$')
_FIELD_LITERAL_RE = re.compile(r'\b(model|segi|chain|resi|resn) "([^"]*)"')
_RESERVED_COUNT_NAMES = frozenset((
    'all', 'none', 'enabled', 'visible', 'present',
    'polymer', 'organic', 'inorganic', 'solvent', 'hetatm', 'hydro',
))
_TARGETS_CACHE = {}
_OPTIONS_CACHE = {}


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


@contextmanager
def _safe_pause_undo():
    if (_NATIVE_UNDO_GET_MODE is not None
            and getattr(cmd, 'undo_get_mode', None) is _NATIVE_UNDO_GET_MODE):
        with _pause_undo():
            yield
    else:
        yield


def _is_native_pymol():
    return (cmd.get_model is _NATIVE_GET_MODEL
            and cmd.get_object_list is _NATIVE_GET_OBJECT_LIST)


def _is_plain_literal(value):
    return bool(_PLAIN_LITERAL_RE.fullmatch(str(value or '')))


def _is_safe_model_name(value):
    text = str(value or '')
    return bool(_SAFE_MODEL_NAME_RE.fullmatch(text)) and text.lower() not in _RESERVED_COUNT_NAMES


def _count_states(model):
    if _is_safe_model_name(model):
        return int(cmd.count_states(model))
    return int(cmd.count_states(_model_selection(model)))


def _molecular_models(private):
    if cmd.get_object_list is _NATIVE_GET_OBJECT_LIST and hasattr(cmd, 'get_names_of_type'):
        models = cmd.get_names_of_type('object:molecule', public=0) or ()
        return sorted(m for m in models if m not in private)
    return sorted(
        m for m in cmd.get_object_list('(all)')
        if m not in private and cmd.get_type(m) == 'object:molecule'
    )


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
        with _safe_pause_undo():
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


def _nonpolymer_neighbors(model, model_expr, effective, nonpoly_atoms):
    """Lazily read non-polymer bonds for a single model that has duplicate atom names."""
    neighbors = defaultdict(list)
    selection = model_expr + ' and not polymer and not solvent'
    if cmd.get_model is _NATIVE_GET_MODEL and hasattr(cmd, 'get_bonds'):
        if not _is_safe_model_name(model):
            local_recs = []
            cmd.iterate_state(
                effective, selection,
                'local_recs.append((model, index))',
                space={'local_recs': local_recs},
            )
            bonds = cmd.get_bonds(selection, effective) or ()
            for first_i, second_i, _order in bonds:
                m1, a = local_recs[first_i]
                m2, b = local_recs[second_i]
                if m1 == model and m2 == model:
                    neighbors[a].append(b)
                    neighbors[b].append(a)
            return neighbors
        bonds = cmd.get_bonds(selection, effective) or ()
    else:
        structure = cmd.get_model(selection, effective)
        nonpoly_atoms = list(structure.atom)
        bonds = [(bond.index[0], bond.index[1], bond.order) for bond in structure.bond]
    for first_i, second_i, _order in bonds:
        a, b = nonpoly_atoms[first_i].index, nonpoly_atoms[second_i].index
        neighbors[a].append(b)
        neighbors[b].append(a)
    return neighbors


def _append_ligand_targets(model, model_expr, effective, nonpoly_atoms,
                           get_neighbors, ligands, unresolved, ambiguous=None):
    residues = defaultdict(list)
    for atom in nonpoly_atoms:
        if atom.resn.upper() not in _WATER:
            residues[atom.segi, atom.chain, atom.resi, atom.resn].append(atom)
    key_counts = defaultdict(int)
    for segi, chain, resi, resn in residues:
        key_counts[segi.casefold(), chain.casefold(), resi.casefold(), resn.casefold()] += 1
    neighbors = None
    for (segi, chain, resi, resn), atoms in sorted(residues.items()):
        has_metal = any(a.symbol.upper() in _METALS for a in atoms)
        if (len({a.name for a in atoms}) < 2 and not has_metal) or all(a.symbol.upper() in ('H', 'D') for a in atoms):
            continue
        metal_ion = has_metal and len({a.name for a in atoms}) == 1
        label = '{} / {} {}'.format(_chain_label(model, segi, chain), resn, resi)
        field_expr = ' and '.join((model_expr, _field('segi', segi), _field('chain', chain),
                                   _field('resi', resi), _field('resn', resn), 'not polymer'))
        is_ambiguous = (
            key_counts[segi.casefold(), chain.casefold(), resi.casefold(), resn.casefold()] > 1
        )
        if len({(a.name, a.alt) for a in atoms}) == len(atoms):
            copies = [atoms]
        else:
            if neighbors is None:
                neighbors = get_neighbors()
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
            target = Target(model, copy_label, expr, effective, indices, metal=metal_ion)
            ligands.append(target)
            if is_ambiguous and ambiguous is not None:
                ambiguous.add(target)


def _discover_targets(state, private):
    """Single-pass O(M) discovery of protein chains and non-polymer ligands."""
    receptors, ligands, unresolved, ambiguous = [], [], [], set()
    models = _molecular_models(private)
    if not models:
        return receptors, ligands, unresolved, models, {}, {}, _is_native_pymol(), ambiguous

    by_eff = defaultdict(list)
    model_eff = {}
    for model in models:
        count = _count_states(model)
        effective = 1 if count == 1 else state
        if count <= 0 or effective > count:
            continue
        by_eff[effective].append(model)
        model_eff[model] = effective
    if not by_eff:
        return receptors, ligands, unresolved, models, by_eff, model_eff, _is_native_pymol(), ambiguous

    native = _is_native_pymol()
    if native:
        protein_chains = {}
        prot_total = cmd.count_atoms('polymer.protein', state=0)
        if prot_total > 0:
            can_use_index = (
                hasattr(cmd, 'count_discrete')
                and hasattr(cmd, 'get_chains')
                and hasattr(cmd, 'index')
                and cmd.count_discrete('polymer.protein') == 0
                and cmd.count_atoms('polymer.protein and not segi ""', state=0) == 0
            )
            prot_chains = ()
            if can_use_index:
                prot_chains = tuple(cmd.get_chains('polymer.protein') or ())
                can_use_index = (
                    0 < len(prot_chains) <= 8
                    and all(_is_plain_literal(c) for c in prot_chains)
                    and len(prot_chains) == len({c.casefold() for c in prot_chains})
                )
            cached_chain_index = None
            for eff, eff_models in by_eff.items():
                eff_chains = {m: defaultdict(list) for m in eff_models}
                if can_use_index and cmd.count_atoms('polymer.protein', state=eff) == prot_total:
                    if cached_chain_index is None:
                        cached_chain_index = [
                            (c, cmd.index('polymer.protein and chain "{}"'.format(c)))
                            for c in prot_chains
                        ]
                    for c, pairs in cached_chain_index:
                        for m, idx in pairs:
                            bucket = eff_chains.get(m)
                            if bucket is not None:
                                bucket['', c].append(idx)
                else:
                    cmd.iterate_state(
                        eff, 'polymer.protein',
                        'out[model][segi, chain].append(index) if model in out else None',
                        space={'out': eff_chains},
                    )
                protein_chains.update(eff_chains)

        nonpoly_by_model = {}
        for eff, eff_models in by_eff.items():
            eff_nonpoly = {m: [] for m in eff_models}
            cmd.iterate_state(
                eff, 'not polymer and not solvent',
                'out[model].append((index,segi,chain,resi,resn,name,elem,alt)) if model in out else None',
                space={'out': eff_nonpoly},
            )
            nonpoly_by_model.update(eff_nonpoly)

        for model in models:
            effective = model_eff.get(model)
            if effective is None:
                continue
            model_expr = _model_selection(model)
            protein = model_expr + ' and polymer.protein'
            chains = protein_chains.get(model)
            if chains:
                chain_key_counts = defaultdict(int)
                for segi, chain in chains:
                    chain_key_counts[segi.casefold(), chain.casefold()] += 1
                for (segi, chain), indices in sorted(chains.items()):
                    expr = ' and '.join((protein, _field('segi', segi), _field('chain', chain)))
                    target = Target(model, _chain_label(model, segi, chain), expr, effective,
                                    tuple(sorted(indices)))
                    receptors.append(target)
                    if chain_key_counts[segi.casefold(), chain.casefold()] > 1:
                        ambiguous.add(target)
                if len(chains) > 1:
                    indices = tuple(sorted(i for chain_indices in chains.values() for i in chain_indices))
                    receptors.append(Target(model, model + ' / 全部蛋白链', protein, effective, indices, scope=True))

            raw_records = nonpoly_by_model.get(model)
            if raw_records:
                nonpoly_atoms = [_TargetAtom(*rec) for rec in raw_records]
                _append_ligand_targets(
                    model, model_expr, effective, nonpoly_atoms,
                    lambda m=model, me=model_expr, eff=effective, atoms=nonpoly_atoms:
                        _nonpolymer_neighbors(m, me, eff, atoms),
                    ligands, unresolved, ambiguous,
                )
        return receptors, ligands, unresolved, models, by_eff, model_eff, native, ambiguous

    # Mocked / non-native fallback preserving per-model cmd.get_model semantics.
    for model in models:
        effective = model_eff.get(model)
        if effective is None:
            continue
        model_expr = _model_selection(model)
        protein = model_expr + ' and polymer.protein'
        chains = defaultdict(list)
        cmd.iterate_state(effective, protein, 'chains[segi, chain].append(index)',
                          space={'chains': chains})
        chain_key_counts = defaultdict(int)
        for segi, chain in chains:
            chain_key_counts[segi.casefold(), chain.casefold()] += 1
        for (segi, chain), indices in sorted(chains.items()):
            expr = ' and '.join((protein, _field('segi', segi), _field('chain', chain)))
            target = Target(model, _chain_label(model, segi, chain), expr, effective,
                            tuple(sorted(indices)))
            receptors.append(target)
            if chain_key_counts[segi.casefold(), chain.casefold()] > 1:
                ambiguous.add(target)
        if len(chains) > 1:
            indices = tuple(sorted(i for chain_indices in chains.values() for i in chain_indices))
            receptors.append(Target(model, model + ' / 全部蛋白链', protein, effective, indices, scope=True))

        nonpoly_atoms, nonpoly_bonds = _read_nonpolymer_atoms(
            model_expr + ' and not polymer and not solvent', effective)
        if nonpoly_atoms:
            def _build_neighbors(atoms=nonpoly_atoms, bonds=nonpoly_bonds):
                neighbors = defaultdict(list)
                for first_i, second_i, _order in bonds:
                    a, b = atoms[first_i].index, atoms[second_i].index
                    neighbors[a].append(b)
                    neighbors[b].append(a)
                return neighbors
            _append_ligand_targets(
                model, model_expr, effective, nonpoly_atoms,
                _build_neighbors, ligands, unresolved, ambiguous,
            )
    return receptors, ligands, unresolved, models, by_eff, model_eff, native, ambiguous


def available_targets(state=None):
    """Read protein chains and ligand residues that have coordinates in state."""
    with _safe_pause_undo():
        state = int(state or cmd.get_state())
        private = _private_objects()
        receptors, ligands, unresolved, *_ = _discover_targets(state, private)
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


def _membership(expression, state, *, model_eff=None):
    """Canonical actual membership, including effective state for each object."""
    with _safe_pause_undo():
        models = sorted(
            m for m in cmd.get_object_list(expression)
            if cmd.get_type(m) == 'object:molecule'
        )
        if not models:
            return ()
        by_eff = defaultdict(list)
        for model in models:
            if model_eff is not None and model in model_eff:
                effective = model_eff[model]
            else:
                count = _count_states(model)
                effective = 1 if count == 1 else state
                if count <= 0 or effective > count:
                    continue
            by_eff[effective].append(model)
        if not by_eff:
            return ()
        indices_by_model = {}
        if _is_native_pymol():
            for eff, eff_models in by_eff.items():
                eff_out = {m: [] for m in eff_models}
                cmd.iterate_state(
                    eff, expression,
                    'out[model].append(index) if model in out else None',
                    space={'out': eff_out},
                )
                for m, idxs in eff_out.items():
                    if idxs:
                        indices_by_model[m] = (eff, tuple(sorted(set(idxs))))
        else:
            for eff, eff_models in by_eff.items():
                for model in eff_models:
                    idxs = []
                    selection = '(' + expression + ') and (' + _model_selection(model) + ')'
                    cmd.iterate_state(eff, selection, 'idxs.append(index)', space={'idxs': idxs})
                    if idxs:
                        indices_by_model[model] = (eff, tuple(sorted(set(idxs))))
        return tuple(
            (model, indices_by_model[model][0], indices_by_model[model][1])
            for model in models if model in indices_by_model
        )


def _fast_resolved(target, trusted_fresh):
    """Avoid redundant iterate_state when a freshly built expression has no pattern tokens."""
    if trusted_fresh and '\\' not in target.expression and _SAFE_MODEL_NAME_RE.fullmatch(target.model):
        pairs = _FIELD_LITERAL_RE.findall(target.expression)
        if pairs and target.expression.count('"') == 2 * len(pairs):
            ok = True
            for field, val in pairs:
                if field == 'model':
                    if val != target.model or not _SAFE_MODEL_NAME_RE.fullmatch(val):
                        ok = False
                        break
                elif field == 'resi':
                    if not _PLAIN_RESI_RE.fullmatch(val):
                        ok = False
                        break
                elif not _is_plain_literal(val):
                    ok = False
                    break
            if ok:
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
    with _safe_pause_undo():
        state = int(state or cmd.get_state())
        role_upper = str(role or '').upper()
        private_objects = _private_objects()
        private = bridge.display_selections()
        receptors, ligands, _unresolved, models, by_eff, model_eff, native, ambiguous = _discover_targets(
            state, private_objects)
        trusted_fresh = native
        choices, seen = [], set()

        def append(kind, label, expression, target=None, identity=None):
            if identity is None:
                identity = (
                    ((target.model, target.state, tuple(sorted(set(target.indices)))),)
                    if target else _membership(expression, state, model_eff=model_eff)
                )
            if not identity or identity in seen:
                return
            seen.add(identity)
            choices.append(dict(label=label, expression=expression, kind=kind,
                                target=target, membership=identity))

        for target in receptors:
            if not advanced and target.scope:
                continue
            append('protein', '蛋白链 · ' + target.label,
                   _fast_resolved(target, trusted_fresh and target not in ambiguous), target)
        if advanced or role_upper != 'A':
            for target in ligands:
                prefix = '金属 · ' if target.metal else '配体 · '
                append('ligand', prefix + target.label,
                       _fast_resolved(target, trusted_fresh and target not in ambiguous), target)

        if advanced or role_upper != 'A':
            user_selections = tuple(
                name for name in sorted(cmd.get_names('selections'), key=lambda value: (value != 'sele', value))
                if name not in private
            )
        else:
            user_selections = ()

        if user_selections:
            chain_members = defaultdict(list)
            if not advanced:
                for target in receptors:
                    if not target.scope:
                        chain_members[target.model, target.state].append(set(target.indices))
            for name in user_selections:
                if not advanced:
                    identity = _membership('%' + name, state, model_eff=model_eff)
                    if len(identity) != 1:
                        continue
                    model, effective, indices = identity[0]
                    scopes = chain_members.get((model, effective))
                    if not scopes or not any(set(indices) < members for members in scopes):
                        continue
                    append('selection', '命名选区 · ' + name, '%' + name, identity=identity)
                else:
                    append('selection', '命名选区 · ' + name, '%' + name)

        if not advanced or not by_eff:
            return choices

        all_chains_by_model = {}
        if native:
            all_total = cmd.count_atoms('all', state=0)
            if all_total > 0:
                can_use_all_index = (
                    hasattr(cmd, 'count_discrete')
                    and hasattr(cmd, 'get_chains')
                    and hasattr(cmd, 'index')
                    and cmd.count_discrete('all') == 0
                )
                all_chains = ()
                if can_use_all_index:
                    all_chains = tuple(cmd.get_chains('all') or ())
                    can_use_all_index = (
                        0 < len(all_chains) <= 8
                        and all(_is_plain_literal(c) for c in all_chains)
                        and len(all_chains) == len({c.casefold() for c in all_chains})
                    )
                cached_all_index = None
                for eff, eff_models in by_eff.items():
                    eff_chains = {m: defaultdict(list) for m in eff_models}
                    if can_use_all_index and cmd.count_atoms('all', state=eff) == all_total:
                        if cached_all_index is None:
                            cached_all_index = [
                                (c, cmd.index('chain "{}"'.format(c)))
                                for c in all_chains
                            ]
                        for c, pairs in cached_all_index:
                            for m, idx in pairs:
                                bucket = eff_chains.get(m)
                                if bucket is not None:
                                    bucket[c].append(idx)
                    else:
                        cmd.iterate_state(
                            eff, 'all',
                            'out[model][chain].append(index) if model in out else None',
                            space={'out': eff_chains},
                        )
                    all_chains_by_model.update(eff_chains)
        else:
            for model in models:
                effective = model_eff.get(model)
                if effective is None:
                    continue
                expr = _model_selection(model)
                records = []
                cmd.iterate_state(effective, expr, 'records.append((model,index,chain))', space={'records': records})
                chains_map = defaultdict(list)
                for m, idx, chain in records:
                    if m == model:
                        chains_map[chain].append(idx)
                if chains_map:
                    all_chains_by_model[model] = chains_map

        for model in models:
            chains_map = all_chains_by_model.get(model)
            if not chains_map:
                continue
            expr = _model_selection(model)
            effective = model_eff[model]
            all_indices = tuple(sorted(i for idxs in chains_map.values() for i in idxs))
            target = Target(model, '整个对象 · ' + model, expr, effective, all_indices)
            append('object', target.label, _fast_resolved(target, trusted_fresh), target)
            adv_chain_counts = defaultdict(int)
            for chain in chains_map:
                adv_chain_counts[chain.casefold()] += 1
            for chain, idxs in sorted(chains_map.items()):
                target = Target(model, '整条链 · ' + _chain_label(model, '', chain),
                                expr + ' and ' + _field('chain', chain), effective,
                                tuple(sorted(idxs)))
                append('chain', target.label,
                       _fast_resolved(target, trusted_fresh and adv_chain_counts[chain.casefold()] == 1),
                       target)
        return choices


def choice_models(choice):
    """Return sorted molecular object names owned by a target option dict."""
    if not isinstance(choice, dict):
        return ()
    target = choice.get('target')
    if target is not None and getattr(target, 'model', None):
        return (str(target.model),)
    membership = choice.get('membership') or ()
    return tuple(sorted({str(model) for model, _, _ in membership if model}))


_ROLE_SAME_MODEL = QtCore.Qt.UserRole + 1
_ROLE_GROUP_START = QtCore.Qt.UserRole + 2
_ROLE_SHOW_ACCENT = QtCore.Qt.UserRole + 3
_GROUP_HEADER_H = 22
_SAME_KIND_ORDER = {'ligand': 0, 'selection': 1, 'protein': 2, 'object': 3, 'chain': 4}


class _TargetPopupDelegate(QtWidgets.QStyledItemDelegate):
    """Paint a subtle left accent for current-structure targets and a divider before others."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._accent = '#0969da'
        self._divider = '#d0d7de'
        self._muted = '#57606a'

    def set_theme(self, theme):
        if theme is None:
            return
        values = theme.values
        self._accent = values.get('accent', self._accent)
        self._divider = values.get('divider', self._divider)
        self._muted = values.get('muted', self._muted)

    def sizeHint(self, option, index):
        size = super().sizeHint(option, index)
        if index.data(_ROLE_GROUP_START):
            size.setHeight(size.height() + _GROUP_HEADER_H)
        return size

    def paint(self, painter, option, index):
        group_start = bool(index.data(_ROLE_GROUP_START))
        show_accent = bool(index.data(_ROLE_SHOW_ACCENT))
        is_same = bool(index.data(_ROLE_SAME_MODEL))
        if group_start:
            header_rect = QtCore.QRect(
                option.rect.left(), option.rect.top(), option.rect.width(), _GROUP_HEADER_H)
            painter.save()
            try:
                painter.setPen(QtGui.QPen(QtGui.QColor(self._divider), 1))
                line_y = header_rect.top() + 3
                painter.drawLine(header_rect.left() + 6, line_y, header_rect.right() - 6, line_y)
                font = QtGui.QFont(option.font)
                font.setPixelSize(11)
                painter.setFont(font)
                painter.setPen(QtGui.QColor(self._muted))
                text_rect = header_rect.adjusted(10, 5, -8, -1)
                painter.drawText(text_rect, QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter, tr('其他结构'))
            finally:
                painter.restore()
            item_opt = QtWidgets.QStyleOptionViewItem(option)
            item_opt.rect = QtCore.QRect(
                option.rect.left(),
                option.rect.top() + _GROUP_HEADER_H,
                option.rect.width(),
                max(1, option.rect.height() - _GROUP_HEADER_H),
            )
            super().paint(painter, item_opt, index)
            return
        super().paint(painter, option, index)
        if is_same and show_accent:
            painter.save()
            try:
                bar = QtCore.QRect(
                    option.rect.left() + 2,
                    option.rect.top() + 5,
                    3,
                    max(4, option.rect.height() - 10),
                )
                painter.fillRect(bar, QtGui.QColor(self._accent))
            finally:
                painter.restore()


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
        self._expr_to_index = {}
        self._search_entries = []
        self._search_entries_lang = None
        self._search_entries_version = 0
        self._search_list_state = None
        self._search_list_count = -1
        self._popup_theme_key = None
        self._popup_theme = None
        self._search_delegate = None
        self._preferred_model = None
        self._receptor_expression = ''
        self._auto_only_preferred = False
        self._scope_user_override = None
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
        idx = self._expr_to_index.get(expression)
        if idx is not None and 0 <= idx < self.count():
            choice = self.itemData(idx)
            if isinstance(choice, dict) and choice.get('expression') == expression:
                return idx
        for index in range(self.count()):
            choice = self.itemData(index)
            if isinstance(choice, dict) and choice.get('expression') == expression:
                return index
        return -1

    def set_advanced(self, enabled):
        saved = self.currentText()
        self.hidePopup()
        self._advanced = bool(enabled)
        self._search_list_state = None
        self.lineEdit().setReadOnly(not self._advanced)
        self.setEditText(saved)

    def set_scope_context(self, preferred_model=None, *, receptor_expression='',
                          auto_only_preferred=False, reset_scope=False):
        """Configure Receptor A's object context for smart ranking and scope pills in the popup."""
        preferred = str(preferred_model).strip() if preferred_model else None
        rec_expr = str(receptor_expression or '').strip()
        auto_only = bool(auto_only_preferred) and bool(preferred)
        changed = (
            preferred != self._preferred_model
            or rec_expr != self._receptor_expression
            or auto_only != self._auto_only_preferred
        )
        if reset_scope or preferred != self._preferred_model:
            self._scope_user_override = None
        self._preferred_model = preferred
        self._receptor_expression = rec_expr
        self._auto_only_preferred = auto_only
        if changed or reset_scope:
            self._search_list_state = None
            if self._search_popup is not None and self._search_popup.isVisible():
                self._filter_search(self.search_edit.text())
                self._position_popup()

    def active_scope_mode(self):
        """Return currently effective popup scope mode ('current' or 'all')."""
        if self._search_entries_lang != get_language() or len(self._search_entries) != self.count():
            self._rebuild_search_entries()
        _show_bar, active_mode, _same, _other, _ordered = self._effective_scope_info()
        return active_mode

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

    def _rebuild_search_entries(self):
        entries = []
        expr_to_index = {}
        for index in range(self.count()):
            choice = self.itemData(index)
            if not isinstance(choice, dict):
                continue
            raw_label = str(choice['label'])
            shown_label = tr(raw_label)
            expr = str(choice['expression'])
            kind = str(choice.get('kind', ''))
            models = choice_models(choice)
            expr_to_index.setdefault(expr, index)
            entries.append((raw_label.casefold(), shown_label.casefold(), shown_label, expr, kind, models, index))
        self._expr_to_index = expr_to_index
        self._search_entries = entries
        self._search_entries_lang = get_language()
        self._search_entries_version += 1
        self._search_list_state = None

    def set_options(self, choices):
        saved = self.currentText()
        self.hidePopup()
        blocked = self.blockSignals(True)
        try:
            self.clear()
            entries = []
            expr_to_index = {}
            for index, choice in enumerate(choices):
                data = dict(choice)
                raw_label = str(data['label'])
                shown_label = tr(raw_label)
                expr = str(data['expression'])
                kind = str(data.get('kind', ''))
                models = choice_models(data)
                self.addItem(shown_label, data)
                self.setItemData(index, expr, QtCore.Qt.ToolTipRole)
                expr_to_index.setdefault(expr, index)
                entries.append((raw_label.casefold(), shown_label.casefold(), shown_label, expr, kind, models, index))
            self._expr_to_index = expr_to_index
            self._search_entries = entries
            self._search_entries_lang = get_language()
            self._search_entries_version += 1
            self._search_list_state = None
            self.setEditText(saved)
        finally:
            self.blockSignals(blocked)

    def _effective_scope_info(self):
        entries = self._search_entries
        preferred = self._preferred_model
        if not preferred or self._advanced:
            return False, 'all', [], entries, entries
        same_entries = [e for e in entries if e[5] == (preferred,)]
        other_entries = [e for e in entries if e[5] != (preferred,)]
        if not same_entries or not other_entries:
            return False, 'all', same_entries, other_entries, entries
        rec_expr = self._receptor_expression
        same_entries.sort(key=lambda e: (
            1 if (rec_expr and e[3] == rec_expr) else 0,
            _SAME_KIND_ORDER.get(e[4], 5),
            e[6],
        ))
        has_viable_same = any((not rec_expr) or e[3] != rec_expr for e in same_entries)
        ordered_all = same_entries + other_entries
        if not has_viable_same:
            return False, 'all', same_entries, other_entries, ordered_all
        if self._scope_user_override in ('current', 'all'):
            active_mode = self._scope_user_override
        else:
            active_mode = 'current' if self._auto_only_preferred else 'all'
        return True, active_mode, same_entries, other_entries, ordered_all

    def _make_search_popup(self):
        popup = QtWidgets.QFrame(self, QtCore.Qt.Popup | QtCore.Qt.FramelessWindowHint)
        popup.setObjectName('iiTargetSearchPopup')
        popup.setAttribute(QtCore.Qt.WA_TranslucentBackground, False)
        popup.setAutoFillBackground(True)
        layout = QtWidgets.QVBoxLayout(popup)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(6)
        self.search_edit = QtWidgets.QLineEdit(popup)
        self.search_edit.setAccessibleName(tr('搜索分析目标'))
        self.search_edit.setPlaceholderText(tr('搜索对象、链或配体，如 UNL'))
        self.search_edit.setClearButtonEnabled(True)
        self.scope_bar = QtWidgets.QWidget(popup)
        scope_layout = QtWidgets.QHBoxLayout(self.scope_bar)
        scope_layout.setContentsMargins(0, 0, 0, 0)
        scope_layout.setSpacing(6)
        self.scope_current_btn = QtWidgets.QPushButton(self.scope_bar)
        self.scope_current_btn.setObjectName('iiScopePill')
        self.scope_current_btn.setCheckable(True)
        self.scope_current_btn.setFocusPolicy(QtCore.Qt.NoFocus)
        self.scope_current_btn.clicked.connect(lambda: self._set_scope_mode('current'))
        self.scope_all_btn = QtWidgets.QPushButton(self.scope_bar)
        self.scope_all_btn.setObjectName('iiScopePill')
        self.scope_all_btn.setCheckable(True)
        self.scope_all_btn.setFocusPolicy(QtCore.Qt.NoFocus)
        self.scope_all_btn.clicked.connect(lambda: self._set_scope_mode('all'))
        scope_layout.addWidget(self.scope_current_btn)
        scope_layout.addWidget(self.scope_all_btn)
        scope_layout.addStretch(1)
        self.scope_bar.hide()
        self.search_list = QtWidgets.QListWidget(popup)
        self.search_list.setAccessibleName(tr('匹配的分析目标'))
        self.search_list.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        self._search_delegate = _TargetPopupDelegate(self.search_list)
        self.search_list.setItemDelegate(self._search_delegate)
        self.scope_footer_btn = QtWidgets.QPushButton(popup)
        self.scope_footer_btn.setObjectName('iiScopeLink')
        self.scope_footer_btn.setFlat(True)
        self.scope_footer_btn.setCursor(QtCore.Qt.PointingHandCursor)
        self.scope_footer_btn.setFocusPolicy(QtCore.Qt.NoFocus)
        self.scope_footer_btn.clicked.connect(lambda: self._set_scope_mode('all'))
        self.scope_footer_btn.hide()
        self.search_message = QtWidgets.QLabel(popup)
        self.search_message.setWordWrap(True)
        self.search_message.setTextFormat(QtCore.Qt.PlainText)
        layout.addWidget(self.search_edit)
        layout.addWidget(self.scope_bar)
        layout.addWidget(self.search_list, 1)
        layout.addWidget(self.scope_footer_btn)
        layout.addWidget(self.search_message)
        self.search_edit.textChanged.connect(self._filter_search)
        self.search_edit.returnPressed.connect(self._commit_search)
        self.search_list.itemClicked.connect(self._commit_search_item)
        self.search_list.itemActivated.connect(self._commit_search_item)
        self.search_edit.installEventFilter(self)
        self.search_list.installEventFilter(self)
        self._search_popup = popup

    def _set_scope_mode(self, mode):
        if mode not in ('current', 'all'):
            return
        self._scope_user_override = mode
        self._search_list_state = None
        if self._search_popup is not None:
            self._filter_search(self.search_edit.text())
            if self._search_popup.isVisible():
                self._position_popup()
                self.search_edit.setFocus(QtCore.Qt.PopupFocusReason)

    def _filter_search(self, text):
        cur_lang = get_language()
        if self._search_entries_lang != cur_lang or len(self._search_entries) != self.count():
            self._rebuild_search_entries()
        show_bar, active_mode, same_entries, other_entries, ordered_all = self._effective_scope_info()
        if show_bar:
            self.scope_current_btn.blockSignals(True)
            self.scope_all_btn.blockSignals(True)
            try:
                self.scope_current_btn.setText(tr('当前结构 ({})'.format(len(same_entries))))
                self.scope_current_btn.setToolTip(tr('仅显示当前受体结构中的目标'))
                self.scope_all_btn.setText(tr('全部结构 ({})'.format(len(ordered_all))))
                self.scope_all_btn.setToolTip(tr('显示所有已打开结构中的目标，当前结构置顶'))
                self.scope_current_btn.setChecked(active_mode == 'current')
                self.scope_all_btn.setChecked(active_mode == 'all')
            finally:
                self.scope_current_btn.blockSignals(False)
                self.scope_all_btn.blockSignals(False)
            self.scope_bar.show()
        else:
            self.scope_bar.hide()

        query = text.strip().casefold()
        lst = self.search_list
        pool = same_entries if (show_bar and active_mode == 'current') else ordered_all
        matched = [e for e in pool if not query or query in e[0] or query in e[1]]
        cross_fallback = False
        if show_bar and active_mode == 'current' and query and not matched:
            fallback_matched = [e for e in ordered_all if query in e[0] or query in e[1]]
            if fallback_matched:
                matched = fallback_matched
                cross_fallback = True
        show_grouping = bool(show_bar and (active_mode == 'all' or cross_fallback))
        state_key = (
            self._search_entries_version, cur_lang, query,
            self._preferred_model, self._receptor_expression,
            show_bar, active_mode, cross_fallback,
        )
        if self._search_list_state != state_key or lst.count() != self._search_list_count:
            lst.setUpdatesEnabled(False)
            try:
                lst.clear()
                seen_same = False
                marked_other = False
                for _raw_lower, _shown_lower, shown_label, expr, _kind, models, _orig_idx in matched:
                    is_same = bool(self._preferred_model and models == (self._preferred_model,))
                    if is_same:
                        seen_same = True
                    group_start = bool(show_grouping and seen_same and not is_same and not marked_other)
                    if group_start:
                        marked_other = True
                    item = QtWidgets.QListWidgetItem(shown_label, lst)
                    item.setData(QtCore.Qt.UserRole, expr)
                    item.setData(_ROLE_SAME_MODEL, is_same)
                    item.setData(_ROLE_GROUP_START, group_start)
                    item.setData(_ROLE_SHOW_ACCENT, show_grouping)
                    item.setToolTip(expr)
                self._search_list_state = state_key
                self._search_list_count = lst.count()
            finally:
                lst.setUpdatesEnabled(True)
        count = lst.count()
        lst.setCurrentRow(0 if count else -1)
        show_footer = bool(show_bar and active_mode == 'current' and not query and other_entries)
        if show_footer:
            self.scope_footer_btn.setText(tr('还有 {} 个其他结构中的目标 · 显示全部'.format(len(other_entries))))
            self.scope_footer_btn.show()
        else:
            self.scope_footer_btn.hide()
        if not count:
            self.search_message.setText(tr('没有匹配目标，请修改搜索词。'))
            self.search_message.show()
        elif cross_fallback:
            self.search_message.setText(tr('当前结构无匹配，已跨结构显示全部匹配结果。'))
            self.search_message.show()
        else:
            self.search_message.setText('')
            self.search_message.hide()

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
            self.search_message.setText(tr(str(error)))
            self.search_message.show()
            return
        self.setCurrentText(expression)
        self.hidePopup()
        self.setFocus(QtCore.Qt.OtherFocusReason)
        # A deliberate choice has the same public activation signal as the
        # native QComboBox popup. The line edit signal handles validation.
        self.activated[int].emit(self.currentIndex())

    def _position_popup(self):
        popup = self._search_popup
        if popup is None:
            return
        from .dialog_kit import screen_available_geometry
        area = screen_available_geometry(self, self.window())
        visible_rows = max(1, self.search_list.count())
        show_scope = not self.scope_bar.isHidden()
        chrome = 76
        if show_scope:
            chrome += 34
        if not self.scope_footer_btn.isHidden():
            chrome += 28
        if not self.search_message.isHidden():
            chrome += 24
        has_divider = any(
            bool(self.search_list.item(i).data(_ROLE_GROUP_START))
            for i in range(min(visible_rows, 8))
        ) if self.search_list.count() else False
        extra_divider = _GROUP_HEADER_H if has_divider else 0
        min_w = 340 if show_scope else 320
        width = min(max(self.width(), min_w), max(160, area.width() - 16))
        height = min(
            400 if show_scope else 360,
            max(130, chrome + min(8, visible_rows) * 32 + extra_divider),
            max(120, area.height() - 16),
        )
        anchor = self.mapToGlobal(QtCore.QPoint(0, self.height()))
        x = min(max(area.left() + 4, anchor.x()), area.right() - width - 3)
        y = anchor.y() if anchor.y() + height <= area.bottom() - 4 else self.mapToGlobal(QtCore.QPoint(0, 0)).y() - height
        y = max(area.top() + 4, min(y, area.bottom() - height - 3))
        popup.setGeometry(x, y, width, height)

    def showPopup(self):
        if self._search_popup is None:
            self._make_search_popup()
        self.search_edit.setAccessibleName(tr('搜索分析目标'))
        self.search_edit.setPlaceholderText(tr('搜索对象、链或配体，如 UNL'))
        self.search_list.setAccessibleName(tr('匹配的分析目标'))
        popup = self._search_popup
        window_bg = self.palette().color(QtGui.QPalette.Window).name()
        if self._popup_theme_key != window_bg:
            theme = PluginTheme(window_bg)
            self._popup_theme = theme
            popup.setPalette(theme.palette(popup.palette()))
            popup.setStyleSheet("""
              QFrame#iiTargetSearchPopup {background:%(base)s;color:%(text)s;border:1px solid %(border)s;}
              QLineEdit {background:%(surface)s;color:%(text)s;border:1px solid %(border)s;padding:6px;}
              QListWidget {background:%(base)s;color:%(text)s;border:0;outline:0;}
              QListWidget::item {background:transparent;color:%(text)s;padding:6px 8px 6px 10px;}
              QListWidget::item:hover {background:%(hover)s;}
              QListWidget::item:selected {background:%(selected)s;color:%(select_ink)s;}
              QLabel {background:transparent;color:%(muted)s;}
              QPushButton#iiScopePill {
                background:%(surface)s;color:%(muted)s;border:1px solid %(border)s;
                border-radius:11px;padding:2px 12px;font-size:%(font_small)spx;min-height:22px;
              }
              QPushButton#iiScopePill:hover {background:%(hover)s;color:%(text)s;}
              QPushButton#iiScopePill:checked {
                background:%(accent_bg)s;color:%(accent)s;border:1px solid %(accent_border)s;
              }
              QPushButton#iiScopeLink {
                background:transparent;color:%(accent)s;border:0;border-top:1px solid %(divider)s;
                padding:5px 4px 2px 4px;text-align:left;font-size:%(font_small)spx;
              }
              QPushButton#iiScopeLink:hover {color:%(text)s;text-decoration:underline;}
            """ % theme.values)
            if self._search_delegate is not None:
                self._search_delegate.set_theme(theme)
            self._popup_theme_key = window_bg
        blocked = self.search_edit.blockSignals(True)
        try:
            self.search_edit.clear()
        finally:
            self.search_edit.blockSignals(blocked)
        self._filter_search('')
        self._position_popup()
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


    def labels(self):
        return self._labels
