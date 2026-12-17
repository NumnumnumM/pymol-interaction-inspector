"""Write a snapshot of an analysis, retaining atom identity and geometry."""

import csv
import json
import os
import tempfile
from collections import Counter
from pathlib import Path
from .engine import DEFAULTS, summarize

_DISTANCE_DEFINITIONS = {
    'hbond': 'donor_acceptor', 'hydrophobic': 'closest_atom_pair', 'salt_bridge': 'charge_centers',
    'pi_stacking': 'ring_centroids', 'cation_pi': 'cation_center_ring_centroid',
    'water_bridge': 'endpoint_A_endpoint_B', 'halogen_bond': 'halogen_acceptor',
    'metal_coordination': 'metal_donor',
}

def referenced_atom_ids(rows):
    """Include every atom needed to interpret a contact, including water-leg hydrogens."""
    involved = set()
    for row in rows:
        involved.update(row["a_ids"])
        involved.update(row["b_ids"])
        for a, b, _distance in row["atom_pairs"]:
            involved.update((a, b))
        if row.get("hydrogen_id"):
            involved.add(row["hydrogen_id"])
        carbon_id = (row.get("geometry") or {}).get("carbon_id")
        if carbon_id:
            involved.add(carbon_id)
        if row.get("water_id"):
            involved.add(row["water_id"])
            for leg in ("leg_a", "leg_b"):
                hydrogen = row["geometry"][leg].get("hydrogen_id")
                if hydrogen:
                    involved.add(hydrogen)
    return involved


def filtered_result(result, indices, query, enabled_types, evidence, selection_scope=None):
    """Create an export snapshot in display order, with original row identifiers."""
    rows = [result["interactions"][i] for i in indices]
    atom_ids = referenced_atom_ids(rows)
    kinds = {row["type"] for row in rows}
    snapshot = dict(result, interactions=rows, summary=summarize(rows),
                    atoms={aid: result["atoms"][aid] for aid in sorted(atom_ids)},
                    scene_objects={k: v for k, v in result["scene_objects"].items() if k in kinds})
    snapshot["filter_scope"] = {
        "total_interactions": len(result["interactions"]),
        "source_interaction_numbers": [i + 1 for i in indices],
        "residue_query": query, "enabled_types": list(enabled_types), "evidence": dict(evidence),
    }
    if selection_scope is not None:
        snapshot["filter_scope"]["pymol_selection"] = selection_scope
    if "applicability" in result:
        counts = Counter((row["type"], row["status"]) for row in rows)
        snapshot["applicability"] = {
            kind: dict(entry, matched=counts[kind, "matched"], candidate=counts[kind, "candidate"])
            for kind, entry in result["applicability"].items()
        }
    return snapshot


def _residue_fields(result, row, side):
    """Read display identity from atom metadata, retaining insertion codes."""
    atoms = result.get('atoms', {})
    for atom_id in row.get(side + '_ids', ()):
        atom = atoms.get(atom_id)
        if atom is not None:
            residue = ' '.join(str(atom.get(key) or '').strip() for key in ('resn', 'resi')).strip()
            if residue:
                return residue, str(atom.get('chain') or '').strip()
    # Older snapshots may lack atom metadata. Split from the right so an
    # object name containing slashes cannot become part of a residue label.
    parts = str(row.get(side + '_residue') or '').rsplit('/', 2)
    return parts[-1].strip(), (parts[-2].strip() if len(parts) > 1 and parts[-2] != '-' else '')


def _short_atom(result, atom_id):
    atom = result.get('atoms', {}).get(atom_id, {})
    name = str(atom.get('name') or '').strip()
    alt = str(atom.get('alt') or '').strip()
    return name + ('.' + alt if name and alt else '')


def _number(value, decimals=2):
    return format(value, '.' + str(decimals) + 'f') if value is not None else ''


def _write_csv(result, stream):
    """Write a readable table with relevant geometry and short identities."""
    fields = [
        'interaction', 'a_residue', 'b_residue', 'type', 'distance_A', 'status',
        'a_atoms', 'b_atoms', 'a_chain', 'b_chain', 'distance_definition',
    ]
    kinds = {row['type'] for row in result['interactions']}
    if 'hbond' in kinds:
        fields.append('D_H_A_deg')
    if 'halogen_bond' in kinds:
        fields.append('C_X_Y_deg')
    if kinds.intersection(('hbond', 'halogen_bond', 'metal_coordination')):
        fields.append('donor_side')
    if 'hydrophobic' in kinds:
        fields.append('atom_pair_count')
    if 'salt_bridge' in kinds:
        fields.append('nearest_atom_distance_A')
    if kinds.intersection(('pi_stacking', 'cation_pi')):
        fields.append('subtype')
    if 'pi_stacking' in kinds:
        fields.append('ring_angle_deg')
    if kinds.intersection(('pi_stacking', 'cation_pi')):
        fields.append('lateral_offset_A')
    if 'cation_pi' in kinds:
        fields.extend(('height_A', 'cation_side'))
    if 'water_bridge' in kinds:
        fields.extend((
            'water_residue', 'water_atom', 'water_angle_deg',
            'A_water_distance_A', 'B_water_distance_A', 'A_leg_status', 'B_leg_status',
            'A_leg_donor', 'B_leg_donor', 'A_leg_D_H_A_deg', 'B_leg_D_H_A_deg',
        ))
    fields.append('source_status')
    source = result.get('source_validation', {})
    if source.get('reason'):
        fields.append('source_validation_reason')
    writer = csv.DictWriter(stream, fields)
    writer.writeheader()
    numbers = result.get('filter_scope', {}).get('source_interaction_numbers')
    for index, row in enumerate(result['interactions']):
        a_residue, a_chain = _residue_fields(result, row, 'a')
        b_residue, b_chain = _residue_fields(result, row, 'b')
        geometry = row.get('geometry', {})
        leg_a, leg_b = geometry.get('leg_a', {}), geometry.get('leg_b', {})
        water_atom = result.get('atoms', {}).get(row.get('water_id'), {})
        water_residue = (' '.join(str(water_atom.get(key) or '').strip() for key in ('resn', 'resi')).strip()
                         or str(row.get('water_residue') or '').rsplit('/', 1)[-1])
        salt_pairs = row.get('atom_pairs') or []
        values = {
            'interaction': numbers[index] if numbers is not None else index + 1,
            'a_residue': a_residue, 'b_residue': b_residue,
            'type': row['type'], 'distance_A': _number(row['distance']), 'status': row['status'],
            'a_atoms': ' | '.join(dict.fromkeys(filter(None, (_short_atom(result, aid) for aid in row['a_ids'])))),
            'b_atoms': ' | '.join(dict.fromkeys(filter(None, (_short_atom(result, aid) for aid in row['b_ids'])))),
            'a_chain': a_chain, 'b_chain': b_chain,
            'distance_definition': _DISTANCE_DEFINITIONS[row['type']],
            'D_H_A_deg': _number(row.get('angle'), 1) if row['type'] == 'hbond' else '',
            'C_X_Y_deg': _number(row.get('angle'), 1) if row['type'] == 'halogen_bond' else '',
            'donor_side': row.get('donor_side'),
            'atom_pair_count': len(row.get('atom_pairs') or ()) if row['type'] == 'hydrophobic' else '',
            'nearest_atom_distance_A': (_number(min(pair[2] for pair in salt_pairs))
                                        if row['type'] == 'salt_bridge' and salt_pairs else ''),
            'subtype': row.get('subtype'), 'ring_angle_deg': _number(geometry.get('ring_angle_deg'), 1),
            'lateral_offset_A': _number(geometry.get('offset_A')), 'height_A': _number(geometry.get('height_A')),
            'cation_side': row.get('cation_side'),
            'water_residue': water_residue, 'water_atom': _short_atom(result, row.get('water_id')),
            'water_angle_deg': _number(geometry.get('water_angle'), 1),
            'A_water_distance_A': _number(leg_a.get('distance')), 'B_water_distance_A': _number(leg_b.get('distance')),
            'A_leg_status': leg_a.get('status'), 'B_leg_status': leg_b.get('status'),
            'A_leg_donor': leg_a.get('donor'), 'B_leg_donor': leg_b.get('donor'),
            'A_leg_D_H_A_deg': _number(leg_a.get('angle'), 1), 'B_leg_D_H_A_deg': _number(leg_b.get('angle'), 1),
            'source_status': source.get('status', 'unknown'),
            'source_validation_reason': source.get('reason', ''),
        }
        writer.writerow({field: values.get(field, '') for field in fields})


def _write_detailed_csv(result, stream):
    fields = (
        'interaction', 'type', 'status', 'a_residue', 'b_residue', 'a_atoms',
        'b_atoms', 'distance_A', 'D_H_A_deg', 'C_X_Y_deg', 'donor_side', 'atom_pairs',
        'notes', 'selection_a', 'selection_b', 'state', 'rules_version',
        *DEFAULTS, 'occupancy_policy', 'water_selection', 'distance_definition',
        'subtype', 'cation_side', 'ring_angle_deg', 'lateral_offset_A', 'height_A',
        'water_residue', 'water_atom', 'water_angle_deg',
        'A_water_distance_A', 'B_water_distance_A', 'A_leg_status', 'B_leg_status',
        'A_leg_donor', 'B_leg_donor', 'A_leg_D_H_A_deg', 'B_leg_D_H_A_deg', 'geometry_json',
        'atom_filter_json',
        'source_status', 'source_validation_reason',
    )
    writer = csv.DictWriter(stream, fields)
    writer.writeheader()
    atoms = result['atoms']

    def atom_label(atom_id):
        atom = atoms[atom_id]
        alt = '.' + atom['alt'] if atom.get('alt') else ''
        return '{} [{}{}]'.format(atom_id, atom['name'], alt)

    numbers = result.get('filter_scope', {}).get('source_interaction_numbers')
    atom_filter = json.dumps(result['atom_filter'], ensure_ascii=False) if 'atom_filter' in result else ''
    for index, row in enumerate(result['interactions']):
        geometry = row.get('geometry', {})
        leg_a, leg_b = geometry.get('leg_a', {}), geometry.get('leg_b', {})
        writer.writerow({
            'interaction': numbers[index] if numbers is not None else index + 1,
            'type': row['type'], 'status': row['status'],
            'a_residue': row['a_residue'], 'b_residue': row['b_residue'],
            'a_atoms': ' | '.join(map(atom_label, row['a_ids'])),
            'b_atoms': ' | '.join(map(atom_label, row['b_ids'])),
            'distance_A': format(row['distance'], '.4f'),
            'D_H_A_deg': (format(row['angle'], '.3f') if row['type'] == 'hbond'
                          and row['angle'] is not None else ''),
            'C_X_Y_deg': (format(row['angle'], '.3f') if row['type'] == 'halogen_bond'
                          and row['angle'] is not None else ''),
            'donor_side': row['donor_side'], 'notes': row['notes'],
            'occupancy_policy': result['parameters'].get('occupancy_policy', 'strict'),
            'atom_pairs': json.dumps(row['atom_pairs'], ensure_ascii=False),
            **{key: result[key] for key in ('selection_a', 'selection_b', 'state', 'rules_version')},
            **{key: result['parameters'].get(key) for key in DEFAULTS},
            'water_selection': result.get('water_selection') or '',
            'distance_definition': _DISTANCE_DEFINITIONS[row['type']],
            'subtype': row.get('subtype'), 'cation_side': row.get('cation_side'),
            'ring_angle_deg': geometry.get('ring_angle_deg'), 'lateral_offset_A': geometry.get('offset_A'),
            'height_A': geometry.get('height_A'), 'water_residue': row.get('water_residue'),
            'water_atom': atom_label(row['water_id']) if row.get('water_id') else '',
            'water_angle_deg': geometry.get('water_angle'),
            'A_water_distance_A': leg_a.get('distance'), 'B_water_distance_A': leg_b.get('distance'),
            'A_leg_status': leg_a.get('status'), 'B_leg_status': leg_b.get('status'),
            'A_leg_donor': leg_a.get('donor'), 'B_leg_donor': leg_b.get('donor'),
            'A_leg_D_H_A_deg': leg_a.get('angle'), 'B_leg_D_H_A_deg': leg_b.get('angle'),
            'geometry_json': json.dumps(geometry, ensure_ascii=False) if geometry else '',
            'atom_filter_json': atom_filter,
            'source_status': result.get('source_validation', {}).get('status', 'unknown'),
            'source_validation_reason': result.get('source_validation', {}).get('reason', ''),
        })


def export_result(result, path, csv_mode='concise'):
    """Save concise/detailed CSV or original JSON, replacing only on success."""
    target = Path(path).expanduser().absolute()
    extension = target.suffix.lower()
    if extension not in ('.csv', '.json'):
        raise ValueError('请选择 .csv 或 .json 文件。')
    if csv_mode not in ('concise', 'detailed'):
        raise ValueError('CSV 导出模式须为 concise 或 detailed。')
    encoding = 'utf-8-sig' if extension == '.csv' else 'utf-8'
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding=encoding, newline='',
                                         dir=target.parent, delete=False) as stream:
            temporary = stream.name
            if extension == '.csv':
                (_write_csv if csv_mode == 'concise' else _write_detailed_csv)(result, stream)
            else:
                json.dump(result, stream, ensure_ascii=False, allow_nan=False, indent=2)
                stream.write('\n')
        os.replace(temporary, target)
    finally:
        if temporary and os.path.exists(temporary):
            os.unlink(temporary)
    return str(target)
