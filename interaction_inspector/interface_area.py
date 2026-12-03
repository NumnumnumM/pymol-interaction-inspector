"""Detached Shrake--Rupley solvent accessible and buried interface areas.

Sampling a fixed Fibonacci sphere makes repeated calculations deterministic.
Radii are Bondi-style van der Waals radii in Angstroms (SE=1.90, B=1.92).
Only conformer-eligible heavy endpoint atoms participate: solvent/metal ions
and atoms outside A/B do not occlude the measured two-component interface.
Reference: Shrake & Rupley (1973); https://biopython.org/docs/latest/api/Bio.PDB.SASA.html
"""
from collections import defaultdict
import csv
import json
import math
from pathlib import Path

from .engine import _prepare, _selected_endpoints, _parameters, AnalysisCancelled
from .science_io import atomic_text

RADII = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'P': 1.80,
         'F': 1.47, 'CL': 1.75, 'BR': 1.85, 'I': 1.98, 'B': 1.92, 'SE': 1.90}


def residue_key(atom):
    return tuple(str(atom.get(k) or '') for k in ('object', 'segi', 'chain', 'resi', 'resn'))


def sphere_points(samples):
    if isinstance(samples, bool) or int(samples) != samples or not 32 <= int(samples) <= 4096:
        raise ValueError('表面采样点数须为 32–4096 的整数。')
    samples = int(samples)
    golden = math.pi * (3. - math.sqrt(5.))
    points = []
    for i in range(samples):
        z = 1. - 2. * (i + .5) / samples
        r = math.sqrt(max(0., 1. - z*z))
        angle = golden * i
        points.append((r*math.cos(angle), r*math.sin(angle), z))
    return points


def compute_interface_area(structure, settings=None, probe_radius=1.4, samples=240,
                           progress=None, cancel=None):
    """Return JSON-safe per-atom/residue areas without mutating input atoms.

    The exact same sampled point is used for isolated and complex visibility,
    ensuring each atom's buried area is non-negative even at low resolution.
    Total buried SASA = delta_A + delta_B. Mean interface area = total / 2.
    These are geometric descriptors, not interaction energies.
    """
    probe = float(probe_radius)
    if not math.isfinite(probe) or not .1 <= probe <= 5.:
        raise ValueError('探针半径须为 0.1–5.0 Å。')
    points = sphere_points(samples)
    params = _parameters(settings)
    warnings = []
    a, b = set(structure['ids_a']), set(structure['ids_b'])
    if a & b:
        raise ValueError('界面面积计算的 A/B 原子不能重叠。')
    prepared, _ = _prepare(structure['atoms'], structure.get('bonds', []), a, b,
                           warnings, params['occupancy_policy'],
                           {tuple(s) for s in structure.get('nonzero_scopes', [])})
    counts = {}
    for side, ids in (('A', a), ('B', b)):
        counts[side] = {}
        eligible = _selected_endpoints(ids, prepared, counts[side])
        if side == 'A':
            a = eligible
        else:
            b = eligible
    if not a or not b:
        raise ValueError('两侧均需至少一个符合原分析过滤策略的重原子。')
    cross_bonds = sum((i in a and j in b) or (i in b and j in a)
                      for i,j,_order in structure.get('bonds', []))
    if cross_bonds:
        warnings.append('A/B 之间存在 {} 条输入化学键；面积描述选区的几何分界，不代表两个独立分子的结合界面。'.format(cross_bonds))
    atoms = [prepared[i] for i in sorted(a | b)]
    sides = ['A' if atom['id'] in a else 'B' for atom in atoms]
    radii = [RADII[atom['elem']] + probe for atom in atoms]
    coords = [atom['coord'] for atom in atoms]
    cell_size = max(radii) * 2.
    cells = defaultdict(list)
    def cell(p):
        return tuple(math.floor(x/cell_size) for x in p)
    for i, coord in enumerate(coords):
        cells[cell(coord)].append(i)
    result_atoms, residues = [], {}
    for i, atom in enumerate(atoms):
        if cancel and cancel():
            raise AnalysisCancelled('界面面积计算已取消。')
        cx, cy, cz = coords[i]
        r = radii[i]
        gx, gy, gz = cell(coords[i])
        own, other = [], []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in cells.get((gx+dx, gy+dy, gz+dz), ()):
                        if i == j:
                            continue
                        px, py, pz = coords[j]
                        d2 = (px-cx)**2+(py-cy)**2+(pz-cz)**2
                        if d2 < 1.e-16 and abs(r-radii[j]) < 1.e-8:
                            raise ValueError('存在同坐标、同半径的重原子，面积归属不确定；请检查重叠原子。')
                        if d2 < (r+radii[j])**2:
                            (own if sides[j] == sides[i] else other).append((px, py, pz, radii[j]**2))
        # Nearby occluders usually terminate a sample's tests early.
        own.sort(key=lambda p: (p[0]-cx)**2+(p[1]-cy)**2+(p[2]-cz)**2)
        other.sort(key=lambda p: (p[0]-cx)**2+(p[1]-cy)**2+(p[2]-cz)**2)
        isolated = combined = 0
        for n, (ux, uy, uz) in enumerate(points):
            if n % 64 == 0 and cancel and cancel():
                raise AnalysisCancelled('界面面积计算已取消。')
            x, y, z = cx+r*ux, cy+r*uy, cz+r*uz
            if any((x-px)**2+(y-py)**2+(z-pz)**2 < rsq-1.e-10 for px, py, pz, rsq in own):
                continue
            isolated += 1
            if not any((x-px)**2+(y-py)**2+(z-pz)**2 < rsq-1.e-10 for px, py, pz, rsq in other):
                combined += 1
        factor = 4.*math.pi*r*r / len(points)
        iso, comp, buried = isolated*factor, combined*factor, (isolated-combined)*factor
        row = dict(id=atom['id'], side=sides[i], residue=list(residue_key(atom)),
                   isolated_sasa=iso, complex_sasa=comp, buried_sasa=buried)
        result_atoms.append(row)
        key = (sides[i], residue_key(atom))
        group = residues.setdefault(key, dict(side=sides[i], residue=list(key[1]),
                            isolated_sasa=0., complex_sasa=0., buried_sasa=0., atom_ids=[]))
        for name in ('isolated_sasa', 'complex_sasa', 'buried_sasa'):
            group[name] += row[name]
        group['atom_ids'].append(atom['id'])
        if progress and (i % 8 == 0 or i == len(atoms)-1):
            progress(round(100*(i+1)/len(atoms)), '计算溶剂可及表面 {}/{}'.format(i+1, len(atoms)))
    totals = {side: {field: sum(r[field] for r in result_atoms if r['side'] == side)
                    for field in ('isolated_sasa', 'complex_sasa', 'buried_sasa')} for side in ('A', 'B')}
    total_buried = totals['A']['buried_sasa'] + totals['B']['buried_sasa']
    return dict(schema_version=1, method='Shrake-Rupley / Fibonacci sphere', units='Angstrom^2',
                probe_radius=probe, samples_per_atom=len(points), radii=dict(RADII),
                occupancy_policy=params['occupancy_policy'], atom_counts={'A': len(a), 'B': len(b)},
                cross_target_covalent_bonds=cross_bonds,
                area_definition='total_buried_sasa=delta_A+delta_B; mean_interface_area=total_buried_sasa/2',
                total_buried_sasa=total_buried, mean_interface_area=total_buried/2.,
                totals=totals, residues=sorted(residues.values(), key=lambda r: (r['side'], r['residue'])),
                atoms=result_atoms, warnings=warnings,
                interpretation='基于当前冻结坐标的几何面积；不是结合能或亲和力。')


def export_interface_area(result, path):
    path = Path(path)
    if path.suffix.lower() == '.json':
        with atomic_text(path) as handle:
            json.dump(result,handle,ensure_ascii=False,indent=2,allow_nan=False)
        return
    with atomic_text(path,'utf-8-sig') as handle:
        writer = csv.writer(handle)
        writer.writerow(['side', 'object', 'segment', 'chain', 'position', 'residue',
                         'isolated_SASA_A2', 'complex_SASA_A2', 'buried_SASA_A2', 'probe_A', 'samples'])
        for row in result['residues']:
            writer.writerow([row['side'], *row['residue'], row['isolated_sasa'], row['complex_sasa'],
                             row['buried_sasa'], result['probe_radius'], result['samples_per_atom']])
