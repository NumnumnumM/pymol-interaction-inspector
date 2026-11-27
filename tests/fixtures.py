"""Small, deliberately artificial structures; no experimental data required."""

from interaction_inspector.engine import analyze


def atom(number, name, elem, coord, *, resn="ALA", resi="96", chain="A", **extra):
    return {
        "id": "demo_complex:{}".format(number), "object": "demo_complex",
        "segi": "", "chain": chain, "resn": resn, "resi": resi,
        "name": name, "elem": elem, "coord": list(coord),
        "alt": "", "occupancy": 1.0, "formal_charge": 0, **extra,
    }


def hydrophobic_fixture(distance=3.8):
    atoms = [
        atom(1, "CB", "C", (0, 0, 0)),
        atom(2, "CG", "C", (-1, 0, 0)),
        atom(3, "CB", "C", (distance, 0, 0), chain="B", resi="12"),
        atom(4, "CG", "C", (distance + 1, 0, 0), chain="B", resi="12"),
    ]
    ids = [a["id"] for a in atoms]
    return atoms, [(ids[0], ids[1], 1), (ids[2], ids[3], 1)], set(ids[:2]), set(ids[2:])


def polar_fixture():
    # Collinear D-H-A gives 180 degrees. The two ASP oxygens have centroid
    # (3, 1, 0), deliberately distinct from the nearest atom at (3, 0, 0).
    atoms = [
        atom(1, "NZ", "N", (0, 0, 0), resn="LYS", resi="57"),
        atom(2, "HZ1", "H", (1, 0, 0), resn="LYS", resi="57"),
        atom(3, "OD1", "O", (3, 0, 0), resn="ASP", resi="231", chain="B"),
        atom(4, "OD2", "O", (3, 2, 0), resn="ASP", resi="231", chain="B"),
    ]
    ids = [a["id"] for a in atoms]
    return atoms, [(ids[0], ids[1], 1)], {ids[0]}, set(ids[2:])


def export_fixture():
    atoms, bonds, a, b = polar_fixture()
    result = analyze(atoms, bonds, a, b)
    result.update(
        atoms={atom["id"]: atom for atom in atoms},
        selection_a="demo_complex and chain A",
        selection_b="demo_complex and chain B",
        state=1, rules_version="2.5.2",
        scene_objects={},
        source_validation={"status": "valid"},
    )
    return result
