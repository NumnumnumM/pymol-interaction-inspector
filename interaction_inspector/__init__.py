"""Interaction Inspector, a PyMOL plugin for noncovalent contact analysis."""

import sys

__version__ = "2.19.0"
__license__ = "MIT"
__url__ = "https://github.com/NumnumnumM/pymol-interaction-inspector"


def inter_analyze(selection_a, selection_b, name="ia_result", state=0, output="",
                  hbond_distance=None, hbond_angle=None, hydrophobic_distance=None,
                  salt_distance=None, occupancy_policy="auto", ring_distance=None,
                  ring_angle=None, ring_offset=None, cation_pi_distance=None,
                  cation_pi_offset=None, water_distance=None, water_min_angle=None,
                  water_max_angle=None, halogen_distance=None, halogen_angle=None,
                  metal_distance=None, water_selection=None, line_width=0.08,
                  label_mode="auto", overlap_mode="auto"):
    """inter_analyze selection_a, selection_b [, name [, state [, output]]]

    Cutoffs in angstroms or degrees: hbond_distance, hbond_angle, hydrophobic_distance,
    salt_distance, ring_distance, ring_angle, ring_offset, cation_pi_distance,
    cation_pi_offset, water_distance, water_min_angle, water_max_angle,
    halogen_distance, halogen_angle and metal_distance.
    water_selection: optional solvent selection; defaults to the target objects.
    occupancy_policy: auto (default) or strict.
    line_width: radius of the dashed interaction indicators in angstroms.
    label_mode: auto (compact overview), all or focus (only when inspecting a contact).
    overlap_mode: auto (exclude a contained region's residues from one chain) or strict.
    """
    # Command-line stub: the analysis bridge, its scene helpers and NumPy are
    # imported on first use, never while PyMOL initializes plugins.
    from .bridge import inter_analyze as command
    return command(selection_a, selection_b, name, state, output,
                   hbond_distance, hbond_angle, hydrophobic_distance,
                   salt_distance, occupancy_policy, ring_distance,
                   ring_angle, ring_offset, cation_pi_distance,
                   cation_pi_offset, water_distance, water_min_angle,
                   water_max_angle, halogen_distance, halogen_angle,
                   metal_distance, water_selection, line_width,
                   label_mode, overlap_mode)


def inter_export(path, name="", csv_mode="concise"):
    """inter_export path [, result_group_name [, csv_mode]]

    CSV defaults to concise residue/atom names. Use csv_mode=detailed for the
    complete CSV including analytical parameters. JSON retains full data.
    """
    from .bridge import inter_export as command
    return command(path, name, csv_mode)


def register_commands():
    """Register the same commands in desktop or headless PyMOL."""
    from pymol import cmd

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
