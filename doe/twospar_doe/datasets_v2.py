"""
SplineCloud datasets v2 of the two-spar console (METHODOLOGY_v2.md, section 2.3), from the
results of run_doe_v2.py.

Writes to results/v2/datasets/:

    planform.csv            eta [-], cr [mm], TR [-]               -> chord [mm], x LE [mm]
    part_geometry.csv       eta [-], cr [mm], TR [-], tf/cr [-]    -> per part (front, rear, foam): A, centroid,
                                                                      Ix, Iy, Ixy about the part's centroid, y max, y min
    section_rigidity.csv    eta [-], cr [mm], TR [-], tf/cr [-]    -> EA, EIx, EIy, EIxy, m lin, neutral axis
    console_properties.csv  cr [mm], TR [-], tf/cr [-]             -> m/L, spar mass share, z cg/L, x cg
    validation/*.csv        the same tables for the validation consoles (never used for fitting)
    README.md               model cards: inputs, ranges, responses, units, family constants

Column names (COLUMN_NAMES): plain words separated by spaces, unit in square brackets.

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/datasets_v2.py [--results doe/twospar_doe/results/v2]
"""

import argparse
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from coupling import PART_GEOMETRY, SECTION_RIGIDITY, CONSOLE_V2, TWOSPAR_PARTS


SECTION_INPUTS = ["eta", "c_r_mm", "TR", "tf_rel_root"]
PLANFORM_INPUTS = ["eta", "c_r_mm", "TR"]
CONSOLE_INPUTS = ["c_r_mm", "TR", "tf_rel_root"]
GEOMETRY_COLUMNS = [q.format(k=k) for k in TWOSPAR_PARTS for q in PART_GEOMETRY]

## column -> (description, exponent of c_r at fixed eta, TR, tf_rel_root; METHODOLOGY_v2.md 3.3)
PART_NAMES = {"front": "front spar", "rear": "rear spar", "foam": "foam"}
DESCRIPTIONS = {
    "eta": "relative span position z/L: 0 at the root, 1 at the tip",
    "c_r_mm": "root chord [mm]",
    "TR": "taper ratio c_tip/c_r (straight taper)",
    "tf_rel_root": "front-spar thickness / root chord, t_f/c_r (constant along the span; t_r = 0.5 t_f)",
    "chord_mm": ("local chord c [mm]", 1),
    "x_le_mm": ("local leading edge, chordwise from the root leading edge [mm]", 1),
    "EA_N": ("axial rigidity EA [N]", 2),
    "EIx_Nm2": ("flapwise bending rigidity EI_x about the neutral axis [N m^2]", 4),
    "EIy_Nm2": ("chordwise bending rigidity EI_y about the neutral axis [N m^2]", 4),
    "EIxy_Nm2": ("product bending rigidity EI_xy about the neutral axis [N m^2]", 4),
    "m_lin_kg_m": ("mass per unit span m' [kg/m]", 2),
    "x_na_mm": ("neutral axis, from the local leading edge along the chord [mm]", 1),
    "y_na_mm": ("neutral axis, from the chord line [mm]", 1),
    "m_per_L_kg_m": ("console mass per metre of console length, m/L [kg/m]", 2),
    "struct_mass_share": ("spar mass / console mass [-]", 0),
    "z_cg_over_L": ("spanwise centre of gravity / console length [-]", 0),
    "x_cg_mm": ("chordwise centre of gravity, from the root leading edge [mm]", 1),
}
for k, part in PART_NAMES.items():
    DESCRIPTIONS.update({
        f"A_{k}_mm2": (f"area of the {part} [mm^2]", 2),
        f"x_c_{k}_mm": (f"centroid of the {part}, from the local leading edge [mm]", 1),
        f"y_c_{k}_mm": (f"centroid of the {part}, from the chord line [mm]", 1),
        f"Ix_{k}_mm4": (f"second moment of the {part} about its centroid, axis parallel to x [mm^4]", 4),
        f"Iy_{k}_mm4": (f"second moment of the {part} about its centroid, axis parallel to y [mm^4]", 4),
        f"Ixy_{k}_mm4": (f"product moment of the {part} about its centroid [mm^4]", 4),
        f"y_max_{k}_mm": (f"highest point of the {part} (upper extreme fibre) [mm]", 1),
        f"y_min_{k}_mm": (f"lowest point of the {part} (lower extreme fibre) [mm]", 1),
    })


## CSV column names for SplineCloud: plain words separated by spaces, unit in square brackets
## ([-] for dimensionless). The raw results and the code keep the internal names (left).
COLUMN_NAMES = {
    "eta": "eta [-]", "c_r_mm": "cr [mm]", "TR": "TR [-]", "tf_rel_root": "tf/cr [-]",
    "chord_mm": "chord [mm]", "x_le_mm": "x LE [mm]",
    "EA_N": "EA [N]", "EIx_Nm2": "EIx [N m^2]", "EIy_Nm2": "EIy [N m^2]", "EIxy_Nm2": "EIxy [N m^2]",
    "m_lin_kg_m": "m lin [kg/m]", "x_na_mm": "x na [mm]", "y_na_mm": "y na [mm]",
    "m_per_L_kg_m": "m/L [kg/m]", "struct_mass_share": "spar mass share [-]",
    "z_cg_over_L": "z cg/L [-]", "x_cg_mm": "x cg [mm]",
}
for _k in TWOSPAR_PARTS:
    COLUMN_NAMES.update({
        f"A_{_k}_mm2": f"A {_k} [mm^2]", f"x_c_{_k}_mm": f"xc {_k} [mm]", f"y_c_{_k}_mm": f"yc {_k} [mm]",
        f"Ix_{_k}_mm4": f"Ix {_k} [mm^4]", f"Iy_{_k}_mm4": f"Iy {_k} [mm^4]", f"Ixy_{_k}_mm4": f"Ixy {_k} [mm^4]",
        f"y_max_{_k}_mm": f"y max {_k} [mm]", f"y_min_{_k}_mm": f"y min {_k} [mm]",
    })


def display(df):
    """The table with the SplineCloud column names"""
    return df.rename(columns=COLUMN_NAMES)


def load_stage(results_dir, stage):
    with open(os.path.join(results_dir, stage, "config.json")) as f:
        config = json.load(f)
    consoles = pd.read_csv(os.path.join(results_dir, stage, "consoles.csv"))
    stations = pd.read_csv(os.path.join(results_dir, stage, "stations.csv"))
    failed = consoles[consoles.status != "ok"]
    if len(failed):
        print(f"Warning: {len(failed)} failed consoles in {stage} are left out")
    return config, consoles[consoles.status == "ok"], stations


def tables(consoles, stations):
    st = stations.sort_values(SECTION_INPUTS)
    return {
        "planform.csv": st.drop_duplicates(PLANFORM_INPUTS)[PLANFORM_INPUTS + ["chord_mm", "x_le_mm"]],
        "part_geometry.csv": st[SECTION_INPUTS + GEOMETRY_COLUMNS],
        "section_rigidity.csv": st[SECTION_INPUTS + list(SECTION_RIGIDITY)],
        "console_properties.csv": consoles.sort_values(CONSOLE_INPUTS)[CONSOLE_INPUTS + list(CONSOLE_V2)],
    }


def readme(config, datasets):
    mats = config["materials"]
    spar, foam = mats[config["spar_material"]], mats[config["foam_material"]]
    lines = [
        "# Two-spar console: SplineCloud datasets v2",
        "",
        "Generated by `datasets_v2.py` from `run_doe_v2.py` results; method in `METHODOLOGY_v2.md`.",
        "Column names: plain words, unit in square brackets ([-] = dimensionless). One response column = one model.",
        "",
        "## Family constants (two-spar sheet, METHODOLOGY_v2.md 3.1)",
        "",
        f"- airfoil {config['airfoil_name']} at root and tip; no twist, no dihedral, no shell",
        f"- chord alignment factor a = {config['chord_align_factor']} (straight quarter-chord line)",
        f"- front spar centred at {config['x_ch_front']} c, rear spar at {config['x_ch_rear']} c; "
        f"t_r = {config['tr_over_tf']} t_f; full-depth vertical webs",
        f"- spars {config['spar_material']}: E = {spar['tensile_modulus']/1e9:g} GPa, rho = {spar['density']:g} kg/m^3; "
        f"foam {config['foam_material']}: E = {foam['tensile_modulus']/1e6:g} MPa, rho = {foam['density']:g} kg/m^3 "
        "(materials matter only for section_rigidity and console_properties)",
        "- section coordinates: x along the chord from the local leading edge (aft), y normal to the chord (up)",
        "",
        "## Inputs and ranges",
        "",
        "| Column | Meaning | Levels |",
        "|---|---|---|",
        f"| `{COLUMN_NAMES['eta']}` | {DESCRIPTIONS['eta']} | {len(config['etas'])} "
        f"({config.get('eta_spacing', 'adaptive')} spacing): {', '.join(f'{e:g}' for e in config['etas'])} |",
        f"| `{COLUMN_NAMES['c_r_mm']}` | {DESCRIPTIONS['c_r_mm']} | {len(config['root_chords_mm'])} (geometric): "
        f"{', '.join(f'{c:g}' for c in config['root_chords_mm'])} |",
        f"| `{COLUMN_NAMES['TR']}` | {DESCRIPTIONS['TR']} | {len(config['taper_ratios'])}: {', '.join(f'{t:g}' for t in config['taper_ratios'])} |",
        f"| `{COLUMN_NAMES['tf_rel_root']}` | {DESCRIPTIONS['tf_rel_root']} | {len(config['rel_spar_thicknesses'])}: "
        f"{', '.join(f'{t:g}' for t in config['rel_spar_thicknesses'])} |",
        "",
        f"The console length L does not enter any section model; all consoles were built at L = "
        f"{config['reference_length_mm']:g} mm, and the size check confirms the independence from L.",
        "Fit within the ranges only. Responses span several decades (e.g. Ix in mm^4): scale them",
        "to O(1) before fitting if the fitter uses absolute tolerances.",
        "",
        "The column p is the exponent of cr at fixed (eta, TR, tf/cr), for checks only:",
        "the models learn the dependence on c_r.",
        "",
    ]
    for name, (inputs, df) in datasets.items():
        lines += [f"## `{name}` ({len(df)} rows; inputs: {', '.join(f'`{COLUMN_NAMES[i]}`' for i in inputs)})", "",
                  "| Column (model) | Meaning | p |", "|---|---|---|"]
        for col in df.columns:
            if col in inputs:
                continue
            desc, p = DESCRIPTIONS[col]
            lines.append(f"| `{COLUMN_NAMES[col]}` | {desc} | {p} |")
        lines.append("")
    lines += [
        "## Validation tables",
        "",
        "`validation/` holds the same four tables for Latin-hypercube consoles inside the box",
        "(random c_r, TR, tf_rel_root; the same eta stations). Use them to test the fitted models.",
        "",
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=os.path.join(HERE, "results", "v2"))
    args = parser.parse_args()

    out_dir = os.path.join(args.results, "datasets")
    os.makedirs(os.path.join(out_dir, "validation"), exist_ok=True)

    config, consoles, stations = load_stage(args.results, "main")
    main_tables = tables(consoles, stations)
    _, v_consoles, v_stations = load_stage(args.results, "validation")
    inputs = {"planform.csv": PLANFORM_INPUTS, "part_geometry.csv": SECTION_INPUTS,
              "section_rigidity.csv": SECTION_INPUTS, "console_properties.csv": CONSOLE_INPUTS}

    for name, df in main_tables.items():
        display(df).to_csv(os.path.join(out_dir, name), index=False)
        print(f"  {name}: {df.shape[0]} rows x {df.shape[1]} columns")
    for name, df in tables(v_consoles, v_stations).items():
        display(df).to_csv(os.path.join(out_dir, "validation", name), index=False)
        print(f"  validation/{name}: {df.shape[0]} rows")

    with open(os.path.join(out_dir, "README.md"), "w") as f:
        f.write(readme(config, {n: (inputs[n], df) for n, df in main_tables.items()}))
    print(f"  README.md -> {os.path.relpath(out_dir)}")


if __name__ == "__main__":
    main()
