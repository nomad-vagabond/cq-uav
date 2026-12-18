"""
SplineCloud datasets v3 of the two-spar console (METHODOLOGY_v3.md, section 2.3), from the
results of run_doe_v3.py. One geometry file per structural component.

Writes to results/v3/datasets/:

    primary/planform.csv                eta [-], cr [mm], TR [-]             -> chord [mm]
    primary/front_spar_geometry.csv     eta [-], cr [mm], TR [-], tf/cr [-]  -> the part model set (14 models)
    primary/rear_spar_geometry.csv      (the same)
    primary/foam_geometry.csv           (the same)
    helper/leading_edge.csv             eta [-], cr [mm], TR [-]             -> x LE [mm]
    validation/section_rigidity.csv     eta [-], cr [mm], TR [-], tf/cr [-]  -> CAD EA, EIx, EIy, EIxy, m lin, x na, y na
    validation/console_properties.csv   cr [mm], TR [-], tf/cr [-]           -> CAD m/L, spar mass share, z cg/L, x cg
    validation/consoles/                the same layout for the Latin-hypercube validation consoles
    README.md                           model cards: group, meaning, unit, exponent of cr, ranges, constants

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/datasets_v3.py [--airfoil "NACA 2412"] [--smoke] [--results <folder>]
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from coupling import PART_SET, SECTION_RIGIDITY, CONSOLE_V2, part_column
from run_doe_v2 import DEFAULT_AIRFOIL, DEFAULT_AIRFOIL_GROUP, default_out_dir, check_airfoil
from datasets_v2 import load_stage, COLUMN_NAMES, DESCRIPTIONS, SECTION_INPUTS, PLANFORM_INPUTS, CONSOLE_INPUTS


## structural components: internal part name -> file stem and description
COMPONENTS = {
    "front": ("front_spar", "front spar (plywood web, thickness t_f, centred at 0.25 c)"),
    "rear": ("rear_spar", "rear spar (plywood web, thickness t_r = 0.5 t_f, centred at 0.70 c)"),
    "foam": ("foam", "foam core (XPS, three pieces between the webs)"),
}

## part model set: internal name -> (column name, meaning, exponent of cr, needed for)
PART_MODELS = {
    "A_mm2": ("A [mm^2]", "cross-section area", 2, "EA, neutral axis, parallel-axis terms, mass per unit span"),
    "x_c_mm": ("xc [mm]", "centroid, from the local leading edge along the chord", 1, "neutral axis, EI_y"),
    "y_c_mm": ("yc [mm]", "centroid, from the chord line", 1, "neutral axis, EI_x"),
    "Ix_mm4": ("Ix [mm^4]", "second moment about the part's centroidal axis parallel to x", 4, "EI_x, shear stress"),
    "Iy_mm4": ("Iy [mm^4]", "second moment about the part's centroidal axis parallel to y", 4, "EI_y, shear stress"),
    "Ixy_mm4": ("Ixy [mm^4]", "product moment about the part's centroid", 4, "EI_xy"),
    "x_min_mm": ("x min [mm]", "bounding box: most forward point, from the local leading edge", 1, "normal stress (M_y)"),
    "x_max_mm": ("x max [mm]", "bounding box: most aft point, from the local leading edge", 1, "normal stress (M_y)"),
    "y_min_mm": ("y min [mm]", "bounding box: lowest point, from the chord line", 1, "normal stress (M_x)"),
    "y_max_mm": ("y max [mm]", "bounding box: highest point, from the chord line", 1, "normal stress (M_x)"),
    "Q_upper_mm3": ("Q upper [mm^3]", "first moment, about the centroidal axis parallel to x, of the area above it",
                    3, "shear stress from V_y"),
    "b_mm": ("b [mm]", "total width along the centroidal axis parallel to x (sum over pieces)", 1,
             "shear stress from V_y"),
    "Q_aft_mm3": ("Q aft [mm^3]", "first moment, about the centroidal axis parallel to y, of the area aft of it",
                  3, "shear stress from V_x"),
    "h_mm": ("h [mm]", "total height along the centroidal axis parallel to y (sum over pieces)", 1,
             "shear stress from V_x"),
}
assert tuple(PART_MODELS) == PART_SET


def tables(consoles, stations):
    """Relative path -> table with internal column names (renamed on writing)"""
    st = stations.sort_values(SECTION_INPUTS)
    out = {
        "primary/planform.csv": st.drop_duplicates(PLANFORM_INPUTS)[PLANFORM_INPUTS + ["chord_mm"]],
        "helper/leading_edge.csv": st.drop_duplicates(PLANFORM_INPUTS)[PLANFORM_INPUTS + ["x_le_mm"]],
        "validation/section_rigidity.csv": st[SECTION_INPUTS + list(SECTION_RIGIDITY)],
        "validation/console_properties.csv": consoles.sort_values(CONSOLE_INPUTS)[CONSOLE_INPUTS + list(CONSOLE_V2)],
    }
    for part, (stem, _) in COMPONENTS.items():
        cols = {part_column(part, name): name for name in PART_SET}
        out[f"primary/{stem}_geometry.csv"] = st[SECTION_INPUTS + list(cols)].rename(columns=cols)
    return out


def column_names(path):
    """Internal -> SplineCloud column names for one table"""
    if path.startswith("primary/") and path.endswith("_geometry.csv"):
        return {**COLUMN_NAMES, **{name: col for name, (col, *_) in PART_MODELS.items()}}
    return COLUMN_NAMES


def write(tables_, out_dir):
    for path, df in tables_.items():
        target = os.path.join(out_dir, path)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        df.rename(columns=column_names(path)).to_csv(target, index=False)


def readme(config, tables_):
    mats = config["materials"]
    spar, foam = mats[config["spar_material"]], mats[config["foam_material"]]
    levels = lambda xs: ", ".join(f"{x:g}" for x in xs)
    n = {path: len(df) for path, df in tables_.items()}
    lines = [
        "# Two-spar console: SplineCloud datasets v3",
        "",
        "Generated by `datasets_v3.py` from `run_doe_v3.py` results; method in `METHODOLOGY_v3.md`.",
        "Column names: plain words, unit in square brackets ([-] = dimensionless). One response column = one model.",
        "",
        "- **primary**: needed for rigidity, mass, loads, moments, normal and shear stresses. Geometric only:",
        "  the materials (E, rho per component) are applied when the models are reused (METHODOLOGY_v3.md 2.4).",
        "- **helper**: convenience (positions in the root frame).",
        "- **validation**: CAD values for the configured materials, to check the composed results; not for design.",
        "",
        "## Family constants (two-spar sheet, METHODOLOGY_v3.md 3.1)",
        "",
        f"- airfoil {config['airfoil_name']} at root and tip; no twist, no dihedral, no shell",
        f"- chord alignment factor a = {config['chord_align_factor']} (straight quarter-chord line)",
        f"- front spar centred at {config['x_ch_front']} c, rear spar at {config['x_ch_rear']} c; "
        f"t_r = {config['tr_over_tf']} t_f; full-depth vertical webs",
        "- section coordinates: x along the chord from the local leading edge (aft), y normal to the chord (up)",
        f"- configured materials (validation tables only): spars {config['spar_material']} "
        f"E = {spar['tensile_modulus']/1e9:g} GPa, rho = {spar['density']:g} kg/m^3; foam {config['foam_material']} "
        f"E = {foam['tensile_modulus']/1e6:g} MPa, rho = {foam['density']:g} kg/m^3",
        "",
        "## Inputs and ranges",
        "",
        "| Column | Meaning | Levels |",
        "|---|---|---|",
        f"| `{COLUMN_NAMES['eta']}` | {DESCRIPTIONS['eta']} | {len(config['etas'])} "
        f"({config.get('eta_spacing', 'adaptive')} spacing): {levels(config['etas'])} |",
        f"| `{COLUMN_NAMES['c_r_mm']}` | {DESCRIPTIONS['c_r_mm']} | {len(config['root_chords_mm'])} (geometric): "
        f"{levels(config['root_chords_mm'])} |",
        f"| `{COLUMN_NAMES['TR']}` | {DESCRIPTIONS['TR']} | {len(config['taper_ratios'])}: {levels(config['taper_ratios'])} |",
        f"| `{COLUMN_NAMES['tf_rel_root']}` | {DESCRIPTIONS['tf_rel_root']} | {len(config['rel_spar_thicknesses'])}: "
        f"{levels(config['rel_spar_thicknesses'])} |",
        "",
        f"The console length L does not enter any section model: all consoles were built at L = "
        f"{config['reference_length_mm']:g} mm, and the size check confirms the independence from L.",
        "Fit within the ranges only. Responses span several decades (e.g. Ix in mm^4): scale them to O(1)",
        "before fitting if the fitter uses absolute tolerances. p is the exponent of cr at fixed",
        "(eta, TR, tf/cr), for checks only: the models learn the dependence on cr.",
        "",
        "## Primary",
        "",
        f"### `primary/planform.csv` ({n['primary/planform.csv']} rows; inputs `eta [-]`, `cr [mm]`, `TR [-]`)",
        "",
        "| Model | Meaning | p | Needed for |",
        "|---|---|---|---|",
        f"| `{COLUMN_NAMES['chord_mm']}` | local chord (exact: cr (1 - (1 - TR) eta)) | 1 | aerodynamic load per unit span |",
        "",
    ]
    for part, (stem, desc) in COMPONENTS.items():
        path = f"primary/{stem}_geometry.csv"
        lines += [f"### `{path}` ({n[path]} rows; inputs `eta [-]`, `cr [mm]`, `TR [-]`, `tf/cr [-]`)", "",
                  f"Component: {desc}.", "",
                  "| Model | Meaning | p | Needed for |", "|---|---|---|---|"]
        lines += [f"| `{col}` | {meaning} | {p} | {use} |" for col, meaning, p, use in PART_MODELS.values()]
        lines.append("")
    lines += [
        "## Helper",
        "",
        f"### `helper/leading_edge.csv` ({n['helper/leading_edge.csv']} rows; inputs `eta [-]`, `cr [mm]`, `TR [-]`)",
        "",
        "| Model | Meaning | p |", "|---|---|---|",
        f"| `{COLUMN_NAMES['x_le_mm']}` | {DESCRIPTIONS['x_le_mm'][0]} (exact: a cr (1 - TR) eta) | 1 |",
        "",
        "## Validation (configured materials)",
        "",
    ]
    for path, inputs in (("validation/section_rigidity.csv", "`eta [-]`, `cr [mm]`, `TR [-]`, `tf/cr [-]`"),
                         ("validation/console_properties.csv", "`cr [mm]`, `TR [-]`, `tf/cr [-]`")):
        lines += [f"### `{path}` ({n[path]} rows; inputs {inputs})", "",
                  "| Model | Meaning | p |", "|---|---|---|"]
        cols = SECTION_RIGIDITY if "section" in path else CONSOLE_V2
        lines += [f"| `{COLUMN_NAMES[c]}` | {DESCRIPTIONS[c][0]} | {DESCRIPTIONS[c][1]} |" for c in cols]
        lines.append("")
    lines += [
        "### `validation/consoles/`",
        "",
        "The same layout (primary, helper, validation) for Latin-hypercube consoles inside the box",
        "(random cr, TR, tf/cr; the same eta stations), never used for fitting. Use them to test the",
        "fitted models and the composed rigidity, mass and deflection.",
        "",
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=None,
                        help="results folder (default: the run_doe_v3.py folder of --airfoil, e.g. results/v3/)")
    parser.add_argument("--airfoil", default=DEFAULT_AIRFOIL, help="selects the default results folder")
    parser.add_argument("--smoke", action="store_true", help="the smoke results of --airfoil")
    args = parser.parse_args()
    args.results = args.results or default_out_dir("v3", check_airfoil(DEFAULT_AIRFOIL_GROUP, args.airfoil), args.smoke)
    out_dir = os.path.join(args.results, "datasets")

    config, consoles, stations = load_stage(args.results, "main")
    main_tables = tables(consoles, stations)
    write(main_tables, out_dir)
    for path, df in main_tables.items():
        print(f"  {path}: {df.shape[0]} rows x {df.shape[1]} columns")

    _, v_consoles, v_stations = load_stage(args.results, "validation")
    write(tables(v_consoles, v_stations), os.path.join(out_dir, "validation", "consoles"))
    print(f"  validation/consoles/: {len(v_consoles)} consoles")

    with open(os.path.join(out_dir, "README.md"), "w") as f:
        f.write(readme(config, main_tables))
    print(f"  README.md -> {os.path.relpath(out_dir)}")


if __name__ == "__main__":
    main()
