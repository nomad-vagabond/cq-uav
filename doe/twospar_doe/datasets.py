"""
SplineCloud datasets from the DoE results (METHODOLOGY.md, section 5).

Reads results/sections/ and results/spanwise/ and writes to results/datasets/:

    section_geometry.csv     tf_rel -> geometric moments and extreme fibres (any materials)
    section_properties.csv   tf_rel -> normalised EIx, EIy, EIxy, EIx_eff, EA, m_lin, ...
    spanwise_properties.csv  (eta, TR, tf_rel_root) -> rigidity and mass per span (eta-explicit)
    console_properties.csv   (TR, tf_rel_root) -> console mass, CG, weight-deflection coefficient
    README.md                columns, units and the fixed setup

Shape factors (tr_over_tf, x_ch_front, x_ch_rear) with more than one level in the DoE are
added as inputs.

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/datasets.py [--results doe/twospar_doe/results]
"""

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from coupling import SectionModel, deflection_coeff_weight, MOMENTS


SHAPE_FACTORS = ("tr_over_tf", "x_ch_front", "x_ch_rear")
GROUPS = ("spars", "foam", "front", "rear")
PARTS = ("front", "rear", "foam")

SECTION_PROPERTIES = {
    "EIx": "EI_x / (E_foam c^4): normalised flapwise bending rigidity (about the chordwise x axis)",
    "EIy": "EI_y / (E_foam c^4): normalised chordwise bending rigidity",
    "EIxy": "EI_xy / (E_foam c^4): normalised product rigidity",
    "EIx_eff": "EI_x,eff / (E_foam c^4) = EIx - EIxy^2 / EIy: normalised flapwise rigidity under a pure flapwise moment",
    "m_lin": "m' / (rho_foam c^2): normalised mass per unit span",
    "EA": "EA / (E_foam c^2): normalised axial rigidity",
    "x_ch_na": "(x_na - x_LE) / c: neutral axis, chordwise",
    "y_ch_na": "y_na / c: neutral axis, vertical (chord line at 0)",
    "spar_EI_share": "spars' share of EI_x",
    "spar_mass_share": "spars' share of m'",
}

SPANWISE_PROPERTIES = {
    "EIx_root": "EI_x / (E_foam c_r^4) = c_rel^4 EIx(tf_rel)",
    "EIx_eff_root": "EI_x,eff / (E_foam c_r^4) = c_rel^4 EIx_eff(tf_rel)",
    "EIy_root": "EI_y / (E_foam c_r^4) = c_rel^4 EIy(tf_rel)",
    "EIxy_root": "EI_xy / (E_foam c_r^4) = c_rel^4 EIxy(tf_rel)",
    "EA_root": "EA / (E_foam c_r^2) = c_rel^2 EA(tf_rel)",
    "m_lin_root": "m' / (rho_foam c_r^2) = c_rel^2 m_lin(tf_rel)",
    "EIx": "EI_x / (E_foam c^4), local-chord units (O(1) along the span; recommended fit target, multiply by c_rel^4)",
    "EIx_eff": "EI_x,eff / (E_foam c^4), local-chord units (multiply by c_rel^4)",
    "EIy": "EI_y / (E_foam c^4), local-chord units (multiply by c_rel^4)",
    "EIxy": "EI_xy / (E_foam c^4), local-chord units (multiply by c_rel^4)",
    "m_lin": "m' / (rho_foam c^2), local-chord units (multiply by c_rel^2)",
    "x_ch_na": "(x_na - x_LE) / c",
    "y_ch_na": "y_na / c",
}

CONSOLE_PROPERTIES = {
    "m_hat": "console mass / (rho_foam c_r^2 L), from the CAD solids",
    "spar_mass_share": "spars' share of the console mass, from the CAD solids",
    "z_cg_over_L": "spanwise centre of mass / L",
    "x_cg_over_c_r": "chordwise centre of mass from the root leading edge / c_r",
    "K_g": "weight tip-deflection coefficient: w_tip,weight / L = Pi_g K_g (METHODOLOGY.md 6.6)",
}


def ok(df):
    return df[df.status == "ok"].copy()


def varied(df):
    return [k for k in SHAPE_FACTORS if df[k].nunique() > 1]


def load_stage(results_dir, stage, *names):
    stage_dir = os.path.join(results_dir, stage)
    with open(os.path.join(stage_dir, "config.json")) as f:
        config = json.load(f)
    return (config, *[pd.read_csv(os.path.join(stage_dir, n)) for n in names])


def section_datasets(sections):
    inputs = ["tf_rel", *varied(sections)]
    geometry_cols = [f"{m}_{grp}" for grp in GROUPS for m in MOMENTS]
    fibre_cols = [f"{b}_{p}" for p in PARTS for b in ("x_ch_min", "x_ch_max", "y_ch_min", "y_ch_max")]
    order = [*varied(sections), "tf_rel"]
    geometry = sections.sort_values(order)[inputs + geometry_cols + fibre_cols]
    properties = sections.sort_values(order)[inputs + list(SECTION_PROPERTIES)]
    return geometry, properties


def spanwise_dataset(stations):
    inputs = ["eta", "TR", "tf_rel_root", *varied(stations)]
    s = stations.copy()
    c_rel4, c_rel2 = s.c_rel**4, s.c_rel**2
    s["EIx_root"], s["EIx_eff_root"] = c_rel4 * s.EIx, c_rel4 * s.EIx_eff
    s["EIy_root"], s["EIxy_root"] = c_rel4 * s.EIy, c_rel4 * s.EIxy
    s["EA_root"], s["m_lin_root"] = c_rel2 * s.EA, c_rel2 * s.m_lin
    order = [*varied(stations), "TR", "tf_rel_root", "eta"]
    return s.sort_values(order)[inputs + list(SPANWISE_PROPERTIES) + ["c_rel", "tf_rel"]]


def console_dataset(consoles, sections, section_config, chord_align_factor, n_eta=401):
    rows = []
    eta = np.linspace(0.0, 1.0, n_eta)
    shape_cols = list(SHAPE_FACTORS)
    for shape, group in consoles.groupby(shape_cols):
        sel = np.all([np.isclose(sections[k], v) for k, v in zip(shape_cols, shape)], axis=0)
        model = SectionModel.from_table(sections[sel], section_config)
        mats = section_config["materials"]
        rho_ratio = mats[section_config["spar_material"]]["density"] / mats[section_config["foam_material"]]["density"]

        ## chordwise mass centroid of the section / c, from the first moments
        sec = sections[sel].sort_values("tf_rel")
        x_ch_mass = ((rho_ratio * sec.Qy_spars + sec.Qy_foam) / sec.m_lin).values
        x_ch_mass_of = lambda t: np.interp(t, sec.tf_rel.values, x_ch_mass)

        for _, c in group.iterrows():
            TR, tf_rel_root = c.TR, c.tf_rel_root
            c_rel = 1 - (1 - TR) * eta
            m = c_rel**2 * model("m_lin", tf_rel_root / c_rel)
            x_cg = chord_align_factor * (1 - TR) * eta + c_rel * x_ch_mass_of(tf_rel_root / c_rel)   ## / c_r
            rows.append({
                "TR": TR, "tf_rel_root": tf_rel_root, **dict(zip(shape_cols, shape)),
                "m_hat": c.m_hat, "spar_mass_share": c.spar_mass_share,
                "z_cg_over_L": np.trapezoid(eta * m, eta) / np.trapezoid(m, eta),
                "x_cg_over_c_r": np.trapezoid(x_cg * m, eta) / np.trapezoid(m, eta),
                "K_g": deflection_coeff_weight(TR, tf_rel_root, model, n_eta=n_eta),
            })

    df = pd.DataFrame(rows)
    inputs = ["TR", "tf_rel_root", *varied(consoles)]
    return df.sort_values([*varied(consoles), "TR", "tf_rel_root"])[inputs + list(CONSOLE_PROPERTIES)]


def readme(section_config, spanwise_config, datasets):
    mats = section_config["materials"]
    spar, foam = mats[section_config["spar_material"]], mats[section_config["foam_material"]]
    shape = lambda key, levels: ", ".join(f"{v:g}" for v in levels)
    t = section_config["section_tf_rels"]

    lines = [
        "# SplineCloud datasets: two-spar console section and console surrogates",
        "",
        "Generated by `datasets.py` from the DoE in `run_doe.py`; the relations behind every",
        "column are in `../../METHODOLOGY.md` (sections 3, 5 and 6). All quantities are",
        "dimensionless.",
        "",
        "## Fixed setup",
        "",
        f"- Airfoil: {section_config['airfoil_name']} at root and tip, no twist",
        f"- Front spar at x_ch_front = {shape('x_ch_front', section_config['front_spar_positions'])}, "
        f"rear spar at x_ch_rear = {shape('x_ch_rear', section_config['rear_spar_positions'])} (chord fractions), "
        f"t_rear / t_front = tr_over_tf = {shape('tr_over_tf', section_config['rear_to_front_thicknesses'])}",
        f"- Chord alignment factor a = {section_config['chord_align_factor']:g} (straight quarter-chord line)",
        f"- Spars {section_config['spar_material']}: E = {spar['tensile_modulus']:.4g} Pa, "
        f"rho = {spar['density']:g} kg/m^3",
        f"- Foam {section_config['foam_material']}: E = {foam['tensile_modulus']:.4g} Pa, "
        f"rho = {foam['density']:g} kg/m^3 (the reference material of all normalised properties)",
        "",
        "## Notation",
        "",
        "- c_r root chord, c local chord, c_rel = c / c_r = 1 - (1 - TR) eta, L console length, eta = z / L",
        "- E_foam, rho_foam: the foam's Young's modulus and density (reference material)",
        "- tf_rel_root = t_front / c_r (design variable), tf_rel = t_front / c = tf_rel_root / c_rel",
        "- chord frame: x_ch = (x - x_LE) / c, y_ch = y / c (leading edge at the origin, chord line at y_ch = 0)",
        "",
        "## Valid ranges",
        "",
        f"- tf_rel: {min(t):g} to {max(t):g}; that is, tf_rel_root / TR <= {max(t):g}",
        f"- TR: {min(spanwise_config['taper_ratios']):g} to {max(spanwise_config['taper_ratios']):g}; "
        f"tf_rel_root: {min(spanwise_config['rel_spar_thicknesses']):g} to {max(spanwise_config['rel_spar_thicknesses']):g}; "
        "eta: 0 to 1",
        "",
    ]

    def table(title, file, inputs, responses, note=""):
        lines.extend([f"## `{file}`", "", title, ""])
        if note:
            lines.extend([note, ""])
        lines.extend([f"Inputs: {', '.join(f'`{i}`' for i in inputs)}", "", "| Response | Meaning |", "|---|---|"])
        lines.extend(f"| `{k}` | {v} |" for k, v in responses.items())
        lines.append("")

    geometry, properties, spanwise, console = datasets
    table("Geometric moments of every part in the chord frame (normalised by the local chord), about the "
          "leading edge and the chord line, and the parts' bounding boxes (extreme fibres). Combine them for any "
          "material pair with METHODOLOGY.md 3.3 (`coupling.combine_moments`).",
          "section_geometry.csv", [c for c in geometry.columns if c in ("tf_rel", *SHAPE_FACTORS)],
          {"A_<part>": "area A / c^2",
           "Qx_<part>": "first moment Q_x / c^3 = int y_ch dA_ch (about the chord line)",
           "Qy_<part>": "first moment Q_y / c^3 = int x_ch dA_ch (about the leading edge)",
           "Ix_<part>, Iy_<part>, Ixy_<part>": "second moments I / c^4: int y_ch^2 dA_ch, int x_ch^2 dA_ch, int x_ch y_ch dA_ch (Ix goes with EI_x)",
           "<part>": "spars (front + rear), foam, front, rear",
           "x_ch_min_<p>, x_ch_max_<p>, y_ch_min_<p>, y_ch_max_<p>": "bounding box of part p (front, rear, foam)"})
    table("Normalised composite section properties for the material pair above.",
          "section_properties.csv", [c for c in properties.columns if c in ("tf_rel", *SHAPE_FACTORS)],
          SECTION_PROPERTIES)
    table("CAD sections of tapered consoles at the reference planform; eta-explicit.",
          "spanwise_properties.csv", [c for c in spanwise.columns if c in ("eta", "TR", "tf_rel_root", *SHAPE_FACTORS)],
          SPANWISE_PROPERTIES,
          note="`c_rel` and `tf_rel` are auxiliary columns (functions of the inputs), not inputs.")
    table("Console-level quantities. Console mass m = rho_foam c_r^3 (L / c_r) m_hat, "
          "L / c_r = AR (1 + TR) / 4.",
          "console_properties.csv", [c for c in console.columns if c in ("TR", "tf_rel_root", *SHAPE_FACTORS)],
          CONSOLE_PROPERTIES)

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=os.path.join(HERE, "results"))
    args = parser.parse_args()

    section_config, sections = load_stage(args.results, "sections", "sections.csv")
    spanwise_config, consoles, stations = load_stage(args.results, "spanwise", "consoles.csv", "stations.csv")
    sections, consoles = ok(sections), ok(consoles)
    stations = stations.merge(consoles[["S", "AR", "TR", "tf_rel_root", *SHAPE_FACTORS]],
                              on=["S", "AR", "TR", "tf_rel_root", *SHAPE_FACTORS])

    geometry, properties = section_datasets(sections)
    spanwise = spanwise_dataset(stations)
    console = console_dataset(consoles, sections, section_config, spanwise_config["chord_align_factor"])

    out_dir = os.path.join(args.results, "datasets")
    os.makedirs(out_dir, exist_ok=True)
    for name, df in (("section_geometry", geometry), ("section_properties", properties),
                     ("spanwise_properties", spanwise), ("console_properties", console)):
        path = os.path.join(out_dir, f"{name}.csv")
        df.to_csv(path, index=False, float_format="%.10g")
        print(f"  {os.path.relpath(path)}: {len(df)} rows x {df.shape[1]} columns")

    with open(os.path.join(out_dir, "README.md"), "w") as f:
        f.write(readme(section_config, spanwise_config, (geometry, properties, spanwise, console)) + "\n")
    print(f"  {os.path.relpath(os.path.join(out_dir, 'README.md'))}")


if __name__ == "__main__":
    main()
