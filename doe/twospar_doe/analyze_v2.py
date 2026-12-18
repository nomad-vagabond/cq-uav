"""
Acceptance checks and figures for the v2 two-spar DoE (METHODOLOGY_v2.md, sections 2.7 and 3.3).

The fitted SplineCloud models are stood in for by cubic tensor-product interpolants of the
main grid (coupling.GridModels). The checks therefore test whether the grid resolves every
model; rerun the validation part with the SplineCloud fits once they exist.

Usage (from the repository root), after run_doe_v2.py and datasets_v2.py:

    .venv14/bin/python doe/twospar_doe/analyze_v2.py [--results doe/twospar_doe/results/v2]

Writes results/v2/tables/acceptance.csv, fit_errors.csv and figures to results/v2/figures/.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from coupling import (GridModels, compose_section, twospar_section_v2, bending_response_v2, schrenk_aero,
                      PART_GEOMETRY, SECTION_RIGIDITY, CONSOLE_V2, TWOSPAR_PARTS)
from analyze import setup_style, save, check_integrator, INK, INK_2, ORDINAL_5, BLUE
from datasets_v2 import (load_stage, SECTION_INPUTS, CONSOLE_INPUTS, GEOMETRY_COLUMNS, DESCRIPTIONS)


## v1 coupling example (METHODOLOGY.md section 10): S = 0.75 m^2, AR = 8, TR = 0.5 -> c_r, L
V1_EXAMPLE = {"c_r_mm": 2 * np.sqrt(0.75 / 8) / 1.5 * 1e3, "L_mm": np.sqrt(8 * 0.75) / 2 * 1e3, "TR": 0.5,
              "tf_rel_root": 0.01, "velocity": 25.0, "alpha_deg": 5.0, "load_factor": 1.0,
              "w_tip_mm": 79.44}
FLIGHT = {k: V1_EXAMPLE[k] for k in ("velocity", "alpha_deg", "load_factor")}

SECTION_COLUMNS = GEOMETRY_COLUMNS + list(SECTION_RIGIDITY)
POSITIVE = ("A_", "Ix_", "Iy_", "EA_", "EIx_", "EIy_", "m_lin", "m_per_L", "struct_mass")


## Error metrics: relative for positive magnitudes, per chord for positions,
## per sqrt(Ix Iy) for product moments, absolute for z_cg / L
def error(col, pred, true, ref):
    """ref: DataFrame with the true rows (for chord, Ix, Iy of the same part, c_r)"""
    pred, true = np.asarray(pred, float), np.asarray(true, float)
    if col.startswith("Ixy_"):
        k = col.split("_")[1]
        scale = np.sqrt(ref[f"Ix_{k}_mm4"].values * ref[f"Iy_{k}_mm4"].values)
    elif col == "EIxy_Nm2":
        scale = np.sqrt(ref["EIx_Nm2"].values * ref["EIy_Nm2"].values)
    elif col.startswith(POSITIVE):
        scale = np.abs(true)
    elif col == "x_cg_mm":
        scale = ref["c_r_mm"].values
    elif col == "z_cg_over_L":
        scale = np.ones_like(true)
    elif col.endswith("_mm"):
        scale = ref["chord_mm"].values if "chord_mm" in ref else ref["c_r_mm"].values
    else:
        scale = np.abs(true)
    return np.abs(pred - true) / scale


def metric_name(col):
    if col.startswith("Ixy_"):
        return "abs / sqrt(Ix Iy)"
    if col == "EIxy_Nm2":
        return "abs / sqrt(EIx EIy)"
    if col.startswith(POSITIVE):
        return "relative"
    if col == "z_cg_over_L":
        return "absolute"
    if col == "x_cg_mm":
        return "abs / c_r"
    return "abs / chord"


## Checks
def fit_errors(main_st, main_cons, val_st, val_cons):
    """Grid interpolants of the main grid vs. the validation consoles, per model"""
    rows = []
    section = GridModels(main_st, SECTION_INPUTS, SECTION_COLUMNS)
    console = GridModels(main_cons, CONSOLE_INPUTS, CONSOLE_V2)
    for models, cols, inputs, val, main in ((section, SECTION_COLUMNS, SECTION_INPUTS, val_st, main_st),
                                            (console, CONSOLE_V2, CONSOLE_INPUTS, val_cons, main_cons)):
        args = {k: val[k].values for k in inputs}
        for col in cols:
            e = error(col, models(col, **args), val[col], val)
            small = (np.abs(val[col].values) < 0.01 * np.abs(main[col]).max()) if col.startswith(POSITIVE) \
                else np.zeros(len(val), bool)
            limit = np.where(small, 1e-2, 1e-3)
            rows.append({"model": col, "dataset": "section" if models is section else "console",
                         "metric": metric_name(col), "median": np.median(e),
                         "p95": np.percentile(e, 95), "max": e.max(),
                         "worst_at": ", ".join(f"{k}={val[k].values[e.argmax()]:.4g}" for k in inputs),
                         "n_over_limit": int((e > limit).sum()), "n": len(e),
                         "pass": bool((e <= limit).all())})

    return pd.DataFrame(rows), section, console


def size_check(main_st, size_st, main_cons, size_cons):
    keys = SECTION_INPUTS
    m = size_st.merge(main_st, on=keys, suffixes=("", "_main"))
    worst_section = max((error(c, m[c], m[f"{c}_main"], m).max(), c) for c in SECTION_COLUMNS)
    mc = size_cons.merge(main_cons, on=CONSOLE_INPUTS, suffixes=("", "_main"))
    worst_console = max((error(c, mc[c], mc[f"{c}_main"], mc).max(), c) for c in CONSOLE_V2)
    return worst_section, worst_console, len(m), len(mc)


def composition_check(stations, materials):
    parts = {k: {q.format(k=k).replace(f"_{k}", ""): stations[q.format(k=k)].values for q in PART_GEOMETRY[:6]}
             for k in TWOSPAR_PARTS}
    comp = compose_section(parts, materials)
    return max((error(c, comp[c], stations[c], stations).max(), c) for c in SECTION_RIGIDITY)


def scaling_check(main_st):
    """Y / c_r^p constant along the c_r levels at equal (eta, TR, tf_rel_root) (METHODOLOGY_v2.md 3.3)"""
    worst = (0.0, "")
    group_keys = ["eta", "TR", "tf_rel_root"]
    for col in SECTION_COLUMNS:
        p = DESCRIPTIONS[col][1]
        norm = main_st[col] / main_st.c_r_mm**p
        ref = norm.groupby([main_st[k] for k in group_keys]).transform("mean")
        if col.startswith(("Ixy_",)) or col == "EIxy_Nm2" or not col.startswith(POSITIVE):
            ## signed quantities: deviation per the scale of error()
            dev = error(col, norm * main_st.c_r_mm**p, ref * main_st.c_r_mm**p, main_st)
        else:
            dev = np.abs(norm / ref - 1)
        worst = max(worst, (float(np.max(dev)), col))
    return worst


def cad_section(stations, eta_grid, materials):
    """Section callable from the CAD stations of one console (PCHIP in eta)"""
    st = stations.sort_values("eta")
    f = {c: PchipInterpolator(st.eta.values, st[c].values) for c in SECTION_COLUMNS + ["chord_mm"]}
    c_r, TR, tf = st.c_r_mm.iloc[0], st.TR.iloc[0], st.tf_rel_root.iloc[0]
    return twospar_section_v2(c_r, TR, tf, rigidity=lambda n, e: f[n](e), geometry=lambda n, e: f[n](e),
                              materials=materials)


def model_section(section_models, c_r, TR, tf, materials, route="rigidity"):
    look = lambda n, e: section_models(n, eta=e, c_r_mm=c_r, TR=TR, tf_rel_root=tf)
    if route == "rigidity":
        return twospar_section_v2(c_r, TR, tf, rigidity=look, geometry=look, materials=materials)
    return twospar_section_v2(c_r, TR, tf, geometry=look, materials=materials)


def deflection_check(section_models, val_cons, val_st, materials, cl, cd):
    rows = []
    for _, c in val_cons.iterrows():
        st = val_st[(val_st.c_r_mm == c.c_r_mm) & (val_st.TR == c.TR) & (val_st.tf_rel_root == c.tf_rel_root)]
        kw = dict(c_r_mm=c.c_r_mm, L_mm=c.L_mm, TR=c.TR, cl=cl, cd=cd, **FLIGHT)
        w_cad = bending_response_v2(section=cad_section(st, None, materials), **kw)["w_tip"]
        w_rig = bending_response_v2(section=model_section(section_models, c.c_r_mm, c.TR, c.tf_rel_root,
                                                          materials), **kw)["w_tip"]
        w_geo = bending_response_v2(section=model_section(section_models, c.c_r_mm, c.TR, c.tf_rel_root,
                                                          materials, route="geometry"), **kw)["w_tip"]
        rows.append({"c_r_mm": c.c_r_mm, "TR": c.TR, "tf_rel_root": c.tf_rel_root, "w_tip_cad_mm": 1e3 * w_cad,
                     "w_tip_rigidity_mm": 1e3 * w_rig, "w_tip_geometry_mm": 1e3 * w_geo,
                     "rel_rigidity": w_rig / w_cad - 1, "rel_geometry": w_geo / w_cad - 1})
    return pd.DataFrame(rows)


def acceptance(results):
    config, main_cons, main_st = load_stage(results, "main")
    _, size_cons, size_st = load_stage(results, "size")
    _, val_cons, val_st = load_stage(results, "validation")
    mats = config["materials"]
    spar, foam = mats[config["spar_material"]], mats[config["foam_material"]]
    materials = {"front": (spar["tensile_modulus"], spar["density"]),
                 "rear": (spar["tensile_modulus"], spar["density"]),
                 "foam": (foam["tensile_modulus"], foam["density"])}
    cl, cd = schrenk_aero()

    rows = []

    def add(check, value, criterion, note=""):
        rows.append({"check": check, "value": value, "criterion": criterion,
                     "pass": bool(value <= criterion) if np.isfinite(criterion) else "", "note": note})

    fits, section_models, console_models = fit_errors(main_st, main_cons, val_st, val_cons)
    worst = fits.loc[fits["max"].idxmax()]
    add("grid models vs. validation consoles: models passing", int((~fits["pass"]).sum()), 0,
        f"{int(fits['pass'].sum())}/{len(fits)} models pass; worst {worst.model}: {worst['max']:.2e} "
        f"({worst.metric}) at {worst.worst_at}; per-model table in fit_errors.csv")
    for ds in ("section", "console"):
        f = fits[fits.dataset == ds]
        add(f"grid models vs. validation consoles: median error, {ds} models", f["median"].max(), 1e-3,
            "largest per-model median")

    (ws, cs), (wc, cc), n_s, n_c = size_check(main_st, size_st, main_cons, size_cons)
    add("size check (L = 500, 2000 mm vs. 1000 mm): section responses", ws, 1e-4, f"worst {cs}, {n_s} stations")
    add("size check: console per-metre responses", wc, 1e-4, f"worst {cc}, {n_c} consoles")

    wcomp, ccomp = composition_check(main_st, materials)
    add("composition 2.4 from part geometry vs. CAD composite", wcomp, 1e-9, f"worst {ccomp}")

    add("integral of m' dz vs. CAD console mass (main grid)", main_cons.mass_integral_rel_diff.abs().max(), 1e-3)

    defl = deflection_check(section_models, val_cons, val_st, materials, cl, cd)
    add("tip deflection, rigidity models vs. CAD stations (validation consoles)",
        defl.rel_rigidity.abs().max(), 5e-3, "stand-in Schrenk aerodynamics, V = 25 m/s, alpha = 5 deg, n = 1")
    add("tip deflection, part-geometry models + composition vs. CAD stations",
        defl.rel_geometry.abs().max(), 5e-3)

    add("beam integrator vs. closed form (triangular load)", check_integrator(), 1e-4)

    wsc, csc = scaling_check(main_st)
    add(f"scaling law: Y / c_r^p along the {main_st.c_r_mm.nunique()} c_r levels", wsc, 1e-3,
        f"worst {csc}; CAD tolerances are absolute, so the smallest consoles deviate most")

    e = V1_EXAMPLE
    r = bending_response_v2(e["c_r_mm"], e["L_mm"], e["TR"],
                            model_section(section_models, e["c_r_mm"], e["TR"], e["tf_rel_root"], materials),
                            cl, cd, **FLIGHT)
    add("v1 coupling example reproduced by the v2 models (w_tip)", abs(1e3 * r["w_tip"] / e["w_tip_mm"] - 1), 5e-3,
        f"w_tip = {1e3*r['w_tip']:.2f} mm vs. {e['w_tip_mm']} mm (v1); "
        f"max spar stress {r['max_spar_stress']/1e6:.2f} MPa ({r['max_stress_part']}, eta = {r['max_stress_eta']:.2f}); "
        f"mass {r['mass']:.3f} kg")

    return pd.DataFrame(rows), fits, defl, (config, main_st, main_cons, section_models, materials, cl, cd)


## Figures
def plot_spanwise(main_st, figures_dir, TR=0.5, tf=0.01):
    levels = sorted(main_st.c_r_mm.unique())
    shown = [levels[round(i)] for i in np.linspace(0, len(levels) - 1, 5)]
    sel = main_st[np.isclose(main_st.TR, TR) & np.isclose(main_st.tf_rel_root, tf)]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4))
    panels = (("EIx_Nm2", "EI_x [N·m²]", True, 0), ("m_lin_kg_m", "m' [kg/m]", True, 0),
              ("EIx_Nm2", "EI_x / c_r⁴ [N/m²]", False, 4))
    for ax, (col, label, log, p) in zip(axes, panels):
        for color, c_r in zip(ORDINAL_5, shown):
            s = sel[sel.c_r_mm == c_r].sort_values("eta")
            y = s[col] / (s.c_r_mm * 1e-3)**p
            ax.plot(s.eta, y, color=color, label=f"c_r = {c_r:g} mm")
        ax.set_yscale("log" if log else "linear")
        ax.set_xlabel("η = z / L")
        ax.set_ylabel(label)
    axes[0].set_title("Flapwise rigidity (model EIx_Nm2)", loc="left")
    axes[1].set_title("Mass per unit span (model m_lin_kg_m)", loc="left")
    axes[2].set_title("Same rigidity divided by c_r⁴: the levels collapse", loc="left")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(shown), bbox_to_anchor=(0.5, -0.06))
    fig.suptitle(f"Two-spar console, TR = {TR:g}, t_f / c_r = {100*tf:g} %", x=0.01, ha="left", color=INK)
    fig.tight_layout()
    save(fig, figures_dir, "v2_spanwise_models.png")


def plot_fit_errors(fits, figures_dir):
    f = fits.sort_values("max")
    fig, ax = plt.subplots(figsize=(7, 0.2 * len(f) + 1.2))
    y = np.arange(len(f))
    ax.hlines(y, f["median"], f["max"], color=ORDINAL_5[0], linewidth=2)
    ax.plot(f["median"], y, "o", color=ORDINAL_5[2], markersize=4, label="median")
    ax.plot(f["max"], y, "o", color=ORDINAL_5[4], markersize=4, label="max")
    ax.axvline(1e-3, color=INK_2, linewidth=0.8, linestyle="--")
    ax.text(1e-3, len(f) - 0.3, " 10⁻³", color=INK_2, fontsize=8, va="bottom")
    ax.set_yticks(y, f["model"], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("error on the validation consoles (metric per model, see fit_errors.csv)")
    ax.set_title("Cubic grid interpolants of the main grid vs. 20 validation consoles", loc="left")
    ax.legend(loc="lower right")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, figures_dir, "v2_fit_errors.png")


def plot_deflection(section_models, materials, cl, cd, figures_dir):
    e = V1_EXAMPLE
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
    for color, tf in zip((ORDINAL_5[1], ORDINAL_5[3]), (0.005, 0.01)):
        r = bending_response_v2(e["c_r_mm"], e["L_mm"], e["TR"],
                                model_section(section_models, e["c_r_mm"], e["TR"], tf, materials), cl, cd, **FLIGHT)
        axes[0].plot(r["eta"], 1e3 * r["w"], color=color, label=f"t_f / c_r = {100*tf:g} %")
        axes[1].plot(r["eta"], r["M_x"], color=color)
    axes[0].set_ylabel("flapwise deflection w [mm]")
    axes[1].set_ylabel("bending moment M_x [N·m]")
    for ax in axes:
        ax.set_xlabel("η = z / L")
    axes[0].legend(loc="upper left")
    fig.suptitle(f"v1 example via the v2 models: c_r = {e['c_r_mm']:.0f} mm, L = {e['L_mm']:.0f} mm, "
                 f"TR = {e['TR']}, V = {e['velocity']:g} m/s, α = {e['alpha_deg']:g}° (STAND-IN Schrenk aerodynamics)",
                 x=0.01, ha="left", color=INK, fontsize=9)
    fig.tight_layout()
    save(fig, figures_dir, "v2_deflection_example.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=os.path.join(HERE, "results", "v2"))
    args = parser.parse_args()

    tables_dir = os.path.join(args.results, "tables")
    figures_dir = os.path.join(args.results, "figures")
    os.makedirs(tables_dir, exist_ok=True)
    os.makedirs(figures_dir, exist_ok=True)

    acc, fits, defl, (config, main_st, main_cons, section_models, materials, cl, cd) = acceptance(args.results)
    acc.to_csv(os.path.join(tables_dir, "acceptance.csv"), index=False)
    fits.to_csv(os.path.join(tables_dir, "fit_errors.csv"), index=False)
    defl.to_csv(os.path.join(tables_dir, "deflection_check.csv"), index=False)

    pd.set_option("display.width", 250, "display.max_colwidth", 140)
    print(acc.to_string(index=False, formatters={"value": "{:.3g}".format, "criterion": "{:.0e}".format}))
    print()
    print(fits.sort_values("max", ascending=False).head(12).to_string(
        index=False, formatters={k: "{:.2e}".format for k in ("median", "p95", "max")}))

    setup_style()
    plot_spanwise(main_st, figures_dir)
    plot_fit_errors(fits, figures_dir)
    plot_deflection(section_models, materials, cl, cd, figures_dir)


if __name__ == "__main__":
    main()
