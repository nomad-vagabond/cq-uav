"""
Acceptance checks and figures for the v3 two-spar DoE (METHODOLOGY_v3.md, section 2.10).

The fitted SplineCloud models are stood in for by cubic tensor-product interpolants of the
main grid (coupling.GridModels), one per component dataset. The rigidity, mass, deflection
and stresses are always composed from the primary (geometric) models with the materials
applied at reuse; the CAD composite and the CAD weighing only validate them.

Usage (from the repository root), after run_doe_v3.py and datasets_v3.py:

    .venv14/bin/python doe/twospar_doe/analyze_v3.py [--airfoil "NACA 2412"] [--results <folder>]

Writes results/v3/tables/ (acceptance.csv, fit_errors.csv, validation_consoles.csv) and
figures to results/v3/figures/.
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

from coupling import (GridModels, compose_section, compose_section_v3, bending_response_v3, integrate_console,
                      schrenk_aero, part_column, PART_SET, SECTION_RIGIDITY, CONSOLE_V2)
from analyze import setup_style, save, check_integrator, INK, INK_2, ORDINAL_5
from analyze_v2 import error as error_v2, metric_name as metric_name_v2, POSITIVE, V1_EXAMPLE, FLIGHT
from datasets_v2 import load_stage, SECTION_INPUTS, CONSOLE_INPUTS
from datasets_v3 import COMPONENTS, PART_MODELS
from run_doe_v2 import DEFAULT_AIRFOIL, DEFAULT_AIRFOIL_GROUP, default_out_dir, check_airfoil


PARTS = tuple(COMPONENTS)                          ## front, rear, foam
PART_COLUMNS = [part_column(k, n) for k in PARTS for n in PART_SET]
## exponent of c_r per internal column (METHODOLOGY_v3.md 2.3)
EXPONENT = {part_column(k, n): PART_MODELS[n][2] for k in PARTS for n in PART_SET}
EXPONENT.update({"EA_N": 2, "EIx_Nm2": 4, "EIy_Nm2": 4, "EIxy_Nm2": 4, "m_lin_kg_m": 2, "x_na_mm": 1,
                 "y_na_mm": 1, "chord_mm": 1, "x_le_mm": 1})
RELATIVE = ("Q_upper_", "Q_aft_", "b_", "h_")      ## positive magnitudes: relative error


def error(col, pred, true, ref):
    if col.startswith(RELATIVE):
        return np.abs(np.asarray(pred, float) - np.asarray(true, float)) / np.abs(np.asarray(true, float))
    return error_v2(col, pred, true, ref)


def metric_name(col):
    return "relative" if col.startswith(RELATIVE) else metric_name_v2(col)


def is_positive(col):
    return col.startswith(POSITIVE) or col.startswith(RELATIVE)


def materials_of(config):
    mats = config["materials"]
    spar, foam = mats[config["spar_material"]], mats[config["foam_material"]]
    return {"front": (spar["tensile_modulus"], spar["density"]),
            "rear": (spar["tensile_modulus"], spar["density"]),
            "foam": (foam["tensile_modulus"], foam["density"])}


def parts_from(df):
    """Station table -> {part: {part-set name: array}}"""
    return {k: {n: df[part_column(k, n)].values for n in PART_SET} for k in PARTS}


## Stand-in models
def fit_models(main_st):
    models = {k: GridModels(main_st, SECTION_INPUTS, [part_column(k, n) for n in PART_SET]) for k in PARTS}
    planform = GridModels(main_st.drop_duplicates(["eta", "c_r_mm", "TR"]), ["eta", "c_r_mm", "TR"],
                          ["chord_mm", "x_le_mm"])
    return models, planform


def geometry_callable(models, c_r, TR, tf):
    return lambda k, n, e: models[k](part_column(k, n), eta=e, c_r_mm=c_r, TR=TR, tf_rel_root=tf)


def cad_geometry_callable(st):
    st = st.sort_values("eta")
    f = {c: PchipInterpolator(st.eta.values, st[c].values) for c in PART_COLUMNS}
    return lambda k, n, e: f[part_column(k, n)](e)


## Checks
def fit_errors(models, main_st, val_st):
    rows = []
    args = {k: val_st[k].values for k in SECTION_INPUTS}
    for k in PARTS:
        for n in PART_SET:
            col = part_column(k, n)
            e = error(col, models[k](col, **args), val_st[col], val_st)
            small = (np.abs(val_st[col].values) < 0.01 * np.abs(main_st[col]).max()) if is_positive(col) \
                else np.zeros(len(val_st), bool)
            limit = np.where(small, 1e-2, 1e-3)
            rows.append({"component": COMPONENTS[k][0], "model": PART_MODELS[n][0], "column": col,
                         "metric": metric_name(col), "median": np.median(e), "p95": np.percentile(e, 95),
                         "max": e.max(),
                         "worst_at": ", ".join(f"{i}={val_st[i].values[e.argmax()]:.4g}" for i in SECTION_INPUTS),
                         "n_over_limit": int((e > limit).sum()), "n": len(e), "pass": bool((e <= limit).all())})
    return pd.DataFrame(rows)


def composed_vs_validation(models, val_st, materials):
    """Section composed from the fitted primary models vs. the CAD composite at the validation consoles"""
    args = {k: val_st[k].values for k in SECTION_INPUTS}
    parts = {k: {n: models[k](part_column(k, n), **args) for n in PART_SET} for k in PARTS}
    comp = compose_section(parts, materials)
    return max((error(c, comp[c], val_st[c], val_st).max(), c) for c in SECTION_RIGIDITY)


def composed_vs_cad_same_data(main_st, materials):
    comp = compose_section(parts_from(main_st), materials)
    return max((error(c, comp[c], main_st[c], main_st).max(), c) for c in SECTION_RIGIDITY)


def validation_consoles(models, val_cons, val_st, materials, cl, cd):
    """Per validation console: integrated totals and tip deflection, fitted models vs. CAD"""
    rows = []
    for _, c in val_cons.iterrows():
        st = val_st[(val_st.c_r_mm == c.c_r_mm) & (val_st.TR == c.TR) & (val_st.tf_rel_root == c.tf_rel_root)]
        kw = dict(c_r_mm=c.c_r_mm, L_mm=c.L_mm, TR=c.TR, materials=materials, cl=cl, cd=cd, **FLIGHT)
        r_mod = bending_response_v3(geometry=geometry_callable(models, c.c_r_mm, c.TR, c.tf_rel_root), **kw)
        r_cad = bending_response_v3(geometry=cad_geometry_callable(st), **kw)
        rows.append({
            "c_r_mm": c.c_r_mm, "TR": c.TR, "tf_rel_root": c.tf_rel_root,
            "m_per_L_cad": c.m_per_L_kg_m, "m_per_L_models": r_mod["m_per_L_kg_m"],
            "z_cg_over_L_cad": c.z_cg_over_L, "z_cg_over_L_models": r_mod["z_cg_over_L"],
            "x_cg_mm_cad": c.x_cg_mm, "x_cg_mm_models": r_mod["x_cg_mm"],
            "w_tip_mm_cad_stations": 1e3 * r_cad["w_tip"], "w_tip_mm_models": 1e3 * r_mod["w_tip"],
            **{f"max_sigma_{k}_MPa": r_mod["parts"][k]["max_sigma"] / 1e6 for k in PARTS},
            **{f"max_tau_y_{k}_MPa": r_mod["parts"][k]["max_tau_y"] / 1e6 for k in PARTS},
            "shear_split_error": np.abs(sum(r_mod["parts"][k]["V_y"] for k in PARTS) - r_mod["V_y"]).max()
                                 / np.abs(r_mod["V_y"]).max(),
        })
    df = pd.DataFrame(rows)
    df["m_per_L_rel"] = df.m_per_L_models / df.m_per_L_cad - 1
    df["z_cg_over_L_abs"] = df.z_cg_over_L_models - df.z_cg_over_L_cad
    df["x_cg_per_c_r"] = (df.x_cg_mm_models - df.x_cg_mm_cad) / df.c_r_mm
    df["w_tip_rel"] = df.w_tip_mm_models / df.w_tip_mm_cad_stations - 1
    return df


def size_check(main_st, size_st):
    m = size_st.merge(main_st, on=SECTION_INPUTS, suffixes=("", "_main"))
    cols = PART_COLUMNS + list(SECTION_RIGIDITY)
    return max((error(c, m[c], m[f"{c}_main"], m).max(), c) for c in cols), len(m)


def web_rectangle_check(main_st):
    """Q_upper / (Ix b) vs. 1.5 / A for the webs"""
    worst = 0.0
    for k in ("front", "rear"):
        r = main_st[part_column(k, "Q_upper_mm3")] / (main_st[part_column(k, "Ix_mm4")] * main_st[part_column(k, "b_mm")])
        worst = max(worst, float(np.max(np.abs(r * main_st[part_column(k, "A_mm2")] / 1.5 - 1))))
    return worst


def scaling_check(main_st):
    worst = (0.0, "")
    keys = [main_st[k] for k in ("eta", "TR", "tf_rel_root")]
    for col in PART_COLUMNS + list(SECTION_RIGIDITY):
        p = EXPONENT[col]
        norm = main_st[col] / main_st.c_r_mm**p
        ref = norm.groupby(keys).transform("mean") * main_st.c_r_mm**p
        dev = error(col, main_st[col], ref, main_st)
        worst = max(worst, (float(np.nanmax(dev)), col))
    return worst


def zero_lift_angle(config, reynolds=1e6):
    """Zero-lift angle [deg] of the study's airfoil, from its polar in the cquav collection"""
    from types import SimpleNamespace
    from scipy.optimize import brentq
    from run_doe_v2 import load_airfoil
    airfoil = load_airfoil(SimpleNamespace(airfoil_group=config["airfoil_group"], airfoil_name=config["airfoil_name"]))
    return brentq(lambda a: float(airfoil.eval_cl(a, reynolds)), -10.0, 5.0)


def acceptance(results):
    config, main_cons, main_st = load_stage(results, "main")
    _, size_cons, size_st = load_stage(results, "size")
    _, val_cons, val_st = load_stage(results, "validation")
    materials = materials_of(config)
    ## stand-in loads with the airfoil's own zero-lift angle (NACA 4412: -4.4 deg, NACA 2412: -2.2 deg)
    alpha0 = zero_lift_angle(config)
    cl, cd = schrenk_aero(alpha0_deg=alpha0)
    models, planform = fit_models(main_st)

    rows = []

    def add(check, value, criterion, note=""):
        rows.append({"check": check, "value": value, "criterion": criterion,
                     "pass": bool(value <= criterion) if np.isfinite(criterion) else "", "note": note})

    fits = fit_errors(models, main_st, val_st)
    worst = fits.loc[fits["max"].idxmax()]
    add("primary models at the validation consoles: models over their limits", int((~fits["pass"]).sum()), 0,
        f"{int(fits['pass'].sum())}/{len(fits)} models pass; worst {worst.component} {worst.model}: "
        f"{worst['max']:.2e} ({worst.metric}) at {worst.worst_at}; per-model table in fit_errors.csv")
    add("primary models at the validation consoles: largest per-model median error", fits["median"].max(), 1e-3)

    w, c = composed_vs_validation(models, val_st, materials)
    add("section composed from the fitted primary models vs. validation section models (CAD)", w, 1e-3, f"worst {c}")
    w, c = composed_vs_cad_same_data(main_st, materials)
    add("section composed from the raw part data vs. CAD composite (same data)", w, 1e-9, f"worst {c}")

    vc = validation_consoles(models, val_cons, val_st, materials, cl, cd)
    add("integrated m/L vs. CAD weighing (validation consoles)", vc.m_per_L_rel.abs().max(), 1e-3,
        "201-point trapezoid of the composed m'")
    add("integrated z_cg/L vs. CAD weighing", vc.z_cg_over_L_abs.abs().max(), 1e-3, "absolute")
    add("integrated x_cg vs. CAD weighing (per c_r)", vc.x_cg_per_c_r.abs().max(), 1e-3)

    (w, c), n = size_check(main_st, size_st)
    add("size check (L = 500, 2000 mm vs. 1000 mm): section responses", w, 1e-4, f"worst {c}, {n} stations")

    add("tip deflection, fitted primary models vs. CAD stations (validation consoles)", vc.w_tip_rel.abs().max(),
        5e-3, "stand-in Schrenk aerodynamics, V = 25 m/s, alpha = 5 deg, n = 1")
    add("beam integrator vs. closed form (triangular load)", check_integrator(), 1e-4)
    add("shear split: sum of the parts' V_y vs. V_y", vc.shear_split_error.max(), 1e-9)
    add("webs: Q upper / (Ix b) vs. 1.5 / A (rectangle)", web_rectangle_check(main_st), 1e-2,
        "the web top follows the airfoil")

    w, c = scaling_check(main_st)
    add(f"scaling law: Y / c_r^p along the {main_st.c_r_mm.nunique()} c_r levels", w, 1e-3,
        f"worst {c}; CAD tolerances are absolute, so the smallest consoles deviate most")

    e = V1_EXAMPLE
    geometry = geometry_callable(models, e["c_r_mm"], e["TR"], e["tf_rel_root"])

    def summary(r):
        p = r["parts"]
        return (f"w_tip = {1e3*r['w_tip']:.2f} mm; max |sigma|: "
                + ", ".join(f"{k} {p[k]['max_sigma']/1e6:.2f} MPa" for k in PARTS) + "; max |tau_y|: "
                + ", ".join(f"{k} {p[k]['max_tau_y']/1e6:.3f} MPa" for k in PARTS) + f"; mass {r['mass']:.3f} kg")

    if config["airfoil_name"] == DEFAULT_AIRFOIL:
        ## v1's reference used NACA 4412 and the stand-in loads with alpha0 = -4 deg
        cl1, cd1 = schrenk_aero(alpha0_deg=-4.0)
        r = bending_response_v3(e["c_r_mm"], e["L_mm"], e["TR"], geometry, materials, cl1, cd1, **FLIGHT)
        add("v1 coupling example reproduced from the primary models (w_tip)", abs(1e3 * r["w_tip"] / e["w_tip_mm"] - 1),
            5e-3, f"{summary(r)} (v1: w_tip = {e['w_tip_mm']} mm, alpha0 = -4 deg)")
    else:
        r = bending_response_v3(e["c_r_mm"], e["L_mm"], e["TR"], geometry, materials, cl, cd, **FLIGHT)
        add(f"example console (v1 geometry), {config['airfoil_name']}: no reference", np.nan, np.nan,
            f"{summary(r)}; alpha0 = {alpha0:.2f} deg")

    return pd.DataFrame(rows), fits, vc, (main_st, models, materials, cl, cd, config, alpha0)


## Figures
def plot_components(main_st, figures_dir, TR=0.5, tf=0.01):
    levels = sorted(main_st.c_r_mm.unique())
    shown = [levels[round(i)] for i in np.linspace(0, len(levels) - 1, 5)]
    sel = main_st[np.isclose(main_st.TR, TR) & np.isclose(main_st.tf_rel_root, tf)]
    fig, axes = plt.subplots(2, 3, figsize=(11, 6), sharex=True)
    for j, k in enumerate(PARTS):
        for i, (n, label) in enumerate((("A_mm2", "A [mm²]"), ("Ix_mm4", "Ix [mm⁴]"))):
            ax = axes[i, j]
            for color, c_r in zip(ORDINAL_5, shown):
                s = sel[sel.c_r_mm == c_r].sort_values("eta")
                ax.plot(s.eta, s[part_column(k, n)], color=color, marker="o", markersize=3, label=f"cr = {c_r:g} mm")
            ax.set_yscale("log")
            ax.set_ylabel(label)
            if i == 0:
                ax.set_title(COMPONENTS[k][0].replace("_", " "), loc="left")
            else:
                ax.set_xlabel("η = z / L")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(shown), bbox_to_anchor=(0.5, -0.03))
    fig.suptitle(f"Primary models per component (grid stations), TR = {TR:g}, tf/cr = {100*tf:g} %",
                 x=0.01, ha="left", color=INK)
    fig.tight_layout()
    save(fig, figures_dir, "v3_component_models.png")


def plot_fit_errors(fits, figures_dir):
    f = fits.assign(label=fits.component + " · " + fits.model).sort_values("max")
    fig, ax = plt.subplots(figsize=(7, 0.18 * len(f) + 1.2))
    y = np.arange(len(f))
    ax.hlines(y, f["median"], f["max"], color=ORDINAL_5[0], linewidth=2)
    ax.plot(f["median"], y, "o", color=ORDINAL_5[2], markersize=4, label="median")
    ax.plot(f["max"], y, "o", color=ORDINAL_5[4], markersize=4, label="max")
    ax.axvline(1e-3, color=INK_2, linewidth=0.8, linestyle="--")
    ax.text(1e-3, len(f) - 0.3, " 10⁻³", color=INK_2, fontsize=8, va="bottom")
    ax.set_yticks(y, f["label"], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("error on the validation consoles (metric per model, see fit_errors.csv)")
    ax.set_title("Primary models (grid interpolants) vs. validation consoles", loc="left")
    ax.legend(loc="lower right")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, figures_dir, "v3_fit_errors.png")


def plot_example(models, materials, cl, cd, figures_dir, airfoil="", alpha0=None):
    e = V1_EXAMPLE
    r = bending_response_v3(e["c_r_mm"], e["L_mm"], e["TR"],
                            geometry_callable(models, e["c_r_mm"], e["TR"], e["tf_rel_root"]),
                            materials, cl, cd, **FLIGHT)
    colors = dict(zip(PARTS, (ORDINAL_5[4], ORDINAL_5[2], ORDINAL_5[0])))
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.4))
    axes[0].plot(r["eta"], 1e3 * r["w"], color=ORDINAL_5[3])
    axes[0].set_ylabel("flapwise deflection w [mm]")
    for k in PARTS:
        name = COMPONENTS[k][0].replace("_", " ")
        axes[1].plot(r["eta"], np.abs(r["parts"][k]["sigma"]) / 1e6, color=colors[k], label=name)
        axes[2].plot(r["eta"], np.abs(r["parts"][k]["tau_y"]) / 1e6, color=colors[k], label=name)
    axes[1].set_ylabel("max |σ| over the part [MPa]")
    axes[2].set_ylabel("|τ| at the centroidal axis, from V_y [MPa]")
    for ax in (axes[1], axes[2]):
        ax.set_yscale("log")
    axes[1].legend(loc="lower left")
    for ax in axes:
        ax.set_xlabel("η = z / L")
    fig.suptitle(f"{airfoil}, v1 example geometry from the primary models with plywood/XPS: cr = {e['c_r_mm']:.0f} mm, "
                 f"L = {e['L_mm']:.0f} mm, TR = {e['TR']}, tf/cr = {100*e['tf_rel_root']:g} %, V = {e['velocity']:g} m/s, "
                 f"α = {e['alpha_deg']:g}° (STAND-IN Schrenk aerodynamics, α0 = {alpha0:.2f}°)",
                 x=0.01, ha="left", color=INK, fontsize=9)
    fig.tight_layout()
    save(fig, figures_dir, "v3_example_stresses.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=None,
                        help="results folder (default: the run_doe_v3.py folder of --airfoil, e.g. results/v3/)")
    parser.add_argument("--airfoil", default=DEFAULT_AIRFOIL, help="selects the default results folder")
    parser.add_argument("--smoke", action="store_true", help="the smoke results of --airfoil")
    args = parser.parse_args()
    args.results = args.results or default_out_dir("v3", check_airfoil(DEFAULT_AIRFOIL_GROUP, args.airfoil), args.smoke)

    tables_dir = os.path.join(args.results, "tables")
    figures_dir = os.path.join(args.results, "figures")
    os.makedirs(tables_dir, exist_ok=True)
    os.makedirs(figures_dir, exist_ok=True)

    acc, fits, vc, (main_st, models, materials, cl, cd, config, alpha0) = acceptance(args.results)
    acc.to_csv(os.path.join(tables_dir, "acceptance.csv"), index=False)
    fits.to_csv(os.path.join(tables_dir, "fit_errors.csv"), index=False)
    vc.to_csv(os.path.join(tables_dir, "validation_consoles.csv"), index=False)

    pd.set_option("display.width", 250, "display.max_colwidth", 160)
    print(acc.to_string(index=False, formatters={"value": "{:.3g}".format, "criterion": "{:.0e}".format}))
    print()
    print(fits.sort_values("max", ascending=False).head(12).drop(columns=["column"]).to_string(
        index=False, formatters={k: "{:.2e}".format for k in ("median", "p95", "max")}))

    setup_style()
    plot_components(main_st, figures_dir)
    plot_fit_errors(fits, figures_dir)
    plot_example(models, materials, cl, cd, figures_dir, config["airfoil_name"], alpha0)


if __name__ == "__main__":
    main()
