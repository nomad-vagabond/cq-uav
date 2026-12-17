"""
Acceptance checks and figures for the two-spar console DoE (METHODOLOGY.md, sections 4.5 and 10).

Usage (from the repository root), after run_doe.py and datasets.py:

    .venv14/bin/python doe/twospar_doe/analyze.py [--results doe/twospar_doe/results]

Writes results/tables/acceptance.csv and PNG figures to results/figures/. The figures of
the first full-factorial run are kept in results/archive/full_factorial_v1/.
"""

import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from coupling import (SectionModel, Planform, combine_moments, bending_response, solve_cantilever,
                      schrenk_aero, MOMENTS, STANDARD_GRAVITY)


SHAPE_FACTORS = ["tr_over_tf", "x_ch_front", "x_ch_rear"]

## example flight condition for the coupling checks (stand-in aerodynamics)
EXAMPLE = {"S": 0.75, "AR": 8.0, "TR": 0.5, "tf_rel_root": 0.01, "velocity": 25.0, "alpha_deg": 5.0, "load_factor": 1.0}

## Chart chrome and the validated ordinal blue ramp (five ordered levels: light -> dark)
INK = "#191919"
INK_2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
ORDINAL_5 = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96"]
BLUE, BLUE_LIGHT = ORDINAL_5[3], ORDINAL_5[0]


def setup_style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": 9,
        "axes.edgecolor": AXIS, "axes.labelcolor": INK_2, "axes.titlecolor": INK, "axes.titlesize": 9,
        "axes.grid": True, "axes.spines.top": False, "axes.spines.right": False,
        "grid.color": GRID, "grid.linewidth": 0.6,
        "xtick.color": INK_2, "ytick.color": INK_2, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.6,
        "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight", "figure.facecolor": "white",
    })


def save(fig, figures_dir, name):
    path = os.path.join(figures_dir, name)
    fig.savefig(path)
    plt.close(fig)
    print("  ", os.path.relpath(path))


## Data
def load(results_dir):
    def stage(name, *files):
        with open(os.path.join(results_dir, name, "config.json")) as f:
            config = json.load(f)
        frames = []
        for fn in files:
            df = pd.read_csv(os.path.join(results_dir, name, fn))
            if "status" in df:
                if (df.status != "ok").any():
                    print(f"Warning: {(df.status != 'ok').sum()} failed rows in {name}/{fn} are left out")
                df = df[df.status == "ok"]
            frames.append(df)
        return config, frames

    section_config, (sections,) = stage("sections", "sections.csv")
    _, (consoles, stations) = stage("spanwise", "consoles.csv", "stations.csv")
    _, (check_consoles, check_stations) = stage("check", "consoles.csv", "stations.csv")

    return section_config, sections, consoles, stations, check_consoles, check_stations


def first_shape(df, ref):
    """Rows with the first shape-factor level of `ref`"""
    level = ref[SHAPE_FACTORS].iloc[0]
    return df[np.all([np.isclose(df[k], level[k]) for k in SHAPE_FACTORS], axis=0)]


## Acceptance checks (METHODOLOGY.md 4.5)
def check_recombination(sections, config):
    mats = config["materials"]
    spar, foam = mats[config["spar_material"]], mats[config["foam_material"]]
    combined = combine_moments(
        {f"{m}_{k}": sections[f"{m}_{k}"].values for m in MOMENTS for k in ("spars", "foam")},
        spar["tensile_modulus"] / foam["tensile_modulus"], spar["density"] / foam["density"])
    err = {name: np.max(np.abs(combined[name] / sections[name].values - 1))
           for name in ("EIx", "EIy", "EIx_eff", "m_lin", "EA")}
    err["EIxy"] = np.max(np.abs(combined["EIxy"] - sections.EIxy.values) / sections.EIx.values)
    for name in ("x_ch_na", "y_ch_na"):
        err[name] = np.max(np.abs(combined[name] - sections[name].values))
    return max(err.values())


def check_reconstruction(stations, model):
    """CAD stations of tapered consoles vs. the section table at tf_rel"""
    t = stations.tf_rel.values
    rel = {name: np.abs(model(name, t) / stations[name].values - 1) for name in ("EIx", "EIx_eff", "EIy", "m_lin")}
    rel_xy = np.abs(model("EIxy", t) - stations.EIxy.values) / stations.EIx.values
    abs_na = max(np.max(np.abs(model(n, t) - stations[n].values)) for n in ("x_ch_na", "y_ch_na"))
    return max(np.max(r) for r in rel.values()), np.max(rel_xy), abs_na


def check_similarity(check_stations, stations, check_consoles, consoles):
    keys = ["TR", "tf_rel_root", "eta", *SHAPE_FACTORS]
    names = ["EIx", "EIy", "EIx_eff", "m_lin"]
    m = check_stations.merge(stations[keys + names], on=keys, suffixes=("", "_ref"))
    station_err = max(np.max(np.abs(m[n] / m[f"{n}_ref"] - 1)) for n in names)

    ckeys = ["TR", "tf_rel_root", *SHAPE_FACTORS]
    mc = check_consoles.merge(consoles[ckeys + ["m_hat"]], on=ckeys, suffixes=("", "_ref"))
    mass_err = np.max(np.abs(mc.m_hat / mc.m_hat_ref - 1))
    return station_err, mass_err, len(m), len(mc)


def example_kwargs():
    return dict(alpha_deg=EXAMPLE["alpha_deg"], velocity=EXAMPLE["velocity"], load_factor=EXAMPLE["load_factor"])


def check_coupling(consoles, stations, model):
    """Tip deflection on the 21 CAD stations: section-function route vs. direct CAD rigidities"""
    cl, cd = schrenk_aero()
    keys = ["S", "AR", "TR", "tf_rel_root", *SHAPE_FACTORS]
    errs = []
    for _, row in consoles.iterrows():
        st = stations[np.all([np.isclose(stations[k], row[k]) for k in keys], axis=0)].sort_values("eta")
        via_model = bending_response(Planform(row.S, row.AR, row.TR), row.tf_rel_root, model, cl, cd,
                                     eta=st.eta.values, **example_kwargs())
        ## the same aerodynamic loads, with the CAD rigidities and mass per span
        q_y = via_model["q_y"] + EXAMPLE["load_factor"] * STANDARD_GRAVITY * (
            via_model["m_lin_kg_m"] - st.m_lin_kg_m.values)
        direct = solve_cantilever(via_model["z"], q_y, via_model["q_x"],
                                  st.EIx_Nm2.values, st.EIy_Nm2.values, st.EIxy_Nm2.values)
        errs.append(abs(via_model["w_tip"] / direct["w"][-1] - 1))
    return max(errs)


def check_integrator():
    L, q, EI = 1.5, 100.0, 50.0
    z = np.linspace(0, L, 201)
    ## triangular load q (1 - z/L), largest at the root: w_tip = q L^4 / (30 EI)
    res = solve_cantilever(z, q * (1 - z / L), np.zeros_like(z),
                           np.full_like(z, EI), np.full_like(z, 10 * EI), np.zeros_like(z))
    return abs(res["w"][-1] / (q * L**4 / (30 * EI)) - 1)


def check_grid(model):
    """Tip deflection on 21 and 201 points vs. 801 points (section-function route)"""
    cl, cd = schrenk_aero()
    pf = Planform(EXAMPLE["S"], EXAMPLE["AR"], EXAMPLE["TR"])
    w = {n: bending_response(pf, EXAMPLE["tf_rel_root"], model, cl, cd, n_eta=n, **example_kwargs())["w_tip"]
         for n in (21, 201, 801)}
    return abs(w[21] / w[801] - 1), abs(w[201] / w[801] - 1)


def acceptance(section_config, sections, consoles, stations, check_consoles, check_stations, model):
    rows = []

    def add(check, value, criterion, note=""):
        rows.append({"check": check, "value": value, "criterion": criterion,
                     "pass": bool(value <= criterion) if np.isfinite(criterion) else "", "note": note})

    add("normalised composite properties recombined from geometric moments vs. CompositeSection",
        check_recombination(sections, section_config), 1e-9)

    rel, rel_xy, abs_na = check_reconstruction(stations, model)
    add("spanwise CAD vs. section table: EIx, EIx_eff, EIy, m_lin (relative)", rel, 1e-3)
    add("spanwise CAD vs. section table: EIxy (relative to EIx)", rel_xy, 1e-3)
    add("spanwise CAD vs. section table: x_ch_na, y_ch_na (absolute)", abs_na, 1e-3)

    st_err, m_err, n_st, n_c = check_similarity(check_stations, stations, check_consoles, consoles)
    add(f"similarity in S, AR: normalised section properties ({n_st} stations)", st_err, 1e-4)
    add(f"similarity in S, AR: m_hat ({n_c} consoles)", m_err, 1e-4)

    mass = pd.concat([consoles, check_consoles]).mass_integral_rel_diff.abs().max()
    add("integral of m' (21 stations) vs. CAD console mass", mass, 1e-3)

    add(f"coupled tip deflection, section table vs. direct CAD ({len(consoles)} consoles)",
        check_coupling(consoles, stations, model), 5e-3,
        note=f"stand-in Schrenk aerodynamics, alpha = {EXAMPLE['alpha_deg']} deg, V = {EXAMPLE['velocity']} m/s")
    add("beam integrator vs. closed form q L^4 / (30 EI), triangular load, 201 points", check_integrator(), 1e-4)

    e21, e201 = check_grid(model)
    add("tip deflection discretisation, 21 points vs. 801", e21, np.inf, "information")
    add("tip deflection discretisation, 201 points vs. 801", e201, 1e-3)

    add("product-term weight EIxy^2 / (EIx EIy), max over tf_rel",
        np.max(sections.EIxy**2 / (sections.EIx * sections.EIy)), 1e-2)

    return pd.DataFrame(rows)


## Figures
def plot_section_properties(sections, model, figures_dir):
    t = sections.tf_rel.values
    tt = np.linspace(t.min(), t.max(), 400)
    fig, axs = plt.subplots(1, 4, figsize=(11.5, 2.8))

    panels = [
        (axs[0], [("EIx", "EI_x (flapwise)", BLUE), ("EIy", "EI_y (chordwise)", BLUE_LIGHT)], "EI / (E_foam c⁴)", True),
        (axs[1], [("m_lin", "m′", BLUE)], "m′ / (ρ_foam c²)", False),
        (axs[2], [("x_ch_na", "x_ch,na", BLUE)], "neutral axis x_ch,na", False),
    ]
    for ax, series, ylabel, logy in panels:
        for name, label, color in series:
            ax.plot(100 * tt, model(name, tt), color=color, label=label, lw=1.4)
            ax.plot(100 * t, sections[name], "o", ms=2.5, color=color)
        if logy:
            ax.set_yscale("log")
        if len(series) > 1:
            ax.legend(loc="lower right")
        ax.set_ylabel(ylabel)

    ax = axs[3]
    ax.plot(100 * t, 100 * sections.spar_EI_share, color=BLUE, label="of EI_x")
    ax.plot(100 * t, 100 * sections.spar_mass_share, color=BLUE_LIGHT, label="of m′")
    ax.legend(loc="lower right")
    ax.set_ylabel("spar share [%]")
    ax.set_ylim(0, 100)

    for ax in axs:
        ax.set_xlabel("t_f / c (local chord) [%]")
    fig.suptitle("Normalised section properties vs. the local relative spar thickness (dots: CAD sections, lines: PCHIP)",
                 color=INK, fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    save(fig, figures_dir, "section_properties.png")


def plot_spanwise_reconstruction(stations, model, figures_dir):
    tf_rel_root = 0.01
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.1))

    ax = axs[0]
    eta = np.linspace(0, 1, 200)
    for k, TR in enumerate([0.2, 0.4, 0.6, 0.8, 1.0]):
        st = stations[np.isclose(stations.TR, TR) & np.isclose(stations.tf_rel_root, tf_rel_root)].sort_values("eta")
        c_rel = 1 - (1 - TR) * eta
        ax.plot(eta, c_rel**4 * model("EIx", tf_rel_root / c_rel), color=ORDINAL_5[k], lw=1.4, label=f"TR = {TR:g}")
        ax.plot(st.eta, st.c_rel**4 * st.EIx, "o", ms=2.5, color=ORDINAL_5[k])
    ax.set_yscale("log")
    ax.set_xlabel("η")
    ax.set_ylabel("EI_x / (E_foam c_r⁴)")
    ax.set_title(f"t_f / c_r = {100*tf_rel_root:g} %: CAD stations (dots) vs. (c/c_r)⁴ · section table (lines)", loc="left")
    ax.legend(ncol=2, loc="lower left")

    ax = axs[1]
    err = np.abs(model("EIx", stations.tf_rel.values) / stations.EIx.values - 1)
    ax.plot(stations.eta, err, "o", ms=2, color=BLUE, alpha=0.5)
    ax.set_yscale("log")
    ax.set_xlabel("η")
    ax.set_ylabel("|relative error| of EI_x")
    ax.set_title(f"All {len(stations)} stations: max {err.max():.1e}", loc="left")

    fig.tight_layout()
    save(fig, figures_dir, "spanwise_reconstruction.png")


def plot_coupling_example(model, figures_dir):
    cl, cd = schrenk_aero()
    e = EXAMPLE
    r = bending_response(Planform(e["S"], e["AR"], e["TR"]), e["tf_rel_root"], model, cl, cd, **example_kwargs())

    fig, axs = plt.subplots(1, 4, figsize=(11.5, 2.8))
    axs[0].plot(r["eta"], r["q_y"], color=BLUE)
    axs[0].set_ylabel("net normal load q_y [N/m]")
    axs[1].plot(r["eta"], r["M_x"], color=BLUE)
    axs[1].set_ylabel("flapwise moment M_x [N·m]")
    axs[2].plot(r["eta"], 1e3 * r["w"], color=BLUE)
    axs[2].set_ylabel("deflection w [mm]")
    axs[2].text(0.02, 0.95, f"tip: {1e3*r['w_tip']:.1f} mm = {100*r['w_tip_rel']:.2f} % of L",
                transform=axs[2].transAxes, ha="left", va="top", color=INK_2, fontsize=8)
    axs[3].plot(r["eta"], 1e-6 * np.abs(r["sigma_front"]), color=BLUE, label="front spar")
    axs[3].plot(r["eta"], 1e-6 * np.abs(r["sigma_rear"]), color=BLUE_LIGHT, label="rear spar")
    axs[3].set_ylabel("max |spar stress| [MPa]")
    axs[3].legend()
    for ax in axs:
        ax.set_xlabel("η")
    fig.suptitle(
        f"Coupling example with STAND-IN Schrenk aerodynamics: S = {e['S']} m², AR = {e['AR']:g}, TR = {e['TR']}, "
        f"t_f / c_r = {100*e['tf_rel_root']:g} %, V∞ = {e['velocity']:g} m/s, α = {e['alpha_deg']:g}°, n = {e['load_factor']:g}"
        f"  (per console: lift {r['lift']:.1f} N, mass {r['mass']:.3f} kg)",
        color=INK, fontsize=9, x=0.01, ha="left")
    fig.tight_layout()
    save(fig, figures_dir, "coupling_example.png")
    return r


def plot_console_properties(datasets_dir, figures_dir):
    path = os.path.join(datasets_dir, "console_properties.csv")
    if not os.path.exists(path):
        print("   (console_properties.csv missing: run datasets.py first)")
        return
    df = pd.read_csv(path)
    fig, axs = plt.subplots(1, 2, figsize=(8.5, 2.9))
    for k, TR in enumerate([0.2, 0.4, 0.6, 0.8, 1.0]):
        d = df[np.isclose(df.TR, TR)].sort_values("tf_rel_root")
        axs[0].plot(100 * d.tf_rel_root, d.m_hat, "o-", ms=3, color=ORDINAL_5[k], label=f"TR = {TR:g}")
        axs[1].plot(100 * d.tf_rel_root, d.K_g, "o-", ms=3, color=ORDINAL_5[k], label=f"TR = {TR:g}")
    axs[0].set_ylabel("m̂ = mass / (ρ_foam c_r² L)")
    axs[1].set_ylabel("K_g (weight tip-deflection coefficient)")
    axs[1].set_yscale("log")
    axs[0].legend(ncol=2)
    for ax in axs:
        ax.set_xlabel("t_f / c_r [%]")
    fig.tight_layout()
    save(fig, figures_dir, "console_properties.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=os.path.join(HERE, "results"))
    args = parser.parse_args()

    section_config, sections, consoles, stations, check_consoles, check_stations = load(args.results)
    sections = first_shape(sections, sections)
    consoles, stations = first_shape(consoles, sections), first_shape(stations, sections)
    model = SectionModel.from_table(sections, section_config)

    tables_dir = os.path.join(args.results, "tables")
    figures_dir = os.path.join(args.results, "figures")
    for d in (tables_dir, figures_dir):
        os.makedirs(d, exist_ok=True)
        for old in glob.glob(os.path.join(d, "*.png")) + glob.glob(os.path.join(d, "*.csv")):
            os.remove(old)

    table = acceptance(section_config, sections, consoles, stations, check_consoles, check_stations, model)
    table.to_csv(os.path.join(tables_dir, "acceptance.csv"), index=False)
    with pd.option_context("display.max_colwidth", 90, "display.width", 200):
        print(table[["check", "value", "criterion", "pass"]].to_string(index=False, float_format="%.2e"))

    setup_style()
    print("Figures:")
    plot_section_properties(sections, model, figures_dir)
    plot_spanwise_reconstruction(stations, model, figures_dir)
    r = plot_coupling_example(model, figures_dir)
    plot_console_properties(os.path.join(args.results, "datasets"), figures_dir)
    print(f"Coupling example: w_tip = {1e3*r['w_tip']:.2f} mm ({100*r['w_tip_rel']:.3f} % L), "
          f"max spar stress {1e-6*r['max_spar_stress']:.2f} MPa ({r['max_stress_part']} spar, "
          f"eta = {r['max_stress_eta']:.2f}), lift {r['lift']:.1f} N, mass {r['mass']:.3f} kg, "
          f"Pi_q = {r['Pi_q']:.3e}, Pi_g = {r['Pi_g']:.3e}")


if __name__ == "__main__":
    main()
