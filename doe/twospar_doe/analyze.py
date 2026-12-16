"""
Figures and tables from the two-spar console DOE results (see PLAN.md, run_doe.py).

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/analyze.py [--results doe/twospar_doe/results]

Writes PNG figures to <results>/figures/ and CSV tables to <results>/tables/.

Two invariances shape the figures (checked in invariance_check.png and collapse.png):

- In root-chord units the section at eta depends only on TR and tau: S scales the whole
  console, and AR only stretches the span (L / c_r = AR (1 + TR) / 4).
- Every section is the root airfoil scaled by its local chord c, with spars of thickness t,
  so EI_x = E_foam c^4 F(t/c) and m' = rho_foam c^2 G(t/c): the whole data set collapses
  onto functions of the local relative spar thickness tau_loc = t_front / c.

The dimensionless span-wise figures therefore use one reference console (S = 0.75 m^2,
AR = 8); the dimensional ones show S and AR explicitly.
"""

import argparse
import json
import os

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


HERE = os.path.dirname(os.path.abspath(__file__))
REFERENCE_AREA = 0.75
REFERENCE_AR = 8

## Chart chrome and the validated ordinal blue ramp (five ordered levels: light -> dark)
INK = "#191919"
INK_2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
ORDINAL_5 = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96"]
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "blue_seq", ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])

LABELS = {
    "S": "wing area S [m²]",
    "TR": "taper ratio TR",
    "AR": "aspect ratio AR",
    "tau": "front spar thickness τ = t / c_r",
}


def level_label(factor, value):
    if factor == "tau":
        return f"τ = {100*value:g} %"
    if factor == "S":
        return f"S = {value:g} m²"
    return f"{factor} = {value:g}"


def setup_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK_2,
        "axes.titlecolor": INK,
        "axes.titlesize": 9,
        "axes.grid": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "lines.linewidth": 1.6,
        "figure.dpi": 150,
        "savefig.dpi": 150,
        "savefig.bbox": "tight",
        "figure.facecolor": "white",
    })


FOAM_E = FOAM_RHO = None  ## set from the results' config.json


def load(results_dir):
    global FOAM_E, FOAM_RHO
    with open(os.path.join(results_dir, "config.json")) as f:
        config = json.load(f)
    foam = config["materials"][config["foam_material"]]
    FOAM_E, FOAM_RHO = foam["tensile_modulus"], foam["density"]

    summary = pd.read_csv(os.path.join(results_dir, "summary.csv"))
    curves = pd.read_csv(os.path.join(results_dir, "ei_curves.csv"))
    failed = summary[summary.status != "ok"]
    if len(failed):
        print(f"Warning: {len(failed)} failed configurations are left out")
    summary = summary[summary.status == "ok"].copy()

    return summary, curves


def levels(df, factor):
    return sorted(df[factor].unique())


def save(fig, figures_dir, name):
    path = os.path.join(figures_dir, name)
    fig.savefig(path)
    plt.close(fig)
    print("  ", os.path.relpath(path))


## Figures
def reference(df):
    return df[np.isclose(df.S, REFERENCE_AREA) & np.isclose(df.AR, REFERENCE_AR)]


def plot_curve_families(curves, figures_dir, y, ylabel, line_factor, col_factor, name, title, logy=True):
    """One panel per level of col_factor, one line per level of line_factor (reference console)"""
    ref = reference(curves)
    cols, lines = levels(ref, col_factor), levels(ref, line_factor)

    fig, axs = plt.subplots(1, len(cols), figsize=(2.3*len(cols), 2.6), sharey=True, squeeze=False)
    for c, cv in enumerate(cols):
        ax = axs[0, c]
        sub = ref[np.isclose(ref[col_factor], cv)]
        for k, lv in enumerate(lines):
            d = sub[np.isclose(sub[line_factor], lv)].sort_values("eta")
            ax.plot(d.eta, d[y], color=ORDINAL_5[k], label=level_label(line_factor, lv))
        if logy:
            ax.set_yscale("log")
        ax.set_title(level_label(col_factor, cv))
        ax.set_xlabel("η = z / L")
        if c == 0:
            ax.set_ylabel(ylabel)

    handles, labels = axs[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=len(lines), bbox_to_anchor=(0.5, 1.06))
    fig.suptitle(title + " (the same for every S and AR)", y=1.14, color=INK, fontsize=10)
    fig.tight_layout()
    save(fig, figures_dir, name)


def add_local_thickness(curves, summary):
    """Local relative spar thickness and the section functions F, G (module docstring)"""
    ok = summary[["S", "TR", "AR", "tau", "t_front_mm"]]
    c = curves.merge(ok, on=["S", "TR", "AR", "tau"])
    chord = c.chord_mm * 1e-3
    c["tau_loc"] = c.t_front_mm / c.chord_mm
    c["F_EI_x"] = c.EI_x_Nm2 / (FOAM_E * chord**4)
    c["F_EI_y"] = c.EI_y_Nm2 / (FOAM_E * chord**4)
    c["G_m_lin"] = c.m_lin_kg_m / (FOAM_RHO * chord**2)

    return c


def plot_collapse(curves, figures_dir, tables_dir):
    """All 10 500 stations against the local relative spar thickness"""
    ## reference family: TR = 0.2 covers tau_loc densely from 0.25 % to 10 %
    master = curves[np.isclose(curves.TR, 0.2) & np.isclose(curves.S, REFERENCE_AREA)
                    & np.isclose(curves.AR, REFERENCE_AR)].sort_values("tau_loc")
    master = master.drop_duplicates("tau_loc")
    x_ref = np.log(master.tau_loc.values)

    specs = [
        ("F_EI_x", "EI_x / (E_foam c⁴)", True),
        ("G_m_lin", "m′ / (ρ_foam c²)", True),
        ("spar_EI_share", "spar share of EI_x", False),
    ]
    fig, axs = plt.subplots(1, len(specs), figsize=(11, 3.4))
    for ax, (col, label, log) in zip(axs, specs):
        ref_vals = np.interp(np.log(curves.tau_loc), x_ref, np.log(master[col].values))
        dev = np.abs(curves[col] / np.exp(ref_vals) - 1).max()
        for k, tr in enumerate(levels(curves, "TR")):
            d = curves[np.isclose(curves.TR, tr)]
            ax.scatter(100*d.tau_loc, d[col] * (1 if log else 100), s=5, color=ORDINAL_5[k],
                       label=level_label("TR", tr), zorder=3, linewidths=0)
        ax.set_xscale("log")
        if log:
            ax.set_yscale("log")
        ax.set_xlabel("local spar thickness τ_loc = t / c [%]")
        ax.set_ylabel(label + ("" if log else " [%]"))
        ax.set_title(f"max deviation from one curve: {dev:.1e}")
    axs[0].legend(loc="upper left", markerscale=2.5)
    fig.suptitle("All 10 500 stations collapse onto functions of the local spar thickness",
                 color=INK, fontsize=10)
    fig.tight_layout()
    save(fig, figures_dir, "collapse_local_thickness.png")

    cols = ["tau_loc", "F_EI_x", "F_EI_y", "G_m_lin", "spar_EI_share"]
    master[cols].to_csv(os.path.join(tables_dir, "section_functions.csv"), index=False)


def plot_main_effects(summary, figures_dir, tables_dir):
    """Geometric-mean root EI_x and console mass per factor level (dimensional, all 500 runs)"""
    factors = ["S", "TR", "AR", "tau"]
    responses = [("EI_x_root_Nm2", "root EI_x [N·m²]"), ("mass_kg", "console mass [kg]")]
    geomean = lambda x: float(np.exp(np.log(x).mean()))

    fig, axs = plt.subplots(len(responses), len(factors), figsize=(10, 4.6), sharey="row")
    table = []
    for r, (resp, rlabel) in enumerate(responses):
        for c, f in enumerate(factors):
            g = summary.groupby(f)[resp].agg(geomean)
            ax = axs[r, c]
            x = g.index.values * (100 if f == "tau" else 1)
            ax.plot(x, g.values, color=ORDINAL_5[3], marker="o", markersize=5,
                    markeredgecolor="white", markeredgewidth=1)
            ax.set_yscale("log")
            if r == len(responses) - 1:
                ax.set_xlabel(LABELS[f] + (" [%]" if f == "tau" else ""))
            if c == 0:
                ax.set_ylabel(rlabel + "\n(geometric mean)")
            ## ratio between the extreme levels, as a direct label
            ratio = g.values[-1] / g.values[0]
            ax.text(0.97, 0.06 if ratio > 1 else 0.9, f"×{ratio:.2f} over the range", transform=ax.transAxes,
                    ha="right", color=INK_2, fontsize=8)
            for lv, val in g.items():
                table.append({"response": resp, "factor": f, "level": lv, "geometric_mean": val})

    fig.suptitle("Main effects on root rigidity and console mass (all 500 configurations)", color=INK, fontsize=10)
    fig.tight_layout()
    save(fig, figures_dir, "main_effects.png")
    pd.DataFrame(table).to_csv(os.path.join(tables_dir, "main_effects.csv"), index=False)


def plot_heatmaps(summary, curves, figures_dir, tables_dir):
    """TR x tau maps of quantities that do not depend on S or AR"""
    ref = reference(summary).copy()
    ref["mass_per_length_nd"] = ref.mass_kg / (FOAM_RHO * (ref.root_chord_mm*1e-3)**2 * ref.semispan_mm*1e-3)
    tip = reference(curves)
    tip = tip[np.isclose(tip.eta, 1.0)].set_index(["TR", "tau"]).EI_x_Nm2
    root = reference(curves)
    root = root[np.isclose(root.eta, 0.0)].set_index(["TR", "tau"]).EI_x_Nm2
    ratio = (tip / root).rename("EI_tip_to_root").reset_index()
    ref = ref.merge(ratio, on=["TR", "tau"])

    specs = [
        ("mass_per_length_nd", "console mass / (ρ_foam c_r² L)", "{:.3f}", False),
        ("spar_mass_share", "spar share of console mass", "{:.0%}", False),
        ("EI_tip_to_root", "EI_x tip / EI_x root", "{:.2g}", True),
    ]
    fig, axs = plt.subplots(1, len(specs), figsize=(12, 3.3))
    for ax, (col, title, fmt, log) in zip(axs, specs):
        pivot = ref.pivot(index="tau", columns="TR", values=col).sort_index(ascending=False)
        v = pivot.values
        norm = (matplotlib.colors.LogNorm if log else matplotlib.colors.Normalize)(v.min(), v.max())
        ax.imshow(v, cmap=SEQUENTIAL, norm=norm, aspect="auto")
        ax.grid(False)
        ax.set_xticks(range(v.shape[1]), [f"{x:g}" for x in pivot.columns])
        ax.set_yticks(range(v.shape[0]), [f"{100*x:g} %" for x in pivot.index])
        ax.set_xlabel("TR")
        ax.set_ylabel("τ = t / c_r")
        ax.set_title(title)
        for i in range(v.shape[0]):
            for j in range(v.shape[1]):
                ax.text(j, i, fmt.format(v[i, j]), ha="center", va="center", fontsize=7.5,
                        color="white" if norm(v[i, j]) > 0.55 else INK)
        for sp in ax.spines.values():
            sp.set_visible(False)
        pivot.to_csv(os.path.join(tables_dir, f"{col}.csv"))
    fig.suptitle("Console properties that depend only on TR and τ", color=INK, fontsize=10)
    fig.tight_layout()
    save(fig, figures_dir, "heatmaps_TR_tau.png")


def plot_tradeoff(summary, figures_dir):
    """Mass vs root EI_x: dimensionless (100 shapes) and dimensional (500 consoles)"""
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))

    ref = summary[np.isclose(summary.S, REFERENCE_AREA)]
    ax = axs[0]
    for k, tau in enumerate(levels(ref, "tau")):
        d = ref[np.isclose(ref.tau, tau)]
        ax.scatter(d.mass_kg, d.EI_x_root_Nm2, s=26, color=ORDINAL_5[k], edgecolor="white",
                   linewidth=0.8, label=level_label("tau", tau), zorder=3)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("console mass [kg]")
    ax.set_ylabel("root EI_x [N·m²]")
    ax.set_title(f"S = {REFERENCE_AREA:g} m²: 100 consoles by spar thickness")
    ax.legend(loc="lower right")

    ax = axs[1]
    for k, S in enumerate(levels(summary, "S")):
        d = summary[np.isclose(summary.S, S)]
        ax.scatter(d.mass_kg, d.EI_x_root_Nm2, s=18, color=ORDINAL_5[k], edgecolor="white",
                   linewidth=0.6, label=level_label("S", S), zorder=3)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("console mass [kg]")
    ax.set_ylabel("root EI_x [N·m²]")
    ax.set_title("All 500 consoles by wing area")
    ax.legend(loc="lower right")

    fig.suptitle("Mass vs. root rigidity trade-off", color=INK, fontsize=10)
    fig.tight_layout()
    save(fig, figures_dir, "tradeoff_mass_vs_root_EI.png")


def plot_spar_share(curves, summary, figures_dir):
    """Spar share of EI_x along the span (AR = 8) and spar share of the console mass"""
    ref_c = reference(curves)
    trs = levels(ref_c, "TR")
    fig, axs = plt.subplots(1, len(trs) + 1, figsize=(2.3*(len(trs) + 1) + 0.6, 2.8))
    for c, tr in enumerate(trs):
        ax = axs[c]
        for k, tau in enumerate(levels(ref_c, "tau")):
            d = ref_c[(np.isclose(ref_c.TR, tr)) & np.isclose(ref_c.tau, tau)].sort_values("eta")
            ax.plot(d.eta, 100*d.spar_EI_share, color=ORDINAL_5[k], label=level_label("tau", tau))
        ax.set_ylim(0, 100)
        ax.set_title(f"TR = {tr:g}")
        ax.set_xlabel("η = z / L")
        if c == 0:
            ax.set_ylabel("spar share of EI_x [%]")
        else:
            ax.tick_params(labelleft=False)

    ax = axs[-1]
    ref_s = reference(summary)
    for k, tau in enumerate(levels(ref_s, "tau")):
        d = ref_s[np.isclose(ref_s.tau, tau)].sort_values("TR")
        ax.plot(d.TR, 100*d.spar_mass_share, color=ORDINAL_5[k], marker="o", markersize=4,
                markeredgecolor="white", markeredgewidth=0.8)
    ax.set_ylim(0, 100)
    ax.set_xlabel("TR")
    ax.set_ylabel("spar share of mass [%]")
    ax.set_title("Console mass")

    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.08))
    fig.suptitle("How much the spars carry (the same for every S and AR)", y=1.15, color=INK, fontsize=10)
    fig.tight_layout()
    save(fig, figures_dir, "spar_share.png")


def plot_invariance(curves, figures_dir, tables_dir):
    """Deviation of the dimensionless EI_x(eta) and m'(eta) from the reference console"""
    keys = ["TR", "tau", "eta"]
    ref = reference(curves).set_index(keys)[["EI_x_nd", "m_lin_nd"]]
    dev = curves.join(ref, on=keys, rsuffix="_ref")
    dev["EI_x_nd_rel_dev"] = (dev.EI_x_nd / dev.EI_x_nd_ref - 1).abs()
    dev["m_lin_nd_rel_dev"] = (dev.m_lin_nd / dev.m_lin_nd_ref - 1).abs()
    dev[["S", "TR", "AR", "tau", "eta", "EI_x_nd_rel_dev", "m_lin_nd_rel_dev"]].to_csv(
        os.path.join(tables_dir, "invariance_check.csv"), index=False)

    fig, axs = plt.subplots(1, 2, figsize=(10, 3.2), sharey=True)
    for ax, factor in zip(axs, ["S", "AR"]):
        lv = levels(dev, factor)
        for k, v in enumerate(lv):
            d = dev[np.isclose(dev[factor], v)]
            vals = np.maximum(d.EI_x_nd_rel_dev.values, 1e-16)
            ax.boxplot(vals, positions=[k], widths=0.5, showfliers=True, whis=(0, 100),
                       medianprops={"color": ORDINAL_5[4]}, boxprops={"color": INK_2},
                       whiskerprops={"color": INK_2}, capprops={"color": INK_2})
        ax.set_yscale("log")
        ax.set_xticks(range(len(lv)), [f"{v:g}" for v in lv])
        ax.set_xlabel(LABELS[factor])
        ax.set_title(f"by {factor}: max = {dev.EI_x_nd_rel_dev.max():.1e} over all stations")
    axs[0].set_ylabel(f"|EI_x/(E_foam c_r⁴) deviation|\nfrom S = {REFERENCE_AREA:g} m², AR = {REFERENCE_AR:g}")
    fig.suptitle("Invariance check: dimensionless EI_x(η) does not depend on S or AR "
                 f"(m′(η): max deviation {dev.m_lin_nd_rel_dev.max():.1e})",
                 color=INK, fontsize=10)
    fig.tight_layout()
    save(fig, figures_dir, "invariance_check.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=os.path.join(HERE, "results"))
    args = parser.parse_args()

    setup_style()
    summary, curves = load(args.results)
    figures_dir = os.path.join(args.results, "figures")
    tables_dir = os.path.join(args.results, "tables")
    os.makedirs(figures_dir, exist_ok=True)
    os.makedirs(tables_dir, exist_ok=True)

    print(f"{len(summary)} configurations, {len(curves)} station rows")
    curves = add_local_thickness(curves, summary)
    for old in os.listdir(figures_dir):
        if old.endswith(".png"):
            os.remove(os.path.join(figures_dir, old))
    for old in os.listdir(tables_dir):
        if old.endswith(".csv"):
            os.remove(os.path.join(tables_dir, old))

    plot_collapse(curves, figures_dir, tables_dir)
    plot_curve_families(curves, figures_dir, "EI_x_nd", "EI_x / (E_foam c_r⁴)", "tau", "TR",
                        "EI_curves_by_tau.png", "Flapwise rigidity along the span: effect of spar thickness")
    plot_curve_families(curves, figures_dir, "EI_x_nd", "EI_x / (E_foam c_r⁴)", "TR", "tau",
                        "EI_curves_by_TR.png", "Flapwise rigidity along the span: effect of taper ratio")
    plot_curve_families(curves, figures_dir, "m_lin_nd", "m′ / (ρ_foam c_r²)", "tau", "TR",
                        "mass_per_span_by_tau.png", "Mass per unit span: effect of spar thickness")
    plot_main_effects(summary, figures_dir, tables_dir)
    plot_heatmaps(summary, curves, figures_dir, tables_dir)
    plot_tradeoff(summary, figures_dir)
    plot_spar_share(curves, summary, figures_dir)
    plot_invariance(curves, figures_dir, tables_dir)


if __name__ == "__main__":
    main()
