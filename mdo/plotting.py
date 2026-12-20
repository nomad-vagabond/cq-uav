"""
Figures of an MDO study (the plots of wing_mdo_naca2412.ipynb) and of the route benchmark.
Every function returns the matplotlib figure.
"""

import matplotlib.pyplot as plt
import numpy as np

INK, INK_2 = "#191919", "#666666"
C_DE, C_SL, C_FEAS, C_INFEAS = "#257de0", "#f47230", "#7f8c99", "#d8dde3"
VAR_COLORS = {"AR": "#257de0", "TR": "#f47230", "c_r_mm": "#00b894", "tf_rel": "#f2a600"}
ROUTE_COLORS = {"surrogate": "#257de0", "numerical": "#f47230"}
DESIGN_COLORS = ["#7f8c99", "#f47230", "#257de0", "#00b894", "#f2a600"]
PART_SHADES = ["#174f94", "#5c9fe9", "#00b894", "#f2a600"]

STYLE = {"font.size": 9, "axes.grid": True, "grid.color": "#e7e7e7", "axes.edgecolor": "#c2c2c2",
         "axes.titlelocation": "left", "axes.titlesize": 10, "lines.linewidth": 1.8,
         "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 110}


def setup_style():
    plt.rcParams.update(STYLE)


def design_colors(names):
    return {n: DESIGN_COLORS[i % len(DESIGN_COLORS)] for i, n in enumerate(names)}


def process_plot(result, baseline=None, title=None):
    """objective, smallest margin, design variables and the designs of the global search of one optimization"""
    setup_style()
    p, hist = result.problem, result.history
    de, sl = hist["de"], hist["slsqp"]
    u_final = hist.get("final", result.u)
    J_final = p.J(u_final)
    steps = de + sl
    step_label = ("DE generation, then SLSQP iteration" if de and sl else
                  "DE generation" if de else "SLSQP iteration (0: start)")
    fig, axes = plt.subplots(2, 2, figsize=(14, 8))

    ax = axes[0, 0]
    if de:
        ax.plot([h["n_eval"] for h in de], [h["J"] for h in de], "-o", ms=3, color=C_DE, label="differential evolution (best)")
    if sl:
        n, J = np.array([h["n_eval"] for h in sl]), np.array([h["J"] for h in sl])
        ok = np.array([h["g_min"] >= -p.tol for h in sl])
        ax.plot(n, J, "-", color=C_SL, lw=1)
        ax.plot(n[ok], J[ok], "o", ms=4, color=C_SL, label="SLSQP iterate, feasible")
        ax.plot(n[~ok], J[~ok], "o", ms=4, mfc="white", color=C_SL, label="SLSQP iterate, infeasible")
    ax.axhline(J_final, color=INK_2, lw=0.8, ls=":")
    ax.text(0, J_final, f" final J = {J_final:.4f}", va="bottom", fontsize=8, color=INK_2)
    J_all = [h["J"] for h in steps] + [J_final]
    J0, J_lo = (de or sl)[0]["J"], min(J_all)
    span = max(J0 - J_lo, 1e-4 * abs(J0), 1e-6)
    ax.set_ylim(J_lo - 0.25 * span, J0 + 0.1 * span)
    ax.set_title("Objective J of the best design")
    ax.set_xlabel("design evaluations")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[0, 1]
    ax.plot(range(len(steps)), np.clip([h["g_min"] for h in steps], -0.3, 0.3), "-o", ms=3, color=INK_2)
    ax.axhline(0, color=INK, lw=0.8)
    if de and sl:
        ax.axvline(len(de) - 0.5, color=INK_2, lw=0.8, ls="--")
        ax.text(len(de) - 0.5, 0.3, " SLSQP", color=INK_2, fontsize=8, va="top")
    ax.set_ylim(-0.32, 0.32)
    ax.set_title("Smallest constraint margin min g of that design (clipped to ±0.3; < 0: infeasible)", fontsize=9)
    ax.set_xlabel(step_label)

    ax = axes[1, 0]
    labels = p.space.labels()
    for i, k in enumerate(p.space.names):
        ax.plot(range(len(steps)), [h["u"][i] for h in steps], color=VAR_COLORS.get(k, INK_2), label=labels[k])
        ax.plot(len(steps), u_final[i], "o", ms=6, color=VAR_COLORS.get(k, INK_2))
    if de and sl:
        ax.axvline(len(de) - 0.5, color=INK_2, lw=0.8, ls="--")
    ax.set_ylim(-0.03, 1.03)
    ax.set_title("Design variables of the best design, scaled to the bounds (dots: final design)")
    ax.set_xlabel(step_label)
    ax.legend(frameon=False, ncol=4, fontsize=8, loc="upper center")

    ax = axes[1, 1]
    log = p.log_frame(hist["n0"], hist["n0"] + max(hist.get("n_de", 0), 1))
    if de and len(log):
        ok = log.feasible
        ax.scatter(log.drag[~ok], 1e3 * log.mass_wing[~ok], s=4, color=C_INFEAS, label="infeasible", zorder=1)
        ax.scatter(log.drag[ok], 1e3 * log.mass_wing[ok], s=5, color=C_FEAS, label="feasible", zorder=2)
        path = [p.ev(h["u"]) for h in de]
        ax.plot([o["drag"] for o in path], [1e3 * o["mass_wing"] for o in path], "-o", ms=3, color=C_DE, lw=1.2,
                zorder=3, label="best of each DE generation")
        f = log[ok] if ok.any() else log
        ax.set_xlim(0.97 * f.drag.min(), np.percentile(f.drag, 75))
        lo = f.mass_wing.min() if baseline is None else min(f.mass_wing.min(), baseline["mass_wing"])
        ax.set_ylim(0.9 * 1e3 * lo, np.percentile(1e3 * f.mass_wing, 75))
    else:
        path = [p.ev(h["u"]) for h in sl]
        ax.plot([o["drag"] for o in path], [1e3 * o["mass_wing"] for o in path], "-o", ms=3, color=C_SL, lw=1.2,
                zorder=3, label="SLSQP iterates")
    o = p.ev(u_final)
    ax.plot(o["drag"], 1e3 * o["mass_wing"], "*", ms=15, color=C_SL, mec="white", zorder=4, label="optimum")
    if baseline is not None:
        ax.plot(baseline["drag"], 1e3 * baseline["mass_wing"], "s", ms=7, color=INK, mec="white", zorder=4,
                label="baseline (W1)")
    ax.set_title("Designs visited: wing mass [g] against cruise drag [N]")
    ax.set_xlabel("cruise drag D [N]")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle(title or f"Optimization process: {result.label}", x=0.01, ha="left", color=INK)
    fig.tight_layout()
    return fig


def planform_outline(o):
    """console outline (z [m], x [m]) with a straight quarter-chord line, leading edge up"""
    z = np.array([0.0, o["L_mm"], o["L_mm"], 0.0, 0.0]) * 1e-3
    c_r, c_t = o["c_r_mm"], o["TR"] * o["c_r_mm"]
    x_le_t = 0.25 * (c_r - c_t)
    return z, -np.array([0.0, x_le_t, x_le_t + c_t, c_r, 0.0]) * 1e-3


def compare_plot(designs, problem, colors=None, title=None):
    """planforms and the use of every constraint of {label: evaluation}"""
    setup_style()
    colors = colors or design_colors(designs)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.2), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    for name, o in designs.items():
        z, x = planform_outline(o)
        ax.fill(z, x, color=colors[name], alpha=0.12)
        ax.plot(z, x, color=colors[name], lw=2, label=f"{name}: b = {o['b']:.2f} m, S = {o['S']:.3f} m²")
    ax.set_aspect("equal")
    ax.set_title("Console planforms (top view) [m]")
    ax.set_xlabel("z [m]")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax = axes[1]
    names, y = list(designs), np.arange(len(problem.constraints))
    hgt = 0.8 / len(names)
    uses = {n: problem.uses(designs[n]) for n in names}
    for j, name in enumerate(names):
        ax.barh(y + (j - (len(names) - 1) / 2) * hgt, uses[name], height=hgt * 0.9, color=colors[name], label=name)
    ax.axvline(1, color=INK, lw=1)
    ax.set_yticks(y, problem.constraint_names, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, max(1.2, 1.05 * max(u.max() for u in uses.values())))
    ax.set_title("Use of each requirement u = 1 − g (1: active, > 1: violated)")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    if title:
        fig.suptitle(title, x=0.01, ha="left", color=INK)
    fig.tight_layout()
    return fig


def spanwise_plot(evaluations, analysis, title, colors=None, styles=None):
    """
    spanwise response of detailed evaluations {label: analysis.evaluate(design, details=True)}: net load,
    cruise drag coefficient, maneuver stress use per criterion of the console, deflection
    """
    setup_style()
    colors = colors or design_colors(evaluations)
    styles = styles or {}
    cfg, spec = analysis.config, analysis.spec
    sf = cfg.requirements.safety_factor
    fig, axes = plt.subplots(1, 4, figsize=(16, 3.9))
    for name, o in evaluations.items():
        eta, col, ls0 = o["eta"], colors[name], styles.get(name, "-")
        multi = len(evaluations) > 1
        for case, ls in (("cruise", "-"), ("maneuver", "--")):
            c = o["cases"][case]
            axes[0].plot(eta, c["r"]["q_y"], color=col, ls=ls if not multi else ls0, lw=1.8 if case == "maneuver" or not multi else 1.0,
                         label=f"{name + ', ' if multi else ''}{case}: n = {c['n']:g}, α = {c['alpha']:.2f}°")
        co = o["cases"]["cruise"]["co"]
        axes[1].plot(eta, co["cd"], color=col, ls=ls0, label=f"{name + ': ' if multi else ''}total $c_d$")
        if not multi:
            axes[1].plot(eta, co["cdp"], color=col, ls=":", label="profile $c_{d,p}$ (2D)")
        parts = o["cases"]["maneuver"]["r"]["parts"]
        shades = dict(zip(spec.parts, PART_SHADES))
        strengths = analysis.strengths
        for k, kinds in spec.criteria.items():
            pr = parts[k]
            tau = np.hypot(pr["tau_y"], pr["tau_x"])
            for kind in kinds:
                val = {"sigma": np.abs(pr["sigma"]), "tau": tau, "von_mises": np.sqrt(pr["sigma"]**2 + 3 * tau**2)}[kind]
                allow = strengths[k]["sigma" if kind == "von_mises" else kind]
                if multi and kind != "sigma":
                    continue
                axes[2].plot(eta, sf * val / allow, color=col if multi else shades[k],
                             ls=(ls0 if multi else ("--" if kind == "tau" else "-")),
                             label=(f"{name}: " if multi else "") + spec.stress_label(k, kind))
        for case, ls in (("cruise", "-"), ("maneuver", "--")):
            c = o["cases"][case]
            axes[3].plot(eta, 100 * c["r"]["w"] / (o["L_mm"] * 1e-3), color=col, ls=ls if not multi else ls0,
                         lw=1.8 if case == cfg.mission.deflection_case or not multi else 1.0,
                         label=f"{name + ', ' if multi else ''}{case}")
    axes[0].set_title("Net load per unit span $q_y$ [N/m]")
    axes[1].set_title("Cruise drag coefficient (local chord)")
    axes[1].set_ylim(bottom=0)
    axes[2].axhline(1, color=INK, lw=1)
    axes[2].set_title(f"Maneuver stress use × SF (n = {cfg.mission.n_maneuver:g})" + (": σ" if len(evaluations) > 1 else ""))
    axes[3].axhline(100 * cfg.requirements.w_tip_max, color=INK, lw=1)
    axes[3].text(0.02, 100 * cfg.requirements.w_tip_max, f" limit at n = {cfg.mission.n_deflection:g}", va="bottom",
                 fontsize=8, color=INK_2)
    axes[3].set_title("Flapwise deflection w / L [%]")
    for ax in axes:
        ax.set_xlabel("η = z / L")
        ax.legend(frameon=False, fontsize=7)
    fig.suptitle(title, x=0.01, ha="left", color=INK)
    fig.tight_layout()
    return fig


def pareto_plot(study, title=None):
    """mass-drag front: evaluated feasible designs, archive front, epsilon-constraint front, key designs"""
    setup_style()
    p, front = study.problem, study.front_frame()
    log, arch = study.log_frame(), study.archive()
    feas = log[log.feasible]
    keys = study.key_designs()
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.6), gridspec_kw={"width_ratios": [1.2, 1]})
    ax = axes[0]
    ax.scatter(feas.drag, 1e3 * feas.mass_wing, s=5, color=C_INFEAS, label="feasible designs evaluated", zorder=1)
    ax.plot(arch.drag, 1e3 * arch.mass_wing, ".", ms=5, color=C_FEAS, label="archive front (non-dominated)", zorder=2)
    if front is not None:
        ax.plot(front.drag, 1e3 * front.mass_wing, "-o", ms=5, color=C_DE, label="Pareto front (ε-constraint, SLSQP)", zorder=3)
    markers = {"baseline (W1)": ("s", INK), "lightest": ("^", "#f47230"), "least drag": ("v", "#00b894")}
    for name, o in keys.items():
        mk, col = markers.get(name, ("*", "#f2a600"))
        ax.plot(o["drag"], 1e3 * o["mass_wing"], mk, ms=12 if mk == "*" else 9, color=col, mec="white", zorder=4, label=name)
    drags, masses = [o["drag"] for o in keys.values()], [o["mass_wing"] for o in keys.values()]
    ax.set_xlim(0.97 * min(drags), 1.05 * max(drags))
    ax.set_ylim(0.9 * 1e3 * min(masses), 1.1 * 1e3 * max(masses))
    ax.set_title("Wing mass [g] against cruise drag [N]")
    ax.set_xlabel("cruise drag D [N]")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax = axes[1]
    if front is not None:
        sp, labels = p.space, p.space.labels()
        for i, k in enumerate(sp.names):
            ax.plot(front.drag, (front[k] - sp.lower[i]) / (sp.upper[i] - sp.lower[i]), "-o", ms=4,
                    color=VAR_COLORS.get(k, INK_2), label=labels[k])
        ax.legend(frameon=False, ncol=4, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.32))
    ax.set_ylim(-0.03, 1.03)
    ax.set_title("Design variables along the front (scaled to the bounds)")
    ax.set_xlabel("cruise drag D [N]")
    cfg = study.config
    fig.suptitle(title or (f"Mass–drag trade-off ({study.route} route): V = {cfg.flight.velocity:g} m/s, "
                           f"m_fixed = {cfg.mission.m_fixed:g} kg, n_man = {cfg.mission.n_maneuver:g}, "
                           f"SF = {cfg.requirements.safety_factor:g}"), x=0.01, ha="left", color=INK)
    fig.tight_layout()
    return fig


def benchmark_plot(table, routes=("surrogate", "numerical"), title="Surrogate route against the numerical route"):
    """differences (surrogate - numerical) per design and quantity, from benchmark.compare_routes"""
    setup_style()
    diff = table.xs("difference", axis=1, level=1).astype(float).dropna(how="all")
    pp = [i for i in diff.index if i.startswith("use:") or i == "objective J"]
    diff.loc[pp] *= 100                        # uses and J in percentage points
    diff = diff.rename(index={i: f"{i} [%-pt]" for i in pp})
    designs = list(diff.columns)
    colors = design_colors(designs)
    fig, ax = plt.subplots(figsize=(12, 0.45 * len(diff) + 1.2))
    y = np.arange(len(diff))
    hgt = 0.8 / len(designs)
    for j, d in enumerate(designs):
        ax.barh(y + (j - (len(designs) - 1) / 2) * hgt, diff[d].astype(float), height=hgt * 0.9, color=colors[d], label=d)
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks(y, diff.index, fontsize=8)
    ax.invert_yaxis()
    ax.set_title(f"{title}: difference {routes[0]} − {routes[1]} (relative [%] for the performance, "
                 "percentage points for J and the constraint uses, degrees for the angles)", fontsize=9)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    return fig
