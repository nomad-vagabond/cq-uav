"""
Command line of the mdo package (run from the repository root):

    python -m mdo optimize  [--route surrogate|numerical] [--objective weighted|mass|drag|...] [--w-mass 0.5]
                            [--front 9] [--no-anchors] [--out DIR]
    python -m mdo evaluate  --design AR=9,TR=0.3,c_r_mm=397.229,tf_rel=0.005 [--route ...] [--compare]
    python -m mdo benchmark [--front 9] [--polish NAME ...] [--out DIR]

Common options change the configuration (--config FILE.json, --velocity, --m-fixed, --n-maneuver,
--safety-factor, --w-tip-max, --vlm-resolution NS NC, --cad-stations N, --popsize, --maxiter, --seed).
With --out the tables, the log and the figures are saved there.
"""

import argparse
import os
import sys
import time

import matplotlib

from .config import MDOConfig
from .design import BASELINE_W1
from . import consoles, objectives


def _config(args):
    cfg = MDOConfig.from_json(args.config) if args.config else MDOConfig()
    for opt, (block, attr) in {"velocity": ("flight", "velocity"), "m_fixed": ("mission", "m_fixed"),
                               "n_maneuver": ("mission", "n_maneuver"), "alpha_max": ("mission", "alpha_max"),
                               "safety_factor": ("requirements", "safety_factor"),
                               "w_tip_max": ("requirements", "w_tip_max"), "cad_stations": ("numerics", "cad_stations"),
                               "popsize": ("solver", "popsize"), "maxiter": ("solver", "maxiter"),
                               "seed": ("solver", "seed")}.items():
        value = getattr(args, opt, None)
        if value is not None:
            setattr(getattr(cfg, block), attr, value)
    if getattr(args, "vlm_resolution", None):
        cfg.numerics.vlm_n_span, cfg.numerics.vlm_n_chord = args.vlm_resolution
    if getattr(args, "n_deflection", None) is not None:
        cfg.mission.n_deflection = args.n_deflection
    return cfg


def _design(text):
    d = dict(BASELINE_W1)
    for item in filter(None, (text or "").split(",")):
        k, v = item.split("=")
        d[k.strip()] = float(v)
    return d


def _save_fig(fig, out, name):
    if out:
        fig.savefig(os.path.join(out, name), dpi=130, bbox_inches="tight")


def cmd_optimize(args):
    from . import plotting
    from .study import run_study
    cfg = _config(args)
    if args.route == "numerical" and args.method != "slsqp":
        n = cfg.solver.popsize * 4 * (cfg.solver.maxiter + 1)
        print(f"note: the numerical route takes seconds per design; the global search may need ~{n} evaluations")
    study = run_study(args.route, args.console, cfg, args.objective, args.w_mass, anchors=not args.no_anchors,
                      n_front=args.front, method=args.method)
    print(study.table().round(4).to_string())
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        study.save(args.out)
        for name, r in study.results.items():
            _save_fig(plotting.process_plot(r, study.baseline), args.out, f"process_{_slug(name)}.png")
        keys = study.key_designs()
        _save_fig(plotting.compare_plot(keys, study.problem), args.out, "designs.png")
        main = study.results[study.main_name]
        o = study.analysis.evaluate(main.design, details=True, warn=False)
        _save_fig(plotting.spanwise_plot({study.main_name: o}, study.analysis, f"Spanwise response, {study.main_name}",
                                         {study.main_name: plotting.C_DE}),
                  args.out, "spanwise_optimum.png")
        if study.front:
            _save_fig(plotting.pareto_plot(study), args.out, "pareto.png")
        print(f"results saved to {args.out}")
    return study


def cmd_evaluate(args):
    from .routes import build_analysis
    from .constraints import default_constraints
    cfg = _config(args)
    design = _design(args.design)
    routes = ["surrogate", "numerical"] if args.compare else [args.route]
    rows = {}
    for route in routes:
        a = build_analysis(route, args.console, cfg)
        t0 = time.time()
        o = a.evaluate(design, warn=False)
        cons = default_constraints(a.spec, cfg)
        rows[route] = {"wing mass [g]": 1e3 * o["mass_wing"], "drag [N]": o["drag"], "profile drag [N]": o["drag_p"],
                       "L/D": o["L/D"], "α cruise [deg]": o["alpha_cruise"], "α maneuver [deg]": o["alpha_maneuver"],
                       "w_tip/L [%]": 100 * o["w_tip_rel"], **{f"use: {c.name}": c.use(o) for c in cons},
                       "time [s]": time.time() - t0}
    import pandas as pd
    print(f"design: {design}")
    print(pd.DataFrame(rows).round(4).to_string())


def cmd_benchmark(args):
    from . import plotting
    from .benchmark import run_benchmark
    from .study import run_study
    cfg = _config(args)
    study = run_study("surrogate", args.console, cfg, args.objective, args.w_mass, n_front=args.front)
    print(study.table().round(4).to_string())
    polish = args.polish if args.polish is not None else [study.main_name]
    polish = [] if polish == ["none"] else polish
    bench = run_benchmark(study, polish=polish, eps=args.eps, maxiter=args.polish_maxiter, ftol=args.ftol)
    print(bench.table.round(4).to_string())
    if bench.polish is not None:
        print(bench.polish.round(5).to_string())
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        study.save(args.out)
        bench.save(args.out)
        _save_fig(plotting.benchmark_plot(bench.table.drop(index="evaluation time [s]")), args.out, "benchmark_differences.png")
        colors, styles = plotting.ROUTE_COLORS, {"surrogate": "-", "numerical": "--"}
        for label, evs in bench.evaluations.items():
            _save_fig(plotting.spanwise_plot(evs, study.analysis, f"Surrogate vs numerical route: {label}", colors, styles),
                      args.out, f"benchmark_spanwise_{_slug(label)}.png")
        if study.front:
            _save_fig(plotting.pareto_plot(study), args.out, "pareto.png")
        for name, r in bench.polished.items():
            _save_fig(plotting.process_plot(r, title=f"Numerical SLSQP from the surrogate optimum: {name}"), args.out,
                      f"benchmark_polish_{_slug(name)}.png")
        print(f"results saved to {args.out}")
    return bench


def _slug(text):
    return "".join(c if c.isalnum() else "_" for c in text).strip("_").lower()


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m mdo", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)

    def common(p):
        p.add_argument("--console", default="twospar_naca2412", choices=consoles.names())
        p.add_argument("--config", help="JSON file with MDOConfig settings")
        p.add_argument("--velocity", type=float)
        p.add_argument("--m-fixed", type=float)
        p.add_argument("--n-maneuver", type=float)
        p.add_argument("--n-deflection", type=float)
        p.add_argument("--alpha-max", type=float)
        p.add_argument("--safety-factor", type=float)
        p.add_argument("--w-tip-max", type=float)
        p.add_argument("--vlm-resolution", type=int, nargs=2, metavar=("N_SPAN", "N_CHORD"))
        p.add_argument("--cad-stations", type=int)
        p.add_argument("--popsize", type=int)
        p.add_argument("--maxiter", type=int)
        p.add_argument("--seed", type=int)
        p.add_argument("--out", help="folder for tables and figures")
        p.add_argument("--cpus", type=int, help="pin the process to this many CPUs (default: 1 when the numerical "
                       "route runs, where OpenCascade's threads only add overhead; 0: no pinning)")

    def problem(p):
        p.add_argument("--objective", default="weighted", choices=objectives.names())
        p.add_argument("--w-mass", type=float, default=0.5, help="weight of the mass in the weighted objective")
        p.add_argument("--front", type=int, default=9, help="points of the epsilon-constraint front (0: none)")

    p = sub.add_parser("optimize", help="run a study on one route")
    common(p), problem(p)
    p.add_argument("--route", default="surrogate", choices=["surrogate", "numerical"])
    p.add_argument("--method", default="de+slsqp", choices=["de+slsqp", "de"])
    p.add_argument("--no-anchors", action="store_true", help="skip the lightest / least-drag problems (and the front)")
    p.set_defaults(func=cmd_optimize)

    p = sub.add_parser("evaluate", help="evaluate one design")
    common(p)
    p.add_argument("--route", default="surrogate", choices=["surrogate", "numerical"])
    p.add_argument("--design", help="e.g. AR=9,TR=0.3,c_r_mm=397.229,tf_rel=0.005 (missing: the W1 baseline)")
    p.add_argument("--compare", action="store_true", help="evaluate on both routes")
    p.set_defaults(func=cmd_evaluate)

    p = sub.add_parser("benchmark", help="surrogate study, then the numerical route on its key designs")
    common(p), problem(p)
    p.add_argument("--polish", nargs="*", help="optima to polish numerically (default: the main one; 'none')")
    p.add_argument("--eps", type=float, default=1e-4, help="finite-difference step of the numerical SLSQP (unit space)")
    p.add_argument("--polish-maxiter", type=int, default=30)
    p.add_argument("--ftol", type=float, default=1e-7, help="SLSQP tolerance of the numerical polish")
    p.set_defaults(func=cmd_benchmark)

    args = ap.parse_args(argv)
    if getattr(args, "out", None):
        matplotlib.use("Agg")
    numerical = args.command == "benchmark" or getattr(args, "route", "") == "numerical" or getattr(args, "compare", False)
    cpus = args.cpus if args.cpus is not None else (1 if numerical else 0)
    if cpus:
        from .cpu import pin_and_reexec
        pin_and_reexec(cpus)            # restarts the command pinned (once); numpy then sizes its pool to it
    args.func(args)


if __name__ == "__main__":
    sys.exit(main())
