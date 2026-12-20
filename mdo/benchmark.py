"""
Benchmark of the surrogate route against the numerical route (CadQuery + VLM):

1. compare_routes: the same designs evaluated by both routes (performance, angles, constraint uses);
2. polish_numerically: SLSQP on the numerical route, warm-started at the surrogate optima, with the same
   objective (same references) and constraints. It shows how far the surrogate optimum is from the
   optimum of the numerical models, and what the surrogate saves.

A full global search on the numerical route is possible (run_study(route="numerical")), but costs
thousands of evaluations of seconds each.
"""

import time
from dataclasses import dataclass, field, replace

import numpy as np
import pandas as pd

from .problem import Evaluator, MDOProblem
from .routes import build_analysis
from .solver import optimize

## quantity label, value of an evaluation, difference: "rel" [%] or "abs"
QUANTITIES = (
    ("wing mass [g]", lambda o: 1e3 * o["mass_wing"], "rel"),
    ("drag [N]", lambda o: o["drag"], "rel"),
    ("profile drag [N]", lambda o: o["drag_p"], "rel"),
    ("L/D", lambda o: o["L/D"], "rel"),
    ("α cruise [deg]", lambda o: o["alpha_cruise"], "abs"),
    ("α maneuver [deg]", lambda o: o["alpha_maneuver"], "abs"),
    ("w_tip/L [%]", lambda o: 100 * o["w_tip_rel"], "rel"),
)


def compare_routes(designs, analyses, problem, details=True):
    """
    designs: {label: design dict}; analyses: {route: WingAnalysis} (two routes).
    Returns (table, evaluations): the table has rows per quantity and columns (design, route | "difference");
    evaluations[label][route] are the (detailed) evaluations.
    """
    (r1, a1), (r2, a2) = analyses.items()
    evaluations, cols = {}, {}
    for label, d in designs.items():
        evs = {}
        for route, a in analyses.items():
            t0 = time.perf_counter()
            evs[route] = a.evaluate(d, details=details, warn=False)
            evs[route]["wall_time"] = time.perf_counter() - t0
        evaluations[label] = evs
        rows = {}
        for q, fn, mode in QUANTITIES:
            v1, v2 = fn(evs[r1]), fn(evs[r2])
            rows[q] = (v1, v2, 100 * (v1 / v2 - 1) if mode == "rel" else v1 - v2)
        J1, J2 = problem.objective.value(evs[r1]), problem.objective.value(evs[r2])
        rows["objective J"] = (J1, J2, J1 - J2)
        for c in problem.constraints:
            u1, u2 = c.use(evs[r1]), c.use(evs[r2])
            rows[f"use: {c.name}"] = (u1, u2, u1 - u2)
        rows["evaluation time [s]"] = (evs[r1]["wall_time"], evs[r2]["wall_time"], np.nan)
        for j, key in enumerate((r1, r2, "difference")):
            cols[(label, key)] = {q: v[j] for q, v in rows.items()}
    table = pd.DataFrame(cols)
    table.columns = pd.MultiIndex.from_tuples(table.columns)
    return table, evaluations


def polish_numerically(study, numerical, names=None, eps=1e-4, maxiter=30, ftol=1e-7, verbose=True):
    """
    SLSQP on the numerical route from the surrogate optima {name: OptimizationResult}. The trim and the
    viscous coupling converge to ~1e-9, so the default ftol stops SLSQP at that level instead of at the
    iteration limit.
    """
    evaluator = Evaluator(numerical, study.space)
    settings = replace(study.config.solver, slsqp_eps=eps, slsqp_maxiter=maxiter, slsqp_ftol=ftol, slsqp_stall=4)
    out = {}
    for name in names or list(study.results):
        r = study.results[name]
        p = MDOProblem(evaluator, r.problem.objective, r.problem.constraints, f"{name} (numerical)",
                       study.config.solver.feasibility_tol)
        out[name] = optimize(p, settings, "slsqp", u0=r.u, label=f"{name}: numerical SLSQP from the surrogate optimum",
                             verbose=verbose)
    return out


def polish_table(study, polished):
    """surrogate optimum vs numerical optimum: designs, objectives in both routes, numerical margins and responses"""
    cols = {}
    for name, rn in polished.items():
        rs, pn = study.results[name], rn.problem
        for key, u, J_s in (("surrogate optimum", rs.u, rs.J), ("numerical optimum", rn.u, np.nan)):
            ev = pn.ev(u)
            cols[(name, key)] = {**pn.space.to_design(u), "J (surrogate route)": J_s,
                                 "J (numerical route)": pn.objective.value(ev), "min g (numerical route)": pn.g_of(ev).min(),
                                 "wing mass [g] (numerical)": 1e3 * ev["mass_wing"], "drag [N] (numerical)": ev["drag"]}
        cols[(name, "numerical optimum")].update({"evaluations": rn.n_eval, "time [s]": rn.time})
    t = pd.DataFrame(cols)
    t.columns = pd.MultiIndex.from_tuples(t.columns)
    return t


@dataclass
class Benchmark:
    study: object
    numerical: object
    table: pd.DataFrame
    evaluations: dict
    polished: dict = field(default_factory=dict)
    polish: pd.DataFrame = None
    timings: dict = field(default_factory=dict)

    def save(self, out_dir):
        import os
        os.makedirs(out_dir, exist_ok=True)
        self.table.to_csv(os.path.join(out_dir, "benchmark_routes.csv"))
        if self.polish is not None:
            self.polish.to_csv(os.path.join(out_dir, "benchmark_polish.csv"))
        return out_dir


def run_benchmark(study, numerical=None, designs=None, polish=None, eps=1e-4, maxiter=30, ftol=1e-7, verbose=True):
    """
    study: a surrogate study (run_study); numerical: its numerical analysis (default: built from the study's
    console and config); designs: {label: design} to compare (default: the study's key designs);
    polish: names of study.results to polish on the numerical route (default: the main optimum).
    """
    numerical = numerical or build_analysis("numerical", study.analysis.spec, study.config)
    designs = designs or {k: {q: o[q] for q in ("AR", "TR", "c_r_mm", "tf_rel")} for k, o in study.key_designs().items()}
    t0 = time.time()
    table, evaluations = compare_routes(designs, {"surrogate": study.analysis, "numerical": numerical}, study.problem)
    timings = {"compare_s": time.time() - t0}
    if verbose:
        print(f"{len(designs)} designs evaluated by both routes in {timings['compare_s']:.0f} s")
    bench = Benchmark(study, numerical, table, evaluations, timings=timings)
    names = [study.main_name] if polish is None else list(polish)
    if names:
        t1 = time.time()
        bench.polished = polish_numerically(study, numerical, names, eps, maxiter, ftol, verbose)
        bench.polish = polish_table(study, bench.polished)
        bench.timings["polish_s"] = time.time() - t1
    return bench
