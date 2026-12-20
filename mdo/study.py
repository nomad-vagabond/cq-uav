"""
The MDO study of wing_mdo_naca2412.ipynb as one call:

    study = run_study(route="surrogate", objective="weighted", w_mass=0.5, n_front=9)

1. builds the analysis of the route and evaluates the baseline (the reference of the weighted objective);
2. solves the main problem and, for a mass-drag study, the two anchors (lightest wing, least drag),
   each by differential evolution and an SLSQP polish;
3. cross-polishes the optima so that they are consistent;
4. maps the mass-drag Pareto front by the epsilon-constraint method.

setup_study() stops after step 1, for custom problems (other objectives, extra constraints, a
reduced design space, a warm start on the numerical route).
"""

import json
import os
import time
from dataclasses import dataclass, field

import pandas as pd

from .config import MDOConfig
from .constraints import default_constraints
from .design import BASELINE_W1, DesignSpace
from .objectives import Drag, Mass, WeightedSum, make_objective, weights_label
from .problem import Evaluator, MDOProblem
from .routes import build_analysis
from .solver import archive_front, cross_polish, epsilon_front, front_frame, optimize


@dataclass
class Study:
    config: MDOConfig
    analysis: object
    evaluator: Evaluator
    baseline: dict
    problem: MDOProblem                       # the main problem
    problems: dict = field(default_factory=dict)    # name -> MDOProblem (main, and the anchors)
    results: dict = field(default_factory=dict)     # name -> OptimizationResult
    front: list = None                        # evaluations along the Pareto front
    timings: dict = field(default_factory=dict)

    @property
    def route(self):
        return self.analysis.route

    @property
    def space(self):
        return self.evaluator.space

    @property
    def main_name(self):
        return self.problem.name

    def key_designs(self):
        """baseline and the optima: {label: evaluation}"""
        out = {"baseline (W1)": self.baseline}
        for name in ("lightest", self.main_name, "least drag"):
            if name in self.results:
                out[name] = self.results[name].evaluation
        return out

    def table(self, designs=None):
        """comparison table of evaluations {label: evaluation} (default: key_designs)"""
        return design_table(designs or self.key_designs(), self.problem)

    def front_frame(self):
        return front_frame(self.front, Mass(), Drag()) if self.front else None

    def archive(self):
        return archive_front(self.problem, Mass(), Drag())

    def log_frame(self):
        return self.problem.log_frame()

    def save(self, out_dir):
        """tables (CSV), the evaluation log, the optimal designs and the configuration (JSON)"""
        os.makedirs(out_dir, exist_ok=True)
        self.table().to_csv(os.path.join(out_dir, "designs.csv"))
        self.log_frame().to_csv(os.path.join(out_dir, "log.csv"), index=False)
        if self.front:
            self.front_frame().to_csv(os.path.join(out_dir, "pareto_front.csv"), index=False)
        summary = {"route": self.route, "objective": repr(self.problem.objective),
                   "constraints": self.problem.constraint_names, "config": self.config.to_dict(),
                   "optima": {n: {"design": r.design, "J": r.J, "g_min": r.g_min, "n_eval": r.n_eval, "time_s": r.time}
                              for n, r in self.results.items()},
                   "timings": self.timings, "n_evaluations": len(self.evaluator)}
        with open(os.path.join(out_dir, "study.json"), "w") as fh:
            json.dump(summary, fh, indent=2, default=float)
        return out_dir


def design_table(designs, problem):
    """{label: evaluation} -> table of the design, its performance and the use of every constraint"""
    rows = {}
    for name, o in designs.items():
        rows[name] = {"AR": o["AR"], "TR": o["TR"], "c_r [mm]": o["c_r_mm"], "t_f/c_r [%]": 100 * o["tf_rel"],
                      "span b [m]": o["b"], "S [m²]": o["S"], "t front at root [mm]": o["tf_rel"] * o["c_r_mm"],
                      "wing mass [g]": 1e3 * o["mass_wing"], "drag [N]": o["drag"], "profile drag [N]": o["drag_p"],
                      "L/D": o["L/D"], "CL cruise": o["CL"], "α cruise [deg]": o["alpha_cruise"],
                      "α maneuver [deg]": o["alpha_maneuver"], "lift margin [%]": 100 * o["lift_margin"],
                      "w_tip/L [%]": 100 * o["w_tip_rel"], "Re tip": o["Re_tip"],
                      "objective J": problem.objective.value(o),
                      **{f"use: {c.name}": c.use(o) for c in problem.constraints}}
    return pd.DataFrame(rows)


def setup_study(route="surrogate", console="twospar_naca2412", config=None, objective="weighted", w_mass=0.5,
                terms=None, constraints=None, extra_constraints=(), space=None, baseline=None, analysis=None,
                verbose=True):
    """analysis, evaluator, baseline evaluation and the main problem (objective normalised by the baseline)"""
    config = config or MDOConfig()
    t0 = time.time()
    analysis = analysis or build_analysis(route, console, config)
    analysis.prepare(verbose)
    space = space or DesignSpace()
    evaluator = Evaluator(analysis, space)
    baseline = analysis.evaluate(baseline or BASELINE_W1, warn=False)
    if isinstance(objective, str):
        obj = make_objective(objective, reference=baseline, w_mass=w_mass, terms=terms)
    else:
        obj = objective
        if isinstance(obj, WeightedSum) and obj.refs == [1.0] * len(obj.terms):
            obj.normalize(baseline)
    cons = list(constraints or default_constraints(analysis.spec, config)) + list(extra_constraints)
    name = f"optimum ({weights_label(obj)})" if isinstance(obj, WeightedSum) else f"min {obj.label}"
    problem = MDOProblem(evaluator, obj, cons, name, config.solver.feasibility_tol)
    study = Study(config, analysis, evaluator, baseline, problem, {name: problem})
    study.timings["setup_s"] = time.time() - t0
    if verbose:
        print(f"route: {analysis.route}; {config.summary()}")
        print(f"baseline W1: m = {1e3 * baseline['mass_wing']:.1f} g, D = {baseline['drag']:.3f} N "
              f"(evaluated in {baseline['time']:.2f} s)")
        print(problem)
    return study


def run_study(route="surrogate", console="twospar_naca2412", config=None, objective="weighted", w_mass=0.5,
              terms=None, constraints=None, extra_constraints=(), space=None, anchors=True, cross=True, n_front=9,
              method="de+slsqp", verbose=True, study=None):
    """
    The whole study (see the module docstring). anchors: also solve the lightest wing and the wing of least
    drag (needed by the front); n_front: points of the epsilon-constraint front between them (0: none).
    """
    study = study or setup_study(route, console, config, objective, w_mass, terms, constraints, extra_constraints,
                                 space, verbose=verbose)
    s = study.config.solver
    t0 = time.time()
    main = study.problem
    study.results[main.name] = optimize(main, s, method, label=main.name, verbose=verbose)
    if anchors:
        for name, obj in (("lightest", Mass()), ("least drag", Drag())):
            p = main.with_objective(obj, name)
            study.problems[name] = p
            study.results[name] = optimize(p, s, method, label=name, verbose=verbose)
    if cross and len(study.results) > 1:
        if verbose:
            print("cross-polish:")
        cross_polish(list(study.results.values()), s, verbose)
    study.timings["optimization_s"] = time.time() - t0
    if anchors and n_front:
        t1 = time.time()
        study.front = epsilon_front(main, Mass(), Drag(), study.results["lightest"].u, study.results["least drag"].u,
                                    n_front, s, verbose)
        study.timings["front_s"] = time.time() - t1
        if verbose:
            print(f"{len(study.front)} points on the polished front; {len(study.evaluator)} designs evaluated in total")
    return study


__all__ = ["Study", "design_table", "setup_study", "run_study"]
