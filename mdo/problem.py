"""
The optimization problem: an objective and constraints over a design space, evaluated by an analysis.

    evaluator = Evaluator(analysis, space)        # cached and logged; shared by several problems
    problem = MDOProblem(evaluator, objective, constraints)
    problem.J(u), problem.g(u)                    # u in the unit cube of the space

Several problems (the weighted optimum, the lightest wing, the wing of least drag, the points of
an epsilon-constraint front) share one evaluator, so a design is analysed once whichever problem
asks for it, and the log holds every design visited.
"""

import warnings

import numpy as np
import pandas as pd


class Evaluator:
    def __init__(self, analysis, space, quiet=True):
        self.analysis, self.space, self.quiet = analysis, space, quiet
        self.cache, self.log = {}, []

    @staticmethod
    def _key(design):
        return tuple(round(float(design[k]), 12) for k in ("AR", "TR", "c_r_mm", "tf_rel"))

    def evaluate(self, design):
        """evaluation of a design dict (cached, logged)"""
        key = self._key(design)
        if key not in self.cache:
            with warnings.catch_warnings():
                if self.quiet:              # infeasible designs may read the polars below Re = 1e5
                    warnings.simplefilter("ignore")
                ev = self.analysis.evaluate(dict(zip(("AR", "TR", "c_r_mm", "tf_rel"), key)), warn=not self.quiet)
            self.cache[key] = ev
            self.log.append(ev)
        return self.cache[key]

    def __call__(self, u):
        return self.evaluate(self.space.to_design(u))

    def __len__(self):
        return len(self.log)


class MDOProblem:
    def __init__(self, evaluator, objective, constraints, name="", feasibility_tol=1e-6):
        self.evaluator, self.objective, self.constraints = evaluator, objective, list(constraints)
        self.name, self.tol = name or objective.label, feasibility_tol

    @property
    def space(self):
        return self.evaluator.space

    @property
    def constraint_names(self):
        return [c.name for c in self.constraints]

    def ev(self, u):
        return self.evaluator(u)

    def J(self, u):
        return self.objective.value(self.evaluator(u))

    def uses(self, ev):
        return np.array([c.use(ev) for c in self.constraints])

    def g_of(self, ev):
        return 1.0 - self.uses(ev)

    def g(self, u):
        return self.g_of(self.evaluator(u))

    def feasible(self, ev):
        return bool(self.g_of(ev).min() >= -self.tol)

    def with_objective(self, objective, name=""):
        return MDOProblem(self.evaluator, objective, self.constraints, name, self.tol)

    def with_constraints(self, extra, name=""):
        return MDOProblem(self.evaluator, self.objective, self.constraints + list(extra), name or self.name, self.tol)

    def log_frame(self, start=0, stop=None):
        """the logged designs with their objective, smallest margin and feasibility in this problem"""
        rows = []
        for ev in self.evaluator.log[start:stop]:
            g = self.g_of(ev)
            rows.append({**{k: ev[k] for k in ("AR", "TR", "c_r_mm", "tf_rel")}, "mass_wing": ev["mass_wing"],
                         "drag": ev["drag"], "J": self.objective.value(ev), "g_min": g.min(),
                         "feasible": bool(g.min() >= -self.tol)})
        return pd.DataFrame(rows)

    def __repr__(self):
        return (f"MDOProblem({self.name!r}: minimise {self.objective!r} over {self.space!r}, "
                f"{len(self.constraints)} constraints: {', '.join(self.constraint_names)})")
