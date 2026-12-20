"""
Optimizers (wing_mdo_naca2412.ipynb, sections 5 and 7):

    optimize(problem, settings)            differential evolution (Sobol initial population, constraints by
                                           feasibility rules) and an SLSQP polish of its best design;
                                           method="slsqp" with u0 runs the polish alone (a warm start)
    cross_polish(results, settings)        polishes every problem again from the optima of the others and from
                                           its best logged feasible design; keeps the best feasible result
    epsilon_front(problem, f1, f2, ...)    Pareto front of (f1, f2): minimise f1 subject to f2 <= eps and the
                                           constraints, for eps between the two anchors
    archive_front(problem, f1, f2)         the non-dominated feasible designs of the log

The design space is multimodal (constraints switch between active and inactive), hence the global
search, and the cross-polish makes the optima of several problems consistent: no optimum may be
beaten in its own objective by a design found for another problem.
"""

import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.optimize import NonlinearConstraint, differential_evolution, minimize


@dataclass
class OptimizationResult:
    problem: object
    u: np.ndarray
    label: str = ""
    history: dict = field(default_factory=dict)      # "de", "slsqp": [{"J", "g_min", "u", "n_eval"}], "n0", "n_de"
    time: float = 0.0
    n_eval: int = 0
    message: str = ""

    @property
    def design(self):
        return self.problem.space.to_design(self.u)

    @property
    def evaluation(self):
        return self.problem.ev(self.u)

    @property
    def J(self):
        return self.problem.J(self.u)

    @property
    def g_min(self):
        return float(self.problem.g(self.u).min())

    @property
    def feasible(self):
        return self.problem.feasible(self.evaluation)

    def summary(self):
        return (f"{self.label}: J = {self.J:.4f}, min g = {self.g_min:+.1e}, "
                + ", ".join(f"{k} = {v:.4g}" for k, v in self.design.items())
                + f" ({self.n_eval} evaluations, {self.time:.0f} s)")


def slsqp(problem, u0, settings, maxiter=None, extra_constraints=(), objective=None, callback=None):
    """SLSQP in the unit cube; objective: callable(u) (default problem.J); extra_constraints: callables(u) >= 0"""
    fun = objective or problem.J
    cons = [{"type": "ineq", "fun": problem.g}] + [{"type": "ineq", "fun": c} for c in extra_constraints]
    return minimize(fun, np.clip(np.asarray(u0, dtype=float), 0.0, 1.0), method="SLSQP", bounds=problem.space.unit_bounds,
                    constraints=cons, callback=callback,
                    options={"eps": settings.slsqp_eps, "ftol": settings.slsqp_ftol,
                             "maxiter": maxiter or settings.slsqp_maxiter})


def optimize(problem, settings, method="de+slsqp", u0=None, label="", verbose=True):
    """
    method: "de+slsqp" (global search, then polish), "de" (global search only) or "slsqp" (polish from u0).
    Returns an OptimizationResult with the history of the best design per DE generation / SLSQP iteration.
    """
    ev_log = problem.evaluator.log
    hist = {"de": [], "slsqp": [], "n0": len(ev_log)}
    n_rel = lambda: len(ev_log) - hist["n0"]
    t0 = time.time()
    u_best, J_best, message = (None, np.inf, "")

    if method in ("de+slsqp", "de"):
        def de_step(intermediate_result):
            x = intermediate_result.x
            hist["de"].append({"J": float(intermediate_result.fun), "g_min": float(problem.g(x).min()),
                               "u": x.copy(), "n_eval": n_rel()})

        de = differential_evolution(problem.J, problem.space.unit_bounds,
                                    constraints=[NonlinearConstraint(problem.g, 0.0, np.inf)],
                                    popsize=settings.popsize, maxiter=settings.maxiter, tol=settings.de_tol,
                                    seed=settings.seed, init="sobol", polish=False, callback=de_step)
        u_best, message = de.x, f"DE: {len(hist['de'])} generations"
        if problem.feasible(problem.ev(de.x)):
            J_best = float(de.fun)
        else:
            message += " (no feasible design found)"
    elif u0 is None:
        raise ValueError("method 'slsqp' needs a start u0")
    else:
        u_best = np.asarray(u0, dtype=float)
        J_best = problem.J(u_best) if problem.feasible(problem.ev(u_best)) else np.inf
    hist["n_de"] = n_rel()

    if method in ("de+slsqp", "slsqp"):
        stall = {"best": J_best, "count": 0}

        def sl_step(xk):
            hist["slsqp"].append({"J": problem.J(xk), "g_min": float(problem.g(xk).min()), "u": np.array(xk),
                                  "n_eval": n_rel()})
            h = hist["slsqp"][-1]
            if h["g_min"] >= -problem.tol and h["J"] < stall["best"] - settings.stall_tol:
                stall["best"], stall["count"] = h["J"], 0
            else:
                stall["count"] += 1
            if verbose and method == "slsqp":          # warm starts are slow on the numerical route: report progress
                h = hist["slsqp"][-1]
                print(f"  SLSQP {len(hist['slsqp']) - 1:3d}: J = {h['J']:.5f}, min g = {h['g_min']:+.1e}, "
                      f"{h['n_eval']} evaluations, {time.time() - t0:.0f} s", flush=True)
            if settings.slsqp_stall and len(hist["slsqp"]) > 1 and stall["count"] >= settings.slsqp_stall:
                raise StopIteration          # no feasible progress: stop (the best feasible iterate is kept)

        start = u_best
        if method == "slsqp":
            sl_step(start)
        sl = slsqp(problem, start, settings, callback=sl_step)
        ## the best feasible point among the iterates and the final one (SLSQP may stop at a slightly infeasible point)
        for u in [h["u"] for h in hist["slsqp"]] + [sl.x]:
            if problem.feasible(problem.ev(u)) and problem.J(u) < J_best - 1e-12:
                u_best, J_best = np.asarray(u, dtype=float), problem.J(u)
        message += ("; " if message else "") + f"SLSQP: {len(hist['slsqp'])} iterations, {sl.message}"

    res = OptimizationResult(problem, np.asarray(u_best, dtype=float), label or problem.name, hist,
                             time.time() - t0, n_rel(), message)
    res.history["final"] = res.u
    if verbose:
        print(res.summary() + f"; {message}")
    return res


def best_logged(problem, feasible_only=True):
    """unit vector of the logged design with the lowest objective of `problem`"""
    log = problem.log_frame()
    if feasible_only:
        log = log[log.feasible]
    if log.empty:
        return None
    return problem.space.to_unit(log.loc[log.J.idxmin()].to_dict())


def cross_polish(results, settings, verbose=True):
    """polish every result's problem from the other results' optima and its best logged feasible design (in place)"""
    starts_all = [r.u.copy() for r in results]
    for i, r in enumerate(results):
        p = r.problem
        own_J = r.J if r.feasible else np.inf
        best_u, best_J = r.u, own_J
        starts = [u for j, u in enumerate(starts_all) if j != i]
        logged = best_logged(p)
        if logged is not None:
            starts.append(logged)
        for u0 in starts:
            if not p.space.contains(p.space.to_design(u0)):
                continue
            sl = slsqp(p, u0, settings, maxiter=settings.polish_maxiter)
            if p.feasible(p.ev(sl.x)) and sl.fun < best_J - 1e-9:
                best_u, best_J = sl.x, float(sl.fun)
        gain = own_J - best_J
        r.u = np.asarray(best_u, dtype=float)
        r.history["final"] = r.u
        if verbose:
            print(f"  {r.label}: J = {best_J:.4f}" + (f" (improved by {gain:.2e} from another start)" if gain > 1e-6
                                                      else " (confirmed)"))
    return results


def epsilon_front(problem, f1, f2, anchor_f1, anchor_f2, n_points, settings, verbose=True):
    """
    Pareto front of (f1, f2) by the epsilon-constraint method: for n_points limits eps between f2 at the two
    anchors (unit vectors: the f1-optimum and the f2-optimum), minimise f1 subject to f2 <= eps and the
    constraints, by SLSQP from the previous point and from the best logged design meeting eps.
    Returns the evaluations from the f2-anchor to the f1-anchor.
    """
    ev1, ev2 = problem.ev(anchor_f1), problem.ev(anchor_f2)
    ref1, ref2 = abs(f1.value(ev1)) or 1.0, abs(f2.value(ev2)) or 1.0
    front, u_prev = [ev2], np.asarray(anchor_f2, dtype=float)
    for eps in np.linspace(f2.value(ev2), f2.value(ev1), n_points + 2)[1:-1]:
        log = problem.log_frame()
        f2_log = np.array([f2.value(ev) for ev in problem.evaluator.log])
        f1_log = np.array([f1.value(ev) for ev in problem.evaluator.log])
        ok = log.feasible.to_numpy() & (f2_log <= eps)
        starts = [u_prev]
        if ok.any():
            i = np.flatnonzero(ok)[np.argmin(f1_log[ok])]
            starts.append(problem.space.to_unit(log.iloc[i].to_dict()))
        best, best_u = None, None
        for u0 in starts:
            sl = slsqp(problem, u0, settings, maxiter=settings.polish_maxiter,
                       objective=lambda u: f1.value(problem.ev(u)) / ref1,
                       extra_constraints=[lambda u, e=eps: (e - f2.value(problem.ev(u))) / ref2])
            ev = problem.ev(sl.x)
            if problem.feasible(ev) and f2.value(ev) <= eps * (1 + 1e-6) and (best is None or f1.value(ev) < f1.value(best)):
                best, best_u = ev, sl.x
        if best is not None:
            front.append(best)
            u_prev = best_u
        elif verbose:
            print(f"{f2.name} <= {eps:.4g}: no feasible design reached from {len(starts)} starts; skipped")
    front.append(ev1)
    return front


def archive_front(problem, f1, f2):
    """non-dominated feasible designs of the log, sorted by f2"""
    log = problem.log_frame()
    log["f1"] = [f1.value(ev) for ev in problem.evaluator.log]
    log["f2"] = [f2.value(ev) for ev in problem.evaluator.log]
    feas = log[log.feasible].sort_values("f2")
    return feas[feas.f1 <= feas.f1.cummin()]


def front_frame(front, f1, f2):
    return pd.DataFrame([{**{k: ev[k] for k in ("AR", "TR", "c_r_mm", "tf_rel")}, "mass_wing": ev["mass_wing"],
                          "drag": ev["drag"], f1.name: f1.value(ev), f2.name: f2.value(ev)} for ev in front])
