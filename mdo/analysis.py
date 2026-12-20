"""
Multidisciplinary analysis of one design: the chain of wing_mdo_naca2412.ipynb, section 3.

    1. planform: L, S and the chord along eta;
    2. section geometry of the parts and the wing mass m_w; weight W = (m_fixed + m_w) g;
    3. for every load case (cruise n = 1, maneuver n = n_man): the angle of attack at which the
       viscous wing lifts n W (secant iteration), at most alpha_max. If the wing cannot lift n W below
       alpha_max, it is evaluated at alpha_max with the aerodynamic load scaled up to n W, and the lift
       margin is negative;
    4. the beam under the aerodynamic load and the weight: deflection, stresses per part.

The cruise drag of the wing is D = 2 q int_0^L c c_d dz. The geometry and the aerodynamic
meta-parameters come from interchangeable models (models/), which is what makes a route.
"""

import time

import numpy as np

from .design import planform, local_chord
from .models.beam import bending_response, peak_stresses
from .models.viscous import viscous_coefficients


class WingAnalysis:
    def __init__(self, spec, geometry, aero, polars, config, route=""):
        self.spec, self.geometry, self.aero, self.polars, self.config = spec, geometry, aero, polars, config
        self.route = route or f"{geometry.route} geometry, {aero.route} aero"
        self.eta = np.linspace(0.0, 1.0, config.numerics.n_eta)
        self.materials = config.materials or spec.materials
        self.strengths = config.strengths or spec.strengths
        self.n_evaluations, self.time = 0, 0.0

    def prepare(self, verbose=True):
        """one-off work before an optimization: tabulate the surrogate aerodynamics"""
        if hasattr(self.aero, "tabulate") and self.config.numerics.aero_table and self.aero.table is None:
            t = self.aero.tabulate(self.eta)
            if verbose:
                err = self.aero.table_error()
                print(f"aerodynamic meta-parameters tabulated in {t:.1f} s; largest relative error over 20 random "
                      f"planforms: " + ", ".join(f"{k} {v:.1e}" for k, v in err.items()))
        return self

    def coefficients(self, f, alpha_deg, chord_mm, warn=True):
        fl, nm = self.config.flight, self.config.numerics
        return viscous_coefficients(f, alpha_deg, chord_mm, fl.velocity, fl.nu, self.polars, re_floor=nm.re_floor,
                                    warn=warn)

    def trim(self, f, c_mm, z, lift_required, alpha_guess, warn=True):
        """(alpha [deg], coefficients, lift at alpha [N], lift at alpha_max [N]) of the wing lifting lift_required"""
        q, alpha_max = self.config.flight.q_inf, self.config.mission.alpha_max

        def lift(a):
            co = self.coefficients(f, a, c_mm, warn)
            return 2 * q * np.trapezoid(c_mm * 1e-3 * co["cla"], z), co

        lift_max, co_max = lift(alpha_max)
        if lift_max <= lift_required:
            return alpha_max, co_max, lift_max, lift_max
        a0, a1 = alpha_guess - 1.0, alpha_guess
        f0 = lift(a0)[0] - lift_required
        l1, co = lift(a1)
        f1 = l1 - lift_required
        for _ in range(30):
            a0, a1, f0 = a1, float(np.clip(a1 - f1 * (a1 - a0) / (f1 - f0), -4.0, alpha_max)), f1
            l1, co = lift(a1)
            f1 = l1 - lift_required
            if abs(f1) < 1e-10 * lift_required:
                break
        return a1, co, l1, lift_max

    def evaluate(self, design, details=False, warn=True):
        """the responses of one design {"AR", "TR", "c_r_mm", "tf_rel"}; details adds the spanwise arrays"""
        t0 = time.perf_counter()
        AR, TR, c_r_mm, tf_rel = (float(design[k]) for k in ("AR", "TR", "c_r_mm", "tf_rel"))
        fl, ms = self.config.flight, self.config.mission
        eta = self.eta
        L_mm, S = planform(AR, TR, c_r_mm)
        c_mm = local_chord(eta, c_r_mm, TR)
        z = eta * L_mm * 1e-3
        geo = self.geometry.sections(eta, c_r_mm, TR, tf_rel)
        m_console = np.trapezoid(sum(self.materials[k][1] * geo[k]["A_mm2"] * 1e-6 for k in geo), z)
        W = (ms.m_fixed + 2 * m_console) * fl.g
        f = self.aero.meta_parameters(eta, TR, AR)
        out = {"AR": AR, "TR": TR, "c_r_mm": c_r_mm, "tf_rel": tf_rel, "L_mm": L_mm, "S": S, "b": 2 * L_mm * 1e-3,
               "mass_wing": 2 * m_console, "W": W, "Re_tip": fl.velocity * c_mm[-1] * 1e-3 / fl.nu}

        cases, coeffs = {}, {}
        for case, n in ms.load_cases.items():
            a, co, lift, lift_max = self.trim(f, c_mm, z, n * W, 4.0 if n == 1.0 else 8.0, warn)
            scale = max(n * W / lift, 1.0)          # > 1 only if the wing cannot lift n W below alpha_max
            r = bending_response(eta, L_mm, c_mm, geo, self.materials, scale * co["cla"], scale * co["cd"], a,
                                 fl.q_inf, n, fl.g)
            cases[case] = {"n": n, "alpha": a, "lift_max": lift_max, "lift_margin": lift_max / (n * W) - 1,
                           "w_tip_rel": r["w_tip_rel"],
                           "stress": {k: peak_stresses(p) for k, p in r["parts"].items()}}
            coeffs[case] = co
            if details:
                cases[case].update(co=co, r=r)

        cruise, co_c = cases["cruise"], coeffs["cruise"]
        out["cases"] = cases
        out["drag"] = 2 * fl.q_inf * np.trapezoid(c_mm * 1e-3 * co_c["cd"], z)
        out["drag_p"] = 2 * fl.q_inf * np.trapezoid(c_mm * 1e-3 * co_c["cdp"], z)
        out["CL"], out["L/D"] = W / (fl.q_inf * S), W / out["drag"]
        out["alpha_cruise"], out["alpha_maneuver"] = cruise["alpha"], cases["maneuver"]["alpha"]
        out["lift_margin"] = cases["maneuver"]["lift_margin"]
        out["w_tip_rel"] = cases[ms.deflection_case]["w_tip_rel"]
        if details:
            out.update(eta=eta, chord_mm=c_mm, geometry=geo, meta_parameters=f)
        out["time"] = time.perf_counter() - t0
        self.n_evaluations, self.time = self.n_evaluations + 1, self.time + out["time"]
        return out
