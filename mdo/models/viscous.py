"""
Viscous coupling of the inviscid (VLM) wing with the 2D airfoil polars, per meta-vlm
docs/viscous_coupling.md (ported from wing_study_naca2412.ipynb, section 3.1).

The inviscid wing enters through its five alpha-independent meta-parameters f (eta-wise):
clg_norm (c*_l,Gamma), cdi_norm (c*_di), alpha_zero_lift, alpha_min_drag [deg] and cd_min. Both
routes produce them: the surrogate route from the SplineCloud models, the numerical route from
its own VLM sweep.
"""

import warnings

import numpy as np


def inviscid_coefficients(f, alpha_deg):
    """inviscid (VLM) clg, cdi, cla from the meta-parameters f"""
    alpha, alpha0, alpha_md = np.radians(alpha_deg), np.radians(f["alpha_zero_lift"]), np.radians(f["alpha_min_drag"])
    clg = 2 * np.pi * f["clg_norm"] * np.sin(alpha - alpha0)
    cdi = f["cd_min"] + f["cdi_norm"] * np.cos(alpha - alpha_md) * (np.sin(alpha) - np.sin(alpha_md))**2
    return clg, cdi, clg - cdi * np.tan(alpha)


def viscous_coefficients(f, alpha_deg, chord_mm, velocity, nu, polars, re_floor=8e4, warn=True,
                         tol=1e-8, max_iter=100):
    """
    Spanwise coefficients (local chord) of the viscous wing at alpha_deg.

    f: meta-parameters along the stations; chord_mm: local chord along the same stations;
    polars: object with cl(alpha_deg, Re), cd0(alpha_deg, Re), alpha_domain, re_domain.
    Returns clg, cdi, cla, cdp, cd (= cdi + cdp), Re, alpha_i_deg, alpha_eff_deg, the inviscid
    clg_inv, cdi_inv, cla_inv and the Newton iterations.
    """
    clg_norm, cdi_norm = f["clg_norm"], f["cdi_norm"]
    alpha = np.radians(alpha_deg)
    alpha_0, alpha_md = np.radians(f["alpha_zero_lift"]), np.radians(f["alpha_min_drag"])

    Re = velocity * np.asarray(chord_mm, dtype=float) * 1e-3 / nu
    if warn:
        re_lo, re_hi = polars.re_domain
        outside = (Re < re_lo) | (Re > re_hi)
        if outside.any():
            warnings.warn(f"Re = {Re.min():.3g} ... {Re.max():.3g}: {outside.sum()} of {Re.size} stations are outside "
                          f"the polar range {re_lo:.0e} ... {re_hi:.0e}")
    Re_polar = np.maximum(Re, re_floor)

    def alpha_i_lift(clg):
        return np.arcsin(clg / (2 * np.pi * clg_norm)) - np.arcsin(clg / (2 * np.pi))

    def alpha_i_lift_slope(clg):      # d alpha_i^L / d clg
        return 1 / np.sqrt((2 * np.pi * clg_norm)**2 - clg**2) - 1 / np.sqrt((2 * np.pi)**2 - clg**2)

    ## coupled section lift: Newton on F(clg) = c_l^2D(alpha - alpha_i^L(clg), Re) - clg from the inviscid wing,
    ## with the relaxation c*_l,Gamma F of meta-vlm where the polar slope turns (stall)
    clg_inv, cdi_inv, cla_inv = inviscid_coefficients(f, alpha_deg)
    clg, h = clg_inv.copy(), 0.05      # h: half-step [deg] of the polar-slope difference
    for n_iter in range(1, max_iter + 1):
        a_eff = np.degrees(alpha - alpha_i_lift(clg))
        F = polars.cl(a_eff, Re_polar) - clg
        slope = np.degrees(polars.cl(a_eff + h, Re_polar) - polars.cl(a_eff - h, Re_polar)) / (2 * h)    # [1/rad]
        dF = -slope * alpha_i_lift_slope(clg) - 1
        step = np.where(dF < -0.5, -F / np.minimum(dF, -0.5), clg_norm * F)
        step = np.clip(step, -0.2, 0.2)
        clg = clg + step
        if np.max(np.abs(step)) < tol:
            break
    else:
        raise RuntimeError("section lift did not converge: post-stall, or a polar extrapolated too far (check re_floor)")

    alpha_i = alpha_i_lift(clg)
    alpha_eff = alpha - alpha_i
    alpha_star = alpha_0 + np.arcsin(clg / (2 * np.pi * clg_norm))
    cdi = f["cd_min"] + cdi_norm * np.cos(alpha_star - alpha_md) * (np.sin(alpha_star) - np.sin(alpha_md))**2
    cdp = polars.cd0(np.degrees(alpha_eff), Re_polar)
    if warn:
        a_lo, a_hi = polars.alpha_domain
        outside = (np.degrees(alpha_eff) < a_lo) | (np.degrees(alpha_eff) > a_hi)
        if outside.any():
            warnings.warn(f"{outside.sum()} stations have an effective angle outside the polar range "
                          f"{a_lo:g} ... {a_hi:g} deg (post-stall)")
    cla = clg - cdi * np.tan(alpha)
    return {"clg": clg, "cdi": cdi, "cla": cla, "cdp": cdp, "cd": cdi + cdp, "alpha0_deg": f["alpha_zero_lift"],
            "Re": Re, "alpha_i_deg": np.degrees(alpha_i), "alpha_eff_deg": np.degrees(alpha_eff),
            "clg_inv": clg_inv, "cdi_inv": cdi_inv, "cla_inv": cla_inv, "iterations": n_iter}
