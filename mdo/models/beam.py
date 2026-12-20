"""
Coupled bending of a console from the part model set (METHODOLOGY_v3.md 2.4 - 2.8), ported from
doe/twospar_doe/coupling.py (compose_section, compose_section_v3, solve_cantilever, shear_split,
bending_response_v3), with the loads given as arrays along the stations.
"""

import numpy as np
from scipy.integrate import cumulative_trapezoid

MM2, MM4, MPA = 1e-6, 1e-12, 1e6


def compose_section(parts, materials):
    """
    Transformed section from the part geometry and the stiffness shares.

    parts: k -> {PART_SET name: array}; materials: k -> (E [Pa], rho [kg/m^3]).
    Returns EA_N, EIx_Nm2, EIy_Nm2, EIxy_Nm2, m_lin_kg_m, x_na_mm, y_na_mm, and per part the second
    moments about the neutral axes I_na_x, I_na_y [mm^4] and the shares s_x, s_y.
    """
    EA = sum(materials[k][0] * p["A_mm2"] for k, p in parts.items())                         # [Pa mm^2]
    x_na = sum(materials[k][0] * p["A_mm2"] * p["x_c_mm"] for k, p in parts.items()) / EA
    y_na = sum(materials[k][0] * p["A_mm2"] * p["y_c_mm"] for k, p in parts.items()) / EA
    EIx = EIy = EIxy = 0.0
    I_na_x, I_na_y = {}, {}
    for k, p in parts.items():
        E = materials[k][0]
        dx, dy = p["x_c_mm"] - x_na, p["y_c_mm"] - y_na
        I_na_x[k] = p["Ix_mm4"] + p["A_mm2"] * dy**2
        I_na_y[k] = p["Iy_mm4"] + p["A_mm2"] * dx**2
        EIx = EIx + E * I_na_x[k]
        EIy = EIy + E * I_na_y[k]
        EIxy = EIxy + E * (p["Ixy_mm4"] + p["A_mm2"] * dx * dy)
    out = {"EA_N": EA * MM2, "EIx_Nm2": EIx * MM4, "EIy_Nm2": EIy * MM4, "EIxy_Nm2": EIxy * MM4,
           "m_lin_kg_m": sum(materials[k][1] * p["A_mm2"] for k, p in parts.items()) * MM2,
           "x_na_mm": x_na, "y_na_mm": y_na, "I_na_x": I_na_x, "I_na_y": I_na_y}
    out["s_x"] = {k: materials[k][0] * I_na_x[k] * MM4 / out["EIx_Nm2"] for k in parts}
    out["s_y"] = {k: materials[k][0] * I_na_y[k] * MM4 / out["EIy_Nm2"] for k in parts}
    return out


def _from_tip(y, x):
    """int_x^x_end y dx at every x"""
    return -cumulative_trapezoid(y[::-1], x[::-1], initial=0.0)[::-1]


def _from_root(y, x):
    return cumulative_trapezoid(y, x, initial=0.0)


def solve_cantilever(z, q_y, q_x, EI_x, EI_y, EI_xy):
    """clamped-root cantilever under q_y (+y) and q_x (+x) [N/m] on z [m]: shear, moments, curvatures, deflections"""
    V_y, V_x = _from_tip(q_y, z), _from_tip(q_x, z)
    M_x, M_y = _from_tip(V_y, z), _from_tip(V_x, z)
    det = EI_x * EI_y - EI_xy**2
    kappa_w = (EI_y * M_x - EI_xy * M_y) / det
    kappa_u = (EI_x * M_y - EI_xy * M_x) / det
    slope_w, slope_u = _from_root(kappa_w, z), _from_root(kappa_u, z)
    return {"V_y": V_y, "V_x": V_x, "M_x": M_x, "M_y": M_y, "kappa_w": kappa_w, "kappa_u": kappa_u,
            "slope_w": slope_w, "slope_u": slope_u, "w": _from_root(slope_w, z), "u": _from_root(slope_u, z)}


def shear_split(z, share, V, M):
    """shear force carried by one part: V_k = s V - M ds/dz"""
    return share * V - M * np.gradient(share, z)


def bending_response(eta, L_mm, chord_mm, parts, materials, cl, cd, alpha_deg, q_inf, load_factor, g,
                     include_weight=True):
    """
    Bending of one console under the aerodynamic load (cl, cd along eta, local chord) and its own weight
    times the load factor.

    Returns arrays along eta (loads, V, M, curvatures, w, u, the composed section), w_tip_rel, lift [N],
    console mass [kg] and per part sigma (largest |.| over the bounding-box corners, signed), V_y, V_x,
    tau_y, tau_x [Pa].
    """
    L = L_mm * 1e-3
    z = L * eta
    comp = compose_section(parts, materials)
    alpha = np.radians(alpha_deg)
    c_n = cl * np.cos(alpha) + cd * np.sin(alpha)
    c_c = cd * np.cos(alpha) - cl * np.sin(alpha)
    c = chord_mm * 1e-3
    q_y = q_inf * c * c_n - (load_factor * g * comp["m_lin_kg_m"] if include_weight else 0.0)
    q_x = q_inf * c * c_c
    res = solve_cantilever(z, q_y, q_x, comp["EIx_Nm2"], comp["EIy_Nm2"], comp["EIxy_Nm2"])

    out = {"eta": eta, "z": z, "chord_mm": chord_mm, "c_l": cl, "c_d": cd, "q_y": q_y, "q_x": q_x, **res,
           **{k: v for k, v in comp.items() if not isinstance(v, dict)},
           "w_tip_rel": res["w"][-1] / L, "lift": np.trapezoid(q_inf * c * cl, z),
           "mass": np.trapezoid(comp["m_lin_kg_m"], z), "parts": {}}
    for k, p in parts.items():
        E = materials[k][0]
        corners = [(x, y) for x in (p["x_min_mm"], p["x_max_mm"]) for y in (p["y_min_mm"], p["y_max_mm"])]
        sig = np.array([-E * (res["kappa_w"] * (y - comp["y_na_mm"]) + res["kappa_u"] * (x - comp["x_na_mm"])) * 1e-3
                        for x, y in corners])
        sigma = sig[np.argmax(np.abs(sig), axis=0), np.arange(len(eta))]
        V_y = shear_split(z, comp["s_x"][k], res["V_y"], res["M_x"])
        V_x = shear_split(z, comp["s_y"][k], res["V_x"], res["M_y"])
        with np.errstate(divide="ignore", invalid="ignore"):
            tau_y = np.where(p["b_mm"] > 0, V_y * p["Q_upper_mm3"] / (p["Ix_mm4"] * p["b_mm"]), np.nan) * MPA
            tau_x = np.where(p["h_mm"] > 0, V_x * p["Q_aft_mm3"] / (p["Iy_mm4"] * p["h_mm"]), np.nan) * MPA
        out["parts"][k] = {"s_x": comp["s_x"][k], "s_y": comp["s_y"][k], "sigma": sigma, "V_y": V_y, "V_x": V_x,
                           "tau_y": tau_y, "tau_x": tau_x}
    return out


def peak_stresses(part_response):
    """largest |sigma|, combined shear hypot(tau_y, tau_x) and von Mises sqrt(sigma^2 + 3 tau^2) along the span [Pa]"""
    sigma = part_response["sigma"]
    tau = np.hypot(part_response["tau_y"], part_response["tau_x"])
    return {"sigma": float(np.nanmax(np.abs(sigma))), "tau": float(np.nanmax(tau)),
            "von_mises": float(np.nanmax(np.sqrt(sigma**2 + 3 * tau**2)))}
