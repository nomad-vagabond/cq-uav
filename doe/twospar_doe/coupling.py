"""
Structural surrogates of the two-spar console and their coupling with aerodynamic
surrogates (METHODOLOGY.md, sections 3 and 6).

    SectionModel      normalised section properties EIx, EIy, EIxy, EIx_eff, EA, m_lin, ... of
                      tf_rel = t_front / c, from the DoE table, from the geometric moments
                      (any material pair) or from SplineCloud curves
    Planform          S, AR, TR -> span, root chord, c_rel(eta) = c / c_r, ...
    bending_response  loads, moments, deflections and spar stresses for c_l(eta, TR, AR, alpha)
                      and c_d(eta, TR, AR, alpha)
    deflection_coeff_aero, deflection_coeff_weight, deflection_influence_dataset
                      tip-deflection coefficients K_q, K_g (METHODOLOGY.md 6.6)

    v2 (METHODOLOGY_v2.md): GridModels (stand-in for the SplineCloud models of a v2 dataset),
    compose_section (transformed section from the part geometry), twospar_section_v2,
    bending_response_v2 (loads, moments, deflections and spar stresses in SI units)

    v3 (METHODOLOGY_v3.md): PART_SET (the part model set), compose_section_v3 (transformed
    section with stiffness shares), shear_split, integrate_console, bending_response_v3
    (materials at reuse; normal and shear stresses in every part)

Aerodynamic callables have the signature cl(eta, TR, AR, alpha_deg) -> local section lift
coefficient (based on the local chord); eta may be an array. SplineCloud models
(splinecloud.load_model) can be wrapped in such a function.
"""

import warnings
from dataclasses import dataclass
from math import sqrt, pi

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.integrate import cumulative_trapezoid


STANDARD_GRAVITY = 9.80665
AIR_DENSITY = 1.225

## normalised composite section properties, local-chord units: EI / (E_foam c^4),
## EA / (E_foam c^2), m' / (rho_foam c^2), neutral axis
COMPOSITE_FUNCTIONS = ("EIx", "EIy", "EIxy", "EIx_eff", "m_lin", "EA", "x_ch_na", "y_ch_na")
## spar extreme fibres (local-chord units)
FIBRE_FUNCTIONS = ("y_ch_max_front", "y_ch_min_front", "y_ch_max_rear", "y_ch_min_rear")
## geometric moments in the chord frame, normalised by the local chord (METHODOLOGY.md 3.2)
MOMENTS = ("A", "Qx", "Qy", "Ix", "Iy", "Ixy")


def combine_moments(moments, E_ratio, rho_ratio):
    """
    Normalised composite section properties (METHODOLOGY.md 3.3) from the geometric moments of the spars
    and the foam. `moments` maps "<moment>_spars" and "<moment>_foam" to values or arrays;
    E_ratio = E_spar / E_foam, rho_ratio = rho_spar / rho_foam.
    """
    w = {"spars": E_ratio, "foam": 1.0}
    total = lambda m: sum(w[k] * np.asarray(moments[f"{m}_{k}"]) for k in w)

    EA = total("A")
    x_na = total("Qy") / EA
    y_na = total("Qx") / EA
    EIx = total("Ix") - EA * y_na**2
    EIy = total("Iy") - EA * x_na**2
    EIxy = total("Ixy") - EA * x_na * y_na

    return {
        "EIx": EIx, "EIy": EIy, "EIxy": EIxy, "EIx_eff": EIx - EIxy**2 / EIy,
        "m_lin": rho_ratio * np.asarray(moments["A_spars"]) + np.asarray(moments["A_foam"]),
        "EA": EA, "x_ch_na": x_na, "y_ch_na": y_na,
    }


class SectionModel:
    """
    Normalised section properties as functions of the local relative spar thickness
    tf_rel = t_front / c.

    functions: name -> callable(tf_rel), at least EIx, EIy, EIxy, EIx_eff, m_lin, x_ch_na, y_ch_na
               (and the spar fibres for stresses)
    """

    def __init__(self, functions, tf_rel_range, E_foam, rho_foam, E_spar, tr_over_tf, x_ch_front, x_ch_rear):
        self.functions = functions
        self.tf_rel_range = tf_rel_range
        self.E_foam, self.rho_foam, self.E_spar = E_foam, rho_foam, E_spar
        self.tr_over_tf, self.x_ch_front, self.x_ch_rear = tr_over_tf, x_ch_front, x_ch_rear

    @classmethod
    def from_table(cls, sections, config, spar=None, foam=None):
        """
        PCHIP interpolants of the stage-"sections" table (DataFrame or path to sections.csv)
        with its config (dict or path to config.json).

        With spar and foam materials (objects with tensile_modulus and density) the
        composite properties are recombined from the geometric moments, so any material pair
        can be used; otherwise the table's own composite columns are used.
        """
        if isinstance(sections, str):
            sections = pd.read_csv(sections)
        if isinstance(config, str):
            import json
            with open(config) as f:
                config = json.load(f)

        df = sections[sections.status == "ok"].sort_values("tf_rel")
        shape = {k: df[k].unique() for k in ("tr_over_tf", "x_ch_front", "x_ch_rear")}
        if any(len(v) > 1 for v in shape.values()):
            raise ValueError("The table holds several shape-factor levels: filter it to one first")

        materials = config["materials"]
        spar = spar or _Material(**materials[config["spar_material"]])
        foam = foam or _Material(**materials[config["foam_material"]])
        own = (np.isclose(spar.tensile_modulus, materials[config["spar_material"]]["tensile_modulus"])
               and np.isclose(spar.density, materials[config["spar_material"]]["density"])
               and np.isclose(foam.tensile_modulus, materials[config["foam_material"]]["tensile_modulus"])
               and np.isclose(foam.density, materials[config["foam_material"]]["density"]))

        if own:
            values = {name: df[name].values for name in COMPOSITE_FUNCTIONS}
        else:
            values = combine_moments(
                {f"{m}_{k}": df[f"{m}_{k}"].values for m in MOMENTS for k in ("spars", "foam")},
                spar.tensile_modulus / foam.tensile_modulus, spar.density / foam.density)
        values.update({name: df[name].values for name in FIBRE_FUNCTIONS})

        tf_rel = df.tf_rel.values
        functions = {name: PchipInterpolator(tf_rel, v, extrapolate=True) for name, v in values.items()}

        return cls(functions, (tf_rel.min(), tf_rel.max()),
                   foam.tensile_modulus, foam.density, spar.tensile_modulus,
                   float(shape["tr_over_tf"][0]), float(shape["x_ch_front"][0]), float(shape["x_ch_rear"][0]))

    def __call__(self, name, tf_rel):
        tf_rel = np.asarray(tf_rel, dtype=float)
        lo, hi = self.tf_rel_range
        if np.any(tf_rel < lo * (1 - 1e-9)) or np.any(tf_rel > hi * (1 + 1e-9)):
            warnings.warn(f"tf_rel outside the section data [{lo:g}, {hi:g}]: extrapolating", stacklevel=2)
        return self.functions[name](tf_rel)


@dataclass
class _Material:
    density: float
    tensile_modulus: float
    tensile_strength: float = 0.0
    shear_modulus: float = 0.0


@dataclass
class Planform:
    """Straight-tapered console of a wing of area S [m^2], aspect ratio AR and taper ratio TR"""
    S: float
    AR: float
    TR: float
    chord_align_factor: float = 0.25

    @property
    def span(self):
        """[m], whole wing"""
        return sqrt(self.AR * self.S)

    @property
    def length(self):
        """Console length L [m]"""
        return 0.5 * self.span

    @property
    def root_chord(self):
        """[m]"""
        return 2 * self.S / ((1 + self.TR) * self.span)

    @property
    def L_over_c_r(self):
        return self.AR * (1 + self.TR) / 4

    def c_rel(self, eta):
        """c(eta) / c_r"""
        return 1 - (1 - self.TR) * np.asarray(eta, dtype=float)


def _eval_aero(func, eta, TR, AR, alpha_deg):
    try:
        values = np.asarray(func(eta, TR, AR, alpha_deg), dtype=float)
        if values.shape == eta.shape:
            return values
    except Exception:
        pass
    return np.array([float(func(e, TR, AR, alpha_deg)) for e in eta])


def _from_tip(y, x):
    """int_x^x_end y dx at every x (cumulative trapezoid from the tip)"""
    return -cumulative_trapezoid(y[::-1], x[::-1], initial=0.0)[::-1]


def _from_root(y, x):
    return cumulative_trapezoid(y, x, initial=0.0)


def solve_cantilever(z, q_y, q_x, EI_x, EI_y, EI_xy, point_loads=()):
    """
    Clamped-root cantilever under distributed loads q_y (along +y) and q_x (along +x) [N/m],
    on the span grid z [m] (z[0] = 0 at the root), with section rigidities [N*m^2] on the
    same grid. point_loads: (z_p [m], F_n [N]) along +y.

    Returns shear forces, bending moments M_x (compressing the upper side for upward
    loads), M_y, curvatures, slopes and deflections w (along +y) and u (along +x).
    """
    V_y, V_x = _from_tip(q_y, z), _from_tip(q_x, z)
    for z_p, F in point_loads:
        V_y = V_y + F * (z < z_p)
    M_x, M_y = _from_tip(V_y, z), _from_tip(V_x, z)

    det = EI_x * EI_y - EI_xy**2
    kappa_w = (EI_y * M_x - EI_xy * M_y) / det         ## curvatures w'', u''
    kappa_u = (EI_x * M_y - EI_xy * M_x) / det
    slope_w, slope_u = _from_root(kappa_w, z), _from_root(kappa_u, z)
    w, u = _from_root(slope_w, z), _from_root(slope_u, z)

    return {"V_y": V_y, "V_x": V_x, "M_x": M_x, "M_y": M_y,
            "kappa_w": kappa_w, "kappa_u": kappa_u,
            "slope_w": slope_w, "slope_u": slope_u, "w": w, "u": u}


def bending_response(planform, tf_rel_root, section, cl, cd=None, alpha_deg=0.0, velocity=None, q_inf=None,
                     load_factor=1.0, include_weight=True, point_loads=(), n_eta=201, eta=None,
                     g=STANDARD_GRAVITY, rho_air=AIR_DENSITY):
    """
    Coupled bending of a console (METHODOLOGY.md 6.2 - 6.7).

    planform: Planform; tf_rel_root: t_front / c_r; section: SectionModel;
    cl, cd: callables (eta, TR, AR, alpha_deg) -> local coefficients (cd may be None);
    q_inf [Pa] or velocity [m/s]; point_loads: (eta_p, F_n [N]) along +y (e.g. -m g n).

    Returns a dict of arrays along eta and the scalars w_tip, w_tip_rel, u_tip,
    max_spar_stress (signed, [Pa]) with its eta and part, lift [N], mass [kg], Pi_q, Pi_g (METHODOLOGY.md 6.5).
    """
    if q_inf is None:
        q_inf = 0.5 * rho_air * velocity**2
    eta = np.linspace(0.0, 1.0, n_eta) if eta is None else np.asarray(eta, dtype=float)
    L, c_r, TR, AR = planform.length, planform.root_chord, planform.TR, planform.AR
    z = L * eta
    c_rel = planform.c_rel(eta)
    c = c_r * c_rel
    tf_rel = tf_rel_root / c_rel
    f = {name: section(name, tf_rel) for name in ("EIx", "EIy", "EIxy", "m_lin", "x_ch_na", "y_ch_na")}

    alpha = np.radians(alpha_deg)
    c_l = _eval_aero(cl, eta, TR, AR, alpha_deg)
    c_d = _eval_aero(cd, eta, TR, AR, alpha_deg) if cd is not None else np.zeros_like(eta)
    c_n = c_l * np.cos(alpha) + c_d * np.sin(alpha)
    c_c = c_d * np.cos(alpha) - c_l * np.sin(alpha)

    m_lin_kg_m = section.rho_foam * c**2 * f["m_lin"]
    q_y = q_inf * c * c_n - (load_factor * g * m_lin_kg_m if include_weight else 0.0)
    q_x = q_inf * c * c_c

    E4 = section.E_foam * c**4
    EI_x, EI_y, EI_xy = E4 * f["EIx"], E4 * f["EIy"], E4 * f["EIxy"]
    res = solve_cantilever(z, q_y, q_x, EI_x, EI_y, EI_xy,
                           point_loads=[(L * e, F) for e, F in point_loads])

    ## spar stresses at the bounding-box corners (METHODOLOGY.md 6.7)
    stresses = {}
    for part, p, width in (("front", section.x_ch_front, 1.0), ("rear", section.x_ch_rear, section.tr_over_tf)):
        corners = [(p + s * 0.5 * width * tf_rel, section(f"y_ch_{side}_{part}", tf_rel))
                   for s in (-1, 1) for side in ("max", "min")]
        sig = np.array([-section.E_spar * c * (res["kappa_w"] * (y_ch - f["y_ch_na"])
                                               + res["kappa_u"] * (x_ch - f["x_ch_na"]))
                        for x_ch, y_ch in corners])
        stresses[part] = sig[np.argmax(np.abs(sig), axis=0), np.arange(len(eta))]

    part = max(stresses, key=lambda k: np.max(np.abs(stresses[k])))
    i_max = int(np.argmax(np.abs(stresses[part])))

    return {
        "eta": eta, "z": z, "c_rel": c_rel, "tf_rel": tf_rel,
        "c_l": c_l, "c_d": c_d, "c_n": c_n, "c_c": c_c, "q_y": q_y, "q_x": q_x, "m_lin_kg_m": m_lin_kg_m,
        "EIx_Nm2": EI_x, "EIy_Nm2": EI_y, "EIxy_Nm2": EI_xy, **res,
        "sigma_front": stresses["front"], "sigma_rear": stresses["rear"],
        "w_tip": res["w"][-1], "w_tip_rel": res["w"][-1] / L, "u_tip": res["u"][-1],
        "max_spar_stress": stresses[part][i_max], "max_stress_eta": eta[i_max], "max_stress_part": part,
        "lift": np.trapezoid(q_inf * c * c_l, z),                ## one console [N]
        "mass": np.trapezoid(m_lin_kg_m, z),                          ## one console [kg]
        "Pi_q": q_inf / section.E_foam * planform.L_over_c_r**3,
        "Pi_g": load_factor * g * section.rho_foam * L / section.E_foam * planform.L_over_c_r**2,
    }


def _deflection_coeff(c_rel, EIx_eff, M_hat, eta):
    """int_0^1 int_0^eta M_hat / (c_rel^4 EIx_eff)"""
    return _from_root(_from_root(M_hat / (c_rel**4 * EIx_eff), eta), eta)[-1]


def deflection_coeff_weight(TR, tf_rel_root, section, n_eta=401):
    """Weight-deflection coefficient: w_tip,weight / L = Pi_g * K_g (METHODOLOGY.md 6.6)"""
    eta = np.linspace(0.0, 1.0, n_eta)
    c_rel = 1 - (1 - TR) * eta
    tf_rel = tf_rel_root / c_rel
    M_hat_g = _from_tip(_from_tip(c_rel**2 * section("m_lin", tf_rel), eta), eta)
    return _deflection_coeff(c_rel, section("EIx_eff", tf_rel), M_hat_g, eta)


def deflection_coeff_aero(TR, AR, alpha_deg, tf_rel_root, section, cl, cd=None, n_eta=401):
    """Aerodynamic deflection coefficient: w_tip,aero / L = Pi_q * K_q (METHODOLOGY.md 6.6)"""
    eta = np.linspace(0.0, 1.0, n_eta)
    c_rel = 1 - (1 - TR) * eta
    alpha = np.radians(alpha_deg)
    c_n = _eval_aero(cl, eta, TR, AR, alpha_deg) * np.cos(alpha)
    if cd is not None:
        c_n = c_n + _eval_aero(cd, eta, TR, AR, alpha_deg) * np.sin(alpha)
    M_hat_q = _from_tip(_from_tip(c_rel * c_n, eta), eta)
    return _deflection_coeff(c_rel, section("EIx_eff", tf_rel_root / c_rel), M_hat_q, eta)


def deflection_influence_dataset(cl, cd, section, TR_levels, AR_levels, alpha_levels, tf_rel_root_levels):
    """K_q(TR, AR, alpha, tf_rel_root) on a full grid: a 4-input SplineCloud dataset"""
    rows = [{"TR": TR, "AR": AR, "alpha_deg": a, "tf_rel_root": tf_rel_root,
             "K_q": deflection_coeff_aero(TR, AR, a, tf_rel_root, section, cl, cd)}
            for TR in TR_levels for AR in AR_levels for a in alpha_levels for tf_rel_root in tf_rel_root_levels]
    return pd.DataFrame(rows)


def schrenk_aero(alpha0_deg=-4.0, cd0=0.012, oswald=0.9):
    """
    STAND-IN aerodynamics for tests and examples only, not a substitute for the aerodynamic
    surrogates: Schrenk's lift distribution with Helmbold's lift slope, and a parabolic
    local drag polar. Returns (cl, cd) callables (eta, TR, AR, alpha_deg).
    """
    def cl(eta, TR, AR, alpha_deg):
        eta = np.asarray(eta, dtype=float)
        CL = 2 * pi * AR / (2 + sqrt(AR**2 + 4)) * np.radians(alpha_deg - alpha0_deg)
        c_rel = 1 - (1 - TR) * eta
        c_rel_ell = 4 / pi * (1 + TR) / 2 * np.sqrt(np.clip(1 - eta**2, 0, None))
        return CL * 0.5 * (c_rel + c_rel_ell) / c_rel

    def cd(eta, TR, AR, alpha_deg):
        return cd0 + cl(eta, TR, AR, alpha_deg)**2 / (pi * oswald * AR)

    return cl, cd


## ---------------------------------------------------------------------------------------------
## v2: explicit spanwise meta-models in SI units (METHODOLOGY_v2.md, sections 2.3 - 2.6)
## ---------------------------------------------------------------------------------------------

MM2, MM4 = 1e-6, 1e-12
## responses of the part-geometry models, per part (METHODOLOGY_v2.md 2.3)
PART_GEOMETRY = ("A_{k}_mm2", "x_c_{k}_mm", "y_c_{k}_mm", "Ix_{k}_mm4", "Iy_{k}_mm4", "Ixy_{k}_mm4",
                 "y_max_{k}_mm", "y_min_{k}_mm")
SECTION_RIGIDITY = ("EA_N", "EIx_Nm2", "EIy_Nm2", "EIxy_Nm2", "m_lin_kg_m", "x_na_mm", "y_na_mm")
CONSOLE_V2 = ("m_per_L_kg_m", "struct_mass_share", "z_cg_over_L", "x_cg_mm")
TWOSPAR_PARTS = ("front", "rear", "foam")


class GridModels:
    """
    Stand-in for the SplineCloud models of one dataset: a tensor-product interpolant of every
    response column over a full-factorial grid of the input columns.

        models = GridModels(df, inputs=("eta", "c_r_mm", "TR", "tf_rel_root"))
        models("EIx_Nm2", eta=eta_array, c_r_mm=300, TR=0.5, tf_rel_root=0.01)

    The cubic spline coefficients are solved directly (sparse LU): scipy's default iterative
    solver has an absolute tolerance, which loses the small values of responses spanning
    several decades (e.g. the webs' own Iy, about 1e5 across the grid).
    """

    def __init__(self, df, inputs, responses=None, method="cubic"):
        from scipy.interpolate import RegularGridInterpolator
        from scipy.sparse.linalg import spsolve
        self.inputs = tuple(inputs)
        self.axes = [np.sort(df[k].unique()) for k in self.inputs]
        shape = [len(a) for a in self.axes]
        if len(df) != np.prod(shape):
            raise ValueError(f"{len(df)} rows do not form a full grid {shape} over {self.inputs}")
        df = df.sort_values(list(self.inputs))
        self.responses = tuple(responses or [c for c in df.columns if c not in self.inputs])
        self._models = {}
        for name in self.responses:
            values = df[name].to_numpy(dtype=float).reshape(shape)
            scale = np.max(np.abs(values)) or 1.0
            self._models[name] = (scale, RegularGridInterpolator(
                self.axes, values / scale, method=method,
                **({"solver": spsolve} if method in ("cubic", "quintic") else {})))

    def __call__(self, name, **inputs):
        scale, f = self._models[name]
        args = np.broadcast_arrays(*[np.asarray(inputs[k], dtype=float) for k in self.inputs])
        points = np.stack([a.ravel() for a in args], axis=-1)
        return scale * f(points).reshape(args[0].shape)


def compose_section(parts, materials):
    """
    Transformed section from the part geometry (METHODOLOGY_v2.md 2.4).

    parts: k -> {"A_mm2", "x_c_mm", "y_c_mm", "Ix_mm4", "Iy_mm4", "Ixy_mm4"} (values or arrays)
    materials: k -> (E [Pa], rho [kg/m^3])
    Returns EA_N, EIx_Nm2, EIy_Nm2, EIxy_Nm2, m_lin_kg_m, x_na_mm, y_na_mm.
    """
    g = {k: {q: np.asarray(v, dtype=float) for q, v in p.items()} for k, p in parts.items()}
    EA = sum(materials[k][0] * g[k]["A_mm2"] for k in g)                           ## [Pa mm^2]
    x_na = sum(materials[k][0] * g[k]["A_mm2"] * g[k]["x_c_mm"] for k in g) / EA
    y_na = sum(materials[k][0] * g[k]["A_mm2"] * g[k]["y_c_mm"] for k in g) / EA
    EIx = EIy = EIxy = 0.0
    for k, p in g.items():
        E = materials[k][0]
        dx, dy = p["x_c_mm"] - x_na, p["y_c_mm"] - y_na
        EIx = EIx + E * (p["Ix_mm4"] + p["A_mm2"] * dy**2)
        EIy = EIy + E * (p["Iy_mm4"] + p["A_mm2"] * dx**2)
        EIxy = EIxy + E * (p["Ixy_mm4"] + p["A_mm2"] * dx * dy)

    return {"EA_N": EA * MM2, "EIx_Nm2": EIx * MM4, "EIy_Nm2": EIy * MM4, "EIxy_Nm2": EIxy * MM4,
            "m_lin_kg_m": sum(materials[k][1] * g[k]["A_mm2"] for k in g) * MM2,
            "x_na_mm": x_na, "y_na_mm": y_na}


def twospar_section_v2(c_r_mm, TR, tf_rel_root, rigidity=None, geometry=None, materials=None,
                       tr_over_tf=0.5, x_ch_front=0.25, x_ch_rear=0.70):
    """
    Section properties of a two-spar console along eta, from the v2 models.

    rigidity: callable(name, eta) for SECTION_RIGIDITY names (configured materials), or
    geometry + materials: callable(name, eta) for the part-geometry names, and
    k -> (E, rho) for the parts front, rear, foam (any materials; composed with 2.4).
    The spar fibres need `geometry`; without it the stresses are not computed.

    Returns a callable eta -> dict of SI section properties and the spar fibres
    [(part, E, x_mm, y_mm), ...] for bending_response_v2.
    """
    t_front = tf_rel_root * c_r_mm

    def section(eta):
        chord = c_r_mm * (1 - (1 - TR) * eta)
        if rigidity is not None:
            props = {name: rigidity(name, eta) for name in SECTION_RIGIDITY}
        else:
            parts = {k: {q.format(k=k).replace(f"_{k}", ""): geometry(q.format(k=k), eta) for q in PART_GEOMETRY[:6]}
                     for k in TWOSPAR_PARTS}
            props = compose_section(parts, materials)
        props["chord_mm"] = chord
        fibres = []
        if geometry is not None and materials is not None:
            for k, x_rel, t in (("front", x_ch_front, t_front), ("rear", x_ch_rear, tr_over_tf * t_front)):
                for side in ("max", "min"):
                    y = geometry(f"y_{side}_{k}_mm", eta)
                    for s in (-1, 1):
                        fibres.append((k, materials[k][0], x_rel * chord + s * 0.5 * t, y))
        props["fibres"] = fibres
        return props

    return section


def bending_response_v2(c_r_mm, L_mm, TR, section, cl, cd=None, alpha_deg=0.0, velocity=None, q_inf=None,
                        load_factor=1.0, include_weight=True, point_loads=(), n_eta=201, eta=None,
                        g=STANDARD_GRAVITY, rho_air=AIR_DENSITY):
    """
    Coupled bending of a console from the v2 models (METHODOLOGY_v2.md 2.5, 2.6).

    section: callable eta -> dict with chord_mm, EIx_Nm2, EIy_Nm2, EIxy_Nm2, m_lin_kg_m,
    x_na_mm, y_na_mm and optional fibres (see twospar_section_v2);
    cl, cd: callables (eta, TR, AR, alpha_deg); point_loads: (eta_p, F [N]) along +y.
    """
    if q_inf is None:
        q_inf = 0.5 * rho_air * velocity**2
    eta = np.linspace(0.0, 1.0, n_eta) if eta is None else np.asarray(eta, dtype=float)
    L, c_r = L_mm * 1e-3, c_r_mm * 1e-3
    AR = 4 * L / (c_r * (1 + TR))
    z = L * eta
    p = section(eta)
    c = p["chord_mm"] * 1e-3

    alpha = np.radians(alpha_deg)
    c_l = _eval_aero(cl, eta, TR, AR, alpha_deg)
    c_d = _eval_aero(cd, eta, TR, AR, alpha_deg) if cd is not None else np.zeros_like(eta)
    c_n = c_l * np.cos(alpha) + c_d * np.sin(alpha)
    c_c = c_d * np.cos(alpha) - c_l * np.sin(alpha)
    q_y = q_inf * c * c_n - (load_factor * g * p["m_lin_kg_m"] if include_weight else 0.0)
    q_x = q_inf * c * c_c

    res = solve_cantilever(z, q_y, q_x, p["EIx_Nm2"], p["EIy_Nm2"], p["EIxy_Nm2"],
                           point_loads=[(L * e, F) for e, F in point_loads])

    out = {"eta": eta, "z": z, "AR": AR, "c_l": c_l, "c_d": c_d, "q_y": q_y, "q_x": q_x, **res,
           "w_tip": res["w"][-1], "w_tip_rel": res["w"][-1] / L, "u_tip": res["u"][-1],
           "lift": np.trapezoid(q_inf * c * c_l, z), "mass": np.trapezoid(p["m_lin_kg_m"], z)}

    if p.get("fibres"):
        sig = np.array([-E * (res["kappa_w"] * (y - p["y_na_mm"]) + res["kappa_u"] * (x - p["x_na_mm"])) * 1e-3
                        for _, E, x, y in p["fibres"]])
        i_fibre, i_eta = np.unravel_index(np.argmax(np.abs(sig)), sig.shape)
        out.update(max_spar_stress=sig[i_fibre, i_eta], max_stress_eta=eta[i_eta],
                   max_stress_part=p["fibres"][i_fibre][0])

    return out


## ---------------------------------------------------------------------------------------------
## v3: geometric part models, materials at reuse, normal and shear stresses
## (METHODOLOGY_v3.md, sections 2.3 - 2.8)
## ---------------------------------------------------------------------------------------------

## the part model set (internal names, per part; METHODOLOGY_v3.md 2.3)
PART_SET = ("A_mm2", "x_c_mm", "y_c_mm", "Ix_mm4", "Iy_mm4", "Ixy_mm4",
            "x_min_mm", "x_max_mm", "y_min_mm", "y_max_mm",
            "Q_upper_mm3", "b_mm", "Q_aft_mm3", "h_mm")
MPA = 1e6


def part_column(part, name):
    """Internal station column of a part model: part_column("front", "A_mm2") -> "A_front_mm2" """
    q, unit = name.rsplit("_", 1)
    return f"{q}_{part}_{unit}"


def compose_section_v3(parts, materials):
    """
    Transformed section and stiffness shares (METHODOLOGY_v3.md 2.4).

    parts: k -> {part-set name: value or array} (at least A, x_c, y_c, Ix, Iy, Ixy)
    materials: k -> (E [Pa], rho [kg/m^3])
    Returns compose_section's quantities plus I_na_x, I_na_y (k -> [mm^4]) and the shares
    s_x, s_y (k -> [-]).
    """
    out = compose_section(parts, materials)
    out["I_na_x"], out["I_na_y"], out["s_x"], out["s_y"] = {}, {}, {}, {}
    for k, p in parts.items():
        A = np.asarray(p["A_mm2"], dtype=float)
        Ix = np.asarray(p["Ix_mm4"], dtype=float) + A * (np.asarray(p["y_c_mm"]) - out["y_na_mm"])**2
        Iy = np.asarray(p["Iy_mm4"], dtype=float) + A * (np.asarray(p["x_c_mm"]) - out["x_na_mm"])**2
        out["I_na_x"][k], out["I_na_y"][k] = Ix, Iy
        out["s_x"][k] = materials[k][0] * Ix * MM4 / out["EIx_Nm2"]
        out["s_y"][k] = materials[k][0] * Iy * MM4 / out["EIy_Nm2"]
    return out


def shear_split(z, share, V, M):
    """
    Shear force carried by one part (METHODOLOGY_v3.md 2.7): V_k = s V - M ds/dz,
    with z [m], the part's stiffness share s, and the section's V [N] and M [N m] on z.
    """
    return share * V - M * np.gradient(share, z)


def integrate_console(eta, L_mm, comp, parts, materials, x_le_mm):
    """Console mass [kg], z_cg / L and x_cg [mm] from the composed section along eta (METHODOLOGY_v3.md 2.4)"""
    m_lin = comp["m_lin_kg_m"]
    mass_per_L = np.trapezoid(m_lin, eta)
    x_m = sum(materials[k][1] * np.asarray(p["A_mm2"]) * np.asarray(p["x_c_mm"]) for k, p in parts.items()) \
        * MM2 / m_lin
    return {"mass": mass_per_L * L_mm * 1e-3, "m_per_L_kg_m": mass_per_L,
            "z_cg_over_L": np.trapezoid(eta * m_lin, eta) / mass_per_L,
            "x_cg_mm": np.trapezoid((x_le_mm + x_m) * m_lin, eta) / mass_per_L}


def bending_response_v3(c_r_mm, L_mm, TR, geometry, materials, cl, cd=None, alpha_deg=0.0, velocity=None,
                        q_inf=None, load_factor=1.0, include_weight=True, point_loads=(), n_eta=201, eta=None,
                        chord=None, x_le=None, chord_align_factor=0.25, g=STANDARD_GRAVITY, rho_air=AIR_DENSITY):
    """
    Coupled bending of a console from the geometric part models (METHODOLOGY_v3.md 2.4 - 2.8).

    geometry: callable(part, name, eta) -> array, for every part in `materials` and every name
              of PART_SET (mm units); materials: part -> (E [Pa], rho [kg/m^3]);
    chord, x_le: callables eta -> [mm] (default: the straight-taper formulas);
    cl, cd: callables (eta, TR, AR, alpha_deg); point_loads: (eta_p, F [N]) along +y.

    Returns arrays along eta (loads, V, M, curvatures, w, u, the composed section, and per part
    sigma_max, V_y, V_x, tau_y, tau_x), the console totals and the peak stresses per part.
    """
    if q_inf is None:
        q_inf = 0.5 * rho_air * velocity**2
    eta = np.linspace(0.0, 1.0, n_eta) if eta is None else np.asarray(eta, dtype=float)
    L, c_r = L_mm * 1e-3, c_r_mm * 1e-3
    AR = 4 * L / (c_r * (1 + TR))
    z = L * eta
    c_mm = chord(eta) if chord is not None else c_r_mm * (1 - (1 - TR) * eta)
    x_le_mm = x_le(eta) if x_le is not None else chord_align_factor * c_r_mm * (1 - TR) * eta
    parts = {k: {name: np.asarray(geometry(k, name, eta), dtype=float) for name in PART_SET} for k in materials}
    comp = compose_section_v3(parts, materials)

    alpha = np.radians(alpha_deg)
    c_l = _eval_aero(cl, eta, TR, AR, alpha_deg)
    c_d = _eval_aero(cd, eta, TR, AR, alpha_deg) if cd is not None else np.zeros_like(eta)
    c_n = c_l * np.cos(alpha) + c_d * np.sin(alpha)
    c_c = c_d * np.cos(alpha) - c_l * np.sin(alpha)
    c = c_mm * 1e-3
    q_y = q_inf * c * c_n - (load_factor * g * comp["m_lin_kg_m"] if include_weight else 0.0)
    q_x = q_inf * c * c_c

    res = solve_cantilever(z, q_y, q_x, comp["EIx_Nm2"], comp["EIy_Nm2"], comp["EIxy_Nm2"],
                           point_loads=[(L * e, F) for e, F in point_loads])

    out = {"eta": eta, "z": z, "AR": AR, "chord_mm": c_mm, "x_le_mm": x_le_mm,
           "c_l": c_l, "c_d": c_d, "q_y": q_y, "q_x": q_x, **res,
           **{k: v for k, v in comp.items() if not isinstance(v, dict)},
           "w_tip": res["w"][-1], "w_tip_rel": res["w"][-1] / L, "u_tip": res["u"][-1],
           "lift": np.trapezoid(q_inf * c * c_l, z),
           **integrate_console(eta, L_mm, comp, parts, materials, x_le_mm),
           "parts": {}}

    for k, p in parts.items():
        E = materials[k][0]
        ## normal stress at the bounding-box corners (2.6); mm -> m in the lever arms
        corners = [(x, y) for x in (p["x_min_mm"], p["x_max_mm"]) for y in (p["y_min_mm"], p["y_max_mm"])]
        sig = np.array([-E * (res["kappa_w"] * (y - comp["y_na_mm"]) + res["kappa_u"] * (x - comp["x_na_mm"])) * 1e-3
                        for x, y in corners])
        sigma = sig[np.argmax(np.abs(sig), axis=0), np.arange(len(eta))]
        ## shear split and Jourawski's formula at the centroidal axes (2.7); N mm^3 / (mm^4 mm) = MPa
        V_y = shear_split(z, comp["s_x"][k], res["V_y"], res["M_x"])
        V_x = shear_split(z, comp["s_y"][k], res["V_x"], res["M_y"])
        with np.errstate(divide="ignore", invalid="ignore"):
            tau_y = np.where(p["b_mm"] > 0, V_y * p["Q_upper_mm3"] / (p["Ix_mm4"] * p["b_mm"]), np.nan) * MPA
            tau_x = np.where(p["h_mm"] > 0, V_x * p["Q_aft_mm3"] / (p["Iy_mm4"] * p["h_mm"]), np.nan) * MPA
        i_s = int(np.argmax(np.abs(sigma)))
        i_t = int(np.nanargmax(np.abs(tau_y))) if np.isfinite(tau_y).any() else 0
        out["parts"][k] = {
            "s_x": comp["s_x"][k], "s_y": comp["s_y"][k], "sigma": sigma, "V_y": V_y, "V_x": V_x,
            "tau_y": tau_y, "tau_x": tau_x,
            "max_sigma": sigma[i_s], "max_sigma_eta": eta[i_s],
            "max_tau_y": tau_y[i_t], "max_tau_y_eta": eta[i_t],
            "max_tau_x": np.nanmax(np.abs(tau_x)) if np.isfinite(tau_x).any() else np.nan,
        }

    return out
