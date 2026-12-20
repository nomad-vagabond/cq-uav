"""
Spanwise aerodynamic meta-parameters of the inviscid wing (meta-vlm methodology): five
alpha-independent functions of eta for a planform (TR, AR),

    clg_norm         c*_l,Gamma    clg = 2 pi clg_norm sin(alpha - alpha_zero_lift)
    cdi_norm         c*_di         cdi = cd_min + cdi_norm cos(alpha - alpha_md) (sin alpha - sin alpha_md)^2
    alpha_zero_lift  [deg]
    alpha_min_drag   [deg]
    cd_min

    SurrogateAero   the SplineCloud models (eta, TR, AR), optionally tabulated for speed
    VlmAero         an AeroSandbox VLM sweep of the planform, reduced as meta-vlm does
                    (normalize_coefficients.py: fit_alpha_zero_lift, fit_alpha_min_drag, normalize_cambered)
"""

import re
import time
from collections import OrderedDict

import numpy as np
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator, UnivariateSpline
from scipy.optimize import brentq, minimize_scalar

from .geometry import load_splinecloud_model

META_PARAMETERS = ("clg_norm", "cdi_norm", "alpha_zero_lift", "alpha_min_drag", "cd_min")


class SurrogateAero:
    """SplineCloud meta-parameter models; tabulate(eta) builds a cubic table over (eta, TR, AR) for fast reads"""

    route = "surrogate"

    def __init__(self, ids, domain, n_tr=17, n_ar=13, extrapolate="polynomial"):
        self.ids, self.domain, self.extrapolate = ids, domain, extrapolate
        self.n_tr, self.n_ar = n_tr, n_ar
        self._models = None
        self.table = None             # (eta, {name: RegularGridInterpolator})
        self.use_table = True
        self.n_calls, self.time = 0, 0.0

    @property
    def models(self):
        if self._models is None:
            self._models = {k: load_splinecloud_model(uid, self.extrapolate) for k, uid in self.ids.items()}
        return self._models

    def direct(self, eta, TR, AR):
        eta = np.atleast_1d(np.asarray(eta, dtype=float))
        X = np.column_stack([eta, np.full_like(eta, TR), np.full_like(eta, AR)])
        return {k: self.models[k].eval(X) for k in META_PARAMETERS}

    def tabulate(self, eta):
        """tabulate the models at the stations eta over the (TR, AR) domain; returns the build time [s]"""
        t0 = time.perf_counter()
        eta = np.asarray(eta, dtype=float)
        tr = np.linspace(*self.domain["TR"], self.n_tr)
        ar = np.linspace(*self.domain["AR"], self.n_ar)
        E, T, A = np.meshgrid(eta, tr, ar, indexing="ij")
        X = np.column_stack([E.ravel(), T.ravel(), A.ravel()])
        self.table = (eta, {k: RegularGridInterpolator((eta, tr, ar), self.models[k].eval(X).reshape(E.shape),
                                                       method="cubic", bounds_error=False, fill_value=None)
                            for k in META_PARAMETERS})
        return time.perf_counter() - t0

    def table_error(self, n=20, seed=1):
        """largest error of the table over n random planforms, relative to each parameter's largest magnitude"""
        eta = self.table[0]
        rng, err = np.random.default_rng(seed), {k: 0.0 for k in META_PARAMETERS}
        for _ in range(n):
            TR, AR = rng.uniform(*self.domain["TR"]), rng.uniform(*self.domain["AR"])
            d, t = self.direct(eta, TR, AR), self._from_table(eta, TR, AR)
            for k in err:
                err[k] = max(err[k], float(np.abs(t[k] - d[k]).max() / np.abs(d[k]).max()))
        return err

    def _from_table(self, eta, TR, AR):
        X = np.column_stack([eta, np.full_like(eta, TR), np.full_like(eta, AR)])
        return {k: t(X) for k, t in self.table[1].items()}

    def meta_parameters(self, eta, TR, AR):
        t0 = time.perf_counter()
        eta = np.atleast_1d(np.asarray(eta, dtype=float))
        if self.use_table and self.table is not None and np.array_equal(eta, self.table[0]):
            out = self._from_table(eta, TR, AR)
        else:
            out = self.direct(eta, TR, AR)
        self.n_calls, self.time = self.n_calls + 1, self.time + time.perf_counter() - t0
        return out


## meta-vlm normalization (normalize_coefficients.py), with linear least-squares polynomial fits
def _r_squared(y, y_fit):
    ss_tot = np.sum((y - np.mean(y))**2)
    return 1.0 - np.sum((y - y_fit)**2) / ss_tot if ss_tot > 0 else 1.0


def _poly_fit(alphas, row, r2_threshold):
    """quartic if it fits within r2_threshold, else quadratic, else None"""
    for deg in (4, 2):
        p = np.polyfit(alphas, row, deg)
        if _r_squared(row, np.polyval(p, alphas)) >= r2_threshold:
            return p
    return None


def fit_alpha_zero_lift(clg_rows, alphas, r2_threshold=0.995):
    """zero-lift angle [deg] of every strip: the first upward zero crossing of its clg(alpha) polynomial"""
    out = np.full(len(clg_rows), np.nan)
    for i, row in enumerate(clg_rows):
        p = _poly_fit(alphas, row, r2_threshold)
        if p is None:
            raise ValueError(f"no polynomial fits clg(alpha) of strip {i} within R^2 = {r2_threshold}")
        cross = np.where(np.diff(np.sign(row)) > 0)[0]
        if len(cross) == 0:
            continue
        a, b = alphas[cross[0]], alphas[cross[0] + 1]
        f = lambda x: np.polyval(p, x)
        if f(a) * f(b) > 0:
            pad = 0.5 * (b - a)
            a, b = a - pad, b + pad
        out[i] = brentq(f, a, b)
    return out


def _min_of_poly(p, x_range):
    d, dd = np.polyder(p), np.polyder(p, 2)
    roots = np.roots(d)
    cand = [r.real for r in roots if abs(r.imag) < 1e-8 and x_range[0] <= r.real <= x_range[1] and np.polyval(dd, r.real) > 0]
    if cand:
        x = min(cand, key=lambda x: np.polyval(p, x))
        return x, np.polyval(p, x)
    res = minimize_scalar(lambda x: np.polyval(p, x), bounds=x_range, method="bounded")
    return res.x, res.fun


def fit_alpha_min_drag(cd_rows, alphas, r2_threshold=0.995):
    """angle [deg] and value of the minimum of every strip's cd(alpha)"""
    x_range = (alphas.min(), alphas.max())
    a_md, cd_min = np.empty(len(cd_rows)), np.empty(len(cd_rows))
    for i, row in enumerate(cd_rows):
        p = _poly_fit(alphas, row, r2_threshold)
        if p is not None:
            a_md[i], cd_min[i] = _min_of_poly(p, x_range)
        else:
            spline = UnivariateSpline(alphas, row, k=4, s=len(alphas) * 1e-7)
            res = minimize_scalar(spline, bounds=x_range, method="bounded")
            a_md[i], cd_min[i] = res.x, float(res.fun)
    return a_md, cd_min


def _is_symmetric_naca(name):
    m = re.match(r"naca(\d{2})\d{2}$", name.strip().lower())
    return bool(m) and m.group(1) == "00"


class VlmAero:
    """
    Meta-parameters of a planform from its own VLM sweep (AeroSandbox, the meta-vlm wing set-up:
    root chord 1 m, straight quarter-chord line, no twist, trailing legs along the body axis).

    The lattice is linear in the freestream: the vortex strengths are linear in (cos a, sin a) and the
    panel forces quadratic. Three solves therefore give the whole alpha sweep exactly; the strips are
    then reduced as meta-vlm does and interpolated to the requested stations. Results are cached by
    (TR, AR): the finite differences in c_r and tf/c_r reuse them.
    """

    route = "numerical"

    def __init__(self, airfoil="naca2412", n_span=40, n_chord=12, alphas=tuple(range(-20, 22, 2)),
                 alpha_norm=6.0, edge_drop=3, velocity=50.0, rho=1.225, r2_threshold=0.995, cache_size=64):
        self.airfoil_name, self.n_span, self.n_chord = airfoil, n_span, n_chord
        self.alphas = np.asarray(alphas, dtype=float)
        self.alpha_norm, self.edge_drop = alpha_norm, edge_drop
        self.velocity, self.rho, self.r2_threshold = velocity, rho, r2_threshold
        self._cache, self.cache_size = OrderedDict(), cache_size
        self._airfoil = None
        self.n_solves, self.time = 0, 0.0

    def _airplane(self, TR, AR):
        import aerosandbox as asb
        if self._airfoil is None:
            self._airfoil = asb.Airfoil(self.airfoil_name)
        c_r, c_t = 1.0, TR
        b = AR * c_r * (1 + TR) / 2
        root = asb.WingXSec(xyz_le=[0, 0, 0], chord=c_r, airfoil=self._airfoil)
        tip = asb.WingXSec(xyz_le=[0.25 * (c_r - c_t), b / 2, 0], chord=c_t, airfoil=self._airfoil)
        return asb.Airplane(wings=[asb.Wing(name="Wing", symmetric=True, xsecs=[root, tip])]), b

    def sweep(self, TR, AR):
        """strip eta and the clg(eta, alpha), cd(eta, alpha) tables of the half-wing (all strips)"""
        import aerosandbox as asb
        airplane, b = self._airplane(TR, AR)
        basis = np.array([self.alphas.min(), 0.5 * (self.alphas.min() + self.alphas.max()), self.alphas.max()])
        runs = []
        for a in basis:
            vlm = asb.VortexLatticeMethod(airplane=airplane, op_point=asb.OperatingPoint(velocity=self.velocity, alpha=a),
                                          spanwise_resolution=self.n_span, chordwise_resolution=self.n_chord,
                                          align_trailing_vortices_with_wind=False)
            vlm.run()
            runs.append(vlm)
        self.n_solves += len(basis)
        vlm = runs[0]
        r = np.radians(basis)
        quad = np.column_stack([np.cos(r)**2, np.cos(r) * np.sin(r), np.sin(r)**2])
        F_coef = np.einsum("ij,jnk->ink", np.linalg.inv(quad), np.stack([v.forces_geometry for v in runs]))
        G_coef = np.linalg.lstsq(np.column_stack([np.cos(r), np.sin(r)]), np.stack([v.vortex_strengths for v in runs]),
                                 rcond=None)[0]

        y = vlm.collocation_points[:, 1]
        y_strips, strip = np.unique(y, return_inverse=True)
        area = np.bincount(strip, vlm.areas)
        first = np.array([np.nonzero(strip == j)[0][0] for j in range(len(y_strips))])
        width = np.abs(vlm.front_right_vertices[first, 1] - vlm.front_left_vertices[first, 1])
        chord = area / width
        q_inf = 0.5 * self.rho * self.velocity**2
        half = y_strips > 0

        clg, cd = np.empty((half.sum(), len(self.alphas))), np.empty((half.sum(), len(self.alphas)))
        for j, a in enumerate(self.alphas):
            ra = np.radians(a)
            F = np.einsum("i,ink->nk", [np.cos(ra)**2, np.cos(ra) * np.sin(ra), np.sin(ra)**2], F_coef)
            Gam = G_coef[0] * np.cos(ra) + G_coef[1] * np.sin(ra)
            Fxw, _, _ = asb.OperatingPoint(velocity=self.velocity, alpha=a).convert_axes(
                F[:, 0], F[:, 1], F[:, 2], from_axes="geometry", to_axes="wind")
            drag = np.bincount(strip, -Fxw)          # wind axes: x upstream, so D = -F_x
            gamma = np.bincount(strip, Gam)
            clg[:, j] = (2 * gamma / (self.velocity * chord))[half]
            cd[:, j] = (drag / (q_inf * area))[half]
        return y_strips[half] / (b / 2), clg, cd

    def strip_parameters(self, TR, AR):
        """meta-parameters at the trusted strips (edge strips dropped): (eta_strips, {name: array})"""
        key = (round(float(TR), 12), round(float(AR), 12))
        if key in self._cache:
            self._cache.move_to_end(key)
            return self._cache[key]
        t0 = time.perf_counter()
        eta, clg, cd = self.sweep(TR, AR)
        k = self.edge_drop
        eta, clg, cd = (eta[k:-k], clg[k:-k], cd[k:-k]) if k else (eta, clg, cd)
        j = int(np.argmin(np.abs(self.alphas - self.alpha_norm)))
        if not np.isclose(self.alphas[j], self.alpha_norm):
            raise ValueError(f"alpha_norm = {self.alpha_norm} is not one of the swept angles")
        a, s_a = self.alpha_norm, np.sin(np.radians(self.alpha_norm))
        if _is_symmetric_naca(self.airfoil_name):
            a0 = a_md = cd_min = np.zeros(len(eta))
        else:
            a0 = fit_alpha_zero_lift(clg, self.alphas, self.r2_threshold)
            a_md, cd_min = fit_alpha_min_drag(cd, self.alphas, self.r2_threshold)
        f = {"clg_norm": clg[:, j] / (2 * np.pi * np.sin(np.radians(a - a0))),
             "cdi_norm": (cd[:, j] - cd_min) / (np.cos(np.radians(a - a_md)) * (s_a - np.sin(np.radians(a_md)))**2),
             "alpha_zero_lift": a0, "alpha_min_drag": a_md, "cd_min": cd_min}
        self._cache[key] = (eta, f)
        if len(self._cache) > self.cache_size:
            self._cache.popitem(last=False)
        self.time += time.perf_counter() - t0
        return eta, f

    def meta_parameters(self, eta, TR, AR):
        eta = np.atleast_1d(np.asarray(eta, dtype=float))
        eta_s, f = self.strip_parameters(TR, AR)
        return {k: PchipInterpolator(eta_s, v, extrapolate=True)(eta) for k, v in f.items()}
