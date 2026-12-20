"""
Design variables, the design space and the planform relations of a console.

A design is a dict {"AR", "TR", "c_r_mm", "tf_rel"}:

    AR      aspect ratio of the full wing, AR = b^2 / S = 4 L / (c_r (1 + TR))
    TR      taper ratio c_t / c_r
    c_r_mm  root chord [mm]
    tf_rel  front-spar thickness over the root chord, t_f / c_r

The optimizers work in the unit cube u in [0, 1]^n over the free variables; variables can be
fixed (DesignSpace(fixed={"TR": 0.3})) to study a subspace without touching the analysis.
"""

from dataclasses import dataclass

import numpy as np

DESIGN_VARIABLES = ("AR", "TR", "c_r_mm", "tf_rel")


@dataclass(frozen=True)
class Variable:
    name: str
    lower: float
    upper: float
    label: str = ""


## the domains of the meta-models (geometry: c_r 150-500 mm, TR 0.2-1, tf/cr 0.0025-0.02; aero: AR 6-12)
DEFAULT_VARIABLES = (
    Variable("AR", 6.0, 12.0, "AR"),
    Variable("TR", 0.2, 1.0, "TR"),
    Variable("c_r_mm", 150.0, 500.0, "$c_r$ [mm]"),
    Variable("tf_rel", 0.0025, 0.02, "$t_f/c_r$"),
)

## W1 of the wing study (wing_study_naca2412.ipynb): the reference of the normalised objectives
BASELINE_W1 = {"AR": 9.0, "TR": 0.3, "c_r_mm": 397.229, "tf_rel": 0.005}


class DesignSpace:
    """Free variables with bounds, plus fixed values; maps the unit cube to designs and back"""

    def __init__(self, variables=DEFAULT_VARIABLES, fixed=None):
        fixed = dict(fixed or {})
        self.fixed = fixed
        self.variables = tuple(v for v in variables if v.name not in fixed)
        self.names = tuple(v.name for v in self.variables)
        missing = set(DESIGN_VARIABLES) - set(self.names) - set(fixed)
        if missing:
            raise ValueError(f"design variables without bounds or a fixed value: {sorted(missing)}")
        self.lower = np.array([v.lower for v in self.variables])
        self.upper = np.array([v.upper for v in self.variables])

    @property
    def dim(self):
        return len(self.variables)

    @property
    def unit_bounds(self):
        return [(0.0, 1.0)] * self.dim

    def to_design(self, u):
        x = self.lower + np.asarray(u, dtype=float) * (self.upper - self.lower)
        return {**self.fixed, **{k: float(v) for k, v in zip(self.names, x)}}

    def to_unit(self, design):
        return (np.array([design[k] for k in self.names], dtype=float) - self.lower) / (self.upper - self.lower)

    def labels(self):
        return {v.name: v.label or v.name for v in self.variables}

    def contains(self, design, tol=1e-9):
        u = self.to_unit(design)
        return bool(np.all(u >= -tol) and np.all(u <= 1 + tol))

    def __repr__(self):
        free = ", ".join(f"{v.name} in [{v.lower:g}, {v.upper:g}]" for v in self.variables)
        fixed = ", ".join(f"{k} = {v:g}" for k, v in self.fixed.items())
        return f"DesignSpace({free}{'; fixed: ' + fixed if fixed else ''})"


def planform(AR, TR, c_r_mm):
    """console length L [mm] and wing area S (both consoles) [m^2]"""
    L_mm = AR * c_r_mm * (1 + TR) / 4
    return L_mm, L_mm * c_r_mm * (1 + TR) * 1e-6


def local_chord(eta, c_r_mm, TR):
    """straight taper [mm]"""
    return c_r_mm * (1 - (1 - TR) * np.asarray(eta, dtype=float))
