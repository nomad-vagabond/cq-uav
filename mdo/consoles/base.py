"""
Console specification: everything about one wing-console family that the analysis needs.

A console family (structure, airfoil, materials) supplies

- its structural parts, their materials and strengths, and the failure criteria checked per part;
- the SplineCloud models of the surrogate route: part geometry (eta, c_r, TR, tf/c_r),
  aerodynamic meta-parameters (eta, TR, AR) and the XFOIL polars of its airfoil (alpha, Re);
- a CadQuery builder for the numerical route, and the airfoil the VLM uses.

Register a new family with consoles.register(spec); the routes pick it up by name.
"""

from dataclasses import dataclass, field
from typing import Callable

## failure criteria a part can be checked for; the analysis evaluates all of them for every part
STRESS_KINDS = {"sigma": "σ", "tau": "τ", "von_mises": "von Mises"}


@dataclass
class ConsoleSpec:
    name: str
    description: str
    parts: dict                     # part -> label, e.g. {"front": "front spar", ...}
    criteria: dict                  # part -> stress kinds checked, e.g. {"front": ("sigma", "tau"), "foam": ("von_mises",)}
    materials: dict                 # part -> (E [Pa], rho [kg/m^3])
    strengths: dict                 # part -> {"sigma": [Pa], "tau": [Pa]}; von Mises is checked against "sigma"
    geometry_models: dict           # (part, PART_SET name) -> SplineCloud id; ("chord", None) optional
    aero_models: dict               # meta-parameter name -> SplineCloud id (inputs eta, TR, AR)
    polar_models: dict              # {"cl": id, "cd0": id}: XFOIL polars of the airfoil (inputs alpha_2D [deg], Re)
    build_cad: Callable = None      # (c_r_mm, TR, tf_rel, L_mm) -> console with .length and .structural_parts()
    cad_parts: dict = None          # CAD part name -> part
    vlm_airfoil: str = "naca2412"   # AeroSandbox airfoil name of the VLM (camber line)
    geometry_domain: dict = field(default_factory=dict)   # c_r_mm, TR, tf_rel -> (lo, hi) of the geometry models
    aero_domain: dict = field(default_factory=dict)       # TR, AR -> (lo, hi) of the aerodynamic models

    def part_label(self, part):
        return self.parts[part]

    def stress_label(self, part, kind):
        return f"{self.parts[part]}: {STRESS_KINDS[kind]}"
