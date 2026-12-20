"""
Configuration of an MDO study: flight condition, mission, requirements, numerics and solver settings.

The defaults reproduce the constants of doe/twospar_doe/wing_mdo_naca2412.ipynb. Every block is a
dataclass, so a study changes only what it needs:

    cfg = MDOConfig()
    cfg.flight.velocity = 30.0
    cfg.requirements.safety_factor = 2.0

or loads a JSON file with the same nesting (MDOConfig.from_dict / from_json).
"""

import json
from dataclasses import dataclass, field, asdict, fields, is_dataclass


@dataclass
class FlightCondition:
    velocity: float = 25.0          # airspeed [m/s]
    rho: float = 1.225              # air density [kg/m^3]
    nu: float = 1.46e-5             # kinematic viscosity of sea-level air [m^2/s]
    g: float = 9.80665              # gravitational acceleration [m/s^2]

    @property
    def q_inf(self):
        """dynamic pressure [Pa]"""
        return 0.5 * self.rho * self.velocity**2


@dataclass
class Mission:
    m_fixed: float = 8.0            # mass of everything but the wing (fuselage, payload, systems) [kg]
    n_maneuver: float = 2.5         # limit load factor of the strength constraints [-]
    n_deflection: float = 1.0       # load factor at which the tip deflection is limited [-]: 1 or n_maneuver
    alpha_max: float = 10.0         # highest usable angle of attack, a margin to stall [deg]

    @property
    def load_cases(self):
        """load case -> load factor; the drag is evaluated in "cruise" (n = 1)"""
        return {"cruise": 1.0, "maneuver": self.n_maneuver}

    @property
    def deflection_case(self):
        if self.n_deflection == 1.0:
            return "cruise"
        if self.n_deflection == self.n_maneuver:
            return "maneuver"
        raise ValueError("n_deflection must be 1 (cruise) or n_maneuver")


@dataclass
class Requirements:
    safety_factor: float = 1.5      # on the material strengths [-]
    w_tip_max: float = 0.05         # largest tip deflection over the console length, w_tip / L [-]
    re_min: float = 1e5             # lowest local Reynolds number: the lower edge of the XFOIL polars [-]


@dataclass
class Numerics:
    n_eta: int = 41                 # spanwise stations of the analysis (uniform in eta)

    ## surrogate route
    aero_table: bool = True         # tabulate the aerodynamic meta-models over (eta, TR, AR) once
    table_n_tr: int = 17            # table nodes along TR and AR (cubic interpolation between them)
    table_n_ar: int = 13

    ## XFOIL polars (both routes)
    polar_extrapolate: str = "linear"   # outside the polar domain: "linear", "clamp", "polynomial", "none"
    re_floor: float = 8e4               # below it the polars are read at re_floor

    ## numerical route: VLM (AeroSandbox), reduced to the meta-parameters as in meta-vlm
    vlm_airfoil: str = "naca2412"
    vlm_n_span: int = 40            # spanwise panels per half-wing (meta-vlm sweeps: 80)
    vlm_n_chord: int = 12           # chordwise panels (meta-vlm sweeps: 24)
    vlm_alphas: tuple = tuple(range(-20, 22, 2))   # angle-of-attack sweep of the meta-parameter fits [deg]
    vlm_alpha_norm: float = 6.0     # normalisation angle of clg*, cdi* [deg]
    vlm_edge_drop: int = 3          # strips dropped at the root and the tip before the fits (meta-vlm: 3)
    vlm_velocity: float = 50.0      # VLM reference speed [m/s] (the coefficients do not depend on it)

    ## numerical route: CadQuery sections
    cad_stations: int = 0           # 0: cut at every analysis station; n > 1: cut at n tip-graded stations
                                    # and interpolate (q / c^p, PCHIP) to the analysis stations
    cad_reference_length_mm: float = 1000.0   # the sections do not depend on L: one console per (c_r, TR, tf/c_r)
    cad_end_rel_tol: float = 1e-6


@dataclass
class SolverSettings:
    seed: int = 2026
    popsize: int = 15               # differential evolution
    maxiter: int = 80
    de_tol: float = 1e-6
    slsqp_eps: float = 1e-5         # finite-difference step in the unit design space
    slsqp_ftol: float = 1e-10
    slsqp_maxiter: int = 60         # polish after the global search
    polish_maxiter: int = 200       # cross-polish and epsilon-constraint runs
    feasibility_tol: float = 1e-6   # g >= -tol counts as feasible
    slsqp_stall: int = 0            # stop SLSQP after this many iterations without the best feasible J improving
    stall_tol: float = 1e-6         # by more than stall_tol (0: off; the numerical polish uses 4)


@dataclass
class MDOConfig:
    flight: FlightCondition = field(default_factory=FlightCondition)
    mission: Mission = field(default_factory=Mission)
    requirements: Requirements = field(default_factory=Requirements)
    numerics: Numerics = field(default_factory=Numerics)
    solver: SolverSettings = field(default_factory=SolverSettings)
    materials: dict = None          # part -> (E [Pa], rho [kg/m^3]); None: the console's defaults
    strengths: dict = None          # part -> {"sigma": [Pa], "tau": [Pa]}; None: the console's defaults

    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, d):
        cfg = cls()
        for f in fields(cls):
            if f.name not in d:
                continue
            current = getattr(cfg, f.name)
            if is_dataclass(current):
                known = {g.name for g in fields(current)}
                unknown = set(d[f.name]) - known
                if unknown:
                    raise KeyError(f"unknown {f.name} settings: {sorted(unknown)}")
                for k, v in d[f.name].items():
                    setattr(current, k, tuple(v) if isinstance(getattr(current, k), tuple) else v)
            else:
                setattr(cfg, f.name, d[f.name])
        return cfg

    @classmethod
    def from_json(cls, path):
        with open(path) as fh:
            return cls.from_dict(json.load(fh))

    def summary(self):
        f, m, r = self.flight, self.mission, self.requirements
        return (f"V = {f.velocity:g} m/s, q = {f.q_inf:.1f} Pa, m_fixed = {m.m_fixed:g} kg, n_man = {m.n_maneuver:g}, "
                f"SF = {r.safety_factor:g}, w_tip/L <= {100 * r.w_tip_max:g} % at n = {m.n_deflection:g}, "
                f"alpha <= {m.alpha_max:g} deg, Re_tip >= {r.re_min:.0e}")
