"""
Two-spar console with an XPS foam core, NACA 2412 (the v3 DoE, results/v3_naca2412).

Plywood front and rear spars at 25 % and 70 % of the local chord, rear-spar thickness half the
front one, constant spar thickness along the span, straight quarter-chord line.
"""

from cquav.constants import PLYWOOD, XPS_FOAM

from ..models.geometry import PART_SET
from .base import ConsoleSpec

## plywood (E 7 GPa, rho 640 kg/m^3, sigma 34 MPa) and XPS foam (E 25 MPa, rho 30 kg/m^3)
PLYWOOD_E, PLYWOOD_RHO, PLYWOOD_SIGMA = PLYWOOD.tensile_modulus, PLYWOOD.density, PLYWOOD.tensile_strength
XPS_E, XPS_RHO = XPS_FOAM.tensile_modulus, XPS_FOAM.density

## SplineCloud collection of the v3 NACA 2412 part models (wing_study_naca2412.ipynb, section 2)
_IDS = {
    "local_chord": "hsf_lxxGzxBPIzV5",

    "A_foam": "hsf_197VyeKPJGvT", "xc_foam": "hsf_f5oJkLkenpUJ", "yc_foam": "hsf_SYNQtRTkJQX8",
    "Ix_foam": "hsf_0e4NL7vecntG", "Iy_foam": "hsf_DVSVhkPMd4mo", "Ixy_foam": "hsf_qeBrWgxBaCU8",
    "Qup_foam": "hsf_HYUGmWnepUkc", "Qaft_foam": "hsf_lJH2houCn5c6",
    "xmin_foam": "hsf_RqjHdlo2ICDN", "xmax_foam": "hsf_jgSw0aQ5G53Q",
    "ymin_foam": "hsf_7OfDLCb5nlrD", "ymax_foam": "hsf_BfJqFPGmV9jI",
    "b_foam": "hsf_BZxQm2Gu5Ryl", "h_foam": "hsf_VO7gjHdURnLA",

    "A_front_spar": "hsf_u3akF93Yxbha", "xc_front_spar": "hsf_TUZ7pVs7F8kb", "yc_front_spar": "hsf_isukqIFjEyzi",
    "Ix_front_spar": "hsf_IL56eSHOzw2W", "Iy_front_spar": "hsf_3wa7rxhmvptP", "Ixy_front_spar": "hsf_yKUp4BLNnRxp",
    "Qup_front_spar": "hsf_ycr2t0kzXNNj", "Qaft_front_spar": "hsf_WbhJHaHXfVwt",
    "xmin_front_spar": "hsf_ecFeTLyRUeVj", "xmax_front_spar": "hsf_I7sN21RdKwRy",
    "ymin_front_spar": "hsf_RlByd4j1OGa3", "ymax_front_spar": "hsf_UU0jZawN75Fa",
    "b_front_spar": "hsf_e7mdObU12HCs", "h_front_spar": "hsf_YaMIe0SUKStW",

    "A_rear_spar": "hsf_cbJLSxeKXMlo", "xc_rear_spar": "hsf_TuxAQZCASm80", "yc_rear_spar": "hsf_2VDLe5XsKdyS",
    "Ix_rear_spar": "hsf_OdLwMDoAAwjh", "Iy_rear_spar": "hsf_p02jjzlLOpry", "Ixy_rear_spar": "hsf_j7xNeVhCztXj",
    "Qup_rear_spar": "hsf_8nGgyJ0EFoCc", "Qaft_rear_spar": "hsf_LAGTiEYbJRWv",
    "xmin_rear_spar": "hsf_RBBxT4vaT3jU", "xmax_rear_spar": "hsf_qgJS4hXxHYkB",
    "ymin_rear_spar": "hsf_iqseYVTWVUld", "ymax_rear_spar": "hsf_axW3vWKzW1D5",
    "b_rear_spar": "hsf_NDsUXw1JK7SE", "h_rear_spar": "hsf_TuYUvN7M3vgJ",
}
_QUANTITY_KEYS = {"A_mm2": "A", "x_c_mm": "xc", "y_c_mm": "yc", "Ix_mm4": "Ix", "Iy_mm4": "Iy", "Ixy_mm4": "Ixy",
                  "x_min_mm": "xmin", "x_max_mm": "xmax", "y_min_mm": "ymin", "y_max_mm": "ymax",
                  "Q_upper_mm3": "Qup", "b_mm": "b", "Q_aft_mm3": "Qaft", "h_mm": "h"}
_PART_KEYS = {"front": "front_spar", "rear": "rear_spar", "foam": "foam"}

GEOMETRY_MODELS = {(part, q): _IDS[f"{_QUANTITY_KEYS[q]}_{suffix}"]
                   for part, suffix in _PART_KEYS.items() for q in PART_SET}
GEOMETRY_MODELS[("chord", None)] = _IDS["local_chord"]

## meta-vlm NACA 2412 meta-parameters (eta, TR, AR) and XFOIL NACA 2412 polars (alpha_2D [deg], Re)
AERO_MODELS = {
    "clg_norm": "hsf_BDlTr8QPDkB4",
    "cdi_norm": "hsf_HqJ7e1yED0T5",
    "alpha_zero_lift": "hsf_fUU3h28Ri0c8",
    "alpha_min_drag": "hsf_ImFDxUGZ8oPL",
    "cd_min": "hsf_0PnX3wxTM5YE",
}
POLAR_MODELS = {"cl": "srf_1Q0brY53jaDW", "cd0": "srf_ZzgZANGFNngl"}

## the DoE family constants (run_doe_v2.StudyConfigV2)
AIRFOIL_GROUP, AIRFOIL_NAME = "NACA 4 digit airfoils", "NACA 2412 (naca2412-il)"
TR_OVER_TF, X_CH_FRONT, X_CH_REAR, CHORD_ALIGN_FACTOR = 0.5, 0.25, 0.70, 0.25

_AIRFOIL = None


def build_cad(c_r_mm, TR, tf_rel, L_mm):
    """CadQuery console of the DoE family (geometry only)"""
    global _AIRFOIL
    from cquav.wing.airfoil import Airfoil, load_airfoils_collection
    from cquav.wing.twospar_console import TwoSparWingConsole

    if _AIRFOIL is None:
        _AIRFOIL = Airfoil(load_airfoils_collection()[AIRFOIL_GROUP][AIRFOIL_NAME])
    t_front = tf_rel * c_r_mm
    return TwoSparWingConsole(
        None, None, _AIRFOIL,
        span=2 * L_mm, root_chord=c_r_mm, taper_ratio=TR,
        sweep_angle=None, chord_align_factor=CHORD_ALIGN_FACTOR,
        front_spar_rel_position=X_CH_FRONT, front_spar_thickness=t_front,
        rear_spar_rel_position=X_CH_REAR, rear_spar_thickness=TR_OVER_TF * t_front,
        shell_thickness=None,
        materials={"spar": PLYWOOD, "foam": XPS_FOAM},
    )


TWOSPAR_NACA2412 = ConsoleSpec(
    name="twospar_naca2412",
    description="two plywood spars (25 % and 70 % chord, t_r = t_f / 2) in an XPS foam core, NACA 2412",
    parts={"front": "front spar", "rear": "rear spar", "foam": "foam"},
    criteria={"front": ("sigma", "tau"), "rear": ("sigma", "tau"), "foam": ("von_mises",)},
    materials={"front": (PLYWOOD_E, PLYWOOD_RHO), "rear": (PLYWOOD_E, PLYWOOD_RHO), "foam": (XPS_E, XPS_RHO)},
    ## typical strengths: plywood panel shear ~3 MPa; XPS ~30 kg/m^3: ~0.3 MPa, shear ~0.2 MPa
    strengths={"front": {"sigma": PLYWOOD_SIGMA, "tau": 3.0e6}, "rear": {"sigma": PLYWOOD_SIGMA, "tau": 3.0e6},
               "foam": {"sigma": 0.30e6, "tau": 0.20e6}},
    geometry_models=GEOMETRY_MODELS,
    aero_models=AERO_MODELS,
    polar_models=POLAR_MODELS,
    build_cad=build_cad,
    cad_parts={"front_spar": "front", "rear_spar": "rear", "foam": "foam"},
    vlm_airfoil="naca2412",
    geometry_domain={"c_r_mm": (150.0, 500.0), "TR": (0.2, 1.0), "tf_rel": (0.0025, 0.02)},
    aero_domain={"TR": (0.2, 1.0), "AR": (6.0, 12.0)},
)
