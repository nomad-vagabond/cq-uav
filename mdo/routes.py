"""
Routes: which models evaluate the geometry and the aerodynamics of a design.

    "surrogate"   SplineCloud part geometry + SplineCloud aerodynamic meta-parameters (tabulated)
    "numerical"   CadQuery sections + AeroSandbox VLM reduced to the meta-parameters

Both routes share the XFOIL polar surrogate, the viscous coupling, the trim, the beam, the
objectives and the constraints, so their difference is exactly what the surrogates replace.
Mixed routes isolate one discipline: build_analysis(geometry="cad", aero="surrogate").
"""

from . import consoles
from .analysis import WingAnalysis
from .config import MDOConfig
from .models import CadGeometry, SurrogateAero, SurrogateGeometry, SurrogatePolars, VlmAero

ROUTES = {"surrogate": ("surrogate", "surrogate"), "numerical": ("cad", "vlm")}


def build_analysis(route="surrogate", console="twospar_naca2412", config=None, geometry=None, aero=None):
    """WingAnalysis of a route; geometry ("surrogate" | "cad") and aero ("surrogate" | "vlm") override its models"""
    if route not in ROUTES:
        raise KeyError(f"unknown route {route!r}: {list(ROUTES)}")
    spec, config = consoles.get(console), config or MDOConfig()
    nm = config.numerics
    geometry, aero = geometry or ROUTES[route][0], aero or ROUTES[route][1]

    if geometry == "surrogate":
        geo = SurrogateGeometry(spec)
    elif geometry == "cad":
        geo = CadGeometry(spec, nm)
    else:
        raise KeyError(f"unknown geometry model {geometry!r}: 'surrogate' or 'cad'")

    if aero == "surrogate":
        aer = SurrogateAero(spec.aero_models, spec.aero_domain, nm.table_n_tr, nm.table_n_ar)
    elif aero == "vlm":
        aer = VlmAero(nm.vlm_airfoil or spec.vlm_airfoil, nm.vlm_n_span, nm.vlm_n_chord, nm.vlm_alphas,
                      nm.vlm_alpha_norm, nm.vlm_edge_drop, nm.vlm_velocity)
    else:
        raise KeyError(f"unknown aerodynamic model {aero!r}: 'surrogate' or 'vlm'")

    name = route if ROUTES[route] == (geometry, aero) else f"{geometry} geometry + {aero} aero"
    return WingAnalysis(spec, geo, aer, SurrogatePolars(spec.polar_models, nm.polar_extrapolate), config, name)
