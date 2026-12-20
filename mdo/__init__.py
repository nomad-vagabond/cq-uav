"""
mdo: multidisciplinary design optimization of a wing console (cquav).

Two interchangeable routes evaluate a design (routes.py):

    surrogate   SplineCloud geometry and aerodynamic meta-models (milliseconds per design)
    numerical   CadQuery sections and an AeroSandbox VLM (seconds per design)

both with the XFOIL polar surrogate, the viscous coupling, the trimmed load cases and the beam.

    from mdo import MDOConfig, build_analysis, run_study

    study = run_study(route="surrogate", objective="weighted", w_mass=0.5, n_front=9)
    study.table()

See mdo/README.md and `python -m mdo --help`.
"""

from .config import MDOConfig, FlightCondition, Mission, Requirements, Numerics, SolverSettings
from .design import DesignSpace, Variable, DEFAULT_VARIABLES, BASELINE_W1, planform
from .routes import build_analysis, ROUTES
from .problem import Evaluator, MDOProblem
from .objectives import make_objective, Mass, Drag, WeightedSum
from .constraints import default_constraints
from .solver import optimize, cross_polish, epsilon_front, archive_front
from .study import Study, run_study
from . import consoles
