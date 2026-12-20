# mdo: wing-console MDO with surrogate or numerical models

The Python counterpart of `doe/twospar_doe/wing_mdo_naca2412.ipynb`. For a given flight condition and
materials, it finds the wing of lowest mass and drag in the design space (AR, TR, $c_r$, $t_f/c_r$)
under strength, tip-deflection, lift-capability and tip-Reynolds constraints. It has the same
assumptions, constants and W1 baseline as the notebook.

Each design can be evaluated along one of two **routes**:

| | `surrogate` | `numerical` |
|---|---|---|
| Section geometry | SplineCloud part models $(\eta, c_r, \mathrm{TR}, t_f/c_r)$ | CadQuery console cut at every station |
| Inviscid aerodynamics | SplineCloud meta-parameters $(\eta, \mathrm{TR}, \mathrm{AR})$, tabulated | AeroSandbox VLM, reduced to the same meta-parameters |
| Viscous correction | XFOIL polar surrogate | XFOIL polar surrogate |
| Trim, load cases, beam, stresses | shared | shared |
| Time per design | about 15 ms | about 7 s (CAD about 5.4 s, VLM about 1 s, one CPU) |

The five meta-parameters are the interface between the two aerodynamic models: $c^*_{l,\Gamma}$,
$c^*_{di}$, $\alpha_0$, $\alpha_{md}$ and $c_{d,\min}$. The numerical route runs meta-vlm's own
pipeline at the design's planform: an α sweep from −20° to 20°, the polynomial fits, and the
normalisation at 6°. It uses the fact that the lattice is linear in the freestream, so three
VLM solves give the whole α sweep exactly. The difference between the routes is therefore exactly
what the surrogates replace.

## Run

From the repository root, with the project environment:

```bash
# surrogate study: w_m = 0.5 optimum, lightest wing, least drag, 9-point Pareto front (about 8 min)
python -m mdo optimize --out results/mdo/surrogate

# one design, on both routes
python -m mdo evaluate --design AR=10.15,TR=0.2,c_r_mm=384.3,tf_rel=0.01234 --compare

# benchmark: surrogate study, both routes on its key designs, numerical SLSQP warm-started at the optimum
python -m mdo benchmark --out results/mdo/benchmark

# other objectives and requirements
python -m mdo optimize --objective mass --no-anchors --safety-factor 2 --velocity 30
python -m mdo optimize --config my_study.json
```

Use `python -m mdo <command> --help` to see all options.

## Python API

```python
from mdo import MDOConfig, run_study
from mdo.benchmark import run_benchmark
from mdo import plotting

cfg = MDOConfig()
cfg.flight.velocity = 25.0
cfg.requirements.safety_factor = 1.5

study = run_study(route="surrogate", config=cfg, objective="weighted", w_mass=0.5, n_front=9)
study.table()                                  # baseline and optima: design, performance, constraint use
plotting.process_plot(study.results[study.main_name], study.baseline)
plotting.pareto_plot(study)

bench = run_benchmark(study)                   # numerical route on the key designs, polish of the optimum
bench.table, bench.polish
```

To build a custom problem, start from `setup_study()`, which gives the analysis, the evaluator, the
baseline and the main problem:

```python
from mdo.study import setup_study, run_study
from mdo.design import DesignSpace, DEFAULT_VARIABLES
from mdo.constraints import UpperBound
from mdo.objectives import WeightedSum, Mass, Drag, Span

study = setup_study(
    objective=WeightedSum([(Mass(), 0.4), (Drag(), 0.4), (Span(), 0.2)]),     # normalised by the baseline
    extra_constraints=[UpperBound("b", 2.4, "span <= 2.4 m")],
    space=DesignSpace(DEFAULT_VARIABLES, fixed={"TR": 0.3}),                  # optimise AR, c_r, t_f/c_r only
)
study = run_study(study=study, anchors=False)
```

## Layout

| Module | Content |
|---|---|
| `config.py` | `MDOConfig`: `FlightCondition`, `Mission`, `Requirements`, `Numerics`, `SolverSettings`, materials and strengths (JSON round trip) |
| `design.py` | design variables, `DesignSpace` (bounds, fixed variables, unit-cube scaling), the W1 baseline, planform relations |
| `consoles/` | console families (`ConsoleSpec`): parts, materials, strengths, failure criteria, SplineCloud ids, CadQuery builder, VLM airfoil. `twospar_naca2412` is registered. |
| `models/` | `geometry` (SplineCloud / CadQuery), `aero` (SplineCloud / VLM meta-parameters), `polars`, `viscous` (coupling), `beam` (section composition, cantilever, stresses) |
| `routes.py` | `build_analysis(route, console, config)`; mixed routes such as `geometry="cad", aero="surrogate"` |
| `analysis.py` | `WingAnalysis.evaluate(design)`: mass, trimmed load cases, drag, deflection, peak stresses |
| `objectives.py` | `Mass`, `Drag`, `ProfileDrag`, `InverseLD`, `Span`, `WeightedSum`; `make_objective(name)` |
| `constraints.py` | `Strength`, `TipDeflection`, `LiftCapability`, `MinTipReynolds`, `UpperBound`, `LowerBound`; `default_constraints` |
| `problem.py` | `Evaluator` (cached, logged, shared) and `MDOProblem` (objective and constraints, $g = 1 - u \ge 0$) |
| `solver.py` | `optimize` (DE + SLSQP, or SLSQP from a start), `cross_polish`, `epsilon_front`, `archive_front` |
| `study.py` | `setup_study` / `run_study`: the notebook workflow; `Study.table()` and `Study.save()` |
| `benchmark.py` | `compare_routes`, `polish_numerically`, `run_benchmark` |
| `plotting.py` | process, design comparison, spanwise, Pareto and benchmark figures |

## Extending

- **Another console family.** Write a `ConsoleSpec` with its parts, materials, strengths, criteria,
  SplineCloud ids, CadQuery builder and VLM airfoil, and `consoles.register(spec)` it. The
  geometry models must return the part model set `models.geometry.PART_SET` for every part.
- **Another objective.** Subclass `objectives.Objective` (`value(evaluation)`), or wrap any entry of
  the evaluation in `Quantity(key)`. `objectives.register(name, factory)` makes it available to
  the CLI.
- **Another constraint.** Subclass `constraints.Constraint` and implement `use(evaluation)` (1 means
  active). Pass it in `extra_constraints`, or in place of `default_constraints`.
- **Another design space.** Pass `DesignSpace(variables, fixed=...)`.

## Numerics of the numerical route

- **VLM resolution.** The default is 40 × 12 panels: three solves in about 1.3 s, cached by
  (TR, AR). meta-vlm's own sweeps use 80 × 24 (`--vlm-resolution 80 24`), which takes about
  2–3 min per planform. At 80 × 24 the reduction reproduces the SplineCloud meta-parameters at
  the meta-vlm training planforms to within 0.1–2 %. At 40 × 12, the local differences reach
  2–6 % near the root and the tip, and the integrated drag differs by about 0.3 %.
- **CAD stations.** One console is built per $(c_r, \mathrm{TR}, t_f/c_r)$ at a reference length
  (the sections do not depend on $L$) and cut at every analysis station. With
  `--cad-stations N`, it is cut at N tip-graded stations and interpolated as $q / c^p$, which is
  faster but approximate.
- **Gradients.** The numerical SLSQP uses a finite-difference step of $10^{-4}$ in the unit
  space (`--eps`); the responses are smooth at that step. Each SLSQP iteration costs one CAD build
  per perturbed geometric variable and one VLM sweep per perturbed planform, about 30 s. The trim
  and the viscous coupling converge to about $10^{-9}$, so the polish stops at
  `--ftol 1e-7`, not at the much tighter tolerance of the surrogate route.
- **CPU pinning.** OpenCascade's worker threads busy-wait during the section cuts. On a
  multi-core machine they spend several times the useful CPU time in the kernel and slow the cuts
  down (about 7 s against 5.4 s pinned). The CLI therefore pins the process to one CPU whenever
  the numerical route runs (`--cpus`): it pins the process and restarts the command, so that
  numpy also sizes its thread pool to one CPU. Run scripts that use the Python API under
  `taskset -c 0 python my_study.py`.
