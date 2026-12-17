# Full-factorial study: two-spar wing console section rigidity and mass

Status: **done; superseded by [`METHODOLOGY.md`](METHODOLOGY.md)**.

This document is the history of the first study: the full-factorial run over S × TR × AR × τ,
the library fixes (Phase 0) and the findings (section 10). These findings showed that S and AR
do not change the dimensionless results, and that every section is a function of
τ_loc = t/c only. The DoE was restructured on that basis (METHODOLOGY.md):

- `run_doe.py` now runs three stages: `sections`, `spanwise` and `check`;
- `datasets.py` writes the SplineCloud datasets;
- `coupling.py` couples the structural surrogates with the aerodynamic ones.

The results of the first run, with its figures and tables, are kept in
`results/archive/full_factorial_v1/`. The file layout and the code outline in section 8
describe that first run.

## 1. Goal

Find how **taper ratio**, **aspect ratio**, **relative spar thickness** and **wing area**
drive the **spanwise bending rigidity** and **mass** of a `TwoSparWingConsole`. The study
uses geometric properties only:

- **EI(η)**: the equivalent bending rigidity of the whole cross-section (both spars + foam)
  as a function of the relative span coordinate η. It is built from Young's moduli and
  second moments of area about the section's common (modulus-weighted) neutral axis.
- **m′(η)**: the mass per unit span at each station.
- **mass**: from CAD volumes and material densities.

No loads, no aerodynamics. The curves are the raw material for a surrogate model later.
The stored section properties are also enough for a later stress analysis under any
bending moments (section 5.1).

## 2. Relative spar thickness

The main (front) spar thickness is given relative to the **root chord**:

```
τ = t_front / c_r        t_rear = 0.5 · t_front
```

**Why the root chord.** The spar is a constant-thickness plate along the span, and the
root is where the bending moment and the spar's structural role are largest. With
τ = t / c_r, the root section has the same shape for every S, AR and TR: the same
spar-to-section proportions. Only the spanwise distribution changes with TR and AR, which
is exactly what the study should isolate. The spar width relative to the local chord grows
towards the tip as τ / (TR·(1 − (1 − TR)·η)) and reaches τ / TR there.

The alternative base was the mean geometric chord c̄ = S / b = √(S / AR). It makes t
independent of TR, but then TR changes the root section's proportions too, and two
effects get mixed.

**Levels:** τ = **0.25, 0.5, 1.0, 1.5, 2.0 %** of c_r.

- **Anchor:** on the current notebook design (c_r = 358 mm) the old absolute levels of
  1–8 mm are 0.28–2.2 %. The τ range covers the same designs.
- **Upper bound:** τ = 2 % on a TR 0.2 console is a front spar 10 % of the tip chord wide.
  That is about the airfoil's depth at 25 % chord (11.9 % c for NACA 4412), so it is
  already a plank at the tip. Going higher makes little structural sense.
- **Lower bound:** τ = 0.25 % is a thin web (0.6–1.5 mm on the root chords of this
  study, section 4). It shows where the foam dominates EI.
- **Spacing:** the levels are denser at the thin end, where the balance between foam and
  spar in EI_x shifts fastest.

**Rear spar.** t_rear = 0.5 · t_front, a fixed design decision. The rear spar's relative
thickness is therefore 0.125–1.0 % of c_r.

### 2.1 Consequence: wing area becomes a pure scale factor

With τ relative to c_r, AR and TR fixed, the **whole console is geometrically similar**
for every S: every length, spar thickness included, scales with λ = √S. Both materials
are fixed, so:

```
EI(η) ∝ λ⁴ = S²        m′(η) ∝ λ² = S        console mass ∝ λ³ = S^1.5
```

The dimensionless results are identical for all areas:

```
EI_x / (E_foam · c_r⁴)      m′ / (ρ_foam · c_r²)      m / (ρ_foam · c_r³)
```

So in theory varying S adds no information, only a known scaling.

**Decision: run the full factorial grid** S × TR × AR × τ = 5 × 5 × 4 × 5 =
**500 configurations** (~10 min). The four extra areas serve as a complete numerical
check of the similarity: every (TR, AR, τ) must give the same dimensionless outputs
(5.3) at all five areas.

**Option for later: reduced design.** If the similarity holds, later studies (more
levels, other airfoils or materials) can drop S as a factor:

- **Main grid** at one reference area **S_ref = 0.75 m²**: TR × AR × τ = 5 × 4 × 5 =
  100 configurations.
- **Scaling check** at S = 0.25 and 1.25 m² on the 8 (TR, AR, τ) corner points: 16 more
  builds, which must reproduce the S² / S^1.5 scaling to numerical precision.
- Any configuration at any area is then obtained by scaling.

`run_doe.py` supports both designs through `StudyConfig` (section 8).

## 3. Factors and levels

| Factor | Symbol | Levels | Count |
|---|---|---|---|
| Taper ratio | TR | 0.2, 0.4, 0.6, 0.8, 1.0 | 5 |
| Aspect ratio | AR | 6, 8, 10, 12 | 4 |
| Front spar thickness / root chord | τ | 0.25, 0.5, 1.0, 1.5, 2.0 % | 5 |
| Wing area (whole wing, both consoles) | S | 0.25, 0.5, 0.75, 1.0, 1.25 m² | 5 |

Planform from the factors: span b = √(AR·S), semispan L = b/2,
root chord c_r = 2S / ((1+TR)·b), tip chord c_t = TR·c_r.
Then t_front = τ·c_r and t_rear = 0.5·τ·c_r.

## 4. Fixed setup

| Item | Value | Note |
|---|---|---|
| Airfoil | NACA 4412, root = tip | |
| Twist, dihedral | 0°, 0° | |
| Planform | **straight quarter-chord line** (`sweep_angle=None`, `chord_align_factor=0.25`) | The front spar is a straight beam perpendicular to the root |
| Front (main) spar | **centred at 25 % chord**, thickness τ·c_r | Full-depth vertical web: a rectangle cut by the airfoil loft |
| Rear spar | centred at 70 % chord, thickness **0.5 × front** | |
| Shell, cut-outs | none | No shell, no ailerons, flaps or servo bays |
| Fuselage offset | 0 | η = 0 at the console root, η = 1 at the tip |
| Materials | defined in `cquav/constants.py` (section 6) | |

Planform ranges over the whole grid:

| | min | max |
|---|---|---|
| Span b | 1.22 m (S 0.25, AR 6) | 3.87 m (S 1.25, AR 12) |
| Root chord | 144 mm (S 0.25, AR 12, TR 1.0) | 761 mm (S 1.25, AR 6, TR 0.2) |
| Tip chord | 48 mm (S 0.25, AR 12, TR 0.2) | 456 mm (S 1.25, AR 6, TR 1.0) |
| Front spar thickness | 0.36 mm (τ 0.25 %, c_r 144) | 15.2 mm (τ 2 %, c_r 761) |
| Rear spar thickness | 0.18 mm | 7.6 mm |

The thinnest spars (below ~1 mm) are not real plywood sheets, but they are valid points
of the dimensionless design space.

**The tightest corner is TR 0.2 / τ 2 %, at any AR and S** (by similarity):

- front spar: 10 % of the tip chord wide, about 11.9 % deep;
- rear spar: 5 % of the tip chord wide, 7.3 % deep.

The geometry is valid, but the OCC booleans on thin pieces may fail near the tip. Any
failure is recorded with its status and does not stop the run (section 8).

## 5. What is computed

### 5.1 Equivalent section rigidity EI(η)

At each station η the console is cut by the plane z = η · L. The cut is parallel to the
root, i.e. perpendicular to the straight front spar. It gives one face per component
piece: 2 spar faces and 3 foam faces, since the spars split the foam.

For every face *k*, OCC `GProp` gives:

- area A_k;
- centroid (x_k, y_k);
- second moments I_x,k, I_y,k and product I_xy,k about its own centroid.

With E_k the Young's modulus of the face's material:

```
modulus-weighted centroid   x_na = Σ E_k A_k x_k / Σ E_k A_k
                            y_na = Σ E_k A_k y_k / Σ E_k A_k
flapwise rigidity           EI_x  = Σ E_k (I_x,k  + A_k (y_k − y_na)²)
chordwise rigidity          EI_y  = Σ E_k (I_y,k  + A_k (x_k − x_na)²)
product rigidity            EI_xy = Σ E_k (I_xy,k + A_k (x_k − x_na)(y_k − y_na))
```

This is the transformed-section method (parallel-axis theorem about the common neutral
axis). It replaces the class's current approach, in which every spar uses its own
centroidal axis and the foam enters only through a stiffness ratio.

Bending under lift is about the chordwise x axis, so **EI_x is the primary output**.

**Why EI_y and EI_xy are kept (stress analysis).** The section is not symmetric: the
airfoil is cambered and the spars sit at different depths. Its principal axes are
therefore slightly rotated from x/y, and EI_xy ≠ 0. With all three rigidities and the
centroid stored, the axial stress at any point (x, y) of material k is known for any
pair of bending moments M_x (from lift) and M_y (from drag or in-plane loads). This is
the unsymmetric-bending formula (Megson's sign convention) with E_k applied:

```
D = EI_x · EI_y − EI_xy²
σ_k(x, y) = E_k · [ (M_y·EI_x − M_x·EI_xy)·(x − x_na) + (M_x·EI_y − M_y·EI_xy)·(y − y_na) ] / D
```

To find the critical point without re-opening the CAD, each station also stores the
extreme fibres:

- top and bottom y of each spar, which is where plywood stress peaks;
- top and bottom y of the foam, which is the skin line.

Plywood and XPS strengths can then be checked against these stresses later. Torsional
rigidity GJ is still out of scope: it needs a closed-section torsion model.

Per station the study also stores the section area of each material and the spar share
of EI_x.

**Stations.** The station count is a named constant, `N_SPAN_STATIONS = 21`, in
`run_doe.py`. It goes into `StudyConfig`, so it can be changed in one place. η is spaced
uniformly from 0 to 1; with 21 stations Δη = 0.05. The tip station is evaluated just
inboard (η = 1 − 1e-6) to avoid cutting exactly on the end face.

### 5.2 Mass

- **m′(η) per station:** m′ = Σ ρ_k A_k(η) [kg/m], from the same sections, split into
  spar and foam parts.
- **Console totals:** spar and foam volumes from the CAD solids (all pieces) × densities.
  This gives console mass, spar mass, foam mass and spar share.
- **Cross-check:** ∫₀¹ m′(η) dη · L, by the trapezoidal rule over the stations, must match
  the CAD-based mass within ~1 %.
  - The spar cross-section is linear in z and the foam roughly quadratic, so 21 stations
    should be well inside that.
  - A larger gap points to a missed piece.

### 5.3 Dimensionless outputs

Next to the dimensional values, every result is also stored normalised by the root chord
and the foam properties (section 2.1). These are the surrogate's targets and make all
areas collapse onto one set of curves:

- EI_x, EI_y, EI_xy / (E_foam · c_r⁴);
- m′ / (ρ_foam · c_r²);
- mass / (ρ_foam · c_r³).

## 6. Materials (to be put in `cquav/constants.py`)

| Name | Density | Tensile strength | Young's modulus | Source |
|---|---|---|---|---|
| `PLYWOOD` (spars) | 640 kg/m³ | 34 MPa | 7.0 GPa | `twospar_wing.ipynb` |
| `XPS_FOAM` (body) | 30 kg/m³ | — | 25 MPa | `twospar_wing.ipynb` (σ_t = 1 kPa there looks like a typo; unused here) |

- Both are defined as `IsotropicMaterial` instances (`from cquav.constants import PLYWOOD, XPS_FOAM`).
- Only density and modulus enter the study. Both may be tweaked later.
- The foam's modulus is 280× lower than plywood's, but its section is far larger, so it
  is not negligible in EI_x. The results show its share explicitly.
- The dimensionless outputs hold only for this pair of materials (E and ρ ratios fixed).
  Changing a material means re-running the grid.

## 7. Phase 0: fixes in `TwoSparWingConsole` / `Wing`

Fixes 1–8 were found by probing a TR 0.6 / AR 8 / 3 mm console, 9–11 during the validation.
All are fixed in the library, not worked around in the study. **Status: implemented and
validated** (see the validation results below).

| # | Defect | Effect | Fix |
|---|---|---|---|
| 1 | `I = inertia(front) + inertia(rear)` concatenates tuples, so `I[0]` is the **front spar only** | Rear spar stiffness ignored (+23 % missing here) | Replaced by the section rigidity of 5.1 |
| 2 | Spars split the foam into **3 solids**; `get_components_mass` uses `solids().vals()[0]` | **Foam volume counted as 0.75 of 5.13 dm³**. The weight-relief cut masses are wrong too | Sum all solids |
| 3 | Section properties use `faces(...).toOCC()`, i.e. **one of the 3 foam faces** | Foam EI underestimated | Sum over all faces (5.1) |
| 4 | Each component's inertia is taken about its own centroid; foam enters via a stiffness ratio | EI underestimated | New `eval_section_rigidity(z)` (5.1). `eval_bend_deflection` uses it too, so the class stays consistent: δ from M/EI, spar stress from the formula in 5.1 |
| 5 | `Ymax` for stations i > 1 reads the uncut spar's tip face | Stress at outboard stations uses the tip height | Taken from the section at the station (comes with 4) |
| 6 | `neighbor_ar` beyond the data's AR range returns `(AR_max, AR_max)` | `ZeroDivisionError` for AR > 10 | Use the two outermost curves (linear extrapolation), with a warning |
| 7 | Construction requires the aero metamodel: `update_aero_params()` and the aero-centre marker | A geometry-only console can't be built for TR/AR outside the lift data (TR 0.5–0.7, AR 6–10) | `ccls_surface` and `span_efficiency` become optional (`None`). Aero parameters and the marker are then skipped, and aero methods raise a clear error |
| 8 | `Wing._load_curves()` downloads 2 SplineCloud curves on **every** construction | One download pair per configuration | Load once per process (class-level cache) |
| 9 | `Solid.Volume()` integrates the lofted B-spline solids with a fixed order | Airfoil body volume −28 % on a TR 1.0 console, foam −0.4 % | Adaptive integration (`VolumeProperties_s` with `VOLUME_INTEGRATION_TOLERANCE` in constants) |
| 10 | `length_cut` centres its cut box at x = 0 and sizes it from each part's own bounding box | **The spars are never cut**: the old bending code used the spar tip face at every station and put the whole spar weight into the first slice | Box centred on the common bounding box of the parts |
| 11 | `Airfoil` downloads all 15 polars on construction | A geometry-only console waits for 17 downloads (minutes when the API is slow) | Polars load on first use |
| — | Checked, not a bug: `delta_sum` in `eval_bend_deflection` is the tip deflection (`theta_i`/`delta_i` are increments) | — | Variables renamed for clarity |

### Validation of the fixes

- **Analytic section check.**
  - For a TR = 1.0 console, compare each spar face's own I_x with the rectangle formula
    `t·h³/12`, using the spar height h measured from the section.
  - For a section of two rectangles with different E, check the neutral-axis and EI_xy
    formulas against a hand calculation.
- **Consistency.** A face from a planar section at z must give the same properties as the
  end face of a `length_cut` at z (the old path).
- **Mass.**
  - The ∫m′ integral must agree with the CAD mass (5.2).
  - The foam volume must equal the body volume minus the spar volumes.
- **Similarity.** For every (TR, AR, τ), the dimensionless outputs (5.3) must agree
  across all five areas to numerical precision (section 2.1).
- **Regression.** The `twospar_wing` notebook must still run. Its stats change where the
  fixes apply (foam mass, deflection, stress), and the changes go into the report.

### Validation results (2026-12-16)

| Check | Result |
|---|---|
| Two rectangles, E = 7 GPa / 25 MPa, vs. hand calculation | x_na, y_na, EI_x, EI_y, EI_xy agree to ~1e-15; OCC's product-of-inertia sign confirmed on a triangle |
| Spar I_x on a TR 1.0 console | Within t·h̄³/12 ≤ I_x ≤ t·h_max³/12 (h̄ = A/t, 0.004 % above the lower bound) |
| Planar section vs. `length_cut` end face | Equal to 1e-13 for both spars and the foam (after fix 10) |
| ∫m′ (21 stations) vs. CAD mass | +0.006 %, +0.031 %, −0.002 % on three corner consoles; body − spars − foam volume ≈ 1e-12 (after fix 9) |
| Similarity, S = 0.25 / 0.75 / 1.25 m² | EI_x / (E_foam c_r⁴) identical to 7 digits at η = 0, 0.5, 0.95 |
| Geometry-only console, AR 12 / TR 0.2 | Builds in 0.2 s; aero methods raise a clear error |
| Runtime | 21 sections ≈ 2.4 s per console |
| Notebook regression | Runs; only the 4 pre-existing errors (`.shell` with no shell, outset-shell failure for dissimilar airfoils) |

Notebook stats before → after the fixes (spar mass and lift force unchanged):

| Cell | Console mass [kg] | Foam mass [kg] | Relative tip deflection | Max spar stress [MPa] |
|---|---|---|---|---|
| 53 (NACA 4415, 2800 mm, 4/4 mm) | 0.320 → 0.655 | 0.057 → 0.393 | 11.2 % → 3.46 % | 44.8 → 16.7 |
| 102 (NACA 4412, 2150 mm, 3/2 mm) | 0.217 → 0.345 | 0.022 → 0.150 | 5.10 % → 1.84 % | 79.8 → 35.5 |
| 124 | 0.342 → 0.633 | 0.050 → 0.340 | 2.04 % → 0.70 % | 47.7 → 20.3 |
| 136 (NACA 4415/4412, 2/2 mm) | 0.196 → 0.344 | 0.025 → 0.174 | 7.24 % → 1.43 % | 114.3 → 30.3 |

The foam mass was 3–7× too low (fixes 2 and 9). The deflection and stress were too high
because the spars were never cut (fix 10): every station used the thin tip section of the
spars, and the foam's own stiffness and the rear spar were left out (fixes 1, 3 and 4).

## 8. Implementation outline

```
doe/twospar_doe/
├── PLAN.md            this document
├── run_doe.py         builds the grid, evaluates each console, writes results (resumable)
├── analyze.py         plots and tables from the results
└── results/
    ├── config.json    the fixed setup the results were produced with
    ├── summary.csv    one row per configuration (500)
    ├── ei_curves.csv  one row per configuration × station (500 × 21 = 10 500)
    └── figures/
```

**`summary.csv` columns:**

- S, TR, AR, τ;
- span, root and tip chord;
- front and rear spar thickness in mm;
- console, spar and foam mass, spar mass share, and the dimensionless mass;
- EI_x at the root, mid-span and tip (dimensional and dimensionless);
- status and runtime.

**`ei_curves.csv` columns:**

- S, TR, AR, τ, η, z, local chord;
- x_na, y_na, EI_x, EI_y, EI_xy, spar share of EI_x (dimensional and dimensionless);
- areas: front spar, rear spar, foam;
- m′ in total and its spar and foam parts (dimensional and dimensionless);
- extreme fibres: front-spar y_top/y_bot, rear-spar y_top/y_bot, foam y_top/y_bot.

**Code:**

- **`StudyConfig`** dataclass: factor levels, airfoil, spar positions, the rear/front
  thickness ratio (0.5), materials and `N_SPAN_STATIONS`. It is written to
  `config.json`. The design is generated from the S levels, so switching to the reduced
  design later (2.1) only changes the configuration.
- **Run loop:**
  - one console per configuration, built in a `try/except`;
  - a failure (OCC boolean or section) is recorded with a status, not lost;
  - finished configurations are skipped on restart;
  - optionally a `ProcessPoolExecutor` (OCP needs processes, not threads).
- **Analysis:**
  - dimensionless EI_x(η) families: one panel per (AR, TR) with the 5 τ levels, and the
    same with the factors swapped (all areas collapse onto the same curves);
  - dimensional EI_x(η) and mass vs. S, to show the absolute values;
  - m′(η) families in the same layout;
  - main effects of S, AR, TR and τ on root EI_x and console mass;
  - AR × TR heat maps per τ;
  - the mass vs. root EI_x trade-off across all 500 configurations;
  - the spar share of EI and of mass;
  - the similarity check (2.1).

## 9. Order of work

1. Add the materials to `cquav/constants.py`.
2. Apply the Phase-0 fixes 1–8 and add `eval_section_rigidity(z)`.
3. Run the validation checks and the `twospar_wing` notebook regression, and report the
   changed stats.
4. Write `run_doe.py`. Do a smoke run on the 16 corner points (the extremes of all four
   factors) to measure runtime and catch OCC failures. Then run the full grid.
5. Write `analyze.py` and produce the figures.

**Progress (2026-12-16):** steps 1–5 done.

- Smoke run: 16/16 corners ok, ~2.8 s each in a single process.
- Full grid: 500/500 ok in 6.7 min with 8 worker processes, giving 10 500 station rows with no NaNs.
- ∫m′ agrees with the CAD mass within 0.054 %.
- The dimensionless EI_x at the root agrees across the five areas within 2e-5, and the
  dimensionless mass within 3e-7.
- Result ranges: console mass 0.049–1.72 kg, root EI_x 2.0–8 088 N·m².

## 10. Findings

Figures are in `results/figures/` and tables in `results/tables/`. They are produced by
`analyze.py`.

**1. The data set collapses onto three one-variable functions** (`collapse_local_thickness.png`).

Every section is the root NACA 4412 scaled to its local chord c, with spars of fixed
thickness t at fixed chord fractions. Therefore:

```
EI_x(z) = E_foam · c(z)⁴ · F(τ_loc)      m′(z) = ρ_foam · c(z)² · G(τ_loc)      τ_loc = t_front / c(z)
```

- All 10 500 stations fall on single curves F, G and the spar share of EI_x.
- The spread is within 2e-4, and points that share a τ_loc agree within 3e-5.
- `tables/section_functions.csv` tabulates F, the matching function for EI_y, G and the
  spar share for τ_loc = 0.25–10 %.
- Together with c(η) = c_r (1 − (1 − TR) η) and t = τ c_r, this table *is* the surrogate
  for this airfoil, spar layout and material pair.

**2. S and AR do not change the dimensionless results** (`invariance_check.png`).

- S is a pure scale: EI ∝ S² and mass ∝ S^1.5.
- AR only stretches the span (L / c_r = AR (1 + TR) / 4). EI(η)/(E_foam c_r⁴) is the
  same for every AR, and mass/(ρ_foam c_r² L) depends only on TR and τ.
- Root EI_x/(E_foam c_r⁴) depends on τ alone.
- In dimensional terms, TR and AR matter through c_r ∝ √(S / AR) / (1 + TR): root
  EI ∝ c_r⁴ (`main_effects.png`).

**3. The spars dominate the stiffness, the foam dominates the mass** (`spar_share.png`,
`heatmaps_TR_tau.png`).

- Spar share of EI_x at the root: 60 % at τ = 0.25 % and 92 % at τ = 2 %. It rises
  towards the tip, where τ_loc grows.
- Spar share of the mass: only 9–55 %.
- Going from τ = 0.25 % to 2 % multiplies root EI_x by 5.2 and the console mass by about
  1.7 (geometric means).

**4. Tip-to-root rigidity is set by the taper ratio,** exactly
EI_tip / EI_root = TR⁴ · F(τ/TR) / F(τ). It is above TR⁴ because the constant-thickness
spar is relatively thicker at the tip:

- TR 0.2: 0.005–0.007, i.e. 3.4–4.6 × TR⁴;
- TR 0.8: 0.47–0.50, i.e. 1.15–1.2 × TR⁴.

**Consequences for later studies.** S and AR need not be DOE factors for section
properties; a few levels suffice as a check. The factors that actually change F and G
should be varied instead:

- airfoil (thickness, camber);
- spar positions;
- rear/front thickness ratio;
- material ratios E_spar/E_foam and ρ_spar/ρ_foam;
- shell thickness.
