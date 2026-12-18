# DoE methodology v2: explicit spanwise meta-models of wing consoles

This document defines how to turn CAD studies of wing consoles into SplineCloud
meta-models that are explicit, physical and comparable across build-ups:

- every model is a physical quantity in SI units, such as the foam area in mm² or the
  flapwise rigidity in N·m², and not a normalised function;
- its inputs describe a real wing exactly: the span position, the root chord, the taper
  ratio and one parameter of the structural family;
- the nonlinearity is left to the surrogates. The analysis the user has to do is limited
  to two textbook steps: the transformed section and cantilever beam integration;
- the same inputs and units serve every structural family (two-spar, tubed, …), so the
  surrogates of different families can be compared directly.

The document has a **shared core** (section 2), valid for any family, and one **family
sheet** per build-up: the two-spar console (section 3) and an outline for the tubed
console (section 4).

`METHODOLOGY.md` (v1) keeps the similarity analysis. In v2 that analysis supplies the
validation checks only, and is no longer part of the models.

Formulas are written in LaTeX (`$…$` inline, `$$…$$` display). Every symbol is defined
where it first appears and is listed in the nomenclature (2.2).

## TL;DR

**Approach.**

- A console of a given family is defined by four design numbers:
  - the root chord $c_r$;
  - the console length (semi-span) $L$;
  - the taper ratio $\mathrm{TR}$ (straight taper);
  - one **family parameter**, which sizes the structure. For the two-spar console, this
    is the spar thickness relative to the root chord, $t_f/c_r$. It is set at the root and
    kept constant along the span.

  The wing area $S$ and aspect ratio $\mathrm{AR}$ follow from these four.
- A section at the relative span position $\eta$ depends on $\eta$, $c_r$, $\mathrm{TR}$
  and the family parameter, but **not on $L$**. A longer console only places the same
  section further from the root. So every section model has exactly 4 inputs, the
  SplineCloud maximum, and answers in SI units with no scaling step.
- $L$ enters only when integrating along the span, $z = L\eta$: in the loads, moments and
  deflections, and in the console totals. The console totals are therefore stored per metre
  of console ($m/L$, $z_\mathrm{cg}/L$) with 3 inputs.

**Model catalogue** (2.3):

| Layer | Inputs | Responses |
|---|---|---|
| Planform | $\eta$, $c_r$, $\mathrm{TR}$ | local chord $c$, leading-edge position $x_\mathrm{LE}$ [mm] |
| Part geometry, per part | $\eta$, $c_r$, $\mathrm{TR}$, family parameter | area $A$ [mm²], centroid $(x_c, y_c)$ [mm], second moments $I_x$, $I_y$, $I_{xy}$ about the part's centroid [mm⁴], extreme fibres $y_\mathrm{max}$, $y_\mathrm{min}$ [mm] |
| Composite, per material set | $\eta$, $c_r$, $\mathrm{TR}$, family parameter | $EA$ [N], $EI_x$, $EI_y$, $EI_{xy}$ [N·m²], mass per unit span $m'$ [kg/m], neutral axis $(x_\mathrm{na}, y_\mathrm{na})$ [mm] |
| Console | $c_r$, $\mathrm{TR}$, family parameter | $m/L$ [kg/m], spar mass share, $z_\mathrm{cg}/L$, $x_\mathrm{cg}$ [mm] |
| Aerodynamics (external) | $\eta$, $\mathrm{TR}$, $\mathrm{AR}$, $\alpha$ | local lift and drag coefficients $c_l$, $c_d$ |

**Reuse for the bending deflection** (2.4). For a console $(c_r, L, \mathrm{TR}$, family
parameter$)$ and a flight condition, at every $\eta$ of a grid:

1. read $EI_x$, $EI_y$, $EI_{xy}$ and $m'$ from the composite models, or assemble them from the
   part geometry for other materials;
2. read $c_l$ and $c_d$, with $\mathrm{AR} = 4L/(c_r(1+\mathrm{TR}))$;
3. form the loads per unit span.

Then integrate the cantilever along $z = L\eta$: shear force, bending moment, curvature,
deflection, stress.

**Two-spar DoE** (3.4). The default `compact` grid has 8 levels per input: 8 root chords
from 150 to 500 mm (geometric) × 8 taper ratios × 8 spar thicknesses = 512 CAD consoles at
one length, each cut at 8 uniformly spaced stations. Add 16 size checks at other lengths and
20 random validation consoles. The `refined` grid (9 × 11 × 8 consoles, 23 stations refined
near the tip) is kept as a preset and was validated on 2026-12-17 (section 7).

## 1. Differences from v1

| v1 | v2 |
|---|---|
| Section models of one input, the local thickness $t_f/c$ | Section models of four inputs, $(\eta, c_r, \mathrm{TR}$, family parameter$)$ |
| Spanwise behaviour and size reconstructed analytically (chord law, $c^4$ scaling) | Learned by the surrogates; the scaling laws are only checked |
| Properties normalised by the local chord and by the foam modulus and density | SI units; material properties included in the composite models |
| Planform given by $S$, $\mathrm{AR}$, $\mathrm{TR}$ | Console given by $c_r$, $L$, $\mathrm{TR}$ (as built by `TwoSparWingConsole`) |
| Deflection through flexibility numbers and deflection coefficients | Deflection by direct beam integration of the models |
| Two-spar console only | Shared core plus one sheet per structural family |

## 2. Shared core

### 2.1 Console definition and inputs

**Planform.** The console is straight-tapered, with the same airfoil at root and tip.
Its leading edge is placed by the chord alignment factor $a$: $a = 0.25$ keeps the
quarter-chord line straight and perpendicular to the root. At the relative span position
$\eta = z/L$ (0 at the root, 1 at the tip):

$$
c(\eta) = c_r \left[1 - (1 - \mathrm{TR})\,\eta\right], \qquad
x_\mathrm{LE}(\eta) = a\, c_r\, (1 - \mathrm{TR})\, \eta
$$

The wing quantities used by the aerodynamic surrogates follow from the console's
($S$ covers both consoles, and the span is $b = 2L$):

$$
S = L\, c_r\, (1 + \mathrm{TR}), \qquad
\mathrm{AR} = \frac{b^2}{S} = \frac{4L}{c_r\,(1 + \mathrm{TR})}
$$

**Why the section models have no $L$.** The section at $\eta$ is the airfoil scaled to
$c(\eta)$, with the structure placed by the family rule. Neither depends on $L$, so every
section quantity has the exponent 0 in $L$:

$$
Y(\eta, c_r, \mathrm{TR}, \text{family parameter}, L) = Y(\eta, c_r, \mathrm{TR}, \text{family parameter})
$$

This holds as long as the family rule is written in terms of $\eta$ or the chord, never in
metres along the span. A spar cut at an absolute length would bring $L$ back: give it as
$\eta_\mathrm{cut}$ instead. The leading edge must also be placed by $a$ rather than by a
sweep angle, since $x_\mathrm{LE} = L\eta\tan\Lambda$ for a sweep angle $\Lambda$. v1
confirmed the independence from $L$ on CAD consoles with $L/c_r$ varied twofold, to
$1.5 \cdot 10^{-6}$ (v1, section 10).

**Why $c_r$ is an explicit input.** For a family whose structure scales with the chord, a
section quantity of length dimension $p$ grows exactly as $c_r^p$. Such a family could
drop $c_r$ too. It is kept as an input because:

- families with parts of fixed absolute size do not scale this way. A catalogue tube or a
  constant-thickness shell keeps its size on a small and a large wing;
- with $c_r$ as an input, every family has the same inputs and SI responses, so their
  surrogates compare directly (2.8);
- the scaling law, where it holds, becomes a check on the data (2.7), not an assumption
  inside the models.

**Family parameter.** One number sizes the structure of the family. It must be constant
along the span, and the rectangular DoE grid in $(c_r, \mathrm{TR}$, family parameter$)$
must contain only buildable geometry. That is why it is often a ratio to $c_r$ rather than
a length in mm. See the family sheets.

### 2.2 Nomenclature

Each row is one quantity. Directional components share a row. Family-specific symbols
are listed in the family sheets.

**Coordinates and planform**

| Symbol | Meaning | Unit |
|---|---|---|
| $z$ | spanwise coordinate from the root | m |
| $L$ | console length (semi-span), $z \in [0, L]$ | m |
| $\eta = z/L$ | relative span position: 0 at the root, 1 at the tip | – |
| $\xi$ | integration variable along the span | m |
| $c(\eta)$ | local chord | mm |
| $c_r$ | root chord | mm |
| $c_\mathrm{tip}$ | tip chord | mm |
| $\mathrm{TR} = c_\mathrm{tip}/c_r$ | taper ratio | – |
| $a$ | chord alignment factor (0.25: straight quarter-chord line) | – |
| $x$, $y$ | section axes: $x$ along the chord from the local leading edge (aft), $y$ normal to the chord (up) | mm |
| $x_\mathrm{LE}(\eta)$ | chordwise position of the local leading edge relative to the root leading edge | mm |
| $S$ | wing area (both consoles) | m² |
| $b = 2L$ | wing span | m |
| $\mathrm{AR} = b^2/S$ | wing aspect ratio | – |

**Parts and materials**

| Symbol | Meaning | Unit |
|---|---|---|
| $k$ | part index (the parts are listed in each family sheet) | – |
| $E_k$ | Young's modulus of part $k$ | Pa |
| $\rho_k$ | density of part $k$ | kg/m³ |

**Section properties**

| Symbol | Meaning | Unit |
|---|---|---|
| $A_k$ | cross-section area of part $k$ | mm² |
| $x_{c,k}$, $y_{c,k}$ | centroid of part $k$ | mm |
| $I_{x,k}$, $I_{y,k}$ | second moments of area of part $k$ about its own centroid, about axes parallel to $x$ and $y$ | mm⁴ |
| $I_{xy,k}$ | product moment of area of part $k$ about its own centroid | mm⁴ |
| $y_{\mathrm{max},k}$, $y_{\mathrm{min},k}$ | highest and lowest point of part $k$ (extreme fibres) | mm |
| $EA$ | axial rigidity of the section | N |
| $x_\mathrm{na}$, $y_\mathrm{na}$ | neutral axis (modulus-weighted centroid) | mm |
| $EI_x$, $EI_y$ | flapwise and chordwise bending rigidity about the neutral axis | N·m² |
| $EI_{xy}$ | product bending rigidity about the neutral axis | N·m² |
| $m'$ | mass per unit span | kg/m |

**Console totals**

| Symbol | Meaning | Unit |
|---|---|---|
| $m$ | console mass | kg |
| $m_\mathrm{struct}$ | mass of the load-carrying parts (spars, tubes) | kg |
| $z_\mathrm{cg}$ | spanwise centre of gravity, from the root | m |
| $x_\mathrm{cg}$ | chordwise centre of gravity, from the root leading edge | mm |

**Loads and response**

| Symbol | Meaning | Unit |
|---|---|---|
| $V_\infty$ | airspeed | m/s |
| $\rho_\infty$ | air density | kg/m³ |
| $q_\infty = \tfrac12 \rho_\infty V_\infty^2$ | dynamic pressure | Pa |
| $\alpha$ | angle of attack | rad |
| $n$ | load factor | – |
| $g = 9.81$ | gravitational acceleration | m/s² |
| $c_l$, $c_d$ | local lift and drag coefficients (local chord) | – |
| $c_n$, $c_c$ | normal-force and chord-force coefficients | – |
| $q_x$, $q_y$ | distributed loads per unit span along $x$ and $y$ | N/m |
| $V_x$, $V_y$ | shear forces | N |
| $M_x$, $M_y$ | bending moments about $x$ (flapwise) and $y$ (chordwise) | N·m |
| $u$, $w$ | chordwise ($x$) and flapwise ($y$) deflection | m |
| $\sigma_k$ | axial stress in part $k$ | Pa |

Primes denote derivatives with respect to $z$: $w' = dw/dz$ (slope), $w'' = d^2w/dz^2$
(curvature).

### 2.3 Model layers

Each dataset is one CSV per family, with one column per input and per response. Column
names are plain words separated by spaces, with the unit in square brackets and `[-]` for
dimensionless quantities: `A foam [mm^2]`, `EIx [N m^2]`, `tf/cr [-]`. The inputs are
`eta [-]`, `cr [mm]`, `TR [-]` and the family parameter. The raw results and the code use the
internal names (`A_foam_mm2`), mapped by `datasets_v2.COLUMN_NAMES`. Each model card in the
README lists:

- the family constants (airfoil, positions, ratios, materials);
- the input ranges;
- the fit error.

**Planform** (`planform.csv`, shared by all families):

| Model | Inputs | Response |
|---|---|---|
| `chord [mm]` | $\eta$, $c_r$, $\mathrm{TR}$ | $c$ |
| `x LE [mm]` | $\eta$, $c_r$, $\mathrm{TR}$ | $x_\mathrm{LE}$ |

Both are exact formulas (2.1). They are tabulated so that every model is available from
SplineCloud. A spline reproduces them exactly, because they are linear in each input.

**Part geometry** (`part_geometry.csv`). Inputs: $\eta$, $c_r$, $\mathrm{TR}$, family
parameter. Eight models per part $k$:

| Model | Response |
|---|---|
| `A <k> [mm^2]` | $A_k$ |
| `xc <k> [mm]`, `yc <k> [mm]` | $x_{c,k}$, $y_{c,k}$ |
| `Ix <k> [mm^4]`, `Iy <k> [mm^4]` | $I_{x,k}$, $I_{y,k}$ |
| `Ixy <k> [mm^4]` | $I_{xy,k}$ |
| `y max <k> [mm]`, `y min <k> [mm]` | $y_{\mathrm{max},k}$, $y_{\mathrm{min},k}$ |

These models are pure geometry and hold for any materials, including a different
material in each part. The first moments follow from them: $Q_{x,k} = A_k y_{c,k}$ and
$Q_{y,k} = A_k x_{c,k}$.

**Composite** (`section_rigidity.csv`). These are a shortcut for the family's configured
materials. Inputs as above:

| Model | Response |
|---|---|
| `EA [N]` | $EA$ |
| `EIx [N m^2]`, `EIy [N m^2]` | $EI_x$, $EI_y$ |
| `EIxy [N m^2]` | $EI_{xy}$ |
| `m lin [kg/m]` | $m'$ |
| `x na [mm]`, `y na [mm]` | $x_\mathrm{na}$, $y_\mathrm{na}$ |

**Console** (`console_properties.csv`). Inputs: $c_r$, $\mathrm{TR}$, family parameter.
These come from weighing each CAD console:

| Model | Response | Exponent of $L$ |
|---|---|---|
| `m/L [kg/m]` | $m/L$ | $m \propto L$ |
| `spar mass share [-]` | $m_\mathrm{struct}/m$ | 0 |
| `z cg/L [-]` | $z_\mathrm{cg}/L$ | $z_\mathrm{cg} \propto L$ |
| `x cg [mm]` | $x_\mathrm{cg}$ | 0 |

These exponents are exact for the reason given in 2.1: $L$ enters a span integral only
through $dz = L\, d\eta$. A quantity that mixes a span length with a section length has no
single exponent and must be split into terms. For example, the roll inertia about the root
chord axis is $\int (z^2 + y^2)\, dm$, where the first term scales as $L^3$ and the second as
$L$. Mass-moment models are therefore stored term by term, when needed.

**Aerodynamics** (external): $c_l(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)$ and
$c_d(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)$, based on the local chord. If they return a
chord-weighted coefficient instead, convert it as described in v1, section 6.1.

### 2.4 Composition: section properties at a station

Read the models at $(\eta, c_r, \mathrm{TR}$, family parameter$)$.

**Configured materials:** take $EA$, $EI_x$, $EI_y$, $EI_{xy}$, $m'$, $x_\mathrm{na}$ and
$y_\mathrm{na}$ directly from `section_rigidity.csv`.

**Any materials:** assemble the transformed section from the part geometry, summing over
the parts $k$:

$$
\begin{aligned}
EA &= \sum_k E_k A_k, \qquad
x_\mathrm{na} = \frac{1}{EA} \sum_k E_k A_k\, x_{c,k}, \qquad
y_\mathrm{na} = \frac{1}{EA} \sum_k E_k A_k\, y_{c,k} \\
EI_x &= \sum_k E_k \left[ I_{x,k} + A_k \left(y_{c,k} - y_\mathrm{na}\right)^2 \right] \\
EI_y &= \sum_k E_k \left[ I_{y,k} + A_k \left(x_{c,k} - x_\mathrm{na}\right)^2 \right] \\
EI_{xy} &= \sum_k E_k \left[ I_{xy,k} + A_k \left(x_{c,k} - x_\mathrm{na}\right)\left(y_{c,k} - y_\mathrm{na}\right) \right] \\
m' &= \sum_k \rho_k A_k
\end{aligned}
$$

This is the parallel-axis theorem applied to each part, weighted by its modulus. Convert
mm to m before mixing with SI moduli: $1\ \mathrm{mm}^2 = 10^{-6}\ \mathrm{m}^2$ and
$1\ \mathrm{mm}^4 = 10^{-12}\ \mathrm{m}^4$.

**Spanwise steps.** A part that ends at $\eta_\mathrm{cut}$, such as a tube cut short of
the tip, contributes nothing beyond it: set its $A_k$ and its moments to zero for
$\eta > \eta_\mathrm{cut}$. The part models themselves stay smooth.

### 2.5 Composition: loads, moments and deflections

Resolve the aerodynamic coefficients into the section axes (no twist):

$$
c_n = c_l \cos\alpha + c_d \sin\alpha, \qquad c_c = c_d \cos\alpha - c_l \sin\alpha
$$

The loads per unit span are lift minus structural weight along $y$, and the chord force
along $x$ (positive aft), with the local chord $c$ in metres:

$$
q_y(z) = q_\infty\, c\, c_n - n\, g\, m', \qquad q_x(z) = q_\infty\, c\, c_c
$$

Add point masses (servos, the fuselage reaction) as concentrated loads.

Shear forces and bending moments, integrating from the free tip:

$$
\begin{aligned}
V_y(z) &= \int_z^L q_y(\xi)\, d\xi, & M_x(z) &= \int_z^L (\xi - z)\, q_y(\xi)\, d\xi \\
V_x(z) &= \int_z^L q_x(\xi)\, d\xi, & M_y(z) &= \int_z^L (\xi - z)\, q_x(\xi)\, d\xi
\end{aligned}
$$

$(\xi - z)$ is the lever arm of the load at $\xi$. The positive $M_x$ compresses the upper
surface, and the positive $M_y$ compresses the trailing-edge side.

Curvatures, from unsymmetric bending:

$$
w'' = \frac{EI_y\, M_x - EI_{xy}\, M_y}{EI_x\, EI_y - EI_{xy}^2}, \qquad
u'' = \frac{EI_x\, M_y - EI_{xy}\, M_x}{EI_x\, EI_y - EI_{xy}^2}
$$

Deflections, integrating twice from the clamped root, where
$w(0) = w'(0) = u(0) = u'(0) = 0$:

$$
w'(z) = \int_0^z w''(\xi)\, d\xi, \qquad w(z) = \int_0^z w'(\xi)\, d\xi
\qquad \text{(the same for } u\text{)}
$$

Axial stress in part $k$ at a section point $(x, y)$:

$$
\sigma_k = -E_k \left[ w''\,(y - y_\mathrm{na}) + u''\,(x - x_\mathrm{na}) \right]
$$

The peak lies at an extreme fibre: $y_{\mathrm{max},k}$ or $y_{\mathrm{min},k}$, combined with
the part's chordwise extremes, which each family sheet gives.

The deflection is never obtained by scaling. Lift scales with $c$, weight with $c^2$ and
rigidity with $c^4$, and the lift distribution depends on $\mathrm{AR}$, so no single power
of $c_r$ or $L$ applies.

**Validity.** The beam is Euler–Bernoulli: linear-elastic parts, perfect bonding, no
shear deformation, no torsion. The deflection is small, $w(L)/L \lesssim 0.1$. Shear
deformation grows as $(c_r/L)^2$, so short consoles need the check of v1, section 8.6.

### 2.6 Algorithm

```
inputs: family, c_r, L, TR, family parameter, materials, q∞, α, n
AR = 4 L / (c_r (1 + TR))                       # for the aero surrogates only
η grid: 201 uniform points; z = L η
for each η:
    c = chord(η, c_r, TR)
    EI_x, EI_y, EI_xy, m' = section_rigidity models(η, c_r, TR, family parameter)
                            # or 2.4 from the part geometry models
    c_l, c_d = aero surrogates(η, TR, AR, α)  ->  c_n, c_c
    q_y = q∞ c c_n − n g m',   q_x = q∞ c c_c
V, M:   cumulative trapezoidal integration from the tip
w'', u'': unsymmetric bending
w, u:   cumulative trapezoidal integration from the root
σ:      at the extreme fibres; report the maximum and its η
```

`coupling.solve_cantilever` already implements the integration steps. Integrating on 201
points instead of 801 changes the tip deflection by $2 \cdot 10^{-4}$ (v1, section 10).

### 2.7 DoE rules and acceptance checks

**DoE rules, for every family:**

1. **Main grid:** a full factorial in $c_r$ × $\mathrm{TR}$ × family parameter, with every
   console built at one reference length $L_\mathrm{ref}$ and cut at the $\eta$ stations.
   - Use **at least 8 geometric levels of $c_r$** for 150–500 mm. A cubic spline through a
     pure $c_r^4$ law is off by at most 0.15 % with 7 levels, 0.081 % with 8 and 0.045 % with
     9 (3.5). With 7 levels, the DoE run measured fit errors up to 0.14 % on every
     second-moment model, above the $10^{-3}$ criterion.
   - The $\eta$ stations are uniform by default. An adaptive layout, refined near the tip,
     remains available (3.4).
   - Refine $\mathrm{TR}$ and $\eta$ where the properties change fastest: at low
     $\mathrm{TR}$, near the tip.
2. **Size check:** the corners of the grid in $c_r$, $\mathrm{TR}$ and the family parameter,
   built at two other lengths. Every section response at equal $\eta$ must match the main grid.
3. **Validation consoles:** about 20 consoles with random $(c_r, \mathrm{TR}$, family
   parameter$)$ inside the box (Latin hypercube), never used for fitting.
4. **Each console is weighed** from its CAD solids, for the console models and the mass check.

**Acceptance checks** (run by `analyze.py`):

| Check | Criterion |
|---|---|
| Fitted model vs. CAD at the training points | $\le 10^{-3}$ relative; $\le 10^{-2}$ where the response is below 1 % of its maximum |
| Fitted model vs. the validation consoles | reported per model; same criteria |
| Size check: every section response vs. the main grid | $\le 10^{-4}$ relative |
| Composition 2.4 from the part geometry vs. `section_rigidity.csv` | $\le 10^{-9}$ relative (same data) |
| $\int_0^L m'\, dz$ vs. CAD console mass | $\le 0.1\,\%$ |
| Tip deflection, models route vs. CAD stations | $\le 0.5\,\%$ |
| Beam integrator vs. closed form (uniform beam, triangular load largest at the root, $w_\mathrm{tip} = q_0 L^4/(30\, EI)$ with $q_0$ the root value of the load per unit span) | $\le 10^{-4}$ |
| **Scaling law** (families that scale with the chord): $Y/c_r^p$ along the $c_r$ levels at equal $(\eta, \mathrm{TR}$, family parameter$)$, with $p$ the length dimension of $Y$ | constant to $\le 10^{-3}$; reported for the other families |

The relaxed criterion for small responses reflects the tips of strongly tapered consoles,
where $I$ falls to about 1/1000 of its root value. Those stations matter little for the
deflection: the bending moment vanishes at the tip, and their curvature acts over a short
lever arm.

**Fitting note.** Responses span several decades: $I$ in mm⁴ ranges from about 0.2 (rear
spar at the tip of the smallest console) to $5 \cdot 10^6$ (foam at the largest root) across the grid. Fitters with an absolute tolerance lose the small values. Scale each
response to $O(1)$ before fitting, or check the relative fit error per model.

### 2.8 Comparing families

The families share the inputs $\eta$, $c_r$ and $\mathrm{TR}$, and their responses are in
the same units. Their family parameters differ, though, so do not compare them at equal
parameter values. Compare them at equal console mass or at equal root rigidity $EI_x$
instead:

1. For a planform $(c_r, L, \mathrm{TR})$, find each family's parameter that gives the
   target mass, from `m/L [kg/m]`, or the target root $EI_x$.
2. Plot $EI_x(\eta)$ and $m'(\eta)$ of the families together.
3. Compose the tip deflection and peak stress for the same flight condition (2.5).
4. Repeat over the planform box to map where each family is lighter for equal deflection.

## 3. Family sheet: two-spar console

### 3.1 Parts and constants

Built by `cquav.wing.twospar_console.TwoSparWingConsole`:

| Part $k$ | Description | Material |
|---|---|---|
| `front` | full-depth vertical web, thickness $t_f$, centred at $x = 0.25\, c$ | plywood: $E = 7.0$ GPa, $\rho = 640$ kg/m³ |
| `rear` | full-depth vertical web, thickness $t_r = 0.5\, t_f$, centred at $x = 0.70\, c$ | plywood |
| `foam` | the rest of the airfoil (three pieces between the webs) | XPS: $E = 25$ MPa, $\rho = 30$ kg/m³ |

Family constants: the NACA 4412 airfoil at root and tip; no twist, no dihedral, no shell;
the chord alignment factor $a = 0.25$; the spar positions; $t_r/t_f = 0.5$; the materials above.

### 3.2 Family parameter

| Symbol | Meaning | Column | Range |
|---|---|---|---|
| $t_f$ | front-spar thickness, constant along the span | – | – |
| $t_r$ | rear-spar thickness, $0.5\, t_f$ | – | – |
| $t_f/c_r$ | relative spar thickness (family parameter) | `tf/cr [-]` | 0.25–2 % |

$t_f/c_r$ is used rather than $t_f$ in mm, so that the grid stays buildable. At
$c_r = 150$ mm it means $t_f = 0.375$–3 mm, and at 500 mm it means 1.25–10 mm. Note that
$t_f/c_r = 2\,\%$ at $\mathrm{TR} = 0.2$ already makes the web 10 % of the tip chord wide.
A plywood sheet of thickness $t_f$ on a wing of root chord $c_r$ is the point
$t_f/c_r$ of the model.

**Spar extreme fibres along $x$** need no model; they are the web faces:

$$
x = 0.25\, c \pm \tfrac12 t_f \ \text{(front)}, \qquad x = 0.70\, c \pm \tfrac12 t_r \ \text{(rear)}
$$

### 3.3 Expected scaling (validation)

The two-spar structure scales with the chord, so at equal $(\eta, \mathrm{TR}, t_f/c_r)$
every section response is an exact power of $c_r$:

| Response | Exponent $p$ of $c_r$ |
|---|---|
| $c$, $x_\mathrm{LE}$, $x_{c,k}$, $y_{c,k}$, $y_{\mathrm{max},k}$, $y_{\mathrm{min},k}$, $x_\mathrm{na}$, $y_\mathrm{na}$, $x_\mathrm{cg}$ | 1 |
| $A_k$, $EA$, $m'$, $m/L$ | 2 |
| $I_{x,k}$, $I_{y,k}$, $I_{xy,k}$, $EI_x$, $EI_y$, $EI_{xy}$ | 4 |
| spar mass share, $z_\mathrm{cg}/L$ | 0 |

The DoE builds every $c_r$ level in CAD, so this law is a check (2.7, last row), not an
input to the models. It holds to $1.7 \cdot 10^{-4}$ (section 7). CAD tolerances are absolute, so the check is most sensitive at
$c_r = 150$ mm, $\mathrm{TR} = 0.2$ and $t_f/c_r = 0.25\,\%$: a 30 mm tip chord with a
0.375 mm web.

### 3.4 DoE grid

`run_doe_v2.py --grid` selects a preset. `--eta-spacing` (`uniform` or `adaptive`) and
`--n-eta` override its stations.

> **Note (2026-12-18).** The `compact` layout in the table below is now the preset
> `compact_uniform`. The preset named `compact` was changed for v3 to geometric TR levels,
> $\eta$ stations graded towards the tip and 5 levels of $t_f/c_r$, after the first v3 run
> showed fit errors of a few per cent at the tip with this layout (`METHODOLOGY_v3.md`, 3.5).

| Input | `compact` (default) | Count | `refined` (2026-12-17 run) | Count |
|---|---|---|---|---|
| $\eta$ | uniform: 0, 1/7, …, 1 | 8 | adaptive: 0, 0.05, …, 0.90, 0.925, 0.95, 0.975, 1 | 23 |
| $c_r$ [mm] | 150, 178, 212, 251, 298, 354, 421, 500 (ratio 1.19) | 8 | 150, 174, 203, 236, 274, 318, 370, 430, 500 (ratio 1.16) | 9 |
| $\mathrm{TR}$ | 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 1.0 | 8 | 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, …, 1.0 | 11 |
| $t_f/c_r$ | 0.25, 0.50, …, 2.00 % | 8 | the same | 8 |
| Consoles / sections | | 512 / 4 096 | | 792 / 18 216 |

Both presets build at $L_\mathrm{ref} = 1000$ mm and add:

- **Size check:** 16 consoles, from the corners $c_r \in \lbrace 150, 500\rbrace$ mm ×
  $\mathrm{TR} \in \lbrace 0.2, 1.0\rbrace$ × $t_f/c_r \in \lbrace 0.25\,\%, 2\,\%\rbrace$, at
  $L = 500$ and 2000 mm.
- **Validation:** 20 consoles from a Latin hypercube over the box, cut at the same stations.

The `compact` grid follows the SplineCloud fits of the `refined` data: every relation was
smooth, and nearly linear in some directions. It keeps the low-$\mathrm{TR}$ refinement
(steps of 0.1, against 0.15 at high $\mathrm{TR}$). Its uniform $\eta$ step of $1/7$ is
coarser at the tip than the adaptive layout, where the feasibility test on the v1 data
showed the largest fit errors (3.5). The acceptance checks of 2.7 will show whether this
matters. If it does, switch to `--eta-spacing adaptive`.

The `refined` run took 11 minutes on 12 workers, at about 8 s per console with 23 stations.

### 3.5 Feasibility evidence

**Along $\eta$, $\mathrm{TR}$ and $t_f/c_r$** (v1 `spanwise` data, one size). A cubic tensor
interpolant was fitted with every other level of one input removed, and tested on the
removed levels. Each response was first scaled to a maximum of 1.

| Response | max/min over the grid | Median relative error | Worst relative error | Worst case |
|---|---|---|---|---|
| $A_\mathrm{foam}$ | 31 | $\le 4 \cdot 10^{-5}$ | $2 \cdot 10^{-4}$ | – |
| $A_\mathrm{spars}$ | 40 | $\le 6 \cdot 10^{-6}$ | $7 \cdot 10^{-4}$ | – |
| $I_{x,\mathrm{spars}}$ (own centroid) | 1000 | $\le 6 \cdot 10^{-6}$ | $2 \cdot 10^{-3}$ | half the $\mathrm{TR}$ levels |
| $I_{x,\mathrm{foam}}$ (own centroid) | 786 | $\le 8 \cdot 10^{-5}$ | $1.3 \cdot 10^{-1}$ | half the $\mathrm{TR}$ levels, $\eta = 1$, $\mathrm{TR} = 0.3$ |
| $EI_x$ | 954 | $\le 1 \cdot 10^{-5}$ | $2 \cdot 10^{-2}$ | half the $\mathrm{TR}$ levels, $\eta = 1$, $\mathrm{TR} = 0.3$ |
| $m'$ | 30 | $\le 2 \cdot 10^{-5}$ | $2 \cdot 10^{-4}$ | – |
| $y_\mathrm{na}$ | 5 | $\le 2 \cdot 10^{-4}$ | $9 \cdot 10^{-4}$ | – |

The weak direction is $\mathrm{TR}$ near the tip, where $I \propto c^4$ behaves like
$\mathrm{TR}^4$ at $\eta = 1$. In this test, 20 % of the held-out points of
$I_{x,\mathrm{foam}}$ and 5 % of those of $EI_x$ exceed $10^{-3}$, most of them at
$\eta \ge 0.9$. The refined grid of 3.4 targets exactly this region.

**Along $c_r$.** A cubic spline (not-a-knot) through the exact power laws on geometric levels
from 150 to 500 mm:

| $c_r$ levels | Worst error, $c_r^2$ and $c_r^3$ | Worst error, $c_r^4$ |
|---|---|---|
| 4 | exact | 7 % |
| 5 | exact | 0.6 % |
| 6 | exact | 0.4 % |
| 7 | exact | 0.15 % |
| 8 | exact | 0.081 % |
| 9 | exact | 0.045 % |

SplineCloud's fitter may differ. The acceptance checks report the actual error.

## 4. Family sheet: tubed console (outline)

To be completed when the tubed console is modelled. These points follow from the shared
core already:

- **Parts:** the foam and one or more tubes, possibly with a spar web. Each part gets its
  own geometry models (2.3).
- **Family parameter:** the tube size. A catalogue tube has an outer diameter $D$ and a
  wall thickness, which would be two parameters, one more than the 4-input limit allows.
  Either tie the wall to $D$ through the catalogue, or fix it.
- **Open point:** give $D$ in mm (the natural unit for catalogue parts) or as a ratio.
  The tube must fit inside the airfoil depth at the tip, which depends on $c_r$ and
  $\mathrm{TR}$. So a rectangular grid in mm contains tubes that don't fit. Mask those
  points, or use the ratio of $D$ to the tip depth.
- **Early cut:** give it as $\eta_\mathrm{cut}$ and apply it in the composition (2.4), so
  that $L$ stays out of the models.
- **Scaling law:** a tube of fixed size does not scale with $c_r$. The check of 3.3 is
  reported, not required, and its failure measures how far the family departs from
  similarity.
- **Comparison with the two-spar console:** at equal mass or equal root $EI_x$ (2.8).

## 5. Limits and extensions

- **Range.** Do not extrapolate outside the fitted box of each family.
- **Spanwise steps** in the family parameter, such as a thickness step, make the properties
  discontinuous in $\eta$. Model each segment's parts separately and switch between them
  in the composition (2.4).
- **Another airfoil, or other positions or ratios,** make a new family sheet. Without a
  free input slot, they cannot become inputs of the 4-input section models.
- **Shear and torsion** are not covered (v1, sections 7 and 8.6).
- **Reynolds number.** The aerodynamic surrogates are assumed independent of the Reynolds
  number, which grows with $c$ and $V_\infty$.

## 6. Implementation and files

```
doe/twospar_doe/
├── METHODOLOGY_v2.md       this document
├── run_doe_v2.py           stages main / size / validation -> results/v2/<stage>/
├── datasets_v2.py          SplineCloud datasets -> results/v2/datasets/ (+ validation/, README.md)
├── coupling.py             v2 part: GridModels, compose_section (2.4), twospar_section_v2,
│                           bending_response_v2 (2.5, 2.6); solve_cantilever shared with v1
├── analyze_v2.py           checks of 2.7 and 3.3 -> results/v2/tables/; figures -> results/v2/figures/
└── results/v2/
    ├── main/, size/, validation/   config.json, consoles.csv, stations.csv (all CAD outputs)
    ├── datasets/                   planform.csv, part_geometry.csv, section_rigidity.csv,
    │                               console_properties.csv, validation/, README.md (model cards)
    ├── tables/                     acceptance.csv, fit_errors.csv, deflection_check.csv
    └── figures/                    v2_spanwise_models.png, v2_fit_errors.png, v2_deflection_example.png
```

Run from the repository root:

```
.venv14/bin/python doe/twospar_doe/run_doe_v2.py --stage all --workers 12
.venv14/bin/python doe/twospar_doe/datasets_v2.py
.venv14/bin/python doe/twospar_doe/analyze_v2.py
```

The v1 scripts (`run_doe.py`, `datasets.py`, `analyze.py`) and their results are unchanged.
`run_doe_v2.py` reuses the v1 console builder.

**Stand-in for the SplineCloud fits.** Until the models are fitted on SplineCloud,
`analyze_v2.py` uses `GridModels`: cubic tensor-product interpolants (not-a-knot) of the
main grid, solved directly. The checks then measure whether the grid resolves each model.
Repeat the validation check with the SplineCloud fits once they exist: the validation
tables in `datasets/validation/` serve exactly this purpose.

## 7. Validation results: `refined` grid (2026-12-17)

These results are for the `refined` grid. The `compact` grid has not been run yet.

**DoE run.** 828 consoles, none failed:

- `main`: 792 consoles, 18 216 sections;
- `size`: 16 consoles;
- `validation`: 20 consoles, 460 sections.

On 12 workers it took 11 minutes, at about 8 s per console.

**Datasets.**

| File | Rows | Models |
|---|---|---|
| `planform.csv` | 2 277 | 2 |
| `part_geometry.csv` | 18 216 | 24 |
| `section_rigidity.csv` | 18 216 | 7 |
| `console_properties.csv` | 792 | 4 |

**Acceptance checks** (`tables/acceptance.csv`): all pass.

| Check | Result | Criterion |
|---|---|---|
| Grid models vs. validation consoles: models within their limits | 35 of 35 | all |
| Largest per-model median error, section models | $4.7 \cdot 10^{-5}$ | $10^{-3}$ |
| Largest per-model median error, console models | $3.6 \cdot 10^{-6}$ | $10^{-3}$ |
| Size check, section responses ($L$ = 500 and 2000 vs. 1000 mm) | $4.8 \cdot 10^{-7}$ | $10^{-4}$ |
| Size check, console per-metre responses | $5.8 \cdot 10^{-7}$ | $10^{-4}$ |
| Composition 2.4 from the part geometry vs. CAD composite | $7 \cdot 10^{-16}$ | $10^{-9}$ |
| $\int_0^L m'\, dz$ vs. CAD console mass | $5.0 \cdot 10^{-4}$ | $10^{-3}$ |
| Tip deflection, composite models vs. CAD stations (20 validation consoles) | $3.6 \cdot 10^{-4}$ | $5 \cdot 10^{-3}$ |
| Tip deflection, part-geometry models + composition vs. CAD stations | $3.6 \cdot 10^{-4}$ | $5 \cdot 10^{-3}$ |
| Beam integrator vs. closed form | $3.1 \cdot 10^{-5}$ | $10^{-4}$ |
| Scaling law $Y/c_r^p$ along the 9 $c_r$ levels | $1.7 \cdot 10^{-4}$ (`Iy_foam_mm4`) | $10^{-3}$ |
| v1 coupling example reproduced by the v2 models | $w(L)$ = 79.45 mm vs. 79.44 mm; spar stress −27.31 MPa vs. −27.30 MPa | $5 \cdot 10^{-3}$ |

**Fit accuracy per model** (`tables/fit_errors.csv`, figure `v2_fit_errors.png`):

- Positions, areas and extreme fibres: below $10^{-4}$.
- Second moments and rigidities: below $4 \cdot 10^{-4}$, except the foam's own $I_x$ and $I_y$
  at the very tip of strongly tapered consoles. There they reach $1.75 \cdot 10^{-3}$, where the
  value is below 1 % of its maximum (limit $10^{-2}$).
- With 7 $c_r$ levels instead of 9, every second-moment model reached about $1.4 \cdot 10^{-3}$
  between 150 and 183 mm: the interpolation error of the $c_r^4$ law (3.5). This is why the
  grid has 9 levels.

**Findings.**

- **No dependence on $L$**, to $5 \cdot 10^{-7}$: leaving $L$ out of the section models is exact.
- **The $c_r$ scaling holds to $1.7 \cdot 10^{-4}$.** This is the CAD tolerance at the
  smallest consoles, not a physical effect. The models learn the CAD values as they are, so
  this does not limit them.
- **Interpolation needs a direct solver.** A fitter that solves with an absolute tolerance
  loses small values. With scipy's default iterative solver, the webs' own $I_y$, which spans
  about $10^5$ across the grid, was off by 2 %. Check the SplineCloud fits for this.
