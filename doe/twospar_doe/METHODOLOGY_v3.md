# DoE methodology v3: geometric meta-models of wing consoles

This document defines how CAD studies of wing consoles become SplineCloud meta-models that
are **purely geometric**. The materials enter only when the models are reused.

- Every model is a geometric property of one structural part, such as the area of the
  front spar in mm² or the second moment of the foam in mm⁴, as an explicit function of the
  span position, the root chord, the taper ratio and one family parameter.
- The rigidities, the mass and the stresses of any material combination are composed from
  these models at reuse, with textbook formulas: the transformed section, the cantilever
  beam, and the normal- and shear-stress formulas.
- Models are split into **primary** (needed for rigidity, loads, moments, normal and shear
  stresses), **helper** (convenience) and **validation** (material-bound CAD values used to
  check the composed results).
- The same inputs, units and part model set serve every structural family (two-spar,
  tubed, …), so the families can be compared directly.

The document has a **shared core** (section 2), valid for any family, and one **family
sheet** per build-up: the two-spar console (section 3) and an outline for the tubed console
(section 4).

Earlier versions:

- `METHODOLOGY.md` (v1): the similarity analysis, normalised one-input models.
- `METHODOLOGY_v2.md` (v2): explicit spanwise models in SI units, including composite
  rigidity models for plywood/XPS, with the validation run of 2026-12-17.

v3 keeps the inputs, the DoE and the composition of v2. It changes which models are primary,
and adds the shear-stress models.

Formulas are written in LaTeX (`$…$` inline, `$$…$$` display). Every symbol is defined
where it first appears and is listed in the nomenclature (2.2).

## TL;DR

**Approach.**

- A console of a given family is defined by four design numbers:
  - the root chord $c_r$;
  - the console length (semi-span) $L$;
  - the taper ratio $\mathrm{TR}$ (straight taper);
  - one family parameter. For the two-spar console this is the spar thickness relative to
    the root chord, $t_f/c_r$, constant along the span.
- A section at the relative span position $\eta$ depends on $(\eta, c_r, \mathrm{TR}$,
  family parameter$)$ but not on $L$. So every section model has these 4 inputs.
- Each structural part (front spar, rear spar, foam) gets the same **part model set** of 14
  geometric models: area, centroid, second moments about its own centroid, bounding box, and
  the first moments and cut widths for shear.
- At reuse, the user supplies the materials ($E_k$, $\rho_k$ per part) and composes:
  1. $EA$, the neutral axis, $EI_x$, $EI_y$, $EI_{xy}$ and the mass per unit span $m'$;
  2. the loads, shear forces and bending moments, by integrating along $z = L\eta$;
  3. curvatures and deflections;
  4. normal stresses at the extreme fibres, and shear stresses in every part.

**Model groups** (2.3):

| Group | Inputs | Models | Use |
|---|---|---|---|
| **Primary**: planform | $\eta$, $c_r$, $\mathrm{TR}$ | `chord [mm]` | loads per unit span |
| **Primary**: part model set, one dataset per structural component | $\eta$, $c_r$, $\mathrm{TR}$, family parameter | 14 per component: `A`, `xc`, `yc`, `Ix`, `Iy`, `Ixy`, `x min`, `x max`, `y min`, `y max`, `Q upper`, `b`, `Q aft`, `h` | rigidity, mass, normal and shear stresses |
| Helper | $\eta$, $c_r$, $\mathrm{TR}$ | `x LE [mm]` | global chordwise positions (centre of gravity) |
| Validation | $\eta$, $c_r$, $\mathrm{TR}$, family parameter | `EA`, `EIx`, `EIy`, `EIxy`, `m lin`, `x na`, `y na` (CAD, configured materials) | check the composed section |
| Validation | $c_r$, $\mathrm{TR}$, family parameter | `m/L`, `spar mass share`, `z cg/L`, `x cg` (CAD weighing) | check the integrated mass and centre of gravity |

For the two-spar console that is 43 primary models (1 + 3 × 14), 1 helper and 11 validation
models.

**What v3 changes from v2:**

- The composite EI and mass models become validation models.
- The geometry route becomes the only design route.
- The shear-stress models are added (`Q upper`, `b`, `Q aft`, `h`).
- The bounding box in $x$ (`x min`, `x max`) is now a model of every part.

## 1. Differences from v2

| v2 | v3 |
|---|---|
| Composite models (`EIx`, `m lin`, …) for plywood/XPS as the shortcut; part geometry as the alternative | Part geometry is the only design route; the composite models validate it |
| Part geometry: 8 models per part | Part model set: 14 models per part (adds the $x$ bounding box and four shear models) |
| Normal stresses only | Normal and shear stresses |
| All models in one category | Primary, helper and validation models |
| Console mass and centre of gravity as models | Integrated from the primary models; the CAD values validate the integration |

Unchanged from v2:

- the inputs $(\eta, c_r, \mathrm{TR}$, family parameter$)$;
- leaving $L$ out of the section models;
- the column-name style;
- the DoE presets (`compact`, `refined`) and the size and validation consoles;
- the transformed-section and beam formulas.

## 2. Shared core

### 2.1 Console definition and inputs

**Planform.** The console is straight-tapered, with the same airfoil at root and tip. Its
leading edge is placed by the chord alignment factor $a$: $a = 0.25$ keeps the
quarter-chord line straight and perpendicular to the root. At the relative span position
$\eta = z/L$ (0 at the root, 1 at the tip):

$$
c(\eta) = c_r \left[1 - (1 - \mathrm{TR})\,\eta\right], \qquad
x_\mathrm{LE}(\eta) = a\, c_r\, (1 - \mathrm{TR})\, \eta
$$

The wing area and aspect ratio used by the aerodynamic surrogates are ($S$ covers both
consoles, and the span is $b_w = 2L$):

$$
S = L\, c_r\, (1 + \mathrm{TR}), \qquad
\mathrm{AR} = \frac{b_w^2}{S} = \frac{4L}{c_r\,(1 + \mathrm{TR})}
$$

**$L$ is not a section input.** The section at $\eta$ is the airfoil scaled to $c(\eta)$,
with the structure placed by the family rule. Neither depends on $L$, so every section
quantity has the exponent 0 in $L$. This holds as long as:

- the family rule is written in terms of $\eta$ or the chord, never in metres along the
  span. A spar cut is given as $\eta_\mathrm{cut}$;
- the leading edge is placed by $a$, not by a sweep angle.

The v2 run confirmed the independence from $L$ to $5 \cdot 10^{-7}$ (v2, section 7). $L$
enters only through $dz = L\, d\eta$ when integrating along the span.

**Geometry source.** Every geometric response is measured on CAD solids, not on an analytic
idealisation of the section. Only the planform columns are written from the formulas above.
Section 2.11 describes how the solids are built and cut and how the properties are
integrated, with the tolerances involved. Section 3.6 describes the two-spar build.

**$c_r$ is an explicit input.** For a family whose structure scales with the chord, every
section quantity of length dimension $p$ grows as $c_r^p$. $c_r$ is kept as an input
anyway, for three reasons:

- families with parts of fixed absolute size (catalogue tubes, constant-thickness shells) do
  not scale this way;
- all families then share inputs and units;
- the scaling law, where it holds, is a check on the data (2.10).

**Family parameter.** One number sizes the structure. It is constant along the span, and the
rectangular DoE grid in $(c_r, \mathrm{TR}$, family parameter$)$ must contain only buildable
geometry.

### 2.2 Nomenclature

Each row is one quantity. Directional components share a row. Family-specific symbols are
listed in the family sheets.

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
| $b_w = 2L$ | wing span | m |
| $\mathrm{AR} = b_w^2/S$ | wing aspect ratio | – |

**Parts and materials**

| Symbol | Meaning | Unit |
|---|---|---|
| $k$ | part index (the parts are listed in each family sheet) | – |
| $E_k$ | Young's modulus of part $k$ | Pa |
| $\rho_k$ | density of part $k$ | kg/m³ |

**Part geometry** (the part model set, 2.3)

| Symbol | Meaning | Unit |
|---|---|---|
| $A_k$ | cross-section area of part $k$ | mm² |
| $x_{c,k}$, $y_{c,k}$ | centroid of part $k$ | mm |
| $I_{x,k}$, $I_{y,k}$ | second moments of area of part $k$ about its own centroid, about axes parallel to $x$ and $y$ | mm⁴ |
| $I_{xy,k}$ | product moment of area of part $k$ about its own centroid | mm⁴ |
| $x_{\mathrm{min},k}$, $x_{\mathrm{max},k}$ | chordwise extent of part $k$ (bounding box) | mm |
| $y_{\mathrm{min},k}$, $y_{\mathrm{max},k}$ | vertical extent of part $k$ (bounding box) | mm |
| $Q^{+}_{x,k}$ | first moment, about the part's centroidal axis parallel to $x$, of the part's area above that axis | mm³ |
| $b_k$ | total width of part $k$ along its centroidal axis parallel to $x$ (sum over its pieces) | mm |
| $Q^{+}_{y,k}$ | first moment, about the part's centroidal axis parallel to $y$, of the part's area aft of that axis | mm³ |
| $h_k$ | total height of part $k$ along its centroidal axis parallel to $y$ (sum over its pieces) | mm |

**Composed section** (computed at reuse)

| Symbol | Meaning | Unit |
|---|---|---|
| $EA$ | axial rigidity | N |
| $x_\mathrm{na}$, $y_\mathrm{na}$ | neutral axis (modulus-weighted centroid) | mm |
| $I^\mathrm{na}_{x,k}$, $I^\mathrm{na}_{y,k}$ | second moments of part $k$ about the neutral axis | mm⁴ |
| $EI_x$, $EI_y$ | flapwise and chordwise bending rigidity about the neutral axis | N·m² |
| $EI_{xy}$ | product bending rigidity about the neutral axis | N·m² |
| $m'$ | mass per unit span | kg/m |
| $s_{x,k}$, $s_{y,k}$ | share of part $k$ in $EI_x$ and $EI_y$ | – |

**Console totals**

| Symbol | Meaning | Unit |
|---|---|---|
| $m$ | console mass | kg |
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
| $V_x$, $V_y$ | shear forces of the section | N |
| $V_{x,k}$, $V_{y,k}$ | shear forces carried by part $k$ | N |
| $M_x$, $M_y$ | bending moments about $x$ (flapwise) and $y$ (chordwise) | N·m |
| $u$, $w$ | chordwise ($x$) and flapwise ($y$) deflection | m |
| $\sigma_k$ | normal (axial) stress in part $k$ | Pa |
| $\tau_{y,k}$, $\tau_{x,k}$ | largest transverse shear stress in part $k$ from $V_y$ and from $V_x$ | Pa |

Primes denote derivatives with respect to $z$: $w' = dw/dz$ (slope), $w'' = d^2w/dz^2$
(curvature).

### 2.3 Model groups

**Column names.** Plain words separated by spaces, with the unit in square brackets and
`[-]` for dimensionless quantities. The section inputs are `eta [-]`, `cr [mm]`, `TR [-]`
and the family parameter (two-spar: `tf/cr [-]`). Part names are the family's (two-spar:
`front`, `rear`, `foam`). Each dataset README lists, for every model:

- its group (primary, helper or validation);
- its meaning and unit;
- the exponent $p$ of $c_r$;
- the family constants.

**Primary: planform** (`primary/planform.csv`, inputs `eta [-]`, `cr [mm]`, `TR [-]`):

| Model | Symbol | Needed for |
|---|---|---|
| `chord [mm]` | $c$ | aerodynamic load per unit span (2.5) |

The chord is an exact linear formula (2.1). It is a model so that a SplineCloud-only
workflow is complete, and so that a different planform law could replace it.

**Primary: part model set**, one dataset per structural component
(`primary/<component>_geometry.csv`, section inputs). The two-spar files are
`front_spar_geometry.csv`, `rear_spar_geometry.csv` and `foam_geometry.csv`. Every file has
the same 14 response columns, with no part name in them, so the model names are identical
across components and families:

| Model | Symbol | Needed for |
|---|---|---|
| `A [mm^2]` | $A_k$ | $EA$, neutral axis, parallel-axis terms, $m'$ |
| `xc [mm]`, `yc [mm]` | $x_{c,k}$, $y_{c,k}$ | neutral axis, parallel-axis terms |
| `Ix [mm^4]`, `Iy [mm^4]` | $I_{x,k}$, $I_{y,k}$ | $EI_x$, $EI_y$ |
| `Ixy [mm^4]` | $I_{xy,k}$ | $EI_{xy}$ |
| `x min [mm]`, `x max [mm]` | $x_{\mathrm{min},k}$, $x_{\mathrm{max},k}$ | normal stress from $M_y$ (extreme fibres) |
| `y min [mm]`, `y max [mm]` | $y_{\mathrm{min},k}$, $y_{\mathrm{max},k}$ | normal stress from $M_x$ (extreme fibres) |
| `Q upper [mm^3]` | $Q^{+}_{x,k}$ | shear stress from $V_y$ |
| `b [mm]` | $b_k$ | shear stress from $V_y$ |
| `Q aft [mm^3]` | $Q^{+}_{y,k}$ | shear stress from $V_x$ |
| `h [mm]` | $h_k$ | shear stress from $V_x$ |

The set is the same for every part and every family. Some members can be negligible for a
given family. For example, a thin web's own $I_y$ is at most 1.7 % of $EI_y$ in the two-spar
console (3.3). These members stay in the set, so that the composition never depends on the
family.

**Helper** (`helper/leading_edge.csv`): `x LE [mm]`, the local leading edge. It is needed only to
express chordwise positions in the root frame, such as $x_\mathrm{cg}$ or a global load
reference line. It is an exact linear formula (2.1).

**Validation** (`validation/`). These are CAD values for the configured materials. They are
not used in design, only to check the composed results (2.10):

| Dataset | Inputs | Models |
|---|---|---|
| `validation/section_rigidity.csv` | section inputs | `EA [N]`, `EIx [N m^2]`, `EIy [N m^2]`, `EIxy [N m^2]`, `m lin [kg/m]`, `x na [mm]`, `y na [mm]` (CAD transformed section) |
| `validation/console_properties.csv` | $c_r$, $\mathrm{TR}$, family parameter | `m/L [kg/m]`, `spar mass share [-]`, `z cg/L [-]`, `x cg [mm]` (CAD weighing) |
| `validation/consoles/` | the same layout (`primary/`, `helper/`, `validation/`) at the Latin-hypercube validation consoles | never used for fitting |

A user with other materials ignores the first two tables. The geometry they validate is
the same.

**Exponents of $c_r$** (families that scale with the chord; 2.10):

| Models | $p$ |
|---|---|
| `chord`, `x LE`, `xc`, `yc`, `x min`, `x max`, `y min`, `y max`, `b`, `h`, `x na`, `y na`, `x cg` | 1 |
| `A`, `EA`, `m lin`, `m/L` | 2 |
| `Q upper`, `Q aft` | 3 |
| `Ix`, `Iy`, `Ixy`, `EIx`, `EIy`, `EIxy` | 4 |
| `spar mass share`, `z cg/L` | 0 |

**Aerodynamics** (external): $c_l(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)$ and
$c_d(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)$, based on the local chord. If they return a
chord-weighted coefficient instead, convert it as described in v1, section 6.1.

### 2.4 Composition: section rigidity and mass

At each $\eta$, read the part model set at $(\eta, c_r, \mathrm{TR}$, family parameter$)$
and choose the materials $(E_k, \rho_k)$. The transformed section is:

$$
\begin{aligned}
EA &= \sum_k E_k A_k, \qquad
x_\mathrm{na} = \frac{1}{EA} \sum_k E_k A_k\, x_{c,k}, \qquad
y_\mathrm{na} = \frac{1}{EA} \sum_k E_k A_k\, y_{c,k} \\
I^\mathrm{na}_{x,k} &= I_{x,k} + A_k \left(y_{c,k} - y_\mathrm{na}\right)^2, \qquad
I^\mathrm{na}_{y,k} = I_{y,k} + A_k \left(x_{c,k} - x_\mathrm{na}\right)^2 \\
EI_x &= \sum_k E_k\, I^\mathrm{na}_{x,k}, \qquad
EI_y = \sum_k E_k\, I^\mathrm{na}_{y,k} \\
EI_{xy} &= \sum_k E_k \left[ I_{xy,k} + A_k \left(x_{c,k} - x_\mathrm{na}\right)\left(y_{c,k} - y_\mathrm{na}\right) \right] \\
m' &= \sum_k \rho_k A_k
\end{aligned}
$$

This is the parallel-axis theorem applied to each part, weighted by its modulus. Convert mm
to m before mixing with SI moduli: $1\ \mathrm{mm}^2 = 10^{-6}\ \mathrm{m}^2$ and
$1\ \mathrm{mm}^4 = 10^{-12}\ \mathrm{m}^4$.

The **stiffness shares** of the parts, used for the shear split (2.7), are:

$$
s_{x,k} = \frac{E_k\, I^\mathrm{na}_{x,k}}{EI_x}, \qquad
s_{y,k} = \frac{E_k\, I^\mathrm{na}_{y,k}}{EI_y}, \qquad
\sum_k s_{x,k} = \sum_k s_{y,k} = 1
$$

**Spanwise steps.** A part that ends at $\eta_\mathrm{cut}$ contributes nothing beyond it:
set all its models to zero there. The models themselves stay smooth.

**Console totals.** These are integrals of the composed section along the span:

$$
m = L \int_0^1 m'\, d\eta, \qquad
\frac{z_\mathrm{cg}}{L} = \frac{\int_0^1 \eta\, m'\, d\eta}{\int_0^1 m'\, d\eta}, \qquad
x_\mathrm{cg} = \frac{\int_0^1 \left(x_\mathrm{LE} + x_{m}\right) m'\, d\eta}{\int_0^1 m'\, d\eta}
$$

where $x_m = \sum_k \rho_k A_k\, x_{c,k} / m'$ is the chordwise mass centroid of the
section.

### 2.5 Composition: loads, shear forces and bending moments

Resolve the aerodynamic coefficients into the section axes (no twist):

$$
c_n = c_l \cos\alpha + c_d \sin\alpha, \qquad c_c = c_d \cos\alpha - c_l \sin\alpha
$$

The loads per unit span are lift minus structural weight along $y$, and the chord force along
$x$ (positive aft), with the chord $c$ in metres:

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
surface, and the positive $M_y$ compresses the trailing-edge side. It follows that
$dM_x/dz = -V_y$ and $dM_y/dz = -V_x$.

### 2.6 Composition: deflections and normal stresses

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

Normal stress in part $k$ at a section point $(x, y)$:

$$
\sigma_k = -E_k \left[ w''\,(y - y_\mathrm{na}) + u''\,(x - x_\mathrm{na}) \right]
$$

The stress is linear in $x$ and $y$, so its extremes over a part lie at the corners of the
part's bounding box: $x \in \lbrace x_{\mathrm{min},k}, x_{\mathrm{max},k}\rbrace$,
$y \in \lbrace y_{\mathrm{min},k}, y_{\mathrm{max},k}\rbrace$.

- The corners need not belong to the part. For a curved boundary (a web's top following the
  airfoil, or the foam contour), the corner value is conservative.
- For the two-spar webs the margin is small (v1, section 6.7). For the foam, the box corners
  lie outside the airfoil, so the foam value is an upper bound. If the margin matters,
  extract the contour fibres as a family-specific model.

### 2.7 Composition: shear stresses

**Shear carried by each part.** All parts share the curvature, so part $k$ carries the
moment $s_{x,k} M_x$ about the neutral axis (for $EI_{xy} = 0$). Differentiating along the
span gives the shear force it carries:

$$
V_{y,k} = -\frac{d}{dz}\left(s_{x,k}\, M_x\right) = s_{x,k}\, V_y - M_x\, \frac{d s_{x,k}}{dz}, \qquad
V_{x,k} = s_{y,k}\, V_x - M_y\, \frac{d s_{y,k}}{dz}
$$

The second term is the taper correction. In a tapered console with constant spar thickness,
the spar share grows towards the tip, so the moment shifts between the parts. Compute it
numerically from $s_{x,k}(\eta)$ on the $\eta$ grid. By construction, $\sum_k V_{y,k} = V_y$
and $\sum_k V_{x,k} = V_x$.

**Largest shear stress in each part** (Jourawski's formula at the part's centroidal axis):

$$
\tau_{y,k} = \frac{V_{y,k}\, Q^{+}_{x,k}}{I_{x,k}\, b_k}, \qquad
\tau_{x,k} = \frac{V_{x,k}\, Q^{+}_{y,k}}{I_{y,k}\, h_k}
$$

For a rectangular web of height $h$ and thickness $t$, this gives the textbook
$\tau_{y} = 1.5\, V_{y,k}/(h\, t)$, since $Q^{+}_x = t h^2/8$ and $I_x = t h^3/12$. That is a
check of the models (2.10).

**Assumptions** (the limits are discussed in section 5):

- Each part carries the shear of its own bending moment. Shear transfer across the bond
  lines between parts (web–foam) is not modelled.
- The largest shear stress of a part lies at its own centroidal axis. In a composite section
  the neutral fibre of part $k$ is at $y_\mathrm{na}$, not at $y_{c,k}$. The offset is small when
  the parallel-axis terms are small (for the two-spar console: at most 0.2 % of $EI_x$, 3.3).
- The product rigidity is neglected in the shear split ($EI_{xy}^2/(EI_x EI_y)$ is at most
  $2.5 \cdot 10^{-3}$ for the two-spar console).
- A part made of several pieces (the foam: three pieces between the webs) is treated as one,
  with $b_k$ and $h_k$ summed over the pieces. This gives the mean shear stress along the
  cut, not the stress in each piece.
- Tapered depth (the Résal effect) and torsion are not included.

### 2.8 Algorithm

```
inputs: family, c_r, L, TR, family parameter, materials {k: (E_k, rho_k)}, q∞, α, n
AR = 4 L / (c_r (1 + TR))                           # for the aero surrogates only
η grid: 201 uniform points; z = L η
for each η:
    c = chord(η, c_r, TR)
    part set of every part k = models(η, c_r, TR, family parameter)
    EA, x_na, y_na, EI_x, EI_y, EI_xy, m', s_x,k, s_y,k = transformed section (2.4)
    c_l, c_d = aero surrogates(η, TR, AR, α)  ->  c_n, c_c
    q_y = q∞ c c_n − n g m',   q_x = q∞ c c_c
V, M:      cumulative trapezoidal integration from the tip (2.5)
w'', u'':  unsymmetric bending; w, u: integration from the root (2.6)
σ_k:       at the bounding-box corners of every part (2.6)
V_k, τ_k:  shear split with the taper correction, Jourawski at the centroidal axes (2.7)
report:    w(L), u(L), max |σ_k| and max |τ_k| per part with their η, m, z_cg, x_cg
```

`coupling.py` already implements the transformed section, the beam integration and the
normal stresses (v2: `compose_section`, `solve_cantilever`, `bending_response_v2`). The
shear split and the shear stresses are new. Integrating on 201 points instead of 801 changes
the tip deflection by $2 \cdot 10^{-4}$ (v1, section 10).

**Validity.** The beam is Euler–Bernoulli: linear-elastic parts, perfect bonding, no shear
deformation, no torsion. The deflection is small, $w(L)/L \lesssim 0.1$. Shear deformation
grows as $(c_r/L)^2$, so short consoles need the check of v1, section 8.6. For the
foam-cored two-spar console, shear deformation of the foam is the first effect to check.

### 2.9 Comparing families

The families share the inputs $\eta$, $c_r$ and $\mathrm{TR}$, the part model set and the
units. Their family parameters differ, so compare them at equal console mass or at equal
root rigidity $EI_x$, not at equal parameter values:

1. For a planform $(c_r, L, \mathrm{TR})$ and the materials, find each family's parameter
   that gives the target mass or the target root $EI_x$ (both composed, 2.4).
2. Plot $EI_x(\eta)$ and $m'(\eta)$ of the families together.
3. Compose the tip deflection and the peak normal and shear stresses for the same flight
   condition.
4. Repeat over the planform box to map where each family is lighter for equal deflection
   or strength.

### 2.10 DoE rules and acceptance checks

**DoE rules, for every family:**

1. **Main grid:** a full factorial in $c_r$ × $\mathrm{TR}$ × family parameter, with every
   console built at one reference length $L_\mathrm{ref}$ and cut at the $\eta$ stations.
   - Use at least 8 geometric levels of $c_r$ over 150–500 mm. A cubic spline through a pure
     $c_r^4$ law is off by at most 0.15 % with 7 levels, 0.081 % with 8 and 0.045 % with 9
     (v2, 3.5).
   - Space every input to the fastest law a response follows along it. The foam's second
     moments grow as the chord to the fourth power, and the chord is $c_r\,[1-(1-\mathrm{TR})\eta]$.
     So along $c_r$ and $\mathrm{TR}$ use geometric levels, and grade the $\eta$ stations
     towards the tip (3.5). With 8 uniform stations and TR levels 0.2, 0.3, …, a cubic spline
     through this law is off by up to 4 % near the tip of the most tapered consoles.
   - A direction in which every response is at most cubic needs only a few levels: 5 levels of
     the two-spar family parameter fit as well as 8 (3.5).
2. **Size check:** the corners of the grid in $c_r$, $\mathrm{TR}$ and the family parameter,
   built at two other lengths. Every section response must match the main grid.
3. **Validation consoles:** about 20 consoles with random $(c_r, \mathrm{TR}$, family
   parameter$)$ inside the box (Latin hypercube), never used for fitting. They are cut at the
   grid's $\eta$ stations and midway between them, so that the checks also test the
   interpolation along $\eta$.
4. **Each console is weighed** from its CAD solids, for the validation console models.

**Acceptance checks** (run by the analysis script, with the fitted models or a stand-in
interpolant of the main grid):

| Check | Compares | Criterion |
|---|---|---|
| Primary models at the validation consoles | fitted primary models vs. CAD | $\le 10^{-3}$ relative; $\le 10^{-2}$ where the response is below 1 % of its maximum |
| Composed section vs. validation section models | 2.4 from the fitted primary models vs. CAD `EA`, `EIx`, `EIy`, `EIxy`, `m lin`, `x na`, `y na` at the validation consoles | $\le 10^{-3}$ relative ($EI_{xy}$ relative to $\sqrt{EI_x EI_y}$, neutral axis relative to the chord) |
| Composed section vs. CAD composite, same data | 2.4 from the raw part data vs. the CAD transformed section | $\le 10^{-9}$ relative (round-off) |
| Integrated console totals vs. validation console models | $m/L$, $z_\mathrm{cg}/L$, $x_\mathrm{cg}$ integrated from the fitted primary models vs. CAD weighing | $\le 10^{-3}$ |
| Size check | section responses at other $L$ vs. the main grid | $\le 10^{-4}$ relative |
| Tip deflection | primary models route vs. CAD stations, validation consoles | $\le 0.5\,\%$ |
| Beam integrator | uniform beam, triangular load largest at the root, $w_\mathrm{tip} = q_0 L^4/(30\, EI)$ with $q_0$ the root value of the load per unit span | $\le 10^{-4}$ |
| Shear split | $\sum_k V_{y,k}$ vs. $V_y$ and $\sum_k V_{x,k}$ vs. $V_x$ | $\le 10^{-9}$ relative |
| Shear models of rectangular parts | $Q^{+}_{x,k} / (I_{x,k}\, b_k)$ vs. $1.5/A_k$ for the webs | $\le 1\,\%$ (the web top follows the airfoil) |
| Scaling law (families that scale with the chord) | $Y/c_r^p$ along the $c_r$ levels at equal $(\eta, \mathrm{TR}$, family parameter$)$ | constant to $\le 10^{-3}$; reported for the other families |

**Fitting note.** Responses span several decades. $I$ in mm⁴ ranges from about 0.2 to
$5 \cdot 10^6$ across the two-spar grid. Fitters with an absolute tolerance lose the small
values: scale each response to $O(1)$ before fitting, or check the relative fit error per
model. v2 found a 2 % error on the webs' own $I_y$ from exactly this (v2, section 7).

### 2.11 Geometry source: CAD construction and property extraction

The datasets come from CAD solids built with CadQuery on the OpenCascade (OCC) kernel, the
same solids that can be exported to STEP. This section describes, step by step, how a
response value is obtained, and what limits its accuracy.

**1. Airfoil curve.** The profile is the airfoil's SplineCloud curve: a parametric B-spline
fitted to the tabulated coordinates of the airfoil collection. For NACA 4412 and 2412 it is
a single cubic B-spline with 13 control points. The control points are
scaled by the chord and passed to OCC unchanged (`Geom_BSplineCurve`), so the CAD profile is
exactly the fitted spline. Consequences:

- The spline approximates the coordinates; it does not interpolate them. Its leading edge
  can lie slightly ahead of $x = 0$: for NACA 2412 the foam's `x min` is $-5 \cdot 10^{-4}\,c$.
  This is part of the geometry and scales with the chord like any other position.
- The curve is open at the trailing edge, at $y = \pm 0.13\,\%\,c$. The sketch closes it
  with a straight segment, so the trailing edge is blunt with a thickness of $0.26\,\%\,c$.
  This matches the finite trailing edge of the NACA thickness formula.

**2. Lofting.** The root and tip profiles are placed in planes parallel to the root, at
$z = 0$ and $z = L$, with the tip leading edge moved aft by $a\,(c_r - c_\mathrm{tip})$. They
are joined by a loft through these two sections (`loft()`, not ruled). With two sections of
the same B-spline, the lofted surface is linear between the two profiles. Every
intermediate section is then the airfoil scaled to $c(\eta)$ and placed at
$x_\mathrm{LE}(\eta)$, which is the assumption behind leaving $L$ out (2.1). The data confirm
it: the total section area divided by $c(\eta)^2$ is constant along the span to
$2.8 \cdot 10^{-5}$, and the size check shows no dependence on $L$ to $2 \cdot 10^{-7}$.

**3. Parts.** The structural parts are built from the airfoil body with boolean operations
(OCC's general fuse: intersection and cut). The family sheet gives the rules (two-spar:
3.6). Booleans work with OCC's absolute tolerances, of the order of $10^{-7}$ mm for
coincident geometry.

**4. Section cut.** At each station the solids of every part are intersected with an
unbounded plane $z = \eta L$ parallel to the root. The result is a set of planar faces per
part (two-spar: one face per web, three for the foam). At $\eta = 0$ and $\eta = 1$ the cut
plane is moved $10^{-6} L$ into the body ($10^{-3}$ mm for $L = 1000$ mm). A cut exactly on an
end face is ill-defined for the boolean. A response that grows as $c^p$ changes by
$p\,(1 - \mathrm{TR})/\mathrm{TR} \cdot 10^{-6}$ at the tip: at most $1.6 \cdot 10^{-5}$, for the
second moments ($p = 4$) at $\mathrm{TR} = 0.2$.

**5. Area, centroid and second moments.** For each face, OCC integrates over the surface
(`BRepGProp.SurfaceProperties`) and returns:

- the area $A$ and the centroid $(x_c, y_c)$;
- the matrix of inertia about the face's own centroid. For a face normal to $z$, its
  diagonal terms are $I_x = \int (y - y_c)^2\, dA$ and $I_y = \int (x - x_c)^2\, dA$. Its
  off-diagonal term is the product moment with OCC's sign convention,
  $-\int (x - x_c)(y - y_c)\, dA$, which the code negates.

The integration is Gaussian over the face's parameter domain, with the order set by the
degree of the boundary curves. A part made of several faces is combined with the
parallel-axis theorem about the part's centroid. Positions are converted to the dataset
frame by subtracting the local leading edge, $x - x_\mathrm{LE}(\eta)$. There is no twist
or dihedral, so $y$ is unchanged.

**6. Bounding box.** The extreme fibres `x min`, `x max`, `y min`, `y max` come from the
optimal bounding box of the part's faces (`BRepBndLib.AddOptimal`). This box is computed
from the exact geometry, not from a tessellation, so it carries no added margin. For
example, a web edge at $37.3125$ mm is returned as $37.3124999$ mm.

**7. Shear geometry.** For each face of a part, with $(x_c, y_c)$ the centroid of the whole
part:

- `Q upper`: the face is intersected with a rectangle covering everything above
  $y = y_c$, padded by 10 % of the part's extent plus 1 mm. The area and centroid of the
  result give its first moment about $y = y_c$.
- `Q aft`: the same, with a rectangle covering everything aft of $x = x_c$.
- `b`, `h`: the face is intersected with the straight line $y = y_c$ (for `h`: $x = x_c$).
  The lengths of the resulting segments are measured with OCC's curve integration
  (`BRepGProp.LinearProperties`).

The contributions of all faces of the part are summed. This is the same intersection
machinery as the section cut, so it carries the same absolute tolerances. Checks:

- For the webs, `b` equals the spar thickness to $10^{-6}$.
- On a real foam section, `Q upper` balances the first moment of the area below the axis
  to $8 \cdot 10^{-5}$.

**8. Mass and centre of gravity.** The console mass, its spar and foam shares and the CAD
centre of gravity come from volume integration of each solid
(`BRepGProp.VolumeProperties`). This uses adaptive integration with the relative tolerance
`VOLUME_INTEGRATION_TOLERANCE` $= 10^{-6}$. The default `Solid.Volume()` integrates with a
fixed order and is inaccurate on the lofted B-spline bodies: up to $-28\,\%$ for the airfoil
body of a straight console. The weighed mass agrees with the integral of the section
masses $m'$ to $10^{-5}$ (2.10).

**9. Analytic values.** Only these responses are written from formulas rather than
measured on the CAD sections:

- `chord`, from $c_r[1 - (1 - \mathrm{TR})\eta]$;
- `x LE`, from $a\,c_r(1 - \mathrm{TR})\eta$.

Both are exact by construction of the loft (step 2). The closed-form expressions in the
family sheets (web edges, rectangle shear, camber-slope product moment, tubes) are used only
as checks of the measured data.

**10. What limits the accuracy.** Most error sources are far below the fit error of the
models:

- **OCC's absolute tolerances.** They act on the booleans, the section cut and the
  integration. Relative to a response, they matter most for the smallest consoles and the
  smallest responses, such as the foam's second moments at the tip of a strongly tapered
  console. They show up as deviations from the exact $c_r^p$ scaling law of
  $4 \cdot 10^{-5}$ – $1.7 \cdot 10^{-4}$, worst at $c_r = 150$ mm. The share of each source
  (boolean, cut, Gaussian integration) has not been isolated.
- **End-plane shift** at $\eta = 0$ and 1: at most $1.6 \cdot 10^{-5}$ relative (step 4).
- **Composition round-off:** the transformed section composed from the extracted part data
  reproduces the CAD composite to $7 \cdot 10^{-16}$.

The accuracy of a reused result is therefore set by the fit of the models between grid
points, up to $8 \cdot 10^{-4}$ (3.5), and by the beam idealisation (2.8). The CAD data
themselves are not the limiting factor.

## 3. Family sheet: two-spar console

### 3.1 Parts and constants

Built by `cquav.wing.twospar_console.TwoSparWingConsole`:

| Part $k$ | Description | Configured material |
|---|---|---|
| `front` | full-depth vertical web, thickness $t_f$, centred at $x = 0.25\, c$ | plywood: $E = 7.0$ GPa, $\rho = 640$ kg/m³ |
| `rear` | full-depth vertical web, thickness $t_r = 0.5\, t_f$, centred at $x = 0.70\, c$ | plywood |
| `foam` | the rest of the airfoil, three pieces between the webs | XPS: $E = 25$ MPa, $\rho = 30$ kg/m³ |

Family constants: NACA 4412 at root and tip; no twist, no dihedral, no shell; $a = 0.25$; the
spar positions; $t_r/t_f = 0.5$. The configured materials are used only for the validation
models. The primary models hold for any materials.

### 3.2 Family parameter

| Symbol | Meaning | Column | Range |
|---|---|---|---|
| $t_f$ | front-spar thickness, constant along the span | – | – |
| $t_r$ | rear-spar thickness, $0.5\, t_f$ | – | – |
| $t_f/c_r$ | relative spar thickness (family parameter) | `tf/cr [-]` | 0.25–2 % |

$t_f/c_r$ is used rather than $t_f$ in mm, so that the grid stays buildable. At
$c_r = 150$ mm it means $t_f = 0.375$–3 mm, and at 500 mm it means 1.25–10 mm.

### 3.3 Weight of each term (from the v2 `refined` run)

The share of each transformed-section term across the 18 216 stations of the v2 run, with the
configured materials. This shows which members of the part model set carry the rigidity of
this family:

| Rigidity | Term | Share: min / median / max |
|---|---|---|
| $EI_x$ | front spar, own $I_x$ | 53 % / 80 % / 88 % |
| | rear spar, own $I_x$ | 6 % / 9 % / 11 % |
| | foam, own $I_x$ | 1 % / 10 % / 40 % |
| | each $A\,d^2$ term | at most 0.2 % |
| $EI_y$ | rear spar, $A\,d_x^2$ | 30 % / 61 % / 73 % |
| | front spar, $A\,d_x^2$ | 17 % / 22 % / 23 % |
| | foam, own $I_y$ | 2 % / 16 % / 52 % |
| | spar webs, own $I_y$ | at most 1.7 % |
| $EI_{xy}$ | every term, relative to $\sqrt{EI_x EI_y}$ | at most 4 % |

- The foam carries 17–91 % of the mass. Its stiffness matters at thin spars: up to 40 % of
  $EI_x$ and 52 % of $EI_y$.
- $EI_{xy}^2/(EI_x EI_y)$ is at most $2.5 \cdot 10^{-3}$, so the product rigidity changes the
  flapwise curvature by at most 0.25 %.
- With other materials these shares change, which is why every member of the set stays
  primary.

**Members known in closed form for this family.** These are useful as checks, not as
replacements:

- the webs' $x_{\mathrm{min},k}$, $x_{\mathrm{max},k}$: $0.25\, c \mp t_f/2$ and
  $0.70\, c \mp t_r/2$;
- the webs' own $I_y$: $h\, t^3/12$ to within 0.4 %;
- the webs' shear models: $Q^{+}_x/(I_x b) \approx 1.5/A$.

### 3.4 Expected scaling (validation)

The two-spar structure scales with the chord. At equal $(\eta, \mathrm{TR}, t_f/c_r)$ every
model is an exact power of $c_r$, with the exponents of 2.3. The v2 run confirmed this to
$1.7 \cdot 10^{-4}$, the CAD tolerance at the smallest consoles.

### 3.5 DoE grid

`run_doe_v3.py --grid` (the same presets as `run_doe_v2.py`) selects a preset.
`--eta-spacing` (`graded`, `uniform` or `adaptive`) and `--n-eta` override its stations.

| Input | `compact` (default) | Count | `refined` (2026-12-17 run) | Count |
|---|---|---|---|---|
| $\eta$ | graded: 0, 0.231, 0.436, 0.614, 0.763, 0.881, 0.963, 1 | 8 | adaptive: 0, 0.05, …, 0.90, 0.925, 0.95, 0.975, 1 | 23 |
| $c_r$ [mm] | 150, 178, 212, 251, 298, 354, 421, 500 (geometric) | 8 | 150, 174, 203, 236, 274, 318, 370, 430, 500 | 9 |
| $\mathrm{TR}$ | 0.2, 0.224, 0.289, 0.382, 0.512, 0.69, 0.856, 1.0 (optimised) | 8 | 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, …, 1.0 | 11 |
| $t_f/c_r$ | 0.25, 0.5, 1.0, 1.5, 2.0 % | 5 | 0.25, 0.50, …, 2.00 % | 8 |
| Consoles / sections | | 320 / 2 560 | | 792 / 18 216 |

The graded stations are $\eta = 1 - (1-u)^{1.7}$ with $u$ uniform. The exponent 1.7 minimises
the worst cubic-spline error of the chord-to-the-fourth law over $0.2 \le \mathrm{TR} \le 1$:
$9.3 \cdot 10^{-4}$, against $3.9 \cdot 10^{-2}$ for uniform stations.

The TR levels minimise the worst cubic-spline error of $\mathrm{TR}^4$, the law of the foam's
second moments at the tip: $4.6 \cdot 10^{-4}$. The levels are dense at both ends, where the
spline's end conditions act. Geometric levels reach $2.9 \cdot 10^{-3}$, mostly in the wide
last interval 0.795–1. On the $(\eta, \mathrm{TR})$ grid the worst error of the chord-to-the-fourth
law is $9.4 \cdot 10^{-4}$ (median $4.7 \cdot 10^{-5}$), against $3.0 \cdot 10^{-3}$ with
geometric TR levels and $4.2 \cdot 10^{-2}$ for the first layout. Laws of degree 3 or less
(the webs' $I_x$ grows as the cube of the chord) are reproduced exactly by any layout.

**Why 5 levels of $t_f/c_r$.** The responses are nearly polynomial in $t_f/c_r$ of degree at
most 3: the webs' areas and $I_x$ are linear in their thickness, their own $I_y$ is cubic,
and the foam loses the web area. A cubic spline reproduces these exactly. Refitting the first
v3 run with 5 of its 8 levels left every fit error at the validation consoles unchanged (worst
away from the tip $8.6 \cdot 10^{-4}$ against $8.8 \cdot 10^{-4}$). With 4 levels it doubled.

**History.** The first v3 run (2026-12-18) used 8 uniform stations, TR levels
0.2, 0.3, …, 0.85, 1.0, and 8 levels of $t_f/c_r$ (preset `compact_uniform`, 512 consoles,
4 096 sections). It failed two checks, both at the tip of the validation console
$c_r = 196$ mm, $\mathrm{TR} = 0.223$: foam $I_x$, $I_y$ off by $2.7 \cdot 10^{-2}$, and composed
$EI_y$ off by $1.5 \cdot 10^{-3}$. Compared with the 23 stations of the v2 `refined` run, the same
models were off by up to $4.7 \cdot 10^{-2}$ between its $\eta$ stations.

The second v3 run (2026-12-18, preset `compact_geometric`: geometric TR levels, graded
$\eta$, 5 levels of $t_f/c_r$, 320 consoles, 2 560 sections) passed every check except the
per-model fit limit. The foam's $I_x$ and $I_y$ exceeded $10^{-3}$ at 10 and 9 of 300
validation stations: up to $1.5 \cdot 10^{-3}$, at the tips of consoles with
$\mathrm{TR} = 0.85$–$0.95$, inside the last TR interval. The composed rigidities there were
within $3 \cdot 10^{-4}$ of CAD. The worst error at the strongly tapered console fell from
$2.7 \cdot 10^{-2}$ to $2.7 \cdot 10^{-3}$, below its small-value limit. The current TR levels
address the remaining failures.

The first run with the current preset (2026-12-18, NACA 2412, `--airfoil "NACA 2412"`, 320
consoles, 2 560 sections, 2.7 min on 12 workers) passed every check. All 42 primary models
were within $10^{-3}$ at the 300 validation stations, including the midpoints between the
$\eta$ stations. The worst was the foam's $I_y$ at $8.2 \cdot 10^{-4}$, against
$9.4 \cdot 10^{-4}$ predicted, and no longer at the tip. The composed section was within
$7.4 \cdot 10^{-4}$ of CAD, and the tip deflection within $7.2 \cdot 10^{-4}$. The NACA 4412
family has not yet been rerun with this preset.

The taper ratio spans $0.2 \le \mathrm{TR} \le 1$ in every stage: the grid levels, the size check
and the validation consoles, which are drawn inside the grid's range. Both presets build at
$L_\mathrm{ref} = 1000$ mm. Both add 16 size-check consoles (the
corners at $L = 500$ and 2000 mm) and 20 Latin-hypercube validation consoles.

### 3.6 Two-spar build in CAD

How `TwoSparWingConsole` builds the parts (steps 2–3 of 2.11):

- **Airfoil body:** the loft of the root and tip profiles, with no shell, twist or dihedral.
- **Spar boxes:** for each spar, a loft between two rectangles, of width $t$ (the spar
  thickness) and height $2\,c_r$. The rectangles are centred at $x = x_\mathrm{ch}\,c_r$ in the
  root plane and at $x = x_\mathrm{LE}(1) + x_\mathrm{ch}\,c_\mathrm{tip}$ in the tip plane, with
  $x_\mathrm{ch} = 0.25$ (front) or $0.70$ (rear). Between the two planes, the spar centre
  moves linearly, as $x_\mathrm{LE}(\eta) + x_\mathrm{ch}\,c(\eta)$. So at every station the web is
  centred at the same chord fraction, and its width in the section plane is exactly $t$:
  the spar thickness is constant along the span and measured along $x$. The box faces are
  planar. The box is taller than any section, so the airfoil surfaces trim it.
- **Webs:** each spar box intersected with the airfoil body. The top and bottom of each web
  therefore follow the real upper and lower surfaces. This is why a web's own $I_{xy}$ is
  not zero but $I_y$ times the camber-line slope at the web: positive at the front spar
  and negative at the rear spar for NACA 2412 and 4412.
- **Foam:** the airfoil body with both spar boxes cut out. Its section has three faces:
  ahead of the front spar, between the spars, and behind the rear spar.

## 4. Family sheet: tubed console (outline)

To be completed when the tubed console is modelled. These points follow from the shared core:

- **Parts:** the foam and one or more tubes, possibly with a spar web. Each part gets the full
  part model set.
- **Tube models:** a round tube is known in closed form: $A = \pi(D^2 - d^2)/4$,
  $I_x = I_y = \pi(D^4 - d^4)/64$, $I_{xy} = 0$, $Q^{+}_x = (D^3 - d^3)/12$, $b = D - d$ (two
  walls). Here $D$ and $d$ are the outer and inner diameters, and $\pi$ is the circle
  constant. Only its position depends on the airfoil. Tabulating the tube's models anyway
  keeps the composition identical across families and checks the CAD.
- **Family parameter:** the tube size. A catalogue tube has an outer diameter and a wall
  thickness: tie the wall to $D$ through the catalogue, or fix it, to stay within 4 inputs.
  Whether $D$ is given in mm or as a ratio is open. The tube must fit inside the airfoil
  depth at the tip, so a grid in mm contains tubes that don't fit.
- **Early cut:** give it as $\eta_\mathrm{cut}$ and set the tube's models to zero beyond it
  (2.4).
- **Scaling law:** a tube of fixed size does not scale with $c_r$. The check is reported, not
  required.
- **Shear:** a closed thin-walled tube carries shear around its wall. Jourawski's formula at
  the centroidal axis, with $b$ the two wall thicknesses, gives the standard
  $\tau \approx 2V/A$ for a thin tube.

## 5. Limits and extensions

- **Range.** Do not extrapolate outside the fitted box of each family.
- **Shear transfer between parts.** 2.7 lets each part carry the shear of its own moment.
  Bond-line shear between the webs and the foam, which keeps them bending together, is not
  computed. A sandwich or shear-flow model would be needed for bond strength.
- **Torsion** is not covered: no torsion constant, no shear centre, no torsional shear
  stress. A closed-cell model of the webs and foam (Bredt, v1 section 8.6) would add one
  torsion constant per section as a new primary model.
- **Shear deformation** (Timoshenko) and **tapered-depth shear** (Résal effect) are not
  included.
- **Spanwise steps** in the family parameter make the properties discontinuous in $\eta$.
  Model each segment's parts separately and switch between them in the composition.
- **Another airfoil, or other positions or ratios,** make a new family sheet. The airfoil is
  selected with `--airfoil` (a name of the cquav collection, or a unique short form such as
  `"NACA 2412"`; `--airfoil-group` for other groups). `run_doe_v3.py` then writes to
  `results/v3_<airfoil>/` (for example `results/v3_naca2412/`), and `datasets_v3.py` and
  `analyze_v3.py` take the same `--airfoil` to find that folder. The airfoil enters the
  stand-in loads through its zero-lift angle, read from its polar at $Re = 10^6$. The v1
  reference check exists only for NACA 4412. For other airfoils the analysis reports the same
  example console without a criterion.
- **Reynolds number.** The aerodynamic surrogates are assumed independent of it.

## 6. Implementation status

| Item | Status |
|---|---|
| Item | File | Status |
|---|---|---|
| CAD: area, centroid, own second moments, bounding box per part | `run_doe_v2.py` (`part_record`) | done |
| CAD: $Q^{+}_x$, $b$, $Q^{+}_y$, $h$ per part: each face is intersected with the half-plane above (aft of) the part's centroidal axis, and with the axis line for the cut lengths | `run_doe_v3.py` (`shear_geometry`, `station_v3`) | written; tested on a rectangle, a ring and a two-piece part; not yet run on the DoE |
| DoE grid presets, size and validation consoles | `run_doe_v2.py`, reused by `run_doe_v3.py` | done |
| Datasets: one geometry file per component in `primary/`, plus `helper/`, `validation/` and the README | `datasets_v3.py` | written; tested on v2 data with synthetic shear columns |
| Composition: transformed section, beam, normal stresses | `coupling.py` (`compose_section`, `solve_cantilever`) | done (v2) |
| Composition: stiffness shares, shear split with the taper correction, shear stresses, integrated console totals | `coupling.py` (`compose_section_v3`, `shear_split`, `integrate_console`, `bending_response_v3`) | written; tested against closed forms (uniform cantilever: $w_\mathrm{tip}$, $\sigma$, $\tau = 1.5\,V/A$, mass) |
| Acceptance checks of 2.10, figures | `analyze_v3.py` | written; tested on v2 data with synthetic shear columns |
| Smoke-test viewer: consoles in the 3D viewer with the station cuts, section drawings of every part's shear-model geometry, the 14 models per component along the span | `smoke_v3.ipynb`, `smoke_view_v3.py` | done; smoke run passed (11 consoles) |

Order of the first v3 run (from the repository root):

```
.venv14/bin/python doe/twospar_doe/run_doe_v3.py --stage all --smoke --workers 8   # then smoke_v3.ipynb
.venv14/bin/python doe/twospar_doe/run_doe_v3.py --stage all --workers 12
.venv14/bin/python doe/twospar_doe/datasets_v3.py
.venv14/bin/python doe/twospar_doe/analyze_v3.py
```

The results go to `results/v3/`. The `compact` grid takes a few minutes on 12 workers, plus
the cost of splitting the faces.

## 7. Results carried over from v2

The v2 `refined` run (v2, section 7) already validates the core of v3 for the two-spar
console:

- **Geometry route.** Tip deflection composed from the part-geometry models with the
  materials matched the CAD stations to $3.6 \cdot 10^{-4}$ on the 20 validation consoles. The
  composite EI models gave the same result.
- **Composition.** The transformed section composed from the part data matched the CAD
  composite to $7 \cdot 10^{-16}$.
- **Fit accuracy** of the part models: positions and areas better than $10^{-4}$; second
  moments better than $4 \cdot 10^{-4}$ (foam at the extreme tip: $1.75 \cdot 10^{-3}$, below 1 %
  of its maximum).
- **Independence from $L$** to $5 \cdot 10^{-7}$; the $c_r$ scaling law to $1.7 \cdot 10^{-4}$.

These results come from the `refined` grid. The `compact` grid and the new shear models
are validated with the first v3 run.
