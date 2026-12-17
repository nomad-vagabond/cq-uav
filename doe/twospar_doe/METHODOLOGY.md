# DoE methodology: two-spar console rigidity and mass surrogates

This document defines how the two-spar console study is set up and why. It covers:

- the analytical relations that reduce the problem's dimensionality;
- the choice of independent variables for the design of experiments (DoE);
- the datasets the DoE produces for surrogate models on SplineCloud;
- how the structural surrogates are coupled with aerodynamic surrogates
  $c_l(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)$ and $c_d(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)$
  to estimate bending deflection and stress under real loads;
- how the method generalises to other build-up rules (shells, tubes, I-spars, sandwich
  skins) and to spanwise steps (section 8).

`PLAN.md` records the history of the study: the first full-factorial run, the fixes to
`TwoSparWingConsole` and the findings that led to this methodology. The code lives in
this folder (section 9).

Formulas are written in LaTeX (`$…$` inline, `$$…$$` display), as rendered by GitHub,
VS Code and Jupyter. Every symbol is defined where it first appears and is listed in the
nomenclature of section 2.1.

## TL;DR

### Approach

The console is a cantilever made of a foam airfoil and two plywood spar webs, with
spars of constant thickness $t_f$ (front) and $t_r = 0.5\,t_f$ (rear). It is modelled as
an Euler–Bernoulli beam with a transformed (stiffness-weighted) section. Four exact
reductions make the problem small enough for surrogates with at most 4 inputs:

1. **Sections are similar figures** (3.1). Scaled by the local chord $c$, every section
   depends on a single number: the local relative spar thickness $\tilde t_f = t_f/c$.
2. **Materials separate from geometry** (3.2–3.3). The CAD gives material-independent
   geometric moments $\tilde A$, $\tilde Q$, $\tilde I$ of each part. Any spar/foam pair
   turns them into the normalised rigidities $\widetilde{EI}$ and the normalised mass per
   unit span $\tilde m'$. These relate to the SI values by
   $EI = E_\mathrm{foam}\, c^4\, \widetilde{EI}$ and $m' = \rho_\mathrm{foam}\, c^2\, \tilde m'$,
   where $E_\mathrm{foam}$ and $\rho_\mathrm{foam}$ are the foam modulus and density.
3. **The span enters only through the chord law** (3.4). With the relative span position
   $\eta$ (0 at the root, 1 at the tip), the taper ratio $\mathrm{TR}$ and the relative chord
   $\hat c(\eta) = c/c_r = 1 - (1-\mathrm{TR})\,\eta$, the root-relative spar thickness
   $\hat t_f = t_f/c_r$ gives the local value $\tilde t_f = \hat t_f/\hat c(\eta)$. So
   $EI(\eta)$ and $m'(\eta)$ of any tapered console follow from the one-input section
   curves.
4. **Wing area $S$ and aspect ratio $\mathrm{AR}$ drop out** of every dimensionless
   structural property (3.6). They come back only through the planform scales: the root
   chord $c_r$ and the semi-span $L$ (2.2). In the coupled problem they enter through two
   flexibility numbers, $\Pi_q$ (aerodynamic load) and $\Pi_g$ (weight) (6.5).

The DoE samples the CAD model only where these reductions need data (section 4). Its
stages `spanwise` and `check` confirm the reductions against independent CAD consoles
(4.5, section 10).

### Structure of results

| Stage (`run_doe.py`) | What it samples | Output folder |
|---|---|---|
| `sections` | 63 prismatic sections, $\tilde t_f = 0.05 \dots 12\,\%$ | `results/sections/` |
| `spanwise` | 72 tapered consoles ($\mathrm{TR} \times \hat t_f$, 9 × 8), 21 stations each | `results/spanwise/` |
| `check` | 16 consoles at other $S$ and $\mathrm{AR}$ | `results/check/` |

`datasets.py` turns the raw stage results into four dimensionless SplineCloud datasets in
`results/datasets/` (section 5). `analyze.py` runs the acceptance checks and writes the
figures to `results/figures/` and `results/tables/`.

### Models: inputs and responses

| Model (dataset) | Inputs | Responses | Role |
|---|---|---|---|
| Geometric moments (`section_geometry.csv`) | $\tilde t_f$ | $\tilde A$, $\tilde Q_x$, $\tilde Q_y$, $\tilde I_x$, $\tilde I_y$, $\tilde I_{xy}$ of each part; extreme fibres $x_\mathrm{ch,min/max}$, $y_\mathrm{ch,min/max}$ | any material pair (3.3); stresses (6.7) |
| **Section properties** (`section_properties.csv`) | $\tilde t_f$ | $\widetilde{EI}_x$, $\widetilde{EI}_y$, $\widetilde{EI}_{xy}$, $\widetilde{EI}_{x,\mathrm{eff}}$, $\tilde m'$, $\widetilde{EA}$, neutral axis $x_\mathrm{ch,na}$, $y_\mathrm{ch,na}$ | **main structural model** (plywood/XPS) |
| Spanwise properties (`spanwise_properties.csv`) | $\eta$, $\mathrm{TR}$, $\hat t_f$ | the same properties in root-chord units ($\widehat{EI}_x$, $\hat m'$, …) and local-chord units | alternative to the section curves (5) |
| Console properties (`console_properties.csv`) | $\mathrm{TR}$, $\hat t_f$ | console mass $\hat m$, spar mass share, CG ($z_\mathrm{cg}/L$, $x_\mathrm{cg}/c_r$), weight tip-deflection coefficient $K_g$ | weight and balance; weight part of $w_\mathrm{tip}$ |
| Aerodynamics (external) | $\eta$, $\mathrm{TR}$, $\mathrm{AR}$, $\alpha$ | local lift and drag coefficients $c_l$, $c_d$ | loads (6.1–6.2) |
| Aero tip-deflection coefficient (optional, `deflection_influence_dataset()`) | $\mathrm{TR}$, $\mathrm{AR}$, $\alpha$, $\hat t_f$ | $K_q$ | aerodynamic part of $w_\mathrm{tip}$ (6.6) |

Here $\alpha$ is the angle of attack. The hats and tildes mark normalisation by the root
chord and by the local chord, as defined in 2.1.

### Model reuse: computing the actual bending deflection

For a design $(S, \mathrm{AR}, \mathrm{TR}, t_f)$, materials $(E_\mathrm{foam}, \rho_\mathrm{foam})$
and a flight condition (dynamic pressure $q_\infty$, angle of attack $\alpha$, load factor $n$),
`coupling.bending_response()` chains the models (6.8):

1. **Planform** (2.2): $c_r$, $L$ and $\hat c(\eta)$ from $S$, $\mathrm{AR}$, $\mathrm{TR}$;
   then $\hat t_f = t_f/c_r$.
2. **Structure:** evaluate the section-property curves at $\tilde t_f = \hat t_f/\hat c(\eta)$
   on an $\eta$ grid and scale them to SI units:
   $EI_x(\eta) = E_\mathrm{foam}\, c_r^4\, \hat c^4\, \widetilde{EI}_x$ (likewise $EI_y$, $EI_{xy}$) and
   $m'(\eta) = \rho_\mathrm{foam}\, c_r^2\, \hat c^2\, \tilde m'$.
3. **Aerodynamics:** $c_l$, $c_d$ at $(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)$, resolved into
   the normal- and chord-force coefficients $c_n$, $c_c$. The loads per unit span are lift
   minus weight, $q_y = q_\infty c\, c_n - n\, g\, m'$ (with $g$ the gravitational
   acceleration), and $q_x = q_\infty c\, c_c$ (6.2).
4. **Beam:** integrate from the tip to get the shear forces $V_x$, $V_y$ and bending moments
   $M_x$, $M_y$ (6.3). The curvatures follow from the unsymmetric-bending relation, and
   integrating twice from the clamped root gives the flapwise deflection $w(\eta)$ and the
   chordwise deflection $u(\eta)$ (6.4).
5. **Stresses:** spar stresses at the extreme fibres from `section_geometry.csv` (6.7).

**Shortcut without drag coupling** (6.6): the tip deflection follows from two
coefficients and the two flexibility numbers, with no integration at all:

$$
\frac{w_\mathrm{tip}}{L} = \Pi_q\, K_q(\mathrm{TR}, \mathrm{AR}, \alpha, \hat t_f) - \Pi_g\, K_g(\mathrm{TR}, \hat t_f),
\qquad
\Pi_q = \frac{q_\infty}{E_\mathrm{foam}} \left(\frac{L}{c_r}\right)^3,
\quad
\Pi_g = \frac{n\, g\, \rho_\mathrm{foam}\, L}{E_\mathrm{foam}} \left(\frac{L}{c_r}\right)^2
$$

Drag coupling adds a correction of order $\widetilde{EI}_{xy}^2/(\widetilde{EI}_x \widetilde{EI}_y) \le 2.5 \cdot 10^{-3}$ for the current section. One set of
section curves therefore serves every planform, material pair and flight condition. Only
the aerodynamic surrogates and $K_q$ depend on the airfoil's aerodynamics.

## 1. Model and assumptions

**Console geometry** (as built by `cquav.wing.twospar_console.TwoSparWingConsole`):

- straight-tapered planform, the same airfoil at root and tip (NACA 4412), no twist, no
  dihedral;
- leading edge at $x_\mathrm{LE}(\eta) = a\,(c_r - c(\eta))$, where $\eta$ is the relative
  span position (0 at the root, 1 at the tip), $c_r$ the root chord, $c(\eta)$ the local
  chord and $x_\mathrm{LE}$ the chordwise position of the local leading edge. With the
  chord alignment factor $a = 0.25$, the quarter-chord line is straight and perpendicular
  to the root;
- two full-depth vertical plywood webs:
  - front spar of constant thickness $t_f$, centred at the chord fraction $x_\mathrm{ch,f} = 0.25$;
  - rear spar of constant thickness $t_r = 0.5\, t_f$, centred at $x_\mathrm{ch,r} = 0.70$;
- the rest of the airfoil is XPS foam: three pieces, since the spars split it;
- no shell, no cut-outs.

**Structural model.**

- Euler–Bernoulli beam along the span axis $z$, clamped at the root.
- Cross-sections are cut parallel to the root (the plane $z = \mathrm{const}$).
- Linear-elastic, isotropic materials, and small deflections.
- Shear deformation and torsion are neglected.
- Section properties come from the transformed-section method: rigidities about the
  modulus-weighted centroid (section 3.3).

**Materials** (`cquav/constants.py`):

| | Young's modulus $E$ | density $\rho$ |
|---|---|---|
| spars, `PLYWOOD` | $E_\mathrm{spar} = 7.0$ GPa | $\rho_\mathrm{spar} = 640$ kg/m³ |
| foam, `XPS_FOAM` | $E_\mathrm{foam} = 25$ MPa | $\rho_\mathrm{foam} = 30$ kg/m³ |

The foam is the reference material, and its properties carry the units. The spars are
stiffer and heavier by the ratios

$$
\frac{E_\mathrm{spar}}{E_\mathrm{foam}} = 280, \qquad \frac{\rho_\mathrm{spar}}{\rho_\mathrm{foam}} = 21.3
$$

## 2. Notation and planform relations

### 2.1 Nomenclature

Each row is one quantity. Only directional components of the same quantity share a row
(e.g. $I_x$, $I_y$, $I_{xy}$).

**Conventions.**

| Mark | Meaning |
|---|---|
| tilde, e.g. $\tilde A$, $\tilde t_f$, $\widetilde{EI}_x$ | normalised with the **local** chord $c$ (rigidities also with $E_\mathrm{foam}$, masses with $\rho_\mathrm{foam}$): $\tilde A = A/c^2$, $\tilde t_f = t_f/c$, $\widetilde{EI}_x = EI_x/(E_\mathrm{foam} c^4)$ |
| hat, e.g. $\hat c$, $\hat t_f$, $\widehat{EI}_x$ | normalised with the **root** chord $c_r$ and the console length $L$: $\hat c = c/c_r$, $\hat t_f = t_f/c_r$, $\widehat{EI}_x = EI_x/(E_\mathrm{foam} c_r^4)$, $\hat w = w/L$ |
| subscript $\mathrm{ch}$ | chord frame: coordinates in local-chord units, measured from the local leading edge |
| subscript $\mathrm{na}$ | neutral axis (the modulus-weighted centroid) |
| subscript $k$ | part $k$ of the section: front spar, rear spar, foam ("spars" = front + rear) |
| subscripts $f$, $r$ | front and rear spar, on $t$ and $x_\mathrm{ch}$ |
| subscripts $x$, $y$, $xy$ | about the $x$ axis (the chord line) or the $y$ axis on $Q$, $I$, $EI$, $M$; along $x$ or $y$ on $q$, $V$ |
| subscripts $q$, $g$ | caused by the aerodynamic load (dynamic pressure $q_\infty$) or by the structural weight (gravity $g$), on $\Pi$, $\hat M$, $K$ |
| primes, e.g. $w''$ | derivatives with respect to $z$ |
| $\xi$ | integration variable along the span, in $\eta$ units |
| $O(\cdot)$ | terms of the order of the argument, e.g. $O(\tilde t_\mathrm{shell}^2)$: quadratic and higher |

**Axes and planform.**

| Symbol | Meaning |
|---|---|
| $x$, $y$, $z$ | global axes, origin at the root leading edge: $x$ along the root chord towards the trailing edge, $y$ normal to the chord (up), $z$ along the span |
| $S$ | wing area (whole wing) |
| $b$ | wing span |
| $\mathrm{AR} = b^2/S$ | aspect ratio |
| $c_r$ | root chord |
| $c_\mathrm{tip}$ | tip chord |
| $\mathrm{TR} = c_\mathrm{tip}/c_r$ | taper ratio |
| $L = b/2$ | console length (semispan); $z \in [0, L]$ |
| $\eta = z/L$ | relative span position |
| $c(\eta)$ | local chord |
| $\hat c(\eta) = c/c_r$ | relative local chord (chord law): 1 at the root, $\mathrm{TR}$ at the tip |
| $\bar c = S/b$ | mean geometric chord |
| $a$ | chord alignment factor (0.25): the chord fraction whose locus is a straight line perpendicular to the root |
| $x_\mathrm{LE}(\eta)$ | $x$ of the local leading edge |
| $x_\mathrm{ch} = (x - x_\mathrm{LE})/c$, $y_\mathrm{ch} = y/c$ | chord-frame coordinates (leading edge at the origin, chord line at $y_\mathrm{ch} = 0$) |

**Spars and materials.**

| Symbol | Meaning |
|---|---|
| $t_f$ | front spar web thickness [mm], constant along the span |
| $t_r$ | rear spar web thickness [mm], $t_r = 0.5\, t_f$ in this study |
| $\hat t_f = t_f/c_r$ | front spar thickness relative to the root chord: the design variable |
| $\tilde t_f = t_f/c$ | front spar thickness relative to the local chord, $\tilde t_f = \hat t_f/\hat c$ |
| $\tilde t_r = t_r/c$ | rear spar thickness relative to the local chord |
| $x_\mathrm{ch,f}$ | front spar centre, as a chord fraction (0.25) |
| $x_\mathrm{ch,r}$ | rear spar centre, as a chord fraction (0.70) |
| $E_\mathrm{spar}$ | Young's modulus of the spar material (plywood) |
| $\rho_\mathrm{spar}$ | density of the spar material |
| $E_\mathrm{foam}$ | Young's modulus of the foam (the reference material) |
| $\rho_\mathrm{foam}$ | density of the foam |
| $E_k$ | Young's modulus of part $k$ |
| $\rho_k$ | density of part $k$ |

**Section properties** (section 3).

| Symbol | Meaning |
|---|---|
| $\Omega_k$ | region of part $k$ in the chord frame |
| $dA_\mathrm{ch}$ | area element in the chord frame |
| $A$ | cross-sectional area [m²] |
| $Q_x$, $Q_y$ | first moments of area (static moments) about the $x$ and $y$ axes [m³] |
| $I_x$, $I_y$, $I_{xy}$ | second moments of area (area moments of inertia) and product of inertia [m⁴] |
| $\tilde A$ | normalised area $A/c^2$ |
| $\tilde Q_x$, $\tilde Q_y$ | normalised first moments $Q/c^3$ |
| $\tilde I_x$, $\tilde I_y$, $\tilde I_{xy}$ | normalised second moments $I/c^4$ |
| $EA$ | axial rigidity [N] |
| $EI_x$, $EI_y$, $EI_{xy}$ | flapwise (about $x$), chordwise (about $y$) and product bending rigidities about the neutral axis [N·m²] |
| $EI_{x,\mathrm{eff}}$ | effective flapwise rigidity under a pure flapwise moment [N·m²] |
| $\widetilde{EA}$ | normalised axial rigidity $EA/(E_\mathrm{foam} c^2)$ |
| $\widetilde{EI}_x$, $\widetilde{EI}_y$, $\widetilde{EI}_{xy}$ | normalised bending rigidities $EI/(E_\mathrm{foam} c^4)$ |
| $\widetilde{EI}_{x,\mathrm{eff}}$ | normalised effective flapwise rigidity $EI_{x,\mathrm{eff}}/(E_\mathrm{foam} c^4)$ |
| $\widehat{EI}_x$, $\widehat{EI}_y$, $\widehat{EI}_{xy}$ | bending rigidities in root-chord units, $EI/(E_\mathrm{foam} c_r^4)$ |
| $\widehat{EA}$ | axial rigidity in root-chord units, $EA/(E_\mathrm{foam} c_r^2)$ |
| $x_\mathrm{na}$, $y_\mathrm{na}$ | neutral-axis position in the global frame |
| $x_\mathrm{ch,na}$, $y_\mathrm{ch,na}$ | neutral-axis position in the chord frame |
| $m'$ | mass per unit span [kg/m] |
| $\tilde m'$ | normalised mass per unit span $m'/(\rho_\mathrm{foam} c^2)$ |
| $\hat m'$ | mass per unit span in root-chord units, $m'/(\rho_\mathrm{foam} c_r^2)$ |
| $m$ | console mass [kg] |
| $m_\mathrm{spar}$ | spar mass of a console [kg] |
| $\hat m$ | normalised console mass $m/(\rho_\mathrm{foam} c_r^2 L)$ |
| $z_\mathrm{cg}$ | spanwise position of the console's centre of gravity |
| $x_\mathrm{cg}$ | chordwise position of the console's centre of gravity |

**Loads and response** (section 6).

| Symbol | Meaning |
|---|---|
| $\alpha$ | wing angle of attack |
| $V_\infty$ | airspeed |
| $\rho_\infty$ | air density |
| $q_\infty = \tfrac{1}{2}\rho_\infty V_\infty^2$ | dynamic pressure |
| $n$ | load factor |
| $g$ | gravitational acceleration, 9.81 m/s² |
| $c_l$ | local lift coefficient, based on the local chord |
| $c_d$ | local drag coefficient, based on the local chord |
| $c_n$ | local normal-force coefficient (normal to the chord) |
| $c_c$ | local chord-force coefficient (along the chord, positive aft) |
| $q_x$, $q_y$ | distributed loads per unit span along $x$ and $y$ [N/m] |
| $V_x$, $V_y$ | shear forces along $x$ and $y$ [N] |
| $M_x$, $M_y$ | bending moments about $x$ (flapwise) and $y$ (chordwise) [N·m] |
| $w$ | flapwise deflection, along $y$ |
| $u$ | chordwise deflection, along $x$ |
| $w_\mathrm{tip}$ | flapwise deflection of the tip |
| $u_\mathrm{tip}$ | chordwise deflection of the tip |
| $\hat w = w/L$ | normalised flapwise deflection |
| $\hat u = u/L$ | normalised chordwise deflection |
| $\varepsilon$ | axial strain |
| $\sigma_k$ | axial stress in part $k$ |
| $\hat M_{x,q}$, $\hat M_{y,q}$ | normalised flapwise and chordwise bending moments from the aerodynamic load (6.5) |
| $\hat M_{x,g}$ | normalised flapwise bending moment from the structural weight (6.5) |
| $\Pi_q$ | aerodynamic flexibility number (6.5) |
| $\Pi_g$ | weight flexibility number (6.5) |
| $K_q$ | aerodynamic tip-deflection coefficient (6.6) |
| $K_g$ | weight tip-deflection coefficient (6.6) |
| $N$ | number of $\eta$ grid points in the coupling solver |

**Generalised build-up rules** (section 8).

| Symbol | Meaning |
|---|---|
| $\ell_i$ | absolute length $i$ of a build-up rule [mm] |
| $n_\ell$ | number of absolute lengths of a rule |
| $\tilde\ell_i = \ell_i/c$ | local section parameter |
| $\tilde{\boldsymbol\ell}$ | vector of the local section parameters |
| $E_\mathrm{ref}$ | Young's modulus of the reference material |
| $\rho_\mathrm{ref}$ | density of the reference material |
| $G_\mathrm{ref}$ | shear modulus of the reference material |
| $G_k$ | shear modulus of part $k$ |
| $t_\mathrm{shell}$ | shell (skin) thickness |
| $D$ | tube outer diameter |
| $t_\mathrm{wall}$ | tube wall thickness |
| $x_\mathrm{ch,tube}$, $y_\mathrm{ch,tube}$ | tube centre in the chord frame |
| $x_\mathrm{ch,spar}$ | I-spar centre, as a chord fraction |
| $t_\mathrm{web}$ | I-spar web thickness |
| $t_\mathrm{fl}$ | I-spar flange thickness |
| $b_\mathrm{fl}$ | I-spar flange width |
| $y_u$ | upper airfoil surface ordinate, in chord units |
| $y_l$ | lower airfoil surface ordinate, in chord units |
| $\tilde h = y_u - y_l$ | local relative airfoil thickness |
| $\bar y = (y_u + y_l)/2$ | local mid-height of the airfoil, in chord units |
| $t_\mathrm{face}$ | sandwich face thickness |
| $t_\mathrm{core}$ | sandwich core thickness |
| $s$ | arc length along the airfoil outline, in chord units |
| $\tilde P$ | airfoil perimeter, in chord units |
| $C_x$, $C_y$ | first moments of the airfoil outline (8.3) |
| $C_{xx}$, $C_{yy}$, $C_{xy}$ | second moments of the airfoil outline (8.3) |
| $\eta_j$ | breakpoint of a span layout |
| $n_\mathrm{seg}$ | number of segments of a span layout |
| $\ell_i^{(j)}$ | value of $\ell_i$ in segment $j$ |
| $\eta_j^-$, $\eta_j^+$ | inboard and outboard limits at a breakpoint |
| $A_s$ | shear area |
| $GA_s$ | shear rigidity [N] |
| $\widetilde{GA}_s$ | normalised shear rigidity $GA_s/(G_\mathrm{ref} c^2)$ |
| $\Phi$ | Timoshenko shear-deformation parameter (8.6) |
| $w_s$ | flapwise deflection due to shear |
| $J$ | torsion constant [m⁴] |
| $\tilde J$ | normalised torsion constant $J/c^4$ |
| $A_\mathrm{enc}$ | area enclosed by the midline of a closed cell |
| $x_\mathrm{ch,sc}$, $y_\mathrm{ch,sc}$ | shear centre in the chord frame |

### 2.2 Planform relations

All exact:

$$
\begin{aligned}
b &= \sqrt{\mathrm{AR}\, S}, \qquad L = \frac{b}{2} \\
c_r &= \frac{2S}{(1 + \mathrm{TR})\, b} = \frac{2\sqrt{S/\mathrm{AR}}}{1 + \mathrm{TR}} \\
\frac{L}{c_r} &= \frac{\mathrm{AR}\,(1 + \mathrm{TR})}{4} \\
\hat c(\eta) &= \frac{c(\eta)}{c_r} = 1 - (1 - \mathrm{TR})\,\eta \\
x_\mathrm{LE}(\eta) &= a\, c_r\, (1 - \mathrm{TR})\, \eta
\end{aligned}
$$

## 3. Similarity analysis: which variables matter

### 3.1 Sections are similar figures

At station $\eta$ the section is the root airfoil scaled by $c(\eta)$, with the leading
edge moved to $x_\mathrm{LE}(\eta)$. The spar webs sit at the fixed chord fractions $x_\mathrm{ch,f}$
and $x_\mathrm{ch,r}$. Their thickness is constant along the span, so relative to the local chord they
get thicker towards the tip.

In the chord frame $(x_\mathrm{ch}, y_\mathrm{ch})$, the section is therefore completely defined by
(with the thickness ratio $t_r/t_f$, the spar positions $x_\mathrm{ch,f}$, $x_\mathrm{ch,r}$ and the
airfoil fixed):

$$
\tilde t_f(\eta) = \frac{t_f}{c(\eta)} = \frac{\hat t_f}{\hat c(\eta)}
$$

In the general notation of section 8, $\tilde t_f$ is the single local section
parameter $\tilde\ell_1 = t_f/c$ of this rule.

Two stations of *any* two consoles with the same $\tilde t_f$ are the same figure,
up to scale. This is the key reduction. $S$, $\mathrm{AR}$, $\mathrm{TR}$, $\hat t_f$ and
$\eta$ reach a section only through the two quantities $c(\eta)$ and
$\tilde t_f(\eta)$.

It holds for any $a$, i.e. any planform sweep: the root-parallel cut of a ruled loft
between two similar sections is again a similar section.

### 3.2 Geometric moments: material-independent section properties

Let $\Omega_k$ be the region of part $k$ in the chord frame, with the area element
$dA_\mathrm{ch} = dx_\mathrm{ch}\, dy_\mathrm{ch}$. Its area and its first and second moments,
about the leading edge and the chord line, are pure geometry. They are the usual section
properties (area $A$, first moments $Q$, second moments $I$) divided by $c^2$, $c^3$ and
$c^4$; the tilde marks this normalisation:

$$
\begin{aligned}
\tilde A_k &= \frac{A_k}{c^2} = \int_{\Omega_k} dA_\mathrm{ch} \\
\tilde Q_{x,k} &= \int_{\Omega_k} y_\mathrm{ch}\, dA_\mathrm{ch}, &
\tilde Q_{y,k} &= \int_{\Omega_k} x_\mathrm{ch}\, dA_\mathrm{ch} \\
\tilde I_{x,k} &= \int_{\Omega_k} y_\mathrm{ch}^2\, dA_\mathrm{ch}, &
\tilde I_{y,k} &= \int_{\Omega_k} x_\mathrm{ch}^2\, dA_\mathrm{ch}, &
\tilde I_{xy,k} &= \int_{\Omega_k} x_\mathrm{ch}\, y_\mathrm{ch}\, dA_\mathrm{ch}
\end{aligned}
$$

The subscripts follow the beam convention: $\tilde Q_x$ and $\tilde I_x$ are taken about
the chordwise $x$ axis (the chord line), so $\tilde I_x$ is the geometric counterpart of
$EI_x$.

Each one is a function of $\tilde t_f$ only (for a fixed $t_r/t_f$, $x_\mathrm{ch,f}$,
$x_\mathrm{ch,r}$ and airfoil). The study stores them for $k$ = front spar, rear spar and foam, and for the spar
material as a whole (front + rear).

### 3.3 Composite section properties for any material pair

The neutral axis depends on the stiffness ratio, so $EI$ cannot simply be summed over the
parts. It can be assembled exactly from the geometric moments of 3.2.

Each part enters with its modulus ratio $E_k/E_\mathrm{foam}$ (280 for the spars, 1 for the
foam) and its density ratio $\rho_k/\rho_\mathrm{foam}$ (21.3 and 1):

$$
\begin{aligned}
\widetilde{EA} &= \sum_k \frac{E_k}{E_\mathrm{foam}}\, \tilde A_k &&\left(EA = E_\mathrm{foam}\, c^2 \widetilde{EA}\right) \\
x_\mathrm{ch,na} &= \frac{1}{\widetilde{EA}} \sum_k \frac{E_k}{E_\mathrm{foam}}\, \tilde Q_{y,k}, \quad
y_\mathrm{ch,na} = \frac{1}{\widetilde{EA}} \sum_k \frac{E_k}{E_\mathrm{foam}}\, \tilde Q_{x,k} &&\text{(neutral axis)} \\[4pt]
\widetilde{EI}_x &= \sum_k \frac{E_k}{E_\mathrm{foam}}\, \tilde I_{x,k} - \widetilde{EA}\, y_\mathrm{ch,na}^2 &&\left(EI_x = E_\mathrm{foam}\, c^4 \widetilde{EI}_x\right) \\
\widetilde{EI}_y &= \sum_k \frac{E_k}{E_\mathrm{foam}}\, \tilde I_{y,k} - \widetilde{EA}\, x_\mathrm{ch,na}^2 &&\left(EI_y = E_\mathrm{foam}\, c^4 \widetilde{EI}_y\right) \\
\widetilde{EI}_{xy} &= \sum_k \frac{E_k}{E_\mathrm{foam}}\, \tilde I_{xy,k} - \widetilde{EA}\, x_\mathrm{ch,na}\, y_\mathrm{ch,na} &&\left(EI_{xy} = E_\mathrm{foam}\, c^4 \widetilde{EI}_{xy}\right) \\
\widetilde{EI}_{x,\mathrm{eff}} &= \widetilde{EI}_x - \frac{\widetilde{EI}_{xy}^2}{\widetilde{EI}_y} &&\left(EI_{x,\mathrm{eff}} = E_\mathrm{foam}\, c^4 \widetilde{EI}_{x,\mathrm{eff}}\right) \\[4pt]
\tilde m' &= \sum_k \frac{\rho_k}{\rho_\mathrm{foam}}\, \tilde A_k = 21.3\, \tilde A_\mathrm{spars} + \tilde A_\mathrm{foam} &&\left(m' = \rho_\mathrm{foam}\, c^2 \tilde m'\right)
\end{aligned}
$$

In brackets are the dimensional properties they normalise: the axial rigidity
$EA$, the flapwise ($EI_x$, about the $x$ axis), chordwise ($EI_y$) and product ($EI_{xy}$)
bending rigidities about the neutral axis, the effective flapwise rigidity
$EI_{x,\mathrm{eff}}$ and the mass per unit span $m'$. In the global frame the neutral
axis is at $x_\mathrm{na} = x_\mathrm{LE} + c\, x_\mathrm{ch,na}$ and
$y_\mathrm{na} = c\, y_\mathrm{ch,na}$.

- $\widetilde{EI}_x$ (flapwise) is the primary rigidity for lift.
- $\widetilde{EI}_y$ (chordwise) and $\widetilde{EI}_{xy}$ (product) are needed for drag loads and
  for stresses, because the cambered section with spars at different depths has rotated principal axes.
- $\widetilde{EI}_{x,\mathrm{eff}}$ is the flapwise rigidity under a pure flapwise moment $M_x$:
  the curvature is $M_x / (E_\mathrm{foam} c^4 \widetilde{EI}_{x,\mathrm{eff}})$, which equals the
  $\widetilde{EI}_x$ result when $\widetilde{EI}_{xy} = 0$.

These normalised properties are also stored directly for the PLYWOOD/XPS pair, as
$\widetilde{EI}_x(\tilde t_f), \dots, \tilde m'(\tilde t_f)$.

### 3.4 Spanwise distributions: TR and η enter through the chord law

Insert $c = c_r\,\hat c(\eta)$ and $\tilde t_f = \hat t_f/\hat c(\eta)$:

$$
\begin{aligned}
\widehat{EI}_x(\eta) &= \frac{EI_x(\eta)}{E_\mathrm{foam}\, c_r^4} = \hat c^4\, \widetilde{EI}_x\!\left(\frac{\hat t_f}{\hat c}\right)
\qquad \text{(the same for } EI_y,\ EI_{xy},\ EI_{x,\mathrm{eff}}\text{)} \\
\hat m'(\eta) &= \frac{m'(\eta)}{\rho_\mathrm{foam}\, c_r^2} = \hat c^2\, \tilde m'\!\left(\frac{\hat t_f}{\hat c}\right) \\
\widehat{EA}(\eta) &= \frac{EA(\eta)}{E_\mathrm{foam}\, c_r^2} = \hat c^2\, \widetilde{EA}\!\left(\frac{\hat t_f}{\hat c}\right)
\end{aligned}
$$

So the η-explicit description is a function of three inputs $(\eta, \mathrm{TR}, \hat t_f)$. It
is exactly reconstructed from the one-input normalised section properties, and it does not depend on
$S$ or $\mathrm{AR}$.

### 3.5 Console integrals

Integrating over the span ($z = L\eta$):

$$
\begin{aligned}
\text{console mass:} \quad & m = \rho_\mathrm{foam}\, c_r^2 L\, \hat{m}(\mathrm{TR}, \hat t_f), \qquad
\hat{m} = \int_0^1 \hat c^2\, \tilde m'\!\left(\frac{\hat t_f}{\hat c}\right) d\eta \\
\text{spar mass:} \quad & m_\mathrm{spar} = \rho_\mathrm{spar}\, c_r^2 L \int_0^1 \hat c^2\, \tilde A_\mathrm{spars}\!\left(\frac{\hat t_f}{\hat c}\right) d\eta \\
\text{spanwise CG:} \quad & \frac{z_\mathrm{cg}}{L} = \frac{1}{\hat{m}} \int_0^1 \eta\, \hat c^2 \tilde m'\, d\eta
\end{aligned}
$$

With $L = c_r\,\mathrm{AR}(1+\mathrm{TR})/4$, the dimensional mass is
$m = \rho_\mathrm{foam}\, c_r^3\, (L/c_r)\, \hat{m}(\mathrm{TR}, \hat t_f)$.

### 3.6 Why S and AR drop out, and TR stays only analytically

| Variable | Where it acts | Role in the surrogates |
|---|---|---|
| $S$ | scale only: all lengths $\propto \sqrt{S}$ | none: $EI \propto S^2$, $m' \propto S$, mass $\propto S^{1.5}$ come out of $c_r$ |
| $\mathrm{AR}$ | the span stretch $L/c_r = \mathrm{AR}(1+\mathrm{TR})/4$ | none for the sections. It enters the deflection through $(L/c_r)^3$ and through the aerodynamic load shape |
| $\mathrm{TR}$ | the chord law $\hat c(\eta)$ | analytic in $\hat c$. It is an input only of the η-explicit and console-level surrogates |
| $\hat t_f$ | spar thickness, via $\tilde t_f = \hat t_f/\hat c$ | the main design variable |
| $\eta$ | position, via $\hat c(\eta)$ | analytic in $\hat c$, or an explicit input of the η-explicit surrogate |
| $t_r/t_f$, $x_\mathrm{ch,f}$, $x_\mathrm{ch,r}$, airfoil, $E_\mathrm{spar}/E_\mathrm{foam}$, $\rho_\mathrm{spar}/\rho_\mathrm{foam}$ | the section's shape and materials | fixed here. They are the natural extra inputs of later section surrogates (up to 3 next to $\tilde t_f$) |

The first full-factorial run (`PLAN.md` §10) confirmed this numerically:

- all 10 500 stations collapse onto single $\widetilde{EI}_x$ and $\tilde m'$ curves within $2 \cdot 10^{-4}$;
- the dimensionless outputs agree across the five areas and four aspect ratios.

### 3.7 Validity limits

The reduction is exact only while the sections stay similar. It breaks for:

- a different root and tip airfoil, or twist (the section shape varies with $\eta$);
- tapered spars, or spars at chord positions that change along the span;
- a shell or skin of absolute thickness (it does not scale with $c$);
- strongly swept spars (the root-parallel cut is then oblique to the beam axis).

The first two cases make $\eta$ and $\mathrm{TR}$ direct inputs of the section surrogates.
The last two do not: section 8 shows how absolute lengths add local section parameters
$\ell_i/c$, and how spars that change along the span become spanwise layouts.

## 4. Design of experiments

The DoE produces training data for the surrogates and the checks that validate the
reduction. It has three parts, each run by `run_doe.py --stage <name>`.

### 4.1 Stage `sections`: normalised section properties (one input: the local spar thickness)

**Purpose:** training data for the material-independent geometric moments (3.2) and the
normalised PLYWOOD/XPS composite properties (3.3).

**Specimen:** a prismatic console ($\mathrm{TR} = 1$) with $c = 1000$ mm and $L = 100$ mm,
cut at mid-length. Its section is identical to the section at any $\eta$ of any tapered
console with the same $\tilde t_f$ (3.1). A 1 m chord keeps the thinnest webs above
0.5 mm, well inside the CAD tolerances.

**Levels** (63 in all):

$$
\tilde t_f = 0.05,\ 0.10,\ 0.15\,\%, \text{ then } 0.2 \dots 12\,\% \text{ in steps of } 0.2\,\%
$$

- The range covers $\hat t_f/\mathrm{TR}$ for every design of interest: $\hat t_f \le 2\,\%$ with
  $\mathrm{TR} \ge 0.2$ gives $\tilde t_f \le 10\,\%$, and the extra margin to
  12 % avoids extrapolating at the ends.
- The fine start resolves the thin-web limit, where the foam's share of $EI$ changes
  fastest.
- The spacing is uniform elsewhere, which suits spline fitting.

**Shape factors** $t_r/t_f$, $x_\mathrm{ch,f}$, $x_\mathrm{ch,r}$ are lists in `StudyConfig` (defaults
[0.5], [0.25], [0.70]). A factor with more than one level becomes an extra input column of the
section datasets, crossed with $\tilde t_f$ as a full factorial. Up to three such
factors keep the section surrogates within SplineCloud's limit of 4 inputs.

**Outputs per section:**

- the geometric moments of 3.2 per part and for the spars together;
- the bounding box of each part in $(x_\mathrm{ch}, y_\mathrm{ch})$, i.e. the extreme fibres for stresses;
- the normalised composite properties of 3.3 for the configured material pair;
- the spar shares of $EI_x$ and of $m'$.

### 4.2 Stage `spanwise`: η-explicit distributions (inputs: η, TR and the root-relative spar thickness)

**Purpose:**

- training data for the η-explicit surrogates (3.4), for coupling on the same $\eta$ grid
  as the aerodynamic surrogates;
- an independent CAD check of the reconstruction $\widehat{EI}_x = \hat c^4\, \widetilde{EI}_x(\hat t_f/\hat c)$.

**Specimens:** tapered consoles at the reference planform $S = 0.75$ m², $\mathrm{AR} = 8$
(any $S$ and $\mathrm{AR}$ give the same dimensionless results).

**Levels:**

$$
\begin{aligned}
\mathrm{TR} &= 0.2,\ 0.3,\ \dots,\ 1.0 && \text{(9 levels)} \\
\hat t_f &= 0.25,\ 0.50,\ \dots,\ 2.00\,\% && \text{(8 levels)} \\
\eta &= 0,\ 0.05,\ \dots,\ 1 && \text{(21 stations: N\_SPAN\_STATIONS)}
\end{aligned}
$$

This gives 72 consoles and 1 512 stations. Each console is also weighed from its CAD
solids, which gives the console-level dataset (3.5).

### 4.3 Stage `check`: similarity in S and AR

**Purpose:** confirm on every new setup that $S$ and $\mathrm{AR}$ do not change the
dimensionless results.

**Specimens:** the $(\mathrm{TR}, \hat t_f)$ corners $\lbrace 0.2, 1.0\rbrace \times \lbrace 0.25\,\%, 2\,\%\rbrace$
at $S \in \lbrace 0.25, 1.25\rbrace$ m² $\times$ $\mathrm{AR} \in \lbrace 6, 12\rbrace$,
i.e. 16 consoles. Every one must reproduce the reference console with the same
$(\mathrm{TR}, \hat t_f)$ from stage `spanwise`:

- $EI$ and $m'$ in root-chord units, to $\le 10^{-4}$;
- the dimensionless mass $\hat{m}$, to $\le 10^{-4}$.

### 4.4 How each section is evaluated

1. **Cut.** Cut every part's solids with the plane $z = \mathrm{const}$
   (`TwoSparWingConsole.eval_section_rigidity`). The root and tip planes are moved
   $10^{-6} L$ inside the body.
2. **Face properties.** For every face, OCC `GProp` gives the area, the centroid and the
   second moments about the centroid. Moving them to the leading edge and chord line
   (parallel-axis theorem) and normalising by $c^2$, $c^3$, $c^4$ gives the moments of 3.2.
3. **Composite properties.** `CompositeSection` assembles the transformed-section
   rigidities directly in SI units. The DoE stores both these and the values recombined
   from the moments; they must agree to round-off.
4. **Mass.** Mass per unit span is $m' = \sum_k \rho_k A_k$. For a whole console, the CAD
   mass from adaptive volume integration must agree with $\int m'\, dz$ within 0.1 %.

### 4.5 Acceptance checks (run by `analyze.py`)

| Check | Criterion |
|---|---|
| Normalised composite properties recombined from the geometric moments vs. `CompositeSection` | $\le 10^{-9}$ relative |
| Spanwise CAD values vs. $\hat c^4\, \widetilde{EI}_x(\hat t_f/\hat c)$ (and the other properties) interpolated from the section table | $\le 10^{-3}$ relative |
| Stage `check` vs. the reference consoles | $\le 10^{-4}$ relative |
| $\int m'\, dz$ vs. CAD console mass | $\le 0.1\,\%$ |
| Coupled deflection, section-table route vs. direct CAD stations | $\le 0.5\,\%$ in tip deflection |
| Beam integrator vs. closed form (uniform beam, triangular load largest at the root: $w_\mathrm{tip} = qL^4/30EI$, with $q$ the load per unit length at the root) | $\le 10^{-4}$ |
| Tip deflection with 201 $\eta$ points vs. 801 | $\le 10^{-3}$ |
| Product-term weight $\widetilde{EI}_{xy}^2/(\widetilde{EI}_x \widetilde{EI}_y)$ | $\le 10^{-2}$ |

## 5. Surrogate datasets for SplineCloud

`datasets.py` writes the files below to `results/datasets/`, together with a README
listing every column. All quantities are dimensionless.

| File | Inputs | Responses | Use |
|---|---|---|---|
| `section_geometry.csv` | $\tilde t_f$ (+ varied shape factors) | $\tilde A$, $\tilde Q_x$, $\tilde Q_y$, $\tilde I_x$, $\tilde I_y$, $\tilde I_{xy}$ for the spars, the foam and each spar; bounding boxes (extreme fibres) $x_\mathrm{ch,min/max}$, $y_\mathrm{ch,min/max}$ of every part | any material pair (3.3) |
| `section_properties.csv` | $\tilde t_f$ (+ varied shape factors) | $\widetilde{EI}_x$, $\widetilde{EI}_y$, $\widetilde{EI}_{xy}$, $\widetilde{EI}_{x,\mathrm{eff}}$, $\tilde m'$, $\widetilde{EA}$, $x_\mathrm{ch,na}$, $y_\mathrm{ch,na}$, spar shares | PLYWOOD/XPS: the shortest path |
| `spanwise_properties.csv` | $\eta$, $\mathrm{TR}$, $\hat t_f$ | $\widehat{EI}_x$, $\widehat{EI}_{x,\mathrm{eff}}$, $\widehat{EI}_y$, $\widehat{EI}_{xy}$, $\widehat{EA}$, $\hat m'$ (root-chord units); $\widetilde{EI}_x$, $\widetilde{EI}_{x,\mathrm{eff}}$, $\tilde m'$ (local-chord units); $x_\mathrm{ch,na}$, $y_\mathrm{ch,na}$ | η-explicit coupling |
| `console_properties.csv` | $\mathrm{TR}$, $\hat t_f$ | $\hat{m}$, spar mass share, $z_\mathrm{cg}/L$, $x_\mathrm{cg}/c_r$, the weight tip-deflection coefficient $K_g$ (6.6) | weight and balance, inertia relief |

**Column names.** The CSV columns spell the symbols in ASCII:

| Symbol | Column | Symbol | Column |
|---|---|---|---|
| $\tilde t_f$ | `tf_rel` | $\hat t_f$ | `tf_rel_root` |
| $\hat c$ | `c_rel` | $\eta$ | `eta` |
| $t_r/t_f$ | `tr_over_tf` | $x_\mathrm{ch,f}$, $x_\mathrm{ch,r}$ | `x_ch_front`, `x_ch_rear` |
| $\tilde A_k$ | `A_<part>` | $\tilde Q_{x,k}$, $\tilde Q_{y,k}$ | `Qx_<part>`, `Qy_<part>` |
| $\tilde I_{x,k}$, $\tilde I_{y,k}$, $\tilde I_{xy,k}$ | `Ix_<part>`, `Iy_<part>`, `Ixy_<part>` | $x_\mathrm{ch,min}$ … $y_\mathrm{ch,max}$ | `x_ch_min_<part>` … `y_ch_max_<part>` |
| $\widetilde{EI}_x$, $\widetilde{EI}_y$, $\widetilde{EI}_{xy}$ | `EIx`, `EIy`, `EIxy` | $\widetilde{EI}_{x,\mathrm{eff}}$ | `EIx_eff` |
| $\widetilde{EA}$ | `EA` | $\tilde m'$ | `m_lin` |
| $\widehat{EI}_x$, $\widehat{EI}_y$, $\widehat{EI}_{xy}$ | `EIx_root`, `EIy_root`, `EIxy_root` | $\widehat{EI}_{x,\mathrm{eff}}$ | `EIx_eff_root` |
| $\widehat{EA}$ | `EA_root` | $\hat m'$ | `m_lin_root` |
| $x_\mathrm{ch,na}$, $y_\mathrm{ch,na}$ | `x_ch_na`, `y_ch_na` | $\hat m$ | `m_hat` |
| $z_\mathrm{cg}/L$ | `z_cg_over_L` | $x_\mathrm{cg}/c_r$ | `x_cg_over_c_r` |
| $K_g$ | `K_g` | $K_q$ | `K_q` (6.6) |

`<part>` is `spars` (front + rear), `foam`, `front` or `rear`.

**Which surrogates to build.**

1. **Recommended: one-input section curves.**
   - Fit $\widetilde{EI}_{x,\mathrm{eff}}$, $\widetilde{EI}_x$, $\widetilde{EI}_y$, $\widetilde{EI}_{xy}$, $\tilde m'$,
     $x_\mathrm{ch,na}$ and $y_\mathrm{ch,na}$ vs. $\tilde t_f$ from `section_properties.csv`, plus the
     spar fibres from `section_geometry.csv`.
   - These are 1-D curves, so a spline fit is near-exact. $EI(\eta)$ for any $S$,
     $\mathrm{AR}$, $\mathrm{TR}$ and $\hat t_f$ then follows from 3.4.
   - To change materials, fit the geometric moments instead and recombine them with 3.3.
     Twelve curves ($\tilde A$, $\tilde Q_x$, $\tilde Q_y$, $\tilde I_x$, $\tilde I_y$,
     $\tilde I_{xy}$, for the spars and the foam) cover every material pair.
2. **Alternative: η-explicit surfaces** from `spanwise_properties.csv`, with inputs
   $(\eta, \mathrm{TR}, \hat t_f)$.
   - Fit the local-chord properties $\widetilde{EI}_x$, $\widetilde{EI}_{x,\mathrm{eff}}$, $\tilde m'$, which stay
     $O(1)$ along the span, and multiply by $\hat c^4$ or $\hat c^2$ afterwards.
   - The root-chord values $\widehat{EI}$ span three decades towards the tip, and fit badly on
     a linear scale.
   - One input is left free for a shape factor (e.g. $t_r/t_f$) in later studies.
3. **Console level:** $\hat{m}(\mathrm{TR}, \hat t_f)$ and $K_g(\mathrm{TR}, \hat t_f)$ as
   two-input surfaces from `console_properties.csv`.

**Fitting notes.**

- Fit within the sampled range only: $\tilde t_f \in [0.05\,\%, 12\,\%]$,
  $\mathrm{TR} \in [0.2, 1]$, $\hat t_f \in [0.25\,\%, 2\,\%]$. Configurations with
  $\hat t_f/\mathrm{TR} > 12\,\%$ are outside the section data.
- The normalised rigidities and $\tilde m'$ grow monotonically with $\tilde t_f$, close to
  linearly at small $\tilde t_f$. A cubic smoothing spline with a few interior knots is enough.
- Check every fit against the spanwise CAD values (4.5, second row): the reconstruction
  error must stay at the level of the table interpolation.

## 6. Coupling with the aerodynamic surrogates

### 6.1 Aerodynamic inputs

The aerodynamic surrogates give the **local lift and drag coefficients** $c_l$ and $c_d$
along the span, based on the local chord $c(\eta)$ ($\alpha$ is the wing angle of attack):

$$
c_l(\eta, \mathrm{TR}, \mathrm{AR}, \alpha), \qquad c_d(\eta, \mathrm{TR}, \mathrm{AR}, \alpha)
$$

Both models use the same $\eta$ and $\mathrm{TR}$, so they align directly with the
structural surrogates.

**Conversion from chord-weighted output.** If the aerodynamic surrogate instead returns a
chord-weighted coefficient $c\, c_l / \bar{c}$ (local chord times $c_l$, over the mean
chord), like the `ccl*c/cref` curves in `cquav/wing/meta`, convert it first. With the mean chord
$\bar{c} = S/b = c_r(1 + \mathrm{TR})/2$:

$$
\hat c\, c_l = \frac{1 + \mathrm{TR}}{2} \cdot \frac{c\, c_l}{\bar{c}}
$$

### 6.2 Section loads

For a flight condition (airspeed $V_\infty$, air density $\rho_\infty$, dynamic pressure
$q_\infty = \tfrac{1}{2}\rho_\infty V_\infty^2$, angle of attack $\alpha$, load factor $n$),
resolve the aerodynamic force into the section axes: $y$ normal to the chord (up), and $x$
along the chord (aft). For a wing without twist, the normal-force coefficient $c_n$ and the
chord-force coefficient $c_c$ (positive aft) are

$$
\begin{aligned}
c_n &= c_l \cos\alpha + c_d \sin\alpha \\
c_c &= c_d \cos\alpha - c_l \sin\alpha
\end{aligned}
$$

and the loads per unit span [N/m], lift minus structural weight in the normal direction:

$$
\begin{aligned}
q_y(\eta) &= q_\infty\, c_r \hat c\, c_n - n\, g\, \rho_\mathrm{foam}\, c_r^2 \hat c^2\, \tilde m'\!\left(\frac{\hat t_f}{\hat c}\right) \\
q_x(\eta) &= q_\infty\, c_r \hat c\, c_c
\end{aligned}
$$

Here $g$ is the gravitational acceleration and $\tilde m'$ the normalised mass per unit
span (3.3). The weight term is the console's own inertia relief, acting along
$-y$. Point masses (servos, fuel, the fuselage) are added the same way as concentrated
loads.

### 6.3 Bending moments

The console is a cantilever clamped at $\eta = 0$. The positive flapwise moment $M_x$
compresses the upper surface. The positive chordwise moment $M_y$ compresses the
trailing-edge side.

$$
\begin{aligned}
V_y(\eta) &= L \int_\eta^1 q_y\, d\xi, & M_x(\eta) &= L^2 \int_\eta^1 (\xi - \eta)\, q_y(\xi)\, d\xi \\
V_x(\eta) &= L \int_\eta^1 q_x\, d\xi, & M_y(\eta) &= L^2 \int_\eta^1 (\xi - \eta)\, q_x(\xi)\, d\xi
\end{aligned}
$$

Here $V_y$ and $V_x$ are the shear forces, and $\xi$ is the integration variable: a span
position in $\eta$ units between the station $\eta$ and the tip, so $(\xi - \eta)L$ is the
lever arm of the load at $\xi$.

### 6.4 Curvatures, slopes and deflections (unsymmetric bending)

Let $w$ be the deflection along $+y$ (flapwise) and $u$ along $+x$ (chordwise), with primes
denoting derivatives with respect to $z$, so $w''$ and $u''$ are the curvatures. The axial
strain at a section point $(x, y)$ is

$$
\varepsilon(x, y) = -w''\,(y - y_\mathrm{na}) - u''\,(x - x_\mathrm{na})
$$

and the moment–curvature relation is

$$
\begin{pmatrix} M_x \\ M_y \end{pmatrix} =
\begin{pmatrix} EI_x & EI_{xy} \\ EI_{xy} & EI_y \end{pmatrix}
\begin{pmatrix} w'' \\ u'' \end{pmatrix}
$$

$$
w'' = \frac{EI_y\, M_x - EI_{xy}\, M_y}{EI_x\, EI_y - EI_{xy}^2}, \qquad
u'' = \frac{EI_x\, M_y - EI_{xy}\, M_x}{EI_x\, EI_y - EI_{xy}^2}
$$

With $M_y = 0$, this reduces to $w'' = M_x / EI_{x,\mathrm{eff}}$. The deflections follow
from integrating twice from the clamped root:

$$
w'(0) = w(0) = 0, \qquad u'(0) = u(0) = 0
$$

### 6.5 Dimensionless form

Insert the structural surrogates (3.4) and the loads (6.2). With $\hat w = w/L$ and
$\hat u = u/L$ as functions of $\eta$, define the normalised bending moments

$$
\begin{aligned}
\hat M_{x,q}(\eta) &= \int_\eta^1 (\xi - \eta)\, \hat c(\xi)\, c_n(\xi)\, d\xi \\
\hat M_{y,q}(\eta) &= \int_\eta^1 (\xi - \eta)\, \hat c(\xi)\, c_c(\xi)\, d\xi \\
\hat M_{x,g}(\eta) &= \int_\eta^1 (\xi - \eta)\, \hat c^2(\xi)\, \tilde m'\!\left(\frac{\hat t_f}{\hat c(\xi)}\right) d\xi
\end{aligned}
$$

They are the bending moments of 6.3 in dimensionless form:

$$
M_x = q_\infty c_r L^2 \hat M_{x,q} - n\, g\, \rho_\mathrm{foam} c_r^2 L^2 \hat M_{x,g}, \qquad
M_y = q_\infty c_r L^2 \hat M_{y,q}
$$

so $\hat M_{x,q}$ and $\hat M_{y,q}$ come from the normal and chordwise aerodynamic loads and
$\hat M_{x,g}$ from the structural weight. Define also the aerodynamic and weight flexibility numbers.
They are dimensionless groups in the sense of Buckingham's $\Pi$ theorem, hence the
capital $\Pi$ (not the circle constant):

$$
\Pi_q = \frac{q_\infty}{E_\mathrm{foam}} \left(\frac{L}{c_r}\right)^3, \qquad
\Pi_g = \frac{n\, g\, \rho_\mathrm{foam}\, L}{E_\mathrm{foam}} \left(\frac{L}{c_r}\right)^2
$$

Then, with the normalised rigidities evaluated at $\tilde t_f = \hat t_f/\hat c(\eta)$ and $\hat c$
at $\eta$:

$$
\begin{aligned}
\frac{d^2\hat w}{d\eta^2} &= \frac{\widetilde{EI}_y\,(\Pi_q \hat M_{x,q} - \Pi_g \hat M_{x,g}) - \widetilde{EI}_{xy}\, \Pi_q \hat M_{y,q}}{\hat c^4\, (\widetilde{EI}_x \widetilde{EI}_y - \widetilde{EI}_{xy}^2)} \\
\frac{d^2\hat u}{d\eta^2} &= \frac{\widetilde{EI}_x\, \Pi_q \hat M_{y,q} - \widetilde{EI}_{xy}\,(\Pi_q \hat M_{x,q} - \Pi_g \hat M_{x,g})}{\hat c^4\, (\widetilde{EI}_x \widetilde{EI}_y - \widetilde{EI}_{xy}^2)}
\end{aligned}
$$

**The whole problem is therefore governed by:**

- the planform shape $(\mathrm{TR}, \mathrm{AR})$, through $\hat c(\eta)$ and the load
  shape;
- the angle of attack $\alpha$, through $c_l$ and $c_d$;
- the spar thickness $\hat t_f$;
- two flexibility numbers, $\Pi_q$ and $\Pi_g$.

$S$, $q_\infty$ and the materials enter only through $\Pi_q$ and $\Pi_g$.

**Example:** $S = 0.75$ m², $\mathrm{AR} = 8$, $\mathrm{TR} = 0.5$ and $V_\infty = 25$ m/s
at $\rho_\infty = 1.225$ kg/m³ give $q_\infty = 383$ Pa and $L/c_r = 3.0$, so
$\Pi_q = (383\ \mathrm{Pa} / 25\ \mathrm{MPa}) \cdot 3.0^3 = 4.1 \cdot 10^{-4}$.

### 6.6 Optional deflection surrogates (4 inputs)

The tip deflection $w_\mathrm{tip}$ splits into an aerodynamic and a weight part. Without
drag coupling ($\widetilde{EI}_{xy} = 0$):

$$
\frac{w_\mathrm{tip}}{L} = \Pi_q\, K_q(\mathrm{TR}, \mathrm{AR}, \alpha, \hat t_f) - \Pi_g\, K_g(\mathrm{TR}, \hat t_f)
$$

$$
K_q = \int_0^1 \!\! \int_0^\eta \frac{\hat M_{x,q}(\xi)}{\hat c^4(\xi)\, \widetilde{EI}_{x,\mathrm{eff}}(\xi)}\, d\xi\, d\eta, \qquad
K_g = \int_0^1 \!\! \int_0^\eta \frac{\hat M_{x,g}(\xi)}{\hat c^4(\xi)\, \widetilde{EI}_{x,\mathrm{eff}}(\xi)}\, d\xi\, d\eta
$$

Here $\xi$ is the integration variable of the inner integral (the curvature is integrated
twice from the root), and $K_q$, $K_g$ are the tip-deflection coefficients.

- $K_g$ needs no aerodynamics. It is part of `console_properties.csv`.
- $K_q$ has exactly 4 inputs, so it can be a single SplineCloud surrogate. Once the
  aerodynamic surrogates are available, `coupling.deflection_influence_dataset()`
  tabulates it on a $(\mathrm{TR}, \mathrm{AR}, \alpha, \hat t_f)$ grid.
- The full solution with drag (6.4) adds a correction of order
  $\widetilde{EI}_{xy}^2/(\widetilde{EI}_x \widetilde{EI}_y)$. For this section that ratio is at most $2.5 \cdot 10^{-3}$, and in the example of section 10
  the full solution differs from $\Pi_q K_q$ by $6 \cdot 10^{-4}$.

### 6.7 Stresses

The axial stress in part $k$ at a section point is $\sigma_k = E_k\, \varepsilon$, with
the curvatures from 6.4 and the section coordinates in local-chord units:

$$
\sigma_k(x_\mathrm{ch}, y_\mathrm{ch}; \eta) = -E_k\, \frac{c}{L} \left[ \hat w''\, (y_\mathrm{ch} - y_\mathrm{ch,na}) + \hat u''\, (x_\mathrm{ch} - x_\mathrm{ch,na}) \right]
$$

Here $\hat w'' = d^2\hat w/d\eta^2$ and $\hat u'' = d^2\hat u/d\eta^2$.

**Extreme fibres.** The peak over a spar lies at a corner of its bounding box:

- $x_\mathrm{ch} = x_\mathrm{ch,f} \pm \tilde t_f/2$ for the front spar, and
  $x_\mathrm{ch} = x_\mathrm{ch,r} \pm \tilde t_r/2$ for the rear spar;
- $y_\mathrm{ch} = y_\mathrm{ch,max}$ or $y_\mathrm{ch,min}$ of that spar (`section_geometry.csv`).

Compare the peak with the plywood strength, and the foam fibres
$y_\mathrm{ch,max}$/$y_\mathrm{ch,min}$ of the airfoil with the foam strength.

**Note on the bounding box.** It encloses the curved spar top, so the corner value is
conservative: it uses the highest point of the web at both of its edges. The margin
grows with the web width. At 25 % chord, $y_\mathrm{ch,max}$ of the front spar is 0.0946
at $\tilde t_f = 1\,\%$ and 0.0980 at $\tilde t_f = 12\,\%$.

### 6.8 Algorithm (implemented in `coupling.py`)

1. **Planform:** $c_r$, $L$ and $\hat c(\eta)$ from $(S, \mathrm{AR}, \mathrm{TR})$
   (section 2). Use a uniform $\eta$ grid of $N = 201$ points. Integrating on the 21 DoE
   stations instead costs about 0.7 % in tip deflection.
2. **Normalised section properties:** evaluate $\widetilde{EI}_x$, $\widetilde{EI}_y$,
   $\widetilde{EI}_{xy}$, $\tilde m'$, $x_\mathrm{ch,na}$, $y_\mathrm{ch,na}$ at $\hat t_f/\hat c(\eta)$, from the SplineCloud curves or from the
   section table (PCHIP).
3. **Aerodynamic coefficients:** $c_l$ and $c_d$ on the grid, then $c_n$ and $c_c$ (6.2).
4. **Moments:** the shear forces and bending moments of 6.3, by cumulative trapezoidal
   integration from the tip: first the integral of the load ($q_y$ or $q_x$) from $\eta$ to
   1, then the integral of that result.
5. **Deflections:** curvatures (6.5), then slope and deflection by cumulative trapezoidal
   integration from the root.
6. **Stresses:** spar stresses at the bounding-box corners (6.7). Report the maximum over
   $\eta$ and the location.

**Small-deflection limit.** The linear theory holds for $w_\mathrm{tip}/L \lesssim 0.1$
(`DELTA_MAX` in `cquav/wing/meta/aero.py`). Beyond that the load no longer acts normal to
the deformed beam, and the result is only an estimate.

## 7. What the DoE does *not* cover

- **Torsion and twist under load ($GJ$, the shear centre).** Two open webs and foam need a
  closed-section torsion model. The aerodynamic pitching moment is therefore not used.
- **Shear deformation of the foam core, web buckling and local crushing of the foam.**
- **Root fittings and load introduction.** The clamped-root assumption overestimates the
  stiffness there.

## 8. Generalisation to other build-up rules and spanwise steps

The study so far covers one build-up rule: two flat spars of absolute thickness in a
foam core. This section shows that the method carries over to other rules: shells,
tubes, I-spars and sandwich or honeycomb skins, as well as spanwise steps. It also
says what each extension costs.

The reduction rests on three facts, and none of them is specific to two flat spars:

1. **Dimensional analysis of the section (8.1).** A section depends only on its absolute
   lengths divided by the local chord.
2. **Linearity in the materials (3.3).** The composite properties are weighted sums of
   per-part geometric moments, for any number of parts and materials.
3. **Analytic spanwise assembly (3.4).** The chord law $\hat c(\eta)$ and the
   dimensional analysis together give $EI(\eta)$ exactly from the normalised section
   properties.

What changes from rule to rule is only the **number of local section inputs**.

### 8.1 Build-up rules and local section parameters

A *build-up rule* defines the parts $k$ of a section (spars, shell, tubes, core, foam),
their materials, and their geometry from:

- the airfoil and the local chord $c$;
- **absolute lengths** $\ell_1, \dots, \ell_{n_\ell}$, which are fixed in millimetres, such
  as a spar thickness, skin thickness, tube diameter or flange width;
- **relative shape parameters** that already scale with $c$, such as chord fractions,
  thickness ratios or the spar height when it follows the airfoil.

By dimensional analysis, the chord-frame geometry is fully defined by the **local
section parameters**

$$
\tilde\ell_i = \frac{\ell_i}{c}, \qquad
\tilde{\boldsymbol\ell} = (\tilde\ell_1, \dots, \tilde\ell_{n_\ell})
$$

The tilde means the same thing as for the moments in 3.2: normalised by the local chord.
For fixed relative shape parameters, every geometric moment of every part is then a
function of the local parameters only:

$$
\tilde A_k(\tilde{\boldsymbol\ell}), \quad
\tilde Q_{x,k}(\tilde{\boldsymbol\ell}), \quad \dots, \quad
\tilde I_{xy,k}(\tilde{\boldsymbol\ell})
$$

For the two-spar rule, $n_\ell = 1$ and $\tilde\ell_1 = t_f/c = \tilde t_f$; the relative shape
parameters are $t_r/t_f$, $x_\mathrm{ch,f}$ and $x_\mathrm{ch,r}$.

**Materials.** Take any reference material with Young's modulus $E_\mathrm{ref}$ and density
$\rho_\mathrm{ref}$; for the foam-cored rules this is the foam. Each part enters with its
ratios $E_k/E_\mathrm{ref}$ and $\rho_k/\rho_\mathrm{ref}$, so

$$
\tilde m' = \sum_k \frac{\rho_k}{\rho_\mathrm{ref}}\, \tilde A_k
$$

and the normalised rigidities $\widetilde{EA}$, $\widetilde{EI}_x$, $\widetilde{EI}_y$,
$\widetilde{EI}_{xy}$, $\widetilde{EI}_{x,\mathrm{eff}}$ and the neutral axis follow from 3.3 with
$E_\mathrm{foam}$ replaced by $E_\mathrm{ref}$. For a homogenised orthotropic material
(honeycomb, unidirectional laminate), $E_k$ is its modulus along the span.

**Spanwise assembly.** An absolute length may also vary along the span by its own law,
$\ell_i(\eta)$: constant, linearly tapered or stepped (8.5). Then

$$
\tilde\ell_i(\eta) = \frac{\ell_i(\eta)}{c_r\, \hat c(\eta)}, \qquad
\widehat{EI}_x(\eta) = \frac{EI_x(\eta)}{E_\mathrm{ref}\, c_r^4} = \hat c^4 \widetilde{EI}_x\!\left(\tilde{\boldsymbol\ell}(\eta)\right), \qquad
\hat m'(\eta) = \frac{m'(\eta)}{\rho_\mathrm{ref}\, c_r^2} = \hat c^2 \tilde m'\!\left(\tilde{\boldsymbol\ell}(\eta)\right)
$$

The same holds for $EI_y$, $EI_{xy}$ and $EA$. The coupling with the aerodynamics
(section 6) needs only these distributions and the fibre positions, so it is the same for
every rule.

**Dimension count.** A rule has as many section inputs as it has absolute lengths, plus
the relative parameters you choose to vary. SplineCloud allows 4 inputs per response,
so

$$
n_\ell + (\text{number of varied relative shape parameters}) \le 4
$$

When an absolute length is present, the wing area $S$ affects the sections only through
$\tilde\ell_i = \ell_i/c$. It never needs to be a separate input.

### 8.2 Catalogue of rules

| Rule | Absolute lengths | Local inputs $\tilde{\boldsymbol\ell}$ | Relative shape parameters |
|---|---|---|---|
| Two flat spars (this study) | $t_f$ (and $t_r$) | $\tilde t_f$ | $t_r/t_f$, $x_\mathrm{ch,f}$, $x_\mathrm{ch,r}$ |
| Constant-thickness shell, foam core | $t_\mathrm{shell}$ | $\tilde t_\mathrm{shell}$ | none |
| Shell + two spars | $t_\mathrm{shell}$, $t_f$ | $\tilde t_\mathrm{shell}$, $\tilde t_f$ | $t_r/t_f$, $x_\mathrm{ch,f}$, $x_\mathrm{ch,r}$ |
| Constant-diameter tubes | $D$, $t_\mathrm{wall}$ per tube | $\tilde D$, $\tilde t_\mathrm{wall}$ | tube centre (8.3) |
| I-spar, uniform thickness, height follows the airfoil | $t_\mathrm{web}$, $t_\mathrm{fl}$, $b_\mathrm{fl}$ | $\tilde t_\mathrm{web}$, $\tilde t_\mathrm{fl}$, $\tilde b_\mathrm{fl}$ | spar position $x_\mathrm{ch,spar}$ |
| Sandwich or honeycomb skin | $t_\mathrm{face}$, $t_\mathrm{core}$ | $\tilde t_\mathrm{face}$, $\tilde t_\mathrm{core}$ | none |

Rules can be combined, e.g. shell + spars or tubes + foam. The parts must be disjoint
regions. Interactions such as a spar trimmed by the shell or foam with holes are
part of each part's geometry, so they are captured when the moments are evaluated
after the Boolean operations.

### 8.3 How analytic each part is

Parts fall into three levels. Only the last needs sampled surrogates.

**Level A: closed form.** Flat webs, flanges and tubes have exact formulas. They need no
surrogate; CAD only validates them.

*Tube* of outer diameter $\tilde D$ and wall thickness $\tilde t_\mathrm{wall}$, centred at
$(x_\mathrm{ch,tube}, y_\mathrm{ch,tube})$. Here $\pi$ is the circle constant, and $\tilde I_0$ is
the second moment of the tube about any axis through its own centre:

$$
\begin{aligned}
\tilde A &= \frac{\pi}{4}\left[\tilde D^2 - (\tilde D - 2\tilde t_\mathrm{wall})^2\right], \qquad
\tilde I_0 = \frac{\pi}{64}\left[\tilde D^4 - (\tilde D - 2\tilde t_\mathrm{wall})^4\right] \\
\tilde Q_x &= \tilde A\, y_\mathrm{ch,tube}, \qquad \tilde Q_y = \tilde A\, x_\mathrm{ch,tube} \\
\tilde I_x &= \tilde I_0 + \tilde A\, y_\mathrm{ch,tube}^2, \qquad
\tilde I_y = \tilde I_0 + \tilde A\, x_\mathrm{ch,tube}^2, \qquad
\tilde I_{xy} = \tilde A\, x_\mathrm{ch,tube}\, y_\mathrm{ch,tube}
\end{aligned}
$$

*I-spar* centred at the chord fraction $x_\mathrm{ch,spar}$, with the height following the
airfoil. Let $y_u$ and $y_l$ be the upper and lower surface ordinates at
$x_\mathrm{ch,spar}$, in chord units. Then the
height $\tilde h = y_u - y_l$ and the mid-height $\bar y = (y_u + y_l)/2$ are relative
parameters. With flat flanges of thickness $\tilde t_\mathrm{fl}$ and width
$\tilde b_\mathrm{fl}$, and a web of thickness $\tilde t_\mathrm{web}$ ($\tilde I_{x,0}$ is
taken about the spar's mid-height, then moved to the chord line):

$$
\begin{aligned}
\tilde A &= \tilde t_\mathrm{web}\, (\tilde h - 2\tilde t_\mathrm{fl}) + 2\, \tilde b_\mathrm{fl}\, \tilde t_\mathrm{fl} \\
\tilde I_{x,0} &= \frac{\tilde t_\mathrm{web}\, (\tilde h - 2\tilde t_\mathrm{fl})^3}{12}
  + 2\, \tilde b_\mathrm{fl}\, \tilde t_\mathrm{fl} \left(\frac{\tilde h - \tilde t_\mathrm{fl}}{2}\right)^2
  + \frac{\tilde b_\mathrm{fl}\, \tilde t_\mathrm{fl}^3}{6} \\
\tilde I_x &= \tilde I_{x,0} + \tilde A\, \bar y^2
\end{aligned}
$$

Flanges that follow the curved contour add a correction of order
$\tilde b_\mathrm{fl}^2 \times$ (surface curvature). Sample it if it matters.

**Level B: thin-walled, with airfoil constants.** Shells and sandwich faces depend on the
airfoil only through the perimeter $\tilde P$ and the first and second moments $C$ of its
outline. The integrals run once around the outline, and $s$ is the arc length along it in
chord units:

$$
\tilde P = \oint ds, \quad
C_y = \oint y_\mathrm{ch}\, ds, \quad
C_x = \oint x_\mathrm{ch}\, ds, \quad
C_{yy} = \oint y_\mathrm{ch}^2\, ds, \quad
C_{xx} = \oint x_\mathrm{ch}^2\, ds, \quad
C_{xy} = \oint x_\mathrm{ch}\, y_\mathrm{ch}\, ds
$$

For a shell of thickness $\tilde t_\mathrm{shell}$, offset inwards from the outline:

$$
\tilde A_\mathrm{shell} = \tilde t_\mathrm{shell}\, \tilde P - \pi\, \tilde t_\mathrm{shell}^2, \qquad
\tilde I_{x,\mathrm{shell}} = \tilde t_\mathrm{shell}\, C_{yy} + O(\tilde t_\mathrm{shell}^2), \quad \dots
$$

The area follows Steiner's formula (the total turning of a closed outline is $2\pi$).
It holds until the band closes up inside the thin trailing edge. For NACA 4412 (checked
with CadQuery offsets), it agrees to $2 \cdot 10^{-4}$ up to $\tilde t_\mathrm{shell} = 0.2\,\%$
and to about 1 % at $\tilde t_\mathrm{shell} = 0.8\,\%$. For a 250 mm chord, 0.2 % is a 0.5 mm skin.
The moments are exact to first order. Six constants per airfoil replace a surrogate. The
$O(\tilde t_\mathrm{shell}^2)$ terms and the trailing-edge region come from the sampled
correction of Level C.

For a sandwich skin, the two faces are thin shells offset by $\tilde t_\mathrm{core}$.
The core is a separate part with its own ratios $E_k/E_\mathrm{ref}$ and
$\rho_k/\rho_\mathrm{ref}$. Honeycomb has $E_k/E_\mathrm{ref} \approx 0$ along the span, but it still
counts in $\tilde m'$.

**Level C: sampled.** Boolean leftovers (foam with slots or holes, the region inside an
offset shell), curved trims and the higher-order corrections. Each is a function of
$\tilde{\boldsymbol\ell}$, sampled by the `sections` stage:

- $n_\ell = 1$: a dense one-dimensional grid, as in 4.1;
- $n_\ell \ge 2$: a Sobol or Latin-hypercube design, refined near the edges of the range.

The composite properties are always assembled by 3.3, so all three levels mix freely in
one section.

### 8.4 Placement rules

Placement defines where a part sits in the chord frame. It can break the similarity
even when the sizes do not.

- **Chord-fraction placement** (the spars here) keeps $x_\mathrm{ch}$ constant. It
  adds no inputs.
- **Straight parts in a tapered wing.** A straight tube whose centre stays at a fixed
  global position $x_0$ has
  $x_\mathrm{ch,tube}(\eta) = \left(x_0 - x_\mathrm{LE}(\eta)\right)/c(\eta)$, and the same holds
  for a straight spar. That is constant only on the chord alignment line, $x_0 = a\, c_r$,
  i.e. $x_\mathrm{ch,tube} = a$. Elsewhere
  $x_\mathrm{ch,tube}$ becomes an extra local input. A part that is not straight along the
  span is also not a valid prismatic beam member.
- **Fit constraints.** A constant-diameter tube needs $\tilde D(\eta) \le \tilde h(x_\mathrm{ch,tube})$,
  where $\tilde h(x_\mathrm{ch,tube})$ is the relative airfoil thickness at its centre. $\tilde D$ grows towards the tip, so the tip
  decides:

  $$
  D \le \mathrm{TR}\, c_r\, \tilde h(x_\mathrm{ch,tube})
  $$

  A tube that does not fit must end early. That is a step rule (8.5).

### 8.5 Spanwise layouts and step rules

**Layout.** A console is a sequence of segments with breakpoints
$0 = \eta_0 < \eta_1 < \dots < \eta_{n_\mathrm{seg}} = 1$, where $n_\mathrm{seg}$ is the
number of segments and segment $j$ runs from $\eta_{j-1}$ to $\eta_j$. Each segment
states, for every part:

- whether it is present, and which material fills its region;
- the law $\ell_i(\eta)$ of its absolute lengths.

Within a segment, 8.1 applies unchanged. Steps change only which normalised section
properties are read, and at which $\tilde{\boldsymbol\ell}$.

**Early cut of a part.** Because the moments are stored per part, ending a part means
changing its material ratios outboard of the cut. No new sampling is needed:

| Outboard of the cut, the region is | $E_k/E_\mathrm{ref}$ | $\rho_k/\rho_\mathrm{ref}$ |
|---|---|---|
| hollow | 0 | 0 |
| filled with foam | $E_\mathrm{foam}/E_\mathrm{ref}$ | $\rho_\mathrm{foam}/\rho_\mathrm{ref}$ |
| filled with another material (Young's modulus $E_\mathrm{fill}$, density $\rho_\mathrm{fill}$) | $E_\mathrm{fill}/E_\mathrm{ref}$ | $\rho_\mathrm{fill}/\rho_\mathrm{ref}$ |

The filled region has the same geometry as the removed part, so its moments are the
part's own.

**Stepped thickness.** At the breakpoint $\eta_j$, $\tilde\ell_i(\eta)$ jumps from
$\ell_i^{(j)}/c(\eta)$ to $\ell_i^{(j+1)}/c(\eta)$, where $\ell_i^{(j)}$ is the value of
$\ell_i$ in segment $j$. It is the same surrogate, read at a different input.

**Beam theory at a step.** $EI$ and $m'$ are piecewise continuous. The deflection and
slope stay continuous, the curvature jumps:

$$
w(\eta_j^-) = w(\eta_j^+), \qquad w'(\eta_j^-) = w'(\eta_j^+), \qquad
w''(\eta_j^+) = w''(\eta_j^-)\, \frac{EI_x(\eta_j^-)}{EI_x(\eta_j^+)}
$$

Here $\eta_j^-$ and $\eta_j^+$ are the inboard and outboard limits at the breakpoint, and
the primes are derivatives along the span. The bending moment is continuous across the
step, which gives the last relation (for pure flapwise bending).

**Numerical consequences.**

- Integrate segment by segment, with grid nodes at every $\eta_j$. A uniform grid across
  a jump reduces the trapezoidal rule to first order.
- Store each step station twice, as the left and right limits $\eta_j^-$ and $\eta_j^+$.
  In the stations tables, that is two rows with a `side` column.
- **Never fit an η-explicit surrogate across a step.** A smooth spline in $\eta$ blurs
  the jump and is wrong on both sides. The spanwise distributions must be assembled
  analytically, from the normalised section properties and the layout. This makes the spanwise
  stage verification only.

**Step positions as design inputs.** The breakpoints are dimensionless, but their
definition matters:

| Step defined by | Input | Effect |
|---|---|---|
| a fraction of the span | $\eta_j$ directly | one clean extra input |
| an absolute length, e.g. the tube stock length $l_\mathrm{stock}$ | $\eta_j = l_\mathrm{stock}/L$, with $L$ from $(S, \mathrm{AR}, \mathrm{TR})$ | size enters again, but only through $\eta_j$ |
| a condition, e.g. the tube no longer fits, or the stress falls below the allowable | none: the rule computes $\eta_j$ | the layout depends on $\tilde{\boldsymbol\ell}$, $\mathrm{TR}$ or the loads (implicit for stress-based cuts) |

Keep $\eta_j$ continuous. Snapping cuts to rib positions turns the outputs into staircase
functions of the design, which neither surrogates nor optimisers handle well.

**Console integrals.** $\hat m$, $z_\mathrm{cg}$, $K_g$ and $K_q$ gain the step
parameters as inputs, e.g. $K_g(\mathrm{TR}, \hat t_f, \eta_1, \ell^{(2)}/\ell^{(1)})$.
They remain piecewise smooth (continuously differentiable) in $\eta_j$, so they are still
easy to fit. However, $K_q$ already has 4 inputs without steps, so for stepped layouts
couple in Python (8.7).

**Stresses at a step.**

- Evaluate both sides. The peak stress is often just outboard of a cut, where a weaker
  section carries almost the same moment.
- The neutral axis jumps at a step. Each side uses its own $x_\mathrm{ch,na}$,
  $y_\mathrm{ch,na}$ in 6.7.
- Within about one section depth of a cut, the load passes through shear into the core or
  the adhesive (the Saint-Venant zone). Beam theory then gives only the nominal stress.
  Report steps with a flag, apply a stress concentration factor, or check with a finite
  element model.

**Gradual transitions.** Ply drops and linear thickness tapers keep
$\tilde{\boldsymbol\ell}(\eta)$ continuous. They need no breakpoints beyond the ends of
the transition, and they are also closer to well-designed joints.

### 8.6 Physics that new rules may add

These effects are outside the Euler–Bernoulli model of section 1. Their section
properties are still functions of $\tilde{\boldsymbol\ell}$, so they add normalised section
properties, not new similarity variables.

- **Shear deformation.** Soft cores (foam, honeycomb) can add a noticeable shear
  deflection. The section's shear rigidity $GA_s$ (shear modulus $G_k$ of each part, shear
  area $A_s$) is normalised as $GA_s = G_\mathrm{ref}\, c^2\, \widetilde{GA}_s(\tilde{\boldsymbol\ell})$.
  The standard Timoshenko shear-deformation parameter is

  $$
  \Phi = \frac{12\, EI_x}{GA_s\, L^2}
       = 12\, \frac{E_\mathrm{ref}}{G_\mathrm{ref}}\, \frac{\widetilde{EI}_x}{\widetilde{GA}_s} \left(\frac{c}{L}\right)^2
  $$

  For a cantilever, the shear deflection is about $\Phi/4$ (tip load) to $\Phi/3$
  (uniform load) of the bending deflection. For $\Phi \gtrsim 0.04$, add the Timoshenko
  term $dw_s/dz = V_y/GA_s$ to the solver, where $w_s$ is the flapwise deflection due to
  shear and $V_y$ the shear force of 6.3. That brings in one more flexibility number next
  to $\Pi_q$ and $\Pi_g$.
- **Torsion and the shear centre.** Closed sections (shells, tubes) are stiff in torsion;
  open ones (flat spars, I-spars) are not. Store the normalised torsion constant
  $\tilde J = J/c^4$ and the shear centre $(x_\mathrm{ch,sc}, y_\mathrm{ch,sc})$, from a 2D section solver (warping analysis).
  For a single closed shell cell, Bredt's formula is analytic:
  $\tilde J = 4\tilde A_\mathrm{enc}^2\, \tilde t_\mathrm{shell} / \tilde P$, with $\tilde A_\mathrm{enc}$
  the area enclosed by the shell's midline. It is linear in $\tilde t_\mathrm{shell}$.
- **Local buckling** of skins and webs. The critical stress scales as
  $E_k\,(t_\mathrm{panel}/b_\mathrm{panel})^2$, with $E_k$ the panel's Young's modulus,
  $t_\mathrm{panel}$ its thickness and $b_\mathrm{panel}$ its unsupported width. When the panel
  width scales with $c$, that is again a function of $\tilde{\boldsymbol\ell}$.
- **Sections that are not similar** (different root and tip airfoils, twist, or
  placement off the alignment line): $\eta$ or the placement becomes a direct section
  input (3.7, 8.4).

### 8.7 Generic DoE, datasets and coupling

**Section stage, per rule.**

- Evaluate the sections in 2D, from offset polygons of the airfoil (e.g. `shapely` or
  `sectionproperties`), instead of building and cutting a 3D console. This is much
  faster, and it is exact for prismatic sections.
- Sample only the Level C parts (8.3) over $\tilde{\boldsymbol\ell}$. The range must
  cover the largest local value, at the tip and in the outboard segments:
  $\tilde\ell_{i,\max} = \ell_{i,\max} / (\mathrm{TR}_{\min}\, c_{r,\min})$, from the
  largest absolute length, the smallest taper ratio and the smallest root chord of the
  study (taking the outboard segments' lengths for stepped layouts).

**Check stage.** Build 3D consoles with CadQuery, including stepped and tapered layouts
with $\eta_j$ and the step ratios as factors. Compare:

- the CAD mass with $\int m'\, dz$;
- CAD cuts just inboard and outboard of each $\eta_j$ with the normalised section
  properties, since a cut exactly at the step is ambiguous;
- the tip deflection, as in 4.5.

**Dataset layout.** One long-format table for all rules:

| Column | Content |
|---|---|
| `rule`, `part`, `material_role` | identifiers |
| one column per local parameter $\tilde\ell_i$ | named after the rule, e.g. `tf_rel`, `t_shell_rel`, `D_rel` |
| `A`, `Qx`, `Qy`, `Ix`, `Iy`, `Ixy` | per-part geometric moments (3.2) |
| `x_ch_min`, `x_ch_max`, `y_ch_min`, `y_ch_max` | fibre positions for stresses (6.7) |
| `J`, `x_ch_sc`, `y_ch_sc` | torsion, when 8.6 applies |

The normalised composite properties are formed when coupling, from the materials and the
layout.

**SplineCloud.**

- One surrogate per (rule, Level C part, moment), with the inputs $\tilde{\boldsymbol\ell}$
  (at most 4).
- Level A parts need no surrogate. For Level B parts, publish the six airfoil constants.
- The deflection surrogates of 6.6 make sense only for one-parameter rules without
  steps. Otherwise evaluate the normalised section properties, layout and solver in Python. That takes
  milliseconds per wing.

**Comparing rules.** A section-level plot such as $\widetilde{EI}_{x,\mathrm{eff}}$ against
$\tilde m'$ is not a fair comparison: each rule's $\tilde{\boldsymbol\ell}$ scales differently with the chord.
Compare at wing level instead, for a given planform and load case. Plot the tip
deflection or the peak stress against the console mass, which gives a Pareto front per
rule. `bending_response` already returns all of these.

**Code changes this implies** (not implemented yet):

- a `SectionRule` interface: absolute and relative parameters, `parts(airfoil, c, ...)`
  returning (part, material role, region), the local parameters and the fit constraints;
- a `SpanLayout`: segments with part presence, materials and the laws $\ell_i(\eta)$;
- in `coupling.py`: a grid with breakpoints, segment-wise assembly, left and right values
  at steps, and stresses on both sides.

### 8.8 Extensions of the current two-spar rule

These keep the one-input section surrogates and add inputs only where the similarity
breaks:

- **Another material pair:** recombine the stored geometric moments (3.3). No new CAD
  runs are needed.
- **Another rear/front ratio or spar position:** add levels to `rear_to_front_thicknesses`,
  `front_spar_positions` or `rear_spar_positions`. Each becomes an input of the section
  surrogates (up to 3 next to $\tilde t_f$).
- **Another airfoil:** re-run stage `sections` per airfoil. A family parameter such as
  the thickness ratio $t/c$ can be one of the extra inputs.
- **A shell:** the rule "shell + two spars" of 8.2, with the second local input
  $\tilde t_\mathrm{shell}$.
- **Spars that end early or change thickness:** a span layout (8.5), with the same
  normalised section properties.

## 9. Files

```
doe/twospar_doe/
├── METHODOLOGY.md         this document
├── PLAN.md                history: first full-factorial study, library fixes, findings
├── run_doe.py             stages sections / spanwise / check -> results/<stage>/
├── datasets.py            SplineCloud datasets -> results/datasets/
├── coupling.py            section model, planform, coupled bending solver
├── analyze.py             acceptance checks (4.5) and figures -> results/figures/
└── results/
    ├── sections/          config.json, sections.csv
    ├── spanwise/          config.json, consoles.csv, stations.csv
    ├── check/             config.json, consoles.csv, stations.csv
    ├── datasets/          the four SplineCloud datasets + README.md
    ├── figures/, tables/
    └── archive/full_factorial_v1/   the first 500-configuration run (PLAN.md)
```

Run from the repository root:

```
.venv14/bin/python doe/twospar_doe/run_doe.py --stage all --workers 8
.venv14/bin/python doe/twospar_doe/datasets.py
.venv14/bin/python doe/twospar_doe/analyze.py
```

## 10. Validation results (2026-12-17)

**DoE run.**

- Stage `sections`: 63 sections.
- Stage `spanwise`: 72 consoles, 1 512 stations.
- Stage `check`: 16 consoles.
- All 151 evaluations succeeded, in about 1.1 min with 8 worker processes.

**Acceptance checks** (`results/tables/acceptance.csv`, criteria from 4.5):

| Check | Result | Criterion |
|---|---|---|
| Normalised composite properties recombined from the geometric moments vs. `CompositeSection` | $8 \cdot 10^{-15}$ | $10^{-9}$ |
| Spanwise CAD vs. section table: $\widetilde{EI}_x$, $\widetilde{EI}_{x,\mathrm{eff}}$, $\widetilde{EI}_y$, $\tilde m'$ | $6.9 \cdot 10^{-5}$ | $10^{-3}$ |
| Spanwise CAD vs. section table: $\widetilde{EI}_{xy}$ (relative to $\widetilde{EI}_x$) | $3.5 \cdot 10^{-4}$ | $10^{-3}$ |
| Spanwise CAD vs. section table: $x_\mathrm{ch,na}$, $y_\mathrm{ch,na}$ (absolute) | $2.3 \cdot 10^{-4}$ | $10^{-3}$ |
| Similarity in $S$ and $\mathrm{AR}$: normalised section properties (336 stations) | $1.5 \cdot 10^{-6}$ | $10^{-4}$ |
| Similarity in $S$ and $\mathrm{AR}$: $\hat{m}$ (16 consoles) | $7.5 \cdot 10^{-9}$ | $10^{-4}$ |
| $\int m'\, dz$ (21 stations) vs. CAD console mass | $5.4 \cdot 10^{-4}$ | $10^{-3}$ |
| Coupled tip deflection, section table vs. direct CAD (72 consoles) | $2.5 \cdot 10^{-5}$ | $5 \cdot 10^{-3}$ |
| Beam integrator vs. $qL^4/30EI$ | $3.1 \cdot 10^{-5}$ | $10^{-4}$ |
| Tip deflection, 201 $\eta$ points vs. 801 | $2.2 \cdot 10^{-4}$ | $10^{-3}$ |
| Tip deflection, 21 $\eta$ points vs. 801 | $7.1 \cdot 10^{-3}$ | information |
| Product-term weight $\widetilde{EI}_{xy}^2/(\widetilde{EI}_x \widetilde{EI}_y)$ | $2.5 \cdot 10^{-3}$ | $10^{-2}$ |

The $\widetilde{EI}_x$ reconstruction error over all stations is at most $2.4 \cdot 10^{-5}$
(`figures/spanwise_reconstruction.png`). The one-input normalised section properties therefore
reproduce the CAD rigidity of any tapered console to well within the accuracy any
surrogate fit will reach.

**Consistency of the dimensionless coefficients (6.6),** checked on $S = 0.75$ m²,
$\mathrm{AR} = 8$, $\mathrm{TR} = 0.5$, $\hat t_f = 1\,\%$, $V_\infty = 25$ m/s:

- **Weight only:** the full solver and $-\Pi_g K_g$ agree to $5 \cdot 10^{-8}$.
- **Aerodynamic load only, $\alpha = 5^\circ$:** they agree to $6 \cdot 10^{-4}$. The
  difference is the product term with the chordwise force.

**Coupling example** (`figures/coupling_example.png`). This uses the **stand-in** Schrenk
aerodynamics, so the numbers show the method only, not a design result.

- Setup: $S = 0.75$ m², $\mathrm{AR} = 8$, $\mathrm{TR} = 0.5$, $\hat t_f = 1\,\%$
  ($t_f = 4.1$ mm), $V_\infty = 25$ m/s, $\alpha = 5^\circ$, $n = 1$.
- Per console: 110.6 N of lift and 0.441 kg of mass.
- Tip deflection: 79 mm, i.e. 6.5 % of $L$.
- Peak front-spar stress: −27 MPa (compression, upper edge, at the root).
- Flexibility numbers: $\Pi_q = 4.1 \cdot 10^{-4}$, $\Pi_g = 1.3 \cdot 10^{-4}$,
  $K_q = 163$.

**Figures** (`results/figures/`):

- `section_properties.png`: $\widetilde{EI}_x$, $\widetilde{EI}_y$, $\tilde m'$, $x_\mathrm{ch,na}$ and the spar shares vs.
  $\tilde t_f$;
- `spanwise_reconstruction.png`;
- `coupling_example.png`;
- `console_properties.png`: $\hat{m}$ and $K_g$ vs. $\hat t_f$ and $\mathrm{TR}$.
