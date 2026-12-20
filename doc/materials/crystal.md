# Crystal

`Crystal` is a small-strain, rate-dependent crystal plasticity model for a
single crystal. Plastic deformation is the sum of shear slips on a number of
crystallographic slip systems; the slip rate of each system follows a power
law of the resolved shear stress, and the slip resistance of the systems
hardens through self and latent hardening. The elastic response is cubic or
isotropic, and the crystal can be rotated with respect to the global axes.
The model works internally with six stress and strain components and can be
used in 2D (plane strain) and 3D meshes.

For isotropic metal plasticity, use
[IsotropicHardeningPlasticity](isotropichardeningplasticity.md) or
[IsotropicKinematicHardening](isokinematichardening.md); for isotropic
rate-dependent plasticity, use [ViscoPlasticity](ViscoPlasticity.md).

```{warning}
The current implementation does not give a usable elastic-plastic response.
With the default `theta = 0.5` (any `theta > 0`) the local iteration stops
before it changes the stress: the stress stays elastic, the slip resistance
does not harden, and only the slips are computed. Once
$|\tau^\alpha/\tau_c^\alpha| > \mathtt{tol}^{1/m}$ on any system, the
material returns a tangent that does not belong to this stress update, and
the global Newton-Raphson iterations stop converging. With `theta = 0` the
update is an explicit forward Euler step with the same wrong tangent. None of
the example files runs without changes. See
[Stress update and tangent](#crystal-stress-update) and
[Examples](#crystal-examples).
```

## Theory

The textbook does not treat crystal plasticity. The general framework that
the model uses, flow theory, the integration of the rate equations, tangent
operators and rate-dependent plasticity, is treated in Sections 7.2–7.4
(pp. 223–252) and Section 8.3 (pp. 289–303) of *Non-Linear Finite Element
Analysis of Solids and Structures* (de Borst, Crisfield, Remmers and
Verhoosel, 2nd edition, 2012). The module docstring attributes the
formulation to Peirce, Shih and Needleman (1984), see the
[references](#crystal-references).

### Assumptions

Strains and rotations are small; the strain is split additively into an
elastic and a plastic part,
$\boldsymbol{\varepsilon} = \boldsymbol{\varepsilon}^{\mathrm{e}} +
\boldsymbol{\varepsilon}^{\mathrm{p}}$. Stresses and strains are vectors in
Voigt notation with engineering shear strains, in the order

```{math}
\boldsymbol{\sigma} =
\left[ \sigma_{11},\ \sigma_{22},\ \sigma_{33},\
\sigma_{23},\ \sigma_{13},\ \sigma_{12} \right]^{\mathrm{T}} ,
\qquad
\boldsymbol{\varepsilon} =
\left[ \varepsilon_{11},\ \varepsilon_{22},\ \varepsilon_{33},\
\gamma_{23},\ \gamma_{13},\ \gamma_{12} \right]^{\mathrm{T}} .
```

In a 2D mesh, the element provides $[\varepsilon_{11}, \varepsilon_{22},
\gamma_{12}]$; the model sets $\varepsilon_{33} = \gamma_{23} = \gamma_{13} =
0$ (plane strain), computes the full 3D response and returns the components
11, 22 and 12. The out-of-plane stresses ($\sigma_{33}$ and, for a rotated
crystal or out-of-plane slip, $\sigma_{23}$ and $\sigma_{13}$) are not zero.

### Elasticity and crystal orientation

In the crystal axes, the elastic stiffness is cubic,

```{math}
\mathbf{D}_{\mathrm{c}} =
\begin{bmatrix}
c_{11} & c_{12} & c_{12} & 0 & 0 & 0 \\
c_{12} & c_{11} & c_{12} & 0 & 0 & 0 \\
c_{12} & c_{12} & c_{11} & 0 & 0 & 0 \\
0 & 0 & 0 & c_{44} & 0 & 0 \\
0 & 0 & 0 & 0 & c_{44} & 0 \\
0 & 0 & 0 & 0 & 0 & c_{44}
\end{bmatrix} ,
```

or isotropic when the cubic constants are not given: $c_{11} = \lambda +
2\mu$, $c_{12} = \lambda$, $c_{44} = \mu$, with
$\lambda = E\nu/((1+\nu)(1-2\nu))$ and $\mu = E/(2(1+\nu))$.

The orientation of the crystal is given by two non-parallel vectors
$\mathbf{v}_1$, $\mathbf{v}_2$ in crystal axes and the same two vectors in
global axes. From each pair, an orthonormal basis is built,
$\mathbf{e}_1 = \mathbf{v}_1/|\mathbf{v}_1|$,
$\mathbf{e}_3 = \mathbf{v}_1 \times \mathbf{v}_2 / |\mathbf{v}_1 \times
\mathbf{v}_2|$, $\mathbf{e}_2 = \mathbf{e}_3 \times \mathbf{e}_1$, and the
rotation from crystal to global axes is
$\mathbf{R} = \mathbf{A}_{\mathrm{global}}\mathbf{A}_{\mathrm{crystal}}^{\mathrm{T}}$,
where the columns of $\mathbf{A}$ are the basis vectors. The global stiffness
is $\mathbf{D} = \mathbf{T}\,\mathbf{D}_{\mathrm{c}}\,\mathbf{T}^{\mathrm{T}}$,
with $\mathbf{T}$ the Voigt form of the rotation; a numerical comparison with
the rotation of the fourth-order tensor,
$C_{ijkl} = R_{ia}R_{jb}R_{kc}R_{ld}C^{\mathrm{c}}_{abcd}$, agrees to
round-off.

### Slip systems and resolved shear stress

Slip system $\alpha$ has the unit slip direction $\mathbf{s}^\alpha$ and
the unit slip plane normal $\mathbf{n}^\alpha$, both rotated to global axes
with $\mathbf{R}$. Its Schmid vector, in the Voigt order above, is

```{math}
\mathbf{P}^\alpha =
\left[ s_1 n_1,\ s_2 n_2,\ s_3 n_3,\
s_2 n_3 + s_3 n_2,\ s_1 n_3 + s_3 n_1,\ s_1 n_2 + s_2 n_1 \right]^{\mathrm{T}} ,
```

so that the resolved shear stress is
$\tau^\alpha = \mathbf{s}^\alpha \cdot \boldsymbol{\sigma}\,\mathbf{n}^\alpha
= \mathbf{P}^{\alpha\mathrm{T}}\boldsymbol{\sigma}$ and the plastic strain
rate is $\dot{\boldsymbol{\varepsilon}}^{\mathrm{p}} = \sum_\alpha
\dot{\gamma}^\alpha\,\mathbf{P}^\alpha$ (engineering shear components). The
systems that the code generates are listed under
[Slip systems](#crystal-slip-systems).

(crystal-slip-rate-and-hardening)=
### Slip rate and hardening

The slip rate of system $\alpha$ is a power law of the ratio of the resolved
shear stress and the slip resistance $\tau_c^\alpha$:

```{math}
\dot{\gamma}^\alpha = \dot{\gamma}_0\, \mathrm{sign}(\tau^\alpha)
\left| \frac{\tau^\alpha}{\tau_c^\alpha} \right|^m .
```

There is no yield surface: every system slips at a non-zero resolved shear
stress, but for a large exponent $m$ the rate is negligible for
$|\tau^\alpha| < \tau_c^\alpha$. The slip resistance starts at $\tau_0$ and
evolves as

```{math}
\dot{\tau}_c^\alpha = \sum_\beta H_{\alpha\beta}\, |\dot{\gamma}^\beta| ,
\qquad
H_{\alpha\beta} = h\,\left[ q + (1-q)\,\delta_{\alpha\beta} \right] ,
\qquad
h = h_0 \left( 1 - \frac{\tau_0}{\tau_s} \right)^a ,
```

with the self-hardening modulus $h$ on the diagonal and the latent-hardening
modulus $q\,h$ off the diagonal. The modulus $h$ is evaluated with the
*initial* resistance $\tau_0$, so it is a constant: the hardening is linear in
the accumulated slip and $\tau_s$ is not a saturation value of
$\tau_c^\alpha$ in this implementation.

### Time integration

The rate equations are integrated over a time increment $\Delta t$ with a
generalised midpoint rule, with residual

```{math}
r^\alpha = \Delta\gamma^\alpha - \theta\,\Delta t\,\dot{\gamma}^\alpha
- (1-\theta)\,\Delta t\,\dot{\gamma}^\alpha_{\mathrm{trial}} = 0 ,
```

where $\dot{\gamma}^\alpha$ is evaluated at the updated stress
$\boldsymbol{\sigma} = \boldsymbol{\sigma}_{\mathrm{trial}} -
\mathbf{D}\sum_\beta \Delta\gamma^\beta\mathbf{P}^\beta$ and
$\dot{\gamma}^\alpha_{\mathrm{trial}}$ at the elastic trial stress
$\boldsymbol{\sigma}_{\mathrm{trial}} = \boldsymbol{\sigma}_n +
\mathbf{D}\,\Delta\boldsymbol{\varepsilon}$ (not at the stress at the start
of the increment). The Jacobian of $r^\alpha$ is

```{math}
J_{\alpha\beta} = \delta_{\alpha\beta} + \theta\,\Delta t\,
\frac{\partial \dot{\gamma}^\alpha}{\partial \tau^\alpha}
\left[ \mathbf{P}^{\alpha\mathrm{T}}\mathbf{D}\,\mathbf{P}^\beta +
\frac{\tau^\alpha}{\tau_c^\alpha} H_{\alpha\beta}\,
\mathrm{sign}(\tau^\beta) \right] ,
\qquad
\frac{\partial \dot{\gamma}^\alpha}{\partial \tau^\alpha} =
\frac{m\,\dot{\gamma}_0}{\tau_c^\alpha}
\left| \frac{\tau^\alpha}{\tau_c^\alpha} \right|^{m-1} ,
```

and the tangent that the model returns is

```{math}
\mathbf{D}_{\mathrm{t}} = \mathbf{D} - \mathbf{D}\,\mathbf{P}\,
\mathbf{J}^{-1}\,\mathbf{P}^{\mathrm{T}}\mathbf{D} ,
```

with $\mathbf{P}$ the matrix with the columns $\mathbf{P}^\alpha$. How the
code applies these equations, and where it deviates from them, is described
in the next section.

## Implementation

(crystal-stress-update)=
### Stress update and tangent

The model is incremental: it uses the strain increment `dstrain` since the
last converged state and the stress stored in the history, not the total
strain. The time increment $\Delta t$ is `dtime` of the solver status, set
by the solver (for example `dtime` of
[NonlinearSolver](../solvers/NonlinearSolver.md), default 1.0). Per call:

1. Trial stress
   $\boldsymbol{\sigma}_{\mathrm{trial}} = \boldsymbol{\sigma}_n +
   \mathbf{D}\,\Delta\boldsymbol{\varepsilon}$, resolved shear stresses
   $\tau^\alpha_{\mathrm{trial}}$ and slip rates
   $\dot{\gamma}^\alpha_{\mathrm{trial}}$.
2. `theta > 0`: local Newton iteration on $r^\alpha$, starting from
   $\Delta\gamma^\alpha = \dot{\gamma}^\alpha_{\mathrm{trial}}\Delta t$ but
   with the stress $\boldsymbol{\sigma} = \boldsymbol{\sigma}_{\mathrm{trial}}$
   and $\tau_c^\alpha = \tau_{c,n}^\alpha$. For this starting point the
   residual is exactly zero, so the loop stops in the first iteration. The
   result is $\Delta\gamma^\alpha = \dot{\gamma}^\alpha_{\mathrm{trial}}
   \Delta t$, the elastic trial stress, and an unchanged slip resistance.
   The parameters `maxiter` and `tol` (in the stop criterion
   $\|\mathbf{r}\| < \mathtt{tol}\,\dot{\gamma}_0\,\Delta t$) therefore have
   no effect when $\Delta t > 0$.
3. `theta = 0` (or negative): explicit forward Euler step,
   $\Delta\gamma^\alpha = \dot{\gamma}^\alpha_{\mathrm{trial}}\Delta t$,
   $\boldsymbol{\sigma} = \boldsymbol{\sigma}_{\mathrm{trial}} -
   \mathbf{D}\,\mathbf{P}\,\Delta\boldsymbol{\gamma}$ and
   $\tau_c^\alpha = \tau_{c,n}^\alpha + \sum_\beta H_{\alpha\beta}
   |\Delta\gamma^\beta|$. This update relaxes the stress and hardens, but
   it is only conditionally stable: with the material parameters of the
   minimal example, $\Delta t = 0.1$ and a strain increment
   $\Delta\varepsilon_{11} = 2 \cdot 10^{-4}$ per step, it diverges within
   five increments.
4. History update: $\gamma^\alpha$, accumulated slips and
   $\tau^\alpha = \mathbf{P}^{\alpha\mathrm{T}}\boldsymbol{\sigma}$.
5. Tangent: the elastic $\mathbf{D}$ when all
   $|\Delta\gamma^\alpha| \le \mathtt{tol}\,\dot{\gamma}_0\,\Delta t$, which
   for both branches means
   $|\tau^\alpha_{\mathrm{trial}}/\tau^\alpha_c| \le \mathtt{tol}^{1/m}$
   (0.50 for `tol = 1e-6` and `m = 20`); otherwise $\mathbf{D}_{\mathrm{t}}$
   of the previous section ($\mathbf{D}$ when $\mathbf{J}$ is singular).

The tangent $\mathbf{D}_{\mathrm{t}}$ does not belong to either update. A
finite-difference check of the returned stress with respect to the strain
increment gives:

| Branch | Stress update | Finite-difference tangent | Returned tangent |
| --- | --- | --- | --- |
| `theta > 0` | elastic | $\mathbf{D}$ | $\mathbf{D}_{\mathrm{t}}$, far from $\mathbf{D}$ (in a test, entries about 200 times larger, of both signs) |
| `theta = 0` | forward Euler | somewhat softer than $\mathbf{D}$ | $\mathbf{D}_{\mathrm{t}}$ with $\mathbf{J} = \mathbf{I}$, that is $\mathbf{D} - \mathbf{D}\mathbf{P}\mathbf{P}^{\mathrm{T}}\mathbf{D}$, with entries of order $D^2$ |

In a global analysis with `NonlinearSolver`, the Newton-Raphson iterations
stalled in the tests at the first increment in which an integration point
passes
$|\tau^\alpha/\tau^\alpha_c| = \mathtt{tol}^{1/m}$; this was observed in
corrected copies of `minimal_single_slip.pro` and `simple_tension.pro`.
Below that point the model is linear elastic (with the crystal's elastic
anisotropy) and converges in one iteration.

(crystal-slip-systems)=
### Slip systems

Each set $i = 1, \ldots,$ `nsets` has a slip plane normal `plane<i>` and a
slip direction `dir<i>`, given in crystal axes and normalised by the code. A
set adds:

- one system with the given direction and normal, when the normal is not of
  the form $(\pm a, \pm a, 0)$;
- six systems when the normalised normal has $|n_1| = |n_2|$ and $n_3 = 0$
  (for example the default `[1, 1, 0]`): the given system and the five fixed
  systems with direction $[1,1,1]$ and the normals $[1,\bar{1},0]$,
  $[1,0,1]$, $[1,0,\bar{1}]$, $[0,1,1]$, $[0,1,\bar{1}]$. The given
  direction is not used for these five.

The code does not check that $\mathbf{s}^\alpha \perp \mathbf{n}^\alpha$.
The default system ($[1,1,1]$ on $(1,1,0)$) and the generated systems on
$(1,1,0)$, $(1,0,1)$ and $(0,1,1)$ have
$\mathbf{s}\cdot\mathbf{n} = 0.816$, so their Schmid vector has a non-zero
trace and the "slip" changes the volume. With `plane1 = [1, -1, 0]` the
system $[1,1,1](1,\bar{1},0)$ appears twice. The three sets of
`oriented_shear.pro` give 6 + 1 + 1 = 8 systems, of which five have
$\mathbf{s}\cdot\mathbf{n} \neq 0$. For a correct system, give a direction
in the plane and a normal that is not of the form $(\pm a, \pm a, 0)$, for
example `plane1 = [1.0, 1.0, 1.0]; dir1 = [1.0, -1.0, 0.0];`.

### Stress components and output

| Mesh | Components returned | Output labels |
| --- | --- | --- |
| 2D | 3: 11, 22, 12 (plane strain) | `S11`, `S22`, `S33`, `S23`, `S13`, `S12`, `GammaTotal`, `Gamma1`, `Tau1`, ... |
| 3D | 6: 11, 22, 33, 23, 13, 12 | the same |

The output always contains the six stress components of the 3D stress,
`GammaTotal` (the sum over all systems and increments of
$|\Delta\gamma^\alpha|$), and for the first five slip systems the slip
$\gamma^\alpha$ (`Gamma<i>`, with sign) and the resolved shear stress
$\tau^\alpha$ (`Tau<i>`). With [SmallStrainContinuum](../elements/smallstraincontinuum.md)
these are averaged to the nodes.

### Restrictions

- Elements: the model needs the strain increment `dstrain`, which
  [SmallStrainContinuum](../elements/smallstraincontinuum.md) provides in
  2D and 3D. [FiniteStrainContinuum](../elements/finitestraincontinuum.md)
  and [SmallStrainAxiSym](../elements/smallstrainaxisym.md) do not set it, so
  the model would see a zero increment.
- Solver: $\Delta t$ is `dtime` of the solver status. Solvers that do not set
  it leave $\Delta t = 0$, and then there is no slip.
- Elastic data: either all three of `c11`, `c12`, `c44` or `E` and `nu`.
  When only one or two cubic constants are given, the model uses `E` and
  `nu` and stops with an `AttributeError` when these are missing.
- Hardening: $\tau_s > \tau_0$; for $\tau_s < \tau_0$ and a non-integer `a`
  the hardening modulus is NaN.
- Orientation: `orient1_local` and `orient1_global` must not be parallel to
  the corresponding second vector (default $[0, 1, 0]$); otherwise the basis
  contains NaN.
- Slip system sets: `nsets` from 1 to 3; a fourth or higher set repeats the
  third.
- Only small strains and rotations; the crystal axes do not rotate with the
  material.

## Parameters

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `type` | Material type. | String | Required; `"Crystal"`. |
| `c11`, `c12`, `c44` | Cubic elastic constants in crystal axes. | Float | Optional; used only when all three are given. |
| `E` | Young's modulus of the isotropic fallback. | Float | Required when the cubic constants are not all given. |
| `nu` | Poisson's ratio of the isotropic fallback. | Float | Required when the cubic constants are not all given. |
| `nsets` | Number of slip system sets. | Integer | Optional; default 1; 1 to 3. |
| `plane1`, `dir1` | Slip plane normal and slip direction of set 1, in crystal axes. | Array | Optional; default `[1, 1, 0]` and `[1, 1, 1]`; see [Slip systems](#crystal-slip-systems). |
| `plane2`, `dir2` | The same for set 2. | Array | Optional; default `[1, 0, 1]` and `[1, 1, 1]`; used when `nsets` ≥ 2. |
| `plane3`, `dir3` | The same for set 3. | Array | Optional; default `[0, 1, 1]` and `[1, 1, 1]`; used when `nsets` = 3. |
| `orient1_local`, `orient1_global` | First orientation vector in crystal and in global axes. | Array | Optional; both needed; without them the crystal axes are the global axes. |
| `orient2_local`, `orient2_global` | Second orientation vector in crystal and in global axes. | Array | Optional; both needed; default `[0, 1, 0]` for both. Read only when the first pair is given. |
| `gamma0` | Reference slip rate $\dot{\gamma}_0$. | Float | Optional; default 0.001; in 1/time. |
| `m` | Rate exponent $m$. | Float | Optional; default 20.0. |
| `tau0` | Initial slip resistance $\tau_0$. | Float | Optional; default 1.0. |
| `h0` | Hardening parameter $h_0$. | Float | Optional; default 1.0. |
| `taus` | Parameter $\tau_s$ of the hardening modulus. | Float | Optional; default 1.5; must exceed `tau0`. |
| `a` | Exponent $a$ of the hardening modulus. | Float | Optional; default 2.0. |
| `qab` | Latent-hardening ratio $q$. | Float | Optional; default 1.4. |
| `theta` | Integration parameter $\theta$; `0` selects the explicit update. | Float | Optional; default 0.5. |
| `maxiter` | Maximum number of local Newton iterations. | Integer | Optional; default 20; no effect, see [Stress update and tangent](#crystal-stress-update). |
| `tol` | Tolerance of the local iteration, also used for the elastic/plastic switch of the tangent. | Float | Optional; default 1.0e-6. |

All quantities in consistent units. The model reads no other keys; the key
`nlgeom` that appears in two example files is not used.

### Parameters read by the element

| Parameter | Description | Type | Remarks |
| --- | --- | --- | --- |
| `rho` | Mass density, read by the element. | Float | Required only for analyses that need the mass matrix. |

(crystal-examples)=
## Examples

The three input files in `examples/materials/crystal/` use a
`SmallStrainContinuum` element group with a 2D mesh. None of them runs as
it is:

- the mesh files give external forces as `u[2] = 0.0 1.0;`, which the mesh
  reader cannot evaluate (`SyntaxError`);
- `simple_tension.pro` and `oriented_shear.pro` have comments after the
  values (`c11 = 168.0e3;   # MPa`). PyFEM removes only lines that *start*
  with `#`, so the comment is glued to the next key (`#MPac12`), and
  `c12`, `c44` and most of the other keys are lost; the model then looks
  for `E` and stops with an `AttributeError`.

With these two problems fixed in a copy, the analyses stall as described
under [Stress update and tangent](#crystal-stress-update).

### Example 1: one element, isotropic elasticity

From
[`examples/materials/crystal/minimal_single_slip.pro`](../../examples/materials/crystal/minimal_single_slip.pro),
one four-node element with isotropic elasticity and one slip system set
(which gives six systems, see [Slip systems](#crystal-slip-systems)):

```text
ContElem =
{
  type = "SmallStrainContinuum";

  material =
  {
    type = "Crystal";

    # Isotropic elastic fallback to keep the example compact.
    E  = 70000.0;
    nu = 0.33;

    # One slip-system set.
    nsets = 1;
    plane1 = [1.0, 1.0, 0.0];
    dir1   = [1.0, 1.0, 1.0];

    # Identity crystal orientation.
    orient1_local  = [1.0, 0.0, 0.0];
    orient1_global = [1.0, 0.0, 0.0];
    orient2_local  = [0.0, 1.0, 0.0];
    orient2_global = [0.0, 1.0, 0.0];

    # Rate-dependent slip law.
    gamma0 = 0.001;
    m      = 20.0;

    # Hardening parameters.
    tau0 = 25.0;
    h0   = 150.0;
    taus = 120.0;
    a    = 2.0;
    qab  = 1.0;

    theta   = 0.5;
    maxiter = 20;
    tol     = 1.0e-6;
  };
};

solver =
{
  type = "NonlinearSolver";
  maxCycle = 20;
  dtime    = 0.1;
};
```

The group name `ContElem` matches the element line
`1 'ContElem' 1 2 3 4 ;` of the mesh file `minimal_single_slip.dat`. The
`dtime` of the solver is the time increment $\Delta t$ of the slip law.

### Example 2: cubic crystal, rotated, three slip system sets

From
[`examples/materials/crystal/oriented_shear.pro`](../../examples/materials/crystal/oriented_shear.pro),
a cubic crystal rotated by 45° about the $z$-axis, with three slip system
sets. The block is shown as it is in the file; remove the comments after the
values before running it:

```text
  material =
  {
    type = "Crystal";

    # Elastic properties (cubic crystal - copper)
    c11 = 168.0e3;   # MPa
    c12 = 121.0e3;   # MPa
    c44 = 75.0e3;    # MPa

    # Multiple slip system sets
    nsets = 3;

    # Set 1: {110}<111> slip
    plane1 = [1.0, 1.0, 0.0];
    dir1   = [1.0, 1.0, 1.0];

    # Set 2: {110}<111> slip (different variant)
    plane2 = [1.0, 0.0, 1.0];
    dir2   = [1.0, 1.0, 1.0];

    # Set 3: {110}<111> slip (different variant)
    plane3 = [0.0, 1.0, 1.0];
    dir3   = [1.0, 1.0, 1.0];

    # Crystal orientation (45-degree rotation about z-axis)
    # This will align the slip systems favorably for shear
    orient1_local  = [1.0, 0.0, 0.0];
    orient1_global = [0.707, 0.707, 0.0];  # cos(45°), sin(45°), 0
    orient2_local  = [0.0, 1.0, 0.0];
    orient2_global = [-0.707, 0.707, 0.0]; # -sin(45°), cos(45°), 0

    # Viscoplasticity parameters
    gamma0 = 0.001;   # Reference shear strain rate (1/s)
    m      = 30.0;    # Higher rate sensitivity

    # Hardening parameters (copper)
    tau0 = 60.0;      # Initial CRSS (MPa)
    h0   = 200.0;     # Initial hardening modulus (MPa)
    taus = 180.0;     # Saturation stress (MPa)
    a    = 2.0;       # Hardening exponent
    qab  = 1.4;       # Latent hardening ratio

    # Integration parameters
    theta   = 0.5;
    nlgeom  = false;
    maxiter = 25;
    tol     = 1.0e-6;
  };
```

The orientation vectors give the rotation
$\mathbf{R} = \mathbf{R}_z(45°)$; the code normalises them, so `0.707` is
accurate enough. Contrary to the comments, the three sets are not
$\{110\}\langle 111\rangle$ systems: the slip direction $[1,1,1]$ does not
lie in the planes $(1,1,0)$, $(1,0,1)$ and $(0,1,1)$. The `gamma` column of
the `GraphWriter` in this file uses `type = "material"`, which `GraphWriter`
does not know, so it writes zeros.

### Additional examples

- Uniaxial tension of a cubic crystal on a 2 × 2 mesh:
  [`examples/materials/crystal/simple_tension.pro`](../../examples/materials/crystal/simple_tension.pro).
- An overview of the three files:
  `examples/materials/crystal/README.md`.

## Developer notes

### Source and classes

- Source: `pyfem/materials/Crystal.py`, class
  {py:class}`pyfem.materials.Crystal.Crystal`, derived from
  {py:class}`pyfem.materials.BaseMaterial.BaseMaterial`.
- Helpers: `transform2To3` and `transform3To2` in
  `pyfem/materials/MatUtils.py` (2D ↔ 3D Voigt vectors and matrices).

### Methods

| Method | Purpose |
| --- | --- |
| `__init__` | Sets the defaults of `theta`, `nlgeom`, `maxiter`, `tol` before `BaseMaterial.__init__`; reads the other parameters with `getattr(props, ..., default)` after it; builds `self.D`, `self.R`, the slip systems and the output labels. |
| `_setupElasticProperties` | `self.Dlocal` (cubic or isotropic). |
| `_setupCrystalOrientation`, `_computeRotationMatrix` | `self.R`; calls `_transformElasticMatrix`. |
| `_getVoigtTransformation`, `_transformElasticMatrix` | $\mathbf{T}$ and `self.D` $= \mathbf{T}\mathbf{D}_{\mathrm{c}}\mathbf{T}^{\mathrm{T}}$. |
| `_setupSlipSystems`, `_generateSlipSystems` | `self.slipSystems` (list of `(s, n)` in global axes), `self.nslip`. |
| `_computeSchmidFactors` | `self.schmid` ($6 \times n_{\mathrm{slip}}$, the $\mathbf{P}^\alpha$) and `self.spin` (skew part of $\mathbf{s}\otimes\mathbf{n}$, not used). |
| {py:meth}`~pyfem.materials.Crystal.Crystal.getStress` | Stress update and tangent; returns 3 or 6 components. |
| `_computeSlipRates`, `_computeHardeningMatrix` | Power law; the constant matrix $\mathbf{H}$ (the argument `gamma_cum` is not used). |
| `_implicitIntegration`, `_explicitIntegration` | The two branches of the update. |
| `_computeJacobian`, `_computeTangent` | $\mathbf{J}$ and $\mathbf{D}_{\mathrm{t}}$. |
| `_storeOutput` | Fills `self.outData` (sets the array directly, not through `storeOutputs`). |

### History variables

Set in `_initializeHistory` and committed once in the constructor:

| Name | Shape | Initial value | Meaning |
| --- | --- | --- | --- |
| `stress` | 6 | zeros | Stress (3D Voigt), the base of the incremental update. |
| `tau_c` | `nslip` | `tau0` | Slip resistance $\tau_c^\alpha$. |
| `gamma` | `nslip` | zeros | Slip $\gamma^\alpha$, with sign. |
| `tau` | `nslip` | zeros | Resolved shear stress $\tau^\alpha$ (output only). |
| `gamma_cum` | `nslip` | zeros | Accumulated $\sum|\Delta\gamma^\alpha|$ per system. |
| `gamma_total` | scalar | 0.0 | Sum of `gamma_cum` over the systems (`GammaTotal`). |

### Deformation object

`getStress` uses only `kinematics.dstrain` (3 or 6 components; any other
length is treated as 3). It reads $\Delta t$ from `self.solverStat.dtime`,
the solver status that the element set passes to the material. The model
does not set `kinematics.g` or `kinematics.dgdstrain`, so it adds no
dissipation.

### Pitfalls and how to repair the model

- In `_implicitIntegration`, the stress must be consistent with the initial
  guess of $\Delta\gamma$: either start from $\Delta\gamma = 0$, or start
  from $\boldsymbol{\sigma} = \boldsymbol{\sigma}_{\mathrm{trial}} -
  \mathbf{D}\mathbf{P}\Delta\boldsymbol{\gamma}$ with the matching
  $\tau_c$. The $(1-\theta)$ term should use the rates at the start of the
  increment, not at the trial stress.
- `_computeTangent` should use the Jacobian of the converged local problem
  of the branch that was used; for `theta = 0` the expression
  $\mathbf{D} - \mathbf{D}\mathbf{P}\mathbf{J}^{-1}\mathbf{P}^{\mathrm{T}}\mathbf{D}$
  with $\mathbf{J} = \mathbf{I}$ is not a tangent. Check a change with a
  finite-difference derivative of `getStress` with respect to `dstrain`.
- `_generateSlipSystems` should generate the symmetry-equivalent systems of
  the given system and check $\mathbf{s}\cdot\mathbf{n} = 0$; the hardening
  modulus should depend on $\tau_c^\alpha$ (or on the accumulated slip) to
  give saturation.
- `nlgeom` is set but not used; `self.spin` is computed but not used.
- `MaterialManager` creates one `Crystal` object per integration point, and
  each builds its own slip systems and $\mathbf{D}$.

See [developing material models](../develop/materials_dev.md) for the
general procedure.

## See also

- [ViscoPlasticity](ViscoPlasticity.md): isotropic rate-dependent
  plasticity.
- [IsotropicHardeningPlasticity](isotropichardeningplasticity.md) and
  [IsotropicKinematicHardening](isokinematichardening.md).
- [SmallStrainContinuum](../elements/smallstraincontinuum.md): the element
  to use with this model.
- [NonlinearSolver](../solvers/NonlinearSolver.md): sets `dtime`.
- [Materials overview](overview.md).
- [Developing material models](../develop/materials_dev.md).

### Textbook

- Section 7.2, pp. 223–239: flow theory of plasticity.
- Section 7.3, pp. 239–249: integration of the stress-strain relation.
- Section 7.4, pp. 249–252: tangent stiffness operators.
- Section 8.3, pp. 289–303: visco-plasticity.

(crystal-references)=
### Literature

- D. Peirce, C.F. Shih and A. Needleman, A tangent modulus method for rate
  dependent solids, *Computers & Structures* 18 (1984) 875–887. Named in the
  module docstring as the basis of the formulation.
- The module docstring also names the hardening law of Bassani and Wu with
  corrections by Kysar (1997); the implemented hardening is not that law
  (see [Slip rate and hardening](#crystal-slip-rate-and-hardening)).

% TODO literature reference: full references for Bassani and Wu and for Kysar (1997), if the hardening law is changed to follow them
