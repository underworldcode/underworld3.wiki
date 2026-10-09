# Shear-band length scales

Drucker–Prager plasticity has no length scale, so on the [[Spiegelman notch benchmark]] the shear bands narrow with every mesh refinement and Newton eventually fails. We give the band a length of its own by adding a field to the continuum, solved in the same Newton system as the flow. Two formulations are implemented:
- the **micromorphic** (gradient-plasticity) model, which we use as the default;
- a **2-D Cosserat** continuum.

On the notch both converge at every refinement with no rate strengthening. The micromorphic band width is unchanged from refinement 3 to refinement 5 ($`h_{\min}`$ = 11 m).

Code: branch `feature/shear-band-length-scale`. Drivers, raw numbers and the full run log: `notch_length_scale/` in [uw3-campaigns](https://github.com/lmoresi/uw3-campaigns) (`REPORT.md`).

## Formulations

### Coupled fields in the Stokes solver

`stokes.add_coupled_field(field, F0, F1=None, momentum_flux=None)` adds a scalar or vector `MeshVariable` $`c`$ to the Stokes system as an extra DM field, with its own weak form

```math
\int_\Omega \left( F_0\,\psi + \mathbf{F}_1 \cdot \nabla\psi \right) \mathrm{d}\Omega = 0 \qquad \forall \psi .
```

$`F_0`$ and $`\mathbf F_1`$ may depend on $`\mathbf u`$, $`p`$, $`c`$ and their gradients. `momentum_flux` is a stress added to the momentum flux. `add_coupled_dirichlet_bc(value, boundary, field)` fixes $`c`$ on a boundary; without it, $`c`$ has the natural condition $`\mathbf F_1\cdot\mathbf n = 0`$.

Every Jacobian block between $`c`$ and $`(\mathbf u, p)`$ is derived symbolically, so Newton sees the full coupling. Ordinary Stokes solves are unaffected; their generated C is byte-identical. Tests: `tests/test_1070_stokes_coupled_fields.py`.

### Micromorphic plasticity (the default)

A scalar field $`\chi`$, with the units of a strain rate, is tied to the strain-rate invariant $`e = \dot\varepsilon_{II}`$ by two terms added to the dissipation:

```math
\Psi_\chi = \frac{H}{2}\,(e - \chi)^2 + \frac{A}{2}\,|\nabla\chi|^2, \qquad A = H\,\ell^2 .
```

Stationarity in $`\chi`$ makes $`\chi`$ the strain rate smoothed over the length $`\ell`$:

```math
H\,(\chi - m\,e) - \nabla\cdot(A\,\nabla\chi) = 0
\quad\Longleftrightarrow\quad
\chi - \ell^2\nabla^2\chi = m\,e ,
```

where $`m`$ masks the plastic layer, so a viscous inclusion does not drive $`\chi`$. Stationarity in $`\mathbf u`$ shifts the yield stress by $`H(e - \chi) = -A\nabla^2\chi`$:

```math
\sigma_y = \mathrm{smoothmax}\!\left( C + p\sin\phi + m\,H\,(e - \chi),\; s_{\min} \right).
```

Where deformation is concentrated more sharply than $`\ell`$, $`e > \chi`$ and the material is stronger; on the flanks of a band it is weaker. Strain spreads until it varies over about $`\ell`$, and where it already does, $`\chi \approx e`$ and the law is plain Drucker–Prager. For a perturbation of wavenumber $`k`$ the shift is

```math
\hat s = H\,\frac{\ell^2k^2}{1 + \ell^2k^2}\;\hat e ,
```

a rate strengthening of modulus $`H`$ that acts only on modes shorter than $`\ell`$. Rate strengthening $`\xi`$ acts at every wavelength and so sets no length.

Parameters:
- $`\ell`$, the length;
- $`H = \beta\,\eta_{bg}`$, the modulus. It must be comparable to the yielded viscosity $`\tau_y/\dot\varepsilon_{\mathrm{band}}`$: on the notch $`\beta \ge 0.06`$–0.08.

```python
chi = uw.discretisation.MeshVariable("chi", mesh, 1, degree=1, units="1/s")
H = uw.expression(r"H_{\chi}", uw.quantity(0.1 * eta_bg, "Pa*s"), "micromorphic modulus")
ell = uw.expression(r"\ell", uw.quantity(1.0, "km"), "micromorphic length")
e = stokes.Unknowns.Einv2           # strain-rate invariant
m = material.sym[0]                 # 1 in the plastic layer, 0 elsewhere

stokes.add_coupled_field(
    chi,
    F0=H * (chi.sym[0] - m * e),
    F1=H * ell**2 * chi.sym.jacobian(mesh.CoordinateSystem.N),
)

s_min = 0.02 * C
stokes.constitutive_model.Parameters.yield_stress = uw.maths.smooth_max(
    C + sin_phi * p.sym[0] + m * H * (e - chi.sym[0]), s_min, s_min)
```

### 2-D Cosserat continuum

A micro-rotation rate $`\omega`$ (a scalar in 2-D) relative to the continuum spin $`W = \tfrac12(\partial_x u_y - \partial_y u_x)`$ adds a skew stress to the momentum balance and has its own moment balance:

```math
\boldsymbol\sigma \to \boldsymbol\sigma + 2\eta_c\,(W - \omega)\,\mathbf E,
\qquad \mathbf E = \begin{pmatrix}0&-1\\1&0\end{pmatrix},
```

```math
-\nabla\cdot\mathbf{m} + 4\eta_c\,(\omega - W) = 0,
\qquad \mathbf{m} = 2\,\eta_{\mathrm{eff}}\,\ell^2\,\nabla\omega .
```

The yield law sees the generalised invariant $`e_{\mathrm{gen}}^2 = \dot\varepsilon_{II}^2 + \tfrac12\ell^2|\nabla\omega|^2`$. So $`\eta_{\mathrm{eff}} = \tau_y/(2e_{\mathrm{gen}})`$ scales both the deviatoric and the couple stress, and a band narrower than $`\ell`$ pays for its rotation gradient. The Cosserat viscosity $`\eta_c = c\,\eta_{\mathrm{lin}}`$ does not yield.

Parameters: $`\ell`$ and $`c`$.

```python
omega = uw.discretisation.MeshVariable("omega", mesh, 1, degree=1, units="1/s")
spin = stokes.Unknowns.W[1, 0]
grad_omega = omega.sym.jacobian(mesh.CoordinateSystem.N)
eta_c = c * eta_lin

cm = stokes.constitutive_model      # generalised invariant in the yield law
edot_II = cm._strainrate_inv_II.sym
cm._strainrate_inv_II.sym = sympy.sqrt(edot_II**2 + ell**2 * (grad_omega * grad_omega.T)[0, 0] / 2)

stokes.add_coupled_field(
    omega,
    F0=4 * eta_c * (omega.sym[0] - spin),
    F1=2 * cm.viscosity * ell**2 * grad_omega,
    momentum_flux=2 * eta_c * (spin - omega.sym[0]) * sympy.Matrix([[0, -1], [1, 0]]),
)
```

## Example: the Cosserat shear layer

A linear Cosserat layer $`0 < y < 1`$, sheared by $`u_x(1) = U`$ with $`\omega = 0`$ on both walls, has a closed form. Take $`\eta = \eta_c = 1`$ and couple modulus $`B = 2\eta\ell^2 = 0.02`$. The shear stress $`\sigma_{xy} = T`$ is constant, and

```math
\omega = -\frac{T}{2\eta}\left[1 - \frac{\cosh k(y - \tfrac12)}{\cosh(k/2)}\right],
\qquad k^2 = \frac{4\eta_c\,\eta}{B\,(\eta + \eta_c)},
\qquad (\eta + \eta_c)\,u_x' + 2\eta_c\,\omega = T .
```

P2 $`\omega`$ and P2 $`\mathbf u`$ converge at third order:

| $`h`$ | $`\lVert\omega - \omega_{\mathrm{exact}}\rVert_2`$ | $`\lVert u_x - u_{\mathrm{exact}}\rVert_2`$ |
|---|---|---|
| 1/8 | 1.09e-3 | 1.16e-4 |
| 1/16 | 1.50e-4 | 1.53e-5 |
| 1/32 | 1.93e-5 | 1.94e-6 |

The two coarser levels are a regression test in `test_1070`.

## Example: the Spiegelman notch

The notch of the [[Spiegelman notch benchmark]]:
- $`\eta_{bg} = 10^{23}`$ Pa s, convergence 5 mm/yr, $`\phi = 30°`$, $`C = 10^8`$ Pa, residual strength $`0.02\,C`$;
- the smooth (sqrt soft-min) yield law, no rate strengthening ($`\xi = 0`$) unless stated;
- refinements 1–5 of `notch_mesh1`, with $`h_{\min}`$ = 172, 86, 43, 21 and 11 m at the notch tip. The elements crossing the band are 530, 265 and 132 m at refinements 3, 4 and 5.

**Solving it:**
- consistent Newton from the viscous seed, with $`\chi = 0`$;
- exact LU of the Jacobian as the reference;
- in production, the default fieldsplit, with velocity and $`\chi`$ together under geometric FMG and pressure in the Schur split;
- every linear solve tight ($`10^{-8}`$), because Eisenstat–Walker makes Newton crawl here;
- refinements 4 and 5 grid-sequenced from the level below;
- refinement 5 ran on 16 ranks.

### Micromorphic: the width does not change with refinement

![Strain-rate maps, refinements 3-5](images/notch-length-scale-refinement-maps.png)

*$`\log_{10}\dot\varepsilon_{II}`$ at refinements 3, 4 and 5 (columns), $`\ell`$ = 1 and 0.5 km (rows), β = 0.1, one colour scale for every panel.*

![The left band with the mesh](images/notch-length-scale-refinement-zoom.png)

*The left band at x = −15 km with the mesh: 9, 18 and 35 elements across the band at refinements 3, 4 and 5 for $`\ell`$ = 1 km.*

![Profiles across the left band, refinements 1-5](images/notch-length-scale-refinement-profiles.png)

*$`\dot\varepsilon_{II}`$ over the far-field background across the left band. Refinements 2–5 lie on one curve.*

![Width and peak against h](images/notch-length-scale-width-peak-vs-h.png)

*Band width and peak strain rate against $`h_{\min}`$: micromorphic (β = 0.1) solid, for every $`\ell`$; Cosserat (c = 1) dashed.*

Band width $`W`$ (km), β = 0.1. $`W`$ is the area of $`\dot\varepsilon_{II}`$ above the far-field background on a vertical cut through one limb, divided by the peak height and taken normal to the band, as the median of 8 cuts. The background is the median outside ±9 km of the peak.

| $`\ell`$ (km) | ref 3 | ref 4 | ref 5 | Newton steps, ref 4 / 5 |
|---|---|---|---|---|
| 0.25 | 2.66 | 2.67 | | 13 (inexact Newton) |
| 0.5 | 3.63 | 3.63 | 3.64 | 5 / 5 |
| 1 | 4.62 | 4.64 | 4.64 | 5 / 5 |
| 2 | 5.42 | 5.44 | | 5 |

- The peak strain rate changes by under 1% between refinements 4 and 5.
- The yield-stress floor is never reached.

### Multigrid cost: flat where the length is resolved

Krylov iterations per Newton step (median / max), with every linear solve tight to $`10^{-8}`$:
- $`h`$ is the element crossing the band at x = −15 km: 2.1, 1.1, 0.53, 0.27 and 0.13 km at refinements 1–5;
- refinements 1–3 start cold from the viscous seed;
- refinements 4–5 are grid-sequenced, so their steps are fewer and easier.

| model | ref 1 | ref 2 | ref 3 | ref 4 | ref 5 |
|---|---|---|---|---|---|
| micromorphic $`\ell`$ = 2 km | 34/36 | 36/37 | 34/38 | 27/37 | |
| micromorphic $`\ell`$ = 1 km | 36/37 | 36/44 | 36/43 | 27/39 | 32/38 |
| micromorphic $`\ell`$ = 0.5 km | 39/43 | 49/64 | 54/88 | 33/51 | 37/47 |
| micromorphic $`\ell`$ = 0.25 km | 43/52 | 63/188 | stagnates | inexact Newton only | |
| Cosserat $`\ell`$ = 1 km | 36/36 | 34/36 | 34/35 | 32/39 | 47/49 |
| Cosserat $`\ell`$ = 0.5 km | 35/37 | 36/37 | 35/36 | 32/38 | 27/38 |
| no length scale, $`\xi`$ = 0.03 | 35/38 | 47/50 | linear solve fails | | |

Where the band is resolved on the coarse multigrid levels, the cost per Newton step does not change with refinement. That holds for micromorphic $`\ell \ge`$ 1 km and for Cosserat. The one exception is a single point: Cosserat at $`\ell`$ = 1 km rises to 47 at refinement 5, on 16 ranks. It grows as the band approaches the coarse-level element size (micromorphic $`\ell`$ = 0.5 and 0.25 km). Without a length scale, the band shrinks with $`h`$ and the linear solve fails at refinement 3: 36, then 226, then 500 iterations, ending in `DIVERGED_LINEAR_SOLVE`.

### What the parameters do

- **$`\ell`$ sets the width**, less than proportionally: 2.7, 3.6, 4.6 and 5.4 km at $`\ell`$ = 0.25, 0.5, 1 and 2 km.

  ![The bands against ℓ and refinement](images/notch-length-scale-l-sweep.png)

  *β = 0.1, ξ = 0. Rows: $`\ell`$ = 0.25, 0.5, 1, 2 km. Columns: refinements 1–3.*
- **$`\beta`$ must clear a threshold**, then widens the band a little:
  - with $`\xi = 0`$ the solve converges at refinement 3 for $`\beta \ge 0.06`$ at $`\ell`$ = 1 km and $`\beta \ge 0.08`$ at $`\ell`$ = 0.5 km;
  - $`\beta`$ = 0.01 has no measurable effect.
- **$`\xi`$ sets the band intensity, not its width.** At β = 0.1, $`\ell`$ = 1 km, raising $`\xi`$ from 0 to 0.02 lowers the peak 2–3× and changes $`W`$ by 1%. A small $`\xi`$ (0.005–0.02) removes the $`\beta`$ threshold and gives 5 Newton steps everywhere; it is optional.

  ![β–ξ map](images/notch-length-scale-beta-xi-map.png)

  *Refinement 3, $`\ell`$ = 1 km (top) and 0.5 km (bottom): Newton steps, band width, peak over background, and the largest shift $`H\chi/C`$. The widths in this figure use the whole-cut median as background and read about 8% below the table above.*

### Cosserat

With $`c = 1`$ and P1 $`\omega`$ the Cosserat model converges at every refinement at $`\xi = 0`$:
- 4–5 exact Newton steps at refinements 1–3;
- 3–4 grid-sequenced steps at refinements 4 and 5.

Its width does not change with refinement either:

| $`\ell`$ (km) | ref 1 | ref 2 | ref 3 | ref 4 | ref 5 | peak, ref 5 |
|---|---|---|---|---|---|---|
| 0.5 | | 5.33 | 5.33 | 5.34 | 5.34 | 0.92 |
| 1 | 6.61 | 6.63 | 6.65 | 6.68 | 6.69 | 0.46 |

At the same $`\ell`$ the Cosserat bands are about 45% wider than the micromorphic ones (6.69 against 4.64 km at $`\ell`$ = 1 km) and 2–2.7 times weaker in peak strain rate: diffuse shear zones rather than sharp bands. The width is insensitive to $`c`$ (0.5 or 1), to the degree of $`\omega`$, and to $`\xi`$. $`c \to 0`$ recovers the plain problem.

![Cosserat strain-rate maps, refinements 3-5](images/notch-length-scale-refinement-maps-cosserat.png)

*Cosserat, c = 1, ξ = 0: $`\log_{10}\dot\varepsilon_{II}`$ at refinements 3, 4 and 5 (columns), $`\ell`$ = 1 and 0.5 km (rows).*

![Bands at refinement 3](images/notch-length-scale-bands-ref3.png)

*Refinement 3, ξ = 0, colour range clipped to the bands. Top: micromorphic, β = 0.1, $`\ell`$ = 1 and 0.5 km. Bottom: Cosserat, c = 1, $`\ell`$ = 1 and 0.5 km.*

## What did not work

- **Rate strengthening alone.** $`\xi`$ adds a modulus at every wavelength and no length, and the band width followed $`W \approx 31\sqrt{\xi h}`$ km. At refinement 3 with $`\xi \le 0.01`$, no solver route converged, even with exact linear solves: line search, trust region, warm start, homotopy, pseudo-transient continuation and partial Newton all failed.
- **A smoothed strain rate fed to the yield law as lagged data.** The smoothing never enters the Jacobian, so the iteration is Picard.
- **An independent smoothed strain rate inside the viscosity**, $`\eta = \tau_y/(2\bar\varepsilon)`$. Its cross term $`-\tau_y\dot\varepsilon/\bar\varepsilon^2`$ spans the whole viscosity contrast, and the block preconditioner failed.
- **Gradient damage acting on the cohesion.** The yield function stays local, and the band still collapses to the mesh. The length has to enter the plasticity.
- **Too weak a coupling.** At $`\beta`$ = 0.01 the micromorphic solve stalls at the same residual as the plain one.
- **Very small $`\ell`$ under FMG.** At $`\ell`$ = 0.25 km the FMG-preconditioned solve needs more than 100 Krylov iterations per Newton step and stalls near $`3\times10^{-8}`$. Inexact Newton converges it.

The longer account of the unregularised problem is on [[Spiegelman notch campaign 2026]].

## History

- 2026-10-09: created from the overnight campaign on Hyperion (2026-10-08/09). The micromorphic model was chosen as the default regularisation.
- 2026-10-09/10: refinements 4 and 5 (16 ranks); the width is unchanged through refinement 5. The band-width estimator was settled as the integral width with a far-field background.
- 2026-10-10: page re-planned around the formulations and examples. The running analysis moved to `REPORT.md` in uw3-campaigns.
- 2026-10-10: multigrid cost against refinement, with and without a length scale.
- 2026-10-10: Cosserat through refinement 5. With the far-field background it is about 45% wider and 2–2.7 times weaker than the micromorphic band (earlier: 15% and 4 times, from the whole-cut background).
