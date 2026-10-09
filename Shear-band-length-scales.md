# Shear-band length scales: micromorphic and Cosserat continua

Rate-independent Drucker–Prager plasticity has no length scale, so the width of a shear band is set by the mesh. On the [[Spiegelman notch benchmark]] that shows up two ways:
- the band narrows with every refinement;
- Newton fails at the finest meshes, whatever the solver, because the band keeps trying to collapse below the cell size.

This page records how we gave the band a length of its own: two generalised continua, solved monolithically with the flow. It explains what each parameter does and what works and fails. Both continua converge on the notch at the finest resolution we ran, with no rate strengthening at all.

The runs, numbers and scripts are in `notch_length_scale/` of [uw3-campaigns](https://github.com/lmoresi/uw3-campaigns) (`REPORT.md`, `drivers/`). The code is on the branch `feature/shear-band-length-scale`.

![The shear bands at refinement 3 for the four continua](images/notch-length-scale-bands-ref3.png)

*Strain-rate invariant at refinement 3 (h ≈ 43 m at the notch), no rate strengthening, the strong layer above the notch only, with the colour range clipped to show the bands. Top two: micromorphic, β = 0.1, l = 1 and 0.5 km. Bottom two: Cosserat, c = 1, l = 1 and 0.5 km.*

## Why rate strengthening is not a length

The campaign's regulariser so far has been rate strengthening, $`\tau_y \to \tau_y + 2\xi\eta_{bg}\dot\varepsilon_{II}`$. In a steady viscous problem it adds a modulus $`2\xi\eta_{bg}`$ at every wavelength. Nothing in it has the dimension of length, and the measured band width is $`W \approx 31\sqrt{\xi h}`$ km: it still goes to zero with $`h`$, only more slowly. With exact LU, at refinement 3 and $`\xi \le 0.01`$, no solver route converged (Newton overshoots about 100× along the band's soft mode). A length has to enter the plasticity itself.

## The machinery: coupled volume fields

`SNES_Stokes_SaddlePt.add_coupled_field(field, F0, F1=None, momentum_flux=None)` adds a scalar or vector field $`c`$ to the Stokes system as an extra DM field, with its own weak form

```math
\int_\Omega \left( F_0\,\psi + \mathbf{F}_1 \cdot \nabla\psi \right) \mathrm{d}\Omega = 0 \qquad \forall \psi ,
```

solved in the same Newton system as $`(\mathbf{u}, p)`$:
- Every Jacobian block touching $`c`$ (its row against $`\mathbf{u}`$, $`p`$ and $`c`$, and the $`\mathbf{u}`$ and $`p`$ rows against its column) is derived symbolically and follows `consistent_jacobian`.
- `momentum_flux` adds a stress to the momentum flux. `add_coupled_dirichlet_bc` fixes $`c`$ on a boundary.
- Every new path is guarded, so an ordinary Stokes solve compiles byte-identical C.
- Tests: `tests/test_1070_stokes_coupled_fields.py`. A one-way field equals `Projection`; the two-way Jacobian passes a Taylor test (slope 2); the Cosserat shear layer converges at order 3. Everything passes serially and at np = 3.

## Micromorphic (gradient) plasticity

A scalar field $`\chi`$ (P1) is tied to the strain-rate invariant $`e = \dot\varepsilon_{II}`$ by an energy

```math
\Psi = \frac{H}{2}\,(e - \chi)^2 + \frac{A}{2}\,|\nabla\chi|^2, \qquad A = H\,l^2 ,
```

so that, with $`m`$ the strong-layer mask (the weak inclusion must not drive $`\chi`$),

```math
H\,(\chi - m\,e) - \nabla\cdot(A\,\nabla\chi) = 0
\quad\Longleftrightarrow\quad
\chi - l^2\nabla^2\chi = m\,e ,
```

and the yield stress is shifted by the conjugate force $`s = H(e - \chi) = -A\nabla^2\chi`$:

```math
\sigma_y = \mathrm{smoothmax}\!\left( C_{\mathrm{eff}} + p\sin\phi + m\,H\,(e - \chi),\; s_{\min} \right), \qquad s_{\min} = 0.02\,C .
```

In code this is the `F0`/`F1` pair above for `add_coupled_field`, plus the shifted yield stress. The parameters are $`l`$ and $`\beta = H/\eta_{bg}`$.

**What it does, linearised.** For a perturbation of wavenumber $`k`$ across the band,

```math
\hat\chi = \frac{\hat e}{1 + l^2k^2}, \qquad
\hat s = H\,\frac{l^2k^2}{1 + l^2k^2}\;\hat e .
```

So the micromorphic shift is **rate strengthening with modulus $`H`$ that acts only on modes shorter than $`l`$**:
- $`kl \ll 1`$: $`\hat s \approx H l^2 k^2\,\hat e \to 0`$, and long-wavelength flow is untouched;
- $`kl \gg 1`$: $`\hat s \approx H\,\hat e`$, and a band trying to narrow below $`l`$ meets the full modulus.

Compare $`\xi`$: modulus $`2\xi\eta_{bg}`$ at every $`k`$. The two add for short modes,

```math
\text{short-wave modulus} \approx (\beta + 2\xi)\,\eta_{bg}, \qquad \text{long-wave modulus} = 2\xi\,\eta_{bg} ,
```

and that is the frame for how $`\beta`$, $`l`$ and $`\xi`$ interact (below). The cross blocks of the Jacobian scale with $`H`$, not with the viscosity contrast. That is why this coupling, unlike the earlier attempts (a lagged smoothed rate, an independent rate field in the viscosity, gradient damage on the cohesion), leaves Newton well behaved.

## 2-D Cosserat continuum

A micro-rotation rate $`\omega`$ (a scalar in 2-D) with continuum spin $`W = \tfrac12(\partial_x u_y - \partial_y u_x)`$ and $`E = \begin{pmatrix}0&-1\\1&0\end{pmatrix}`$:

```math
\boldsymbol\sigma \to \boldsymbol\sigma + 2\eta_c\,(W - \omega)\,E \quad\text{(skew stress, via momentum\_flux)},
```

```math
-\nabla\cdot\mathbf{m} + 4\eta_c\,(\omega - W) = 0, \qquad \mathbf{m} = 2\,\eta_{\mathrm{eff}}\,l^2\,\nabla\omega .
```

The plasticity sees the generalised invariant $`e_{\mathrm{gen}}^2 = \dot\varepsilon_{II}^2 + \tfrac12 l^2|\nabla\omega|^2`$, so $`\eta_{\mathrm{eff}} = \tau_y/(2e_{\mathrm{gen}})`$ scales both the deviatoric and the couple stress. The Cosserat viscosity $`\eta_c = c\,\eta_{\mathrm{lin}}`$ is not yielded. A band narrower than $`l`$ pays for its rotation gradient.

The linear law is verified against the closed-form sheared layer: P2 $`\omega`$ and P2 $`\mathbf u`$ converge at order 2.9–3.0.

## Solving it

- **Exact Newton** (MUMPS LU of the Jacobian itself) is the reference. From the viscous seed with $`\chi = 0`$ it takes 5–12 steps at every refinement.
- **The production solver works with the coupled field.** That solver is the Schur fieldsplit, with split 0 = $`[\mathbf u, \chi]`$ under geometric FMG (Galerkin coarse operators, SOR smoothing) and split 1 = $`p`$:
  - with every linear solve to $`10^{-8}`$, it takes the exact-LU Newton count (5–6), and its Krylov count per step is flat in $`h`$: 32–37, 33–44 and 26–43 at refinements 1–3, and 37–39 for the first steps at refinement 4;
  - under Eisenstat–Walker the early loose directions make the line search take $`\lambda = 0.01`$–0.1 across the band, and Newton crawls (57 steps at refinement 2).
- **Grid sequencing works.** The meshes are nested, so the coarse P2/P1 interpolant evaluated at the fine nodes is an exact transfer. From refinement 2, refinement 3 converges in 5 steps (163 Krylov) against 6 (216) cold. Two traps:
  - build the coarse model before the fine one (#767);
  - pass the unit-aware coordinates to `evaluate`.
- **In parallel**, a coupled field in split 0 must not inherit the velocity block size. That was the np = 3 hang, now fixed.

## What we measured

Notch at $`\eta_{bg}V = 5\times10^{23}`$ Pa·s·mm/yr, $`\phi = 30°`$, $`C = 10^8`$ Pa, residual strength $`0.02C`$, smooth yield law. Refinements 1–3 have $`h_{\min}`$ = 172, 86 and 43 m.

![The bands against l and refinement](images/notch-length-scale-l-sweep.png)

*Micromorphic, β = 0.1, ξ = 0. Rows: l = 0.25, 0.5, 1, 2 km. Columns: refinements 1–3. Refinement 1 facets the band edges; at refinements 2 and 3 the bands look the same, and they widen with l.*

**Refinements 1–5** ($`h_{\min}`$ = 172, 86, 43, 21, 11 m; β = 0.1, ξ = 0; rendered from the saved runs, no re-solve):

![Strain-rate maps, refinements 3-5](images/notch-length-scale-refinement-maps.png)

*$`\log_{10}\dot\varepsilon_{II}`$ at refinements 3, 4, 5 (columns), l = 1 and 0.5 km (rows), on one colour scale covering every panel. A few vertices at the weak inclusion's corners evaluate to $`\dot\varepsilon_{II} \le 0`$ on the rebuilt model and are drawn grey.*

![The left band with the mesh](images/notch-length-scale-refinement-zoom.png)

*An 8 km window on the left band at x = −15 km, with the mesh. The elements crossing the band are 530, 265 and 132 m: 9, 18 and 35 cells across W at l = 1 km. $`h_{\min}`$ is reached only at the notch tip.*

![Profiles across the left band, refinements 1-5](images/notch-length-scale-refinement-profiles.png)

*$`\dot\varepsilon_{II}`$ over the far-field background on the cut x = −15 km. Refinement 1 is under-resolved; refinements 2–5 lie on one curve.*

![W and peak against h](images/notch-length-scale-width-peak-vs-h.png)

*Integral width (background = median outside ±9 km of the peak) and peak over that background, against $`h_{\min}`$, for every $`l`$. At l = 2 km this background is noisy for the peak, because the broad band leaves only a few km of the cut outside the window.*

**What converges where** (ξ = 0 unless stated; ✓ = converged, ✗ = failed):

| model | ref 1 | ref 2 | ref 3 |
|---|---|---|---|
| no length scale (exact Newton) | ✗ (ξ = 0); ✓ (ξ = 0.01) | ✗ (ξ = 0.01) | ✗ (any route, ξ ≤ 0.01) |
| micromorphic β = 0.01 | ✗ | ✗ | ✗ |
| micromorphic β = 0.05 | ✓ | ✓ | ✗ (✓ with ξ = 0.01) |
| micromorphic β = 0.1, l = 0.25–2 km | ✓ | ✓ | ✓ (5–12 steps); ref 4 ✓ (5 steps) at l = 1, 2 km |
| micromorphic β = 0.2, l = 0.5, 1 km | ✓ | ✓ | ✓ |
| Cosserat c = 1, l = 0.5, 1 km | ✓ | ✓ | ✓ (4–5 steps) |

**The width measure.** The band width is the *integral width*: on a vertical cut through one limb, the area of $`\dot\varepsilon_{II}`$ above the far-field background within ±6 km of the peak, divided by the peak height, times $`\cos 37.5°`$ for the width normal to the band; then the median over 8 cuts at $`|x|`$ = 12–21 km.
- It needs no support cut-off.
- The equivalent width used earlier stops its support at 10% of the peak. On these profiles, which have a long tail on the upper side, that cut-off moved by ±0.5 km between limbs and refinements.
- The spread between the 8 cuts (0.4–1.3 km) is real: each limb widens toward the surface.

**Mesh independence.** Cells are $`W`$ (km) / peak over background; $`\xi = 0`$.

| model | ref 1 | ref 2 | ref 3 | ref 4 | ref 5 |
|---|---|---|---|---|---|
| micromorphic β = 0.1, l = 0.25 km | 3.55 / 1.77 | 2.59 / 2.66 | 2.45 / 2.72 | **2.44 / 2.77** | |
| micromorphic β = 0.1, l = 0.5 km | 3.82 / 1.39 | 3.45 / 1.74 | 3.40 / 1.80 | **3.39 / 1.82** | **3.39 / 1.83** |
| micromorphic β = 0.1, l = 1 km | 4.28 / 0.97 | 4.27 / 1.13 | 4.26 / 1.17 | **4.26 / 1.18** | **4.26 / 1.18** |
| micromorphic β = 0.1, l = 2 km | 4.10 / 0.72 | 4.36 / 0.75 | 4.49 / 0.76 | **4.52 / 0.76** | |
| micromorphic β = 0.2, l = 1 km | 4.58 / 0.63 | 4.64 / 0.69 | 4.67 / 0.71 | | |
| Cosserat c = 1, l = 0.5 km | | 4.42 / 0.73 | 4.45 / 0.74 | | |
| Cosserat c = 1, l = 1 km | 4.89 / 0.27 | 4.91 / 0.29 | 4.93 / 0.30 | | |

- From refinement 3 to 4, and from 4 to 5 ($`h_{\min}`$ = 11 m), $`W`$ and the peak change by under 1%.
- From 2 to 3 they change by 0–4% in every (β, l) pair. Without a length scale the peak would roughly double with each refinement, and $`W \propto \sqrt h`$.
- Refinement 1 is under-resolved: its peak is 15–35% low.
- Newton takes 5 steps at refinements 4 and 5, on tight FMG and grid-sequenced from the level below. The Krylov count per Newton step does not grow with refinement: 37–39 at refinement 4, 24–47 at refinement 5 on 16 ranks. Refinement 5 took 74 and 92 minutes at $`l`$ = 1 and 0.5 km.

**The residual-strength floor never engages.** The yield argument is bounded below by $`C + p\sin\phi - H\chi`$ (since $`e \ge 0`$ and $`C_{\mathrm{eff}} \ge C`$). That bound stays 24–68× above $`s_{\min}`$ in every run, even though $`H\chi`$ reaches 0.4–1.7 $`C`$. The micromorphic shift is first order, but it does not drive the yield stress to its floor.

## How the parameters act

- **$`l`$ sets the width.** At refinement 3, β = 0.1: $`W`$ = 2.45, 3.40, 4.26, 4.49 km at $`l`$ = 0.25, 0.5, 1, 2 km.
  - $`W`$ rises steeply up to $`l \approx 1`$ km and flattens beyond. Part of that flattening is the estimator, not the notch. Widening the integration window from ±6 km to the whole cut moves $`W`$ by at most 1%. But the background (the median of the cut) sits inside the band's broad tails at large $`l`$. With the background taken from outside the band, $`W`$ = 3.63, 4.62, 5.42 km at $`l`$ = 0.5, 1, 2 km: still sublinear, but not saturated by 2 km. Refinement 3 → 4 ratios are unchanged under every variant. Over $`l`$ = 0.25–1 km, $`W \approx 2 + 2.3\,l`$ km roughly. That is not proportional to $`l`$: the band has a structure set by the notch and the yield law on which $`l`$ acts.
  - The peak falls about 1.5× per doubling of $`l`$.
  - $`l`$ must be resolved: refinement 1 ($`h_{\min}`$ = 172 m) is under-resolved at every $`l`$, while refinements 2–4 agree down to $`l`$ = 0.25 km.
- **$`\beta`$ is the short-wave rate-strengthening modulus.** It must exceed a threshold to regularise without $`\xi`$:
  - $`\beta`$ = 0.01 does nothing measurable;
  - 0.05 converges at refinements 1–2 but not 3;
  - 0.1 and 0.2 converge everywhere.

  Above the threshold, a larger $`\beta`$ widens the band a little ($`W`$ = 4.26 → 4.67 km for β = 0.1 → 0.2 at $`l`$ = 1 km) and lowers the peak (1.17 → 0.71). It raises the yield stress near the band by up to 1.7 $`C`$, so $`\beta`$ is a physical parameter, not a numerical knob. The softening modulus estimated in the campaign handoff, $`\tau_y/e_{\mathrm{band}} \approx 0.02\,\eta_{bg}`$, puts the threshold at a few times that.
- **$`\xi`$ sets the intensity, not the width.** At β = 0.1, $`l`$ = 1 km, refinement 3:

  | ξ | W (km) | peak |
  |---|---|---|
  | 0 | 4.26 | 1.17 |
  | 0.01 | 4.28 | 0.78 |
  | 0.05 | 4.18 | 0.23 |

  Once $`l`$ has fixed the width, rate strengthening only flattens the contrast across the band. This is the linearised picture: $`\xi`$ adds the modulus $`2\xi\eta_{bg}`$ at every wavelength, $`\beta`$ only below $`l`$. Below the threshold the two add: $`\beta`$ = 0.05 fails at refinement 3, but with $`\xi`$ = 0.01 it converges. $`\xi`$ alone never regularises, because it has no length. The map below shows that $`\xi`$ counts for more than its share of $`\beta + 2\xi`$.
- **Which parameters are needed: the $`\beta`$–$`\xi`$ map.** 32 runs at refinement 3, exact Newton:

  ![beta-xi map](images/notch-length-scale-beta-xi-map.png)

  - **$`\xi`$ is not needed for convergence.** With $`\xi = 0`$ every $`\beta \ge 0.06`$ converges at $`l`$ = 1 km, and every $`\beta \ge 0.08`$ at $`l`$ = 0.5 km. The threshold in $`\beta`$ rises as $`l`$ falls: a narrower band needs a stiffer micro-continuum.
  - **A little $`\xi`$ removes the threshold.** $`\xi`$ = 0.005 makes every $`\beta \ge 0.06`$ converge at $`l`$ = 0.5 km; $`\xi`$ = 0.02 gives 5 Newton steps in every cell.
  - **$`\xi`$ is worth more than 2ξ of $`\beta`$.** At $`l`$ = 0.5 km, (β, ξ) = (0.06, 0.005) converges in 12 steps while (0.07, 0) diverges, though both have $`\beta + 2\xi`$ = 0.07. So $`(\beta + 2\xi)`$ is not the controlling combination. In the linearised picture, $`\xi`$ also stiffens the long wavelengths, where $`\beta`$'s coupling vanishes ($`\hat s \to 0`$ for $`kl \ll 1`$). Newton's difficulties are evidently not confined to modes shorter than $`l`$.
  - **Width: $`l`$ first, then $`\beta`$, then $`\xi`$.** At β = 0.1, $`l`$ = 1 km, ξ = 0 → 0.02 changes $`W`$ by 1%. Near the threshold, $`\xi`$ widens the band by 11% at $`l`$ = 1 km and 16% at 0.5 km.
  - **$`\xi`$ lowers the peak** by a factor of 2–3 between 0 and 0.02, in every row.
  - **The strength shift stays moderate.** The largest $`H\chi`$ is at most 1.0 $`C`$, and the yield floor is never approached.

  **In practice:** to leave the band intensity alone, use $`\xi = 0`$ with $`\beta`$ just above the threshold for the chosen $`l`$. Adding $`\xi \approx`$ 0.005–0.01 halves the Newton steps near the threshold, at under 10% in $`W`$ and 20–40% in the peak. Caveat: these are refinement-3 numbers, and near the threshold $`W`$ still moved with $`h`$ at coarser refinements, so the low-β cells need a refinement-4 check.
- **Cosserat:** $`l`$ sets the width there too (4.45 km at 0.5 km, 4.93 km at 1 km). The width is insensitive to $`c`$ (0.5 or 1), to the degree of $`\omega`$, and to $`\xi`$, which again only lowers the peak (0.30 → 0.24 at ξ = 0.01). $`c \to 0`$ recovers the plain problem continuously. **At the same $`l`$, Cosserat bands are only about 15% wider than micromorphic ones, but about 4× weaker in peak strain rate:** diffuse shear zones rather than sharp bands. (An earlier version of this page said "twice as wide"; that came from the horizontal-cut estimator and is withdrawn.)

## What fails and what is open

- **Too weak a coupling fails like no coupling.** At $`\beta`$ = 0.01 the coupled and plain solves stall at the same residual. At $`\beta`$ = 0.05 and $`\xi = 0`$, refinement 3 stalls with the line search failing.
- **Width estimators that cut the support are noisy.** The horizontal cuts cross both limbs low down; the vertical equivalent width stops at 10% of the peak. Both jitter by ±0.5 km on these tailed profiles. The integral width above replaces them.
- **Small $`l`$ is expensive for the preconditioner.** At $`l`$ = 0.25 km the FMG-preconditioned Krylov solve needs more than 100 iterations per Newton step and stagnates near 3e-8 relative, against 30–40 at $`l`$ = 1 km. Inexact Newton (Eisenstat–Walker) converges it at refinement 4 in 13 steps.
- **Parallel:** np = 2 and np = 4 agree with serial (same Newton count, widths to 1e-9); refinement 5 ran at np = 16.
- **Not yet done:** coupled fields at np ≥ 3 on the notch itself (the unit tests pass at np = 3); FMG with a multi-component coupled field (3-D Cosserat); a log-strain-rate micromorphic field (smoothing $`\log e`$ lowers the contrast but changes the energy, so it is a different model, to be tested as a variant); other $`\eta_{bg}V`$ points and friction angles.
- **Found on the way:** `uw.function.evaluate` on a rebuilt model mixes non-dimensional and dimensional terms (negative $`\dot\varepsilon_{II}`$ at nodes, $`C_{\mathrm{eff}}`$ in Pa/s). The floor check therefore uses saved nodal arrays.

## Towards a short paper

The ingredients a paper needs (@bknight):
1. The monolithic coupled-field formulation and its Newton/FMG behaviour, including grid sequencing.
2. The linearised argument: micromorphic coupling = rate strengthening restricted to modes shorter than $`l`$; $`\xi`$ = the same at all wavelengths. This explains why $`\xi`$ never gave a length and $`\beta`$ does.
3. Mesh independence on the notch, by integral width and peak strain rate, through refinement 5.
4. What sets the band: $`l`$ sets the width (sublinearly; whether the notch caps it needs a far-field background), $`\beta`$ must clear a threshold and then widens the band slightly, and $`\xi`$ sets the intensity, not the width. $`\xi`$ is optional, and a small amount of it buys Newton robustness out of proportion to its modulus.
5. Micromorphic against Cosserat: both regularise. At the same $`l`$ the Cosserat bands are about 15% wider and about 4× weaker in peak strain rate. Their width is insensitive to $`c`$ and $`\xi`$.

Still needed: the $`\beta`$ threshold against the softening modulus, and the low-β cells of the map at refinement 4; the saturation of $`W(l)`$ against the notch size (a wider notch should lift the plateau); other $`\eta_{bg}V`$ and $`\phi`$.

## History

- 2026-10-09 — created, from the overnight Hyperion campaign (2026-10-08/09) and Louis's choice of the micromorphic model as the default regularisation. The dead ends of the earlier attempts are on [[Spiegelman notch campaign 2026]] and in the campaign `HANDOFF.md`.
- 2026-10-09 — refinement 4 converges (W and peak within 1% of refinement 3); integral width replaces the cut-off estimators; ξ sets the intensity, not the width; the Cosserat "twice as wide" withdrawn (an estimator artefact): about 15% wider, 4× weaker.
- 2026-10-09 — the β–ξ map at refinement 3: ξ is optional, the β threshold rises as l falls, and ξ counts for more than β + 2ξ suggests; refinement 4 at l = 0.5 km.
- 2026-10-09 — the W(l) plateau is partly the width estimator's background; refinement 3 → 4 unchanged.
- 2026-10-10 — refinement 5 at np = 16 (l = 1 and 0.5 km): W and the peak unchanged from refinement 4; refinement 4 at l = 0.25 km.
- 2026-10-10 — figures for refinements 1–5 (maps, mesh zoom, profiles, W and peak against h with the current estimator) replace the refinement 1–3 profile figure, whose width panel used the old cut-off estimator.
