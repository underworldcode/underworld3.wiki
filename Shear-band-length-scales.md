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
\sigma_y = \operatorname{smoothmax}\!\left( C_{\mathrm{eff}} + p\sin\phi + m\,H\,(e - \chi),\; s_{\min} \right), \qquad s_{\min} = 0.02\,C .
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

![Profiles across a band, peak and width against h](images/notch-length-scale-profiles.png)

*Vertical cuts through the right limb at x = 15 km. (a) l = 1 km at refinements 1–3; (b) refinement 3 at l = 0.25–2 km; (c) the peak strain rate over the far-field background against h; (d) the equivalent width against h (noisy: see below).*

**What converges where** (ξ = 0 unless stated; ✓ = converged, ✗ = failed):

| model | ref 1 | ref 2 | ref 3 |
|---|---|---|---|
| no length scale (exact Newton) | ✗ (ξ = 0); ✓ (ξ = 0.01) | ✗ (ξ = 0.01) | ✗ (any route, ξ ≤ 0.01) |
| micromorphic β = 0.01 | ✗ | ✗ | ✗ |
| micromorphic β = 0.05 | ✓ | ✓ | ✗ (✓ with ξ = 0.01) |
| micromorphic β = 0.1, l = 0.25–2 km | ✓ | ✓ | ✓ (5–12 steps) |
| micromorphic β = 0.2, l = 0.5, 1 km | ✓ | ✓ | ✓ |
| Cosserat c = 1, l = 0.5, 1 km | ✓ | ✓ | ✓ (4–5 steps) |

**Mesh independence.**
- The peak strain rate over the background changes by 0–3% from refinement 2 to 3, in every (β, l) pair; without a length scale it would roughly double.
- The profile shape converges (figure (a)).
- Refinement 1 is under-resolved: its peak is 15–35% low.

**The width.**
- At β = 0.1 the converged peak falls by 1.51–1.54× per doubling of $`l`$: peak $`\propto l^{-0.62}`$.
- At $`l`$ = 1 km it falls by 1.54–1.65× per doubling of $`\beta`$: peak $`\propto \beta^{-0.7}`$.
- The equivalent width from vertical cuts grows with $`l`$: 2.2, 3.0, 3.2, 4.0 km at $`l`$ = 0.25–2 km. But that estimator jitters by about ±0.5 km, because each band has a long tail on its upper side and the width depends on where the estimator cuts the support. The peak is the robust measure.
- Cosserat bands are wider, about 4 km at $`l`$ = 1 km and 3.5 km at 0.5 km, and insensitive to $`c`$ (±10% for $`c`$ = 0.5–1), to $`\xi`$ and to the degree of $`\omega`$.

**The residual-strength floor never engages.** The yield argument is bounded below by $`C + p\sin\phi - H\chi`$ (since $`e \ge 0`$ and $`C_{\mathrm{eff}} \ge C`$). That bound stays 24–68× above $`s_{\min}`$ in every run, even though $`H\chi`$ reaches 0.4–1.7 $`C`$. The micromorphic shift is first order, but it does not drive the yield stress to its floor.

## How the parameters act

- **$`l`$ sets the band.** It is the only length. The peak scales as $`l^{-0.62}`$ rather than the $`l^{-1}`$ a band exactly $`l`$ wide would give: the band has a structure of its own (an asymmetric profile with an upper tail, set by the notch geometry and the yield law) on top of $`l`$. It must be resolved: refinement 1 ($`h_{\min}`$ = 172 m) is under-resolved even at $`l`$ = 2 km, while refinements 2 and 3 agree for every $`l`$ down to 0.25 km. Our rule of thumb so far is $`l/h_{\min} \gtrsim 3`$; the bound is not yet measured.
- **$`\beta`$ is the short-wave rate-strengthening modulus.** It must exceed a threshold to regularise without $`\xi`$:
  - $`\beta`$ = 0.01 does nothing measurable (the shift peaks at 0.2 $`C`$);
  - 0.05 converges at refinements 1–2 but not 3;
  - 0.1 and 0.2 converge everywhere.

  The handoff estimate $`H \sim \tau_y/e_{\mathrm{band}} \approx 0.02\,\eta_{bg}`$ for the softening modulus puts the threshold at a few times that. Larger $`\beta`$ widens the band (peak $`\propto \beta^{-0.7}`$) and raises the yield stress near the band by up to 1.7 $`C`$. $`\beta`$ is therefore a physical parameter, not a numerical knob. Gradient plasticity predicts $`W \sim l\sqrt{H/|h_w|}`$, i.e. peak $`\propto l^{-1}\beta^{-1/2}`$; we see exponents of that kind but not those values.
- **$`\xi`$ adds to $`\beta`$ for short modes and acts alone for long ones.**
  - $`\beta = 0.05`$ fails at refinement 3, but $`\beta = 0.05`$ with $`\xi = 0.01`$ converges: a short-wave modulus $`(\beta + 2\xi)\eta_{bg}`$ = 0.07 η_bg, on the right side of the threshold.
  - With $`\beta`$ = 0.1 already above the threshold, $`\xi`$ is not needed. Whether $`\xi`$ still changes the band once $`\beta`$ is above the threshold is being measured ($`\xi`$ = 0.01 and 0.05 at $`\beta`$ = 0.1, $`l`$ = 1 km, refinements 2–3).
- **Cosserat $`c`$** sets how strongly $`\omega`$ follows the spin. The band width is insensitive to it over 0.5–1; $`c \to 0`$ recovers the plain problem continuously. $`\xi`$ has no measurable effect on the Cosserat band.

## What fails and what is open

- **Too weak a coupling fails like no coupling.** At $`\beta`$ = 0.01 the coupled and plain solves stall at the same residual. At $`\beta`$ = 0.05 and $`\xi = 0`$, refinement 3 stalls with the line search failing.
- **The width estimator.** Both the horizontal cuts (they cross both limbs low down) and the vertical cuts (the support cut-off on a tailed profile) are noisy at ±0.5 km. A fitted profile, or the second moment of $`\dot\varepsilon_{II}`$ across the band, would be a better width for a paper.
- **Refinement 4** runs on tight FMG (Krylov counts flat), but each Newton step costs about 80 minutes on the loaded campaign machine, single core. It is still running.
- **Not yet done:** coupled fields at np ≥ 3 on the notch itself (the unit tests pass at np = 3); FMG with a multi-component coupled field (3-D Cosserat); a log-strain-rate micromorphic field (smoothing $`\log e`$ lowers the contrast but changes the energy, so it is a different model, to be tested as a variant); other $`\eta_{bg}V`$ points and friction angles.
- **Found on the way:** `uw.function.evaluate` on a rebuilt model mixes non-dimensional and dimensional terms (negative $`\dot\varepsilon_{II}`$ at nodes, $`C_{\mathrm{eff}}`$ in Pa/s). The floor check therefore uses saved nodal arrays.

## Towards a short paper

The ingredients a paper needs (@bknight):
1. The monolithic coupled-field formulation and its Newton/FMG behaviour, including grid sequencing.
2. The linearised argument: micromorphic coupling = rate strengthening restricted to modes shorter than $`l`$; $`\xi`$ = the same at all wavelengths. This explains why $`\xi`$ never gave a length and $`\beta`$ does.
3. Mesh independence on the notch, measured by peak strain rate and profile shape, with refinement 4 to close it.
4. The scaling of the band with $`l`$ and $`\beta`$ (measured exponents −0.62 and −0.7 against the gradient-plasticity −1 and −½), and the $`\beta`$ threshold in terms of $`\beta + 2\xi`$.
5. Micromorphic against Cosserat: both regularise. Cosserat bands are about twice as wide at the same $`l`$, and their width is insensitive to $`c`$ and $`\xi`$.

Still needed: a robust width measure, the $`\beta`$ threshold mapped against $`\xi`$ and against the softening modulus, other $`\eta_{bg}V`$ and $`\phi`$, refinement 4, and a parallel run.

## History

- 2026-10-09 — created, from the overnight Hyperion campaign (2026-10-08/09) and Louis's choice of the micromorphic model as the default regularisation. The dead ends of the earlier attempts are on [[Spiegelman notch campaign 2026]] and in the campaign `HANDOFF.md`.
