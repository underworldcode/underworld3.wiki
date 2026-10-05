# Benchmarks

The viscoelastic set: what we are chasing for viscoelastic flow, what each one has told us, and what is next. One page per benchmark type — the viscoplastic notch is [[Spiegelman notch benchmark]]. Numbers are from our runs unless marked as the reference.

| Benchmark | Reference | Status (2026-10-05) |
|---|---|---|
| Steady simple shear, Oldroyd-B and FENE-P | closed forms; FENE-P: f²(f−1) = 2Wi²/L² | **Done.** Oldroyd-B exact. FENE-P first order in dt/λ: shear-stress errors +0.0068, +0.0034, +0.0018 at dt 0.1, 0.05, 0.025 (`tests/test_1068_fene_p.py`). |
| Waters and King start-up shear | analytic transient | **Done.** Separates the three histories: nodal converges, integration-point degrades as dt falls, Eulerian diverges at every dt. The peak tests the integrator, the settled state tests the transport. |
| DFG 2D-2 Newtonian cylinder, Re 100 | cd 3.22–3.24, cl max 0.99–1.01, St 0.295–0.305 | **Passed at res 40**: cl 0.993, St 0.305, cd 3.17 (2% low, resolution). Validates geometry, forces and time stepping. |
| Cross-slot instability, Oldroyd-B | pitchfork at De 0.35 (Poole) | **Found, threshold off.** The bifurcation appears only with the log store, SPD update and exp read, at De 0.71. Parked. |
| VE cylinder, Re 100 (DFG geometry) | none for this geometry; Richter et al. 2010 is FENE-P, 3-D, β 0.9 | **Open.** Shedding stops at Wi 0.5 with the global projection; cell fit and Eulerian stress keep shedding. A qualitative result with a scheme dependence. |

## Figures

![DFG 2D-2 Newtonian validation](images/dfg_newtonian_validation.png)

*The Newtonian cylinder at Re 100 on the res-40 mesh: the lift saturates at 0.993 against the reference band 0.99 to 1.01, St 0.305, cd 3.17 against 3.22 to 3.24.*

![Resolution collapse and FENE-P convergence](images/resolution_and_fene_convergence.png)

*Left: at Re 200, Wi 0.5 the settled lift amplitude falls with resolution in every scheme, so coarse "nice vortices" are an artefact. Right: FENE-P steady shear against the cubic $`f^2(f-1) = 2\mathrm{Wi}^2/L^2`$, first order in $`\Delta t/\lambda`$.*

![Re 100 Wi 0.5 res 40 forces for every stress scheme](images/re100_wi05_r40_forces.png)

*The open VE cylinder case: lift and drag at Re 100, Wi 0.5, res 40 for every stress scheme. The global projection runs go steady; the cell fit and the Eulerian stress keep shedding. The Eulerian run's lift sits about a mean of −0.5, an asymmetry we have not explained and should not forget. Newtonian for reference.*

## Next target

Creeping flow past a confined cylinder, Oldroyd-B, β 0.59, 2:1 blockage, Re 0. The drag coefficient against Wi is tabulated to four figures by Alves, Fan and Hulsen (132.36 at Wi 0 falling to about 117.8 by Wi 0.7; the log-conformation papers go past Wi 1). It needs a 2:1 channel and the Stokes limit of the existing cylinder driver, nothing new in the library, and it is the first place the four histories and two reconstructions can be ranked against a published number. The wall stress boundary layer that dominates the drag is exactly what the reconstruction question is about.

After that, FENE-P at Re 100 against Richter et al. 2010, as a trend comparison (β and dimensionality differ).

## What we learned about benchmarking itself

- Look at the frame, check it has saturated, then tabulate. Three comparisons lied in one afternoon before we made that a rule.
- A test asserts against a hard baseline or it is not a test.
- A metric needs a fixture that shows the effect: a regularisation checked only on a stable run hid an 18% diffusion.

## History

- 2026-10-05 — created; figures added for the DFG validation, the resolution collapse, the FENE-P convergence and the Re 100 force traces.
- 2026-10-05 — the notch row added here was moved to its own page, [[Spiegelman notch benchmark]]: one page per benchmark type.
