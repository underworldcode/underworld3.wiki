# Solvers and multigrid

What we understand about making the nonlinear Stokes and Navier–Stokes solves converge, and how they fail. The recipes for the viscoplastic cases are skills in the repository (`nonlinear-solver`, `plasticity-solvers`); this page keeps the moving parts.

## Standing rules

Full multigrid always, with three or four levels: a coarse gmsh base and `refinement=2` with a smoothing callback is the happy medium for graded meshes. The consistent Newton tangent is the default; Picard is the opt-in, by name, where a hard-yield solve needs it as an entry. Test a linear solver with −F(x), never with a random solution or a random right-hand side.

## What we have seen

- **A stall that looks like a hang** is usually a coefficient the smoother cannot handle. The FENE-P cylinder runs spent their full 300 Krylov iterations per Newton step and the Newton loop ran to its maximum once the wall layer alternated between a saturated and a free spring, a coefficient contrast of 5 within one cell layer. The guard read 15 minutes without a force write as a hang. The cause was in the constitutive record (see [[Constitutive models]]), not in the solver.
- **The yielded band makes the Newton velocity block near-singular** (Rayleigh quotient 1.8e-7); no multigrid solves it, only LU; the α-blend is a tangent regularisation.
- **Drucker–Prager pressure coupling makes the Schur complement indefinite**; `newton_pressure_coupling=False` fixes it.
- **Approach from above works when the entry is at the onset**: a viscous solve to the yielded state, then full Newton on every rung; ladders in V or α are the wrong direction.

## What did not work, and why

- **Nitsche free-slip with γ = 10** was a cliff, 100 times worse than 12.5, because h had been redefined under it. Rotated strong free-slip is preferred and needs no calibration.
- **A fixed-h `-snes_test_jacobian`** on a power-law rheology reports truncation error, not a Jacobian error; use an h-sweep.
- **Running 16 ranks on the 16-core laptop** froze the machine for its owner. All Claude jobs together stay within 8 cores; count ranks before every launch.

## Open

A faster guard: treat a Newton divergence as a failure and stop within one step rather than waiting for the hang limit.

## History

- 2026-10-05 — created.
