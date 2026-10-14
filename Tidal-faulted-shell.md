# Global tidal response of a faulted thin shell

An Enceladus-type ice shell over an ocean, flexed by the eccentricity tide, with tiger-stripe faults: what the faults do to the shell's global response. Branch `feature/tidal-shell` (from `feature/fault-split-multigrid`, which holds the thin sheet, faults on the sphere and the fault hierarchy); driver `scripts/sessions/tidal_shell/tidal_shell.py`; runs under `~/+Simulations/tidal_shell/` on hyperion. Started 2026-10-15.

## The model

A thin viscoelastic sheet on `SphericalManifold` (R = 1), plane-stress membrane closure, no basal drag (the ocean carries no shear). The tide prescribes the shell's **radial** motion, $`w = \partial_t[h_2 V/g]`$; the sheet solves the tangential velocity. The radial velocity enters as the datum of the sheet's tangency constraint (`ThinSheet.normal_velocity`): the rotated per-node constraint $`\mathbf u\cdot\hat{\mathbf r} = w`$, which the rotated free-slip machinery already carried for walls, and the in-plane strain rate picks up the curvature term $`(w/R)\mathbf P`$ through the nodal normal field. Eccentricity tide of degree 2 (synchronous rotation, sub-planet point on +x, spin axis +z): $`W = A[-\tfrac32 P_{20}\cos nt + \tfrac34(3(x^2-y^2)\cos nt + 8xy\sin nt)]`$, period 1, amplitude $`A = 0.01`$, shear modulus 1, Maxwell time $`De`$ in periods. Implicit SUPG histories on the grid; the Maxwell element with the ETD integrator; no objective rate (the shell rotates negligibly in a step).

**Closed forms** (unit sphere, uniform membrane, no drag), the tests of `tests/test_1092`: breathing $`w = W`$ gives no tangential flow and the sheet stress $`6\eta W\mathbf P`$; a degree-$`l`$ radial pattern $`W Y_l`$ gives the tangential velocity $`\frac{3W}{2l(l+1)-1}\nabla_s Y_l`$ (from $`\nabla_s\cdot\boldsymbol\sigma = 0`$ with $`\nabla_s\cdot\mathrm{Hess}_s Y = \nabla_s\Delta_s Y + \nabla_s Y`$), $`3/11`$ at $`l = 2`$: exact to 7.2, 3.4, 2.5 % at $`h`$ = 0.3, 0.2, 0.15 (the curvature term is first order on flat facets), independent of the viscosity and of the thickness.

![viscous maps](images/tidal-shell-viscous-maps.png)
*The viscous sheet a quarter period in: the prescribed radial velocity, the tangential speed (zero at the sub- and anti-planet points and at the 90-degree points), and the largest in-plane principal stress, in phase with the rate.*

## The unfaulted response against the Maxwell time

![sweep](images/tidal-shell-sweep.png)

| Maxwell time / period | stress amplitude on the forcing pattern | phase of the stress behind the radial displacement |
|---|---|---|
| viscous (η = 1) | 0.139 | −90° (in phase with the rate) |
| 0.3 | 0.020 | −43° |
| 1 | 0.023 | −27° |
| 3 | 0.023 | −22° |

The **velocity response is rheology-independent**: the rms tangential speed curves of all four runs coincide, as the 3/11 relation requires of any single-modulus isotropic membrane. The rheology sets only the stress: its amplitude saturates at the elastic value (about twice the radial amplitude in units of the modulus) once the Maxwell time exceeds a third of a period, and the viscous sheet carries six times more because its stress scales with the rate. The measured phase lags exceed Maxwell's (28°, 9°, 3°): the stress is still in its start-up transient at three periods, and the first-order exponential integrator biases the relaxation when the step (1/32 period) is not small against the Maxwell time; a run at 128 steps per period over six periods is the check (in progress).

## Four tiger stripes

Four parallel frictionless split-node faults near the south pole (length 0.52 rad, spacing 0.14 rad: Enceladus's 130 km and 35 km on R = 252 km), `sphere.add_fault` with great-circle polylines, `add_fault_bc(0, name)`; cells 0.08. The faults' pair nodes take their tangency through the pair block, so the tidal datum rides the pair's mean-normal row (without it the fault nodes stood still while the shell breathed and manufactured stress along the trace).

![viscous faulted](images/tidal-shell-faults-viscous.png)
*Viscous sheet: faulted against unfaulted over two periods, and the slip on each stripe.*

![Maxwell faulted](images/tidal-shell-faults-maxwell.png)
*Maxwell sheet (Maxwell time one period): the same, with the elastic memory smoothing the slip cycle.*

| four stripes against the unfaulted shell, last period | viscous | Maxwell, De = 1 |
|---|---|---|
| rms tangential speed | +1.1 % | +1.7 % |
| peak speed at the slipping phases | +2.3 % | +3.3 % |
| rms in-plane stress invariant | −2.3 % | −2.6 % |
| slip amplitude on the stripes | 0.035 to 0.070 | 0.05 to 0.08 |

The faults act at one phase of the cycle: the stripes slip when the cos pattern (the $`P_{20}`$ term and the east–west difference) is at its extreme and lock at the quarter phases, where the sin pattern has no shear across east–west stripes at the pole. At the slipping phases the whole shell moves faster and carries less stress; at the locked phases the faulted and unfaulted shells coincide. With the elastic memory the stripes never lock (slip minimum 0.01 to 0.02) and the global velocity gain at the slipping phase is larger. The slips are the order of the tidal tangential speed, as frictionless faults must give.

![polar locked](images/tidal-shell-polar-locked.png)
*South polar view (azimuthal projection to 0.9 rad) at a locked phase: tip concentrations about four times the regional stress, a weak shadow between the stripes.*

![polar slipping](images/tidal-shell-polar-slipping.png)
*At the slipping phase: the stripes cut a stress shadow over the whole block between them, and the block's tangential speed drops as the faults decouple it from the shell.*

## What the solver needed

- **A cold start whose only forcing is the datum.** The rotated nonlinear loop had a zero residual at $`u = 0`$ before the lift of a prescribed datum and returned converged in zero iterations; the convergence test now waits for the lift.
- **The rotation gauge in the residual norm.** On a drag-free sphere the three rigid rotations are a genuine null space; the viscoelastic history's discrete divergence leaves a component along them that the inner solve removes from the solution but the outer loop still counted (floored at a relative residual of $`10^{-4}`$ with every linear solve converged). The residual is now measured in the rotation-gauge quotient space, as it was for the pressure gauge; one iteration per step after it.
- **The Jaumann rate on a drag-free sphere** still fails in the linear solve (its tangent surrogate breaks the exact rotation null space): an open item; the tide does not need it.
- **Parallel safety.** The maps were first drawn from a rank-local evaluation of the whole grid (garbage outside rank 0's cells); the stress expression's velocity gradients cannot cross ranks in the collective evaluator (PETSc error 75 on the faulted sphere), so the stress is evaluated rank-locally at the sheet's own P1 nodes into six scalar variables and those are evaluated collectively. Ruling in force: build parallel-safe infrastructure and use it, in drivers as much as in the library.

## Open

- The phase lag against the Maxwell prediction (fine-step runs).
- Coulomb friction on the stripes, with the tidal normal stress modulating slip; opening.
- The stripes' effect on the shell's effective $`l_2`$ (the tangential Love number) as a single global number; longer stripes and other orientations.
- Regression tests for the pair datum and the rotation-gauge residual beyond `test_1092`.
