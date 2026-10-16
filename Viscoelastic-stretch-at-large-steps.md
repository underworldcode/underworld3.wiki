# Viscoelastic stretch at large steps

What happens to an upper-convected viscoelastic step when the timestep is large at a wall, what we measured, what we tried, and what we now recommend. Topic page for the confined-cylinder work of October 2026 ([[Cylinder campaign 2026]]); the models themselves are on [[Viscoelastic Constitutive models]], the solver background on [[Solvers and multigrid]]. Usage: `docs/developer/subsystems/stress-transport.md`, section "The momentum's share of the stretch at a large step".

Our criterion throughout: **a large step may cost accuracy, never stability or Newton convergence.**

## The problem

The deformation step stretches the stored conformation with the velocity gradient $`\mathbf{L} = \nabla\mathbf{u}`$ of the step being solved for, $`\mathbf{F} = \mathbf{I} + \Delta t\,\mathbf{L}`$:

```math
\mathbf{c} = a\,\mathbf{F}\mathbf{c}^*\mathbf{F}^T + \text{(relaxation target)}, \qquad
\boldsymbol{\sigma}^* + \Delta t\,S(\boldsymbol{\sigma}^*) = \mathbf{F}\boldsymbol{\sigma}^*\mathbf{F}^T + G\,\Delta t^2\,\mathbf{L}\mathbf{L}^T ,
```

with $`S(\boldsymbol{\sigma}) = \mathbf{L}\boldsymbol{\sigma} + \boldsymbol{\sigma}\mathbf{L}^T + \Delta t\,(\mathbf{L}\boldsymbol{\sigma}\mathbf{L}^T + G\,\mathbf{L}\mathbf{L}^T)`$ the source the momentum flux carries. It is positive-definite for any step, which is why we use it. But because it is taken with the *new* $`\mathbf{L}`$, its tangent puts the stored stress $`\boldsymbol{\sigma}^*`$ into the velocity block of the momentum Jacobian, with weight $`\Delta t\,|\boldsymbol{\sigma}^*|/\eta`$, and the terms $`\Delta t^2\,\mathbf{L}\boldsymbol{\sigma}^*\mathbf{L}^T`$ make the momentum equation quadratic in the velocity.

The case: the confined cylinder (channel 2.2 × 0.41, radius 0.05), Re 100, Wi 0.5, β 0.5, Eulerian SUPG for velocity and stress, ETD-1, upper-convected deformation step, DEVSS, resolution 40 with wall cells one eighth of the far field (two refinements, geometric full multigrid on the velocity, GMRES × 4 + SOR smoothing). At $`\Delta t = 1/60`$ the cylinder-cell Courant number is 8. The implicit form stalls at $`t = 0.85`$ (step 52): Newton creeps, the inner velocity solves hit their 200-iteration cap, and the run hangs. At $`\Delta t = 1/120`$ it stalls later, at $`t = 2.75`$.

## What the Jacobian shows

We dumped the assembled Jacobian at chosen Newton iterates (driver flag `-uw_dump_newton`) and computed the spectrum of the velocity block offline (symmetric part $`\tfrac12(\mathbf{A} + \mathbf{A}^T)`$, by Lanczos):

| dump | lowest eigenvalues of the symmetric part | largest | negative diagonal entries | $`\lVert\mathbf{A} - \mathbf{A}^T\rVert/\lVert\mathbf{A}\rVert`$ |
|---|---|---|---|---|
| step 41, iterate 1 (easy) | −0.011, −0.007, −0.006 | 1.02 | 0 | 0.12 |
| step 45, iterate 1 | −0.011, −0.008, −0.006 | 1.05 | 0 | 0.12 |
| step 50, iterate 1 (the hard step) | −0.016, −0.011, −0.011 | 1.25 | 0 | 0.12 |
| step 50, iterate 5 | −0.044, −0.028, −0.011 | 1.10 | 3 | 0.12 |
| step 50, iterate 10 | −0.100, −0.048, −0.020 | 1.07 | 4 | 0.12 |

- The symmetric part is mildly indefinite even at easy steps, and the solver copes.
- In the hard step it becomes steadily more indefinite *over the Newton iterates*, and the diagonal goes negative.
- The most negative mode lies 95 to 100 % in the first cell layer at the wall ($`r/R < 1.1`$).
- The non-symmetry stays at 12 % throughout: it is not what changes.

The diagonal margin (min over mean of the velocity diagonal) was 0.33 on healthy steps, 0.32 on the last converged step before a failure, and 0.04 at the first iterate of the failing step. **The breakdown develops within one step**: a check between steps gives no warning.

## What we tried

| approach | what it does | result |
|---|---|---|
| implicit (default) | whole stretch with the new $`\mathbf{L}`$ | accurate; stalls at $`t = 0.85`$ ($`\Delta t = 1/60`$), $`t = 2.75`$ ($`1/120`$) |
| `"tangent"` | each $`\mathbf{L}\mathbf{A}\mathbf{L}^T`$ by its tangent about the last step's $`\mathbf{L}^n`$ | matches implicit to $`10^{-3}`$ while it runs; stalls where implicit does |
| `"linear"` | drops the $`O(\Delta t^2 L^2)`$ terms from the momentum; the stored stress keeps them | **converges at every step**, Crank-Nicolson or backward Euler, $`\Delta t = 1/60`$ and $`1/30`$, to $`t = 3`$ |
| `preconditioner_flux = "model"` | velocity block of the preconditioning matrix without the stretch terms (SPD) | Newton unchanged; inner iterations 22 against 7 at an easy step: at the wall the stretch is most of the operator (the viscous block's largest eigenvalue is a twelfth of the Jacobian's) |
| `strategy = "bulletproof"` | GMRES × 8 + ASM smoothing on the velocity levels | cheaper inner solves on easy steps (4 to 6 iterations); stalls at the same step |
| lagged stretch (`"split"`) | stretch with the last step's $`\mathbf{L}^n`$ so the momentum tangent holds no $`\boldsymbol{\sigma}^*`$ | **blows up in one or two steps**, in all three forms tried — see below |
| per-step switching | implicit while it converges; a failed step restored and retaken with `"linear"` | **every step converges**; see below |

## The switching policy

The stretch form can change between steps (`constitutive_model.stretch_in_momentum = ...`): every form stores the same thing, the full deformation step with the converged velocity, so a switch carries no state and costs only a kernel rebuild (cached). Each solve records its form in `solve_report.config["tangent"]`.

The policy (campaign driver flag `-uw_switch 1`):

1. Run implicit. Save the state before each implicit step (`save_state`). Bound each attempt with `solver.guard(wall_per_step=150)` and a Newton cap (6).
2. If Newton fails or the deadline fires, restore (`load_state`) and retake the step with `"linear"`.
3. After 10 linear steps, try implicit again; each failed trial doubles the wait (to 80).

On the cylinder from the step-40 restart at $`\Delta t = 1/60`$: implicit for steps 41 to 48; step 49 failed and was retaken; trials at steps 60, 81 and 122 were each stopped by the deadline within minutes. Every step converged through $`t = 2.70`$ (the run was then stopped by the campaign's hang guard during a step slowed 20-fold by a machine at load 150; that step was converging). Without the deadline the first trial ground for an hour inside a single Newton iteration: an iteration cap cannot stop that.

![Drag coefficient against time for the stretch forms](images/ve-stretch-forms-drag.png)

*Drag on the cylinder. A cross marks where a run stopped because Newton stalled. The switching run starts from the implicit run's step-40 state.*

## What a large step costs

Over $`t = 0.6`$ to $`0.84`$, while every run was still going (mean drag coefficient):

| run | $`C_D`$ | |
|---|---|---|
| implicit, $`\Delta t = 1/120`$ (reference) | 4.76 | |
| implicit, $`\Delta t = 1/60`$ | 5.27 | the step: +11 % |
| `"linear"`, Crank-Nicolson, $`1/60`$ | 5.01 | the form: −5 % against implicit at the same step |
| `"linear"`, backward Euler, $`1/60`$ | 5.74 | the time scheme: +9 % against implicit at the same step |
| `"linear"`, backward Euler, $`1/30`$ | 5.42 | |

Most of the accuracy a large step loses is the step itself, then backward Euler; the `"linear"` form costs least. The error is not monotone in $`\Delta t`$ (backward Euler at $`1/30`$ is closer than at $`1/60`$), and the drag still alternates in sign on about half the steps with backward Euler, so part of the ringing is not the time scheme. The two forms agree to first order in $`\Delta t\,|\mathbf{L}|`$: in the geodynamic regime, $`\Delta t\,|\mathbf{L}| \ll 1`$, they are interchangeable.

## What we claim, and what we do not

- We claim: at a wall with $`\Delta t\,|\boldsymbol{\sigma}^*|/\eta \sim 1`$ the implicit stretch makes the velocity block indefinite and Newton stalls, whatever the preconditioner; `"linear"` converges there at every step we tried, at Courant 8 and 16; switching keeps the implicit form wherever it converges and bounds the cost of finding out where it does not.
- We do not claim: that `"linear"` is accurate at these steps (it is not, and neither is the implicit form at $`\Delta t = 1/60`$); that the switching thresholds are tuned; that the policy is in the library (it is in the campaign driver).

## What did not work

- **Preconditioning.** The breakdown is in the Newton problem, not the linear solver. A positive-definite preconditioning matrix without the stretch is a poor approximation of an operator that is mostly stretch; a stronger smoother (GMRES + ASM) stalls at the same step. We also briefly believed the velocity block ran on GAMG with Chebyshev/Jacobi smoothing and that GMRES + SOR would fix it — it was already on geometric multigrid with GMRES + SOR; a run printing the resolved preconditioner settled it. Check what a run resolved to, not what the defaults table says.
- **The lagged stretch ("split").** Taking the stretch with $`\mathbf{L}^n`$ removes $`\boldsymbol{\sigma}^*`$ from the tangent exactly, but at the wall $`\Delta t\,|\mathbf{L}|`$ is 4 to 8: the lag error is several times the stress itself, entering the momentum as a fixed force. Three variants, all from the step-40 restart at $`\Delta t = 1/60`$:
  - stretching the whole conformation $`\mathbf{c}^*`$ with $`\mathbf{L}^n`$ also lags the elastic loading, leaving about 85 % of the viscous response explicit: drag −108 at step 42;
  - stretching only $`\boldsymbol{\sigma}^*`$ (loading implicit): drag $`5\times10^5`$ at step 42;
  - the same without the quadratic term: drag −111 at step 42.

  Sub-steps do not help: the error is in which $`\mathbf{L}`$ is used, not in the step length. The option lived in commit `75a374b9` on `feature/ve-stretch-split` and was removed in `11256696`.
- **A between-step warning.** The diagonal margin of the converged Jacobian did not move before the failure (0.32); a proactive switch on it never fired. The policy is reactive.

## The code

Branch `feature/ve-stretch-split` (not yet a PR):

- `ViscoElasticPlasticFlowModel(stretch_in_momentum="implicit" | "linear" | "tangent")`, settable between steps; the form each solve ran is in its solve report.
- `solver.preconditioner_flux = "jacobian" | "model"` on the saddle-point solvers, with `preconditioner_flux` on the constitutive models (the flux itself by default; without the objective-rate terms for the viscoelastic model).
- Tests: `tests/test_1075_preconditioner_flux.py`, `tests/test_1076_stretch_in_momentum_switch.py`.

Campaign driver (`uw3-campaigns/ve_cylinder_demo/ve_cylinder.py`): `-uw_stretch`, `-uw_switch` (with `-uw_switch_margin`, `-uw_switch_retry`, `-uw_switch_wall`), `-uw_pc_flux`, `-uw_strategy`, `-uw_dump_newton step:its` (Jacobian, velocity rows and dof coordinates at chosen Newton iterates); the figure is `plot_stretch_forms.py`.

## Open

- Move the switching policy into the library as an opt-in fallback beside snap-back.
- Find the remaining drag ringing under backward Euler.
- Noticed on the way: the Stokes warm-start pre-solve sets the absolute tolerance from the residual at a zero vector, before the initial guess is copied in.

## History

- 2026-10-16 — created: the Jacobian spectrum, preconditioning and smoothers, the lagged-stretch dead end, `"linear"` at Courant 8 and 16, the switching policy and the accuracy accounting.
