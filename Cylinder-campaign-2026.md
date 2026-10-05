# Cylinder campaign, September–October 2026

A confined cylinder (DFG 2D-2 geometry, channel 2.2 × 0.41, cylinder diameter 0.1) at Re 200 and Re 100, β 0.5, Wi 0.5 to 2, three resolutions, every stress history and both reconstructions, Oldroyd-B and FENE-P. Driver and scripts: the `ve_cylinder_demo` campaign (to be moved into a repository; roadmap item). What the campaign taught us is recorded on the topic pages; this page says what we ran and what came out.

## Results that stand

Re 100, Wi 0.5, res 40, settled window t 6 to 8, cd and lift amplitude:

| stress history | cd | cl amp |
|---|---|---|
| Newtonian (DFG reference cd 3.22–3.24, cl 0.99–1.01) | 3.14 | 1.01 |
| FENE-P, forward, global projection | 3.25 | 0.07 |
| Oldroyd-B, forward, global projection | 3.68 | 0.001 |
| SUPG momentum, forward global stress | 3.50 | 0.07 |
| Oldroyd-B, forward, cell fit | 4.22 | 0.24 (growing) |
| Eulerian stress (SUPG + DEVSS) | 4.33 | 0.52 |

The global projection suppresses the shedding; the cell fit and the Eulerian stress keep it. Which is right is the open question ([[Particle-to-field projection]], [[Transport histories]]).

Re 200: lift collapses with resolution in every scheme (Eulerian 3.7, 2.9, 0.7 at res 20, 40, 80; forward 1.7, 0.3). The forward family converges on itself at res 40.

FENE-P at res 20: Wi 0.5 cd 3.44, cl 0.29; Wi 1 cd 3.23, cl 0.25; Wi 2 unresolved (ran to t 7.1 then blew up). Oldroyd-B Wi 2 fails at every resolution.

Free-slip cylinder: steady, no shedding, one birefringent strand.

## Results to discount

Runs between 2026-10-04 16:30 and 2026-10-05 23:08 with a global-projection stress carry the first deficit fill's bias (nodal_forward_global3, r40_fwd_Wi1, r40_fwd_Wi2, r20_fwd_Wi2). FENE-P runs before 2026-10-05 13:00 used the log-c record and hung.

## Lessons recorded elsewhere

The FENE-P record ([[Constitutive models]]); the deficit fill and the limiter ([[Particle-to-field projection]]); St follows the velocity history, and lift collapses with resolution ([[Transport histories]]); the stall that looked like a hang ([[Solvers and multigrid]]); the benchmarks and the next target ([[Benchmarks]]).

## Next

The res-80 pair at Re 100 Wi 0.5 (Eulerian stress against forward global). Wi 2 at res 40. Then the creeping confined-cylinder benchmark.

## History

- 2026-10-05 — created at the end of the overnight queue and the FENE-P fix.
