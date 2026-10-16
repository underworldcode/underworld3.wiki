# A strike-slip fault under cyclic loading: the box toy model

*Work in progress. Louis Moresi with Mark Simons; computation on hyperion, branch `feature/tidal-shell` (to be renamed), scripts in `scripts/sessions/box_fault_cyclic/`. Each section is revised in place as the work moves; the page is meant to read as a draft paper, not a log.*

![set-up](images/box-fault-setup.png)

*Figure 1. (a) A viscoelastic block with a vertical strike-slip fault that breaks the free surface; one end face is fixed, the other carries a harmonic traction; the sides are traction-free (or held at $u_x = u_z = 0$ if the open box proves too soft); the base is free-slip. Further faults are added later. (b) The end load: a normal traction and a horizontal shear traction, both harmonic at the orbital period, with a phase lag between them.*

## Problem statement

Berne et al. (2024) proposed that the tiger-stripe faults of Enceladus accumulate a net strike-slip offset over each tidal cycle because the fault is clamped differently in the two halves of the cycle, and that this could leave a far-field deformation signature. The thin-shell study ([Tidal faulted shell](Tidal-faulted-shell)) showed the mechanism operates on a sphere: the asymmetry in slip follows the phase of the clamping stress relative to the shear, and a Maxwell shell walks by an amount per orbit that falls as the Maxwell time grows. That model carried the full tidal geometry and the thin-sheet approximation, and the mesh resolved each stripe by eight cells.

The box model isolates the mechanism. A finite, vertical strike-slip fault that reaches the surface (blind under a damage zone in the first build, see Implementation) with Coulomb friction sits in a three-dimensional Maxwell block. One end of the block is held fixed; the other is driven by a traction with a normal component $N\sin(\omega t + \phi)$ and a horizontal shear component $S\sin(\omega t)$, the two-component periodic load that the tide applied at the stripes in the shell. The side faces are left unconstrained (traction-free); if that leaves too much of the box open, they are held at $u_x = u_z = 0$ instead, so material may leave through them but not slide along them. There is no history to transport across them. The base is free-slip; the top is a free surface.

The questions, in order:

1. For an elastic block, how does the net slip per cycle depend on the phase lag $\phi$, the ratio $N/S$, the friction $\mu$ and the overburden $T_b$? Is there a net slip at all, or only a difference in rate between the two half cycles?
2. For a Maxwell block, how does the net slip and the far-field displacement depend on the Wallace number $\mathrm{Wa} = T_\mathrm{orbit}/T_M$, the ratio of the forcing period to the relaxation time (a generalised Deborah number; the clustering control parameter of DiCaprio et al. 2008)?
3. With a second fault added (dotted in Figure 1), does the stress shadow of one modify the net slip of the other?

The geometry follows DiCaprio et al. (2008), who used a block with a single strike-slip fault and a viscoelastic rheology to study the clustering of earthquakes under post-seismic reloading, with the Wallace number as the control parameter.

## Implementation

*This section describes the model as built. It is revised, not appended to, when the implementation changes.*

**Status (2026-10-17, evening): the driver runs in parallel with geometric multigrid; smoke-tested, no science runs yet.** Branch `feature/tidal-shell` (pushed), scripts `scripts/sessions/box_fault_cyclic/box_fault_cyclic.py` (driver) and `box_fault_plot.py` (figures).

- **Mesh and fault.** A gmsh box with the fault as a conforming interior patch (`BoxInternalPatch`), graded from the fault cell size (0.05) to the far field (0.15), the patch top two fault cells below the surface; the patch is split into coincident node pairs (`split_fault`). The box carries no multigrid tail of its own, so two plain boxes at twice and four times the far-field size are registered as the coarse tail (`set_custom_fmg`, non-nested, barycentric transfers) and the rotated solve takes the custom-P geometric multigrid velocity block. Measured on 8 ranks, 16k cells: 32 velocity and 10 pressure iterations per linear solve, zero normal leak on the fault. A GAMG velocity block is refused by the driver, and the library now warns whenever it falls back to GAMG: the fallback is a symptom of a mesh without its tail, not a configuration.
- **The alternative, adapt-on-top, and why it is not the default.** The designed pipeline (box with one refinement level, adapt toward the fault column, sheet placed by carving a cavity, split) carries its tail automatically, but the cavity reaches about two cell diameters above the sheet top, so a blind fault needs a setback of at least five fine cells (0.20 refused, 0.25 passed at cell size 0.05), and in parallel the placement's gathered region under-reached the grown cavity on this geometry (serial passes). The defect is marked in `place_surface.py`; the route stays an option.
- **Damage band.** A low-viscosity region (ratio 0.01 by default) one fault cell wide either side of the trace, from the fault top to the free surface. The shear modulus is not reduced there.
- **Rheology.** Maxwell (`ViscoElasticPlasticFlowModel`, ETD integrator, no objective rate), shear modulus 1, viscosity De in periods, so the Wallace number is 1/De. De = 0 gives a viscous block.
- **Boundary conditions.** The x = 0 face fixed; on x = Lx the traction (N sin(ωt + φ), S sin(ωt), 0) through two uniform P1 fields updated each step, so the residual is compiled once. The natural-condition value in Underworld3 pushes into the domain when positive (measured: a positive normal value compressed the box), so the traction vector enters negated; N > 0 is tension and the loaded end moves outward. The y faces are traction-free (option: u_x = u_z = 0; there is no periodic box yet); the base has u_z = 0; the top is free.
- **Fault laws.** Regularised Coulomb from the no-opening reaction with a constant overburden (`add_coulomb_fault_bc(mu, sigma_n="reaction", V0, background=T_b)`), or a viscous or frictionless interface. The 3-D normal traction is recovered pointwise (see the ported fixes).
- **Diagnostics (all collective).** Signed strike slip at every pair each step (`fault_pair_jumps`, all-gathered), accumulated per cycle and in total; the fault normal traction; the surface velocity on a fixed grid integrated to a net displacement per cycle; `cycle_NNNN.npz` per cycle and `records.json` of step scalars. A pure normal load on the x-parallel fault gives no strike slip, as it must.
- **Library fixes brought in from `feature/mohr-triaxial`** (one commit, all tests passing here): the 3-D fault normal traction recovered pointwise (the P2-triangle load against P1 lumped masses read zero at vertices and 4/3 at midpoints), keyed on facet topology so the surface-mesh edge fault is unchanged; the sheet-cavity closure for three shapes that defeated it on adapted meshes; a single `split_fault` keeps the mesh's multigrid tail. Tests in `test_0848` and the new `test_0867`.
- **Cost.** 95 s per step on 8 ranks at 16k cells (134 s for the first step with compilation), so a 32-step cycle is about 50 minutes. Where the time goes is the next thing to measure before production runs; the Schur loop applies the velocity multigrid at every pressure iteration.

## Results

*Nothing yet.*

## References

- Berne, A., Simons, M., Keane, J. T., Leonard, E. J., Park, R. S. (2024). Jet activity on Enceladus linked to tidally driven strike-slip motion along tiger stripes. *Nature Geoscience* 17, 385–391. doi:10.1038/s41561-024-01418-0
- DiCaprio, C. J., Simons, M., Kenner, S. J., Williams, C. A. (2008). Post-seismic reloading and temporal clustering on a single fault. *Geophysical Journal International* 172, 581–592. doi:10.1111/j.1365-246X.2007.03622.x
