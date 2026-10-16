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

**Status (2026-10-17, evening): driver written and in smoke testing; library fixes ported; nothing run to results yet.** Branch `feature/tidal-shell`, scripts `scripts/sessions/box_fault_cyclic/box_fault_cyclic.py` (driver) and `box_fault_plot.py` (figures).

- **Mesh and fault.** The default route is a gmsh box with the fault as a conforming interior patch (`BoxInternalPatch`), graded from the fault cell size (0.05) to the far field (0.15), with the patch top set back two fault cells below the surface. The alternative route, a uniform box with the sheet placed by carving a cavity (`add_conforming_sheet(setback=...)`), needs a setback of three to four cells because any dropped cell touching the top face is refused; that is too thick a lid for a fault half a box deep, so it is kept only as an option. Either way the patch is split into coincident node pairs (`split_fault`). The standing 3-D ruling applies: the fault reaches daylight blind, under a damage region, and is never split through the surface.
- **Damage band.** A low-viscosity region (ratio 0.01 by default) one fault cell wide either side of the trace, from the fault top to the free surface, located by the fault's would-be surface trace. The shear modulus is not reduced there.
- **Rheology.** Maxwell (`ViscoElasticPlasticFlowModel`, ETD integrator, no objective rate), shear modulus 1, viscosity De in periods, so the Wallace number is 1/De. De = 0 gives a viscous block.
- **Boundary conditions.** The x = 0 face fixed; on x = Lx the traction (N sin(ωt + φ), S sin(ωt), 0) through two uniform P1 fields that are updated each step, so the residual is compiled once; the y faces traction-free (option: u_x = u_z = 0; Underworld3 has no periodic box); the base u_z = 0; the top free.
- **Fault laws.** Regularised Coulomb from the no-opening reaction with a constant overburden (`add_coulomb_fault_bc(mu, sigma_n="reaction", V0, background=T_b)`), or a viscous or frictionless interface.
- **Diagnostics (all collective).** Signed strike slip at every pair each step (`fault_pair_jumps`, all-gathered), accumulated per cycle and in total; the fault normal traction; the surface velocity on a fixed grid integrated to a net displacement per cycle; a per-cycle `cycle_NNNN.npz` and a `records.json` of step scalars.
- **Library fixes brought in from `feature/mohr-triaxial`** (one commit): the 3-D fault normal traction recovered pointwise (the P2-triangle load against P1 lumped masses read zero at vertices and 4/3 at midpoints), with the branch keyed on facet topology so the surface-mesh edge fault is unchanged; the sheet-cavity closure for the three shapes that defeated it on adapted meshes; a single `split_fault` now keeps the mesh's multigrid tail. Tests in `test_0848` and the new `test_0867`.
- **Open on the solver side.** No fault multigrid ladder in 3-D yet (GAMG); the serial 3D solves are slow (the Mohr sweep measured 6 to 12 minutes per solve on 21k cells), so production runs go to hyperion in parallel; the natural-traction sign convention is being confirmed by a pure normal load (a positive normal traction on the loaded face must pull it outward).

## Results

*Nothing yet.*

## References

- Berne, A., Simons, M., Keane, J. T., Leonard, E. J., Park, R. S. (2024). Jet activity on Enceladus linked to tidally driven strike-slip motion along tiger stripes. *Nature Geoscience* 17, 385–391. doi:10.1038/s41561-024-01418-0
- DiCaprio, C. J., Simons, M., Kenner, S. J., Williams, C. A. (2008). Post-seismic reloading and temporal clustering on a single fault. *Geophysical Journal International* 172, 581–592. doi:10.1111/j.1365-246X.2007.03622.x
