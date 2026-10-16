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

**Status (2026-10-17): design agreed, nothing built yet.** What exists on the branch and what is needed:

- **Fault.** A planar fault in a 3-D mesh is placed and split into coincident node pairs (`BoxInternalPatch`, `split_along_label_3d`, `add_fault`), and the regularised Coulomb law with two in-plane slip components and the clamping from the no-opening reaction (`add_coulomb_fault_bc`) is in place and tested (`tests/test_0848`). The splitter welds the rim of the patch and refuses a patch that reaches the boundary, so a surface-breaking fault needs the rim rule relaxed where the rim lies in the free surface (the trace nodes are then pairs, not welds). The standing 3-D ruling is that a fault reaches daylight blind under a damage region, never split through the surface, and the placement supports it directly (`place_sheet(setback=...)` returns the would-be surface trace as the locator of the damage band). The first build uses this: a blind split fault a few cells below the surface with a weak band above it to the free surface.
- **Rheology.** The Maxwell model (`ViscoElasticPlasticFlowModel`) with the Eulerian stress history, as used on the shell; the elastic limit is the large-Maxwell-time end.
- **Boundary conditions.** Fixed end, harmonic traction on the other end (`add_natural_bc` with time-dependent sympy expressions), traction-free sides (fallback $u_x = u_z = 0$; Underworld3 has no periodic box), free-slip base, free top.
- **Diagnostics.** Per-pair slip from `fault_pair_jumps` (signed, cumulative, per cycle), the fault normal traction, and the surface displacement field accumulated over a cycle for the far field; all collective, as on the shell.
- **Known gaps.** The pointwise fix to the 3-D fault normal traction (the P2-triangle load against P1 masses) lives on `feature/mohr-triaxial` and must be brought over before reaction-fed friction is trusted in 3-D; the fault multigrid ladder is 2-D only, so the solver cost per step is the first thing to measure.

## Results

*Nothing yet.*

## References

- Berne, A., Simons, M., Keane, J. T., Leonard, E. J., Park, R. S. (2024). Jet activity on Enceladus linked to tidally driven strike-slip motion along tiger stripes. *Nature Geoscience* 17, 385–391. doi:10.1038/s41561-024-01418-0
- DiCaprio, C. J., Simons, M., Kenner, S. J., Williams, C. A. (2008). Post-seismic reloading and temporal clustering on a single fault. *Geophysical Journal International* 172, 581–592. doi:10.1111/j.1365-246X.2007.03622.x
