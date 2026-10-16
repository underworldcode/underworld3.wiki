# Underworld3 working notes

These pages hold what we currently understand about the parts of Underworld3 that are still moving: the methods we are building, what the benchmarks say, which experiments would settle the open questions, and what we tried that did not work. They are rewritten in place as the understanding changes; the **History** list at the foot of each page says what changed and why.

They are not the documentation. `docs/` in the repository says how to use what works, at a version, and goes through review. A finding moves from here to there when it has stopped moving. The argument itself happens in [Discussions](https://github.com/underworldcode/underworld3/discussions); the task list is the [Underworld roadmap](https://github.com/orgs/underworldcode/projects/10) Project. The protocol for all three is in `docs/developer/guides/planning-on-github.md`.

## Topic pages

- [[Viscoelastic Constitutive models]] — the viscoelastic library, FENE-P and its record, the integrator.
- [[Transport histories]] — the semi-Lagrangian flavours and the Eulerian path; which to use where.
- [[Particle-to-field projection]] — reading scattered values back onto a field; the regularisations and their failures.
- [[Solvers and multigrid]] — making the nonlinear solves converge; how they fail.
- [[Viscoelastic stretch at large steps]] — why the upper-convected step stalls Newton at a wall at large steps, what preconditioning cannot fix, the `"linear"` form and per-step switching.
- [[Fault multigrid]] — split-node faults on add-on hierarchies: the hierarchies tried, the split-level one we use, its transfer and frames, FMG behaviour against refinement, and the parallel load and its compromises.
- [[Shear-band length scales]] — micromorphic and Cosserat continua that give a shear band its own width; the coupled-field machinery, what l, β and ξ do, what converges.
- [[Benchmarks]] — the index by family; one page per benchmark type (viscoelastic: steady shear, Waters–King, confined cylinder, cross-slot, creeping confined cylinder; viscoplastic: the Spiegelman notch).

## Campaign pages

- [[Cylinder campaign 2026]] — what we ran on the confined cylinder and what came out; the lessons live on the topic pages.
- [[Spiegelman notch campaign 2026]] — the viscoplastic notch: what we ran from the δ homotopies to the onset ladders and FAS, what converged, what to discount; the solver lessons are on [[Solvers and multigrid]].

## Process

- [[How we plan]] — Project, Discussions, wiki, issues; how a session or a person adds to them.

## Lifecycle

A **campaign page** is a log while the campaign runs and for a while after; it is retired when its results have either been discounted or recorded on topic pages. A **topic page** graduates to `docs/` once its content has stopped moving, and is retired when there is little left to add. Retired pages move under a `Retired` heading here with their last History line, not deleted: the dead ends they record are still worth finding.

## How to edit

Clone `https://github.com/underworldcode/underworld3.wiki.git`, edit the page, add a dated line to its History, commit, push. Write in our voice: what we tried, why, what happened, what we do now. Keep the dead ends; they are the part a polished document deletes and a transcript buries.
- [Tidal faulted shell](Tidal-faulted-shell) — global tidal response of an Enceladus-type shell with tiger-stripe faults (2026-10-15)
