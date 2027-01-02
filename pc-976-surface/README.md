# A continuous surface four-momentum, its two flux limits and a small-sphere test

Denis Titov · [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976) · [Written problem](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-000976/instruction.md)

## What is measured

The assignment uses the two light deformations of the surface and the spectrum of a boundary spinor operator. Its final value is **equation (4) in [proof.md](proof.md)**. Two successive metric projections make the same measurement usable even when the reference plane ceases to be isolated or an entire light deformation vanishes. The normal convention uses the mean ingoing focusing term wherever available. An exact boost symmetry leaves no choice of a physical timelike normal at a double zero, where the reference answer is scalar.

There is one rule for all connected oriented cuts with time and outside specified, and [a convention for auxiliary boundary components](union.md). The energy and spatial momentum are in a specified reference, with [local spacetime realizations and their limits](frames.md). For compact spacelike fillings satisfying the initial dominant energy condition the form is positive semidefinite. It vanishes for Minkowski fillings. Its mass agrees with every nonnegative spherical Misner–Sharp value. The two projections preserve both asymptotic four-vectors and the first nonzero orders of the matter and vacuum tests described below.

## Reading guide

1. [Definition, hypotheses and proof](proof.md). The previous signed-index lemma is linked with a fixed revision. The [auxiliary optical calculation](optical/proof.md) supplies its conventions, the normal congruence and the exact sphere computation. Only those inputs and the explicitly cited estimates are used in the final rule.
2. [Both asymptotic fluxes](ends.md). The comparison axes are fixed before evaluating the solution. The norm of the last projection matters for the spatial momentum. [Frame cost](frames.md) gives a sharp lower bound on the larger of two ambient-frame energies.
3. [Dynamical strong fields, flat graph response and selection](geometry.md). A smooth strict-DEC tube on which the earlier rule jumps is a test of the new one. [Actual mass jump](split.md) sharpens the earlier obstruction to a statement about invariant mass.
4. [Small spatial geodesic spheres](local.md). Equation (14) gives the matter current at order three. In vacuum, equation (15) gives the full quadratic curvature matrix at order five for arbitrary central slice second form. The low-plane correction and the projection error are both checked.
5. [A sharp sufficient rigidity test](rigidity.md). On a two-sphere the singular-value threshold is one. With strict dominance somewhere a zero mass is excluded below threshold. A smooth ball shows why the inequality must be strict under the full spherical calibration.
6. [Audit, checks and source comparison](audit.md) · [work log](log.md) · [manifest](SHA256SUMS).

**Scope of the claim.** This is a proposed construction for the stated tests, submitted as a partial result on the broader physical question. The postulates for the updates are explicit. The tests alone allow inequivalent masses even with the same small-sphere terms, as shown by (13). We have no derivation from a finite-region Hamiltonian, general evolution law, or unique physical selection. No globally bounded reference-free ambient realization is asserted. The proof and comparisons are for review.

The [optical subdirectory](optical/README.md) records the preceding stage of this calculation. Its own equation (4), with the original gain ceiling, is the control case. Its discontinuity is proved in the indicated class and superseded for the final measurement. Use the files at the top level for the definitions and scope of this submission.
