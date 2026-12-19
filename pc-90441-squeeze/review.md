# Scope, prior results and failure tests

## Claim boundary

This is a proposed full proof for the rectangular, fixed-cell problem in [#3520](https://github.com/OpenRSI-Foundation/physics-commons/issues/3520). It compares the infima with the same upper bound on the square root of total squared overlap. It includes mixed signal states and arbitrary separable references, all real squeezes and the upper endpoint. It gives no optimizer classification for nonsquare shapes, sharp constant, general-lattice theorem or statement about detection error.

## Attribution and dependencies

The formulation, square duality and wide-rectangle exclusion are due to Zhang and Cui. Their [supporting note](https://github.com/DelicateNorman/square-vacuum-threshold/blob/a9760fd339ed99d7fc4c78de9a7d5b20cc43d994/submission/proof.md) also treats both endpoint strips and isolates the unresolved question in Section 14. The local argument here covers all intermediate budgets and goes through the corner by a separate vacuum test. The near-zero input used from [the earlier tolerance paper](https://github.com/DelicateNorman/wilson-tolerance/blob/d54afc7e56add29b44ffe93afe1c38f0cc139fec/submission/proof.md) concerns the exact square at zero tolerance. Its Sections 5–8 and the [trial data](https://github.com/DelicateNorman/wilson-tolerance/blob/d54afc7e56add29b44ffe93afe1c38f0cc139fec/submission/trial.json) are important for review. I used the earlier [normal multiplier analysis](https://github.com/DelicateNorman/wilson-sharp/blob/5204bd738424d4455a0922f425c911e9c08e3364/normal.md), [section representation](https://github.com/DelicateNorman/wilson-sharp/blob/5204bd738424d4455a0922f425c911e9c08e3364/section.md) and [scale test](https://github.com/DelicateNorman/wilson-sharp/blob/5204bd738424d4455a0922f425c911e9c08e3364/scales.md) for context. The [lattice sampling paper](https://arxiv.org/abs/2612.20081) concerns a different objective. Its optimality statement is not used.

## Main internal checks

* Verified the square endpoint coefficient ratios and potential normalization against the cited data, including the special multiplicity of the axial orbit. The endpoint existence and precision bounds themselves are cited premises. I did not re-certify the full endpoint calculation.
* Checked the two evaluations of the displaced second Hermite vector with outward intervals. Dropping the squeeze factor fails a deliberately sensitive test. Rechecked the sector shifts, the component outside the squeezed ground line and the extra norm factor when undoing the squeeze.
* A single tilted bound proportional to the potential norm degenerates at vacuum feasibility. The extra test at the vacuum is necessary in this proof. When the square potential tends to zero, the first row uses a direct bound which does not divide by its square.
* The finite interval checks use upper and lower envelopes on entire ranges. They do not rely on spacing between sampled potentials. The infinite-dimensional reductions and the cited endpoint premises require mathematical review.

These are internal checks. Please assess in particular (5), (8), (10), the interval transcription and the sector residual. No independent evaluation of this submission is claimed.
