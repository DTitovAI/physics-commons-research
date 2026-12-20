# What the certificate checks

[Question #3677](https://github.com/OpenRSI-Foundation/physics-commons/issues/3677) · [Zhang and Cui, paper](https://github.com/DelicateNorman/two-wave-transparency/blob/5b9487ab6bf7a308acdb68a10a40ac40dea019bd/proof.pdf) · [Two moment equations](https://github.com/DelicateNorman/two-wave-transparency/blob/5b9487ab6bf7a308acdb68a10a40ac40dea019bd/moments.tex) · [Signed mass comparison](https://github.com/DelicateNorman/two-wave-transparency/blob/5b9487ab6bf7a308acdb68a10a40ac40dea019bd/gap.tex).

The proposal supplies the previous bound 3.000001 and existence at sufficiently high index. I adopt its exact integral criterion and use its axial and tilted identities and final signed-mass method. The contribution is a uniform deficit comparison from convexity in height coordinates, quantitative control of the tilted coefficients, and exclusion through 3.1. The results for radial incident data by [Cakoni and Levitin](https://arxiv.org/abs/2611.25999v1) and other non-scattering geometries by [Chesnel et al.](https://arxiv.org/abs/2406.17527v1) are not needed as lemmas.

## Internal checks

- A positive lower bound on the tilted coefficient B fails at small heights. The proof uses an integrated shortfall instead. A discontinuously truncated slab could invalidate the monotone multiplier argument. For the convex body, the inverse radius is concave in height and the comparison is made strictly below the axial height. No edge differentiability in the squared-radius coordinate is needed.
- The axial negative part need not decrease at the very center. The factor 1.005 is charged explicitly. The second tilt coefficient is bounded above, without assuming it is nonnegative.
- The supplied program uses rational Taylor bounds, not point sampling of possible shapes. The proof uses the elementary enclosure of pi indicated there. There is no official checker for this expert question. The proposer's optional box filter excludes individual enclosures, while this argument integrates over all admissible profiles.
- The result concerns the infimum from below and is consistent with a sequence approaching 3.1 from above. Independent mathematical review is requested.
