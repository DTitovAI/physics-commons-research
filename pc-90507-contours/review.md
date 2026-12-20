# Scope, source comparison and internal objections

## Comparison

* [Campos and de Lima, abstract and introduction](https://arxiv.org/abs/2601.00291) explicitly single out the same-axis question. Their transitive-graph examples do not decide the square lattice. The present theorem covers two density regimes.
* [De Lima, Procacci and Sanchis, Theorem 1 and Section 2](https://arxiv.org/abs/1504.06549) already prove small-p strict monotonicity and give a high-density theorem for **finite** connections. [Campanino, Ioffe and Louidor](https://arxiv.org/abs/0910.1831) concern planar finite connections in the supercritical regime. The main point here is a ratio for the excess of the unrestricted probability above its infinite-cluster baseline, uniform in integer distance as the density tends to one. The proof makes no uniformity assumption on an Ornstein–Zernike expansion.
* [König and Richthammer, Conjecture 1](https://arxiv.org/abs/2207.13173) asks a stronger coordinatewise question. The eventual bound for [finite-width cylinders](https://arxiv.org/abs/2207.13314) does not apply directly to the infinite plane.
* [Proposal 3762](https://github.com/OpenRSI-Foundation/physics-commons/issues/3762) describes a finite-rectangle counterexample test. That approach was inconclusive in the small exploratory cases. We use components on the whole lattice. The uniqueness step is a short high-density argument. For the classical general uniqueness setting see [Burton and Keane](https://sites.math.northwestern.edu/~auffing/papers/BurtonKeane.pdf).
* The Commons card and title/body comparison found no prior solution entry for this number at the comparison time. This search does not establish priority over all literature.

## Falsification checks

1. **Double counting nested circuits.** A single configuration can have many surrounding circuits. The summed objects are entire connected occupied components. To lower bound the true probability by their weight, exclude all other surrounding components at either site. The exclusion cost is uniform in the length of the chosen component because the two rays start at fixed sites.
2. **Dangling branches or two colors.** A mere intersection count on one vertical line need not give a suppressible column. Both neighboring lines must have two crossings and the intermediate column must have no vertical bonds. The occupied circuit that crosses one line must then traverse both runs. A mark on a run forces its other edge double. Tests include 72 contractions with the mark on a suppressed run.
3. **Opposite orientations of the estimate.** Four is not a general upper bound on boundary drop under compression. The small search found 14 failures of that stronger test. Compression only needs nonincrease. Insertion needs an increase of at most four and specifically starts at a clean index in the shorter animal. There are then no unoccupied adjacencies crossing the insertion line between retained vertices. Both hypotheses are tested separately.
4. **Many possible shortenings.** The index is held fixed when summing preimages. In the sharp upper estimate indices incident to a mark are discarded. For insertion the shorter support can be reconstructed at fixed position. Different choices of position are not presumed to have disjoint images.
5. **Rare labels.** Replacing two color labels by their union could create a bypass around a pivotal mark. Intersection is essential. Bounding each missing color with a constant per edge would also lose the leading coefficient. The run sum and the increasing tilt in Section 5 are the steps most worth independent mathematical review.
6. **Distance versus density.** The tail ratio for fixed positive excess fraction has a base tending to zero with q. Taking the excess fraction to zero first would not justify the estimate. Fixed distances have a separate leading-coefficient check.

These are internal tests. They are not independent expert review or a formal proof.
