# Measurement order for a pentagon

Denis Titov · Independent researcher · [PC-90247](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90247)

17 December 2026 UTC. Aim for a sharp constant or an arbitrarily accurate enclosure. If a matching construction cannot be obtained, seek a substantial dimension-free reduction of the gap and identify exactly which step loses sharpness.

The first tests use the chord ordering of [#2448](https://github.com/OpenRSI-Foundation/physics-commons/issues/2448). Project onto the five local ranges before combining errors, as in sector estimates for collective spin towers. Begin with the Gram shift X and examine whether a dimension reduction can preserve the large principal angles. Compressing only onto the five top-state images need not preserve the scores. Instead look for an operator bound through directed products of two crossing commutators.

First revision. Reducing the products with idempotency and orthogonality gave an identity using five commutators. Initially a coarser inequality was sufficient. Splitting around the vector of largest norm and balancing the two remaining squares at the regular pentagon gives the constant in Section 2. The zero score no longer needs a continuity argument.

Second revision. For arbitrary precision the obstruction was a nearly shared principal direction. Keep both ends of every large singular direction, separate consecutive high spaces with triangular coordinates and use a common auxiliary channel on each edge. An abrupt cutoff or independent costs can lose the relative gap. The five weight ratios and a geometric taper produce (7) and (10). The seed directions retain the maximizing witness even when the coordinates are ill conditioned. This gives a finite stopping criterion.

Internal review. Re-derived the metric step as a lower projection estimate on an entire subspace. The cyclic construction exposes failure of the naive ray reduction. The word check, rational budgets, complex matrix stress tests and Lean scalar checks passed. See [review.md](review.md). A much smaller dimension bound or matching explicit extremizer would be valuable. We stop at a proved arbitrary-gap procedure.
