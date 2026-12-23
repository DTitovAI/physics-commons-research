# Internal check of PC-9973

The claim is surjectivity in all stated finite dimensions, including rank-deficient states, with explicit finite algebraic input constraints. There is no efficiency or uniqueness claim. This is a self-review. The problem asks for expert review.

## Main objection to test

A hidden call to decide whether the output is separable, a universal product-witness inequality, or a table of eliminated tests on the state entries would miss the point. Here the coefficients of a quartic incidence problem refer to an entire transverse frame, before the weights and radial distance are chosen. A single frame supplies an open set of rays and all far endpoints on those rays. The algebraic lift certifies absence of collisions with the primal mixture map. It carries information about separability of a region, which is exactly what the soundness proof must supply. Whether the construction meets the intended structural standard is an important question for review.

The second construction lets one generate rational frames up front by comparison with finite lists of explicitly separable points. These frames are sufficient even for targets with irrational directions. The coordinates of the target ray in a basis of rational frame vectors can be irrational. Only the first construction is asserted to have a uniform finite size.

## Attempts to break the proof

* Dropping the balance equation gives a false projective zero by setting one factor nonzero and every other variable zero. Keeping only one product term misses the maximally mixed state. Keeping $N^2$ products and balancing the factors fixes both problems.
* The zero at the origin can have multiplicity. Interpolation alone would only put the constructed polynomial in the radical of the ideal. Raising to the quotient dimension is the step that kills its possibly nonzero nilpotent part. A univariate octic with a multiple critical root checks this distinction.
* Moving a singular target towards the center makes both matrices strictly positive. Separability stays excluded for a sufficiently short move since the separable body is compact. Moving back to the first of the two positivity boundaries includes simultaneous singularities. Excluding equality would lose the rank-four example.
* For the concrete example, the first diagonal deviation of the center is nonzero. The script took the other 79 coordinates as a transverse space, used scaled unit directions and minus their sum, and checked all 80 basis rows over the rationals. The realigned trace norm at the center is at least 1.055242 by exact Newton lower bounds. The vertex radius is at most 0.0005. Both strict positivity and the whole-simplex realignment margin hold. This is a small sufficient branch. The size-$9^h$ quotient has not been built for qutrits.

## Prior-art comparison

The card's sources and the proof attached to [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933) were inspected. The latter covers all ranks using an explicitly lifted product-witness polynomial. The quotient trick is its contribution. The collision polynomial, radial sections and rational-frame coverage in the present proof do not assume that an unknown block-positive operator is supplied. The nearby filtered-Bell question concerns a different property. Searches for analytical PPT-entangled constructions, radial families and separable polytopes located the references in the proof. No identical construction was found in this search. The comparison cannot establish priority against all literature.
