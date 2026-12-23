# Internal check of PC-9973

**Partial result.** This work is parallel in scope to [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933). This is a certified representation by transverse simplices and radial extensions, including PPT boundary points. It does not furnish the requested general construction from structural constraints alone.

## Structural limitation

Let $S$ be the separable body. By Sections 2 and 3, existence of the gradient-quotient data is equivalent to requiring that the entire simplex miss $S$. This implicitly encodes universal nonseparability on the simplex. In $3\times3$, $K=81$, $d=80$ and $h=2K(3+3)+d=1052$. The polynomial $u$ uses $L=9^{1052}$ real coefficients, approximately $10^{1004}$. The corresponding coefficient count in [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933), Section 3, is $3^5+5^5+7^5=20{,}175$. These counts concern auxiliary coefficients. Section 5 avoids the certificate only by unbounded enumeration over $k$, with no single fixed finite parameter domain supplied by that route.

The realignment test in Section 6 is sufficient on a restricted branch. Certified coverage of the general family does not settle the structural question.

## Attempts to break the proof

* Dropping the balance equation gives a false projective zero by setting one factor nonzero and every other variable zero. Keeping only one product term misses the maximally mixed state. Keeping $N^2$ products and balancing the factors fixes both problems.
* The zero at the origin can have multiplicity. Interpolation alone would only put the constructed polynomial in the radical of the ideal. Raising to the quotient dimension is the step that kills its possibly nonzero nilpotent part. A univariate octic with a multiple critical root checks this distinction.
* Moving a singular target towards the center makes both matrices strictly positive. Separability stays excluded for a sufficiently short move since the separable body is compact. Moving back to the first of the two positivity boundaries includes simultaneous singularities. Excluding equality would lose the rank-four example.
* For the concrete example, the first diagonal deviation of the center is nonzero. The script took the other 79 coordinates as a transverse space, used scaled unit directions and minus their sum, and checked all 80 basis rows over the rationals. The realigned trace norm at the center is at least 1.055242 by exact Newton lower bounds. The vertex radius is at most 0.0005. Both strict positivity and the whole-simplex realignment margin hold. This is a small sufficient branch. The size-$9^h$ quotient has not been built for qutrits.

## Prior-art comparison

The card's sources and the proof attached to [#2933](https://github.com/OpenRSI-Foundation/physics-commons/issues/2933) were inspected. The latter covers all ranks using an explicitly lifted product-witness polynomial. The quotient trick is its contribution. The collision polynomial, radial sections and rational-frame coverage in the present proof do not assume that an unknown block-positive operator is supplied. The nearby filtered-Bell question concerns a different property. Searches for analytical PPT-entangled constructions, radial families and separable polytopes located the references in the proof. No identical construction was found in this search. The comparison cannot establish priority against all literature.
