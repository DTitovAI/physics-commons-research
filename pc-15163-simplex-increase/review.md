# Internal review of PC-15163

**Coverage.** The parameter is increasing and ranges over the whole open unit interval. The vertex-link calculation gives the actual covered fraction, with no extension beyond the opposite face. The two established low dimensions are invoked via Marshall, p. 32. For all remaining dimensions the proof treats arbitrary radii, with no assumption of periodic or invariant global packing. This does not determine the densest packing.

**Potential failures tested.**

* A finite Taylor sum at the negative endpoint need not converge as its order tends to infinity. We use finite Taylor remainder signs, including for the derivative. For the other two factors all series used for upper bounds are controlled at 1.
* In an exploratory calculation the derivative tail had an extra power of the right endpoint. The bound in the proof and certificate multiplies the derivative tail starting with degree $K$ by $b^{K-1}$. A crude endpoint estimate was slow for the smallest remaining dimension. The corner estimate includes the bulk and all five choices of exceptional coordinate.
* The high-dimensional estimate uses $m=n+1$ in the denominator and $n$ in the link. The factor $81/80$ handles the exceptional increasing factor in the product. Both rational comparisons in the large-dimension branch are required.
* A local cross-check re-evaluated all accepted intervals with exact, unrounded polynomial values. It also compared the first fifteen coefficients in every row against direct convolution, the first 25 radial coefficients against a finite binomial sum and the tails against separate beta integrals. The floor of the least lower bound times one million was again 1749. The cross-check reuses the same subdivision and coefficient generator, so this is a test of implementation and rounding, not an independent proof. Its code is included as a technical excerpt.

The bundled computation is part of the proof. Expert review is requested for the volume normalization, inequalities and finite certificate. The literature search and the catalogue comparison do not guarantee novelty.
