# Scope, sources and tests

## Question and comparison

[Fang and Hou, §5.4](https://arxiv.org/abs/2612.01046) ask about finite oscillator energy and Schwartz regularity after giving an unrestricted $L^2$ construction for finite quadrature families. The passage to the limit in the observed laws alone does not control the oscillator form. The present proof uses finite sums of Schwartz functions for each requested multiplicity. There is no limiting regularity claim or required reflection relation.

[Carmeli et al.](https://arxiv.org/abs/1411.6874) give, in particular, the triple reduction. [Andreys and Jaming](https://arxiv.org/abs/1501.03905) give the Zak separation mechanism at rational cotangents. [Jaming](https://arxiv.org/abs/1009.3418) treats uniqueness under restrictions including finite Hermite expansions. A Schwartz state can have infinitely many nonzero Hermite coefficients.

[Proposal 3367](https://github.com/OpenRSI-Foundation/physics-commons/issues/3367) and [its note by Zhang and Cui](https://github.com/DelicateNorman/finite-energy-homodyne/blob/4a91e1fd6598535bb9f6602fe3bd450eb78c1d59/proof.md) give the lattice budget, regular grids and the specific test with fourth slope $\pi$. I reuse the modular readings, the smooth inverse Zak construction and the projective reduction. The extra direction enters as the generator of the shifts used for separation. There it gives a common multiplier modulus. Unique signed-digit expansions give orthogonal coefficient rows at arbitrarily large finite multiplicity. The additional obstruction concerns **all seeds in an open patch** for a fixed finite pair of Weyl sums.

This covers every four-direction set and some larger ones. The five-slope example in [energy.md](energy.md) is outside this construction. There is no assertion of optimal energy, finite photon cutoff, universal failure of the five-direction problem or a resolution for arbitrary finite sets. The searches on finite-energy homodyne partners and four fractional Fourier intensities, and the checked issue texts and listings, did not identify a matching result. This comparison cannot certify novelty.

## Internal checks

* A displacement parallel to an old direction would produce zero modular separation. Distinctness and the explicit minimum determinant rule it out. In the opposite extreme the largest displacement difference is at most half a turn, so wraparound cannot shrink the spacing. A modular arc is used to separate the true spectral supports, not as a substitute observable.
* Disjoint support is used only on the lattice readings. On the other line a **single** translated packet would contribute a complex exponential, which fails the modulus check. Symmetric sidebands give a real cosine. The energy identity uses disjoint derivative supports in a common rotated frame.
* Balanced ternary prevents collisions already at the coefficient level. Radix two fails that test. The independent correlation calculation in [check.py](check.py) compares every lag of the Laurent polynomials using integer coordinates for the real and imaginary parts with and without a factor of $\sqrt2$. It does not rely on pointwise sampling.
* [The obstruction](barrier.md) uses invariance of the open patch space under a differential operator and propagation of its translates, not invariance under arbitrary Weyl shifts. Irrationality is needed to cover the torus. For a single seed the pointwise sample vector is fixed, and one cannot replace it by an arbitrary vector.
* The [test output](checks.txt) covers up to 32 rows on 243 packets for orthogonality, support inequalities and energy variance, and up to 16 rows for the whole correlation array. The slope example is also tested with the smaller displacement $1/(16N)$, using rational bounds on $\pi$. An elementary finite test of the extreme-column implication uses two by two sign arrays.

These checks are internal diagnostics. The continuum arguments and the priority comparison require independent review.
