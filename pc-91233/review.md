# Internal challenge review · PC-91233

**Target.** A bounded centered time could still oscillate. The two logarithmic terms alone cannot settle that issue. We need one limit for every positive sequence. The proof uses the proposed two stops only for tightness and for early spatial estimates.

**Where the claim could fail**

1. A sequence of critical waves could converge with different shifts. In §4 the cutoff moves linearly, far enough to have an exponentially small heat source but inside the region of small physical energy. The drift has size inverse time. Its early contribution has an integrable moment after integration by parts, while the late one has a bounded rescaled contribution. The right-hand coefficient is fixed by the same integral for all subsequences. Its positivity uses the explicit lower barrier at each fixed coordinate, not merely a positive lower bound at the origin of the moving frame.
2. A derivative of a solution with respect to excess might be ill behaved near onset. The proof takes finite quotients. Convexity of the square gives concavity with the sign needed for the larger-excess comparison in (10). The second excess depends on the observation time and stays fixed when its comparison is run from the initial state.
3. The outer end of the wave could retain an independent datum. The stationary solution on fixed energy intervals has its coefficient fixed by both endpoints. The right barrier uses the lower drift bound from nonnegative densities. Equation (13) has drift tending to $1-v>0$ in the overlap, which permits an exponentially decreasing comparison from its left edge. A fixed initial strip is used before sending its outer energy to zero.
4. Interior profiles alone can miss onset. In §7 the right edge is chosen first, followed by the multiplier and then the small drift correction. Both original solutions may pass their respective onsets in the interval of comparison. No lower bound on their derivatives at zero is required. The singular maximum-principle penalty is removed before evaluation at zero. At the terminal time one solution has necessarily lost positive mass and the other still has its full initial mass.
5. Recomputing the clock conversion gives $v(c-T_0)+b\log v$. The finite offset depends on the specified initial family. No numerical estimate is inferred.

**Checks.** [Exact identities](check.py) and [independent diagnostics](crosscheck.py) exercise signs and scalings. For equal spatial arguments, truncating the Green integral prematurely fails a diagonal check. Extending the integration range recovers the target with the original tolerance. See [final output](checks.txt). These diagnostics do not prove convergence for the PDE. The argument in [proof.md](proof.md) is the basis for review.

**Assessment.** Candidate full answer for the specified family. The compactness, boundary comparison and uniformity in §§4–7 merit independent review. No independent mathematical verification is claimed.
