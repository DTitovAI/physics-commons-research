# Technical log · PC-91233 · 2026-12-28 UTC

Selected events from the development and checks. Intermediate statements can be superseded by the [proof](proof.md). The [technical selection](trace.jsonl) includes test inputs and outputs with local filesystem paths removed as marked. Some searches, commands, attempts, edits and intermediate outputs are omitted.

- 12:33:34 UTC · Test the centered clock by combining a heat first moment in the critical leading edge, the normalized cumulative difference in the outer region, and a comparison of dilations at the loss endpoint. The proposed two-term bracket and early barriers in issue 10930 are inputs to audit.
- 12:33:34 UTC · https://raw.githubusercontent.com/DelicateNorman/photon-loss-clock/b5771708a5deb9caf8da31d0fc95ac7589052237/proof.md
- 12:34:13 UTC · Read the published formulation and the proposed barriers in sections 4 to 19. Literature search: Kompaneets photon loss onset time excess constant limit logarithmic correction photon loss clock Zhang Cui. Checked Ballew et al. mass criterion and Nolen-Roquejoffre-Ryzhik setting. Establish the slope of the critical leading edge on a moving half-line using a cutoff at y about vT/2. The derivative of the Dirichlet heat kernel acts on the drift term. The late convolution costs O(T^(-3/2)) uniformly before restoring the weight.
- 12:34:14 UTC · The map from excess to cumulative deficit is concave by comparison. Take a larger excess kappa*r at the same observation time to bound the difference quotient by Cx in the bulk and C x^2/r to the left. Its boundary coefficient is N*/P(infinity) from the unique bounded stationary bulk equation. A multiplier greater than one on a scaled deficit, plus a vanishing quadratic term, can compare two early ordered profiles through endpoint loss even where the deficit changes sign.
- 12:35:09 UTC · Recorded input derivations and comparison, including a left plateau stronger than the bounded time bracket alone.
- 12:36:08 UTC · Critical profile, matched response and ancient bulk limit derived. The common coefficient in the overlap is N*/P_infinity.
- 12:37:04 UTC · Ordered ancient profiles and quadratic drift correction yield the endpoint contradiction. Full analytic candidate for adversarial review.
- 12:51:51 UTC · Compared the public catalogue and GitHub issue titles and descriptions. Earlier solution identifiers matched for this task — none found.
- 12:52:03 UTC · python3 -I -B check.py — exit 0
- 12:52:23 UTC · python3 -I -B crosscheck.py — exit 1
- 12:52:29 UTC · The first kernel quadrature started at exp(-32). For equal points the skipped diagonal t^(-1/2) singularity contributes about 6.35e-8. Expanded log time to [-60,68], keeping the tolerance unchanged.
- 12:52:29 UTC · python3 -I -B crosscheck.py — exit 0
- 12:54:31 UTC · Checked mathematical scope, negative controls and endpoints. Formatted final mathematical text.

## Final check

The final diagnostics reproduce [checks.txt](checks.txt). See the [internal review](review.md) for the main mathematical limitations. No external verification is claimed.
