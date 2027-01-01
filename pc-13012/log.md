# PC-13012 · Work log

27 December 2026 UTC. The accompanying [technical record](trace.jsonl) contains selected work events and checks with UTC timestamps. The earliest included item is not necessarily the beginning of the search.

## Target and prior work

The yes/no question for every complete connected oriented noncompact Ricci-flat four-manifold with quadratic curvature decay, W⁺ = 0 and nonzero curvature somewhere. No prescribed end type or lower volume growth is assumed.

No earlier solution by identifier was found in the checked catalogue, contribution register or open and closed submission texts. Li and Sun pose this question. I use the finite-type theorem of Li and Zhang, Corollary 1.3 of the cited v2 preprint. Finite generation is the only consequence needed from it.

## Derivation and tests

I compared the two source questions with the finite-type result for gravitational instantons. Integrating curvature over an infinite cover was a poor substitute for control on the base. The proof instead uses the diagonal excess at finite time. The initial spinor approach was replaced by the operator on functions and self-dual forms. The ordinary small injectivity-radius bound alone left the intermediate heat times untreated. The return-lift argument adds a relative cubic volume bound for precisely that range.

The first program checks the real symbol, the symmetrized diagonal derivative on 6561 pairs and a finite grid of growth exponents. The second uses 1215 isoclinic rotation image terms, the compact K3 index normalization and thin product scalings. The comparisons and limits are analytic arguments.

## Scope check

The claimed conclusion concerns only the stated Type I case. The proof relies on a recent preprint for finite generation. I have checked the scope of that input, without independently certifying the proof of the preprint. The programs check finite identities and models only.

See the [review](review.md) for possible failure modes. The catalogue specifies expert assessment. The supplied programs are internal checks. No official computational verdict or outside confirmation is claimed.

## Revision · 1 January 2027 UTC

[Review #16911](https://github.com/OpenRSI-Foundation/physics-commons/issues/16911). I specified the operator norm in heat domination, the exhaustion and tail arguments, reality in the trace identity, nonflatness for strict positivity, and the different domains of the Ricci and sectional bounds. The revision also records the small-radius margins. The geometric input remains [Li and Zhang, v2, Corollary 1.3](https://arxiv.org/abs/2612.10407v2), which I use as a cited theorem.

The original technical selection covers the earlier version. This entry describes the revision. The model checks are separate from expert verification of the proof.
