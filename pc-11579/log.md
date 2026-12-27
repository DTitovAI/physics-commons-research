# PC-11579 · Work log

27 December 2026 UTC. The accompanying [technical record](trace.jsonl) contains selected work events and checks with UTC timestamps. The earliest included item is not necessarily the beginning of the search.

## Target and prior work

The logarithmic-loss question on the entire stated range, for every fixed w > 2 and every finite-dimensional unitary twist. The sharp exponent for a general cutoff is left open.

No earlier submission for PC-11579 was found in the checked catalogue, solution register or open and closed submission texts. Qingyun Qian and Huai-Ming Yu count resonances for covers in [#4971](https://github.com/OpenRSI-Foundation/physics-commons/issues/4971) and treat cusped surfaces in [#4972](https://github.com/OpenRSI-Foundation/physics-commons/issues/4972). We adapt their common tail approximation and separated-word square sum. The branchwise area argument treats the full half-plane for the original zeta function, and the power argument uses a product cutoff and propagation of a growth bound after zero removal.

## Derivation and tests

Using the global Bergman evaluation bound at every digit produces a frequency loss. On a short digit the local area norm and its Jacobian give a cost depending only on the digit, and a rank reduced by the contraction of that branch. A single common cover and finite jet continue the long tail. For the improvement, separate equal-depth words and handle the exceptional prefixes by rank. Passing the zero count through a determinant product and then applying Blaschke division and the three-circles theorem gives a bound for the original function.

Exact interval and matrix computations test the word geometry, factor order, first crossing and exponent inequalities on selected cases. These examples cannot establish a uniform asymptotic. The proof is analytic.

## Scope check

The proof allows arbitrary fixed unitary translation phases. No matching lower bounds or uniformity as δ approaches 1/2 are claimed.

See the [review](review.md) for possible failure modes. The catalogue specifies expert assessment. The supplied programs are internal checks. No official computational verdict or outside confirmation is claimed.
