# PC-7996 · Work log

27 December 2026 UTC. The accompanying [technical record](trace.jsonl) contains selected work events and checks with UTC timestamps. The earliest included item is not necessarily the beginning of the search.

## Target and prior work

The existence alternative of PC-7996 for the odd restriction of −B². The example is a smooth compact exterior matter shell surrounding a Schwarzschild black hole, with a single occupied well and strictly decreasing energy profile in the invariant interior.

No earlier submission for PC-7996 was located in the catalogue, contributions or checked issue texts. [#7230](https://github.com/OpenRSI-Foundation/physics-commons/issues/7230) studies multiple wells in regular isotropic matter. The present construction requires one occupied well. [#2741](https://github.com/OpenRSI-Foundation/physics-commons/issues/2741) is a proposal about massless photon shells.

## Derivation and tests

A radial sine trial led to a signed current integral. Its leading term cancels on a circular orbit, so the first variation in eccentricity was evaluated by two parameterizations. The band itself moves with the shell. Choosing both invariant widths of order δ² and proving a first variation of periods away from the circular minimum allowed the mixed term to dominate. Graph compactness gives the needed essential bound directly. The restricted equality follows separately by comparing the two parity blocks via polar decomposition.

One program checks the signs numerically with exact relativistic orbit equations and numerical quadrature. The other uses rational arithmetic for the two Kepler variations and a discrete skew-adjointness check. Wrong signs are tested deliberately. The existence argument is analytic.

## Scope check

The construction occupies the outer component as in the source. No conclusion for a regular centre, all equilibria or the spectrum after the additional Antonov term is claimed.

See the [review](review.md) for possible failure modes. The catalogue specifies expert assessment. The supplied programs are internal checks. No official computational verdict or outside confirmation is claimed.
