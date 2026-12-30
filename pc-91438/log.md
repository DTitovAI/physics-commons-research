# PC-91438 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Target the difference from the strict two-wall comparison. A large prefix can be undone by later transfer, so an estimate on the height of the walk alone would leave a gap. Reveal pair sums first and change only the order on selected zero pairs.
2. Discard two-wall paths with two hitting probabilities and an independent last interval. Count the remaining walks at the first peak. Exact finite kernel tests for 18 pairs of words cover 2,590 paths and check which arm includes returns to height zero.
3. Bound the sign by edge counts. Retain all returns when truncating the edge contributions, solve the resulting tridiagonal recurrence and compare two real quadratures. Rotate the transform contour and certify the value by disks. The two floating estimates are diagnostics with different cutoffs. Only the last integer test uses the bounds in §7.

## Direct comparison

[Proposal #14183](https://github.com/OpenRSI-Foundation/physics-commons/issues/14183) and [Zhang and Cui](https://github.com/DelicateNorman/dirac-wire-transmission/blob/d4fa589886fbc8faedb5ba9de5064ace8b6a0ad6/proof.pdf) give the leading constant C, a constant lower bound on the scaled residual and an upper bound of order (log N)⁶. I use their comparison with a walk between absorbing barriers. The additional steps resolve the wall contribution and exclude rare large internal transfers at the required precision.

The card also links the [Bernoulli crossover article](https://doi.org/10.1088/1742-5468/aebe0b) and [single-channel conductance background](https://arxiv.org/abs/cond-mat/0402073). The former was checked at the bibliographic level only, the latter at abstract level. Neither supplies a lemma used here. The direct comparison above is with the public proof attached to the proposal.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91438) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No separate solution issue for this card was found in the available search. The proposal materials are included in the comparison above. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal details and local paths have been redacted or excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
