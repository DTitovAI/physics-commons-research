# PC-91448 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Target the unresolved lower direction in the joint limit. The relaxed distribution used for a successive limit cannot directly represent a finite pulse.
2. Replace an individual factorization by the degree of a smooth disk of target values. Retain the source in the Green identity. The lowest admissible zeros have a rigid local limit.
3. Use one boundary test for a whole subset of low centers. Absorb the negative-frequency remainder before removing the smoothing scale.
4. Recover the local density from the height measure. Use separate tests for the central second moment and the compulsory exterior cost. Pass from ordered distances to the cubic integral.
5. Check the sign and coefficient of the mixed term on disk models and test the discrete inequalities and limiting constants separately.

## Direct comparison

[Proposal #14112](https://github.com/OpenRSI-Foundation/physics-commons/issues/14112) and [Zhang and Cui](https://github.com/DelicateNorman/confined-electron-pulses/blob/b1f1c59791683439c04188be0720748848ad33f7/proof.pdf) give the proposed constant, the two iterated limits and the joint upper construction (§14). I use that construction, their projection identity (26) and parts of their cross-term and exterior calculation in §13. The issue is how to get the matching lower estimate for unit-modulus, finite-charge competitors along an arbitrary diagonal.

The [weak type estimate for the Hilbert transform](https://sites.math.washington.edu/~hart/m582/Lecture7.pdf) is used for localization. [Keeling, Klich and Levitov](https://arxiv.org/abs/cond-mat/0604017) provide background on clean injection with unrestricted tails.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91448) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No separate solution issue for this card was found in the available search. The proposal materials are included in the comparison above. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal details and local paths have been redacted or excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
