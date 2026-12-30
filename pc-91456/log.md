# Research log · PC-91456

[Proposal #14240](https://github.com/OpenRSI-Foundation/physics-commons/issues/14240) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/single-file-current-persistence/blob/7af4aa673fd743632f66de87ea0a6857c09b12bb/proof.pdf)

I first examined a comparison over barrier heights to bound exceptional initial profiles. A bound on the order alone leaves the prefactor undetermined.

I changed the comparison to two survival ratios against the same Gaussian cap. An unconditional path approximation leaves a gap at arbitrarily late horizons. To address this I used Gaussian inputs on space-time cells, an independent resampling bound for any fixed box, and a decomposition according to the last failed interval.

The proof checks the required association after imposing a cap, the conditional variance in a reflecting cell, time filtration for the coupled errors, and the shift from fixed local tests to actual current survival. No sharp Gaussian asymptotic is assumed.

The diagnostics check 120 exact record increments in finite reflecting systems, three sample precision matrices, 1,936 covariance identities and the error exponents. The proof for infinite volume is analytic. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T15:25:06Z found the proposal and no separate competing answer to this statement. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
