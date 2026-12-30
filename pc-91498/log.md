# Research log · PC-91498

[Proposal #14434](https://github.com/OpenRSI-Foundation/physics-commons/issues/14434) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/telegraph-pulse-pairs/blob/f6dc13157d28ef6eeb7eca372c6a7f74032a4af3/proof.pdf)

I compared the two-norm criterion in the proposal with highly unequal prices. The zero-time check failed in some cases, including the trial with switching asymmetry 0.8 and coupling 0.6. This did not establish failure of the spectral comparison.

After scaling the projective ratio, the zero-coupling orbit gives a scalar integral between two switching levels. A direct perturbation per dwell has an error even on repeated pairs. Aligning the prices at the stationary pair removes that linear error. The good-step and bad-step estimate in §4 treats an arbitrary number of dwells.

I tested the necessary inequality for all Hermitian forms by direct eigenvectors at four couplings. The final strict comparison uses a convergent logarithm series. The limiting left side is above 0.046 while the required upper bound is below 0.028.

The program checks the strict separation in Theorem 2 by rational inequalities. It also compares 1,800 floating point matrix products with the scalar limit. The latter comparisons are diagnostics. The uniform theorem uses the proof in §§2–5. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T17:07:46Z identified the proposal. Related keyword matches concern different questions. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
