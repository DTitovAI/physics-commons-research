# Technical work log · 2026-12-28 UTC

* 20:38–20:42. Screened Physics Commons catalogue and status. Read PC-7427 and the preceding submission. Retrieved PC-007427/instruction.md, SHA-256 `6b0ace8d6fb06f43774256c10edceeed523448351b081710692072c576756a87`. The problem calls for written review. Chose an unbounded quadratic phase with positive spectral loss. A first idea using a single guard scale lost the small Fourier tails to nonlinear amplification.
* 20:42–20:45. Compared the pinned distributed manuscript. Tested two independent localization scales, weighted mass and an exponential martingale barrier. This eliminated the proposed extra launch amplifier. Separated stationary background and the synchronous response to address sharp frequency edges. Searched the optical communication literature on spectral filtering, stochastic NLS and finite-power bounds. See [sources](sources.md).
* 20:45–20:49. Derived the local and averaged bounds and the coding transfer. Separated two entropy costs after noticing that projection need not preserve a sum of absolute errors. A Markov bound at fixed block size did not by itself suffice. Extended a bounded iid-block launch to the full line and used ergodicity for achievability.
* 20:49–20:52. Ran `python3 -IB check.py` on two operating examples. The exploratory cubic error used an input-mass factor instead of the growing mass. Corrected it using integrated mass and Hamiltonian bounds and reran both tests. The final strict lower targets of 1.30 and 2.40 bits per slot both pass. Ran `python3 -IB stress.py` with a missing-factor negative control and a separate quadrature. Checked the earlier trial density and the quadratic option in the lumped link.
* 20:52–20:54. Proved the full-band circle squeeze. A global stability estimate for Galerkin truncation was too expensive. Dividing the omitted nonlinear term by frequency before local testing led to (20). Added the separate weighted estimate for projected local suprema.
* 20:55–20:56. Tested the power caveat of the Gaussian examples. Used a rotating signal and Fejér partition to derive rates for codewords approaching unit power. Extended `check.py` for both four-phase examples. Rechecked catalogue and submission texts including 10768.
* 20:57. Audited the order of choices, the sharp cutoff, the communication versus propagation dimensions, and the scope of the result. See [review](review.md), [rational output](check_output.txt) and [diagnostics](stress_output.txt).

The [selected technical record](trace.jsonl) contains timed notes, earlier drafts, tests and selected source metadata. Old entries include exploratory calculations superseded by the final proof. Some searches, commands, outputs and edits are omitted. Personal identifiers have been removed from draft headers. The record is partial. The final manuscript and scripts govern the claim.

## Scope revision · 2026-12-29 UTC

Integrated the correction of the radius after (11) and checked both exponential factors. Narrowed the scope to positive filtering with the stated optical and detector noise. Compared the hypotheses to #13428. Replayed check.py and stress.py with matching archived outputs.

This entry covers the revision. The linked technical trace covers selected work on the previous version.
