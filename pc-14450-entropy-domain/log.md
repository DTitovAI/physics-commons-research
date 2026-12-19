# Technical development · 2026-12-19 UTC

* 12:57. Compared the finite-entropy card with the finite-energy scope of Lian's preprint. A direct truncation could lose entropy in spatial tails. The first candidate was to use a maximal-function estimate on the amplitudes of the oscillator semigroup. Retrieved the original conjecture, survey and two recent works.
* 12:59. Replaced that estimate by the convex control function on amplitudes, Jensen for the Mehler kernel and convergence of the control integrals. For the positive remainder, kept a conditional covariance bound. Used the ordinary derivative of a Gaussian integral for finite Hermite polynomials.
* 13:15. Checked the current version of the main preprint. Also compared the problem with open and closed solution submissions.
* 13:20. Wrote out the entropy approximation, the positive-time bound and the equality proof. Verified the scaling of the canonical pair and the variance cancellation. Wrote out the heat calculation at zeros with a regularization parameter.
* 13:22–13:25. Ran the numerical and exact tests with `python3 -B check.py`. The sample finite differences agreed to better than $10^{-7}$ with the current-variance drift. The deliberate change to the heat coefficient was detected. Checked the infinite-energy examples and references.

The UTC [record](trace.jsonl) selects technical events with source metadata, file changes and test outputs. Some intermediate drafts are represented by their file names and hashes. Some searches, exploratory steps and intermediate edits are omitted. This is a selected record, not a full session export.
