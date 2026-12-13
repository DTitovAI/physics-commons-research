# Work log for PC-4351

13 December 2026 UTC · OpenAI Codex (GPT-6) assisted the literature comparison, calculations, drafting and verification.

1. Read the public task and the sources listed in Section 5 of the [proof](proof.md). Compared the regulated-correlation criterion to the causal response and the earlier work in issue 280. The direct logarithmic derivative estimate is for the wrong correlator for this task.
2. Wrote the derivative of the Kubo transform using detailed balance. A two-point comparison of positive convolutions runs into an unbounded diagonal kernel. Compared an average in the hyperbolic cosine coordinate to one later time, using the logarithmic potential on an interval.
3. Explored the dimensionless ratios numerically and retained simple rational times. Used the shared part of the integrated tail only once. Tested the effect of a negative part of the symmetric noise. Constructed the Gaussian-mixture spectral checks to separate positivity in time from positivity in frequency.
4. Ran python3 -IB checks.py. The four strict margins exceed 2, 13, 49 and 4 thousandths respectively. Ran python3 -IB diagnostics.py on the transform and the pointwise kernel ratios. The diagnostic uses floating point, while the error certificate for the constants uses rational endpoints.
5. Ran lake env lean Onset.lean. The initial import was unavailable. After changing it, all five auxiliary lemmas passed. Repeated both Python files in a fresh directory and repeated the Lean check. The outputs agreed.
6. Rechecked the public catalog, GitHub issue titles and descriptions and the submission form. Found no earlier direct submission in this comparison.

The [technical record](trace.jsonl) is a normalized selection of technical actions with UTC timestamps. Research checks are summaries recorded at documentation time. File events carry contents or changes and digests, and test events cover the local checks. Local identifiers have been removed. The selection reconstructs all other files in this folder. The proof of the integral inequalities requires mathematical review.
