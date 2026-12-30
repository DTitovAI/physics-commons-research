# Research log · PC-91517

[Proposal #15275](https://github.com/OpenRSI-Foundation/physics-commons/issues/15275) · [Chen et al.](https://arxiv.org/abs/2607.12983v1) · [Bittel et al.](https://arxiv.org/abs/2508.14979) · [Pan et al.](https://arxiv.org/abs/2612.18669)

Chen, Gong, Ye and Zhang (§3, p. 15) identify the mode dependence as open after a single-mode energy lower bound. At fixed accuracy the cited protocol of Bittel et al. has upper bound $O(n^3+(n+\log B)B)$, hence $O(nB)$ in this regime. The main step here is to control information across an entire block with many feedback decisions. The comparison found no earlier solution submission for this identifier.

Start with the many-mode question in Chen et al. A single hard mode padded with vacuum carries no mode factor. Independent product parameters can be measured in parallel. Use an unknown symmetric shear instead, so that latent positions select random subspaces of the parameter.

For any rank-one shift a pure covariance seed yields an integrated compressed resolvent. General noisy readouts are covered by adding a regularized full set of rows for the comparison. Integrate the precision against a one-dimensional density envelope controlled by the joint score.

A recursion per observation would charge too many rounds. Fix a short prefix and leave exactly one of its batches unexposed in each calculation. Conditional on the positions of the others, only the omitted batch adds directional information. Combine the resulting projections on the original probability space. Use a second bound on the trace before Cauchy-Schwarz because the frame and the precision can be correlated.

Greedy blocks can have random sizes. Replace conditioning on the schedule by an auxiliary fixed list per matching prefix. Use the resulting bound up to the first information crossing. Finally use trace-distance diameter on the pure-state family to rule out small final information.

Checks included nearly dependent position columns, noncommuting covariance blocks, noiseless commuting readouts, jumps in the requested sizes, singular conditional kernels and the energy prior outside the promise.

The local script checks 48 joint covariance examples, 120 position frames and 518,916 whole-batch size lists. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T22:17:59Z identified the proposal. Other matches are discussed above where relevant. I found no submission in that search giving this result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
