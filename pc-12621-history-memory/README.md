# PC-12621 · Memory in two histories with a common end

**Partial result.** For one fixed propagator the Walsh energies of normalized history projectors determine every shell law with a quantitative error bound for any finite moment truncation. A second bound tests the accuracy of retaining only recent labels. At fixed dimension, under explicit generic conditions, every fixed suffix leaves a strictly detectable distance effect for uniform pairs. A growing matched random suffix suppresses the effect. Sampling histories by their counts can reverse a trend.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012621/) · [Motivating paper, §V and Appendix C](https://arxiv.org/abs/2601.19703) · [Proof, scope and references](proof.md) · [Internal review](review.md) · [Work log](log.md) · [Code](check.py) · [Output](checks.txt)

Run **python3 -I -B check.py** from this directory with Python 3.10 or later, NumPy (tested with 2.3.5) and assertions enabled. The file defines all seeds and model parameters. Numerical examples are illustrative, with no external input files. The proof is analytic. No computer checker is specified by the problem.

All lengths, dimensions and weights are allowed in the finite formula if the conditioning event has positive probability. The long-time conclusions have the stated hypotheses. No claim is made of uniformity in increasing dimension, of typicality for a discrete sign ensemble, or of a unique decay law independent of sampling.

Selected UTC technical events, including exploratory code, are in trace.jsonl. Personal and local environment information has been removed. SHA256SUMS covers the other seven files.

**Open quantitative questions.** The asymptotic statements give neither a quantitative size of the early-distance effect nor a decay rate in the matched length $m$. They do not determine dependence on $D$, coupling or time step, or establish the more pronounced trend at larger $D$ in [Strasberg et al., Section V, Fig. 5](https://arxiv.org/abs/2601.19703).
