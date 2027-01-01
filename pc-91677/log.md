# Technical work log · 2027-01-01 UTC

[PC-91677 · Optimal qubit gate conjugation at quadratic scaling](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91677) · [Xiaotian Li, problem proposal #17943](https://github.com/OpenRSI-Foundation/physics-commons/issues/17943) · [Adhikari, Quintino and Studziński, Optimal quantum circuits for multi-copy unitary complex conjugation](https://arxiv.org/abs/2612.18264)

1. Read the proposed parallel model and the critical bounds. Checked Theorem 8, (37)–(38) and Propositions 14–15 in the original paper.
2. Sum the admissible two-row dimensions before taking a limit. The shifts by one and two turn the discrete coefficient into the covered fraction of a sphere. A single coupled spin need not optimize the concave objective.
3. Control all mixtures together by quantile coupling. A naive uniform continuity argument would fail at the central atom. Superlevel intervals instead bound the error by the CDF discrepancy. Compactification handles escaping centers.
4. Search at c=1 with multiplicative updates on a 121-point radial grid. For the final lower certificate use integer masses and log concavity within mesh cells. Take an upper test from a Fourier zero shared by all translates of the ball. Compare the rational bounds and test the discrete identity including both parities.
5. Check that the evaluation prescription handles a growing number of sectors and arbitrary positive ratios. The large-ratio lower test uses the squared Gaussian density.

The [trajectory](trace.jsonl) contains selected technical events, including intermediate and final proof text, source comparisons, executable inputs, times of recording and local output. It is a partial record. It does not contain every search, calculation or tool call. No official checking program is listed for this question.
