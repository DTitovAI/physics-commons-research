# PC-14867 · An inverse test for quasiclassical histories from local records, with synthesis of observables and laws

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014867/) · [Proof](proof.md) · [Internal review](review.md)

The selection criterion requested in PC-14867. A regime specifies scales, accessible regions, time grid, errors and a complexity budget for variables and equations. The variables, bins, fragment readers and shared predictive equation are selected jointly. The answer retains all admissible descriptions.

For three or more exact readers, partitioning the common terminal atoms gives a realizable local history iff the backward-propagated child supports pooled across parents are mutually orthogonal for distinct outcomes at each time. With errors, a local discrimination obstruction and a linear screen constrain the unknown observables, and finite semialgebraic synthesis is exhaustive for the specified algebraic regime with two or more readers. Spin examples recover a quarter-turn law, reject a false labeling with perfect isolated marginals, and bound coherent record errors in a macroscopic limit.

Propagate the coherent sum for each prefix back to its observation time. Recover earlier cells and test the same predictive dynamics on all occupied paths, controlling arbitrary unions as well as individual outcomes.

[Qingyun Qian #2985](https://github.com/OpenRSI-Foundation/physics-commons/issues/2985) gave a uniform event decoder, packing test and trajectory bounds for supplied candidates. Riedel developed the common-label framework for redundant records. This submission adds an inverse temporal realization theorem, noisy operator and discrimination tests, and joint synthesis under explicit physical budgets. Related [#2818](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818) and [#4172](https://github.com/OpenRSI-Foundation/physics-commons/issues/4172) address common refinements.

[Riedel, Zurek and Zwolak](https://arxiv.org/abs/1312.0331) · [Local orthogonality](https://arxiv.org/abs/1310.4473) · [Branch structure](https://arxiv.org/abs/1608.05377) · [Branches](https://arxiv.org/abs/2506.15663) · [Consensus](https://arxiv.org/abs/2503.14791) · [Approximate decoherence](https://arxiv.org/abs/2601.19703) · [Redundant records](https://arxiv.org/abs/2610.09845) · [Classical equations](https://arxiv.org/abs/gr-qc/9210010) · [Strong decoherence](https://arxiv.org/abs/gr-qc/9509054) · [Predecessor proof](https://github.com/QingyunQian/OpenProblemHunter/blob/dccf21e79b38c20138153746292ab98d7b563821/problems/PC-014867-uniform-history-records/proof.md)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The rational checks cover a four-atom common algebra, recovery of two axes, six later transitions, a decoherent unrecorded family, minimum local leakage 1/2 in the marginal trap and spin tail bounds.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
