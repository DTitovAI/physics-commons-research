# PC-5662 · Zero quantile width with simple exponential rank in both conserved streaming and high-order scrambling circuits

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

In the reflected circuit the endpoint indices separately identify all crossing subsets. In the random ensemble a final independent Clifford carries Pauli differences into a subspace projecting injectively into both halves with high probability. This turns a Pauli expansion into the Schmidt expansion. A separate fourth-power estimate proves that many components contribute appreciable weight.

## Reproduction

Run python3 -B check.py with NumPy and assertions enabled. The reference used Python 3.12 and NumPy 2.3.5. The program advances reflected tracks at seven sizes, enumerates admissible labels through 2000 sites and tests small dense decompositions, character sums and negative controls. It does not attempt a numerical test of high-order design convergence.

## Scope and provenance

This excludes a universal width test under the stated circuit criteria. The high-rank regular example uses three-label phases. A separate two-body variant gives rank two. We do not settle the specific XXZ and kicked Ising data or infer energy-level statistics from additive designs.

[Motivating models, Fig. 2 and Appendix C](https://arxiv.org/pdf/2603.05656) · [Haferkamp et al., Theorem 1](https://arxiv.org/pdf/2002.09524) · [Maslov, line compilation](https://arxiv.org/pdf/quant-ph/0703211) · [Operator entropy and magic](https://arxiv.org/abs/2501.18679) · [#7028 proof](https://github.com/QingyunQian/OpenProblemHunter/blob/d4887eadee0a934137a83d8484a7456fdb7fb6a5/problems/PC-005662-result/proof.md) · [#7524 proof](https://github.com/fykuang02/open-problem/blob/a9783b9168e4385a5d17e182e1f96fc5f1c8510e/problems/PC-5662/README.md) · [#4209](https://github.com/OpenRSI-Foundation/physics-commons/issues/4209) · [#5644](https://github.com/OpenRSI-Foundation/physics-commons/issues/5644)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
