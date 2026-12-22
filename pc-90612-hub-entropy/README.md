# PC-90612 · Square-root lower bound for unrestricted star routing and a tight entanglement time scale

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090612/) · [Proof](proof.md) · [Internal review](review.md)

The worst-case lower bound for exact qubit permutations with integrable controls, unrestricted one-site strengths and no minimum switching interval. The question whether $T_n=o(n)$ remains open here. The entropy bound also addresses the exponent questions in Section VI of Devulapalli et al.

For $m=\lfloor n/2\rfloor$, the exact routing time obeys $T_n\ge (\log 2/\operatorname{arcosh}2)\sqrt{m}$, and every $o(\sqrt n)$-time family has vanishing normalized trace overlap with a specified exchange. The argument gives the $\delta=0$ bounds for qubit routing and mean entropy change in Theorems 4 and 5 of Devulapalli et al., with arbitrary integrable time dependence. In time $O(\sqrt m)$ one can generate Choi cut entropy at least $2m\log 2-\log 4-o(1)$, yet every two-stage control of the constructed form has squared normalized overlap at most $2^{-m}$ with that exchange.

A conditional logarithm has bounded second moment on the hub side, and projected crossing terms are orthogonal under the physical trace. This avoids the previous switching and on-site restrictions and the loss of $\delta$ in the exponent. For the construction, signed commuting pulses at several durations give a Pauli return bound. Character orthogonality in a mixed basis then excludes exact exchange by these two stages.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4738). The proposal supplies the question. No earlier solution submission to this problem was used.

[Devulapalli et al., Eqs. (37), (38), (48) and Section VI](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=958987) · [Van Acoleyen et al.](https://arxiv.org/abs/1304.5931) · [Mariën et al.](https://arxiv.org/abs/1411.0680) · [Stottmeister](https://arxiv.org/pdf/2609.39814) · [Dahlsten, Oliveira and Plenio](https://arxiv.org/abs/quant-ph/0701125) · [Lucas](https://arxiv.org/abs/1903.01468) · [Shou and Vikram](https://arxiv.org/abs/2612.00128)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Standard-library tests cover the moment estimates on sample spectra, the rate example, 800 exact pulse-pair inequalities and eight multiscale sums. Additional numerical checks in the technical record cover noncommuting states and a direct comparison of the two purity formulae with 288 small unitaries.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
