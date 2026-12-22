# PC-90616 · A certified negative-specific-heat interval, unique maximizer and a temperature jump for softened gravity

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090616/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem at softening $1/100$ in the unit three-ball, including the additional uniqueness, temperature enclosure and transition milestones. The proposed cooling interval lies deeper in the bound phase than the examples in the question.

On $[-21.8,-19]$ the entropy is locally real analytic with $s''(e)>0$, the maximizing density is unique, and $3.56<T(e)<4.37$, in particular at $e=-20$. Separately there is a transition energy $-.30<e_t<-.095$ at which $s'_-(e_t)<s'_+(e_t)$. Both assertions concern the global microcanonical maximum.

Normalize the potential by its central value and enclose every possible radial Gibbs maximum. A relative entropy comparison cancels the parallel field variation, while a trial perturbation with stationary temperature forces positive entropy curvature. For the jump, a separate two-cut entropy bound with continuous mass interpolation excludes an intermediate interaction energy for every maximizer.

[Problem proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4913). The proposal supplies the question. No earlier solution submission to this problem was used.

[Earlier question on nonconcavity](https://github.com/OpenRSI-Foundation/physics-commons/issues/4231) · [Kiessling](https://arxiv.org/abs/0902.2413) · [Follana and Laliena](https://arxiv.org/abs/cond-mat/9911107) · [Bartolucci](https://arxiv.org/abs/1609.04139)

## Reproduction

Run in this directory using Python 3 and a C++17 compiler with 128-bit integers.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The computer-assisted proof includes integer bounds for all inverse-temperature brackets and a separate entropy certificate covering 500,500 mass cells. Both passed locally, including additional runs with refined grids.

The certificate is part of the proof. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
