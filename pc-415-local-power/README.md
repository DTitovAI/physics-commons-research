# PC-415 · A net power advantage over timed stochastic exchange and range-one coherent transport

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000415/) · [Proof](proof.md) · [Internal review](review.md)

Conditions for an advantage in net engine power after accounting for coherence and control costs. This answers the existence question for a specified nearest-neighbour exchange machine. The task is cyclic work per time with fixed thermal endpoints, a restored bus and work deadlines independent of the input. Competing deadlines may be optimized.

For $n$ links of exchange strength at most $g$, gap drop $\Delta$, endpoint excited probabilities $p_h>p_c$, mean total occupation $N$ and coherent period $s$, the extra debit $D<\Delta[p_h-p_c-gsN/n]$ certifies strict advantage. Timed population gates, history-dependent stochastic routing and, separately, continuous controls with one-body coherence range at most one obey a power ceiling $g\Delta N/n$. The competing upper bound allows zero overhead and instantaneous reset. A 17-site mirror with finite thermal reset and positive control costs delivers about 0.0216328 in the stated units versus a ceiling of 0.0208953. The proof includes the loss law and a range-dependent refinement.

Bound mean excitation displacement by occupied time or by the path spectrum on each column of a banded Cholesky factor. Use an engineered rotation on the full wire and integrate the signed work, including switches and endpoint contacts.

[Qian, 3067](https://github.com/OpenRSI-Foundation/physics-commons/issues/3067) compares several thermal-machine models and distinguishes timed controls from time-homogeneous replacement. The present construction adds a displacement bound for whole schedules, including timed full swaps, and a bound for simultaneous links on the same wire. The mirror operation itself is established prior work.

[Roadmap](https://arxiv.org/abs/2504.20145) · [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131) · [Albanese et al.](https://arxiv.org/abs/quant-ph/0405029) · [Almanza-Marrero and Manzano](https://arxiv.org/abs/2403.19280)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script tests direct many-spin dynamics, the single-particle mirror, the power ledger at two temperatures, integrated lab-frame work and the band inequality.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
