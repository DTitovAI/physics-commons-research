# PC-10401 · Which spatial reaction records preserve dissipation? A paired-path test and a stationary loss dichotomy

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010401/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem as a question about the currents, internal fields or fluctuating terms required at a specified spatial resolution. The microscopic law and physical reservoir costs are inputs. The general test covers exact recovery or reproduction of the joint law with the observed field. The local coefficient and stationary rate theorems use the reaction–diffusion assumptions stated in the proof.

At finite affinity, weighted projections give the minimum number of extra real additive coordinates under constant linear decoding, and conditional kernels specify the missing fluctuations for general path observations. For continuously recorded positions with common constant elliptic diffusivity and finite internal reactions, a synchronized graph with edge and gradient constraints tests exact recovery. With connected silent subgraphs the stationary entropy loss is either uniformly bounded or at least $c_\tau\lfloor T/\tau\rfloor$ for every fixed $\tau>0$ with $c_\tau>0$, and a reversible position process can hide an entropy production rate of $13/8$ per particle in the example.

Compare two hidden histories producing the same visible record. The difference of the costs must reduce to a compatible change of potential. Conditioning on internal endpoints in each time block isolates any extensive loss. A spatial likelihood filter generates the missing reaction marks. The disconnected case also requires an endpoint posterior test.

[Qian and Yu, #4356](https://github.com/OpenRSI-Foundation/physics-commons/issues/4356) gave a cycle rank, a conditional law criterion and a marked likelihood recursion for finite jump networks. We add spatially varying costs coupled to continuous motion, tests with or without the hidden endpoints, a stationary loss theorem and a moving example with positive dissipation invisible in the position process.

[Falasco and Esposito](https://arxiv.org/abs/2307.12406) · [Pietzonka and Seifert](https://arxiv.org/abs/1707.03772) · [Internal networks in active matter](https://www.nature.com/articles/s42005-026-02662-z) · [Exact coarse graining](https://arxiv.org/abs/2003.08674)

## Reproduction

Run in this directory using Python 3 and the standard library only.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Finite checks cover 25 tree cases, 125 marked routes, two endpoint controls and an exact rational rank change from one to zero. Quadrature on 4096 angles agrees with the two contributions $9/8$ and $1/2$. A split into two fuel pathways increases physical dissipation while preserving the aggregate rates.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
