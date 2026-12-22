# PC-90603 · The max-min stationary current formula for multi-floor TASEP, including ties

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090603/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem. Conjecture 10(i) of Baryshnikov and Stolyar on the specified rate domain. Parts (ii) and (iii) concerning spatial structure are outside this question.

For every fixed integer $c\ge 2$ and $0<\alpha,\beta\le1$, I obtain
$$
\lim_{N\to\infty}J_N(\alpha,\beta;c)=
\max_{1\le\ell\le c}\min\{\phi(\alpha,c-\ell+1),\phi(\beta,\ell)\}.
$$
The proof includes nonunique optimizing floors and rates at a critical threshold.

The extreme height increments of any deterministic template over a finite time bound the stationary current after normalization. Constant integer occupancies give upper bounds, while alternating neighboring occupancies give lower bounds. A switch from critical to reduced input on a half-line supplies the lower comparison. A discrete crossing identity matches the lists.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4479). The proposal supplies the question. No earlier solution submission to this problem was used.

[Baryshnikov and Stolyar, arXiv:2603.13610, v2, §§1–2, 5](https://arxiv.org/pdf/2603.13610) · [Journal version](https://link.springer.com/article/10.1007/s10955-026-03671-6)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

446,863 ordered height comparisons, 175,251 pairs of monotone lists and 148 exact block comparisons in 20 finite parameter cases passed. The block tests use rational stationarity and discrete uniformization. Only the displayed endpoints of the numerical intervals are rounded.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
