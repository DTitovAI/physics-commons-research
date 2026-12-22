# PC-90608 · Total variation cutoff on the path at the Poisson fixation density

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090608/) · [Proof](proof.md) · [Internal review](review.md)

Conjecture 5.4 for the specified chain, with the two sinks included in the uniform drive. The question asks only for the ratio. The proposed proof gives a common limiting speed for all fixed TV levels.

For every fixed $0<a<1$, $T_m(a)/m\to\mu_c$, where $\mu_c$ is the infinite-line fixation threshold for iid Poisson loads and symmetric independent pair jumps. Consequently the requested ratio tends to one for every fixed $0<\varepsilon<1/2$. The earlier bounds on the linear scale run from $1/2$ to $4/a+\log(2)/(2\log(5/3))$.

Below the threshold use disjoint windows for retained mass. Above it, optimize spatial flux profiles allowing negative formal heights. An overtaking argument bounds all starting states in a rectangle. This yields a simultaneous lower bound on the legal instruction counts. Compare two times by routing a small extra batch to the sinks and controlling the joint law of the resulting parities.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4588). The proposal supplies the question. No earlier solution submission to this problem was used.

[Campailla et al.](https://arxiv.org/abs/2612.07571v1) · [Podder and Rolla](https://arxiv.org/abs/2001.04268) · [Hoffman et al. on activity](https://arxiv.org/abs/2212.08293) · [Hoffman, Johnson and Junge](https://arxiv.org/abs/2406.01731) · [Forien](https://arxiv.org/abs/2502.02579) · [Hoffman et al. on activated random walk cutoff](https://arxiv.org/abs/2501.17938) · [Campailla and Forien](https://arxiv.org/abs/2507.01572)

## Reproduction

Run in this directory using Python 3 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Local checks tested 169,877 joins, 1,800 walk-prefix trials including failed domination controls, and 2,046 exact signed harmonic systems. The limiting argument is analytic.

The finite tests are supplemental. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
