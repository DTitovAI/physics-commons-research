# PC-90589 · Existence of a Lynden-Bell–Eggleton gas profile with 2.20637646 < alpha < 2.20637653

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090589/) · [Proof](proof.md) · [Internal review](review.md)

The full task as stated, existence with a rigorous enclosure of the exponent in the gas model, including all of milestone 1. The additional local and global uniqueness questions (milestones 2 and 3) remain open here.

The normalized gas boundary problem has a positive solution with strictly decreasing density and squared velocity dispersion. For this solution $2.20637646<\alpha<2.20637653$, $0.00233166<c_1<0.00233168$ and $2.952<A<2.955$. The exponent interval has width $7\cdot10^{-8}$.

The proposal already reports a close numerical estimate. To prove existence, use a shrinking box at infinity with two outward directions, validate both finite shooting trajectories by interval Taylor propagation, and solve three matching and two exit conditions simultaneously by a box argument. The last integral controlling the common normalization is bounded after subtracting an exact derivative and a decaying exponential.

[Problem proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4163). The proposal supplies the question. No earlier solution submission to this problem was used.

[Lynden-Bell and Eggleton, §3 and Appendix 1](https://articles.adsabs.harvard.edu/pdf/1980MNRAS.191..483L) · [Louis and Spurzem, §7](https://articles.adsabs.harvard.edu/pdf/1991MNRAS.251..408L) · [Baumgardt et al.](https://arxiv.org/abs/astro-ph/0301166) · [Guo, Hadžić and Jang on a different model](https://arxiv.org/abs/2011.01013)

## Reproduction

Run in this directory using Python 3 and python-flint 0.9.0 (tested with Python 3.12.14, install with python3 -m pip install python-flint==0.9.0).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The interval certificate covers 1,902 steps, three preconditioned matching errors below 0.006, all exterior face signs and the amplitude integral. An internal 224-bit rerun on 2,172 steps gave the same output intervals.

The finite inequalities are part of the proof. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
