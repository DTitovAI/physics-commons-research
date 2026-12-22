# PC-90619 · A lower bound of 29/36 for fixation of the one-dimensional symmetric stochastic sandpile

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090619/) · [Proof](proof.md) · [Internal review](review.md)

The stated task asks for $\mu_c\ge 0.6$ on the line with iid Poisson loads. The argument also gives the $0.8$ milestone. It leaves the separate $0.9$ milestone open.

For independent fair directions within each toppling pair, the system locally fixates almost surely for every $\mu<29/36$. Thus $\mu_c\ge 29/36=0.80555\ldots$, improving the lower bound $1/2$ from Podder and Rolla in the symmetric case.

Retain up to two histories of toppling counts with a common flux. Skipping two target levels on the same stack requires a joint renewal estimate. Subtract a credit of $2/9$ for a second history from the flux. Both conditional drift bounds then have limiting loss at most $7/36$. A stopped exponential estimate and a finite empty buffer give a positive-probability certificate on each ray.

[Problem proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4989). The proposal supplies the question. No earlier solution submission to this problem was used.

[Podder and Rolla](https://arxiv.org/abs/2001.04268) · [Hoffman, Hu, Richey and Rizzolo](https://arxiv.org/abs/2212.08293) · [Campailla, Forien and Taggi](https://arxiv.org/abs/2410.18905) · [Spatial optimization for activated random walk](https://arxiv.org/abs/2406.01731) · [Different toppling law](https://arxiv.org/abs/2603.16304)

## Reproduction

Run in this directory using Python 3 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Local checks enumerate the embedded renewal paths through level 16, test 64 pairs of levels and verify 2,800 finite construction steps. The infinite-line argument is analytic.

The finite tests are supplemental. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
