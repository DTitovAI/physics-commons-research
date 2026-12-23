# PC-90270 · An exact series with a certified error bound for the first negative passage skewness

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090270/) · [Proof](proof.md) · [Internal review](review.md)

What is the infimum of affinities allowing negative third central passage moment over all finite reversible cut cells of unbounded size? I give the value as an explicit computable real and prove that the feasible affinities form an open ray. The series is very inefficient. A separate finite witness gives a directly usable upper bound.

Let $r_0=39463/10^{12}$. At step $j\ge1$ let $R=2^{j+150}$. Take $r_j$ as the maximum of $r_0$ and the inverse biases on the $2^{-j-29}$ grid in $[2^{-26},1/2]$ that pass the rational negative-sign test (1)–(2) of the proof on some cell with at most $R^{42}$ interior sites and conductances, interior masses and left gate mass on the $R^{-120}$ grid up to $R^3$. The right mass is fixed by the bias. Then $A_*=-\log r_0-\sum_{j\ge1}\log(r_j/r_{j-1})$ with $0\le-\log r_j-A_*\le 2^{-j-2}$. This gives certified two-sided precision without a graph-size hypothesis. Separately, a 1200-interior-site example at $r_0$ gives $A_*<17.048$.

After clearing the direction denominator, the sign expression has derivative at least seven in inverse bias for unit mean successful duration. Add harmonic terminal conductances to bound slow modes, move masses to leaves to cap fast rates, then group sites by an exit probability and two potentials. A weighted residual estimate controls rounding even at vanishing site mass.

[Zhang and Cui, proposal 2638](https://github.com/OpenRSI-Foundation/physics-commons/issues/2638) gave the cell model, the exit calculation and a path with a shortcut. Their [solution 2678](https://github.com/OpenRSI-Foundation/physics-commons/issues/2678) obtained $14.75\le A_*<17.05$ using successful and returning excursions and a 448-edge path example. I use that decomposition. The new steps are a uniform slope, reduction to finite precision with a bound on the effect of omitted sizes and rates, and a new choice of masses and conductances for the example.

[Pinned proposal calculations](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/fcdf1e6484987485f33c4aacddad7c047db7c41b/earlytail) · [Pinned material for 2678](https://github.com/DelicateNorman/pc-90270/tree/f9cc61eb7489bdacdd54175da329bf562d6102a8) · [Faggionato and Silvestri](https://arxiv.org/abs/1401.2256) · [Wampler and Barato](https://arxiv.org/abs/2110.14540).

## Reproduction

Run in this directory using Python 3 and the standard library only.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact fractions check both interior equations at every example site, a negative sign and a strict logarithm bound. Passage and exit equations agree in 21 additional tests.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
