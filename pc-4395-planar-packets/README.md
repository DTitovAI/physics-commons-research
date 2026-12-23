# PC-4395 · Unsteady planar wall-to-wall transport of order P^(1/3) by timed mergers of translating squares

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004395/) · [Proof](proof.md) · [Internal review](review.md)

The asymptotic order and a realizing family in the time-dependent planar problem at every fixed horizontal period L. P bounds the average squared velocity gradient. No assertion about a fixed velocity cap across budgets, the optimal constant, or a steady or buoyancy-driven realization.

I obtain c_L P^(1/3) ≤ Q(P) ≤ C P^(1/3) for all sufficiently large P. In the planar setting the new construction removes the logarithmic loss in the earlier steady branching lower bound, using time-periodic no-slip velocities. At fast scale δ the trial current is (1−10δ)/32. In physical time the construction has enstrophy at most C_L δ^(−3) and wall flux at least c_L δ^(−1). The drift may be smoothed in time.

Two successive pairs of compact test profiles arrive in the same planar columns. Their approach slows as the gaps close. Local compensation of each edge permits shape changes at rest with a summable squared negative-norm cost. A variational inequality transfers this test current to the temperature solving the heat equation.

No previous Commons solution under this number was found. My [PC-729 #941](https://github.com/OpenRSI-Foundation/physics-commons/issues/941) and [Problem 40 #1076](https://github.com/OpenRSI-Foundation/physics-commons/issues/1076) address steady or rank-constrained questions. The new lower construction uses time dependence and is independent of their proofs. Related steady examples are [#42](https://github.com/OpenRSI-Foundation/physics-commons/issues/42) and [#835](https://github.com/OpenRSI-Foundation/physics-commons/issues/835).

[Doering and Tobasco](https://arxiv.org/abs/1712.08945) · [Kumar](https://arxiv.org/abs/2205.03367) · [Souza, Tobasco and Doering](https://arxiv.org/abs/1908.02896) · [Alben, Wang and Vuong](https://doi.org/10.1017/jfm.2025.10931)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks schedule and moment identities to 18 levels, separation inequalities, an edge-integral control and compression estimates to level 60. The proof treats all levels.

The small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
