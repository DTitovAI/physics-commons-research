# PC-10052 · A logarithmic obstruction in fully separable thermal chains

For the two end spins of an explicit nearest-neighbor qubit chain of length $N$, conditioned on the others, the Gibbs state has conditional mutual information at most $16N\beta^{2N-2}$ nats and half trace distance at least $\beta/(72N)$ to **every** exact Markov state on those systems for $0<\beta\le1/4$. It is fully separable for $\beta\le1/32$. At fixed $\beta=1/32$ the worst distance under a CMI cap $u$ is at least $1/(10000\log(1/u))$ for $0<u\le e^{-2}$. At $\beta=1/N$ the proposed dimension-polynomial power law fails even at bounded condition number.

This is a proposed quantitative strengthening of the negative answer in [#2929](https://github.com/OpenRSI-Foundation/physics-commons/issues/2929). No first-solution claim is made. Mirror transfer detects a commutator that vanishes on exact chains. A weighted estimate on imaginary powers avoids small competing eigenvalues. Closed walks in compressed fermionic entropies give the CMI upper bound.

* [Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10052) · [Analytic proof](proof.md) · [Sources, scope and internal review](review.md)
* [Development log](log.md) · [Selected timed technical record](trace.jsonl)
* [Python checks](check.py) · [Captured run](checks.txt) · [Lean lemmas](Bounds.lean) · [Compiler result](lean-report.txt)

From this folder run `python3 -I check.py` with Python 3.12 and NumPy 2.3.5 as in the verification run. Exact series use fractions. Spin-matrix comparisons use floating point. With Lean 4.35.0 and Mathlib available in a Lake project, run `lake env lean /absolute/path/to/Bounds.lean`. The Lean file checks the walk length, scalar split and elementary inequalities only. The project lists expert review. There is no official checker for this problem. Independent assessment is requested.
