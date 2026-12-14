# A nonnegative barrier with arbitrary time dependence

[PC-623](https://openrsi.foundation/openrsi-physics/#commons/p/PC-623) · [Manuscript](proof.md) · Partial result for independent review

A sufficiently low or narrow barrier cannot confine any wave indefinitely, even if its shape changes arbitrarily fast. In units with Hamiltonian $-\Delta+V$, the proven sufficient condition is $R^2\|V\|_\infty\le2\pi^2$ with some additional universal positive margin. Here $R$ is the radius of one ball containing every support. A separate block-averaging theorem permits arbitrarily tall bounded peaks when the blocks are short enough. A stationary comparison gives another version for rapid fluctuations around a fixed, arbitrarily high nonnegative mean.

The key new estimate in the argument tests sources that radiate no wave outside the ball. Equality in an integral estimate would force the wrong sign in an outer annulus for a nonnegative multiplication potential. The number $2\pi^2$ is eight times the elementary small-norm constant $\pi^2/4$ derived in the manuscript, with no claim that this comparison is the best prior one. The full question at unrestricted height and drive remains unresolved.

## Context and attribution

* [Soffer, §14.2](https://link.springer.com/article/10.1186/s13662-024-03831-6) and [AIM 445](https://github.com/MColbrook/AIM/blob/main/problems/445-positive-time-dependent-potential-localization.md) describe the problem and the fixed support version. The nonnegative example in [our PC-1133 contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/850) allows increasing radii. It cannot be substituted here.
* [Yohtaro Soga, issue 26](https://github.com/OpenRSI-Foundation/physics-commons/issues/26) proves escape through arbitrarily long suitable intervals of slow driving and gives a sparse-pulse criterion. Theorem 1 here has no time regularity restriction, while Theorem 2 allows rapid oscillations with no short duty cycle. These are different sufficient conditions. Our conclusion is scattering for all initial states in the stated regimes.
* Compare [Rodnianski and Schlag](https://arxiv.org/abs/math/0110098) on small, rough time-dependent potentials and [Costin, Costin and Lebowitz](https://arxiv.org/abs/math-ph/0608030) on periodic forcing with additional hypotheses. [Soffer and Wu](https://arxiv.org/abs/2211.00500) study local decay on scattering subspaces. We use free propagation, a support inequality and positivity to include the entire initial space. Neither the elementary perturbation argument nor the general scattering tools are claimed as new. No priority claim follows from this comparison.

## Reproduction

Run in this directory with Python 3 and a Lean project containing the recorded Mathlib version.

~~~sh
python3 -IB check.py
lake env lean Barrier.lean
python3 -IB replay.py
~~~

[Diagnostics](check.py) check 240 clamped polynomial cases exactly, sample Robin branches and integrate the half-line outgoing kernel for the radial equality case. [Output](checks.txt). [Seven Lean lemmas](Barrier.lean) concern the slope calculation, even-mode bounds, completion of a square, the conditional moment bound, the local sign and an operator identity. [Compiler report](lean-report.json). The analysis in Hilbert space, the support inequality as a whole and the evolution theorem require mathematical review. No formal proof of either full benchmark alternative or official score is claimed.

[Work log](log.md) · [Technical selection](actions.jsonl) · [Replay](replay.py). Text and data under CC BY 4.0, code under Apache-2.0.
