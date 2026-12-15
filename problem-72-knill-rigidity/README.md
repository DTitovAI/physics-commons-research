# Exact optical CZ gates with two helpers, six-mode rigidity and the price of small loss

Denis Titov · Independent researcher · 15 December 2026

[OpenPhysics-Bench Problem 72](https://openrsi.foundation/openrsi-physics/#task-frontier-knill-two-ancilla-cz) already lists discovery D23 for the universal $2/27$ bound. This written follow-up asks what enforces equality and how exact gates move away from it. It requests mathematical review.

* [Classification](proof.md). Every exact nonzero six-mode **unitary** circuit is in an explicit family up to the listed equivalences. All have probability $2/27$, even without an optimality assumption. The family contains a continuum distinguished by a transition amplitude modulus. Near it the unscaled complex gate equations have complex dimension eleven. The unitary locus has real dimension eight, both before quotienting phases.
* [Loss law](loss.md). Allow any number of additional vacuum modes. If $M$ is the six-by-six retained contraction, $\ell=6-\|M\|_F^2$ and $p$ is success, the sharp lower limiting ratio of $1-p/(2/27)$ to $\ell$ as $\ell$ decreases to zero through positive values is $1/12$. A family of exact physical contractions witnesses sharpness.
* [Arbitrary loss under two alternative conditions](global.md). A gate at or above $2/27$ must be lossless if the click-by-helper block $D$ satisfies $D^\dagger D=xI$, $x\le1/3$. The same conclusion holds for perfect bypasses and $|D_{11}D_{22}|+|D_{12}D_{21}|\le1/3$, allowing unequal singular values.
* The remaining equality question concerns general contractions outside these regimes. There is no explicit finite loss radius here. The physical gate must be exact, with one fixed coincidence pattern, independent single photons and no leakage on success. This work gives no bound for approximate fidelity, feed-forward or multiple accepted patterns.

## Correction to the original version

In response to [the maintainer](https://github.com/OpenRSI-Foundation/physics-commons/issues/1131#issuecomment-7743678139) and [review #1135 by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/1135), the [first arbitrary-loss criterion](global.md#the-first-condition) now uses the arithmetic–geometric mean inequality after (12) and treats equality at the endpoint separately. The [classification in §1.1](proof.md#11-a-mixed-annihilator) explicitly rules out exchanging the bypass rows. Both theorem statements and the small-loss result are unchanged.

## Reproduction

Run with Python 3.12, SymPy 1.14.0 and mpmath 1.3.0 available. No benchmark data are needed.

~~~sh
python3 -B trace_bound.py
python3 -B branches.py
python3 -B gate.py
python3 -B curve.py
python3 -IB replay.py
~~~

* [trace_bound.py](trace_bound.py) checks the scalar counterexample, the Gram identities, the repaired permanent estimate and the endpoint factorization. Compare [trace_bound.txt](trace_bound.txt).
* [branches.py](branches.py) checks the factorizations of the linear test on symmetric matrices. Compare [branches.txt](branches.txt).
* [gate.py](gate.py) uses exact Laurent identities, including independent extraction of all forty coefficients, the differential witness, the sharp tangent and the fixed-block linear map. Compare [gate.txt](gate.txt).
* [curve.py](curve.py) checks five near-unitary exact constructions numerically with a separate four-photon permutation sum. Compare [curve.txt](curve.txt). This is a diagnostic. The limiting argument is analytical.
* [replay.py](replay.py) reconstructs the distributed texts from [actions.jsonl](actions.jsonl) without executing embedded commands. See [log.md](log.md) and [sources.md](sources.md). The scripts check algebra and examples. The reductions, completeness, perturbation estimates and attribution require review.

