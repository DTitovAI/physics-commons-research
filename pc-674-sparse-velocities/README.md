# Hidden velocities in a noncolliding disk gas

[PC-674](https://openrsi.foundation/openrsi-physics/#commons/p/PC-674) · [Proof](proof.md) · Partial result for independent review

If the specified gas exists, any hidden velocity has an atomic conditional distribution even after observing only a sparse, randomly sampled part of the marked exterior. One can discard an arbitrarily large bounded neighborhood and use just one fixed open sector of directions. The sample inside radius $R$ has expected size at most of order $R(\log\log R)^2$. The full population there has expected size of order $R^2$. The result uses infinite-range observations with exact positions and marks. It allows multiple possibilities and does not prove existence or impossibility.

The proof follows a typical center, then compares trials with velocities separated by about the inverse observation time. Two trials indistinguishable at every scale would force a translation invariance incompatible with the empty disk in the moving frame. The distinction between countability of a list and countability of its closure is important.

## Context and attribution

* [Benjamini, Shamov and Weiss](https://arxiv.org/abs/2605.23575), §1, and [AIM 165](https://github.com/MColbrook/AIM/blob/main/problems/165-stationary-noncolliding-billiards.md) give the question. A deterministic assignment on a lattice is a different requirement from a stationary marked law with the symmetries in the card.
* [Yohtaro Soga, issue 105](https://github.com/OpenRSI-Foundation/physics-commons/issues/105), proves singularity relative to the one-particle velocity law from a full marked exterior, together with quantitative dependence. This motivated the exterior formulation here. The countable list and the sparse observation scheme go beyond singularity under the card's hypotheses. The present proof uses the typical-center flow and time-resolved averages instead of a mixing estimate for a deterministic probe.
* Compare [Kallenberg](https://link.springer.com/content/pdf/10.1007/BF00535277.pdf) on asymptotic laws for noninteracting particles. We impose neither independence of the original velocity marks nor a mixing rate. Independent retention is performed only after a configuration is given. For Palm terminology see [Last and Penrose, Chapter 9](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf). We use standard Campbell disintegration with marks, the pointwise ergodic theorem and standard concentration and measurability facts. No claim to literature priority is made.

## Reproduction

In this folder with Python 3 and a Lean project with the recorded Mathlib version, run

~~~sh
python3 -IB check.py
lake env lean Separation.lean
python3 -IB replay.py
~~~

[Finite tests](check.py) · [Output](checks.txt). These check changes of scale, planar spanning and independent sampling, with one illustrative straight stream. [Four Lean theorems](Separation.lean) include the abstract countability argument given separation and convergence, two-direction spanning, a component shear identity and the variance estimate. [Compiler report](lean-report.json). The measure-theoretic and gas-specific arguments remain written mathematics. No benchmark construction, full formalization or official score is claimed.

[Work log](log.md) · [Technical selection](actions.jsonl) · [Replay](replay.py). Text and data under CC BY 4.0, code under Apache-2.0.
