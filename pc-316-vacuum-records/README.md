# PC-316 · A local collapse obstruction and sharp costs of disturbing the vacuum

Denis Titov · Independent researcher

**Proposed full answer to the no-go alternative** in the [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-316), subject to the explicit operational conditions below. Independent mathematical and novelty review requested.

For one bounded surface comparison, in a vacuum sector with a cyclic spacelike exterior containing a unital matrix pair, three tests suffice. Equal two-branch preparations give equal averaged outputs in a common context, the whole exterior marginal is unchanged, and the vacuum returns exactly. Every pure input then returns on its ray almost surely, even for correlated histories. A consistent outcome record carries no information about the input. Dropping any one test permits counterexamples to the operator implication.

The theorem is conditional. A ban on controllable signals alone does not supply both operational comparisons. A finite energy cost per volume does not imply exact vacuum return. The negative result does not prescribe a new field dynamics or rule out every possible model with some vacuum heating.

* [Proof](proof.md) derives positivity, exterior multiplication and completely positive dilation from the operational tests. It also treats errors and an alternative test using joint filtering.
* [Quantitative bounds](tradeoff.md) give an optimal binary-divergence bound for ray disturbance and a distinct sharp bound (8) for actual records. If the equal mixture of the two tested states on the exterior commutant is bounded above by $C$ times the vacuum, distinguishing them with probability gap $\Delta$ costs at least $4x(1-x)$ in vacuum leakage, where $x=(1-\cos(\arcsin(\Delta)/2))/(2C)$. This is attainable for every $C\ge1$ and $0\le\Delta\le1$ in the abstract operator class. At $\Delta=1$ an attaining instrument really projects the two branches. No relativistic realization of the examples is claimed.
* [Scope and comparisons](scope.md) gives the independence tests and relationships to Myrvold, Kitajima and other work. The motivating question also appears in [Tumulka](https://arxiv.org/abs/quant-ph/0602208).

## Reproduction

Run `python3 -B check.py` and `python3 -B stress.py` in this directory with NumPy. See [checks.txt](checks.txt). With Lean 4.35.0 and Mathlib available, run `lake env lean Locality.lean` in a Mathlib environment with the file or its path. [Locality.lean](Locality.lean) verifies six algebraic lemmas only. [lean-report.txt](lean-report.txt) records the check. This is a written argument, with no full Lean verification and no official checker result.

[log.md](log.md) describes the tests and [trace.jsonl](trace.jsonl) contains selected technical entries recorded in UTC. [SHA256SUMS](SHA256SUMS) covers the materials except itself.
