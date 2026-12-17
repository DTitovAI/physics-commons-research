# PC-2703 · How far must a gate reach to transport a gapped ground state?

Denis Titov · Independent researcher

For smooth uniformly gapped two-body spin paths on boxes, with pair and derivative decay exponent $\alpha>2D$, I obtain an exact connecting generator with the same pointwise pair exponent. At fixed circuit depth, the condition for a uniform vanishing-error **state** transport guarantee on cubes of side $L$ is
$$
                   b_L / L^{D/(2\alpha-D)}\longrightarrow\infty
$$
for gate diameter budget $b_L$. Gates are otherwise unrestricted. An onsite protecting symmetry can be retained if imposed throughout. This answers the explicit sufficient-threshold version of the public question. I label the submission partial because the least decay exponent for general transport is not determined. These are proposed mathematical results for review.

## Reading order

1. [Assumptions, polynomial propagation and spectral transport](proof.md). The qualitative threshold already follows from [Teufel, Corollary 6.1 and Remark 6.6](https://arxiv.org/abs/2611.03441) in a weighted diameter norm.
2. [Quadratic fluctuation bound](variance.md) and [the state-specific field correction](state.md). These improve on worst-case operator-norm truncation.
3. [Circuits, separated-block lower bound](circuits.md) and [removal of logarithmic losses](critical.md). The last step is needed for the if-and-only-if assertion at arbitrary slowly diverging factors.
4. [Slow-decay obstruction and sharp pair power](slow.md). At $\alpha\le D$ there need not be a sublinear circuit or an exact transport with uniformly summable influences. General sufficiency for $D<\alpha\le2D$ is open here.
5. [Work log, sources and scope](log.md), [technical record](trace.jsonl) and [hashes](SHA256SUMS).

## Reproduction

Use Python 3.12 with NumPy 2.3.5. Run `python3 check.py` and `python3 stress.py` from this directory. See [check](check.py), [output](checks.txt) and [stress tests](stress.py). For the [auxiliary algebra](Algebra.lean), run `lake env lean Algebra.lean` with Lean 4.35.0 and Mathlib. See the [local report](lean-report.txt). These checks cover finite identities and examples. The general theorems require mathematical review. No official checker verdict is claimed.
