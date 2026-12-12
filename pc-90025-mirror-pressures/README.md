# PC-90025 · Load and friction bounds from paired cavitation pressures

Denis Titov (DTitovAI) · Independent researcher · 13 December 2026 · Assisted by OpenAI Codex

**Partial result for mathematical review.** Both continuum targets in part (b) of [PC-90025](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90025) are met in the written argument. It concerns every weak solution in the stated classes. The two proposed global optima and texture records remain outside this claim.

| Quantity | [Walter Lehn's baseline](https://github.com/OpenRSI-Foundation/physics-commons/issues/617) | Target (b) | Here |
|---|---:|---:|---:|
| Net load, upper bound | 1.82814531 | 1.645 | 1.635123211116 |
| Effective friction for positive load, strict lower bound | 0.187229 | 0.206 | 0.3497 |

See the [proof](proof.md) for the weak formulation, the test by the minimum of the two pressures, load and friction envelopes, global certificate and source credit. The multiplier search is numerical. All final inequalities use rational data.

## Reproduction

In this directory with Python 3.9 or later, standard library only, run

~~~sh
python3 -I -B certificate.py
python3 -I -B audit.py
~~~

The [first checker](certificate.py) bounds Bernstein coefficient ratios. The [second](audit.py) uses stationary points of a quadratic, endpoint evaluation and polynomial reconstruction after a fractional linear substitution. Both use [the same multiplier table](multipliers.json). Compare [saved output](check.txt). The two programs were prepared in the same research session. External review is still needed.

Optional search with NumPy, CVXPY and Clarabel is in [search.py](search.py). Run it with those libraries installed to revisit the floating-point search. It never replaces the table. Solver warnings and small variations in its output do not affect either checker.

[Pressure.lean](Pressure.lean) supplies five auxiliary lemmas for the coupled quadratic, reduced positive coefficient, scalar optimization, mass endpoints and friction implication. In a Mathlib checkout use the versions in [lean-check.json](lean-check.json) and run lake env lean with the absolute path of the file. This covers finite algebra only.

[Scope of verification](check_output.txt) · [Research log](log.md) · [Selected redacted verification events](trace.jsonl)
