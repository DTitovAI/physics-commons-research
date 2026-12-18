# PC-1356 · Thermal first passage with competing spatial seeds

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1356)

**Proposed full answer to the construction question, for independent review.** Both preparations are Gibbs states on the same side of a first-order transition in a two-dimensional local model. They undergo the same quench. For two fixed temperatures a rigorous finite test gives probability greater than 99% of earlier hot passage. For a family of models we derive a spatial void law, first-passage quantiles and a change of ordering with initial temperature. The predicted time exponent is $\min(\beta,8-2\beta)$ in the parameter $L$ at fixed initial inverse temperature $0<\beta<4$.

## What the test measures

The fraction plus first reaches one half. Theorem 1 bounds this event for all tori of side at least 65536 with $L=4096$. Section 7 gives a second rigorous CDF comparison for $L=12$ on the $256$ by $256$ torus. At time 32 the hot CDF exceeds 0.97 and the cooler CDF is below 0.82.

The program also illustrates the second comparison on 48 seeded random runs per temperature of the **permanent-growth comparison process**, with 48 hot and 4 cooler passages by time 32. The error bounds for coupling the comparison to the actual signs up to time 512 are respectively below 0.002 and 0.011 per law. They do not include Monte Carlo sampling error. The counts are illustrative. The two rigorous distribution tests use rational arithmetic and do not rely on any simulation. Large label multiplicities enter the exact Gibbs odds, so individual labels need not be stored.

## Reading and reproducing the result

* [Written proof](proof.md) · [literature comparison and internal checks](review.md)
* [Python](check.py) · [recorded output](checks.txt) · [auxiliary lemmas](Bounds.lean) · [Lean report](lean-report.txt)
* [Development notes](log.md) · [selected technical record](trace.jsonl) · [file hashes](SHA256SUMS)

From this directory use `shasum -a 256 -c SHA256SUMS` and `python3 -B check.py` with assertions enabled. The Python checks use the standard library. For the elementary algebraic implications run `lake env lean /absolute/path/to/Bounds.lean` from a Mathlib workspace with Lean 4.35.0. The Lean file covers only auxiliary steps. This card calls for expert review.
