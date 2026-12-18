# PC-13173 · The cost of each rare orientation outside the incircle

For a uniformly tiled fully symmetric hexagon of side $2n$ we give a proof of the bulk arctic circle and a quantitative strengthening of [#2930](https://github.com/OpenRSI-Foundation/physics-commons/issues/2930). For either nonfacet orientation at a specified elementary triangle in an open frozen corner, the probability equals $\exp(-n R(S,X)+o(n))$ with the same explicit positive rate. The contact formula in Section 7 covers both a second tangency and a free end. Its edge expansion in Section 9 has exponent $3/2$. No microscopic edge limit is claimed.

An exact deletion reduces the path count to one size smaller. The normalization and entropy at the ordinary circular obstacle coincide. Forcing two different local step patterns attains the same exponential cost for the two orientations. The qualitative shape is already predicted in the literature and claimed on GitHub. The rare-event rate is the contribution proposed here.

* [Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13173) · [Analytic proof](proof.md) · [Sources, scope and internal review](review.md)
* [Development log](log.md) · [Selected timed technical record](trace.jsonl)
* [Python checks](check.py) · [Captured run](checks.txt) · [Lean lemmas](Bounds.lean) · [Compiler result](lean-report.txt)

Run `python3 -I check.py` here with Python 3.9 or newer, standard library only. With Lean 4.35.0 and Mathlib available in a Lake project, run `lake env lean /absolute/path/to/Bounds.lean`. The Lean file checks scalar implications for the ordered cube, circle, supporting line and local steps only. The program checks finite identities and illustrates the rate. The project lists expert review. There is no official checker for this problem. Independent assessment is requested.
