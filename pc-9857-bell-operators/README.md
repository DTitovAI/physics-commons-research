# PC-9857 · Finite operator test for Bell-violating realizations

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9857) · [Proof and construction](proof.md) · [Comparison and internal review](review.md)

Proposed full solution under the no-signalling and normalization convention on the card. Given Alice's fixed effects, the test constructs a finite family of linear matrix inequalities on her space. Feasibility of all of them certifies locality for every finite state and Bob experiment. A failing system leads to a strict witness. A setting with just one label is handled separately.

The proof also derives a sharp outcome bound for processing arbitrary no-signalling tables on Bob's side. For three binary inputs on Alice's side, a two-qubit example has local thresholds 5/6 with the original ternary setting and 10/11 with all its binary processings together. These two thresholds pertain to the specified data, not the optimization over all alternative measurements.

## Reproduction

Run `python3 -B check.py` using Python 3.9 or later, standard library, assertions enabled. The [exact checks](check.py) enumerate the directions and minimal dependencies for three small scenarios and test the example both by hidden models and by all 167 normalized dependencies. See [output](checks.txt).

Run `lake env lean Bounds.lean` in a Lean 4.35.0 project with Mathlib. The [file](Bounds.lean) checks scalar steps and endpoint calculations only. See the [report](lean-report.txt). The general convex-geometric and operator proofs are written mathematics. Independent review is requested.

[Development log](log.md) · [Technical selection in UTC](trace.jsonl) · [SHA-256 checksums](SHA256SUMS)

The selected record includes source queries and matches, inspected article metadata, research checkpoints, file versions, test commands and results. Intermediate versions are superseded by the files linked above.
