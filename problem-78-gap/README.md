# At least 544 coefficients for a hypothetical AME(8,4)

[Problem 78](https://openrsi.foundation/openrsi-physics/#task-frontier-ame-8-4) · Partial result for mathematical review

[Proof](proof.md) · [Source comparison](sources.md) · [Log](log.md) · [Selected technical actions](actions.jsonl)

Four-wise uniformity on eight four-letter sites forces a uniform 512-word law or at least 544 support words. For AME states the first alternative is ruled out using the array exclusion of [Bo Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/794). The proof treats every local orthonormal product basis. The existence question remains open.

## Verified finite portion

In this directory use Python 3.9 or later, standard library only.

```sh
python3 -IB check.py
python3 -IB second.py
python3 -IB replay.py
```

* [check.py](check.py) recomputes the polynomial bounds and verifies the [integer witnesses](separating.json). Compare [checks.txt](checks.txt).
* [second.py](second.py) checks the same witnesses using a second enumeration and direct uniform sums. Compare [second.txt](second.txt).
* [replay.py](replay.py) reconstructs recorded file versions in memory, without executing anything from the action record.
* With Lean 4.35.0 in the Mathlib environment in [lean-report.json](lean-report.json), run `lake env lean Mass.lean` for [arithmetic and the final inclusion-exclusion inequality](Mass.lean). The projection lemma, graph argument, assembly of the bound and application of the external array theorem are written proofs.

## Optional search

To generate a fresh set of witnesses with [search.py](search.py), use NumPy and SciPy. In a separate empty directory with copies of the three scripts run `python3 -B search.py > separating.json`, then the first two tests above. Optimizer choices and scales can vary. Strictly integer verification is decisive. The distributed witnesses require no optimization.

The [comparison](sources.md) links Chen's separate code for the equality case. Neither of these tests checks the entire AME problem.
