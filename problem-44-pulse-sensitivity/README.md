# Pulse area and sensitivity of a globally driven robust CZ gate

[The proof and all bounds](proof.md) · [Verification transcript](checks.txt) · [Integer pulse](submission/pulse.json)

The problem and the official local checker are from [OpenPhysics-Bench, Problem 44](https://openrsi.foundation/openrsi-physics/#task-rydberg-robust-cz), task `rydberg-robust-cz`. The quantitative question addressed here is how much amplitude sensitivity a short pulse must retain, including gates with larger nominal errors. For instance at area 13.5, allowing a state norm error of $10^{-3}$ still forces sensitivity greater than 0.1. The proof also gives a self-contained check of the benchmark ceiling at its own tolerances. Priority for the ceiling is expressly left to earlier work.

See the [development and prior-work comparison](log.md) for the overlap with existing time bounds and the precise scope of this submission.

## Verification

The checks below used Python 3.12 and python-flint 0.9.0 with FLINT 3.6. Run from this directory with assertions enabled.

```sh
python3 -B verify.py
python3 -B sensitivity.py
python3 -B audit.py
python3 -B upper.py
python3 -B negative.py
```

* `verify.py` checks the last row of Theorem 1 with an 88-pair expansion and 18 additional moment columns. `sensitivity.py` checks the nine other bounds. Both read integer dual weights, with no dependency on a numerical optimizer.
* `audit.py` repeats all ten certificates using rational kernel derivatives, 512 explicit pairs, one tail moment and a Cauchy estimate. It uses the same phase meshes with an independent implementation.
* `upper.py` verifies the rational pulse by exact segment formulas enclosed in ball arithmetic. `negative.py` checks that the certificate fails if extended uncritically to area 14.319, to a larger derivative lower bound at 13.5, or if phase intervals are merged too aggressively. These deliberately failed inequalities do not prove anything about optimality of the dual weights.
* The [official local output](check.json) concerns the pulse alone. The reported L2 milestone is separate from any assessment of the written proof. The local point value uses the built-in records of that checker version. This verifier returned 30.0, while the written L2 rubric lists 20. The milestone agrees. We make no claim for a particular point value.

## Construction notes

The response calculation motivated an outer approximation by disk constraints in the cardinal sampling variables. Auxiliary real-axis values of the same function impose further disks. In the search only, each disk was replaced by a polygon. Successive iterations added supporting lines at large grid violations. Linear-programming multipliers were converted to rational weights, and dyadic phase intervals were subdivided until inequality (4) left a positive margin over each interval. Only these final witnesses and the analytical estimates matter for validity.

For the explicit pulse we propagated each two-level rotation and its multiplier derivative. Differentiating the products with a forward and backward sweep supplied phase and duration gradients. A first search used an odd phase with ten sine terms on 64 segments. Adding cosine coefficients released the symmetry constraint. Local constrained optimization on 128, 256, 512, 1024 and 2048 segments gave the exported rational controls, with a small inward rounding. No external pulse values were needed.

There is one submitted-format upper witness here. It passed the printed-reference milestone and did not reach 13.50. Repeating the checker on this same pulse provides a reproducibility test. These runs do not estimate the success probability of random optimizer starts.


## Development record

[trace.jsonl](trace.jsonl) is a selected technical record. Entries include source lookups and file digests, retained exploratory programs, computations, verification results and proof edits. Entries marked as retained files use the last modification time of that file in UTC. The exploratory versions can refer to intermediate files outside the package. Reproduction of the proof uses the final programs and inputs identified above. Later scope notes are labeled separately. This selection is not a full session export. Restricted benchmark files are available through the original provider under its own conditions.
