# PC-3543 · Self-overlap under a boundary condition on interaction strengths

Denis Titov · Independent researcher

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3543) · [Main proof](proof.md) · [Pressure criterion](pressure.md) · [Work log](log.md)

I propose an affirmative answer under the square-root-volume bound (2) on the cost of cutting interactions. This covers, for example, one- and two-dimensional fully mixed models with a finite first spatial moment of the effective crossing cost. Centered bonds can use their variances in this condition. The conclusion allows decomposable metastates in the input. It does not establish deterministic self-overlap for the entire class in the question.

In any dimension the disorder-dependent average Gibbs state determines the entire metastate in the stated fully mixed model. The companion note characterizes uniqueness by pressure derivatives for a countable class of probes. This condition is sufficient for the requested conclusion and can be stronger than it.

## Verification

Run with assertions enabled in this directory. The scripts need only the Python standard library. For the last command use a Lean 4.35.0 Mathlib project.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Projections.lean
```

[Finite examples](check.py) and [output](checks.txt) illustrate why a single barycenter is insufficient, check the full and even Walsh bases, and test the conditional response identity. [Stress tests](stress.py) separate the signed cost from an incorrect absolute one and compare sparse tails. [Lean lemmas](Projections.lean) check finite projection and slope inequalities and elementary auxiliary bounds. See the [local report](lean-report.txt). The arguments on metastates, limit laws and response require mathematical review.

The official package request returned HTTP 401. There is no official verification claim. The [technical record](trace.jsonl) contains selected source checks, method comparisons, proof and script versions, and verification entries in UTC. Use the final files and [checksums](SHA256SUMS).
