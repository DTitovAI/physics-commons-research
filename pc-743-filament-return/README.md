# Testing the return of polymer stress to a three-dimensional core

Denis Titov · Independent researcher · [PC-743](https://openrsi.foundation/openrsi-physics/#commons/p/PC-743) · Partial result

An exact budget measures the extension needed to maintain spanwise variation of a selected normal stretch inside a moving window. Its matching stress opposes that return through the Stokes response. The quantitative comparison with planar slices accounts for pressure, mixed stresses and acceleration. Sign reversal at identical in-plane stress is possible at the level of the response operator.

[Derivation and test protocol](proof.md) · [Development and source comparison](log.md) · [Internal checks](review.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Use `python3 -IB check.py` with NumPy (tested with 2.3.5). Compare [output](checks.txt) allowing for floating point differences. Run `lake env lean Channel.lean` with Lean 4.35.0 and matching Mathlib to repeat four [auxiliary checks](Channel.lean). See the [report](lean-report.txt). The card calls for expert review. Which contributions dominate an actual three-dimensional event remains unresolved.
