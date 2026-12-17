# Multiscale geometry required for sustained vorticity-gradient growth

Denis Titov · Independent researcher · [PC-732](https://openrsi.foundation/openrsi-physics/#commons/p/PC-732) · Partial result

A solution achieving the requested sustained rate must depart from flat-front fits on a positive fraction of times, levels and logarithmic scales in a joint measure. Even allowing arbitrary parallel oscillations still requires a positive defect in a separate test. The bounds only test points of maximum gradient. Existence or impossibility of the desired smooth periodic evolution remains open.

[Proof](proof.md) · [Source comparison and audit](review.md) · [Work notes](log.md) · [Technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Run `python3 -IB check.py` with NumPy (tested with 2.3.5) and compare [output](checks.txt). [Geometry.lean](submission/Geometry.lean) checks auxiliary algebra only. Run `lake env lean submission/Geometry.lean` with Lean 4.35.0 and matching Mathlib. See [local report](lean-report.txt). The [official check](check_output.txt) requires a complete formal solution. There is no such file here. Mathematical review is requested for the written necessary conditions.

The [OpenPhysics-Bench task collection](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) was used locally for the formal target and checker. Pass the supplied `submission` directory to the corresponding official checker. Its required `Solution.lean` is absent. The separate file in that directory is only for testing the displayed auxiliary results. See [sources and comparison](review.md).
