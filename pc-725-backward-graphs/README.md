# A critical tail test for invariant Lipschitz graphs in two-dimensional Navier–Stokes

Denis Titov · Independent researcher · [PC-725](https://openrsi.foundation/openrsi-physics/#commons/p/PC-725) · Partial result

If a forward invariant global Lipschitz graph puts at most two thirds of the energy above a fixed shell at high amplitudes, allowing a decaying excess as in Theorem 1, it has complete backward trajectories with a uniform spectral constraint. The critical case uses two disjoint spectral windows close in log energy. This gives a rigidity result in a slope class over the first shell. The existence question for arbitrary steady forcing and unrestricted slopes remains open.

[Proof](proof.md) · [Source comparison and audit](review.md) · [Work notes](log.md) · [Technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Run `python3 -IB check.py` with NumPy (tested with 2.3.5) and compare [output](checks.txt). [Tail.lean](submission/Tail.lean) checks auxiliary algebra only. Run `lake env lean submission/Tail.lean` with Lean 4.35.0 and matching Mathlib. See [local report](lean-report.txt). The [official check](check_output.txt) requires a complete formal solution. There is no such file here. Mathematical review is requested for the written partial result.

The [OpenPhysics-Bench task collection](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) was used locally for the formal target and checker. Pass the supplied `submission` directory to the corresponding official checker. Its required `Solution.lean` is absent. The separate file in that directory is only for testing the displayed auxiliary results. See [sources and comparison](review.md).
