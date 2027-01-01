# PC-91726 · Deterministic-start cutoff with interacting block radii and sign symmetries, plus a scalar bound

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The three independent lower bounds in Sections 2–4 combine with a known window theorem. The example in Section 5 belongs to the two-block class, providing a check on the scope of the failed tangent argument.

## Reproduction

Run python3 check.py with the standard library. The scalar determinant and finite Gaussian kernel identities use exact fractions. The radial secants and quadrature are floating-point illustrations. No numerical result is a premise of the proof.

## Scope and provenance

General coupled potentials in Conjecture 5.1 remain open here. The counterexample concerns a proof strategy. The invariant law in the conclusions is the discrete one.

[Xiaotian Li, problem proposal #17991](https://github.com/OpenRSI-Foundation/physics-commons/issues/17991) · [Feng-Yuan Kuang, #18612](https://github.com/OpenRSI-Foundation/physics-commons/issues/18612) · [Kuang, pinned scalar proof](https://github.com/fykuang02/open-problem/blob/a2b57f158bf72d628f982c724bd1670ef3d10e1c/problems/PC-91726/README.md) · [Papagiannouli, Romito and Settecasi, Thm 3.3 and Conjecture 5.1](https://arxiv.org/abs/2612.45645v1) · [Pedrotti and Salez, Thm 1.6](https://arxiv.org/abs/2509.08560) · [Pedrotti and Whalley, background on discretization](https://arxiv.org/abs/2608.02430)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
