# PC-91706 · The constant-order speed correction and impulse outside a thin Euler ring

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Partial result. The profile-independent part of the drift can be separated from the impulse left outside a shrinking disk. This gives a single-family test equivalent to the original two-family question, and a sufficient condition on the initial data. The weight and speed constant also appear in [Qian, #18684](https://github.com/OpenRSI-Foundation/physics-commons/issues/18684).

## Reproduction

Run `python3 -I -B check.py` here with standard Python and assertions enabled. The [output](check.txt) separates exact algebra from floating-point consistency checks. The analytic estimates are in [proof.md](proof.md).

## Scope and provenance

The general question stays open. An order-one initial deficit leaves room for a nonzero correction. The impulse centroid and the circulation median are treated separately, with time sent to infinity before the thin-core limit. All checks here are local.

[Xiaotian Li, problem proposal #17966](https://github.com/OpenRSI-Foundation/physics-commons/issues/17966) · [Qingyun Qian, pinned derivation](https://github.com/QingyunQian/OpenProblemHunter/blob/e804bf494e7805475d0df795b5d99aaa188cfbe8/problems/fluid-dynamics/PC-091706-mixed-centroid-virial/submission/solution.md) · [Guo, Jeong and Zhao, Theorem 2.4 and §4](https://arxiv.org/abs/2602.20131) · [Abe and Woo, steady rings, for context](https://arxiv.org/abs/2611.32919)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
