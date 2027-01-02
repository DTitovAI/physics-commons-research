# PC-91554 · A transported spin obstruction to accelerating exact opposite shifts

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The transported spin is a traceless Hermitian involution. Its highest coefficient identifies a line in orbital space. The cost of moving this line and the remaining evolution can be shared exactly. Returning excursions can then be compressed.

## Reproduction

Run `python3 -B check.py` in this directory with Python 3.9 or later. Compare with `check.txt`. The examples use exact rational Laurent arithmetic in a real-coefficient subfamily. Infinite switching, algebraic cancellation and compactness are proved in the text.

## Scope and provenance

The general measurable-drive question remains open. Section 6 exhibits a smooth varying field outside the condition and explains the lack of a uniform estimate as the complexity bounds grow.

[Xinglang Zhang and Zhiqing Cui, problem proposal #14058](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058) · [Zhang and Cui, Sections 2–5](https://github.com/DelicateNorman/opposite-shift-time/blob/400c65d376f3f0e950392aa3d5455b48bd68194b/proof.pdf) · [Qian, 15845](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/quantum-physics/PC-091554-opposite-shift-explicit-gap/submission/solution.md) · [Kuang, 15926](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91554/README.md) · [Qian, 17387](https://github.com/QingyunQian/OpenProblemHunter/blob/2ecbda20f72afdf881f25a51a0f6acf980979ce7/problems/quantum-physics/PC-091554-three-cell-momentum-pair-bound/submission/solution.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
