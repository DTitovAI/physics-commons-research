# PC-91742 · A cubic vertex bound for exact spherical multiplicities, part (a) and progress on (b)

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Use one real copy of each angular sector of the cycle. In each decoupled group, the height and location of a pole supply two consecutive increments. Section 2 proves the tuning derivative is invertible uniformly in the order in a weighted norm. Connecting all rows preserves the targets by the implicit function theorem. The last step converts a free diagonal to physical masses and springs by a positive ground vector.

## Reproduction

Run python3 -B check.py with mpmath 1.3.0 and assertions enabled. The reference used Python 3.12. The program checks the contraction constant with rational arithmetic, constructs the paired poles, tunes the joined system, reconstructs the physical weights and checks the eigenvalue counts on both sides of every target at 125 decimal digits. Compare with check.txt allowing rounding variation. These are numerical tests of an analytic theorem, without interval certification.

## Scope and provenance

The full claim applies to (a) alone. The contribution toward (b) is an upper bound. The construction uses strictly positive springs and masses, with no uniform contrast guarantee. It does not improve the best low-order examples or give the cubic count for equally spaced levels.

[Proposal by Bernhard Mueller](https://github.com/OpenRSI-Foundation/physics-commons/issues/20422) · [Initial examples](https://github.com/FloatingPragma/physics-commons/tree/4767ee034b70301f27d9c0eff60f99080863ccef/problems/polyhedra) · [Qian, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/df5e8e3ea20f06572a9fe27bf16f3026bdf86466/problems/mathematical-physics/PC-091742-spherical-spectrum/submission/solution.md) · [Mueller, planar case](https://github.com/FloatingPragma/physics-commons/blob/558b3f815c88d27361b677c71c227113b412857d/pc-91742-planar/submission/PLANAR.md) · [Inverse Jacobi reconstruction, §3.4](https://www.dam.brown.edu/people/menon/publications/rmt-2021.pdf#page=53) · [Graph multiplicities](https://arxiv.org/abs/1511.06705) · [Weighted Laplacians](https://arxiv.org/abs/2411.00292)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
