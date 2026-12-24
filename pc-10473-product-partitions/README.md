# PC-10473 · A 9 by 4 orthonormal product basis whose first factors contain at most eight mutually orthogonal vectors

**Proposed full solution.** Must the two lists of factors of every orthonormal product basis each split into orthonormal bases, counting occurrences and allowing independent partitions?

No. Use the nine orthogonal contexts of an 18-ray parity set as the coordinates of the first space. For each second ray occurring at labels $D,E$, take the two unit first factors $(f_D\pm f_E)/\sqrt{2}$. The 36 products form an orthonormal basis by a rotation of each repeated pair. In the first list, distinct supports meeting once cannot be orthogonal. At most four disjoint pairs fit among nine labels. The maximum is exactly eight orthogonal first factors, so even one first basis is impossible. The second list still splits into nine bases.

Section 3 gives a colouring criterion for occurrence rotations with intersections of size at most one. A $16\times3$ example fails the first partition. In a $13\times13$ example both local partitions fail, even when chosen separately. For fixed second dimension $n\ge2$, the assertion holds for every first dimension exactly when $n=2$.

Section 2 refutes the necessary implication of Conjecture 2 in McNulty, Pammer and Weigert, restated as Conjecture 6.1 in McNulty and Weigert. Minimal dimensions and the separate question on the number of mutually unbiased product bases are left open.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks all product inner products by integer arithmetic, the maximum orthogonal subset, an unmixed control, all eight residual colouring choices and the reflection completion for the two-sided example. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-10473](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10473) · [McNulty, Pammer and Weigert, Conjecture 2](https://arxiv.org/pdf/1510.08085#page=14) · [McNulty and Weigert, Conjecture 6.1](https://arxiv.org/pdf/2410.23997#page=42) · [Cabello, Estebaranz and García-Alcaine, equations (1)–(9)](https://arxiv.org/pdf/quant-ph/9706009#page=2) · [Yu and Oh](https://arxiv.org/pdf/1109.4396#page=2) · [Cabello, colouring](https://arxiv.org/pdf/1112.5149#page=2) · [Tang, Liu and Gu, Theorem 2.4](https://arxiv.org/pdf/1606.09390#page=4) · [Other qubit case, Section II](https://arxiv.org/abs/1606.06254)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
