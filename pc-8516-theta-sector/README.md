# PC-8516 · All paths of length two uniquely maximize the chromatic radius of generalized theta graphs for every k ≥ 9

**Proposed full solution.** Whole problem. All k ≥ 9, all positive integer path lengths, and distance from q = 1.

Among k internally disjoint paths between two terminals, the chromatic root farthest from 1 attains the largest possible distance precisely when every path has length two. Exactly one conjugate pair attains this radius on the maximizing graph.

Brown, Hickman, Sokal and Wagner proved the comparison through eight paths. Eriksson’s eventual fixed-corank theorem covers sufficiently large k. The sector proof here starts at nine explicitly and handles unbounded path lengths. It does not assert the same maximizer for all series-parallel graphs of bounded degree.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The code checks the rational inequalities and separately counts roots for path lengths 1 to 4 at k = 9, 10 and 12. The argument for all k and arbitrary lengths is analytic. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-8516](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8516) · [Brown, Hickman, Sokal and Wagner, Theorem 4.4](https://arxiv.org/pdf/math/0012033#page=13) · [Cameron and Morgan, Section 5.3](https://arxiv.org/pdf/1610.00424#page=12) · [Eriksson, Theorem 1 and Sections 2–3](https://airr.science/papers/ARR-2026-5FDT2JYMVZ8R4BQ1/) · [Le, Hexagon v2](https://hexagonmath.org/pdf/2612.06838v2)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are removed. It is not a full session export.
