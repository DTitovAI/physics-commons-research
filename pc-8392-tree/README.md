# PC-8392 · The tree conjecture for every cyclic quadrilateral half-turn tiling

**Proposed full solution.** Every nonsingular simple closed trajectory in the midpoint half-turn tiling of any convex cyclic quadrilateral, including rational angles and repeated folded phases.

The interior skeleton is a tree. After folding, vertices in an open circular arc form a graph with two ordered rows. On a sufficiently wide arc every vertex has a path to infinity. Otherwise the phase differences lift to real increments and every closed walk balances all four edge labels. For a finite component, replacing each row by consecutive gaps preserves the cycle dimension. Two endpoint embeddings would then shift any nonzero circulation indefinitely up finite rows. Finally the inner arcs along a closed trajectory would wind around any enclosed tile in such a tree, which is impossible.

I found no earlier submission indexed to PC-8392. Paris-Romaskevich proved the triangle case and discussed a partial approach for quadrilaterals via singular petals. The proposed proof uses her folding picture and treats the closed trajectory directly.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008392/) · [Proof and sources](proof.md) · [Internal review](review.md).

The graph proof handles possible nesting without assuming a single component of the folded line. The finite tests cover ordered matchings and rational phase grids. The universal claim rests on the proof.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
