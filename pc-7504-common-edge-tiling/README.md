# PC-7504 · Dense IDS jumps in one linearly repetitive tiling under whole-side adjacency only (partial result)

**Partial result under whole-side adjacency only.** There is a linearly repetitive tiling with connected graph and jumps dense in $[2,6]$. The displayed modes account for at least $4/17$ of the total spectral mass. They live on paired finite chains, cancel at the ends, and occur with positive frequency on each of infinitely many scales.

A restricted graph model. Two tiles are neighbours only when the same segment is an entire polygon side of each tile. This is an extra hypothesis. The usual positive-length contact question remains open. The construction has T-junctions. Under positive-length adjacency the belt tile over $[1,3]$ sees the first upper rail tile along $[2,3]$. Its Laplacian is nonzero for every displayed mode although its value is zero. The construction also leaves the edge-to-edge case open. We use geometric van Hove windows.

[Proof, construction and references](proof.md) · [Internal scope check](review.md) · [Log](log.md) · [Finite tests](check.py) · [Expected output](checks.txt)

Run **python3 -I -B check.py** with assertions enabled from this folder. The checks with Python's standard library use doubled integer coordinates and exact fractions. The all-scale result is analytic.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007504/) · [Question 8.5](https://arxiv.org/abs/2209.01443) · [He–Li on the varying-tiling question](https://arxiv.org/abs/2612.38823)

The file trace.jsonl is a redacted selection of technical events in UTC. SHA256SUMS covers the seven other files.
