# PC-7504 · A single tiling with infinitely many jumps

**Answer under common-side adjacency.** There is a linearly repetitive tiling with connected graph and jumps dense in $[2,6]$. The displayed modes account for at least $4/17$ of the total spectral mass. They live on paired finite chains, cancel at the ends, and occur with positive frequency on each of infinitely many scales.

A polygon edge is a full side. The tiling has T-junctions and uses the common-edge rule of [Definitions 2.1–2.2](https://arxiv.org/abs/2209.01443). Contacts along half of each side are excluded. We use geometric van Hove windows in the plane. No face-to-face or all-positive-contacts result is claimed. Please evaluate this convention explicitly.

[Proof, construction and references](proof.md) · [Internal scope check](review.md) · [Log](log.md) · [Finite tests](check.py) · [Expected output](checks.txt)

Run **python3 -I -B check.py** with assertions enabled from this folder. The checks with Python's standard library use doubled integer coordinates and exact fractions. The all-scale result is analytic.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007504/) · [Question 8.5](https://arxiv.org/abs/2209.01443) · [He–Li on the varying-tiling question](https://arxiv.org/abs/2612.38823)

The file trace.jsonl is a redacted selection of technical events in UTC. SHA256SUMS covers the seven other files.
