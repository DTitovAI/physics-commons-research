# PC-7514 · The sharp logarithmic Sobolev constant of a flat torus

**Proposed full solution in the sense of computing the sharp value from the lattice.** For every full-rank period matrix the reciprocal constant is the limit of explicit maxima over finite lists. [Theorem (1)](proof.md) encloses it at every resolution, with error of order $(1+\log m)/m^2$ for fixed metric and fixed stencil. This gives certified evaluation to any precision for computable input. The number of entries can be prohibitive. There is no general finite closed form claimed.

Section 6 gives an exact value for a family without an orthogonal lattice basis. Section 7 gives a small certificate on the triangular torus. In units of its first gap the upper bound drops from $1296/2669$ in [Colbrook](https://raw.githubusercontent.com/MColbrook/AIM/main/research/solutions/1019-flat-torus-log-sobolev/aim1019.pdf) to strictly below $0.474$.

* [Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007514/) · [Proof](proof.md) · [Internal review](review.md)
* Run `python3 -I -B check.py` here. [Recorded output](checks.txt) covers the rational trial and a finite analogue of the interpolation. The exhaustive metric formula is proved analytically.
* [Work log](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)
