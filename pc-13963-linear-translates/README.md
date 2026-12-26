# PC-13963 · Translations with a linear vertex budget

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013963/) · [Proof](proof.md) · [Internal review](review.md) · [Reproduction](check.py) · [Results](checks.txt) · [Work log](log.md)

Given any monic integer polynomial of fixed degree and weighted height at most $H$, a single graph layout realizes its translate as a factor. The shift and the vertex count are $O_d(H)$, with a common cofactor having only nonnegative integer roots. Only edges at one vertex change. Each order is optimal in the worst case.

The existence question was previously answered. The contribution is the order bound in general graphs. The common cofactor is more flexible than the falling factorial in the two-clique construction. The short example in Section 6 gives $4a+1$ vertices for the roots $2a\pm ia$.

Run `python3 -I -B check.py` in this folder. The program uses integer and rational arithmetic and represents the general large graph by counts. It constructs adjacency data explicitly for the small quadratic examples. The argument for arbitrary degree and height is in the proof. No official program is specified on the problem card.
