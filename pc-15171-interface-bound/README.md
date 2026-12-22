# PC-15171 · A relative periodic packing bound at every radius in hyperbolic dimensions four and higher

**Partial result.** [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15171) · [Main comparison](proof.md) · [Conditional extension](transfer.md) · [Companion proof for the extension](https://github.com/DTitovAI/physics-commons-research/blob/89fe7fb110883283c03f0b30d7b543079ad42244/pc-14291-exact-contacts/proof.md)

For curvature $-1$, $n\ge4$ and every $r>0$, an explicit integral lower bound for the periodic-to-invariant optimal density ratio is strictly greater than $e^{-2(n-1)r}$. In dimension four the ratio is greater than $1-3r$ throughout $0<r\le1/100$, so at $r=0.01$ a periodic packing of the same radius exceeds 97 percent of the optimal density. At each fixed dimension the ratio tends to one as the radius decreases to zero.

The general problem of arbitrarily accurate approximation at each fixed radius remains open. The separate exact criterion assumes weak Poisson factors approaching the optimum with vanishing contact excess.

## Method

Sample independent packing charts on large-injectivity quotients. A comparison of the two nearest bisectors in a sparse Poisson–Voronoi partition identifies centers recoverable near an interface. A one-sided cap estimate bounds actual conflicts. The dimension-four constants use rational enclosures.

## Comparison and attribution

I found no earlier solution for this PC number in the submissions checked. The main comparison is independent of my [PC-14291 contact argument](https://github.com/DTitovAI/physics-commons-research/blob/89fe7fb110883283c03f0b30d7b543079ad42244/pc-14291-exact-contacts/proof.md). The supplementary conditional criterion reuses that argument and does not count it as a second contribution.

[Scope and review notes](review.md) · [Wackenhuth, §1.2](https://arxiv.org/pdf/2411.07139#page=2), [Gil Fernández et al.](https://arxiv.org/pdf/2405.07818#page=9), [D’Achille et al., Proposition 5.1](https://arxiv.org/pdf/2303.16831#page=34), [Bowen, Michelen and Perkins, Definition 5](https://arxiv.org/pdf/2607.23873#page=7).

## Reproduction

Run from this folder.

~~~sh
python3 -IB check.py
~~~

Compare with [checks.txt](checks.txt). The interval bounds use rational inequalities. A separate consistency test compares two angular formulas at 16 sample points. The cap test checks 9,240 signed cases plus 12 collinear equalities.

[Technical log](log.md) · [Selected technical records](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
