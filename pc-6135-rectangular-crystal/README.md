# Rectangular crystallization from radial pair interactions

Proposed partial result for [PC-6135](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/). An explicit two-dimensional family selects a nonsquare rectangular lattice without assuming lattice competitors. The two spacings can respond independently. A weak interaction with inverse-sixth decay is allowed, including in an open set of real analytic inverse-power sums at sufficiently high degree. The energy correction has order $\sqrt N$. Every sequence of free-space minimizers admits a particle-centered, unscaled local limit along a subsequence. The orientation may vary from grain to grain.

The short-range part has narrow wells, a prescribed reference diagonal and a second barrier. The allowed perturbation has weighted norm at most $10^{-32}$ in the stated units. This is a conservative mathematical example for inverse design. The usual planar 12–6 Lennard–Jones question is untouched.

- [Statement, proof, examples and sources](proof.md)
- [Internal review and limitations](review.md)
- [Research log](log.md) and [selected technical record](trace.jsonl)
- [Exact arithmetic checks](check.py) and [their output](checks.txt)

With Python 3 and its standard library, run the following in this directory.

~~~sh
python3 -I -B check.py
~~~

Compare standard output with checks.txt. SHA256SUMS covers the seven other files. The checks test constants and finite identities. They do not constitute a formal proof. There is no official Lean verdict for this different potential class.

## Context

[Zhang, Stillinger and Torquato](https://arxiv.org/abs/1403.1159) study rectangular inverse design numerically. [Bétermin, De Luca and Petrache](https://arxiv.org/abs/1907.06105) study the square lattice. The closest Physics Commons comparisons are [FCC](https://github.com/OpenRSI-Foundation/physics-commons/issues/510), [BCC](https://github.com/OpenRSI-Foundation/physics-commons/issues/931), and [triangular order](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981). In particular dyadic tail control, frame transport and inverse-power approximation have precedents. This proof uses angular recognition and two row and column identities for rectangular order.
