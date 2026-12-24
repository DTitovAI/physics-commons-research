# Flat central fluxes, local phase laws and the cost of the flat constraint

Denis Titov · [Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E11/) · Partial result

## Question and answer

Consider the optional comparison of a compact simply connected cover with a quotient by a finite central subgroup $K$. Must one compare every global flux sector individually to get equality of local measurements? For the positive sum over flat central markings, **no**. A one-sided reflection estimate against the periodic cover suffices. It implies equality on clustering test families and a quantitative phase-law comparison under explicit moment and density assumptions. For an actual faithful quotient Wilson action, an additional local dynamical comparison is still needed.

Let $q=|K|$. A marking puts a central element on every plaquette. Flatness is its cube constraint. All couplings in the finite-lattice statements are bare dimensionless parameters. We average unnormalized integrals and normalize once.

## Statements and full proofs

1. [Theorem 1 · Removing global fluxes](1-flux.md). On a periodic four-dimensional grid with even sides at least four, let $\mu_f$ average all $q^6$ flat fluxes as above and let $\mu_0$ be the untwisted cover expectation. For a lifted local quotient test $F$ in the intersection of three spatial half-slabs and any $u\in\mathbb C$,
   $$
      |\mu_f(F)-u|^8\le c\,\mu_0(R(F-u)),\qquad 1\le c\le q^6 .
   $$
   Here $R$ forms eight separated copies by three site reflections. The sharper intermediate inequality on reflected squares matters for mixed limits.
2. [Theorems 2 and 3 · Continuum tests](2-phases.md). Take mesh to zero before increasing the physical period, then move the cuts apart. Separated clustering of the cover gives the same limiting values for the flat sum. For a mixed cover law under the stated hypotheses every simultaneous flat accumulation functional is represented on that phase space by a probability density bounded by $\lim c$ along a subsequence. No mass gap enters these comparisons.
3. [Theorem 4 · Local defects](3-defects.md). In the independent conditional marking of the periodized cover weight, at $V$ sites the number of cube violations stochastically dominates $3(V-1)$ independent Bernoulli trials with a specified success probability. For SU(3) in the defining representation the penalty for a nontrivial central shift at identity is $3\beta/2$.
4. [Theorem 5 · Exact SU(3) extremum and uniform scales](3-sharp.md). For every coupling, identity links maximize the conditional flat probability and the absolute departure from 1 of the flat probability relative to its zero-coupling value. The logarithm of the maximal relative factor per site is $\beta^6/8+O(\beta^7)$ as $\beta\downarrow0$, uniformly over the periods. At the other end, if $V\to\infty$ and $V e^{-3\beta/2}\to b<\infty$, the maximal flat probability tends to $e^{-12b}$. Both limits concern an explicit auxiliary law. The six-face term also changes at least one local cube expectation at small positive coupling and fixed volume.
5. [Theorem 6 · The actual Wilson endpoints](4-wilson.md). Along an explicit local change of the action, a one-sided bound on integrated covariances transfers a given cover gap to a quotient with quantified loss. This is a sufficient condition. It requires a total family on the receiving vacuum space and uniform control of the rate after the physical limits.

## What remains open

The flat construction with zero discrete theta is only one comparison model. Summing unconstrained marks instead gives a centre-periodized weight, which in general differs from a Wilson action in a specified faithful quotient representation. In particular, suppressing all nonflat marks is not justified by a count of the six fluxes alone. None of the finite-grid estimates establishes the required long-time dynamical bound along the [YM-D15 trajectory](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/). The mass gap on the cover, the physical reconstruction for each group, YM-E11 and PC-141 remain open here.

[Provenance, references and reproduction](README.md) · [Internal checks and failure cases](audit.md)
