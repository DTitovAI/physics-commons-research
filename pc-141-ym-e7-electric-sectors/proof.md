# Electric flux and physical transfer for YM-E7

**Partial result on [PC-141, block YM-E7](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E7/).** The estimates below separate the neutral and electric obstructions to a physical gap. They do not give a regulator-independent positive gap on the four-dimensional Yang–Mills family. All references to the physical limits take the mesh to zero before sending the physical volume to infinity, on one chosen family as specified by [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/).

## Main theorem on a spatial cube

Use periodic Wilson transfer with a faithful unitary action at positive coupling and with gauge projection at vertices. At spacing $a$ and temporal stride $n$ write $T$ for the transfer normalized by its top eigenvalue. The operator $I-T^n$ has full vacuum-complement gap $D_*$, gap $g$ on the neutral vacuum complement, and least value $d_1$ on one chosen axial electric character of $SU(3)$. Neutral means fixed by all three spatial center shifts. In the following claims the group is $SU(3)$.

1. At every regulator,
$$
 \min(g/16,d_1/8)\le D_*\le\min(g,d_1).
$$
Thus, for $n=\lceil\tau/a\rceil$ at fixed physical $\tau>0$, a uniform positive neutral estimate and a uniform bound in just one charged character are necessary and sufficient. Both are still required. The statement on a rectangle uses all three axes.
2. Along any sequence with $D_*/g\to0$, eventually precisely 27 levels counting multiplicities lie below $g/9$, one per character, including the vacuum. There are three possibly coinciding nonvacuum energies, counted in groups of 6, 12 and 8. If the energies relative to the first converge to $1,x,y$, then
$$
 y\ge3/4,\qquad 3x\ge2y,\qquad 3x\le3+y .
$$
This also holds for logarithmic energies. The constraints are sharp among abstract reversible transfers with the same symmetries. The proof gives compatible labels with a limiting finite-state dynamics.
3. At fixed lattice shape for defining $SU(3)$, every nontrivial electric seam twist has a partition sum smaller than the untwisted one by a factor asymptotic to a positive explicit constant times $b^{-4}$ as the unnormalized Wilson coupling $b$ grows. This yields asymptotically equal thermal weights in all 27 sectors. This assertion needs no assumption about $D_*/g$. It concerns different limits from the preceding one.

## Proof and extensions

* [1. Finite Hilbert space, logarithm and charge selection](1-sectors.md). Equations (1)–(2) also give a prime-order list for general finite centers. In the binary case the two types are essential under the abstract symmetry assumptions.
* [2. Testing label changes on Wilson slabs](2-tests.md). Equations (3)–(7) give a necessary and sufficient criterion with an explicit return period. The infimum ranges over all equivariant partitions.
* [3. The 27 levels, limiting jump rates and sharp examples](3-spectrum.md). Equations (8)–(10) require no regularity of eigenvectors beyond their square integrability.
* [4. Uniform-in-shape bounds up to exponential volume factors](4-twists.md). Equations (11)–(15) include the untwisted power for every compact connected simple group of dimension greater than three.
* [5. Fixed-size leading constants](5-coefficients.md). Equations (16)–(17) identify the tree and twisted Laplacian determinants.
* [6. Separate local target for central quotients](6-local.md). Equations (18)–(19) give an equivalent spectral test on a supplied continuum-total family and an optimal-order bound on slow spectral weight. No equality with the cover theory is assumed.
* [7. Adjacent-period ratios](7-ratios.md). Equation (20) separates neutral and charged energies at chosen resolution without optimizing a partition.

The open input is a uniform lower bound on both physical rates on the matched tori, or the local test for every member of the requisite family for the quotient target. The conditional 27-level alternative does not exclude collapse. The fixed-size asymptotics give no assertion on this input. See [audit](audit.md) and [sources and reproduction](README.md).
