# Scope and adversarial checks

The two questions in [the statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002821/) use a single hypothesis, an absolute chord error $C n^{-2/3}$. Dividing by $a_n$ turns it into $O(n^{-1/6})$, sufficient in both §§3 and 6 of [the proof](proof.md). The root is an original site. The rotation may depend on it. Positions are matched with vanishing positional error, allowing partners across a window edge. No common global orientation or exact equality of counts on a disk boundary through a lattice site is asserted.

## Attempts to break the argument

* A saturated extension could hide holes. The entire extension has at most $O(n\epsilon_n+1)$ new sites by (2), and the roots within any fixed distance of these sites are still negligible. Degenerate Voronoi vertices need no arbitrary triangulation. The simple dual graph with only shared edges suffices.
* A near-hexagonal cell may seem compatible with a wrong neighboring orientation. In the limit the shared direction fixes the set of six directions at the next site. Positive separation bounds local counts and the covering radius rules out extra sites. No quantitative orientation estimate over distances growing with $n$ is used.
* A sparse set of bad sites could spoil a logarithmically divergent energy average. The cap estimate (3) applies even at such sites. Its boundary error integrates to $O(\sqrt h+h)$ on $(0,h)$, and the density error costs $O((\epsilon_n+1/n)(1+\log n))$. A cap bound with a fixed coefficient larger than one would fail here.
* The minimum need not satisfy the separation assumption. In the lower bound (4), image errors scale like the square of the occupancy. They are absorbed by the in-square energy before averaging. The Gaussian positive-definiteness bound retains the self term at small inverse scales.
* A hole of relative area comparable to $1/\log n$ tests the difference between the two claims. With $m=n+\lfloor bn/\log n\rfloor$, a sufficient finite-size condition for §7 is $C m^{-1/6}\le b/(2\log n)$, since $(1+x)^{-1/2}\ge1-x/2$ for $x\ge0$. It holds eventually for any fixed $C,b>0$. The first numerical check used it prematurely. The failing case remains as a negative control. The integrated gain is $(q/(16m))\pi(\log n)/2+o(1)$ before division by $4\pi$, giving $b/128$.

## Comparison and reproducibility

The minimum-value calculation is a separate question. Compare [#1249](https://github.com/OpenRSI-Foundation/physics-commons/issues/1249) and [Next-order Riesz and logarithmic energy on spheres](https://raw.githubusercontent.com/KitaKen1/riesz-energy-spheres/d539850b0e90165c6a51d5e01f88c71dce2f69ea/PDF/riesz-energy-spheres.pdf). This submission treats the implication for arbitrary near-best-separated sequences, including the borderline loss construction. It uses the cited planar Gaussian theorem. The two submissions PC-2821 and PC-9153 share lemma (P) and its proof, included in full in each.

The [finite checks](check.py) exercise the geometry, theta normalization, ordered counting and cap inequalities. None certifies a thermodynamic limit. This is an internal review. The status of novelty and the mathematical argument require external assessment.
