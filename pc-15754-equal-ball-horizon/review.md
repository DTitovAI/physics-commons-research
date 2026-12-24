# Scope and internal checks

## Prior work and the question answered

[Dettmann, Open problem 2](https://arxiv.org/pdf/1402.7010#page=5) asks for an explicit periodic arrangement of identical non-overlapping spheres with bounded free flights. [Eslami](https://arxiv.org/abs/2611.25175) describes a three-dimensional construction with several radii. [Nándori and Tóth](https://arxiv.org/abs/2612.15017) describe equal-radius examples in three dimensions and a four-dimensional example with different radii. They credit earlier existence results to Böröczky and Tardos and to Henk and Zong. Those historical statements are attributed to their account. No prior existence theorem is used in the proof.

The target here is the explicit equal-radius construction in each remaining dimension, as posed in [PC-15754](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15754). The same formula works from dimension two. The price is very high multiplicity in a period cell. In dimension four the count has 186 decimal digits. The construction does not compete with small examples on cell size. Related work on [dense forests](https://arxiv.org/abs/1907.03501) concerns visibility at arbitrarily small radii for the same point set. Our assertion uses one radius determined by the dimension.

## Checks aimed at breaking the proof

* **Every translated copy.** Work in the covering space. For indices with equal residues the centres differ by a lattice vector. For indices with different residues apply the separation bound to every shift of one index by $Mk$. This rules out collisions across a cell wall.
* **Folds and stationary points.** If a line stays on a folding plane, the corresponding coordinate is constant and contributes zero to the leading coefficient. All remaining coordinates still contribute the full squared speed. Simultaneous crossings reduce the piece count. The oscillatory integral estimate takes absolute values after integrating each piece and requires no lower bound on the first derivative.
* **Frequency cancellation.** The critical digit size is $B-1$, and the highest possible lower-order cancellation leaves one unit. With the forbidden digit $-B$ the frequency $(-B,1,0,\ldots)$ would kill the quadratic coefficient. This is why the extra frequency from the sine square is included in choosing $B$.
* **Location of a hit.** Alternatively the map $y\mapsto (z-D h(y))/M$ has contraction factor at most $R/M$. Its fixed point is within $1/[8M(1-R/M)]$ of a near-hit $x$ by the residual estimate. The listed first iterate starting from $z/M$ lies within $R^2/(4M^2)$ of that fixed point, since the fixed point differs from $z/M$ by at most $R/(4M)$. Even the sum $1/(7M)+1/(32M)$ is below $1/(4M)$. The direct estimate in the proof is sharper.
* **Robustness.** Moving each lifted centre by at most $1/(32M)$ still gives separation at least $13/(16M)$ and a hit distance below $13/(64M)$ on every unit segment. Thus the result has room on both sides of the radius choice.

These are internal checks. The mathematical proof covers every dimension and direction. The accompanying program tests finite identities and examples, and does not enumerate all centres or certify all lines by sampling.
