# 2. A uniform local energy bound in four dimensions

Use $E=\sum_p(3-\operatorname{ReTr}U_p)$ as in [part 1](1-fill.md). The reference is independent probability Haar on positive links. Weight by $\exp(-bE)$, $b\ge1$, equivalently Wilson coefficient $\beta_W=3b$ on normalized real traces. Write $B_D=[-D,D]^4$ around any lattice vertex. Outside a box includes its surface links. Fixing them leaves only complete plaquettes of the box contributing to the interior conditional law.

**Claim.** There exist absolute constants $c,C>0$ such that for all integers $R\ge1$ and $0\le\lambda\le cb$,
$$
 \mathbb E[\exp(\lambda E(B_R))\mid\text{outside }B_{2R^2}]
 \le \exp\{C\lambda(1+R^4/b)\}.                                  \tag{2}
$$
This holds in any infinite-volume Gibbs state, or within any box containing the buffer, conditionally on any choice of outer pins. The proof uses an adaptation of the shell strategy in [Yu, section 5](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C2/proof.md). Here the optimal filling cost has scale degree zero and the ridges must be averaged separately.

## Fixed boundary

For a rectangular A as in (1) write $m_A$ for the minimum energy with its boundary links fixed. We first show, with conditional failure probability at most $e^{-v}$, $v\ge0$,
$$
 E(A)\le C_0(m_A+r^4/b+v/b).                                    \tag{3}
$$
Pin the surface without changing its gauges. In the last coordinate direction remove all but the last vertical link in each strictly interior column by vertex gauges, starting at the bottom, leaving the top endpoint unchanged. This is a forest change of variables. Given the eliminated variables the remaining links undergo fixed left and right multiplication, preserving product Haar. Boundary columns retain their original values. Denote by M the number of remaining free links, at most $Cr^4$.

In the partition function with parameter $b/2$ keep only the following M plaquettes. For each free transverse link use its vertical strip immediately below, in increasing order of height. The two vertical links in this plaquette are already known, including possible pinned ones. For each last vertical link use the top strip square to its left in the first coordinate direction. Order these squares outward from the low side. The transverse links are then known, as are the previous verticals. Each selected product therefore introduces exactly one new variable, possibly inverted, and the transformation preserves product Haar. Hence
$$
 Z_A(b/2)\le (C b^{-4})^M,\qquad
 Z_A(b)\ge (c b^{-4})^M e^{-2b m_A-CM}.
$$
For the upper bound integrate a single deficit, quadratic in a chart of dimension eight near identity, strictly positive on the compact complement. For the lower bound restrict every remaining link within $b^{-1/2}$ of the corresponding value in a forest-fixed minimizing fill. Each small ball has volume at least $cb^{-4}$. Each link affects at most six squares, so the chord triangle inequality bounds E there by $2m_A+CM/b$. These arguments do not require small boundary data. The ratio bounds the moment at $b/2$, giving (3).

## Independent face positions

For sufficiently large integer R choose **eight** distances to the faces of A in $[R,\lfloor3R/2\rfloor]$ independently and uniformly. First enforce (3) for every such rectangle simultaneously, with $v+8\log(2R)$ in place of v, by conditioning on each surface and taking the union bound conditional on the exterior of $B_{2R}$. Only after this step choose a favorable rectangle for the actual field.

A given plaquette is on a face with probability at most $C/R$, and on a ridge with probability at most $C/R^2$, since the latter pins two different coordinates. Thus averaging the right side of (1) at the largest dyadic $s\le\epsilon R$ gives a rectangle with
$$
 m_A\le C_\epsilon+C(\epsilon+\epsilon^2) E(B_{2R}).
$$
Take $\epsilon\le1/16$ small enough that the coefficient after multiplication by $C_0$ is at most $2^{-10}$. Since $B_R\subset A$, on the simultaneous event
$$
 E(B_R)\le2^{-10} E(B_{2R})+C(1+R^4/b+v/b).                     \tag{4}
$$
Finitely many bounded R are harmless by the deterministic energy bound.

Use (4) at $2^jR$ for $0\le j<J=\lceil\log_2 R\rceil$, replacing v by $v+(j+1)\log2$. The conditional union bound remains valid given the exterior of $B_{2R^2}$. The final term is at most $C2^{-10J}(2^J R)^4\le C$ and all sums converge geometrically. We obtain $E(B_R)\le C(1+R^4/b+v/b)$ with failure probability at most $e^{-v}$. Integrating that tail and using $1/(1-C\lambda/b)\le e^{2C\lambda/b}$ at small $\lambda/b$ proves (2).

## Two consequences

For $L=\lfloor b^{1/4}\rfloor$ the energy of any radius $O(L)$ box has bounded mean with the indicated buffer. In a state invariant along a specified time direction, the expectation of **each** fixed plaquette deficit is then at most $C/L$ by summing L translates through such a box. Without this invariance a pointwise $C/L$ estimate need not follow from (2). In that case we use the accumulation over a whole part of a loop and the conditional exponential bound itself.
