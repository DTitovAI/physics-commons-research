# 2. A conditional exponential moment at surface entropy cost

Work in any finite Wilson box containing the indicated buffer in its interior, or under a Gibbs specification on the full lattice. Conditioning outside a cube includes its surface links. Inside the cube the only terms changing are its own plaquettes. Use $B_D=[-D,D]^3$ around an arbitrary vertex, and a grid of side d through that vertex. All capital radii here are multiples of d. Let
$$
 E_D=\sum_{p\subset B_D}d_p,\quad
 Q_D=\sum_{c\subset B_D}\min_{\partial c\ {\rm fixed}} E_c,\quad
 X_D=Q_D+E_D/d .
$$
The cell minima use the actual links on every cell boundary and vary the interiors only. They are continuous functions of those boundary data by compactness. The point of the half weight in [part 1](1-cell.md) is
$$
 E_D=\sum_c E_c+\tfrac12 E_{\partial D},\qquad E_{\partial D}\le 2Q_D ,
 \tag{8}
$$
where $E_{\partial D}$ is the full surface energy. Thus $X_D$ is monotone along these nested cubes. Replacing every interior by a minimizer gives one field $\widehat U$ on $B_D$ with energy at most $2Q_D$. By (2) the original field can be brought by a single vertex gauge, identity on every grid surface, within squared link distance $C d^2 E_D$ of $\widehat U$ on links transverse to any one chosen axis. These replacements are only comparison fields.

**Claim.** Under the conditions of (1), for $R\ge M_0 d$ and $0\le\lambda\le c\beta$,
$$
 \mathbb E[e^{\lambda X_R}\mid {\rm outside}\ B_{2R^2}]
 \le \exp\left[C\lambda\left(\frac1R+
              \frac{R^3(1+d^{-2}\log\beta)}{\beta d}\right)\right].
 \tag{9}
$$
Here $M_0$ is a sufficiently large numerical constant.

## First compare to an optimum for the whole cube

Write $m_D^*$ for the minimum of $E_D$ given the outer surface alone. For fixed grid-surface links, every other link belongs to exactly one cell and the interiors integrate independently. With a small absolute $\delta>0$ the numerator for $e^{\delta\beta X_D}$ uses $\gamma=\beta(1-\delta/d)$ and factors $e^{\delta\beta m_c}$. The upper bound of (1) absorbs those factors and the remaining outer surface factor is at most 1. Thus the numerator is at most
$G^{(2D/d)^3}\exp(CD^3/d)$.

In this numerator retain also a factor $\exp(-c\beta\sum m_c)$ by choosing $\delta$ strictly below the upper comparison coefficient. Write $l=2D/d$. The sum of the minima dominates the total surface energy on the $f=3(l-1)l^2$ **internal coarse faces**, counting each once. Condition on the coarse edges. On each such face choose a spanning tree of the dual graph of its $d^2$ plaquettes, using only internal face links. Drop the root plaquette. The other $d^2-1$ plaquettes have independent Haar products under the reference measure after fixing the non-tree links. To see this, assign to each nonroot square the link dual to the edge to its parent. Its plaquette product contains this link and only child links among the other assigned variables. The change to plaquette products in postorder is triangular and Haar preserving. Distinct face interiors are disjoint. We may therefore multiply the preceding upper bound by $(C\beta^{-3/2})^{f(d^2-1)}$.

For the denominator use a forest on the grid surfaces rooted at fixed vertices. On each internal coarse edge fix the first $d-1$ links by gauges on its interior vertices. Leave all coarse vertices fixed. On each internal face use lines in one horizontal direction from one rim to fix $(d-1)^2$ links by gauges on its strictly interior vertices. All links fixed this way can be set to their given whole-cube minimizing values. Gauges on internal vertices preserve the integral and all exterior pins, by the same conditional translation argument as in part 1. Each face leaves $2d(d-1)-(d-1)^2=d^2-1$ internal links. Each of the $e=3l(l-1)^2$ internal coarse edges leaves one link. Thus the remaining number is exactly $N=f(d^2-1)+e$.

Restrict these N links to distance $\beta^{-1/2}$ of their minimizing values, of total volume at least $(c\beta^{-3/2})^N$. Filling the cell interiors by the original minimizing trial field gives
$\sum m_c+E_{\partial D}/2\le 2m_D^*+CN/\beta$
since only plaquettes incident to the N perturbed links can change. Apply the lower estimate (1). The factors G cancel exactly, as do all face powers of $\beta$. The logarithmic cost is at most $C(D^3/d+(D/d)^3\log\beta)$ in addition to $C\beta m_D^*$, as the remaining $e$ powers occur only on coarse edges. Markov's inequality now gives, conditionally on any outer links, with failure probability at most $e^{-t}$ for $t\ge0$,
$$
 X_D\le C_2\left(m_D^*+\frac{D^3(1+d^{-2}\log\beta)}{\beta d}+\frac t\beta\right).
 \tag{10}
$$

## An adaptive surface with matching pins

We use the lattice extension lemma (10) of [Huai-Ming Yu, section 4](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C2/proof.md). Its input is an arbitrary SU(2) field on the six faces of the radius-r cube, edges included. At integer $1\le w\le r/4$ a fill has energy at most $C(r^2/w^3+w E_{\partial r})$ and keeps precisely the prescribed surface. Only this fixed-boundary lemma is imported here. The cell estimates and the following use of a nonaligned shell are separate.

First enforce (10) simultaneously for every aligned D between R and $2R$, replacing t by $t+\log(3R)$. The failure probability is still at most $e^{-t}$ conditionally on the exterior of $B_{2R}$ by the tower property. Minimize in all cells of $B_{2R}$ to get $\widehat U$. At each integer $r\in[R,3R/2]$ take $D=d\lceil r/d\rceil$ and keep $\widehat U$ in the closed strip up to D, including the two surfaces. Its outer links agree with the actual links because D is aligned. Fill inside r using the lemma with $w=\lfloor\epsilon R\rfloor$, $0<\epsilon<1/8$. A unit plaquette either lies inside the smaller cube or has all vertices on or outside its boundary. Counting the shared surface twice is an upper bound.

On averaging over r the surfaces have multiplicity at most one and strip plaquettes have multiplicity at most $d+1$. Thus some D satisfies
$$
 m_D^*\le C_\epsilon/R+C(\epsilon+d/R) Q_{2R}.
$$
Choose $\epsilon$ sufficiently small, then $M_0$ large enough that the coefficient after multiplication by $C_2$ is at most $2^{-8}$. Since $X_R\le X_D$ we get
$$
 X_R\le 2^{-8}X_{2R}+
 C\left(\frac1R+\frac{R^3(1+d^{-2}\log\beta)}{\beta d}+\frac t\beta\right).
 \tag{11}
$$
The volume term absorbs the logarithm from simultaneous selection. The order of selection matters because the minimizing radius can use the interior configuration.

## Stop at a deterministic buffer

Apply (11) at $2^jR$, $0\le j<J=\lceil\log_2 R\rceil$, with parameter $t+(j+1)\log 2$. The union bound applies also conditionally on the exterior of $B_{2R^2}$. The terminal deterministic cost is at most $C2^{-8J}(2^J R)^3\le C/R^2$. All error series converge geometrically. We obtain $X_R\le C(1/R+R^3(1+d^{-2}\log\beta)/(\beta d))+Ct/\beta$ except on conditional probability at most $e^{-t}$. Integration gives (9), since $(1-C\lambda/\beta)^{-1}\le e^{2C\lambda/\beta}$ for $C\lambda/\beta\le1/2$ and the scale in parentheses is at least $1/\beta$.
