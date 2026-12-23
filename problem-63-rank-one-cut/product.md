# An explicit Rayleigh gap for forests on a complete graph with product activities

Scott Schubr, [*Stable stars, rank-one replacement and negative edge correlation in random forests*, first edition, 20 November 2026](https://doi.org/10.5281/zenodo.24404885), [second edition, 16 December 2026](https://doi.org/10.5281/zenodo.25314130) (LO-2026-0160), also [LO-2026-0158](https://doi.org/10.5281/zenodo.24472576), has priority for the replacement and overlapping signs. The [curator's comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/5208#issuecomment-7981598475) identifies Corollary 4.1 and Theorem 4.2 for exact rank-one replacement, Theorems 2.2 and 3.1 for incident-edge nonpositivity on arbitrary positively weighted graphs and strictness exactly on a common cycle, and Theorem 6.1 via Theorem 5.3 for strict negativity on product-weighted complete graphs. Equation (20) there gives a different lower bound. The contributions here are the direct determinant and differentiation proof without Grassmann variables, the short spectral decomposition for four terminals, and the explicit quantitative bounds in the disjoint and adjacent cases below. No priority for those sign results is claimed.

This update records priority after the original derivation. The cut-off for mathematical inputs is 10 November 2026. The December issue statements, the bibliographic records and the curator's theorem references are used here to compare scope only. The proof does not invoke the later papers or later Commons results.

## Result and limits

Give every vertex $i$ a mass $x_i>0$ and every edge $ij$ activity $x_i x_j$. The two tested edges $e,f$ can instead have **arbitrary** positive activities. Include each unrooted forest once, with weight equal to the product of its edge activities. Write $F$ for the sum of weights, and use subscripts for partial derivatives in the independent edge activities before specialization. Then

$$
\Delta=F_eF_f-FF_{ef}>0,\qquad
\operatorname{Cov}(1_e,1_f)=-w_e w_f\Delta/F^2<0.
$$

We give quantitative lower bounds for $\Delta$ below, for every size, with repeated and unequal masses allowed. This excludes a family of counterexamples to [Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation). It does not settle general graphs or arbitrary activities on all the other edges. The product examples are checked in [verify.py](verify.py). The main control belongs to the larger class in [the main proof](proof.md).

## Forest polynomial

By multiaffinity, $\Delta$ is independent of $w_e,w_f$ (expand $F$ in these two variables). It suffices to evaluate at product activities. The derivative $F_e$ merges the two endpoint masses by addition. Indeed, contracting a required edge and discarding its activity leaves parallel choices to a third site with total activity $(x_i+x_j)x_k$. A second required edge contracts in the same manner. Two distinct edges in the initial simple graph always form a forest.

Set $S=\sum_i x_i$, $P(u)=\prod_i(1+x_i u)$ and define the linear functional $H_S$ by
$H_S(u^j)=\mathrm{He}_j(S)$ with generating function $\exp(St-t^2/2)$. In particular
$H_S((u-S)h)=-H_S(h')$ and $H_S(uh)=(S-\partial_S)H_S(h)$ for a fixed polynomial $h$.
Define $L_S(1)=1,\ L_S(u)=0,\ L_S(u^j)=\mathrm{He}_{j-2}(S)$ for $j\ge2$. We claim

$$F=L_S(P).$$

Mark each component either at one vertex with sign $+$ or at one edge with sign $-$. The signed multiplicity of a tree is one. Marked edges form a matching. Delete those edges and treat their endpoints as prescribed roots. Each other component has one marked root. For a fixed matching, write $U$ for the remaining vertices. The sum over the rooted forests is the principal minor on $U$ of
$I+S\operatorname{diag}(x)-xx^\top$. This follows by adjoining a sink with unit edges to the optional roots and applying the rooted matrix-tree formula with the sink and the prescribed endpoints as roots. Restoring the matching glues distinct rooted trees and creates no cycle.

Expanding this minor by the diagonal and rank-one terms gives
$\prod_{i\in U}(1+Sx_i)-\sum_{i\in U}x_i^2\prod_{j\in U\setminus i}(1+Sx_j)$.
Summing with signed matching weights gives
$H_S(P-\sum_i x_i^2P_{-i})$, where a minus subscript omits a factor. Indeed $H_S$ replaces products of $u$ by the sum over pairings of some of the factors, with $-1$ per pair and $S$ per singleton, by the generating function. Write $P=1+Su+u^2B$. Then $u\sum_i x_i^2P_{-i}=SP-P'$. Substitution and the identity for $H_S((u-S)uB)$ give $F=1+H_S(B)$, as claimed.

## A one-variable estimate

Remove the distinct endpoints of the two test edges. Let $P_0$ be the product for the remaining vertices, $R$ the sum of their masses, and $t=S-R>0$ the sum of the removed masses. Vary $S$ with this residual list fixed. Put

$$
Q=H_S(P_0),\quad A=L_S((1+tu)P_0),\quad
b=S-Q'/Q,\quad d=b',\quad D=A/Q .
$$

Here $A$ counts the forest after merging **all** the removed vertices into one. We need

$$
Q>0,\quad b\ge t,\quad d\ge1,\qquad 0<D<t/b+1/b^2. \tag{1}
$$

Adding a mass $m$ to a list changes its polynomial $q=H_S(P_{\rm list})$ to $(1+mS)q-mq'$. Starting from 1, these polynomials have only simple real zeros. At the zeros of $q$ the new polynomial has the alternating signs of $-q'$, with one additional root on each outer interval for positive degree, by the leading term. The first step is linear.

For $S$ at least the total mass of any list, its polynomial is positive and its logarithmic derivative is at most the total mass. Prove this simultaneously by induction. For each single deletion $i$ the recurrence gives $q/q_{-i}=1+x_i(S-q_{-i}'/q_{-i})\ge1$. Also $q'=\sum_i x_i q_{-i}$, by differentiating Hermite polynomials. This proves the induction including the empty list. Real roots now give $(\log Q)''\le0$ on $[S,\infty)$, hence the first three bounds.

For the last one, $(S-\partial_S)A=tQ$. In detail,
$(S-\partial_S)L_S(P_0)=L_S(uP_0)+S-R$ and
$(S-\partial_S)L_S(uP_0)=Q-1$.
The derivative of $t$ cancels $L_S(uP_0)$. Integrating with the Gaussian factor and using polynomial growth at infinity gives

$$
D=\int_0^\infty (t+v)e^{-Sv-v^2/2}\frac{Q(S+v)}{Q(S)}\,dv
<\int_0^\infty (t+v)e^{-bv}\,dv .
$$

Indeed log concavity bounds the ratio by $\exp(v Q'/Q)$ and the Gaussian factor yields strictness. This proves (1). The next two moments satisfy
$L_S(u^3P_0)=bQ$ and $L_S(u^4P_0)=(b^2-d)Q$.

## Disjoint edges

Write the masses as $p,q$ on $e$ and $r,s$ on $f$, with $X=p+q,\ Y=r+s,\ t=X+Y$. Splitting the collapsed factor $1+Xu$ into the two factors adds $pq\,u^2$. Splitting the other adds $rs\,u^2$. Consequently, with $C=A+XYQ$,

$$
\begin{aligned}
F_{ef}&=C,\\
F_e&=C+rsQ(1+Xb),\qquad F_f=C+pqQ(1+Yb),\\
F&=F_e+F_f-C+pqrsQ(b^2-d).
\end{aligned}
$$

It follows from (1) that

$$
\frac{\Delta}{pqrsQ^2}=1+tb-Db^2+(D+XY)d>D+XY.
$$

Thus $\Delta>pqrs\,Q F_{ef}$.

## Adjacent edges

Write the common mass as $p$ and the other two as $q,r$, with $t=p+q+r$. Then $F_{ef}=A$, $F_e=A+(p+q)rQ$, $F_f=A+(p+r)qQ$ and $F=A+(pq+pr+qr)Q+pqr bQ$. Hence

$$
\frac{\Delta}{qrQ^2}=qr+pt+D(1-pb)>qr.
$$

If $pb\le1$ this is immediate. Otherwise (1) bounds $pt+D(1-pb)$ below by $(t-p)/b+1/b^2>0$. Thus $\Delta>q^2r^2Q^2$. Both gap inequalities concern derivatives and therefore survive the two arbitrary changes in activities stated at the start.
