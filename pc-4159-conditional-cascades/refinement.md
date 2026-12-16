# How much variation can remain after successive row conditionings?

This extension of [the main theorem](proof.md) gives a quantitative restriction if the first exact-label experiment retains additional structure. It is not an assumption that the question permits changing the conditioning.

Start with $\mathcal S_0=\sigma(J)$ on the original law of $(J,\Gamma)$. Given $\mathcal S_i$ draw two states independently conditional on it, and define $\mathcal S_{i+1}$ by adjoining the row of the total Gibbs overlap kernel in **this** experiment. Concretely use (F3) of [fibres.md](fibres.md) with the current conditional kernel in place of $\kappa_J$. In particular $\mathcal S_1$ is the exact label of the question, including $J$. Put
$$
 m_{X,i}=\mathbb E[\Gamma(\sigma_X)\mid\mathcal S_i],\qquad
 a_i=\sum_X a_X\,\mathbb E m_{X,i}^2,\qquad
 v_i={\rm Var}\,Q(\Gamma_1,\Gamma_2)
$$
where the last quantity uses the $i$th experiment with common $\mathcal S_i$, averaged also over $\mathcal S_i$.

**Claim.** All these experiments have the block factorization in the main theorem, with the same internal laws, and
$$
   0\le a_i\le l,\qquad
   v_i\le 2(a_{i+1}-a_i),\qquad
   \sum_{i=1}^\infty v_i\le 2(l-a_1).                     \tag{R}
$$
Here $a_1=a$ in [diagonal.md](diagonal.md). In particular the residual cross variability vanishes in mean square in the limit of the sequence of numerical laws (the mean converges and the variance tends to zero). This does not justify taking an exact infinite-label joining by weak convergence.

### Iteration of the noise lemma

By induction the current information is transported under translations and every finite shift and satisfies (F2). Its row extension transports because (F1) gives thermal constancy for the current independent pair. In differentiating a newly adjoined coordinate, the bound is now $kt\|\overline V_{\mathcal S_i'}\|_{\rm op}^{1/2}$. The mean square tends to zero by (F1) at the current stage and the TV estimate on shifted pairs. Products with the existing information satisfy (F2) by the two-copy variance estimate. Density completes the induction. There is no need for a choice of coordinates shared by all the new vector representations. The proof in [pressure.md](pressure.md) and the extremality argument in [proof.md](proof.md) use only these properties. In particular the conditional mean of the cross entry is deterministic, and equals $a_i$ by stationarity. It is at most $l$ by the floor bound.

### Increment estimate

In the $i$th joining set $U_b=u_{\Gamma_b,N}$ as in [diagonal.md](diagonal.md), $m=\mathbb E[U_b\mid\mathcal S_i]$ and $p_b=\mathbb E[U_b\mid\mathcal S_{i+1}^{(b)}]$, where the superscript denotes the individual row extension. Conditional on the shared information these extensions are independent. The limiting kernel value is measurable from the two extensions together. Indeed it is measurable given the first row and the second full state (expand the row in a countable dense family in the conditional $L^2$ space), and symmetrically for the other state. The two conditional projections onto the row spaces in the two variables commute by conditional independence, so applying both retains the kernel. For the row expansion one can use least squares on the first $k$ functions in (F3), with a pseudoinverse of the measurable Gram matrix, then take the $L^2$ limit.

The bounded empirical products $U_1\cdot U_2$ converge to that kernel in $L^2$. Therefore their projections $p_1\cdot p_2$ converge to it, and $\|m\|^2$ converges to the deterministic conditional mean. Conditional on $\mathcal S_i$, write $W={\rm Cov}(p_b\mid\mathcal S_i)$. The conditional variance of $p_1\cdot p_2$ is bounded by
$$
 {\rm tr}(W^2)+2m^\top Wm
 \le {\rm tr}(W)\left({\rm tr}(W)+2\|m\|^2\right)
 \le 2\,{\rm tr}(W)
$$
since $\|p_b\|\le1$. By stationarity and orthogonal projection $\mathbb E\,{\rm tr}(W)=a_{i+1}-a_i$ at *each* window size. Taking the limit proves (R). The total of these costs is bounded even if a large number of distinct levels occur.

### Exact stabilization after countably many refinements

One can continue at countable limit ordinals by adjoining the union of all preceding information and completing modulo null sets. This is countably generated modulo null sets, the preceding transformations still act invertibly, and (F2) follows by $L^2$ approximation from earlier stages and TV comparison. Thus the same proofs apply at each countable stage. If the cross kernel is nonconstant, the increment bound forces a strict increase in $a_i$. The procedure must reach zero cross variance at some countable ordinal. Otherwise every countable successor interval would contain a distinct rational between its endpoint values, impossible since there are uncountably many such successors. This uses statements modulo null sets at each countable stage and selects one countable stopping stage, with no uncountable intersection of full-probability sets. Zero total variance implies constant cross entries for all shapes by (D). At that stage the row adds no information.

This argument bounds the cost of further structure but not its depth by one. It applies to conditioned independent sampling, and it says nothing about physical realization of any particular depth in an Ising model.
