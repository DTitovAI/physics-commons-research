# Invariant rotor correlations on a forest of coupled pairs

## Statement

Take any number of pairs of independent reference spins on the unit sphere in dimension $n\ge3$. Write $x_i=\sigma_{i1}\cdot\sigma_{i2}$ for the overlap in pair $i$. Use the exponential weight with exponent

$$
\sum_i b_i x_i+\sum_{e=ij\in T}
\lambda_e (a_{ie}\sigma_{i1}+c_{ie}\sigma_{i2})\cdot
          (a_{je}\sigma_{j1}+c_{je}\sigma_{j2}).
$$

Here $T$ is a forest and all parameters are finite and nonnegative. The coefficients at a pair may differ for every incident edge. Thus the four ordinary pairwise couplings across each link may be any nonnegative matrix of rank at most one. The spin interaction graph itself may contain many cycles.

**Theorem 1.** Any two polynomials in the $x_i$ with nonnegative coefficients have nonnegative covariance, with no degree or interaction-strength restriction. More generally, each polynomial may also contain nonnegative powers of the link observables
$Y_e=(a_{ie}\sigma_{i1}+c_{ie}\sigma_{i2})\cdot(a_{je}\sigma_{j1}+c_{je}\sigma_{j2})$
if the two polynomials use disjoint sets of links. For the latter assertion take $\lambda_e>0$ or pass to the limit.

This is an exclusion class for Problem 64. Rung powers can be odd. There is no assumption that the observables take nonnegative values. General cross-pair dot products and general matrices of couplings between pairs are outside this assertion.

## Reduction to counts

Under the reference measure the $x_i$ have independent common even law $\mu$ on $[-1,1]$. Conditional on the overlaps, the pairs have independent uniformly rotated orientations. The squared length of the vector at the $i$ end of edge $e$ is
$L_{ie}(x)=a_{ie}^2+c_{ie}^2+2a_{ie}c_{ie}x$.
After deleting trivial zero links assume these linear functions are positive in the interior. For fixed overlaps the $Y_e$ have the joint law of
$\sqrt{L_{ie}(x_i)L_{je}(x_j)}\,t_e$
with the $t_e$ independent of each other and of the overlaps, each of law $\mu$. Indeed, condition on all non-leaf pairs. Rotational invariance at a leaf gives exactly this conditional law for its only edge, independently of the orientation at the parent. Remove the leaf and iterate. A zero length gives a deterministic zero.

Put $m_s=\int t^s d\mu(t)$. Odd moments vanish. Expand the exponential on each link and integrate out $t_e$. For the partition function the result is a sum indexed by $k_e\in\mathbb N_0$ with weights
$$
 W(k)=\prod_e\frac{m_{2k_e}\lambda_e^{2k_e}}{(2k_e)!}
       \prod_i Z_i(k),\qquad
 Z_i(k)=\int e^{b_i x}\prod_{e\ni i} L_{ie}(x)^{k_e}\,d\mu(x).
$$
All termwise operations with a fixed monomial are absolutely convergent by boundedness and the exponential series. Write $M_i(p;k)$ for the moment of $x^p$ under the normalized measure in $Z_i$. Inserting $x_i^p$ multiplies that site's weight by $M_i(p;k)$. Inserting $Y_e^s$ multiplies the edge weight by
$D_e(s;k)=(2k_e)_{\underline{s}}/\lambda_e^s$,
zero if $2k_e<s$, where the numerator is the falling factorial. This follows by indexing the total power of $t_e$ by $2k_e$, including the insertion. A link appearing in both observables would instead require a single falling factorial of the combined order.

## A sign check in one variable

For a site measure, conditional on $r=|x|$, the mean of the sign is
$$
 h(r)=\tanh\left(b_i r+\frac12\sum_{e\ni i} k_e
                \log\frac{L_{ie}(r)}{L_{ie}(-r)}\right).
$$
It is increasing and nonnegative. Endpoints can be treated by limits. Thus the conditional mean of every power is nonnegative and increasing in $r$, being $r^p$ for even $p$ and $r^p h(r)$ for odd $p$. The covariance of any two powers conditional on $r$ is zero if either is even, and $r^{p+q}(1-h(r)^2)$ otherwise. Two increasing functions of a real variable have nonnegative covariance by averaging their product of differences over two independent copies. Total covariance now gives
$$
 M_i(p+q;k)\ge M_i(p;k)M_i(q;k).
$$
Incrementing $k_e$ tilts by $L_{ie}$. The change of any moment is the covariance with this affine function divided by its positive mean, hence is nonnegative.

## Association of the counts and conclusion

The ratio $W(k+\mathbf e)/W(k)$ for a unit increment on edge $e$ increases weakly in every *other* coordinate. In fact the local ratios $Z_i(k+\mathbf e)/Z_i(k)$ at its ends are just the means of $L_{ie}$. All edge factors cancel except a function of $k_e$.

For completeness truncate the counts to a finite box. A strictly positive weight with these ratio inequalities makes increasing functions positively correlated. Induct on the number of coordinates. Conditional on the last one, use induction. Increasing this last coordinate by one tilts the remaining law by an increasing ratio, so induction also shows conditional means of increasing functions increase. Apply the one-dimensional covariance inequality to these conditional means. The one-dimensional case starts the induction.

For a monomial $F=\prod_i x_i^{p_i}\prod_e Y_e^{s_e}$ let
$F_*(k)=\prod_i M_i(p_i;k)\prod_e D_e(s_e;k)$.
These are nonnegative increasing functions. For the two monomials in the statement, disjointness of the link insertions and the site inequality give $(FG)_*\ge F_*G_*$. Association in the finite boxes followed by the convergent limit gives
$$
 \mathbb E[FG]=\mathbb E_W[(FG)_*]\ge\mathbb E_W[F_*G_*]
 \ge \mathbb E_W[F_*]\mathbb E_W[G_*]=\mathbb E[F]\mathbb E[G].
$$
Bilinearity finishes the proof. The box here is an auxiliary cutoff on the expansion. The theorem is exact, with no cutoff on the physical model.

### Examples

For a chain of four pairs with equal cross couplings between consecutive pairs and no other bonds, take $n=3$, all twelve couplings equal to $1/32$, and the two end overlaps. This eight-site case lies within the physical limits of the benchmark. The proof works even where direct Taylor certification at affordable order is inconclusive. A smaller test using two coupled pairs with unequal entries and mixed odd and even powers is included in the checks.
