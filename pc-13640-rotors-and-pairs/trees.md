# A second regime at arbitrary temperature

**Theorem.** Let the vertices of a finite forest carry disjoint pairs of uniform spins $u_i,v_i\in S^3$ and write $x_i=u_i\cdot v_i$. Take the log density up to a constant to be
$$
 \sum_i h_i x_i+\sum_{ij\in E}J_{ij}
  (a_{ij}u_i+b_{ij}v_i)\cdot(a_{ji}u_j+b_{ji}v_j).
$$
All displayed parameters are finite and nonnegative. Different neighbors of a pair can use different linear combinations. Then for all nonnegative integer lists $p,q$,
$$
       {\rm Cov}\left(\prod_i x_i^{p_i},\prod_i x_i^{q_i}\right)\ge0.
$$
This includes non-outerplanar interaction graphs. Even one edge with positive coefficients and both internal couplings gives a complete graph on four spins. The four cross couplings have rank one as a two-by-two matrix. Measured overlaps must be internal to the pairs. The proof also works in any spin dimension at least two.

## 1. Remove directions, retaining the angles

Under the reference measure the $x_i$ are independent with symmetric cosine law $\nu$. Conditional on them, the orientations of the pairs are independent and rotation invariant. For the incidence $i\to j$ set $L_{ij}(x)=a_{ij}^2+b_{ij}^2+2a_{ij}b_{ij}x$. This is a nonnegative increasing affine function $A+Bx$ with $A\ge B\ge0$. Drop zero interactions and identically zero incidences along with their edges.

Integrate out a leaf orientation conditional on its angle. The resulting factor depends only on its own and its parent's angles and is
$$
 \int e^{J_{ij}\sqrt{L_{ij}(x_i)L_{ji}(x_j)}z}\,\nu(dz)
    =\sum_{n=0}^\infty \frac{J_{ij}^{2n}\nu(z^{2n})}{(2n)!}
                 L_{ij}(x_i)^n L_{ji}(x_j)^n.
$$
Thus at the next leaf there is again no directional weight from its descendants. Removing leaves proves the product of these formulas exactly. Every term is nonnegative and the series converge uniformly on the angle domains for fixed couplings.

## 2. The one-angle inequalities

Given the resulting edge labels $n_e$, the angles are independent with laws proportional to
$$
             e^{hx}\prod_k (A_k+B_k x)^{n_k}\nu(dx).
$$
Every power has nonnegative mean, and the covariance of any two powers is nonnegative. To see this, condition on $r=|x|$. The mean of the sign is
$$
      \tanh\left(hr+\sum_k n_k\,\mathrm{arctanh}(B_k r/A_k)\right).
$$
This is nonnegative and increasing, with endpoints interpreted by limits. The conditional mean of a power is $r^p$ for an even power and $r^p$ times this sign mean for an odd one. Both are increasing and nonnegative. Conditional covariance is zero if either power is even and nonnegative for two odd powers by the common sign. The covariance of conditional means is nonnegative by the scalar increasing-functions inequality, obtained by using two independent copies of $r$.

Consequently increasing a label by one increases each power mean weakly, because it multiplies the weight by $A+Bx$ and the difference in means is the covariance with this factor divided by its mean. All normalizing integrals are strictly positive.

## 3. The labels are positively associated

First truncate each label to $0,\ldots,N$. Their mass is proportional to a product of edge coefficients and vertex normalizations $Z_i(n)$. For two distinct incident labels $e,f$ the ratio
$$
 \frac{Z_i(n+{\bf e}+{\bf f})Z_i(n)}{Z_i(n+{\bf e})Z_i(n+{\bf f})}
              =\frac{\mathbb E_n[L_e L_f]}{\mathbb E_n[L_e]\mathbb E_n[L_f]}
              \ge1
$$
by the common scalar angle. Here bold symbols denote coordinate increments. The same elementary inequalities hold for the entire mass. It follows that increasing functions of the labels have nonnegative covariance. For completeness, condition on the last coordinate and induct on the number of labels. Conditional covariances are nonnegative by induction. The density ratio of two ordered conditional laws, higher last coordinate over lower, is increasing in the remaining coordinates by multiplying elementary inequalities. Applying association under the lower law to this ratio and any increasing function shows that the conditional means increase, including any direct dependence on the last coordinate. The scalar inequality finishes the induction.

Given the labels, the two monomials have nonnegative covariance by multiplying the one-angle inequalities, since all moments involved are nonnegative. Their conditional means are increasing functions of the labels by Section 2. Total covariance now gives the result and dominated convergence removes the label cutoffs. The proof does not require monotonicity of even powers on the signed interval. Loops in the graph of pairs can leave directional dependence after integration and are outside this argument.
