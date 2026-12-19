# A conditional normal approximation with no assumed Gaussian directions

We prove the array lemma used in [proof.md](proof.md). Work with one isometry $V:F\to L^2(X,\mu)$ on a probability space. Assume

$$
 V^*M_aV-(\int a\,d\mu) I_F\ \text{is compact for every } a\in L^\infty.  \tag{C}
$$

Take $F$ to be a closed subspace of the input Hilbert space. When using the lemma at a setting, $V$ is that setting restricted to $F$.

## 1. Ordered limits

Fix a free ultrafilter on the positive integers. For each $N\ge2$ use bounded Hilbert-valued arrays $x(i_1,\ldots,i_N)$ with iterated limit inner products, quotienting by arrays of limiting norm zero. Write $\mathcal L$ for this scalar limit, taken first in $i_N$, then $i_{N-1}$, through $i_1$ last. This is just the limit along the ordered product ultrafilter. The resulting Hilbert space is denoted $K_N$. For completeness, a Cauchy subsequence with successive distances below $2^{-j}$ admits representatives with a common pointwise bound by truncating norms on negligible sets. On a decreasing sequence of filter sets enforce the first $k$ consecutive distances below $2^{1-j}$ and $i_1\ge k$. Use the last representative reached on each index. The geometric tail gives a limit. Scalar limits exist by compactness of closed bounded disks. All assertions about finitely many norm comparisons with slack transfer to ordinary representatives.

Let $P_r$ project onto arrays using the first $r$ indices only, $0\le r\le N$. Take weak Hilbert limits in the suffix to compute this projection, since pairing with every prefix array gives exactly the projection identity. Write $\Delta_r=P_r-P_{r-1}$ for $r=1,\ldots,N$. Thus $\Delta_r x$ can be represented by a prefix array weakly tending to zero in $i_r$ for each fixed earlier prefix. These projections commute with fixed bounded linear maps, interpreted between the appropriate Hilbert spaces.

Define $\delta_r(x)$ as the limiting root mean square norm of the difference of two copies, with $i_r$ replaced in the second copy by an extra index immediately after $i_r$ in the ordering. All other indices, including the suffix, are the same in both copies. This seminorm is well defined since each marginal has the old limit. Taking weak limits over the common suffix can only decrease the distance. The two resulting versions of $P_r x$ have cross inner product $\|P_{r-1}x\|^2$ in the limit, by the weak limit in the copied coordinate. Therefore

$$
                    \sqrt2\|\Delta_r x\|\le\delta_r(x).          \tag{A1}
$$

This bound is useful precisely because a fixed Lipschitz transformation on each array entry multiplies $\delta_r$ by at most its Lipschitz constant. Projection off the base $P_0$ does not change $\delta_r$. Norms and inner products below are in the array Hilbert space unless indices are shown.

## 2. The assertion

Let $\zeta$ be uniform on the unit sphere of $\mathbb C^M$ with $M=N^3$. Take a fixed finite tuple $x_a(\zeta)$ in the array space over $F$ with the following properties, uniformly in $N$.

* $P_0x_a=0$, and their norms and Lipschitz constants in $\zeta$ are bounded.
* $x_a(e^{i\theta}\zeta)=e^{i\theta}x_a(\zeta)$.
* $\max_r\sup_\zeta\delta_r(x_a)\to0$.

We also allow tuples approximable in sup norm, to arbitrary accuracy in the limit $N\to\infty$, by such families. The bounds on the approximants may depend on the accuracy. We call such tuples admissible here. We always take the actual families continuous, bounded and phase-equivariant. Fixed bounded linear operations and finite sums preserve admissibility, as do projection off the base and application of any fixed pointwise Lipschitz equivariant map followed by that projection. For the latter statement use (A1)'s replacement seminorm before taking the projection, and the $L^2$ Lipschitz bound. The actual projection difference is handled in Section 5.

At a fixed $\zeta$ consider the joint output law of $Vx_a$, meaning the limit of the laws on $X$ along the indices, tested against bounded continuous functions. It exists by tightness from the second moments, using representatives of bounded norm. The comparison law is a centered circular complex Gaussian tuple of the same Gram matrix (possibly singular), with covariances $\mathbb E Z_a\overline{Z_b}=\langle x_a,x_b\rangle$ using inner products linear in the first variable.

**Array lemma.** For each bounded Lipschitz test the difference of its output integral and the Gaussian comparison integral tends to zero in probability over $\zeta$. In fact one may insert a multiplier $b$ on $X$ with $|b|\le1$ on the output side, using its integral times the Gaussian prediction on the other side. The absolute error tends to zero in probability uniformly over such $b$, chosen even after $\zeta$ but independent of the array indices. The assertion uses the integrated values along the indices. All functions of the seed so obtained are measurable by continuity, including suprema of absolute errors, which are lower semicontinuous.

## 3. Conditional covariance and the complex square

For a fixed complex linear combination $x$ of the tuple, set $h_r=\Delta_r x$, $\nu_r=\|h_r\|^2$. For any uniformly bounded scalar function $B$ on $X$ depending only on the first $r-1$ indices, with $\mathbf E$ denoting integration followed by ordered limits,

$$
 \mathbf E[B\,Vh_r]=0,\qquad
 \mathbf E[B\,|Vh_r|^2]=\nu_r\,\mathbf E B.                    \tag{A2}
$$

The first follows by weak convergence at each earlier prefix. The second follows from (C) at each such prefix. Its intermediate squared norm depends on the prefix, but a bounded scalar array differs from its scalar ultralimit by zero in limiting mean absolute value. This last fact is why the order of limits matters.

There is no analogous assumption on the complex square. For a fixed $r$, put

$$
 L_r(z,w)(B)=\mathbf E[B\,(Vz)(Vw)],\qquad z,w\in\Delta_r K_N(F).
$$

By (A2) and Cauchy–Schwarz this complex bilinear expression is bounded by $\|z\|\|w\|\mathbf E|B|$. We need

$$
 \mathbb E_\zeta\sum_{r\le N}\sup_{|B|\le1}
          |L_r(h_r,h_r)(B)|=o(1),                             \tag{A3}
$$

where $B$ always depends at most on the earlier prefix. Here are details of the uniformity in the test.

First take a finite partition into earlier-prefix measurable sets, allowing a different partition on $X$ at each prefix. For a cell of limiting probability $p>0$, the bilinear form $D(z,w)=L_r(z,w)({\bf1}_{\rm cell})/p$ has norm at most one. Null cells cost zero. The function $D(h_r(\zeta),h_r(\zeta))$ has mean zero by phase equivariance. If $x$ has Lipschitz constant $L$, its scalar local Lipschitz bound after this quadratic operation is $2L\|h_r(\zeta)\|$. Spherical Poincaré for real and imaginary parts gives

$$
 \mathbb E_\zeta |D(h_r,h_r)|
 \le C L(\mathbb E_\zeta\|h_r\|^2)^{1/2}/\sqrt M .
$$

Here the denominator uses the separate, larger dimension $M$. The variance estimate follows for example by applying real Gaussian Poincaré to the radial extension of the function from the sphere. The mean inverse squared radius for a standard real Gaussian in $2M$ dimensions is $1/(2M-2)$, and a cutoff near zero removes the origin. Gaussian Poincaré follows by expanding a smooth function in orthonormal Hermite polynomials, since each nonconstant coefficient contributes to the squared gradient with weight equal to its total degree. Approximation gives the Lipschitz version.

Sum over the cells with weights $p$. This bounds the expected supremum for all tests constant on the cells and of modulus at most one. For each fixed $N,r$ pass to all tests by a finite net on the seed sphere. For each net point choose a nearly maximizing test, quantize its range in the unit disk, and refine all these finitely many partitions together. The error in passing from the net to the whole sphere is uniformly small by the bound on the bilinear form and continuity. Sending the mesh and tolerance to zero proves the same estimate for the full supremum. Finally $\sum_r\mathbb E_\zeta\|h_r\|^2\le\sup_\zeta\|x\|^2$. Summing with Cauchy–Schwarz costs $\sqrt{N/M}\to0$ and proves (A3) for families before approximation.

## 4. The scalar limit

The squared moduli of the $V$-images of the unit ball are uniformly integrable. Otherwise take a bounded sequence carrying a fixed positive mass on sets shrinking in measure. Subtract a weak subsequential limit in $F$, which does not change this property, and normalize after discarding small norms. By (C) the resulting squared moduli converge weakly in $L^1$ to 1. This contradicts uniform smallness on sets of small measure, seen directly by taking a subsequence of the offending sets of arbitrarily small total measure and testing with the indicator of their union.

Set $Y_r=\operatorname{Re} Vh_r$. For each fixed $\epsilon>0$,

$
 \sum_r\mathbf E[|Y_r|^2{\bf1}_{|Y_r|>\epsilon}]=o(1)
$

uniformly for bounded-coefficient combinations of the original small-replacement Lipschitz tuples. Indeed $\max_r\|h_r\|\to0$ by (A1), and representatives may be chosen with norm at most $2\|h_r\|$ (zero for zero elements). Use the preceding uniform integrability and sum the squared norms. Expand $e^{iY_r}$ to second order against $b\exp(i\sum_{l<r}Y_l)$. The total remainder tends to zero by the tail bound and then $\epsilon\downarrow0$. The linear contribution vanishes by (A2). The quadratic uses
$Y_r^2=(|Vh_r|^2+\operatorname{Re}[(Vh_r)^2])/2$, where the second term inside parentheses means the real part of the complex square. Apply (A2) and (A3), also to the conjugated test. Telescoping from the last index down replaces each exponential by $1-\nu_r/4$, at total error tending to zero in seed mean uniformly in $b$. The product differs by $o(1)$ from $\exp(-\|x\|^2/4)$ because $P_0x=0$ and the largest variance tends to zero. This proves the characteristic function assertion.

For a fixed bounded Lipschitz test first restrict to a large cube with small tail by the uniform second moment bound. Use a continuous cutoff to zero on its boundary and approximate the periodic extension uniformly by trigonometric polynomials (for example Fejér sums, bounded by the test supremum). This proves the lemma for the Lipschitz families. For approximable ones use the $L^2$ difference estimate also on the Gaussian side by coupling via the common span of the two tuples. This proves the stated version.

## 5. Two projection consequences

Suppose an admissible incoming tuple has Gram matrix tending to identity in probability. For a fixed bounded Lipschitz phase-equivariant function $\Phi$ on that tuple, form the pointwise scalar output $W$. At a surjective setting we can pull it back by the full unitary inverse, denoting this vector by $y$. Then:

1. $\|P_0 y\|\to0$ in probability. For the norm of the base projection test $W$ against any base unit vector, truncate that test at height $B$ (cost at most $\|\Phi\|_\infty/B$), and apply the array lemma with the multiplier. The Gaussian mean is zero by equivariance, even before the Gram limit.
2. Put $z=P_F(I-P_0)y$, where $P_F$ is orthogonal projection onto $F$ applied entrywise. This is an admissible additional column. Apply the lemma to the enlarged tuple, with the test $\Phi$ times the conjugate last coordinate. Truncate that coordinate radially at radius $B$ and then let $B$ grow. Bounded second moments control the discarded first moments on both sides. The actual pairing is $\|z\|^2$. In the Gaussian comparison, regression on the incoming Gaussian columns bounds its absolute value by $\|z\|$ times the norm of the projection of $\Phi$ onto their complex linear span in Gaussian $L^2$. Indeed the orthogonal remainder of the last Gaussian is independent of the incoming tuple. The latter projection norm converges to the one at identity Gram by continuity near identity. Thus for every positive slack, with probability tending to one, $\|z\|$ is at most that limiting projection norm plus the slack. This remains valid when the enlarged Gram matrix is singular.

These statements extend to a prescribed square-integrable equivariant $\Phi$ under the independent standard Gaussian law by using a sequence of bounded Lipschitz equivariant approximants and taking a slow diagonal in $N$. More precisely first approximate in Gaussian $L^2$ by bounded Lipschitz functions, then average against the phase action to retain equivariance. For each fixed approximant, its norm, pairings with fixed earlier approximants, and distances to them converge in probability by the lemma. Choose increasing thresholds so that the first $l$ tests (including projection bounds and all pairwise distances through $l$) have total failure probability below $1/l$ at tolerance $1/l$. Use approximant $l$ until the next threshold. Thus for fixed large $k$ the diagonal column is close to approximant $k$ in probability, with limiting error bounded by its Gaussian approximation error. For use in further rounds, clip the pullback to a fixed Hilbert ball of radius larger than its limiting norm before projecting onto $F^\perp$ and off the base. This clipping is radial and 1-Lipschitz. The diagonal projected family is approximable in probability by bounded admissible columns.

To make explicit the last minor variant of the lemma, throughout one may allow approximation in seed probability in place of uniform accuracy, keeping an overall norm bound. Namely for every $\eta>0$ use a uniformly Lipschitz small-replacement approximant with probability of error $>\eta$ having limsup below $\eta$. For any fixed bounded Lipschitz test the proof of passage to approximants in Section 4 then works off that error event. All closure operations and both projection conclusions for fixed $\Phi$ follow unchanged, since all limits asserted are in probability. In the diagonal construction just given a fixed approximant to the nonlinear rule can itself be applied to fixed approximants to its finitely many input columns. This proves the closure needed for any finite induction. Only bounded Lipschitz functions are ever evaluated on the actual arrays. An unbounded or discontinuous ideal rule is evaluated only in the Gaussian model.
