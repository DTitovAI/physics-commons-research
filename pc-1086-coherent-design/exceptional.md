# Coalescence, conditioning and the optimized error law

## 1. A coordinate-independent way to work through a defective point

Use [the local model](proof.md). At a simple spectrum the Green matrix is
$$
 G(x)=\sum_a \frac{r_a l_a^*}{x-\lambda_a},\qquad l_a^*r_b=\delta_{ab}.
$$
A perturbation of the internal matrix contributes $-2i\Pi C W^*G(\partial H_{\rm eff})G W$ to the transfer derivative. Thus the overlaps occur in products of left and right modes, including their complex phases, filtered by both sets of ports. When ports also vary differentiate their factors too. Computing with the resolvent directly, or with the adjugate and determinant, avoids assigning separate meanings to divergent summands. At an exceptional point the resolvent contains the Jordan terms of higher pole order. At a real probe frequency away from the poles it remains regular.

Let $t$ be a known design coordinate tending to zero through a coalescence, distinct from the unknown local changes. Suppose the real matrices defining the derivatives are real analytic in $t$ (real and imaginary entries separately), with uniformly stable poles near zero. Use a common polynomial denominator $q_t$ of fixed degree $d$ with nonvanishing leading coefficient and no real zeros, and numerators of degree at most $d$. Let $L(t)$ be the real matrix with $p$ columns obtained by stacking all real and imaginary numerator coefficients for each $D_j$. Take the budget $N$ fixed.

**Uniform two-sided test.** Wherever the parameters are identifiable there are local constants $c,C>0$ such that every attainable covariance satisfies
$$
 V\succeq c\, [N L(t)^T L(t)]^{-1},
$$
and a single attainable covariance satisfies the reverse bound with $C$. Indeed $|q_t(x)|/(1+|x|)^d$ is bounded below uniformly by compactness including both tails. Polynomial evaluation on the real axis after division is bounded by a fixed multiple of the coefficient norm. This bounds every $F_Q$ from above in the matrix order. Conversely the fixed interpolation experiment of §5 of the main proof gives a uniform lower bound by invertibility of its Vandermonde matrix and uniform upper bounds on $|q_t|$ at those finitely many points. Use the joint two-quadrature estimator. No divergence of eigenvector condition numbers alone can force an arbitrarily small optimized variance at fixed stability margin.

## 2. Exact limiting trade-off, including loss of rank

Assume full column rank for sufficiently small $t\ne0$. By analytic invertible real column operations $R(t)$ write
$$
 L(t) R(t)=\widetilde L(t) S(t),\quad
 S(t)=\operatorname{diag}(t^{\nu_1},\ldots,t^{\nu_p}),\quad
 \operatorname{rank}\widetilde L(0)=p .
$$
For a direct construction select a nonzero entry of least order of vanishing, swap to the first pivot, divide out its analytic unit and clear its row and column. All divisions are analytic because the pivot order is minimal. Recurse on the remaining rectangle, then undo the invertible row operations. This also detects directions permanently absent if a trailing block is zero. The exponents are the orders of the successive diagonal factors, equivalently successive differences of the minimum orders of nonzero minors of each size by invariance under invertible operations.

In normalized parameters $h=S(t)R(t)^{-1}\delta\theta$ the transfer tangents have coefficient matrix $\widetilde L(t)$ and the same denominator. The normalized covariance is
$$
 V_h=S R^{-1} V R^{-T} S^T .
$$
The optimal normalized trade-off in the limit is exactly (1) of the main proof at $\widetilde L(0),q_0$, allowing the single compactification point $x=\infty$ with derivative given by the leading coefficient ratio. This last convention describes **limits**. In (1) one may add a positive input matrix there, include its trace in the budget and its Gram contribution in $Q$. For derivatives vanishing at infinity no such term is necessary. Any wasted allocation can be used at a finite frequency and its output ignored.

Here convergence means that every convergent sequence of feasible normalized covariances has a feasible limit in this compactified region and every matrix in that region can be approached along any $t\to0$, $t\ne0$. To prove the first assertion, the normalized atom maps converge uniformly on the compactified real line times the input unit sphere. Use at most $p^2+1$ atoms in a convex representation and take a converging subsequence, including their weights. Bounded diagonal entries of both Gram blocks bound the cross block by Cauchy–Schwarz. Pass to the limit. Conversely, realize a limiting design by finitely many atoms, replacing any infinite frequencies by real frequencies tending to infinity. Use its receiver in the corresponding slots. The mean derivative tends to identity and the observed covariance is unchanged before the real inverse-response correction. Thus the corrected covariances converge as claimed. The pulse version follows by the narrow-interval construction in [pulses.md](pulses.md).

For a fixed positive definite weight on normalized errors the optimal cost therefore converges to the optimum of the limiting test. A uniform feasible bound and positivity keep the minimizing covariances bounded. In particular the $j$-th component of $R(t)^{-1}\delta\theta$ has optimal variance of order $|t|^{-2\nu_j}/N$ with all rates attainable simultaneously up to constants. For a fixed original real contrast $a$ the two-sided order is $\|S^{-1}R^Ta\|^2/N$. These statements concern the actual parameter coordinates, not independently chosen eigenvalue splittings. If analyticity is absent the pointwise test still applies but an integer power law need not follow.

## 3. Same passive sensor, opposite optimized trends

Take one monitored port $W=\sqrt{\gamma}e_1$, $0<\gamma<3$, $C=\Pi=1$, internal loss $\operatorname{diag}(3-\gamma,1)$ and
$$
 H_{\rm eff}=\begin{pmatrix}-3i&1+it\\1-it&-i\end{pmatrix}.
$$
Its poles are $-2i\pm t$. At zero the shifted matrix is nonzero and squares to zero. Right eigenvectors $(1+it,\ \pm t+i)^T$ become parallel in the limit. The determinant of their unnormalized column matrix has modulus $2|t|\sqrt{1+t^2}$. The reflection coefficient is
$$
 A=1-2i\gamma (x+i)/[(x+2i)^2-t^2].
$$

Estimate a frequency offset and an added absorption in the same diagonal entry, in units where the increment is $a-i b$. The tangent columns obey $D_b=-i D_a$. Put $g=\|D_a\|^2$. The Gram condition enforces $V\succeq g^{-1}\begin{pmatrix}1&-i\\ i&1\end{pmatrix}$ for real symmetric $V$, with this inequality also sufficient. Indeed the cross block has second row equal to $i$ times its first and real part $I$, fixing it completely. In particular for diagonal covariance the **exact joint trade-off** is
$$
 1/V_{aa}+1/V_{bb}\le g_{\max}.
$$
Off-diagonal covariance consumes slack in the determinant and cannot improve either-variance trade-offs. Here $g_{\max}$ is obtained by placing all the energy at a best tone. The holomorphic lock itself is in [#2925, Theorem 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/2925).

Put $u=x^2,\ s=t^2$ and $L_s(u)=(u-4-s)^2+16u$. Direct differentiation gives the optimal scales at sites 1 and 2 respectively:
$$
 g_1=16\gamma^2N\max_{u\ge0}\frac{(u+1)^2}{L_s(u)^2},\qquad
 g_2=16\gamma^2N\max_{u\ge0}\frac{(1+s)^2}{L_s(u)^2}.
$$
For $0\le s<4$ the second maximizer is zero because $L_s$ increases there as a function of $u$. In the first, the derivative of $(u+1)/L_s$ has the sign of $9+10s+s^2-(u+1)^2$, so $u_*=\sqrt{9+10s+s^2}-1$. Consequently
$$
 g_1(0)=\gamma^2N/9,\quad g_2(0)=\gamma^2N/16,\qquad
 \partial_s\log g_1(0)=-2/9,\quad \partial_s\log g_2(0)=1.
$$
Thus the optimized joint information scale decreases upon detuning from this exceptional point in one experiment and increases in the other, even with exactly the same pole positions, mode overlaps, losses and observed port.

Finally estimate the pair at site 1 **and** an additive unknown change to $t$. The three numerator columns, up to a common nonzero factor, are $(x+i)^2,-i(x+i)^2,2t(x+i)$. They have orders $0,0,1$ after reduction. At zero the third parameter is locally invisible. At nonzero $t$ the three variances can have orders $1/N,1/N,1/(Nt^2)$ simultaneously, and none can improve its order. A single tone in that one output cannot identify all three real changes.
