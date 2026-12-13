# 6. Successive fusions and what is associative

We specify the algebra used in this draft. A coefficient is always defined with a choice of relative variables. A coefficient with degree $z$ and log order $j$ is the coefficient of $r^z(\log r)^j$ on the indicated end. By [Section 1](operator.md) the free chains are calculated from the finite-dimensional principal parts of the analytic pencil. If the equation has a right-hand side, take the polynomial particular as well as the free chains. Projection onto permutation or rotation types commutes with this operation when it preserves the data of the partition, by the equivariance of the equation and uniqueness of the expansion. More generally a relabeling conjugates coefficient extraction to extraction for the relabeled partition.

## 6.1. Two nested scales

Let $H$ be form harmonic on a ball about the full collision. Fix a second partition, internal variables $Y$, and centers $Z$ in a compact set of noncoincident centers bounded away from the origin. For independent small ratios $s,t$ consider
$$
                H(stY,sZ),\qquad 1/2<|Y|<2 .
$$
This notation uses linear centered coordinates adapted to the partition. Extraction in $s$ and $t$ **commutes as a bivariate operation**: for each pair of labeled degrees and log orders one gets the same coefficient in either order, retaining the full log polynomials. The assertion involves only the above nested scales, with the two small parameters independent. It is not equality of two individual exponents from unrelated partitions.

Indeed expand at the full origin in $s$ up to weight $M$. On a fixed annular tube the remainder of $H(s\,\cdot)$ has $L^2$ norm $O(s^M)$, and each dilation coefficient and remainder is harmonic separately. This follows by grouping the polynomial-log chains for each homogeneous degree and using the equation, then varying $\log s$ in each chain. Apply (10) in the internal ratio $t$ to each and to the remainder. The latter gives coefficients bounded by $O(s^M)$ and its own final error is bounded by $C s^M t^J$ in annular root mean square for any regular target $J$, because all coefficient and remainder maps at fixed orders are continuous on harmonic data with the local $L^2$ norm on a slightly larger tube. This continuity follows directly from the cutoff estimates, contour bounds and finitely many shifts in Section 2.3. Thus the expansion obtained at fixed $s$ in $t$ has exactly the $s$ coefficients obtained by the other route. The double remainder estimate is after retaining both single-face remainders, not a bound on the error of a rectangular polynomial alone. In particular a coefficient that vanishes in the first expansion cannot be restored at that same bidegree by choosing the other order.

For a bounded harmonic solution which is the difference of two correlations with identical lower-order sources on the ball, the same rule applies by linearity. This is also precisely the harmonic compatibility used for the Green function in Section 4.

## 6.2. Forced hierarchy at the first nontrivial even order

The same two-scale identity holds for $F_4$ of (9). On each fixed bounded annulus in all four scaled coordinates the right-hand side for $L_4 F_4(s\,\cdot)$ is a sum of
$$
       s^\gamma\chi(s|x_i-x_j|)\, f(s|x_k-x_l|),\qquad f=F_2 .
$$
The two-point integral gives $f(r)=f(0)+r^\gamma h(r)$ near zero, with $h$ smooth and even: change variables twice in the radial integral of Section 3. Therefore the displayed source has a Taylor expansion in $s$ with powers shifted by $\gamma$ and $2\gamma$, uniformly with all center derivatives on a smaller tube for the second partition. It also has simultaneous Taylor expansions in the internal scale $t$ with nonnegative powers shifted by $0$ and $\gamma$. Indeed each distance is either a nonvanishing smooth distance in the tube or the norm of a linear internal difference. For the latter the factor $|t(Y_i-Y_j)|^\gamma=t^\gamma |Y_i-Y_j|^\gamma$ is bounded on the internal annulus even at its subcollisions. Derivatives in the centers do not differentiate that factor. Taylor remainders in $s$ have these same internal expansion bounds with the extra factor $O(s^M)$ after retaining all source terms below a regular $M$. This follows from the integral Taylor formula, using further derivatives of the smooth factors for the $t$ expansion.

In the full expansion of $F_4(s\,\cdot)$ the equation acts on the coefficients term by term because it is a bounded map from local energy to local dual, and expansion coefficients are unique. Thus its scaled remainder has $L^2$ size $O(s^M)$ and right-hand side bounded by $O(s^M)$ in the just described source norms. Applying the inhomogeneous estimates of Section 2.3 on a smaller annulus proves the same double coefficient identity. No assumption about simplicity of four-body roots is used.

## 6.3. Product and logarithm rules

Write $C_{\lambda j}$ for expansion coefficients in a single parameter and work on a separated compact shape set for pointwise products, or in an integrable pairing of two $L^2$ expansions. The coefficient of a product there is
$$
 C_{\lambda j}(FG)=\sum_{\mu+\nu=\lambda,\ a+b=j}
                      C_{\mu a}(F) C_{\nu b}(G)
$$
with the appropriate pairing on the right. On separated compact shapes the scalar products here use regular functions obtained by local elliptic regularity, or they may be understood as $L^1$ statements by Cauchy–Schwarz. The finite-order justification is multiplication of the two finite expansions with enough margin in the weights. A coefficient evaluated on a combined ratio $r=st$ uses
$$
 (st)^\lambda\log^j(st)=
 s^\lambda t^\lambda \sum_{a=0}^j {j\choose a}(\log s)^a(\log t)^{j-a}.
$$
Under a third dilation the two binomial expansions give the same multinomial coefficients. Together with the two-scale coefficient identity this gives a compatibility rule in a specified nested chart. It does not construct a basis of all renormalized composite operators, nor establish arbitrary changes of fusion tree or the full large-distance algebra of the forced hierarchy.

