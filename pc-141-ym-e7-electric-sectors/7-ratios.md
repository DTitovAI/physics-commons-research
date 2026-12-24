# 7. An alternative with no optimization over partitions

The full physical transfer gap at a finite cutoff can also be bounded by adjacent periods. Choose an **even** $n=2\lceil\tau/(2a)\rceil$ in this section. Keep $A_*$ from (4). Use the following unnormalized positive signals at multiples $j$ of this stride,
$$
 A_j=\operatorname{Tr}(\Pi_0 S^{nj}),\qquad
 B_j=\tfrac12(A_j^2-A_{2j}),\qquad
 C_j=\operatorname{Tr}((1-\Pi_1)S^{nj}).
$$
Here $\Pi_1$ averages the first seam only on a spatial cube and all three seams on a general rectangle. Omit $C$ for a trivial center. The complement of $\Pi_1$ on a cube contains a copy of the largest charged eigenvalue because a permutation moves any nontrivial component to the first axis. It can include several characters. For $SU(3)$ on a cube, by reflection, $C_j=\frac23(Z[1]\,(nj)-Z[(z,1,1)]\,(nj))$ for either nonidentity center element $z$. The neutral signal still uses all seam shifts.

The $B$ signal is the trace on the second exterior power of the neutral space, summing products of distinct indexed eigenvalues. It is also the squared Hilbert-Schmidt norm of the second exterior power of $\Pi_0 S^{nj/2}$, expressible via squared two-by-two kernel minors. Likewise $C_j$ is the squared Hilbert-Schmidt norm of $(1-\Pi_1)S^{nj/2}$. These descriptions explain positivity even when the displayed subtractions are poorly conditioned.

For $F=B,C$ put $r_B=2,r_C=1$ and
$$
 h_F=-\log\left[\frac{F_{J+1}}{F_J}
                   \left(\frac{A_J}{A_{J+1}}\right)^{r_F}\right],\qquad J\ge2.
$$
Write $t_B=1-g$ and $t_C=1-\min_{\chi\ne0}d_\chi$ at this stride. Then
$$
 (1-1/J)h_F-r_F A_*/J\le -\log t_F
                    \le h_F+r_F A_* /(J-1). \tag{20}
$$
Indeed, after division by $\lambda_0^{njr_F}$ each signal is a positive power sum $f_j$ with largest base $t_F$. For $B$ this uses the vacuum factor paired with the next neutral eigenvalue. By (4), $f_1\le e^{r_FA_*}$. Log convexity by Cauchy-Schwarz and $f_J\ge t_F^J$ imply
$$
 (t_F^J e^{-r_FA_*})^{1/(J-1)}
 \le (f_J/f_1)^{1/(J-1)}\le f_{J+1}/f_J\le t_F .
$$
For normalized $A$ use the same bounds with $r=1,t=1$. Taking logarithms gives (20), allowing negative $h_F$.

Thus $J=2+\lceil(4A_*+4)/s\rceil$ suffices to separate a full gap at least $2s/(na)$ from one below $s/(2na)$ by testing $\min_F h_F\ge s$. The first passes and the second fails. At fixed $\tau$ existence of some uniform $s>0$ passing eventually in the YM-E7 order is equivalent to the required full transfer bound. The estimate uses a fixed multiplicative tolerance on the positive signals at fixed $s$ with slack. If each log signal has absolute error at most $\delta$, subtract $2(1+r_F)\delta$ from the measured $h_F$ to certify passage. There is no corresponding claim about relative errors in the two large terms of a subtraction, computational complexity or actual uniform passage.

The purity and normalization ideas in [YM-E1](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454) inspired this test. Here the two slopes isolate different spectral obstructions, and the ratio with the neutral trace removes the vacuum scale.
