# Strong convergence and local spectra of corner effects for dense square displacements

## 1. Local results and scope

**Prior answer.** Xinglang Zhang and Zhiqing Cui gave the [earlier, stronger negative answer in the #2902 thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/2902#issuecomment-7838728721) on 18 December 2026 at 11:15:23 UTC, before submission #3297. For each fixed integer $k\ge1$ they obtain $m_{n+k}(n)\ge\pi n/6-1/2+\delta_k$ with $\delta_k>0$ independent of $n$. Since $m_\infty(n)=\pi n/6-1/2+o(1)$, their bound implies divergence of the scaled gap to positive infinity. Priority for the answer to [PC-90316](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90316) belongs to them.

**Results submitted here.** We use the square-cell and four-sign formulation of Zhang and Cui, [main note](https://github.com/DelicateNorman/dense-square-photon-cost/tree/2f379530a6502d41e27bb763d829514375c81f1f). The assumptions and normalization are given in §§2–3. The contribution is an alternative argument with three local spectral conclusions.

1. Along any subsequence attaining the unrestricted minimum in the sense $D(E)\to C$ on which the four corner effects have simultaneous weak operator limits, each of the four converges **strongly** to its limit. This uses the absence of a common nonzero positive subeffect for adjacent outcomes at a minimum.
2. For **every** joint four-sign measurement of finite cost $J$, the essential spectrum of the positive-positive effect is $[0,1]$. No minimization hypothesis is required here.
3. If $D(E)\to C$, the number of eigenvalues of the cell effect $E=nW_c\rho W_c^*$, counted with multiplicity, tends to infinity in every fixed nonempty open subinterval of $(0,1)$.

**Consequence.** Bounded excess rank would make the limiting projection defect trace class. This gives a different proof of a weaker gap statement for each fixed integer $k\ge1$,
$$
 \liminf_{n\to\infty}\sqrt n\,[m_{n+k}(n)-m_\infty(n)]>0. \tag{1}
$$
No priority or improvement of the earlier lower bound is claimed. Our proof gives no sharp growth scale for the overhead.

We use standard Hilbert space facts including the spectral theorem, compactness of Hilbert–Schmidt operators, Atkinson's theorem (invertibility modulo compact operators characterizes Fredholm operators), and invariance of the Fredholm index under compact perturbation and norm-continuous Fredholm paths. The index computation is included.

## 2. Normalization and the energy identity

On $L^2(\mathbb R)$ write $X=x$, $Y=-i\partial_x/2$, $a=X+iY$, $N=X^2+Y^2-1/2$. The Fourier kernel is $\pi^{-1/2}e^{-2ixy}$. Put $L=\sqrt{\pi n}$, $c=(1+i)L/2$, and $E=nW_c\rho W_c^*$. Write
$$
 E_{jl}=W_{(j+il)L}E W_{(j+il)L}^*,\qquad j,l\in\mathbb Z.
$$
The constraints amount to $E\ge0$ and
$$
 \sum_{j,l}E_{jl}=I. \tag{2}
$$
The sum is weak and positive. It implies $E\le I$, $\operatorname{Tr}E=n$. Rank is unchanged.

Here are details. The coherent diagonal $f(z)=\langle z|E|z\rangle$ has integral $\operatorname{Tr}E$ in measure $d^2z/\pi$ by coherent resolution (also for positive bounded $E$). Its Fourier integral against $e^{2i\,\mathrm{Im}(\lambda\bar z)}$ is $e^{-|\lambda|^2/2}\operatorname{Tr}(E W_\lambda)$ for trace-class $E$. Indeed the integral of coherent projectors against the character has the coherent diagonal of $e^{-|\lambda|^2/2}W_\lambda$ by Gaussian integration. Coherent diagonals determine bounded operators by their power series. The dual characters for a period square of side $L$ have $\lambda\in(\pi/L)(\mathbb Z+i\mathbb Z)$. Conjugation by $W_c$ changes only phases. Thus (2) gives precisely the required trace and zeros. Conversely the constraints make the periodization of $f$ equal to one almost everywhere by Fourier uniqueness. Each finite positive partial sum has continuous coherent diagonal at most one everywhere. For any radius $\sqrt R$ the angular average bounds its number-basis entry $d_{jj}$ by $e^R j!/R^j$. Monotone diagonal convergence and positivity of increments give convergence of all entries. The limiting coherent series multiplied by $e^{|z|^2}$ converges locally uniformly by the same bound and $|d_{ij}|^2\le d_{ii}d_{jj}$ with arbitrarily large $R$. Therefore it equals $e^{|z|^2}$ everywhere, giving identity entries. The finite partial sums are bounded by identity on finite number vectors and hence on the whole space. This proves (2).

For a positive effect $A$ and a positive possibly unbounded weight $w$, write $\operatorname{tr}(w A)=\|w^{1/2}A^{1/2}\|_{\rm HS}^2$ with the monotone spectral truncation interpretation. Define
$$
 b(z)=\sum_{j\le0}(jL-z)_++\sum_{j\ge1}(z-jL)_+,\qquad
 D(E)=\operatorname{tr}((b(X)+b(Y))E).
$$
Since $E/n$ has both marginals uniform modulo $L$ by the axial zeros, their mean squared distances to the nearest cell center are $L^2/12$ each. Subtracting that squared distance from $(z-L/2)^2$ gives $2L b(z)$ by telescoping at successive edges. Thus
$$
 \operatorname{Tr}(N\rho)=L^2/6-1/2+(2L/n)D(E). \tag{3}
$$

## 3. The corner problem and passage to its minimum

Let $F_{\sigma\tau}$ be four effects summing to $I$, with signs $\sigma,\tau=\pm1$. Set
$$
 J(F)=\sum_{\sigma,\tau}\operatorname{tr}\left([(-\sigma X)_++(-\tau Y)_+]F_{\sigma\tau}\right),
 \qquad C=\inf_F J(F).
$$
The weights are charged against the full operator trace. Appendix A proves $C<\infty$ and $\limsup_n\inf_{(2)}D(E)\le C$ without using any finite-rank approximation. We now need a lower comparison that keeps the **individual** cell effects.

Consider any sequence with $n\to\infty$ and $D(E)$ bounded. For $d(+)=0,\ d(-)=-1$, extract a simultaneous weak operator limit of the four contractions
$$
 A_{\sigma\tau}^{(n)}=E_{d(\sigma),d(\tau)}\ \longrightarrow\ F_{\sigma\tau}.
$$
Such subsequences exist by separability. Two facts are important.

**(i) The four effects exhaust the identity in the limit.** For a Schwartz vector $f$, the modulates $e^{-2ilLx}f$ have a Bessel bound independent of $L\ge1$, since the absolute row sums of the Gram matrix are bounded by rapid decay of the transform of $|f|^2$. At fixed $j$ translate $f$ by $-jL$ and sum over modulations. For $j\notin\{-1,0\}$ split the translated test in the original $x$ coordinate into $|x|\le L/2$ and its complement. The complement, taken jointly over **all** far cells, costs at most $\|1_{|X|>L/2}f\|^2$ by (2), before the factor two for splitting the square. For the central test the Bessel bound still holds by applying a common projection. Moving the displacement onto this test gives intervals
$$
 I_j=[-jL-L/2,-jL+L/2].
$$
For a fixed $j$ the resulting sum of quadratic forms is at most the Bessel bound times $\operatorname{tr}(1_{I_j}(X)E)$. The intervals have disjoint interiors and $b\ge L/2$ on their union. Thus the entire far contribution tends to zero. The Fourier argument with $l$ far is identical, using modulation in the dual variable. Density and (2) prove (i). In particular $I-\sum A_{\sigma\tau}^{(n)}$ tends strongly to zero since it is a positive contraction.

**(ii) The cost satisfies**
$$
 J(F)\le\liminf D(E). \tag{4}
$$
For example fix $j=0$ or $-1$ and charge the wrong position sign for this row. The two tests in the row, pulled back to $E$, have the same weight $w_j(X)$, namely $(-X)_+$ for $j=0$ and $(X-L)_+$ for $j=-1$. They differ by a modulation of frequency $2L$ up to phase. To justify charging only once, test the trace in each limiting effect by a fixed finite orthonormal family with the weight capped at a fixed height. Pull the test vectors back by the displacements before applying the common capped square-root weight. Within each family they are orthonormal. Between the two families the inner products tend to zero by Riemann–Lebesgue, as the common translation cancels. Their combined Bessel bound is $1+o(1)$ by the finite Gram matrix. Hence both tests together cost at most $(1+o(1))\operatorname{tr}(w_j E)$. Sum over the two rows, using $w_0+w_{-1}\le b$. Do the momentum tests by columns with positions and momenta exchanged. Pass to the weak limit, then exhaust each trace by finite tests and increasing caps. This proves (4).

It follows with Appendix A that the unrestricted infimum of $D$ converges to $C$ and that every such limit along $D(E)\to C$ minimizes $J$.

## 4. No adjacent pair at the minimum can share a positive part

Suppose $F$ minimizes $J$ and two effects differing only in their position sign both dominate $T=|g\rangle\langle g|$ with $g\ne0$. In particular $\||X|^{1/2}g\|<\infty$, and the common wrong momentum form on $g$ is finite. Transfer $T$ in either direction between these two effects. Both new measurements are feasible and their average is optimal, so both are optimal.

Conjugate each of these two measurements by the **same** unitary $U_t=\exp(it|v\rangle\langle v|)$, where $v$ is Schwartz. Each cost is differentiable at zero and stationary there. Indeed $U_t-I$ is a smooth scalar multiple of a rank-one operator with Schwartz range, so every weighted Hilbert–Schmidt factor of finite norm changes differentiably in that norm. The difference of the two costs is, up to sign, $2\langle U_t g,X U_t g\rangle$ in form sense. Stationarity yields, with inner products linear in the second entry,
$$
 \operatorname{Im}\big(\langle g,Xv\rangle \langle v,g\rangle\big)=0
 \quad\text{for all Schwartz }v. \tag{5}
$$
The two linear functionals $v\mapsto\langle g,Xv\rangle$ and $v\mapsto\langle g,v\rangle$ must be real proportional. Indeed fix the second value to one and add arbitrary complex multiples of any vector in its kernel. Thus $Xg=\lambda g$ distributionally for real $\lambda$, impossible for a nonzero $L^2$ vector. Fourier interchange gives the same result for the other sign.

Equivalently, the **actual ranges** of the square roots of adjacent effects have trivial intersection. A vector $g=F_i^{1/2}v$ gives $|g\rangle\langle g|\le\|v\|^2 F_i$ by Cauchy–Schwarz. Rescale if it lies in both ranges. No assertion about closed supports is needed.

## 5. Excluding loss of strong convergence

Suppose now $D(E)\to C$ along the extracted subsequence. Write $A_i$ for the four moving effects and $F_i$ for their limits. For any bounded vectors $h_n$, a weak subsequential limit $g_i$ of $A_i h_n$ satisfies
$$
 |\langle f,g_i\rangle|\le (\sup_n\|h_n\|)\langle f,F_i f\rangle^{1/2}.
$$
This follows from $A_i^2\le A_i$, and gives a rank-one domination after rescaling. If $h_n\rightharpoonup0$, the four limits sum to zero by (i).

First take $h_n$ supported on $X>R_n$ with $R_n\to\infty$. Such vectors are weakly null. The two effects with negative position sign have wrong weight $X_+$ of trace at most $D(E)$ each, by translation. Their outputs on $h_n$ tend to zero in norm, since the squared operator norm on that half-line is at most $D(E)/R_n$. The remaining two column limits sum to zero, so either both vanish or a common nonzero rank-one operator is dominated up to scaling by two adjacent effects. Section 4 excludes the latter. The same applies to either tail of either variable. Every weak cluster point is zero in these tests.

For general bounded weakly null $h_n$ choose $R_n\uparrow\infty$ sufficiently slowly that
$$
 \|1_{|Y|\le R_n}1_{|X|\le R_n} h_n\|\to0 .
$$
This is possible by a diagonal choice since the product for any fixed radius is Hilbert–Schmidt by the mixed Fourier kernel. Split first into the two position tails and the central part, then split the central part by the momentum cutoffs. This is an exact sum, with four tails already handled and a norm-small remainder. Therefore $A_i h_n\rightharpoonup0$ for every such sequence. For fixed $f$ take $h_n=(A_i-F_i)f$. Then
$$
 \|h_n\|^2=\langle f,(A_i-F_i)h_n\rangle\to0 .
$$
Thus all four effects converge strongly. This step uses minimization. Weak convergence alone would be insufficient to pass a projection defect to the limit.

## 6. The topological obstruction at a single crossing

In this section **any** four-effect measurement with $J(F)<\infty$ suffices. Put $A=F_{++}$, $B=A+F_{-+}$ and $Q=1_{Y>0}$. We prove
$$
 \operatorname{spec}_{\rm ess}(A)=[0,1]. \tag{6}
$$

### Local operator estimates

For every bounded compactly supported multiplier $f(X)$, $f(X)(B-Q)$ is compact. Indeed in $|Y|>1$ the wrong signs control $B$ on $Y<-1$ and $I-B$ on $Y>1$ in Hilbert–Schmidt norm on the indicated side, using $0\le B^2\le B$ and the corresponding inequality for $I-B$. On $|Y|\le1$ use the Hilbert–Schmidt product $f(X)1_{|Y|\le1}$. This proves the assertion by splitting **on the left** of $B-Q$ with the momentum projections, and adjoints give the right version.

If $f$ is also supported away from zero on $x>0$, then $f(X)(A-Q)$ is compact, since $f(X)F_{-+}$ is Hilbert–Schmidt by the position loss. On $x<0$ away from zero, $f(X)A$ is Hilbert–Schmidt. These statements hold on either side of the operator.

We claim that $[A,u(X)]$ is compact whenever $u$ is continuous with $u-1$ vanishing at infinity. It suffices by uniform approximation to take smooth $u$ equal to one outside a compact set and constant near zero. For $Q$ the commutator is Hilbert–Schmidt by the kernel proportional to $(u(x)-u(y))/(x-y)$, square integrable by smoothness and constancy on the tails. Here the off-diagonal kernel of $Q$ is $i/(2\pi(x-y))$, by exponential damping in the half-line Fourier integral, and the diagonal term cancels.

For clarity, on a bounded position box split at a small radius inside the constant region about zero. Between two points of the central interval the commutator vanishes. Each remaining block has a row or column away from zero. Replace $A$ there by $Q$ or zero modulo compacts using the local estimates. Thus the compression to each such box is compact. To control the omitted part put $f=u-1$. For large $R$ it suffices to control $1_{|X|>R} A f(X)$ and the adjoint version. On the negative tail $1_{X<-R} A$ has norm at most $\sqrt{J(F)/R}$. On the positive tail replace $A$ by $B$ with the same error bound. The factor $(B-Q) f(X)$ is compact, so its tail tends to zero in norm. Finally the positive tail of $Qf(X)$ tends to zero by the square-integrable separated kernel there. This proves the claim, including when the loop takes a nontrivial value at zero.

### Moving a loop through zero

Suppose a point of $(0,1)$ were missing from the essential spectrum. Choose continuous $p$ on $[0,1]$ rising from zero to one within a small open gap about this point, equal to zero below and one above. Then $P=p(A)$ is a projection modulo compact operators by continuous functional calculus in the Calkin algebra. It still commutes modulo compacts with the continuous multipliers above. The same local comparisons hold with $P$ in place of $A$ for continuous localized tests. For example, on a positive interval away from zero commute the multiplier past powers of $A$ and $Q$ modulo compacts and approximate $p$ uniformly by polynomials, using $p(Q)=Q$. The negative comparison uses $p(0)=0$.

For such a multiplier $u$ of modulus one,
$$
 T(u)=I+P(u(X)-I)
$$
is Fredholm, with inverse modulo compacts given by $T(\bar u)$. Take a continuous loop increasing its argument from 0 to $2\pi$ on a bounded subinterval of $x>0$, equal to one off that interval. By the local comparison its index equals that of $I+Q(u(X)-I)$. Translate the entire loop continuously until its support of variation is in $x<0$. This is a norm-continuous Fredholm path. At the negative end the index is zero by the negative comparison.

But the positive-end index is $-1$. To see this explicitly, deform the loop for **$Q$** to $v(x)=(x-i)/(x+i)$ by linearly interpolating continuous arguments with the same endpoint values $0,2\pi$ (use $\pi+2\arctan x$). The commutator property for $Q$ extends by uniform approximation along the path. With respect to $Q$ and $1-Q$, $I+Q(v-I)$ is block upper triangular with identity lower diagonal block. Multiplication by $v$ maps $Q L^2$ isometrically into itself with codimension one. In detail,
$$
 v(x)=1-2\int_0^\infty e^{-t} e^{itx}\,dt.
$$
In ordinary positive Fourier frequency $\xi=2y$ the restriction is $g(\xi)-2\int_0^\xi e^{-(\xi-s)}g(s)\,ds$. Its adjoint kernel solves $h(s)=2H(s)$ with $H(s)=\int_s^\infty e^{-(\xi-s)}h(\xi)\,d\xi$. Hence $H'=H-h=-H$ and the kernel is exactly the span of $e^{-s}$. This proves the index assertion. The contradiction establishes (6) since the essential spectrum is closed and $0\le A\le I$.

## 7. Spectral counts and the fixed-overhead corollary

On every sequence with $D(E)\to C$, the number of eigenvalues of $E$ in each fixed nonempty open interval $V\subset(0,1)$ tends to infinity. Otherwise extract a subsequence with counts bounded by some $M$ in $V$, and then simultaneous weak operator limits as in §3. By §5 we have $E\to A=F_{++}$ strongly. Choose a continuous $0\le f\le1$ supported in a compact subinterval of $V$, with $f(\lambda)=1$ at an interior point. Uniform polynomial approximation gives $f(E)\to f(A)$ strongly, and $\operatorname{Tr}f(E)\le M$. Testing finite orthonormal sums gives $\operatorname{Tr}f(A)\le M$, so $f(A)$ is compact. Yet (6) and continuous functional calculus modulo the compacts give $1\in\operatorname{spec}_{\rm ess}(f(A))$. This contradiction proves the count assertion.

**Alternative proof of the weaker corollary (1).** If the nonnegative liminf in (1) were zero, choose a subsequence and feasible states of ranks at most $n+k$ approaching the capped infima with photon errors $o(n^{-1/2})$. By (3), the scaled gap equals $2\sqrt\pi$ times the gap in $D$ at the infima. Consequently $D(E)\to C$. Extract the four effects as in Section 3. Section 5 gives $E=A_{++}^{(n)}\to A$ strongly. But the nonzero eigenvalues of $E$ lie in $(0,1]$ and sum to $n$, so
$$
 \operatorname{Tr}(E-E^2)\le \operatorname{rank}E-n\le k.
$$
Strong convergence of these contractions gives strong convergence of their squares. Testing finite orthonormal sums yields $\operatorname{Tr}(A-A^2)\le k$. This makes $A$ a projection modulo compact operators, contrary to (6). This completes (1).

## Appendix A. The upper comparison used in Section 3

We detail the portions of the Zhang–Cui construction needed here. No estimate for a growing finite rank cap is used.

**Finite cost.** Let $g$ be a real smooth cutoff equal to one near zero and zero on the tails, $0\le g\le1$, with smooth $a_\pm(z)=1_{\pm z>0}\sqrt{1-g(z)^2}$ (use a smooth angle). Put $\Pi_\pm(Z)=1_{\pm Z>0}$, $K=g(X)g(Y)$. Use the four effects
$$
 a_\sigma(X)\Pi_\tau(Y)a_\sigma(X)
 +g(X)a_\tau(Y)\Pi_\sigma(X)a_\tau(Y)g(X)+KK^*/4 .
$$
They sum to identity by summing the interior projections. For a smooth multiplier $h$ constant on each tail, the crossing $X_+^{1/2} h(Y)\Pi_-(X)$ is Hilbert–Schmidt. Its squared kernel integral is $\frac12\int_0^\infty t^2 |k_h(t)|^2 dt<\infty$, where $k_h(t)=\pi^{-1}\int e^{2ity}h(y)\,dy$ off zero in distributional sense. Indeed $t k_h$ is proportional to the transform of $h'$ and integration over the crossing at fixed difference gives $t^2/2$. The same holds after reflection and Fourier interchange. This bounds the first term's momentum loss, with zero position loss. In the second term's position loss drop the outer $g(X)$ by contraction next to the weight, then use the crossing estimate for $a_\tau$. For its momentum loss sum first over $\sigma$ and use $a_\tau(Y)^2\le\Pi_\tau(Y)$ with the crossing estimate for $g$. The last product has a rapidly decreasing smooth kernel. This gives finiteness.

**Lifting to the grid.** Take fixed smooth masks on the unit scale, dilated by $L$. One mask $s$ equals one on $[-L/8,L/8]$ and is supported on $[-L/4,L/4]$. The interior mask $d$ is supported on $[L/8,7L/8]$. Arrange $d^2+s^2+s(\cdot-L)^2=1$ on $[0,L]$ by complementary smooth angles with even $s$. For each $a,b_0\in\{s,d\}$ use $K=b_0(Y)a(X)$ and all grid translates. Their $K^*K$ sum to identity, summing the momentum masks first. For the base tile insert a measurement as $K^*F_oK$. A coordinate with $d$ always assigns index zero. A single $s$ assigns $0,-1$ by the corresponding sharp sign. With two $s$ use any fixed four-effect $F$ of finite cost and the same sign convention. Translate both effects and assigned cells. Collecting those assigned to cell $(0,0)$ defines $E$ satisfying (2). Each base outcome contributes once to $E$, translated back by its assigned index.

Charge the line through zero for each seam coordinate. For its weight square root $h(Z)=(\pm Z)_+^{1/2}$ the loss norm is $\|F_o^{1/2} K h(Z)\|_{\rm HS}$. Commuting $h$ through $K$ changes this by $o(1)$. For example, for position the squared commutator norm is bounded by a constant times
$$
 \int |k_{b_0}(t)|^2 t^2(1+\log_+(L/|t|))\,dt=O((1+\log L)/L).
$$
Indeed one position variable lies in the mask support. For distances to zero at most $2|t|$ use the square-root Hölder bound, elsewhere use the derivative bound and integrate $t^2/|x|$. The estimate follows on substituting $k_{b_0}(t)=L k_{\rm fixed}(Lt)$ with a Schwartz function. The adjoint and Fourier transform give the momentum estimate. After commuting, the single seam terms vanish and the double seam terms cost at most $J(F)$ together since $K$ is contractive. There are finitely many terms.

All remaining position weights vanish on the position mask. For momentum, after removal of the seam line when applicable, the uncharged weight is zero within distance $L/8$ of the momentum mask support and bounded by a constant times $L+y^2/L$ everywhere. This follows from the formula for $b$ shifted to the assigned cell. Drop the outcome effect by contraction. The remaining trace is at most a constant times
$$
 L\int_{|t|\ge L/8} (L+t^2/L)|k_a(t)|^2\,dt=o(1)
$$
by the momentum kernel of $K$ and the same Schwartz scaling. Thus $D(E)\le J(F)+o(1)$, with finite energy and exact constraints. Take the limsup, then the infimum over $F$. This proves the upper comparison.
