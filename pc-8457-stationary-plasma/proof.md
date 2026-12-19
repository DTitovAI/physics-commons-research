# Surface order in a stationary three-dimensional Coulomb bulk

Denis Titov · Independent researcher

## Statement and scope

Let $X$ be any stationary point-process limit in the bulk of classical one-component jellium in three dimensions. The particle charge is one, $g(x)=1/|x|$, the inverse temperature $0<\beta<\infty$ is fixed and the intensity and limiting background density are $\rho>0$. Then there exists a jointly stationary extension with a voltage $U$ satisfying

$$
-\Delta U=4\pi(X-\rho\,dx),\qquad
\mathbb E\int_{[0,1]^3}|U(x)|^2\,dx<\infty.                 \tag{1}
$$

In particular, at every radius,

$$
\operatorname{Var} X(B_r)\le C r^2.                          \tag{2}
$$

Here a bulk limit is a local weak limit seen in windows eventually inside the plasma, with room for every fixed enlargement. We prove the assertion using only the finite Gibbs rule for moving one particle inside such a window, specified below. The rule follows from the Coulomb Hamiltonian. In particular one can take arbitrary deterministic bulk centres in the usual quadratic trap if the limiting point process is stationary of the stipulated intensity. One need not average the centres in the statement, or have convergence of any finite-system voltage. The background may have densities $u_j$ tending to $\rho$. No uniform moment assumptions on the finite point processes will be made.

The earlier [periodic calculation, PC-1322](https://github.com/OpenRSI-Foundation/physics-commons/issues/1841) used two particle-number sectors, a mean-zero Green function and a spatial integration by parts. Here a move in one sector fixes a local additive constant. A bounded-above concave test transfers control from occupied neighbourhoods to all locations, including voids. The ball multiplier in Section 5 is the earlier one.

## 1. The finite move

For a ball $D$ well inside a finite gas write $Y$ for its particle configuration (including particles outside $D$ if desired), $n_D=Y(D)$, $V=|D|$. In $D$ use a potential $\Phi$ with
$$
\Delta\Phi=4\pi(u-Y),\qquad F_p=\lim_{x\to p}(\Phi(x)-g(x-p)).
$$
The constant is arbitrary and may depend on the configuration. Consider the drop in the Hamiltonian $H$ on moving $p\in Y\cap D$ to $y\in D$. For ordinary Coulomb interactions and the one-body background potential it is
$$
 H(Y)-H(Y-\delta_p+\delta_y)=F_p-\Phi(y)+g(y-p).
$$
Indeed $\Phi$ is the sum of the point potentials and the one-body potential. The latter has Laplacian $4\pi u$ in $D$. An arbitrary harmonic addition from fixed exterior data causes no error. This includes hard walls outside $D$ and a quadratic potential $(2\pi u/3)|x|^2$ up to affine terms. Only the inequality
$$
 H(Y)-H(Y-\delta_p+\delta_y)\ \ge\ F_p-\Phi(y)-C_*             \tag{3}
$$
is needed with $C_*$ bounded independently of the growing windows. For translation-invariant periodic Green functions the extra term in the drop is $G_L(y-p)-\lim_{x\to0}(G_L(x)-g(x))$, bounded below by $-C/L$ by scaling. The same proof works whenever (3) holds. All particle positions in $D$ are available for the move.

If $A$ is the event $1\le n_D\le K$, integration against the Gibbs density gives
$$
 \mathbb E\left[{\bf1}_A\sum_{p\in Y\cap D}\int_D
 e^{\beta(H(Y)-H(Y-\delta_p+\delta_y))}\,dy\right]
 =V\mathbb E[{\bf1}_A n_D].                                 \tag{4}
$$
For each label integrate first over its old position in $D$, then use $y$ as its position. Membership in $A$ is unchanged. One can condition on all exterior data and the local count. Thus (4) also applies with arbitrary mixtures of sectors.

On $A$ choose
$$
 c=\beta^{-1}\log\left(V^{-1}\sum_{p\in Y\cap D}e^{\beta F_p}\right),
 \quad U_D=\Phi-c,\qquad d_p=F_p-c .
$$
Now
$$
 \sum_{p\in Y\cap D} e^{\beta d_p}=V,\qquad
 \mathbb E\left[{\bf1}_A\int_D e^{-\beta U_D}\right]
 \le e^{\beta C_*}\mathbb E[{\bf1}_A n_D].                   \tag{5}
$$
Indeed the sum of the integrands using $F_p-\Phi(y)$ in (4) is $V e^{-\beta U_D(y)}$. Both estimates concern the very same additive constant.

## 2. Choice of windows and bounds near particles

Take integer $R\to\infty$, $D=B_{4R}$ in the coordinates of the proposed limit, and a smooth nonnegative probability density $\chi_R(x)=R^{-3}\chi(x/R)$ supported in $B_R$. Fix a smooth radial probability density $\eta$ supported in $B_1$, strictly positive on the closed half ball. Set $Z=\eta*Y$ and $W=\eta*U_D$ in the interior on $A$.

Choose a diagonal sequence of finite systems as follows. At fixed $R$ use a finite $K_R$ so large that for the target process $X$
$$
 \mathbb E[X(D){\bf1}_{X(D)>K_R}]/V\le 1/R .
$$
This is possible using only intensity. Then choose the finite index sufficiently large that
$$
 \mathbb E[{\bf1}_A n_D]\le (\rho+1)V,\qquad
 \mathbb E\left[{\bf1}_A\int\chi_R(x-h)Z(x)\,dx\right]=\rho+o(1)   \tag{6}
$$
for each fixed shift $h$ in a countable grid of mesh $1/4$. At stage $R$ impose the second condition for the grid points of norm at most $R$, with errors $O(1/R)$. In fact each weight is bounded by $C/V$, the cutoffs make the functions bounded and $\partial D$ has zero count almost surely under $X$. The empty window contributes zero to the second expression. The target expectation without the cutoff is exactly $\rho$. Also require that the law viewed from an independent centre of density $\chi_R$ tend to $X$. At each fixed $R$ this follows from local convergence, continuity of translations and stationarity of $X$, so a diagonal choice in any weak convergence metric suffices. Use the given subsequence and increase the indices if needed for the bulk condition. This step does not assert stationarity of a finite law.

Write $\langle f\rangle_h=\mathbb E\int\chi_R(x-h) f(x)\,dx$. Bounds below for $|h|\le R$ also hold with any nonnegative weight supported in $B_{2R}$ and bounded by $C/V$. Define on $A$
$$
 L(x)=\int_{B_5(x)}(U_D)_-,\qquad
 D_+(x)=\max\big(\{0\}\cup\{d_p:p\in B_1(x)\}\big).
$$
By (5), Fubini and Jensen, both $L$ and $D_+$ have bounded exponential moments of some positive order in these weighted averages on $A$. For the maximum use $e^{\beta D_+}\le 1+\sum_{p\in B_1(x)} e^{\beta d_p}$. In particular $W_-\le C L$. These assertions are for $R$ sufficiently large.

Let $m=Y(B_1(x))>0$, choose any $p$ in this ball, and average $U_D$ over $B_4(p)$. The mean of the self-pole is bounded, the quadratic background contributes a bounded increment, and a different pole $q$ contributes its ball average minus $1/|p-q|$ relative to $d_p$. This difference is nonpositive by Newton's theorem. When $|p-q|\le2$, the average is at most $3/8$ and the subtracted value is at least $1/2$. The harmonic part contributes exactly its central value. Consequently
$$
 0\le \fint_{B_4(p)}(U_D)_+
 \le D_+(x)+C-(m-1)/8+C L(x).                              \tag{7}
$$
Also $W_+(x)\le C\fint_{B_4(p)}(U_D)_+$ since $B_1(x)\subset B_4(p)$. Hence for some $a>0$
$$
 \langle{\bf1}_A e^{a m}\rangle_h\le C,\qquad
 \langle{\bf1}_A Z{\bf1}_{W>t}\rangle_h\le C e^{-a t}\quad(t\ge0), \tag{8}
$$
decreasing $a$ if necessary. For the second estimate use $Z\le C m$ and apply Cauchy-Schwarz on $m>0$. Estimate (7) does not give an upper bound for $W$ deep in a hole.

## 3. Passing the upper tail across holes

For the tail calculation only put $W=+\infty$ off $A$. Let $b_t$ be smooth, nondecreasing and concave, with derivative one up to $t$, zero above $t+1$, and $b_t(s)=s$ for $s\le t$, where $t\ge0$. On $A$,
$$
 \Delta b_t(W)\le 4\pi b_t'(W)(u-Z).
$$
Test against $\chi_R(x-h)$ and integrate by parts twice. The error from $\Delta\chi_R$ is at most $C(1+t)R^{-2}$ in expectation using $|b_t(W)|\le t+1+W_-$, (5) and the weight bound for $R^2|\Delta\chi_R|$. Therefore
$$
 u\langle{\bf1}_A b_t'(W)\rangle_h
 \ge \langle{\bf1}_A Z b_t'(W)\rangle_h - C(1+t)R^{-2}
 \ge \rho-o(1)-Ce^{-at}-C(1+t)R^{-2}.                      \tag{9}
$$
The last step uses (6) and (8). Since $u\to\rho>0$ and $b_t'\le{\bf1}_{(-\infty,t+1]}$, for each fixed grid shift
$$
 \limsup_{R\to\infty}\langle{\bf1}_{A^c}
       +{\bf1}_A{\bf1}_{W>t+1}\rangle_h\le C e^{-at}.        \tag{10}
$$
In particular $\mathbb P(A^c)\to0$, even though the original hypothesis did not exclude an empty component explicitly. It is important to take $R\to\infty$ at fixed $t$ first. There is no assumed moment of the positive voltage in the integration by parts.

## 4. Stationary voltage

Replace the voltage by zero off $A$, extend it by zero outside $D$, and translate the finite configuration and this voltage to the independent centre $z$ with density $\chi_R$. The joint laws are tight in the vague topology and strong $L^2_{\rm loc}$ respectively. Here are details of the second assertion.

On each fixed compact window about $z$, the negative part has tight integral by (5). The values $W(z+h)$ on any fixed finite grid are tight by (10) and the negative-part estimate. At each such point
$$
 (\eta*(U_D)_+)(z+h)= W(z+h)+(\eta*(U_D)_-)(z+h)
$$
on $A$. A finite cover by the half balls bounds the local positive integral in probability as well. Local counts are tight by marginal convergence. In a larger ball subtract the Newton potentials of the points in it and the polynomial $(2\pi u/3)|x-z|^2$. The remainder is harmonic, with tight local $L^1$ bound, so interior estimates give relative compactness on any smaller ball on sets of probability arbitrarily close to one. Sums of a bounded number of translates of $g$ with centres in a bounded set are relatively compact in local $L^2$ by continuity of translation and $g\in L^2_{\rm loc}$ in dimension three. Exhaust by balls. The discarded event has vanishing probability.

A joint subsequential limit $(X,U)$ obeys (1)'s distributional equation by local passage on $A$. It is stationary since translating the independent centre by a fixed vector changes its density by $o(1)$ in $L^1$. The chosen gauge, event and extension were all fixed **before** drawing the centre. The limiting mollification $W_\infty=\eta*U$ has finite second moment at zero by continuity of the pairing, (5) and (10). The limiting unit-ball count has finite second moment by (8) and the null boundary property.

Finally $q=g-\eta*g$ is supported in the unit ball by Newton's theorem and belongs to $L^2$. Convolution with the compactly supported distribution $q$ gives
$$
 U-W_\infty=q*(X-\rho\,dx)
$$
directly from the Laplacians, with no unknown harmonic correction. On a unit cube the squared $L^2$ norm of the particle part is bounded by $\|q\|_2^2$ times the squared count in a fixed enlargement. Cover the enlargement by finitely many unit balls. This proves (1).

## 5. Sharp balls

For the stationary field use the finite power measure $\mu$ normalized by $\mathbb E[U(0)U(x)]=\int e^{ik\cdot x}\,d\mu(k)$, allowing an invariant random constant. Equivalently apply Bochner's theorem to the mean-square continuous representative obtained by smoothing and taking the mean-square limit. Indeed by stationarity the mean-square difference of two smoothings at zero is the expected squared $L^2$ difference on a unit cube, which tends to zero by (1). With the unnormalized Fourier transform of the ball,
$$
 \frac{|k|^2}{4\pi r}\widehat{\mathbf1}_{B_r}(k)
 =\frac{\sin(r|k|)}{r|k|}-\cos(r|k|)=b(r|k|),\qquad b(0)=0 .
$$
Thus $r^{-2}\operatorname{Var} X(B_r)=\int b(r|k|)^2\,d\mu(k)\le4\mu(\mathbb R^3)$. First smooth the indicator, apply (1), then remove the smoothing by dominated convergence on the spectral side and local second moments on the count side. This proves (2) without a sum over frequency bands, an assumption on decay of correlations or a restriction on positive temperature.
