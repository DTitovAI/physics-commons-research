# Smooth pair data incompatible with positive-temperature Gibbs equilibrium

Denis Titov · Independent researcher

## 1. Claim and conventions

The [question PC-12568](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12568) concerns exact equality at fixed density. We give a negative answer to the universal, positive-temperature version of the [Zhang–Torquato conjecture, §VII](https://arxiv.org/abs/2004.02378). The obstruction applies to *every* point process matching the two-point data. It does not assume the proposed match has the higher correlations of our construction.

We use the classical continuum configurational reference, with Lebesgue positions, indistinguishability and fixed positive temperature. Two separate conclusions specify the scope.

1. No match has absolutely continuous conditional positions in bounded windows given the exterior and the count, on nonempty count sectors. This rules out ordinary local Gibbs specifications, including number-constrained ones.
2. No match has finite specific relative entropy with respect to a homogeneous Poisson process. This separately rules out bulk limits of positive-temperature Gibbs distributions at bounded extensive entropy cost. At fixed number density this cost is automatic for stable interactions with finite specific free energy, and also via a two-temperature pressure bound below. The proof does not need a local specification for this second route.

The results allow hard exclusions, long range and deterministic neutralizing backgrounds under the respective conventions. A singular reference supported on prescribed configurations, a zero-temperature ensemble, a superextensive collapse or a limit of constraints with no finite thermodynamic cost is outside these statements. We make no assumption of short-range forces or a nonzero isothermal compressibility. Indeed the proofs do not use additivity over pairs.

**Theorem.** In dimension two at density one there is a stationary isotropic simple point process with smooth radial pair function $g$ for which $g-1$ is Schwartz. The structure factor in cycles per unit length is the ordinary function $S(k)=g(k)$. Both are strictly positive at every nonzero argument. There are no nonzero Bragg peaks and no open spectral hole. Nevertheless both conclusions above hold. Each realization in this example is a translated lattice, with shape sampled once. The ensemble is homogeneous but not ergodic. Section 4 also gives a quantitative obstruction to approximating the spectrum at bounded specific entropy cost. Section 6 supplies a separate ergodic example with absolutely continuous finite windows and a spectral gap.

We use the transform $\widehat f(k)=\int e^{-2\pi i k\cdot x}f(x)\,dx$, excluding the forward beam in the structure factor. For a stationary process of intensity one, $g$ is the density of the reduced second factorial moment measure. For Schwartz tests the variance formula is
$$
 {\rm Var}\!\int f\,d\Xi=\int|\widehat f(k)|^2 S(k)\,dk,\qquad S=1+\widehat{g-1}.
 \tag{1}
$$
Equivalently one may use a positive spectral measure on the right. This follows by separating equal and distinct points in the square. Dilation changes unit density to any prescribed density, and the Poisson comparison scales with it.

## 2. A smooth target without a spectral gap

Let $A$ be a random real $2\times2$ matrix of determinant one. Use the invariant volume obtained by restricting Lebesgue measure on matrices with the factor $\delta(\det A-1)$. Explicitly write its columns as
$$
 u,\quad Ju/|u|^2+w u/|u|,\qquad
 d\mu=\frac{d^2u\,dw}{|u|},
$$
where $J$ rotates through a positive right angle. Indeed in the orthonormal frame of $u$ the determinant is $|u|$ times the perpendicular component of the second column. The restriction is invariant under left and right rotations, also directly by the determinant and the ambient change of variables.

Use probability proportional to $W({\rm tr}(A^tA))\,d\mu$ where
$$
 W(t)=\frac{2}{\pi}\int_t^\infty\frac{z e^{-z^2}}{\sqrt{z-t}}\,dz.
$$
This is a way to prescribe an explicit column density. For $a>0$ we have
$$
 \int_{\mathbb R} W(a+w^2)\,dw
 =\frac{2}{\pi}\int_a^\infty z e^{-z^2}
 \left(\int_{-\sqrt{z-a}}^{\sqrt{z-a}}\frac{dw}{\sqrt{z-a-w^2}}\right)dz
 =e^{-a^2}.
$$
Thus $A e_1$ has planar density
$$
 F(x)=\frac{c}{|x|}\exp[-(|x|^2+|x|^{-2})^2],\qquad
 c^{-1}=2\pi\int_0^\infty e^{-(r^2+r^{-2})^2}\,dr .
 \tag{2}
$$
Set $F(0)=0$. This proves finiteness and normalization. $F$ is smooth and flat at zero and rapidly decreasing with all derivatives at infinity. The matrix law has moments of every order for the norm and inverse norm by the column laws and $\det A=1$.

Independently take $U$ uniform on $[0,1)^2$ and put $\Xi=A(\mathbb Z^2+U)$. The shift yields stationarity even at fixed $A$ and the covolume is one in every sample. Rotation invariance on the left gives isotropy, and rotations on the right give the displacement density for $A n$ from (2). Averaging the reduced pair measure $\sum_{n\ne0}\delta_{An}$ gives
$$
 g(x)=\sum_{0\ne n\in\mathbb Z^2}|n|^{-2} F(x/|n|).
 \tag{3}
$$
Reflection symmetry follows too by reflecting both the ambient plane and an integer axis. The sum is positive for $x\ne0$ and locally smooth, including a flat zero at the origin. For $0<|x|\le1$ it is bounded by $C e^{-c_0/|x|^4}$ for some $c_0>0$. To see this, split the exponential $e^{-|n|^4/|x|^4}$ into parts absorbing powers of $|n|,1/|x|$, a summable factor in $n$, and the claimed common bound. Differentiated terms obey the same kind of estimate for each fixed derivative.

For the behavior at infinity put $G(v)=|v|^{-2}F(e_1/|v|)$ for $v\ne0$ and $G(0)=0$. This is Schwartz with integral one by radial inversion. At $R=|x|>0$, Poisson summation gives
$$
 g(x)=R^{-2}\sum_{n\in\mathbb Z^2}G(n/R)
     =1+\sum_{m\ne0}\widehat G(Rm).
$$
Every fixed number of derivatives in $R$ preserves decay faster than any power for $R\ge1$. Thus $g-1$ is Schwartz. A second use of Poisson summation, now on each unit-covolume lattice, transforms the full reduced autocorrelation $\delta_0+g(x)dx$ into the average of $\sum_n\delta_{A^{-t}n}$. Interchange of average and pairing with a Schwartz test is justified by the norm moments above, or by (3) for nonnegative majorants. Since $A^{-t}=J A J^{-1}$, this has the same law at the lattice level. Removing the forward atom gives
$$
 S(k)=g(k).
$$
The equality is for the ensemble specified in the problem. A typical individual lattice has discrete diffraction.

## 3. Exterior determination from pair data alone

Here and below let the dimension be $d$. Suppose the structure measure has a density in a neighborhood of zero satisfying
$$
 0\le S(k)\le C\exp(-c|k|^{-p}),\qquad p>0,
 \tag{4}
$$
including no atom at zero. A gap also suffices. The following cutoff argument is a special case of known rigidity principles, discussed in [review.md](review.md).

Take a real Schwartz function $f$ with smooth Fourier transform supported on the unit ball and $f(0)=1$. For any monomial $x^\alpha$ set $f_R(x)=x^\alpha f(x/R)$. Its transform is supported on the ball of radius $1/R$. Its squared integral is $O(R^{d+2|\alpha|})$. The variance of the full statistic therefore vanishes as $R\to\infty$. For a bounded Borel window $D$, the exterior predictor
$$
 \int f_R\,dx-\int_{D^c} f_R\,d\Xi
$$
converges in probability to $\int_D x^\alpha\,d\Xi$, by uniform convergence inside $D$ and almost sure local finiteness. The means here use density one. All these countably many moments are exterior measurable up to completion. They determine a finite measure on the compact closure of $D$ by polynomial approximation. Equivalently a regular conditional law has to agree on every moment and hence be a point mass. The argument only uses the common intensity and second moments.

There is positive probability of a nonempty window of positive volume. Conditional on the exterior and a fixed positive count, the ordinary continuum Gibbs kernel, when defined with finite positive normalizer, has a density proportional to the Boltzmann weight against symmetrized Lebesgue measure on positions. It has no atoms. This remains true with hard exclusions and any background terms in the energy. A point mass cannot be such a kernel. Conditioning also on the count is important because mere number rigidity would be consistent with a canonical specification.


## 4. A Poisson entropy obstruction for continuous particles

Write $\Pi$ for Poisson of intensity one and $Q$ for any stationary match. For cubes $C$ let $D_C=D(Q_C\Vert\Pi_C)$, using natural logarithms. We show
$$
 \liminf_{L\to\infty}|C_L|^{-1}D_{C_L}=\infty
 \quad\text{under (4) with }p>d.
 \tag{5}
$$
Here $C_L$ has side $L$. The same proof works for a spectral gap, taking any $p>d$. This part does not assume local absolute continuity of $Q$, rigidity of its exterior, or a given finite-window density formula. It transfers small spectral variance to an entropy cost **for the original point configurations**.

**Tests and separated boxes.** Choose a real band-limited Schwartz $f$ as before, now with $\partial_1 f\ge a>0$ on a small axis-aligned cube $B$ of positive volume. Such a function exists by rotating and translating a nonconstant one. Fix $R$ large. For centers $z$ on the grid $z\in L_0 R\mathbb Z^d$, use the statistic of $f((x-z)/R)$ and the box $B_z=z+RB$. Choose $L_0$ so large that the boxes are disjoint and
$$
 \sum_{0\ne j\in\mathbb Z^d}\sup_{u\in B}
       |\partial_1 f(L_0 j+u)|<a/2.
 \tag{6}
$$
Fix $\varepsilon=\exp(-c R^p/4)$. For the full statistic the variance is at most $C_f R^d e^{-cR^p}$. Thus the deviation from its known mean $R^d\int f$ exceeds $\varepsilon/2$ with probability tending to zero. Also $Q(B_z\text{ empty})\to0$. For the two examples this follows from the law of large numbers at fixed density. For any match it follows directly by using a nonnegative Schwartz test with integral one and compact Fourier support, dilated by a small fixed multiple of $R$ and centered inside $B_z$. Its normalized variance tends to zero. The expected contribution from outside $B_z$ can be made arbitrarily small by that choice of multiplier, by the intensity alone. Apply Markov and then take the multiplier to zero. Such a test is obtained by squaring a band-limited Schwartz function.

For fixed $R$, truncate all tests to a large observation cube $C_l$. Use centers for which the boxes are inside and which are at least $T_R$ from its boundary. The expected absolute truncation error per center is bounded by the $L^1$ tail of the scaled function beyond $T_R$. Choose $T_R$ finite so the probability of error greater than $\varepsilon/2$ is below $1/16$. It may be enormous. The order is to fix $R$ and only then let $l$ go to infinity. The number $m$ of centers satisfies $m/|C_l|\to(L_0 R)^{-d}$. Say a center is good if the box has a particle and the truncated statistic lies within $\varepsilon$ of its **full** mean. For large $R$ the failure probability at each center is at most $1/4$. Thus the event $E$ of at least $\lceil m/2\rceil$ good centers has $Q(E)\ge1/2$ by Markov, without independence.

**Poisson small balls.** Fix a set of $k=\lceil m/2\rceil$ centers. Under Poisson, bound the probability all are good by the expected number of ways of distinguishing one particle in each of these disjoint boxes while satisfying their test constraints. The factorial integration formula for unit Poisson integrates the $k$ distinguished positions with Lebesgue measure, leaving the other configuration independent Poisson. This identity also follows by expanding the Poisson series on the cube and cancelling the ordered selection factors.

Hold the remaining configuration and the last $d-1$ coordinates of the distinguished positions fixed. As the $k$ first coordinates vary, the vector of $k$ statistics is a smooth map on a product of intervals. Two parameter vectors at sup distance $s$ give outputs at sup distance at least $as/(2R)$. In fact at a maximizing index the own contribution changes by at least $as/R$, while (6) bounds the other changes by $as/(2R)$. Thus the preimage of the required product of intervals has volume at most $(4R\varepsilon/a)^k$ since each projection has diameter at most $4R\varepsilon/a$. Integrating the remaining coordinates costs at most $(C_B R^{d-1})^k$. A union bound gives
$$
 \Pi(E)\le 2^m(C_1 R^d\varepsilon)^k .
$$
There is no extra $k!$ since the boxes are labeled and disjoint. Conditioning on the entire configuration without removing the distinguished particles would not give this bound.

**Relative entropy.** Apply data processing for the indicator of $E$:
$$
 D_{C_l}\ge Q(E)\log(1/\Pi(E))-\log2.
$$
Dividing by volume and taking $l\to\infty$ gives, for large $R$,
$$
 \liminf_l D_{C_l}/|C_l|\ \ge\
 \frac{cR^p/16-(d/4)\log R-C_2}{(L_0R)^d}.
$$
Let $R\to\infty$ to prove (5). In particular a hole of fixed positive radius is unnecessary for the obstruction. The proof only exploits a sufficiently deep low-frequency deficit. The argument does not settle the borderline $p=d$.

### A quantitative bound at fixed spectral resolution

The argument also separates the target from any family with a common entropy budget. Let $\nu$ be the centered spectral measure of a stationary unit intensity process with locally finite second moments, in convention (1). Assume
$$
 \liminf_{l\to\infty}D_{C_l}/|C_l|\le H_0<\infty.
$$
There are dimension-dependent constants $b_d,D_d>0$ such that for every $R\ge1$,
$$
 J_R=\nu(\{|k|\le1/R\})\ \ge\
 b_d R^{-4d}\exp(-D_d H_0 R^d).
 \tag{6a}
$$
In particular this bound requires no prior spectral smoothness or periodicity.

To check the constants, fix a nonnegative Schwartz test $h$ of integral one with smooth transform supported on the unit ball, and a cube $B$ centered at zero with $\int_{B^c}h\le1/64$. Choose $f$ with the same frequency support condition and $\partial_1 f\ge a>0$ on this entire cube, by dilation from a smaller cube. Fix $L_0$ as in (6) for these choices. Increase $C_1$ in the small-ball bound to at least one and put $A=\max(1,\|\widehat h\|_\infty,\|\widehat f\|_\infty)$.

Suppose first $0<J_R\le1/(128 A^2)$. The scaled statistic of $h$, normalized by $R^d$, has variance at most $A^2 J_R$ and mean one. The probability of an empty box is at most $4 A^2 J_R+2/64\le1/16$ by comparing with $1/2$ and bounding the outside contribution. The unnormalized statistic of $f$ has variance at most $A^2 R^{2d}J_R$. Set $\varepsilon=8 A R^d\sqrt{J_R}$. The probability of an error larger than $\varepsilon/2$ is at most $1/16$. Truncate with another $1/16$ as before. Thus $Q(E)\ge1/2$. If $C_1 R^d\varepsilon<1$, the same Poisson and binary estimates give
$$
 H_0 (L_0 R)^d \ge -\tfrac12\log 2-\tfrac14\log(C_1 R^d\varepsilon).
$$
This inequality also holds when its right side is nonpositive. Substitution gives (6a) with $b_d=(32 A C_1)^{-2}$ and $D_d=8 L_0^d$. The case of larger $J_R$ satisfies it immediately. For $J_R=0$ the proof works for arbitrarily small positive $\varepsilon$, a contradiction.

For the planar example $J_R$ is at most $C' R^{-2} e^{-c_0 R^4}$. Fix any $H_0$ and choose one sufficiently large finite $R$. The right side of (6a) then exceeds the target band mass by a strictly positive amount. This difference bounds from below the error in integrated spectral mass in that band for **every** approximation with that budget. If the pair-density difference is integrable, its $L^1$ norm is at least this difference divided by the volume of the band, by the Fourier sup norm bound. There is no claim of a practically large numerical separation or of an obstruction to approximations with diverging budget.

## 5. Bulk thermodynamic limits

For clarity we give the finite-volume entropy check rather than assuming equivalence between Gibbs specifications and thermodynamic limits. Use a large periodic box $\Lambda$ and configurational law
$$
 dP_\Lambda=Z_\Lambda(\beta)^{-1}
 {\bf1}_{\mathcal A_\Lambda}\exp(-\beta U_\Lambda)\,d\Pi_\Lambda .
$$
A fixed number sector can be imposed via $\mathcal A_\Lambda$. At fixed density one its Poisson log probability is subextensive. A chemical potential can instead be included in the energy. Use a consistent energy origin, including any uniform background. Either of the following suffices for $D(P_\Lambda\Vert\Pi_\Lambda)=O(|\Lambda|)$:

* $U_\Lambda\ge-C|\Lambda|$ on the sector and $\log Z_\Lambda(\beta)\ge-C'|\Lambda|$. Use $D=-\beta\mathbb E U_\Lambda-\log Z_\Lambda$.
* Finite extensive log partition functions at $\beta$ and at some $\gamma>\beta$, with the same sector and energy. Jensen applied to $e^{-(\gamma-\beta)U_\Lambda}$ under $P_\Lambda$ gives
$$
 D(P_\Lambda\Vert\Pi_\Lambda)\le
 \frac{\beta\log Z_\Lambda(\gamma)-\gamma\log Z_\Lambda(\beta)}
      {\gamma-\beta}.
$$
This expression cancels any configuration-independent energy term. More generally finite energy and free energy per volume at the given temperature suffice.

For translation-invariant periodic laws, pack disjoint cubes of a fixed side $l$ in $\Lambda$. Relative entropy against product Poisson is superadditive over them by the chain rule. Invariance gives the same restriction law on each cube. Taking a local limit and using lower semicontinuity gives $D_{C_l}\le C'' |C_l|$ with the same constant for every $l$. For cubical free boxes with a volume-averaged bulk limit the same conclusion follows by averaging the packing over shifts in $[0,l)^d$: integrate the sum of the individual entropies over shifts to bound their integral over all cube origins by $l^d D(P_\Lambda\Vert\Pi_\Lambda)$, and apply convexity to the averaged restriction. Cube boundaries have zero mass under a stationary finite-intensity limit. This contradicts (5).

Consequently an attempt to evade the local density argument using a singular bulk limit would require diverging specific entropy cost. This conclusion also applies if only an invariant mixture of phases has the required pair law and that mixture is obtained with the indicated uniform volume bound. Numerical agreements on finite grids or at nonzero tolerance do not imply exact representability.


## 6. An ergodic target with densities on finite windows

Here is a separate way to avoid relying on the hidden shape variable. We construct a stationary ergodic process on the line. Its finite-window laws have densities relative to Poisson. Its pair function has a smooth version bounded below by a positive constant after a final superposition. There is a spectral gap about zero, with the forward beam removed. Unlike §2 we allow nonzero Bragg peaks away from this gap. In particular the smooth pair function need not tend to one in this example.

### 6.1. A random gap construction

We adapt the nonlinear Fourier cancellation method of Kargaev as presented by [Kolountzakis and Lev, §2](https://arxiv.org/abs/1505.06833). The random inputs, finite-window regularity argument and use for the Gibbs obstruction are detailed here.

For a bounded two-sided sequence $z$, denote its periodic distribution by $\mathscr F z(k)=\sum_j z_j e^{-2\pi i j k}$. For a smooth periodic multiplier $m$ let $T_m$ be convolution by its coefficients, so $\mathscr F T_m z=m\mathscr F z$. Fix an even real smooth cutoff $0\le\chi\le1$, equal to one on $[-a,a]$ for some $a>0$ and supported inside $(-1/2,1/2)$ before periodic extension. Put $P=I-T_\chi$. For independent identically distributed real $U_j$ with a smooth density positive on $(-\epsilon,\epsilon)$ and vanishing outside that interval, solve
$$
 X=P U-\sum_{q\ge2} T_{m_q} X^{[q]},
 \qquad m_q(k)=\chi(k)\frac{(-2\pi i k)^{q-1}}{q!}
 \tag{7}
$$
with the powers taken entrywise and symbols extended periodically from the unit interval centered at zero. Symmetry makes their convolution kernels real.

Here are existence details. By two integrations by parts the coefficient $\ell^1$ norm is bounded by a constant times the sum of the sup norms of a symbol and its second derivative. For $m_q$ this is at most $C_\chi(1+q)^2 C_0^q/q!$. Thus on the complex sequence space $\ell^\infty$ the nonlinear sum defines an entire map $R$, of size $O(r^2)$ and Lipschitz constant $O(r)$ on the ball of radius $r\le1$. Choose $r<1/8$ so the latter is below $1/4$, then $\epsilon$ so $2\epsilon\|P\|<r/2$. Iteration from zero converges uniformly for $\|U\|_\infty\le2\epsilon$. Its coordinate functions are continuous for the product topology on this box (summable kernels and uniform approximation) and holomorphic in any finite set of coordinates in the interior of their disks. The derivatives in finite blocks have the same product continuity on the smaller box by Cauchy's formula. The real solution is shift equivariant and is a factor of an independent sequence.

For $\Lambda=\sum_j\delta_{j+X_j}$, in $(-a,a)$ one has
$$
 \widehat\Lambda-\widehat{\sum_j\delta_j}
 =(-2\pi i k)\left(\mathscr F X+
       \sum_{q\ge2}\frac{(-2\pi i k)^{q-1}}{q!}\mathscr F(X^{[q]})\right)=0 .
$$
Expansion is valid on compactly supported smooth test functions by the same two-derivative summability estimate, now applied to the test times each Taylor coefficient. The last equality is (7) restricted to the band. Translating by an independent uniform $V\in[0,1)$ gives a stationary process of intensity one, with the same identity in the band since the sole lattice atom there is $\delta_0$. Thus every Schwartz statistic supported in frequency in the open band equals its Lebesgue mean deterministically. The configuration has a positive minimum spacing. Translation ergodicity follows from the unit-roof suspension: invariance under integer shifts leaves only the phase, and invariance under all translations makes that phase dependence constant.

### 6.2. Why the finite distributions are regular

Let $I$ be any finite set of indices. The determinant $D_I(U)$ of the derivative of $X_I$ with respect to $U_I$ is real analytic in any finite block of inputs. At $U=0$ the derivative is $P_{II}$, a strictly positive definite matrix. Its quadratic form is the integral of $1-\chi$ against the squared modulus of a trigonometric polynomial, strictly positive for nonzero coefficients. Product continuity gives $\Pr(D_I\ne0)>0$ since the product law has zero in its support. In fact $D_I\ne0$ almost surely. Freeze all but finitely many inputs. The zero set in the free variables is either the entire open box or a Lebesgue-null set by real analyticity. Hence the indicator of $D_I=0$ is, up to null sets, measurable outside each finite block. It is independent of every finite cylinder and therefore independent of itself. This proves the claim. Conditional on the outside inputs, the local inverse theorem on countably many patches now gives an absolutely continuous law of $X_I$, for almost every outside input. This is a statement about outside **driving variables**, not the outside points.

A bounded window can meet only finitely many possible labels $j$. Marginalizing any subset of those coordinates and restricting to the event that exactly these labels are inside gives absolute continuity in every positive count sector. The empty sector is a Poisson atom. Mixing over $V$ preserves the conclusion.

For smoothness of pair densities one can shrink $r,\epsilon$ once more. Uniformly for $i\ne j$ the derivative of $X_i-X_j$ with respect to $U_i$ at zero is
$$
 1-\int\chi(k)\,dk+\int\chi(k)\cos(2\pi(i-j)k)\,dk
 =\int_{-1/2}^{1/2}(1-\chi(k))(1-\cos(2\pi(i-j)k))\,dk>0
$$
where the first integrals are on the same period. The infimum over all differences is positive by decay of the Fourier coefficients and strict positivity for every fixed difference. Since $\|DX-P\|_{\infty\to\infty}=O(r)$, this derivative stays uniformly positive. Conditional on all other inputs, one-variable change of variables gives a smooth density for the difference, extended by zero at its endpoints, with bounds for each derivative uniform in the labels and conditioning. Indeed the input density vanishes to all orders at the ends and Cauchy estimates bound the derivatives of the coordinate maps. Averaging preserves smoothness. Integrating the phase and summing the label of the first particle, the reduced pair measure is the sum over $j\ne0$ of the laws of $j+X_j-X_0$. Only finitely many terms meet any compact interval.

### 6.3. Removing forbidden distances while keeping ergodicity

Take two independent copies scaled to intensities $\lambda_1,\lambda_2>0$ with $\lambda_1+\lambda_2=1$ and irrational ratio. Their superposition is simple and stationary. It is ergodic: on the underlying product of two suspensions, separate functions of the two phases from functions of zero conditional mean given those phases. The latter have correlations tending to zero under large translations against any fixed square-integrable function. To see it first use finite sums of phase functions times bounded cylinder functions of the two independent driving sequences and subtract the phase-conditional mean. Both index shifts then tend uniformly to infinity, so the two cylinder blocks are disjoint and the centered correlation vanishes. Approximation in $L^2$ gives the assertion. The phase action alone is an irrational linear flow on a two-torus and is ergodic by the Fourier basis. Thus every invariant function is constant. The point process is a factor of this action.

Finite-window densities persist by comparison with two independent Poisson processes under superposition. The pair density is
$$
 \lambda_1^2 g_1(\lambda_1 x)+\lambda_2^2 g_1(\lambda_2 x)+2\lambda_1\lambda_2,
$$
where $g_1$ is the unit-intensity density above. Its positive floor is explicit. The centered statistics still vanish in the intersection of the two rescaled bands. Equations (1) and the cutoff arguments in §§3–5 apply to every match, even if the spectrum elsewhere has atoms. The two examples have complementary strengths. The line construction in particular needs neither forbidden distances nor singular finite-window laws.

### Thermodynamic realization of the targets

Both targets have density one almost surely. They can also be taken as local limits with exactly $N=L^d$ points in cubes of integer side $L$, if that convention is preferred. Restrict to the cube, remove a uniform sample of any surplus or add the deficit as independent uniform points, periodically repeat the resulting cube and shift by a uniform phase in the cube. For the line the correction count is bounded because the displacement in each component is bounded. For the plane, the discrepancy before correction is bounded by the area of the boundary layer of thickness the diameter of a fundamental parallelogram. This is at most $C(LD+D^2)$ with $D$ a constant times $\|A\|$. Thus the expected fraction corrected tends to zero. After the uniform shift the probability of seeing a correction in a fixed bounded window tends to zero by its expected count. The probability of a periodic seam in that window also vanishes. Off the seam the original restricted law, before the count correction, has the stationary local distribution.

Local second moments converge as well. The number before additions in a fixed window is bounded uniformly in large $L$ by a constant in the line example and by a fixed polynomial in $D$ in the plane, by the same cell covering bound applied to the finitely many parts at a seam. Added points have uniformly bounded moments in the window by binomial sampling with at most $L^d$ trials. These bounds give uniform integrability of squared counts. This establishes convergence of pair measures against compactly supported continuous tests, without a claim of continuous pair densities for the finite boxes.
