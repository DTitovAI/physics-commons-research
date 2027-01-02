# Convexity in electron number via density contrasts, forbidden balls and remote perturbations

Denis Titov · [PC-1320](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1320)

## 1. Statements and scope

Write $E_j(V)$ for the infimum in the spin-$1/2$ antisymmetric sector on $\mathbb R^3$ with kinetic energy $K=-\sum_i\Delta_i/2$, pair cost $P=\sum_{i<k}|x_i-x_k|^{-1}$ and field $\sum_i V(x_i)$. Set $E_0=0$. We characterize $\mathcal C$, the fields with
$$
 D_n(V)=E_n(V)-(E_{n-1}(V)+E_{n+1}(V))/2\le0\qquad(n\ge1).
$$
A **positive** defect here means a failure of convexity.

* Theorem 1 gives a necessary and sufficient test for **all** admissible fields, including simultaneous tests for families of bounded perturbations. The forbidden regions (3a) use one universal library for every standard energy form. The test uses density differences and kinetic plus pair costs. It gives the exact distance in sup norm to any strict failure. No existence of ground states is required.
* Theorem 2 gives a single effectively enumerable list of forbidden open balls in $X=L^{3/2}(\mathbb R^3)+C_0(\mathbb R^3)$. Membership in $\mathcal C$ on this space is exactly avoidance of that list. The centers and radii are constructed without the field being tested. Each negative answer has a finite strict certificate given access to norm approximations of the field.
* Theorem 3 determines a strong instability. In every neighborhood of **each** field in $X$, violations can alternate with strict convexity for arbitrarily long consecutive runs arbitrarily late in the sequence, with strictly positive ionization energies throughout the run. This can be forced by remote, arbitrarily weak, attractive perturbations. It also holds in total variation for charge distributions at any prescribed positive total nuclear charge. In each stated complete space such runs occur on a dense $G_\delta$.

These are infinite criteria. They give neither a finite terminating decision procedure for membership nor a verdict for the entire integer-nuclear-charge subclass. The latter is a distinct physical question. See [Lewin, Open Problem 2](https://doi.org/10.5802/crphys.249), [Di Marino, Lewin and Nenna](https://arxiv.org/abs/2409.08632) and the [2026 counterexample paper listed on the card](https://doi.org/10.1021/acs.jpclett.5c03648).

[Chen, submission #3020](https://github.com/OpenRSI-Foundation/physics-commons/issues/3020) already gives a countable convexity test, closed convex failure pieces for regular fields, and sharp Borel complexity results for local topologies. Its [proof](https://github.com/bochencs/pc1320-many-electron-convexity-characterization/blob/f5d073027542ab115c7d8a530f2999322aac189e/PROOF.md) also uses finite boxes, separated wells and reservoirs. We take no priority for these devices or for the existence of counterexamples. The differences here are the simultaneous density test and exact perturbation radius, effective open balls in a global norm, and implantation of strict alternating runs into an arbitrary decaying background, including the fixed-total-charge conclusion.

## 2. A geometric criterion in every bounded-perturbation class

For sector $j>0$ take all normalized antisymmetric $H^1$ trial functions including spin. Record $(\rho,k)$, the usual spin-summed one-body density of integral $j$ and $k=\langle K+P\rangle$. The latter is finite by the three-dimensional Hardy inequality in one coordinate with the other held fixed and Cauchy–Schwarz. This library is independent of the external field. In sector zero use $(0,0)$.

Choose a reference field $U$ and form $M_j$ by keeping the entries with $\int |U|\rho<\infty$, replacing $k$ by $t=k+\int U\rho$, and taking finite convex combinations. The same library works for every $V=U+w$, $w\in L^\infty$. For bounded fields use $U=0$. Even for unbounded fields one may take the pointwise integer part of $V$ for $U$.

This describes the standard semibounded energy form and its closure. More generally if an admissible Hamiltonian is specified by another fixed semibounded self-adjoint realization, take the densities and form values on a normalized form core of that reference realization and take the same convex hull. Transport the realization by bounded addition. This version applies to every fixed realization because bounded addition preserves the form core. A bare singular coefficient cannot specify extra extension data if these are left ambiguous. In all cases the only property used is
$$
 E_j(U+w)=\inf_{(\rho,t)\in M_j}\big(t+\langle w,\rho\rangle\big),
 \qquad \langle w,\rho\rangle=\int w\rho. \tag{1}
$$
This is the form variational principle. Convex combinations preserve the infimum.

Set $P_n=(M_{n-1}+M_{n+1})/2$. For $p=(\eta,b)\in P_n$, $q=(\rho,t)\in M_n$, use
$$
 \sigma_{qp}=\rho-\eta,\qquad d_{qp}=t-b+\langle w,\sigma_{qp}\rangle .
$$
Each contrast has integral zero. For a nonempty weak-star compact convex subset $B$ of real $L^\infty$, write $h_B(\sigma)=\sup_{a\in B}\langle a,\sigma\rangle$.

**Theorem 1.** The entire family $V+B$ belongs to $\mathcal C$ if and only if for every $n$, $p\in P_n$ and $\varepsilon>0$ there is a **single** $q\in M_n$ with
$$
 \boxed{d_{qp}+h_B(\sigma_{qp})\le\varepsilon.} \tag{2}
$$
Thus, for example, the price of robustness against all changes of height at most $r$ in a set $A$ is exactly $r\int_A|\rho-\eta|$. For changes restricted to $-r\le a\le0$ there, the price is $r\int_A(\eta-\rho)_+$. Set $B=\{0\}$ for a criterion at one field. One can restrict $p$ to pairs of pure entries in (2) since mixtures of their witnesses work by convexity.

In particular, the distance in $L^\infty$ perturbations to failure is
$$
 \boxed{\inf_{n\ge1,\ p\in P_n,\ \delta>0}\
     \sup_{q\in M_n}\frac{(\delta-d_{qp})_+}{\|\sigma_{qp}\|_1}.} \tag{3}
$$
Use $0/0=0$ and positive numerator divided by zero equal to $+\infty$. A zero distance alone does not decide membership. The zero-penalty test (2) does. Formula (3) uses no perturbed energies.

**Proof.** For fixed $p$ put $f_q(a)=d_{qp}+\langle a,\sigma_{qp}\rangle$. We have
$$
 \sup_{a\in B}D_n(V+a)=
 \sup_{p\in P_n}\sup_{a\in B}\inf_{q\in M_n}f_q(a)
 =\sup_{p\in P_n}\inf_{q\in M_n}\sup_{a\in B}f_q(a).
$$
The first identity follows from (1), with independent choices in the two neighboring sectors. For the second, fix $p$ and a number $s$ strictly greater than the inner maximin. The sets $f_q<s$ cover $B$. Choose a finite subcover by compactness. Its vector of values maps $B$ onto a compact convex set disjoint from the closed orthant $[s,\infty)^k$. Strict separation gives nonnegative weights summing to one with weighted value uniformly below $s$ on $B$. The weighted mixture is in $M_n$. Letting $s$ decrease proves the identity, since the other inequality is automatic. This proves (2), including the order of the quantifiers.

For a closed radius-$r$ ball, compactness is Banach–Alaoglu and the support function is $r\|\sigma\|_1$. Some perturbation in that ball gives positive defect exactly if some $n$, midpoint $p$, and margin $\delta>0$ have $d_{qp}+r\|\sigma_{qp}\|_1\ge\delta$ for every $q$. Solving these linear bounds on $r$ gives (3). This does not require attainment of the outer infimum.

One may use countable dense lists in a fixed chart. Shifted closed form domains are separable by the spectral theorem. Form convergence of normalized vectors implies convergence of the form values and $L^1$ convergence of densities by Cauchy–Schwarz. Rational finite mixtures suffice by continuity, since $h_B$ is Lipschitz in $L^1$ by uniform boundedness. For (3) this follows by applying (2) at each rational radius. The next result avoids even a field-specific choice of chart in the decaying case.

### Which tests actually cut out a region of fields?

There is a way to discard redundant tests **before** choosing $w$. Form the closed convex set
$$
 K_n=\overline{M_n+\{(0,t):t\ge0\}}^{\,L^1\times\mathbb R},
 \qquad H_n(\eta)=\inf\{t:(\eta,t)\in K_n\},
$$
with empty infimum $+\infty$. For each neighboring midpoint $p=(\eta,b)$ take the following region in the space of bounded perturbations
$$
 \mathcal U_p=\bigcup_{\delta>0}\bigcap_{(\rho,t)\in M_n}
  \{w:\langle w,\rho-\eta\rangle\ge b-t+\delta\}.
$$
The complement of $\mathcal C$ in the chart is precisely the union of $U+\mathcal U_p$ over all sectors and **only those midpoints lying outside $K_n$**. Each retained region is open, convex and nonempty. Its largest possible margin, interpreted as a supremum, is exactly the height gap $H_n(\eta)-b$. This gives a description by universal convex regions with a field-independent test of nonemptiness within each chart.

Indeed the margin at $w$ is the infimum of affine functions with slopes of $L^1$ norm at most $2n$, hence concave and Lipschitz. By the compact-ball calculation of Theorem 1 at base point $w=0$, its supremum over all bounded $w$ is
$$
 \lim_{r\to\infty}\inf_{(\rho,t)\in M_n}\big[t+r\|\rho-\eta\|_1\big]-b=H_n(\eta)-b .
$$
For the last equality, the infimum is unchanged on taking the closed upper hull. If the limit before subtracting $b$ is finite, near-minimizers have bounded costs above and below, and $\rho\to\eta$ in $L^1$. A convergent subsequence of the costs puts a point at $\eta$ in the hull. Conversely every such point bounds the infima above. The same reasoning handles infinite height.

**A single free hull on $X$.** Use $U=0$ and the very same inequalities with $w=V\in X$. The conclusion on nonempty regions and their best margins holds here too, and every nonempty region contains a **nonpositive smooth compact field**. Indeed (4) below gives continuity of pairing with $V$ along density sequences with bounded free cost converging in $L^1$, by approximation of $V$ in $X$ by bounded fields. Thus no larger margin is possible on $X$. For the reverse direction take a bounded separator within any desired accuracy. Subtract a constant so it is nonpositive, which costs nothing because both masses are $n$. Cutting it off to a large ball raises its integral against every trial density, while losing arbitrarily little against $\eta$. Convolving this compact field with a nonnegative smooth approximate identity of compact support cannot decrease the infimum of the middle-sector cost plus field integral, by translation invariance of the free library and averaging. Its integral against $\eta$ converges by $L^1$ translation continuity of $\eta$. This proves the assertion, including approximation of the optimal margin. Openness in $X$ follows from the continuity established below, since for fixed $p$ the margin equals $E_n(V)-b-\langle V,\eta\rangle$.

In this free hull the height above a neighboring density is finite. Indeed $f=\sqrt{\eta/n}$ belongs to $H^1$ by taking the norm of the vector of wavefunction slices with the appropriate mixture weights, whose norm gradient is bounded by the norm of its gradient. The one-dimensional marginal $g(s)=\int f(s,y,z)^2\,dy\,dz$ has $\sqrt g\in H^1(\mathbb R)$ by the same argument, so $g$ is bounded. Write $A(s)=\int_{-\infty}^s g$. The $n$ orbitals $f(x)\exp(2\pi i j A(x_1))$, $0\le j<n$, with the same spin, are orthonormal by integrating with respect to $dA$. They have finite kinetic energy because $g$ is bounded. Their determinant has density $\eta$ and finite pair cost. This is the standard equidensity orbital construction, included to show why the height test is well defined.

### A single collection of forbidden regions for all standard fields

Here we remove the chart choice from the classification, even for unbounded fields. In this paragraph use only the **free** heights $H_j$ above, with $U=0$. Write $\mathcal D_j$ for the densities of mass $j$ with finite height. Put $\mathcal D_0=\{0\}$ and $H_0(0)=0$. For each $\eta\in\mathcal D_n$ precompute from the free library
$$
 A_n(\eta)=\inf_{\rho_-\in\mathcal D_{n-1},\ \rho_+\in\mathcal D_{n+1},\
                      \rho_-+\rho_+=2\eta}
 \frac{H_{n-1}(\rho_-)+H_{n+1}(\rho_+)}{2},\qquad
 \Delta_n(\eta)=H_n(\eta)-A_n(\eta).
$$
Both costs are finite as justified below. Keep only densities with $\Delta_n(\eta)>0$. Each retained density defines a forbidden region by the following field tests.
1. Require $\int |V|\eta<\infty$.
2. Require some $\delta>0$ such that for **every** $\rho\in\mathcal D_n$ with $\int |V|\rho<\infty$,
$$
        \int V(\rho-\eta)\ \ge\ A_n(\eta)-H_n(\rho)+\delta. \tag{3a}
$$

**Classification.** A standard admissible field belongs to $\mathcal C$ exactly when it lies in none of these regions. Every listed region is nonempty. The supremum of its permissible margins $\delta$ over all fields is the field-independent number $\Delta_n(\eta)$. Even smooth compact nonpositive fields suffice for that supremum. For fields in $X$ the integrability masks are automatic, so each region is convex and open. In particular, the test compares the given field with a fixed collection of density contrasts, without any eigenvalues or minimizing states for that field as inputs.

We supply the details because $L^1$ convergence of densities alone would **not** justify pairing with arbitrary singular fields. The free height is the canonical mixed-state constrained-search functional. For context see [Lewin, Lieb and Seiringer](https://arxiv.org/abs/1912.10424). [Di Marino, Lewin and Nenna, Theorems 1 and 2](https://arxiv.org/pdf/2409.08632) already relate convexity to equality of canonical and grand-canonical energies at a given field, and the all-fields assertion to equality of universal functionals. The above regions use just the **two adjacent sectors** at a specified $n$, give a test at each individual field and describe precisely the possible margins for one density. We use the standard underlying density theory without claiming it as new.

To check exact realization at finite height, take finite mixed states $\Gamma_i$ of trace one with densities tending in $L^1$ to $\rho$, and free costs converging to $H_j(\rho)$, using the upper hull definition. If the free costs were lower along a subsequence, the same closure would give a strictly smaller height. Their kinetic expectations are bounded. They are tight in configuration space since the probability of any particle leaving a large ball is bounded by the integral of its complement against the one-body density. Let $\chi$ be a smooth symmetric cutoff in all particle coordinates, equal to one on the product of these balls and supported in a larger product box. Then
$$
 \|\Gamma_i-\chi\Gamma_i\chi\|_{\rm tr}
 \le2\sqrt{\operatorname{Tr}((1-\chi)^2\Gamma_i)}
$$
by factoring through $\sqrt{\Gamma_i}$ and applying Hilbert–Schmidt Cauchy–Schwarz. At fixed box size the cut states have bounded Dirichlet kinetic expectation by the product rule. A projection onto kinetic modes below $T$ loses at most a constant divided by $T$ in trace, so the same estimate gives uniform finite-dimensional approximation. Thus a subsequence converges in trace norm. The limit has the exact density, since testing against bounded multiplication functions costs at most $j$ times the trace norm difference. Free energy is lower semicontinuous by bounded spectral truncation of the positive free operator. Conversely a countable ensemble of finite cost is approximated, including its density and cost, by its normalized spectral truncations of finite rank. This proves exact realization and identifies the height.

Consequently $\mathcal D_j$ consists precisely of nonnegative densities of mass $j$ with square root in $H^1$, by the norm-gradient and determinant arguments above, now also for countable ensembles. In particular the two scaled densities $(n\pm1)\eta/n$ show that $A_n$ is finite. Every admissible density pair with midpoint $\eta$ satisfies $\rho_\pm\le2\eta$. Every exact ensemble at density $\rho$ with $\int|V|\rho<\infty$ has absolutely summable field expectations by positivity and spectral decomposition. Its components with positive weight are therefore legitimate trial states for the standard form. This proves the constrained-search identity $E_j(V)=\inf_\rho(H_j(\rho)+\int V\rho)$ with exactly the finite-integral mask above. Taking the infimum in the two adjacent sectors by first fixing the midpoint gives $(E_{n-1}+E_{n+1})/2=\inf_\eta(A_n(\eta)+\int V\eta)$ with the same mask. A strict defect is equivalent to (3a) for some $\eta$. Substituting $\rho=\eta$ bounds its margin by $\Delta_n(\eta)$. Conversely, the closed-hull penalty limit and the smooth separator approximation above apply at any such $\eta$ with intercept $b=A_n(\eta)$. They yield every strictly smaller positive margin. This finishes the classification.

A useful quantitative restatement is that failure at $n$ occurs if and only if for some retained $\eta$ the cost of forcing the density to equal $\eta$ in sector $n$, above its unconstrained infimum at $V$, is strictly smaller than the universal saving $\Delta_n(\eta)$. Equality at a boundary alone does not count as failure.

## 3. One list of balls for decaying fields

Equip $X$ with the infimum of $\|f\|_{3/2}+\|g\|_\infty$ over decompositions $V=f+g$, $g\in C_0$. This Banach space is the quotient of the direct sum by the closed kernel of addition (both summands embed in distributions). Rational continuous compactly supported piecewise affine functions on rational triangulations are dense. We call them simple fields.

**Theorem 2.** The following enumeration using simple fields and rational arithmetic with convergent enclosures gives exactly $X\setminus\mathcal C$ as a union of open $X$-balls.

Use $r_0=1/256$. Enumerate pairs of simple fields $U,W$ with $\|W-U\|_X<r_0$, positive rational $r\le r_0$, and $n\ge1$. With $M=\|U\|_\infty$, set
$$
 L_j=64[j(M+1)+1]+j,\qquad L=L_n+(L_{n-1}+L_{n+1})/2 .
$$
Output the ball of center $W$ and radius $r$ when the finite lower bound on the middle energy minus the average of two finite upper bounds, as constructed below, exceeds $Lr$. Dovetail all choices. The auxiliary field $U$ need not be the center.

**Estimates.** For a normalized $j$-body trial state,
$$
 |\langle F,\rho\rangle|\le\|F\|_X(32\langle K\rangle+j). \tag{4}
$$
Indeed Hölder and the three-dimensional Sobolev bound $\|u\|_6^2\le16\|\nabla u\|_2^2$ apply in each spatial coordinate, integrating the remaining ones and summing spins. The loose constant follows by applying $\|h\|_{3/2}\le\|\nabla h\|_1$ to $h=|u|^4$ and using Cauchy–Schwarz. For the latter $L^1$ inequality bound $|h|$ by the integral of its absolute derivative on each coordinate line, multiply the three bounds to power $1/2$ and integrate by successive Cauchy–Schwarz inequalities. Approximation gives the $H^1$ version. The pair form is controlled by Hardy's inequality as in §2. Approximating the field by bounded ones in (4) gives infinitesimal form boundedness and compact smooth trial cores.

For $F\in X$, $E_{j+1}(F)\le E_j(F)\le0$. Add a normalized orbital of growing diameter outside the support of a compact approximation to a minimizing trial state. Its kinetic energy and interactions tend to zero by dilation and separation. The potential contribution tends to zero by approximating $F$ with a compact field in (4). Antisymmetrizing disjointly supported groups does not change these estimates, since different assignments have disjoint support.

If $\|F-U\|_X\le2r_0$, (4) bounds the Hamiltonian below by $K/2-j(M+1)$. Trials within one of the infimum then have kinetic expectation at most $2[j(M+1)+1]$. Comparing near-minimizers in both directions gives
$$
 |E_j(F)-E_j(G)|\le L_j\|F-G\|_X
$$
on this neighborhood. Consequently every ball output is valid. Using an auxiliary field prevents the Lipschitz constant diverging along approximations to a singular field.

**Finite bounds at $W$.** Choose an integer $R$ with support of $W$ inside $[-R,R]^3$. Split each electron by cosine and sine of an angle increasing from $0$ to $\pi/2$ as $|x|_\infty$ runs from $R$ to $2R$, clamped at the ends. The sum of squared gradients is at most $\pi^2/(4R^2)$ almost everywhere. The product partitions give, by expanding the kinetic energy and cancelling cross terms,
$$
 E_n(W)\ \ge\ \min_{0\le j\le n} E^{\rm Dir}_j(W,(-2R,2R)^3)
                 - n\pi^2/(8R^2). \tag{5}
$$
Outside particles see no field. Drop their nonnegative kinetic and all their pair terms. In each assignment, fixing outside coordinates leaves an antisymmetric inner slice with zero boundary trace. This proves (5). As $R$ grows the right side tends to $E_n(W)$ by compact trials and monotonicity in particle number, including the case of equality with a smaller sector.

Here is an explicit finite implementation of each Dirichlet lower bound. Use zero for $j=0$. For $j>0$ replace each pair kernel by $\min(A,1/|x-y|)$ at integer cap $A$. The bounded multiplication term has norm at most $C=j\|W\|_\infty+\binom j2 A$. In the antisymmetric box basis use all spin Slater products of Dirichlet sine modes with spatial indices at most $d$ per coordinate. Skip empty spaces. Write $\ell$ for a certified lower bound on the lowest eigenvalue in this finite projection. On its complement the kinetic operator is at least $H=\pi^2(d+1)^2/(32R^2)$. It has no cross terms between the subspaces. The smaller eigenvalue of
$$
 \begin{pmatrix}\ell&-C\\-C&H-C\end{pmatrix}
$$
is therefore a lower bound for the capped problem, by applying the quadratic form to the two component norms. At fixed $A,R$, using increasingly accurate $\ell$ and sending $d$ to infinity recovers the capped infimum by sine-basis density in $H^1_0$ and $H\to\infty$. As $A$ increases the capped infima converge to the true box value. Indeed near-minimizers have bounded $H^1_0$ norm, hence a subsequence converges strongly in $L^2$ by compactness on the box. Lower semicontinuity at every fixed smaller cap and monotone convergence prove the assertion.

All finite entries have convergent rational enclosures by box sums and uniform continuity with computable moduli (bounded sine derivatives, piecewise affine fields and a capped kernel of Lipschitz constant at most $2A^2$). Entry error times matrix size bounds operator error. For a rational symmetric approximation, positivity of all leading minors after subtracting a rational threshold certifies a strict spectral lower bound. For upper bounds use finite rational-coordinate vectors in the same bases, normalizing by their squared norms in the Rayleigh quotient. Enclose the uncapped correction for each pair by the squared spatial sup bound of the trial function summed over spins, times the box volume to power $j-1$, times $2\pi/A^2$, obtained by integrating $1/|x-y|$ out to radius $1/A$. Increasing all parameters by enumeration gives upper bounds arbitrarily close to the whole-space infimum by form density.

**Completeness.** The test $\|W-U\|_X<r_0$ is enumerable. Enumerate simple first summands of $W-U$ and use the actual remainder for the second. Any admissible first summand here is continuous, vanishes at infinity and lies in $L^{3/2}$, so cutoff and interpolation approximate it in both norms. Strict inequalities can be certified by rational enclosures. All other strict tests above are enumerable as well.

If $D_n(V)>0$, first fix a simple $U$ within $r_0/2$ of $V$. Take simple centers $W$ converging to $V$ with this same $U$. Their defects tend to $D_n(V)$ with $L$ fixed. For a sufficiently close center choose rational $\|V-W\|_X<r\le r_0$ with $Lr<D_n(W)$. The finite tests eventually output this ball. This proves the claim. Testing inclusion in an open ball for a given $V$ uses a name providing simple approximations with certified $X$-errors, not point sampling of a singular coefficient.

## 4. A fragment with two preferred occupations

We give details to keep the sign, binding, and escape issues separate. Take the six sites $p_i$ with planar coordinates and site weights $v_i$ in pairs
$$
 (\pm7/10,0),\ -2.1665,\qquad
 (\pm17/10,0),\ -1.4109,\qquad
 (0,\pm\sqrt{51}/10),\ -1.9934.
$$
These are the data of [Di Marino, Lewin and Nenna, (22), (27) and Appendix B](https://arxiv.org/abs/2409.08632), also used in [#3020, (5)](https://github.com/bochencs/pc1320-many-electron-convexity-characterization/blob/f5d073027542ab115c7d8a530f2999322aac189e/PROOF.md). For a subset take the sum of its weights and the reciprocals of all pair distances. Denote the minimum at size $j$ by $C_j$. Enclosures in increasing order of size are
$$
 0,\quad -2.1665,\quad [-3.6188,-3.6187],\quad [-3.6130,-3.6129],
 \quad [-3.6451,-3.6450],\quad [-2.3950,-2.3948],\quad [-0.4305,-0.4303].
$$
These can be checked by the following finite rule. For all 64 subsets, write each squared distance as $b/100$ with integer $b$. Bound its reciprocal distance from below by $10^{-10}\lfloor\sqrt{10^{22}/b}\rfloor$ and from above by adding $10^{-10}$. Sum and minimize at fixed cardinality. See [exact script](check.py) and [output](check.txt).

Put $\delta=(C_2-C_4)/2$. Then $0.013<\delta<0.014$ and $C_j+\delta j$ has exactly two minima, at $2,4$. The excess at $3$ lies in $(0.018,0.025)$ and the other excesses exceed one. With $a_i=1-v_i$ the local site cost becomes $C_j-j$. In particular
$$
 \min_{s\le j}(C_s-s)=C_j-j,\qquad j=2,3,4 .
$$

Here are two implementations for real scale $L\to\infty$, with fixed $1/2<\alpha<1$. Take a smooth $0\le\chi\le1$ equal to one on the unit ball and zero off the ball of radius two. Use either
$$
 W_L(x)=-\sum_i (a_i/L)\chi((x-Lp_i)/L^\alpha)
 \quad\text{or}\quad
 W_L(x)=-\sum_i\frac{\sqrt{2a_i/L}}{|x-Lp_i|}. \tag{6}
$$
The first is compact and all its fixed-order derivative sup norms go to zero, including order zero. The second has total nuclear charge tending to zero. For clarity, the map $\mu\mapsto V_\mu=-|\cdot|^{-1}*\mu$ is bounded from finite signed measures in total variation to $X$. Split the kernel into an $L^{3/2}$ function near zero and a continuous decaying function away from zero and integrate their translates. Translation is norm continuous for both pieces. In particular the fields in (6) vary continuously in $X$ at every finite positive scale.

**Fragment lemma.** For either choice, for all large $L$ there is a continuous $\lambda_L>0$, with $L\lambda_L\to1+\delta$, such that
$$
 G_j=E_j(W_L)+\lambda_L j
$$
has exactly the two minimizing occupations $2,4$, separated by a positive gap from all others. Also $0<G_3-G_2<\lambda_L/2$.

**Proof.** We first show with $\epsilon_L\downarrow0$ independent of $j$ that
$$
 L E_j(W_L)\ge\min_{0\le s\le\min(j,6)}(C_s-s)-\epsilon_L(j+1). \tag{7}
$$
Split each particle with a square partition as in (5), now into the six disjoint balls of radius $4L^\alpha$ and the exterior. Inner cutoffs are one to radius $2L^\alpha$. Use a cosine-sine transition across the annulus with gradient $O(L^{-\alpha})$. This costs $O(jL^{1-2\alpha})$ in scaled units.

For a particle assigned to site $i$, its scaled one-body form is bounded below by $-a_i-o(1)$. For smooth wells this is pointwise apart from the nonnegative kinetic energy. For Coulomb wells the hydrogenic inequality $-\Delta/2-Z/|x|\ge-Z^2/2$ follows by expanding $\|\nabla u+Z(x/|x|)u\|_2^2/2$. The other charges contribute at worst $-O(L^{-1/2})$ after scaling. Exterior particles cost at least $-O(L^{1/2-\alpha})$ each, or zero for smooth wells.

Choose one representative particle of each occupied site in this assignment. Every extra particle at a site pays at least $L^{1-\alpha}/8$ in scaled repulsion with its representative, more than its entire one-body saving for large $L$. Representatives on distinct sites pay at least $1/(|p_i-p_k|+8L^{\alpha-1})$. There are at most fifteen such pairs. Dropping all remaining nonnegative repulsions proves (7) uniformly.

For $j=2,3,4$, disjoint trial orbitals at sites realizing $C_j$ give the matching limit $L E_j(W_L)\to C_j-j$. For smooth wells use bumps of width $L^\alpha$ in the flat cores. For Coulomb wells scale a compact approximation to the normalized hydrogenic orbital for charge $\sqrt{2a_i}$ by length $\sqrt L$ and center it at $Lp_i$. At fixed approximation the off-site fields have vanishing scaled effect, the scaled pair terms converge to the stated reciprocals and the one-body error can be made arbitrarily small. The exact hydrogenic orbital is proportional to $\exp(-\sqrt{2a_i}|x|)$. Antisymmetrize the orbitals with an arbitrary fixed spin assignment.

Now set $\lambda_L=(E_2(W_L)-E_4(W_L))/2$. This gives the tie exactly, with the claimed limit and continuity by §3. For bounded $j$ the limiting lower bound for $L G_j$ from (7) is
$$
 \min_{s\le\min(j,6)}[C_s+\delta s+(1+\delta)(j-s)] .
$$
Only $j=2,4$ can reach the minimum. The tail is uniform since (7) gives $L G_j\ge\min_{s\le6}(C_s-s)-\epsilon_L+(L\lambda_L-\epsilon_L)j$ and the slope is bounded away from zero. The explicit three-particle gap gives the claimed upper bound. This proves the lemma.

## 5. Alternation arbitrarily far out

**Theorem 3.** Given $V\in X$, positive integers $m,N$, a radius $R$ and $\varepsilon>0$, one can add finitely many attractive wells outside the ball of radius $R$ to obtain a field $F$ and an index $b\ge N$ satisfying
$$
 \begin{aligned}
 E_{j-1}(F)&>E_j(F) &&(b\le j\le b+2m),\\
 (-1)^{i+1}D_{b+i}(F)&>0 &&(1\le i<2m).
 \end{aligned} \tag{8}
$$
The perturbation may be a smooth compactly supported nonpositive function of sup norm below $\varepsilon$, or Coulomb attraction from finitely many new positive nuclei outside that ball of total charge below $\varepsilon$. In the latter case the *sources* are remote and the potential has tails. One may instead require the total charge to stay fixed for backgrounds $V=V_\mu$ of positive finite mass, allowing a small reallocation of the original charge. All charges here may be fractional.

**Two preparatory facts.** First, $E_j(V)/j\to0$. For a bounded compact field $U$ of sup norm $M$ supported in a set of diameter $d>0$, $s$ particles in the support give potential plus pair energy at least $-Ms+s(s-1)/(2d)$, bounded below independently of $j$. Approximate $V$ in $X$ by such a $U$ within $\xi<1/32$. By (4) the kinetic term absorbs $32\xi K$, so $E_j(V)\ge-C_U-j\xi$. Use $E_j(V)\le0$, then let $\xi$ decrease.

Second, for finitely many fields $F_0,\ldots,F_h\in X$ and fixed $j$, as all mutual translation distances go to infinity,
$$
 E_j\left(\sum_{i=0}^h F_i(\cdot-y_i)\right)\longrightarrow
 \min_{\sum j_i=j}\sum_{i=0}^h E_{j_i}(F_i). \tag{9}
$$
For bounded compact fields the upper bound uses compact near-minimizers in disjoint groups and vanishing cross repulsions. For the lower bound localize as in (7) to disjoint growing balls centered at $y_i$ and an exterior region, with inner radii tending to infinity much more slowly than the minimum separation. The localization error tends to zero. Within each assignment antisymmetry holds inside each group. Bound its energy by the corresponding infimum by slicing in the other variables. Discard cross repulsions and exterior kinetic energy. Assign any exterior electrons to one of the groups in the numerical minimum, using monotonicity in particle number. This proves the limit. For general fields first fix bounded compact approximants with sum of errors less than $r_0/2$. Their translated sum has a uniform sup bound. The estimates of §3 using that sum as auxiliary field allow arbitrarily accurate further approximations uniformly in the translations. The same applies to each summand. This proves (9) with no spectral isolation assumed.

**Proof of (8).** Choose $h\ge m$ with $2h\ge N$. Use $h$ identical copies of (6) with a common large scale $L$. We can choose $L$ arbitrarily large such that $\lambda=\lambda_L$ avoids every number
$$
 (E_s(V)-E_t(V))/(t-s),\qquad 0\le s<t.
$$
Indeed the continuous positive $\lambda_L$ tends to zero, so even a tail of its range contains a nondegenerate interval. Now $E_j(V)+\lambda j$ tends to infinity and has a *unique* minimizer $k$ with a strictly positive gap. This step matters. A core tie at consecutive occupations could fill all the intended gaps.

Put $b=k+2h$. Let $e_j$ be the limiting allocation energy in (9) for this core and the $h$ copies. The minimum of $e_j+\lambda j$ over all $j$ is
$$
 B=E_k(V)+\lambda k+h G_2 .
$$
At $j=b,b+2,\ldots,b+2h$ it is attained by switching the required number of copies from two to four particles. At $j=b+1,b+3,\ldots,b+2h-1$ at least one group must leave its minimizing occupations, so the excess over $B$ is at least the smaller of the positive core and fragment gaps. It is at most $G_3-G_2<\lambda/2$ by using three particles in one copy. Thus the second differences have the strict alternating signs in (8), since adding a linear term does not change them. Each successive energy drop in this range is at least $\lambda/2$, including a drop of at least $\lambda$ into $b$ from $b-1$ by the global bound $B$.

Only finitely many energies are involved after the choice of $L$. Accordingly (9) gives all strict inequalities at finite separations, with the supports or nuclei outside the prescribed ball. This order of choices does not need any estimate uniform in the minimizing core count $k$ or its gap. Make the perturbation as small as required by the original choice of scale, using disjoint supports for smooth fields or the total charge bound for Coulomb fields. This proves (8).

**Fixed total mass.** Let $\mu\ge0$ have mass $Z>0$. Use $(1-\theta)\mu$ as core for small $0<\theta<1$. Add positive nuclei as above with total charge below $\theta Z$. With the strict signs and binding fixed, put the remaining charge into a remote uniform ball of sufficiently large radius. Its potential tends to zero in sup norm by dilation, so all the finitely many inequalities persist by continuity. This ball can itself be replaced by finitely many atoms preserving its mass and approximating its potential arbitrarily well in $X$, by the translation continuity of the split kernel in §4 and a partition of the ball into small cells. The total variation distance of the new measure from $\mu$ is at most $2\theta Z$. Thus a finite molecular background can stay finite, though the number of nuclei is allowed to change.

**Conclusions.** For each $m,N$, the union over $b\ge N$ of the strict tests (8) is open by §3, also in the relative topology on positive measures of mass $Z$ by §4. It is dense in $X$ by the small added charges, in $C_0$ with the uniform norm by the smooth perturbations, and among measures of mass $Z$ by the fixed-mass construction. Each of these spaces is complete, so intersecting the open sets over $m,N$ proves the dense $G_\delta$ assertion. For finite molecular measures we assert density for each finite request only. Convexity is closed and nowhere dense in each of the three complete spaces. In particular (3) is zero for every $V\in X$ by the bounded smooth perturbations, even at convex fields such as $V=0$.

## 6. Verification boundary

Only the small finite check of the site weights uses arithmetic enclosures. The second calculation by three multiplicities uses the pair-count formula of [Chen, (5)](https://github.com/bochencs/pc1320-many-electron-convexity-characterization/blob/f5d073027542ab115c7d8a530f2999322aac189e/PROOF.md). The accompanying replica calculation tests the allocation mechanism with model core gaps, including a deliberate failure under a tie. A finite two-site test checks the order of minimization and maximization, especially when mixing is needed. The continuum limits, density criterion and enumeration are analytic. No many-electron eigenvalue computation or outside review is being claimed.

[Check](check.py) · [Output](check.txt) · [Research record](log.md)
