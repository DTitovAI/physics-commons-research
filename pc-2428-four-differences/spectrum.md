# Can two separation ratios certify a full inverse-wavenumber range?

Correction to Section 4 following [DelicateNorman in review #2069](https://github.com/OpenRSI-Foundation/physics-commons/issues/2069).

## 1. Conditional result and normalization

Work at one wall distance per Reynolds number, along any sequence with $y^+=u_\tau y/\nu\to\infty$ and $y/\delta\to0$. Use the **full** one-sided streamwise spectrum. Suppress the sequence and wall indices. Define
$$
 R(k)=k E_{uu}(k;y)/u_\tau^2,\qquad
 H(r)=\int_0^\infty(1-\cos(kr))R(k)\,\frac{dk}{k}.
$$
For stationary streamwise statistics this is the half second-order structure function divided by $u_\tau^2$. For a developing boundary layer the theorem applies to the cosine statistic of the reported local spectrum. Substitution of measured increments there requires control of the local homogeneity error.

Assume $R\ge0$, $\int R\,dk/k<\infty$ at each Reynolds number, and, for some fixed $0<\alpha\le1$,
$$
 0\le R\le M,\qquad |R(k)-R(k')|\le M|\log(k/k')|^\alpha.                 \tag{R}
$$
The bound is uniform in the sequence. It allows unbounded total variance as the range widens. It is an assumption on spectral regularity, **not** a consequence claimed for Navier–Stokes solutions.

Write $a=\log 2$, $\varphi=(1+\sqrt5)/2$ and $D_b(r)=H(e^b r)-H(r)$. For each fixed $A>0$ the following are equivalent under (R).

* **Spectrum.** $R\to A$ uniformly on intervals $[k_-,k_+]$ with $k_-\delta\to\infty$, $k_+ y\to0$, $k_+/k_-\to\infty$.
* **Two ratios.** $D_b(r)\to A b$ uniformly for $b=a,\varphi a$ on a common interval $[r_-,r_+]$ with $r_-/y\to\infty$, $r_+/\delta\to0$, $r_+/r_-\to\infty$.

These are **two increment curves**, with a continuum of base separations. The intervals may shrink at both ends on the log scale. Any irrational in place of $\varphi$ works qualitatively. The quantitative rate below applies to badly approximable ratios of log steps. One step, or any finite set of commensurate steps, fails even for very smooth log spectra.

For a finite test, let $0<h\le1/2$, $K>0$, $x_0=\log(1/h)$ and $L\ge 6a$. Suppose
$$
 |D_b(r)-Ab|\le\eta,\qquad |\log(Kr)-x_0|\le L,\quad b=a,\varphi a.
$$
Then for a constant depending only on $\alpha$ and fixed test functions,
$$
 |R(K)-A|\le C\left[M h^\alpha+\eta h^{-3/2}
 +(M+A)h^{-1}(1+L)e^{-L}\right].                                      \tag{1}
$$
The data window is centered at $r=1/(Kh)$, allowing the large separations needed for resolution $h$. With four steps $a,a\theta,a\theta^2,a\theta^3$ for $\theta=2^{1/4}$, the middle term improves to $\eta h^{-1}$. With three steps $a,a\theta,a\theta^2$, $\theta=3^{1/3}$, one gets $\eta h^{-1}\sqrt{1+\log(1/h)}$. In particular at fixed positive $M,A$ and with sufficiently wide windows, the powers of the observation error for the two- and four-step designs are
$$
 \frac{\alpha}{\alpha+3/2},\qquad \frac{\alpha}{\alpha+1},
$$
respectively. They are sharp for their respective observation schemes. The latter exponent cannot be improved even by observing **all** ratios. We make no optimality claim for the logarithm in the three-step estimate.

## 2. The easy direction and a uniform bound

For $Q\ge2$,
$$
 \left|\int_Q^\infty \cos x\,R(x/r)\,\frac{dx}{x}\right|\le C_\alpha M Q^{-\alpha}.       \tag{2}
$$
Indeed, group the integral into periods starting at $Q$. Subtract the value of $R(x/r)/x$ at the start $q$ of each period. The integral error there is at most $CM(q^{-1-\alpha}+q^{-2})$. The last partial period vanishes in the limit. This works also for bounded multiples of the cosine frequency bounded away from zero. Near zero $\cos x-\cos(e^b x)=O_b(x^2)$. Thus $|D_b|\le C_\alpha M$ for $0\le b\le 2$ (and for bounded steps with a changed constant). Telescoping gives
$$
 |H(e^t r)-H(r)|\le C_\alpha M(1+|t|).
$$
The constant spectrum, interpreted only in the difference, gives $\int_0^\infty(\cos x-\cos(e^b x))\,dx/x=b$ by a change of variables with cutoffs. If $R$ is within $\epsilon$ of $A$ on $[k_-,k_+]$, and $rk_-\le 1/Q$, $rk_+\ge Q$, the error in $D_b$ is at most
$C[(M+A)(Q^{-2}+Q^{-\alpha})+\epsilon\log Q]$.
Take $Q$ tending to infinity sufficiently slowly, with $Q^2=o(k_+/k_-)$, and use $r\in[Q/k_+,1/(Qk_-)]$. This proves the first implication.

## 3. Local inverse identity

Choose a real smooth nonnegative bump $\psi$ of integral one supported in $(-1,1)$. Put $\psi_h(s)=h^{-1}\psi((s-1)/h)$ and
$$
 b_h(u)=\frac2\pi\int_0^\infty s\psi_h(s)\cos(us)\,ds,\qquad B_h(x)=e^x b_h(e^x).
$$
Cosine inversion gives $\int B_h=0$ and
$$
 \int_0^\infty \psi_h(s)(R(Ks)-A)\,ds
 =-\int_{\mathbb R}B_h(x)G(x)\,dx,\quad G(x)=H(e^x/K)-Ax.             \tag{3}
$$
For the spectrum term this follows by absolute integration (finite variance). For the log term use the Mellin identity
$$
 \int B_h(x)e^{iwx}dx
 =\frac{2}{\pi}\Gamma(1+iw)\cos(\pi(1+iw)/2)
   \int_0^\infty \psi_h(s)s^{-iw}ds.                                  \tag{4}
$$
Insert $e^{-\epsilon u}$ before integrating in $u=e^x$, use the two complex exponentials, then pass to the limit. The support stays away from zero. Differentiation at $w=0$ gives $\int x B_h(x)dx=-1$. The squared modulus of the first factor in (4), including $2/\pi$, is $(2/\pi)|w|\tanh(\pi|w|/2)$ by the gamma reflection formula. For every integer $p\ge1$,
$$
 |\widehat B_h(w)|\le C_p |w|^{1/2}(1+h|w|)^{-p},\qquad
 |B_h(x)|\le C_p h^{-1} e^{x-x_0}(1+e^{x-x_0})^{-p}.                 \tag{5}
$$
Integrate by parts in the bump coordinate, using the phases $\log(1+h v)$ and $1+h v$, respectively. By (R) the left side of (3) approximates $R(K)-A$ to $C M h^\alpha$.

## 4. How to use two finite-window measurements

Let $g$ be the $a$-periodic extension of $G$ restricted to $[x_0,x_0+a)$. For $|x-x_0|\le L$,
$$
 |G(x)-g(x)|\le \eta(1+|x-x_0|/a)
$$
by whole steps inside the window. Outside it use $C(M+A)(1+|x-x_0|)$ from §2. Hence replacing $G$ by $g$ in (3) costs at most
$$
 C h^{-1}\{\eta+(M+A)(1+L)e^{-L}\}.
$$
For each other step $a\rho$ with $0<\rho\le3$, take a representative $x=x_0+ay$ with $0\le y<1$. First advance by $a\rho$, then subtract $a$ exactly $\lfloor y+\rho\rfloor\le3$ times. The final point represents $x+a\rho$ in the base cell. Every intermediate point lies in $[x_0,x_0+4a)$, inside the observation window since $L\ge6a$. Each reverse difference uses a forward estimate starting at its lower endpoint. Thus $|g(x+a\rho)-g(x)|\le4\eta$ a.e. on the circle. For $\rho\le2$ the sharper $3\eta$ suffices, but for $\rho=3^{2/3}$ and $y=0.95$ all four differences are needed in this path. Only the absolute constant in (6) changes. With normalized Fourier coefficients $g_n$ and $\|t\|_{\mathbb Z}$ denoting distance to the nearest integer, Parseval gives
$$
 \sum_{n\ne0}d_n^2 |g_n|^2\le C\eta^2,\qquad
 d_n=\max_\rho\|n\rho\|_{\mathbb Z}.                                \tag{6}
$$
This uses $|e^{2\pi i t}-1|\ge4\|t\|_{\mathbb Z}$. The periodization of $B_h$ is smooth, its constant coefficient is zero. By Cauchy–Schwarz the remaining integral against $g$ is bounded by
$$
 C\eta\left(\sum_{n\ne0}\frac{|\widehat B_h(2\pi n/a)|^2}{d_n^2}\right)^{1/2}.             \tag{7}
$$

For $\rho=\varphi$, $d_n\ge c/|n|$: for the nearest integer $m$ use the nonzero integer $(m-n\varphi)(m-n(1-\varphi))$. Thus the $N$ points with $N\le n<2N$ have separation $\ge c/(2N)$ from zero and each other modulo one. Ordering the distances gives $\sum_{N\le n<2N}d_n^{-2}\le C N^2$. With (5), summing dyadic blocks bounds the sum in (7) by $C h^{-3}$. This proves (1).

For the other designs put $d=2$ or $3$, $\theta=3^{1/3}$ or $2^{1/4}$ respectively, $\rho\in\{\theta,\ldots,\theta^d\}$. We give the arithmetic detail to avoid an extra genericity assumption. The degrees are $3,4$ by Eisenstein for $X^3-3$ and $X^4-2$, respectively. Given $n\ge1$ and nearest integers $m_j$ to $n\theta^j$, choose by pigeonhole a nonzero integer vector $q$ with $|q_j|\le\lceil n^{1/d}\rceil$ and $\sum q_j m_j=0\bmod n$. Put $q_0=-\sum q_jm_j/n$. The nonzero algebraic integer $q_0+\sum q_j\theta^j$ has conjugates bounded by $C n^{1/d}$. Its integer norm forces its absolute value to be at least $c/n$. Direct subtraction bounds it by $C n^{1/d}d_n/n$. Thus $d_n\ge c n^{-1/d}$. Packing disjoint small cubes in the torus shows the $j$th smallest distance in a block is at least $c(j/N)^{1/d}$, using separation from zero as well. The sum of inverse squares is $O(N\log(2N))$ in dimension two and $O(N)$ in dimension three. Equations (5)–(7) prove the stated bounds.

For a fixed arbitrary irrational $\rho>0$ the circle argument still gives convergence. Increase the minimum window length to fit that step and allow constants to depend on it. Fix $h$ and truncate the smooth Fourier series of the periodized test. Every fixed nonconstant mode tends to zero by (6). The tail is uniformly negligible since $g$ minus its average is bounded by §2. Then let $h\to0$. In all cases, for log width $W=\log(r_+/r_-)\to\infty$, use $L=W/4$ and
$$
 K\in [e^L/(h r_+),\,e^{-L}/(h r_-)] .
$$
For quantitative convergence take $h\to0$ sufficiently slowly, e.g. $\max(e^{-W/8},\eta^{1/3})$ eventually. For irrational steps without a rate use a diagonal choice. The wavenumber constraints follow directly. This completes the equivalence.

## 5. Sharpness and blind spots

All the lower tests can have the same total variance as their flat comparator, finite at every stage. Constants below can be fixed once with $A>0$ and sufficient slack in (R).

**Resonance.** Use $t=\log k$ in fixed length units. The full-line test $A+c \xi^{-\alpha}\cos(\xi t)$ for $\xi\ge1$ has a uniform Hölder constant, by $\min(2,\xi |\Delta t|)\le 2(\xi|\Delta t|)^\alpha$. Its increment error has amplitude
$$
 c \xi^{-\alpha}\,|\Gamma(i\xi)\cosh(\pi\xi/2)|\,
 |1-e^{-i\xi b}|,\qquad
 |\Gamma(i\xi)\cosh(\pi\xi/2)|^2=
 \frac{\pi}{2\xi}\coth(\pi\xi/2).                                     \tag{8}
$$
To see this, integrate the cosine difference against $x^{z-1}$ for $0<\Re z<1$ (the standard damped gamma integral), then continue to $z=i\xi$ using cancellation at zero and integration by parts at infinity. The factor $r^{-i\xi}$ has modulus one.

To realize finite variance, multiply both spectra by the same smooth window $W_T(t)$, obtained by convolving the indicator of $[1,T-1]$ with a nonnegative smooth unit mass on $[-1,1]$. Choose $T-2$ an integer multiple of $2\pi/\xi$ so the cosine contribution integrates to zero. The window is one on $[2,T-2]$ and vanishes off $[0,T]$. In the separation interval $e^{-2T/3}\le r\le e^{-T/3}$ the cutoff errors are $O_{A,M,\alpha}(e^{-\alpha T/3})$ for bounded steps by §2. Choose $\delta=1$, $y=e^{-T}$, $u_\tau=1$, $\nu=e^{-2T}$. All admissible spectral windows lie eventually in the untapered region.

* If all steps are multiples of a common positive number, take a fixed common resonant frequency $\xi$ (a sufficiently large multiple of $2\pi$ divided by that number). Every measured increment has the target limit. No growing interior interval admits a uniform plateau at any level.
* For steps $a,\varphi a$ take $\xi=2\pi n/a$ at consecutive Fibonacci denominators $n$. Then $|1-e^{-2\pi i n\varphi}|\le C/n$ by the Fibonacci recurrence. Take $T$ sufficiently large for each $n$. The increment error is $O(n^{-\alpha-3/2})$ while the spectral error has size $c' n^{-\alpha}$ on every growing interior interval. The geometric spacing of these denominators is bounded. This gives the claimed lower rate. For any other pair with irrational log-step ratio, the pigeonhole principle supplies an infinite subsequence with $\|n\rho\|_{\mathbb Z}\le1/n$, so no such pair has a better uniform power.

The spectra in the second example approach a plateau. It is the **rate** of that approach that cannot be improved. Dropping the factor $\xi^{-\alpha}$ while sending $\xi\to\infty$ instead yields an example lacking uniform regularity that defeats even all bounded steps at once, by (8) and choosing the finite cutoff separately at each frequency. It has no uniform plateau.

**Even an entire structure function has a resolution cost.** In the flat region take centers $t_j$ spaced one apart, covering $[3,T-3]$ up to bounded endpoint losses. Add disjoint bumps
$$
 c h^\alpha\sum_j p((t-t_j)/h)
$$
with smooth nonzero $p$ of integral zero supported in $(-1/4,1/4)$. This preserves (R), nonnegativity for small $c$, and total variance. At $X_j=r e^{t_j}$, the contribution to $H$ is bounded by
$$
 C h^{\alpha+1}\min\{h X_j,(h X_j)^{-2}\}.
$$
Use cancellation to subtract the center cosine, or integrate by parts twice in the bump coordinate with phase $X_j e^{hv}$. The geometric sum is bounded independently of $r,T,h$ after removing $h^{\alpha+1}$. Thus the entire observed $H$ differs by at most $C h^{\alpha+1}$, yet every growing interior window contains deviations of size $c' h^\alpha$. Take $T$ large enough to make the comparator's cutoff error on the measurement window negligible. This proves the four-ratio lower bound even for estimators given the whole structure function with uniform deterministic noise (give both spectra the midpoint data). The lower examples concern spectral inference under (R), without imposing the equations of motion.

## 6. Kinematic and physical scope

The examples can occur as streamwise spectra of smooth solenoidal no-slip fluctuations. At each finite $T$ let $w(x)=\sqrt{2V}\cos(kx+\beta)$ with uniform independent phase and draw $k$ with law $R(k)dk/(k V)$ where $V=\int R\,dk/k$. This realizes the covariance exactly. In a channel set $\Psi(z)=y\,p_0((z-y)/y)$ with $p_0$ smooth supported on $(-1/2,1/2)$, $p_0(0)=0$, $p_0'(0)=1$. Use streamwise and normal components $(\Psi' w,-\Psi w')$. In a pipe of radius one replace $z$ by radius, center the bump at $1-y$ and multiply both components by $(1-y)/z$. Cylindrical divergence vanishes and the field is zero near the axis. The planar construction is also local to a wall layer. With $k\le1/y$ the expected integrated viscous dissipation of these fluctuations per unit wall area is $O(\nu V/y)=O(T e^{-T})$. The comparison survives incompressibility, no slip and an upper dissipation budget. No stationary Navier–Stokes realization is asserted. The velocity scale in the example is a normalization, obtainable kinematically by adding a common mean with the prescribed wall gradient.

Two conditional exclusions illustrate the scope. A uniform bound on the local normalized variance rules out a positive growing plateau immediately, since $V\ge (A-o(1))\log(k_+/k_-)$. Even without (R), bounded $V$ precludes the positive increment criterion by telescoping and $0\le H\le2V$. A bound imposed only at fixed inner distance need not be uniform along the simultaneous limits of the question.

All quantitative bounds here require uniform errors **along the curves**. With (R), the modulus for perturbing $\log r$ by $\epsilon\in(0,1/2)$ is at most $C_\alpha M\epsilon^{\alpha/(1+\alpha)}$: split the cosine difference at $Q=\epsilon^{-1/(1+\alpha)}$, use $C\epsilon x$ below and (2) above (enlarge constants for small $Q$). This also controls calibration and grid errors. It does not turn a few isolated sample points into a uniform test. Which physical geometries meet the hypotheses and the increment law remains open.

## 7. An alternative requiring no uniform continuity

There is a useful version if the **ordinary** spectrum, not necessarily the premultiplied one, is nonincreasing for $k\ge1/\delta$. Assume finite variance at each stage and $0\le R\le M$ uniformly, but drop the Hölder condition completely. Then the equivalence in §1 and the sharp bounds with $\alpha=1$ still hold. For the finite estimates here require $K/2\ge1/\delta$ and the entire measurement window, including shifted separations, to lie below $\delta$.

For $r\le\delta$ the tail (2) is bounded by $C M/Q$ by the Dirichlet test, since $R(x/r)/x$ is nonincreasing there for $x\ge Q$. This gives the required uniform increment bound between any two scales below $\delta$ by telescoping. For use in (3) far beyond that window, global monotonicity is unnecessary. At $r>\delta$ split at $k=1/\delta$. The high-frequency cosine integral is bounded by $CM$ by the same test. For the low-frequency difference from $H(\delta)$ split once more at $1/r$ and bound by $CM(1+\log(r/\delta))$. This proves the growth bound required in §4 for comparison to the base cell. The direct implication follows as in §2 after shrinking the interval so shifted separations are also below $\delta$.

Apply (3)–(7) separately to bumps supported to the left and right of $s=1$. On the left, $R(Ks)\ge s R(K)$, so $R(K)$ is at most the averaged value plus $Mh$. On the right it is at least the averaged value minus $Mh$. This proves the same rate without equicontinuity, even for monotone representatives with jumps. Taking shrinking interior windows as above satisfies the extra conditions. For the calibration bound use the same split with exponent one at separations below $\delta$.

The sharp rate tests and fixed-frequency commensurate example persist. In log coordinates take the common background constant $A$ through the interior, extending to $A e^t$ for $t<0$ and tapering monotonically to zero on the high side only. This makes the ordinary spectrum constant at low wavenumbers. Use the smooth finite window of §5 on the perturbations only, and start the high-side background taper after their support (or move the perturbations two log units to the left within the upper edge). With $\alpha=1$ their log derivatives are bounded by a constant times $c$. Choose $c$ small so that $\partial_t R\le R$ everywhere in the perturbed region, which exactly makes $R(e^t)e^{-t}$ nonincreasing. This keeps the equal integrals of the perturbations and the interior comparisons. One may end all high-side tapers by $T$ by subtracting a fixed number of log units from the perturbation window length when choosing the periods. None of these alternatives establishes a universal spectral shape condition for actual wall flows.
