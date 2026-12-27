# A discrete odd eigenvalue for corrected Einstein–Vlasov transport

Denis Titov · [PC-7996](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7996)

**Theorem.** There exist smooth compact shells of massive Vlasov matter in a static, spherically symmetric, asymptotically flat black-hole exterior for which the odd operator $-B^2$ has a strictly positive isolated eigenvalue of finite multiplicity below its essential spectrum. The angular momenta and energies used in the trial approach a slightly eccentric orbit. The distribution has negative energy derivative throughout its occupied invariant interior.

This answers the existence alternative. The operator is the corrected transport square itself. We make no claim of an instability, or of an eigenvalue for every steady state. The black-hole exterior class is the one in [Günther, Rein and Straub, arXiv:2204.10620v1](https://arxiv.org/abs/2204.10620), §§2.2, 3, 4 and Remark 6.3. We use their convention of occupying the outer well only, and check the hypotheses directly since the microscopic profile varies with the shell mass. A constant normalization of time will be made at the end.

## 1. The trial orbit in the vacuum metric

Take central mass one. Write $\alpha=e^\mu$, $b=e^\lambda$, $\epsilon=\sqrt{1+w^2+L/r^2}$ and $E=\alpha\epsilon$. In vacuum $\alpha_0=b_0^{-1}=\sqrt{1-2/r}$. Use
$$
 L_*=a(1-e^2),\qquad E_*=1-1/(2a)
$$
with $0<e<1/10$ sufficiently small and then $a$ sufficiently large. We work near the outer well on $I=[a/2,2a]$. Write $U_L=\alpha\sqrt{1+L/r^2}$, $P$ for the radial period, $\omega=2\pi/P$, and $\theta=\omega t$ measured from pericentre. On the outward half-orbit
$$
 w=\alpha^{-1}\sqrt{E^2-U_L^2},\qquad
 dt=\frac{b E\,dr}{\alpha\sqrt{E^2-U_L^2}}.                    \tag{1}
$$
Inward continuation reverses $w$ and takes $\theta$ to $2\pi-\theta$ at the same radius.

We need two vacuum facts.

1. At $L_*$ the unique minimum of $\omega_0^2$ on the closed occupied energy interval $[\min_I U_{0,L_*},E_*]$ is at $E_*$. Its energy derivative there is strictly negative.
2. On the orbit $(E_*,L_*)$,
$$
 I_*=\int_0^\pi \cos\theta\sin\theta\,
                \frac{w_0(\theta)^2}{r_0(\theta)}\,d\theta>0.       \tag{2}
$$

Here is a verification. With $x=r/a,\ z=a(E-1)$, the rescaled potential $a(U_{0,L_*}-1)$ converges smoothly to
$V(x)=-1/x+(1-e^2)/(2x^2)$ on $[1/2,2]$. There is a single nondegenerate minimum and both endpoints are above the cutoff $z=-1/2$. The period divided by $a^{3/2}$ tends to $2\pi(-2z)^{-3/2}$, the Kepler period. Indeed, (1) in these variables has limit $dx/\sqrt{2(z-V(x))}$ for the half-period, evaluated by the eccentric anomaly substitution. Convergence is uniform up to the circular orbit and smooth locally at the top. To see this at a simple pair of turning points $x_\pm$, factor the radicand by $(x-x_-)(x_+-x)$ and use the cosine substitution on this interval. At coalescence use the coordinate $\operatorname{sgn}(x-x_c)\sqrt{V_a(x)-V_a(x_c)}$ for the scaled potential $V_a$ about its minimum $x_c$, followed by the sine substitution. The coordinate is smooth by Taylor's formula, with derivative bounded away from zero. Thus the strict separation off any top neighbourhood and the strict derivative sign near the top persist. This proves fact 1.

For fact 2, on the limiting ellipse $r/a=1-e\cos u$, $\theta=u-e\sin u$ and $\sqrt a\, w=e\sin u/(1-e\cos u)$. These follow from the Kepler limit of (1) with $z=-1/2$. The simple-endpoint substitution just used also gives uniform convergence of the normalized time parametrizations and hence of their inverses. Consequently
$$
 \lim_{a\to\infty} a^2 I_*/e^2
 =\int_0^\pi \frac{\sin^2u}{(1-e\cos u)^2}
       \sin(u-e\sin u)\cos(u-e\sin u)\,du.
$$
At $e=0$ the right side is zero. Its derivative there is
$\int_0^\pi\sin^2u\,[2\sin u\cos^2u-\sin u\cos(2u)]\,du=4/3$.
This fixes first $e$ and then a finite $a$ with both facts. Neither parameter will subsequently depend on the matter amplitude.

## 2. A family of self-consistent shells

Let $q$ be a smooth probability bump on $[0,1]$, positive in the interior, flat at the ends. For $0<\delta\ll1$ put
$$
 q_\delta(L)=\delta^{-2}q((L-L_*)/\delta^2),\qquad
 F(y)=\begin{cases}\exp(-1/y)&y>0,\\0&y\le0.\end{cases}
$$
Use in the outer well
$$
 \phi_\delta(E,L)=\delta\,q_\delta(L)F((E_*-E)/\delta^2).          \tag{3}
$$
Set $f_0=0$ on the interior side of the vacuum collar at $a/2$. The collar exists since the minimum allowed angular momentum already has $U_{0,L_*}(a/2)>E_*$. This prescription solves the stationary Vlasov equation because $E,L$ are invariant, and the change of prescription is in a region where the profile vanishes identically. The inner plunge component is empty.

Start with mass $m=1$ and lapse $\alpha_0$ at $a/2$. Solve on $I$
$$
 m'=4\pi r^2\rho,\qquad \mu'=\frac{m/r^2+4\pi r p}{1-2m/r},
 \qquad b=(1-2m/r)^{-1/2},
$$
where $d^3v=\pi r^{-2}dw\,dL$, $\rho=\int\epsilon f_0\,d^3v$, $p=\int w^2 f_0/\epsilon\,d^3v$. For each fixed $\delta$ the right sides are smooth in the regular domain. The lapse is increasing and at least its starting value. Hence velocities in the support are uniformly bounded. Integrating $q_\delta$ first in the bound $f_0\le\delta q_\delta$ gives $\rho,p=O(\delta)$. Continuation on $I$ follows since $m=1+O(\delta)$ there. Also $\alpha\ge\alpha_0$ by the mass and pressure signs. For $r\ge 2a$ the vacuum effective potential of $L_*$ stays above $E_*$, by the explicit vacuum formula (its outer critical point lies below $2a$). Continued vacuum with the final mass keeps $\alpha\ge\alpha_0$. This proves compact support. Constants below can depend on the fixed $a,e$.

We record the precise metric control, with subscripts $\delta$ for the resulting metric,
$$
 \|\alpha_\delta-\alpha_0\|_{C^2(I)}
 +\|b_\delta-b_0\|_{C^1(I)}=O(\delta),\qquad
 \alpha_\delta=\alpha_0+\delta\alpha_1+o_{C^1}(\delta),\quad
 b_\delta=b_0+\delta b_1+o_{C^0}(\delta).                       \tag{4}
$$
For the second derivative, the radial pressure equation gives
$p'=-(\rho+p)\mu'+2(p_T-p)/r$ with $p_T=\int L f_0/(2r^2\epsilon)\,d^3v$. This follows also by differentiating the momentum integral and integrating the energy derivative by parts in $w$. All three moments are $O(\delta)$. For the first variations, $\rho/\delta,p/\delta$ converge uniformly to the moments obtained by replacing $q_\delta\,dL$ with the unit point mass at $L_*$ and $F$ by the indicator of $\alpha_0\epsilon<E_*$. Indeed the strip $|\alpha_0\epsilon(r,w,L_*)-E_*|\le\eta$ has $w$-length $O(\sqrt\eta)$ uniformly, by solving for $w^2$. Outside the strip convergence is uniform for fixed $\eta$ and $L$ in the bump. Apply the mass equation and then the lapse equation. This proves (4) without estimates on the maximum size of $\partial_E\phi_\delta$ as $\delta$ tends to zero.

The single minimum persists for all occupied $L$ by (4) and strict derivative signs away from it. The spatial interior is exactly $\{r\in I:U_{\delta,L_*}<E_*\}$, since every right neighbourhood of $L_*$ carries positive density. Even if single-well structure is tested for all $L\ge L_*$ with a nonempty sublevel set there, $U_{\delta,L}<E_*$ implies $L/a\le1+O(a^{-1})$ by comparison to vacuum and $\max_{x\in[1/2,2]}(2x-x^2)=1$. The same one-minimum argument is uniform in this range of angular momenta. On the occupied interior $W=|\partial_E\phi_\delta|>0$ and $\partial_E\phi_\delta=-W$. Extending by zero outside the occupied invariants gives $\sup_r\int W\,d^3v<\infty$ for each fixed shell, by boundedness and compact support. We shall use the stronger uniform estimates
$$
 \sup_r\int W |w|^k\,dw\,dL=O(\delta),\qquad k=2,4.              \tag{5}
$$
On each half-line in $w$, $|w|\,|dw|=(\epsilon/\alpha)|dE|$, and $\int W\,dE\le\delta q_\delta(L)$.


## 3. Tracking the bottom to higher accuracy than the perturbation

Put $s_\delta(E,L)=\omega_\delta(E,L)^2$ and
$$
 \sigma_\delta=\inf_{L_*<L<L_*+\delta^2,\ \min U_{\delta,L}<E<E_*}s_\delta(E,L).
$$
The periods are bounded above and below away from zero for all small $\delta$. In fact (4) and (1) give convergence along any sequence of occupied invariants with $E\to E'$ to the vacuum period at $(E',L_*)$, including the circular case. For that case, writing $U-U_{\min}=y^2$ as in §1, the positive inverse Jacobian tends uniformly on the collapsing interval to $\sqrt{2/U_0''(r_c)}$, by $C^2$ convergence. In particular $\sigma_\delta\to s_0(E_*,L_*)>0$, and all minimizing sequences up to $o(1)$ have $E\to E_*$.

We need the sharper conclusion
$$
 \sup_{\substack{L_*<L<L_*+\delta^2\\
              \delta^2\le E_*-E\le2\delta^2}}
 (s_\delta(E,L)-\sigma_\delta)=o(\delta).                         \tag{6}
$$
On a fixed small energy interval ending at $E_*$, the roots are uniformly simple and separated. Uniformly there and for the indicated $L$,
$$
 s_\delta(E,L)=s_0(E,L_*)+\delta S(E)+o(\delta)                   \tag{7}
$$
for a continuous $S$. Here are details to avoid differentiating singular integrals at moving endpoints. Both roots of $H=E^2-U_{\delta,L}^2$ have uniform first variations with continuous coefficients by (4) and the simple-root formula. Pull $r$ back affinely to $t\in[0,1]$ between those roots. The pulled-back $H$ has a first variation in $C^1_t$ by (4), smoothness of the vacuum potential and $L-L_*=O(\delta^2)$. Both the variation and the remainder vanish at the endpoints. Division by $t(1-t)$ maps this space of endpoint-zero $C^1$ functions boundedly to $C^0$. The quotient has a uniform positive lower bound. In (1) the remaining factor $b E/\alpha$ has a continuous first variation after pullback. The only weight left is $[t(1-t)]^{-1/2}$, proving (7).

Evaluating (7) at a point within $\delta^2$ of the infimum yields
$\sigma_\delta\ge s_0(E_*,L_*)+\delta S(E_*)+o(\delta)$ by the vacuum minimum and the convergence of near-minimizers. In the trial strip the vacuum term differs from that minimum by $O(\delta^2)$. This proves (6). Simply knowing an $O(\delta)$ bound on the period perturbation would be insufficient.

## 4. A bound on the essential spectrum in the odd space

Use the measure $b\,dr\,dw\,dL/W$ on the occupied set. In angle coordinates it is $d\theta\,dE\,dL/(\omega W)$ by (1), including both branches, and $T=-\omega\partial_\theta$ on periodic fibres. The domain is the direct integral of periodic $H^1$ with the graph norm. The reflection $w\mapsto-w$ is $\theta\mapsto2\pi-\theta$. Thus for odd $g$,
$$
 \|Tg\|^2\ge\sigma_\delta\|g\|^2.                              \tag{8}
$$
The correction $C=B-T$ on odd inputs is
$$
 Cg=4\pi r W\alpha^2 b\,w^2 j_g/\epsilon,\qquad
 j_g=\frac{\pi}{r^2}\int w g\,dw\,dL .
$$
By (5) and Cauchy–Schwarz, $\|j_g\|_{L^2(dr)}\le C_a\sqrt\delta\,\|g\|$, and $\|Cg\|\le C_a\delta\|g\|$. The same estimate holds for even inputs with the two moments interchanged. In the full space the two terms of $C$ are negative adjoints by integration at each $r$. Hence $B=T+C$ is skew-adjoint, interchanges parity and the odd square $-B^2$ is associated with the closed form $\|Bg\|^2$ on odd $D(T)$. It is uniformly positive by (8) for small $\delta$.

For clarity, the needed compactness on odd inputs follows directly. With $J=\int wg\,dw\,dL$, the transport formula gives in distributions on the interior of $I$
$$
 J'=-\frac b\alpha\int\epsilon Tg\,dw\,dL-2\mu'J.               \tag{9}
$$
Indeed $T=-(\alpha/b)[(w/\epsilon)\partial_r-(\mu'\epsilon-L/(r^3\epsilon))\partial_w]$, and $\partial_w(\mu'\epsilon^2-L/r^3)=2\mu'w$. One may first use smooth Fourier polynomials in $\theta$ with smooth coefficients compactly supported inside the invariant domain. They are graph dense by truncating in invariants and Fourier order, then approximating the coefficients. The smooth flow through the two simple turning points gives the same identity there. For fixed $\delta$, the velocity integrals on the right are bounded into $L^2(dr)$ by the bound on $\int W$. Thus (9) extends by density. Compactness of $H^1(I)\hookrightarrow L^2(I)$ proves compactness of $C:D(T)_{\rm odd}\to H$.

Consequently the bottom of the odd essential spectrum is at least $\sigma_\delta$. Otherwise a spectral subspace strictly below this threshold with a fixed margin would contain an orthonormal sequence with bounded $B$ and hence bounded $T$ norms. Its $C$ images converge to zero by compactness and weak convergence, contradicting (8). This argument needs only the lower bound.

## 5. The strict inequality

Let $\chi(E)$ be the indicator of the trial strip in (6), and put
$$
 g=W\chi\sin\theta,\qquad
 M_\delta=\int W\chi\,dE\,dL=\delta[F(2)-F(1)].
$$
All of the strip is occupied on the angular bump for small $\delta$. This is a form-domain vector since the cutoff is in invariants. Its squared norm is $\int P W\chi\,dE\,dL/2\asymp\delta$ and
$$
 \|Tg\|^2/\|g\|^2=\sigma_\delta+o(\delta)
$$
by (6). Moreover the radial current satisfies
$$
 j_g(r)=\frac{2\pi}{r^2}\int_{\text{orbits through }r}
              W\chi\frac{\epsilon}{\alpha}\sin\theta_{\rm out}\,dE\,dL.
$$
Dividing by $M_\delta$, this converges uniformly on $I$ to
$2\pi r^{-2}(\epsilon_*/\alpha_0)\sin\theta_{*,\rm out}$ on the vacuum orbit, extended by zero off its range. Here $\epsilon_*=E_*/\alpha_0$. Indeed the two simple roots converge uniformly for strip orbits, and the outward normalized times extended by $0,\pi$ on the two sides converge uniformly by the endpoint substitution of §3. The sine vanishes at both joins.

Since $Tg=-\omega W\chi\cos\theta$, exact substitution into the form gives
$$
 \langle Tg,Cg\rangle
 =-4\pi\int W\chi\,dE\,dL\int_0^{2\pi}
   \cos\theta\,r\alpha^2 b\,\frac{w^2}{\epsilon}\,j_g(r)\,d\theta .
$$
Both half-orbits give equal contributions. Uniform orbit convergence, the current limit and $\alpha_0 b_0=1$ yield
$$
 M_\delta^{-2}\langle Tg,Cg\rangle\longrightarrow -16\pi^2 I_*<0.
$$
Thus the normalized mixed term is strictly negative of order $\delta$ while $\|Cg\|^2/\|g\|^2=O(\delta^2)$. It follows that
$$
 0<\inf\sigma(-B^2|_{\rm odd})\le
 \|Bg\|^2/\|g\|^2<\sigma_\delta\le\inf\sigma_{\rm ess}(-B^2|_{\rm odd}).
$$
The variational principle proves the theorem.

Finally divide the lapse and energies by $\alpha_\infty$. With the corresponding reparametrization of $\phi$, the derivative weight $W$ is multiplied by $\alpha_\infty$, the Hilbert measure changes by a constant, and both $T$ and $C$ are divided by $\alpha_\infty$. The strict inequality survives in asymptotically normalized time.

## Context

The formulation with occupied invariants follows (S1)–(S4) and (4.12) of [Günther, Rein and Straub](https://arxiv.org/pdf/2204.10620). Their fixed-profile small-shell results motivate the geometry. We prove the estimates for (3) separately. See also the [thesis cited in the problem, §4.3.4](https://epub.uni-bayreuth.de/id/eprint/7337/1/bib_version_A4.pdf) for spectral background and [Hadžić, Rein and Straub](https://arxiv.org/abs/2102.11672) for related gap questions in Vlasov–Poisson theory. An earlier [PC-2446 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7230) concerns multiple wells. Here the shell has a single occupied well. The mechanism is localization in both invariants at a moving spectral edge and a signed current integral.


## Appendix. Parity and the restricted essential spectra

Here is a separate observation about the inclusion in [S. Wolfschmidt, Theorem 4.3.18 and the discussion on p. 127](https://epub.uni-bayreuth.de/id/eprint/7337/1/bib_version_A4.pdf). In the setting of that theorem the odd essential spectra of $-B^2$ and $-T^2$ agree. The only inputs needed besides parity are the **unrestricted** equality (4.68) and the two odd gaps (bounded radial periods for $T$, Corollary 4.3.19 for $B$).

Indeed, let $S$ be either skew-adjoint operator on the full space. Reflection preserves its domain and anticommutes with $S$ by the transport formula and the parity of the two moments. In the odd-even splitting, with $X=S|_{D(S)\cap H_{\rm odd}}$ mapping into the even space, the blocks of $S$ are
$$
 S=\begin{pmatrix}0&-X^*\\X&0\end{pmatrix}.
$$
The domain splits by the bounded parity projections. Closedness and density pass to $X$, and the even block has exactly the indicated domain by skew-adjointness. Hence the two restrictions of $-S^2$ are $X^*X$ and $XX^*$. The partial isometry in the polar decomposition of $X$ intertwines their positive parts unitarily on the respective kernel complements. In particular their essential spectra agree away from zero. The full square is their finite direct sum, so its positive essential spectrum coincides with that of the odd square. Apply this twice and remove zero using the odd gaps. No matching of the two kernels is needed.

This observation handles the restriction step. The actual discrete eigenvalue comes from §§1–5 and uses only (8)–(9) for the essential bound.

