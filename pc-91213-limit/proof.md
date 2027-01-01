# The cutoff limit for simultaneous phase and loss sensitivity

## 1. Claim and attribution

In [PC-91213](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91213), set $p=\eta$, $q=1-p$, with $0<p<1$. Use the problem's model, a pure single-mode probe supported on numbers $0,\ldots,N$, vacuum loss, no retained reference, and separate SLD information for the two local derivatives. Write

$$
 s_N=\frac1{2N}\left(\frac{qF_{\phi\phi}}{4p}+pqF_{\eta\eta}\right),
 \qquad S_N(p)=\sup s_N .
$$

The answer at $p=9/10$ is **no**. In fact
$$
 \boxed{\ \lim_N S_N(p)=\mathcal D(p)<1,\qquad
 S_N(9/10)\le 1-3\cdot 10^{-39}\quad(N\ge1).\ }                 \tag{1}
$$
Here $\mathcal D$ is a displacement benchmark on the same one-mode loss channel. For a state $\rho$ of finite number support let $J(\rho)$ be the sum of the two SLD informations at zero for displacements $W(x)$ and $W(iy)$, divided by eight, where $W(z)=\exp(za^\dagger-\bar z a)$. Thus $J$ of the vacuum is one. With $\Lambda_p$ the pure-loss channel,

$$
 \mathcal D(p)=q\sup_\chi J(\Lambda_p(|\chi\rangle\langle\chi|)),       \tag{2}
$$

over normalized finite number superpositions of any length. In particular $\mathcal D(p)=q$ for $0<p\le1/2$. Formula (2) identifies a different optimization with no high-energy normalization or cutoff limit. It does not evaluate the optimum in closed form at $9/10$.

[Huai-Ming Yu, #11501](https://github.com/OpenRSI-Foundation/physics-commons/issues/11501) already answered the yes/no question with a uniform deficit $10^{-44}$ and gave a near-saturating family. See [Yu's proof](https://github.com/hmyuuu/OP/blob/4b0251856be020f73837d46c1c5f17ee13bbcbd7/problems/pc-091213-single-mode-phase-loss-metrology/proof.md), particularly §§2–5. We use his purification and displaced-entry method. Our contributions are the two directions of the limit reduction, the complementary formula and its consequences, and a sharper explicit bound by retaining the disk radius in the strip estimate. Background on the physical question is in [Ohno Bezerra, Albarelli and Demkowicz-Dobrzański](https://arxiv.org/abs/2504.02893). The proofs below concern the single-mode convention of the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10890).

## 2. A complex witness for two real directions

Let $b,a$ annihilate the retained mode $B$ and the environment $E$, respectively, and define
$$
 c=\sqrt p\,b+\sqrt q\,a,\qquad d=\sqrt q\,b-\sqrt p\,a .
$$
The purification $\Psi=U_p\psi$ puts the probe in $c$ and vacuum in $d$, giving the positive binomial coefficients of the problem. Set $P=|\psi\rangle\langle\psi|$, $\mu=\langle n\rangle_\psi$ and
$$
 V=d^\dagger\Psi,\qquad T=d^\dagger c\Psi
   =\frac{q n_B-p n_E}{\sqrt{pq}}\Psi .
$$
Their squared norms are $1,\mu$, and both are orthogonal to $\Psi$. At the operating point, an environment phase $e^{-i\ell\phi/q}$ on loss branch $\ell$ gives derivative vectors $i\sqrt{p/q}\,T$ for phase and $T/(2\sqrt{pq})$ for transmission by direct differentiation.

Let $\Pi_B$ denote real orthogonal projection onto $H\Psi$ with $H=H^\dagger$ on $B$ (or its closure). For a purification tangent $Y$ the SLD information is $4\|\Pi_BY\|^2$. Indeed, for every Hermitian test $H$, the inner product of $H\Psi$ with $2Y$ in the real metric equals $\operatorname{Tr}(H\dot\rho_B)$, hence that with $L\Psi$ for the SLD $L$. The kernel block of the derivative is zero. Define
$$
 Q_B(Y)=\frac{\|\Pi_BY\|^2+\|\Pi_B iY\|^2}{2}
   =\sup_X\{2\Re\langle X\Psi,Y\rangle-C_B(X)\},
 \quad C_B(X)=\|X\Psi\|^2+\|X^\dagger\Psi\|^2.               \tag{3}
$$
Take $X=(H-iK)/2$ in the two real projection variational formulas. One can use bounded finite-rank tests throughout for finite number support. We have
$$
 N s_N=Q_B(T),\qquad Q_B(V)=qJ(\Lambda_p(P)),\qquad
 Q_E(V)=pJ(\Lambda_q(P)).                                    \tag{4}
$$
For the latter identities displace the initially empty $d$ port. Its real and imaginary tangents are $V,iV$, and the output displacements scale by $\sqrt q,-\sqrt p$ respectively.

In Schmidt bases $\Psi=\sum_i\sqrt{\lambda_i}|i,i\rangle$, with zeros adjoined as needed, the optimum in (3) and its value are
$$
 X_{ij}=\frac{Y_{ij}\sqrt{\lambda_j}}{\lambda_i+\lambda_j},
 \qquad Q_B(Y)=\sum_{ij}\frac{\lambda_j|Y_{ij}|^2}{\lambda_i+\lambda_j},       \tag{5}
$$
with zero terms for zero denominators. In particular $C_B(X)=\langle X\Psi,Y\rangle=Q_B(Y)$ and $\langle X\Psi,\Psi\rangle=\langle Y,\Psi\rangle/2$ there. Since $V$ is a sum of local excitations it has no component in the product of the two kernels. Interchanging $i,j$ in the complement gives
$$
 q J(\Lambda_p(P))+p J(\Lambda_q(P))=1.                         \tag{6}
$$
If $p<q$, split the $q$ output again with vacuum at transmission $p/q=t$. Its marginal is the $p$ output. To displace that marginal by $z$, displace the two inputs to this splitter by $\sqrt t\,z,\sqrt{1-t}\,z$. Information adds on product states (the SLDs add and have zero means) and cannot increase on discarding a mode (restrict the tests). Thus $J_B\le tJ_E+1-t$ where $J_B=J(\Lambda_p(P))$ and $J_E=J(\Lambda_q(P))$. With (6), $J_B>1$ is impossible. For $p=q$ use symmetry. Vacuum gives equality, proving the stated evaluation of (2).


## 3. Upper transfer, uniformly over probes

Fix $p$ in the open unit interval. All error estimates in this section are uniform in the input at that $p$. Take $X$ from (5) for $T$ and put $Q=Q_B(T)\le N$. We may support $X$ on the first $N+1$ number levels. Even arbitrarily small nonzero Schmidt weights cause no large inverse-weight error here. Indeed
$$
 |T_{ij}|\le N(q\sqrt{\lambda_j}+p\sqrt{\lambda_i})/\sqrt{pq},
 \qquad \|X\|\le (N+1)N/\sqrt{pq},
$$
by the two local number terms and (5), bounding the norm by dimension times maximum entry.

Let $h=N^{2/3}$ and $R=1_{\{n_B\le pN+h\}}$. Both $\|(1-R)\Psi\|^2$ and the probability of $n_E>qN+h$ are at most $\exp(-2N^{1/3})$. Indeed the number laws mix binomials with at most $N$ trials. The exponential bound follows by the centered Bernoulli log moment generating function having second derivative at most $1/4$, followed by exponential Markov optimization. Consequently $\|(1-R)T\|$ and $\|(1-R)b\Psi\|$ also decay faster than every inverse power, by multiplication by at most $O_p(N)$ and the lowering action of $b$. Here and below a negligible error denotes such decay, even after multiplication by a fixed polynomial.

Use the witness $Z=b^\dagger R X$ for $V$. The commutator gives $b V=\sqrt p\,T+\sqrt q\,\Psi$. Thus
$$
 \langle Z\Psi,V\rangle=\sqrt p\,Q+\text{negligible},
$$
since $\langle X\Psi,\Psi\rangle=0$. For the two costs,
$$
 \|Z\Psi\|^2\le(pN+h+1)\|X\Psi\|^2,
$$
$$
 \begin{aligned}
 \|Z^\dagger\Psi\|^2&=\|X^\dagger b\Psi\|^2+\text{negligible}\\
 &= (p/q)\langle X^\dagger\Psi,n_E X^\dagger\Psi\rangle+\text{negligible}\\
 &\le(pN+ph/q)\|X^\dagger\Psi\|^2+\text{negligible}.
 \end{aligned}
$$
The equality uses $b\Psi=\sqrt{p/q}\,a\Psi$ and commutation across the modes. The tail is controlled by $N\|X\|^2$ times the original environment tail probability. Put $A=pN+1+h\max(1,p/q)$. Testing (3) at $\sqrt p\,Z/A$ gives $Q_B(V)\ge pQ/A-o(1)$ without dividing by $Q$. It follows that
$$
 S_N(p)\le\mathcal D(p)+O_p(N^{-1/3}).                          \tag{7}
$$

## 4. Reverse transfer with a hard cutoff

Fix a normalized finite seed $\chi$ supported through level $m$. Displace the input by the real $\alpha=\sqrt{N-N^{2/3}}$, project onto levels through $N$, then normalize. For large $N$ this changes the displaced state negligibly even in the graph norm of annihilation. To see this, expand each displaced $j$th number vector as $(c^\dagger-\alpha)^j|\alpha\rangle/\sqrt{j!}$ in input notation. Its coefficient at level $n$ is the coherent coefficient times a sum of $j+1$ terms proportional to $\alpha^{j-2l} n^{\underline l}$, $0\le l\le j$. Squared polynomial factors, even with an extra $1+n$, have polynomial second moment under the Poisson law of mean $N-N^{2/3}$. Its upper tail beyond $N$ is $\exp(-\Omega(N^{1/3}))$ or smaller by exponential Markov with parameter $N^{-1/3}/2$. Cauchy–Schwarz proves the assertion including normalization.

Undo the two fixed nominal output displacements. This does not change (3), with the tests conjugated accordingly. In those coordinates $\Psi_N\to U_p\chi$ and
$$
 T_N/\sqrt N\ \longrightarrow\ d^\dagger U_p\chi,
$$
since annihilation before truncation pulls back to $c+\alpha$, and exciting the empty port is isometric. Every fixed bounded test in (3) passes to the limit. Taking the supremum after the lower limit gives $\liminf S_N(p)\ge Q_B(d^\dagger U_p\chi)$. Now take all seeds. This proves the limit without assuming continuity of optimal SLDs under rank changes.

## 5. Strict deficit and the explicit constant

Here we give the finite-cutoff estimate, spelling out the adaptations of [Yu's §§2–5](https://github.com/hmyuuu/OP/blob/4b0251856be020f73837d46c1c5f17ee13bbcbd7/problems/pc-091213-single-mode-phase-loss-metrology/proof.md). Put
$$
 D_*=\mu-Q_B(T),\quad C=aP,\quad X_*=[C,a^\dagger],\quad Z_*=\Lambda_q(X_*).
$$
In single-mode expressions $a$ is the annihilator of that mode. Then
$$
 \sqrt{p/q}\,\|Z_*\|_1\le\sqrt{2D_*}.                             \tag{8}
$$
Indeed $\operatorname{Tr}_B |T\rangle\langle\Psi|=\sqrt{p/q}\, Z_*$. With $\sigma=\Lambda_q(P)$, tracing $n_B$ gives $p\Lambda_q(aPa^\dagger)$ by cycling the retained operators, and tracing $n_B+n_E$ gives $\Lambda_q(nP)$. These identities yield the assertion. To bound the trace norm of this cross term, pair with a polar unitary $H+iK$ chosen to give the trace norm in real part. Then $H,K$ are Hermitian and $H^2+K^2=I$. Each $iH_E\Psi$ is real orthogonal to all Hermitian retained tests. The polar pairing uses the projections of $T,iT$ onto the corresponding orthogonal complement, paired with $-iK\Psi,iH\Psi$. Cauchy–Schwarz gives (8).

Let $A_{jk}(z)$ denote the $(j,k)$ entry of $W(z)^\dagger A W(z)$ and $d\nu=d^2z/\pi$. We use $\int |A_{jk}|d\nu\le\|A\|_1$ by singular-value expansion and the resolution $\int W(z)|j\rangle\langle j|W(z)^\dagger d\nu=I$. For example in the position representation a displacement translates by $\sqrt2\Re z$ and modulates by $\sqrt2\Im z$ up to phase. Plancherel integration of the squared overlap against the modulation, then the translation, gives the product of the squared norms with this measure.

Write $p_j=P_{jj}(z)$. Direct multiplication gives
$$
 (X_*)_{00}=p_1+zP_{01},\qquad
 (X_*)_{10}=\sqrt2 P_{21}-P_{10}+z(p_1-p_0).
$$
Purity implies $|P_{01}|+|p_1-p_0|/2\ge(p_0+p_1)/2$. In a number state $n$, the two radial densities after angle integration are $e^{-u}u^n/n!$ and that density times $(n-u)^2/u$ for $u=|z|^2$ (use $W(z)|1\rangle=(a^\dagger-\bar z)|z\rangle$). Their $\sqrt u$ moments are $\Gamma(n+3/2)/n!$ and this times $1+1/(4n+2)$. Both are at least $\sqrt{n+1/2}$ by log convexity of $\Gamma$, hence at least $n/\sqrt N$. Angular integration removes coherences. The terms without $z$ cost less than four in integrated absolute value, yielding
$$
 \int\left(|(X_*)_{00}|+\tfrac12 |(X_*)_{10}|\right)d\nu
 \ \ge\ \mu/\sqrt N-4 .                                           \tag{9}
$$


For $|t|<1$ use displaced sums $F_A=\sum_{j\ge0} t^j A_{jj}(z)$ and $G_A=\sum_{j\ge0}\sqrt{j+1}\,t^j A_{j+1,j}(z)$. Their $L^1(d\nu)$ bounds are $\|A\|_1/(1-r)$ and $\|A\|_1/(1-r)^{3/2}$ for $r=|t|$, the second by Cauchy–Schwarz on the series. As displacement leaves the commutator with $a^\dagger$ unchanged except for displacing $C$,
$$
 F_{X_*}=(1-t)\sum_{j\ge0}\sqrt{j+1}\,t^j C_{j,j+1}(z),\qquad
 G_{X_*}=(1-t)\partial_t F_C-F_C .
$$
Since $\|C\|_1=\sqrt\mu$, the sum of the first norm and half the second is bounded by
$$
 \sqrt\mu\left(\frac{|1-t|}{(1-r)^{3/2}}+\frac{1}{2(1-r)}
 +\frac{|1-t|}{2(1-r)^2}\right).                                  \tag{10}
$$
For $t=p+qw$, $|w|<1$, attenuation gives
$$
 F_{Z_*}(w,\sqrt q z)=F_{X_*}(t,z),\qquad
 G_{Z_*}(w,\sqrt q z)=\sqrt q\,G_{X_*}(t,z).
$$
Displacements split through the beam splitter. On matrix units the first identity is the binomial generating function, and the second uses $|j+1\rangle\langle j|$ with multiplier $\sqrt{q(j+1)}(p+qw)^j$ after summing, from the same binomial coefficients. Extension follows by trace norm continuity at each argument. The change of area gives the alternative bound
$$
 \|Z_*\|_1\left(\frac1{q(1-|w|)}+
       \frac1{2[q(1-|w|)]^{3/2}}\right).                            \tag{11}
$$

Put $s=x+iy$, $t=1-2/(s+1)$, $h=|s+1|$. Choose two fixed measurable phases $u(z),v(z)$ aligning the two entries in (9) positively. Interpolate the analytic function
$$
 L(s)=(1-t)^3\int(uF_{X_*}(t,z)+vG_{X_*}(t,z)/2)\,d\nu .
$$
The series converge locally in $L^1$. Since $|1-t|^2=(1-r^2)/x$, (10) gives the following radius-dependent bound for $x>0$:
$$
 |L(s)|/\sqrt\mu\le
 \frac{(1+r)^2(\sqrt{1-r}+1/2)+
     \sqrt{x}(1+r)^{3/2}\sqrt{1-r}/2}{x^2}.                       \tag{12}
$$
We assume $\mu>0$, since vacuum has zero score. This also bounds $L$ on closed strips in the right half-plane. When $x>p/q$, $q(1-|w|)\ge 2(x-p/q)/h^2$ by substitution, hence (11) gives
$$
 |L(s)|\le\|Z_*\|_1\left(\frac4{(x-p/q)h}
                   +\frac{\sqrt2}{(x-p/q)^{3/2}}\right).             \tag{13}
$$
At $x=3/8$ the right side of (12) is less than 25. Indeed $(2-u^2)^2(u+1/2)$ for $u=\sqrt{1-r}$ is maximized at the zero of $2-2u-5u^2$ between $0.4633$ and $0.4634$. The second numerator term is at most $\sqrt{(3/8)27/16}/2<2/5$, by maximizing $(1+r)^3(1-r)$ at $1/2$.

At $p=9/10$, set the right line at $37/4$, where the bracket in (13) is below 13. Three lines at $s=1$ with weight $\theta=5/71$ on the right now gives
$$
 \mu/\sqrt N-4\le |L(1)|\le(25\sqrt\mu)^{1-\theta}(13\|Z_*\|_1)^\theta .
$$
For completeness the interpolation follows by dividing by the two boundary bounds to powers $(b-s)/(b-a),(s-a)/(b-a)$ on $a\le x\le b$, applying the maximum principle after multiplication by $\exp(\epsilon(s-1)^2)$ on tall rectangles, and taking $\epsilon\downarrow0$. Zero bounds follow by continuity.

If $\mu/N<0.9995$, the score is at most $\mu/N$. For $N<10^8$ the phase gauge bound gives $1-s_N\ge9/(2(N+9))$. Indeed a general loss-branch phase $e^{-i l\ell\phi}$ with real $l$ and subtraction of the overall mean give $F_{\phi\phi}/4\le\min_l[(1-lq)^2\operatorname{Var}(n)+l^2pq\mu]$. Use $\operatorname{Var}(n)\le N\mu$ and the second ratio at most one. Otherwise the left side divided by $\sqrt N$ is at least $0.999$. From (8),
$$
 1-s_N\ge D_*/N\ge
 \frac{9(999/1000)^{142/5}}{338\cdot25^{132/5}}>3\cdot10^{-39}.
$$
The last comparison may be raised to the fifth power and made with integers. The guaranteed deficit is 300000 times the explicit bound stated in #11501. This comparison says nothing about the size of the actual deficit beyond the bounds themselves.

For any other fixed $p\in(0,1)$ choose the same left line and any finite $b>\max(1,p/q)$. If $s_N\to1$ along a sequence $N\to\infty$, then $\mu/N\to1$ and $\|Z_*\|_1/\sqrt N\to0$ by (8). Applying the same interpolation to $L/\sqrt N$ contradicts (9). This completes (1).

## Scope

The probe can depend on the cutoff, and no joint readout of the two parameters was assumed. The finite calculations in [check.py](check.py) test identities and constants. Uniformity, the cutoff construction and strictness rely on the analytic argument. No optimal probe at $p=9/10$ is claimed.
