# Apex amplitude and the first finite-radius term for a Robin wedge

Denis Titov · [PC-91679](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91679)

## 1. Result

Put $\beta=\alpha/2$, $\nu=\pi/\alpha>1/2$, and $\Omega_R=\{0<r<R,\ |\phi|<\beta\}$. Let $S_R$ denote its two straight sides and $C_R$ its circular arc. Let $v_R$ be harmonic of finite energy, with $\partial_n v_R+v_R=0$ on $S_R$ (outward normal), and trace $W=r^\nu\cos(\nu\phi)$ on $C_R$. Use its continuous value at the vertex as in the problem.

**Theorem.** For every fixed $0<\alpha<2\pi$,

$$
v_R(0)=\Gamma(1+\nu)\left(1-\frac{4\nu^2}{\alpha(2\nu-1)R}
+O_\nu(R^{-1-\gamma})\right),\qquad
m=\min(\nu-1/2,1/2),\quad \gamma=\frac{m}{1+2m}.
\tag{1}
$$

In particular the proposed stationary value holds for all the nonintegral exponents too. D. S. Grebenkov, [Survival in a partially reactive wedge](https://arxiv.org/abs/2609.02665v2), §§2.3 and 2.5, derives the integer normalization by polynomials and proposes $b_\nu=1/\Gamma(1+\nu)$ in (16). We evaluate his finite-sector limit directly. No assumption on matching a time-dependent solution is used.

The idea is to build a harmonic function with a logarithmic pole at the apex. Its side moment at $\nu$ determines the answer. Reflection of a Mellin factor gives that moment without solving for the full growing profile.

## 2. A reflected Mellin factor

Set $Q=1+\nu$. On $0<\Re s<Q$ define

$$
P(s)=\exp\int_0^\infty
\left[\frac{\cosh((Q/2-s)t)}{2\sinh(t/2)\cosh(\nu t/2)}
-\frac1t\right]\frac{dt}{t}.
$$

The bracket is $O(t)$ at zero. At infinity the hyperbolic quotient decays exponentially on closed interior substrips, and $1/t^2$ is integrable there. Hence $P$ is holomorphic, nonvanishing and positive on the real segment. The exponent gives a fixed logarithm. Directly,

$$
P(Q-s)=P(s),\qquad |P(\sigma+i\tau)|\le P(\sigma).
$$

For $0<\Re s<\nu$, subtraction of the two logarithms gives

$$
\log P(s+1)-\log P(s)
=-\int_0^\infty\frac{\sinh((\nu/2-s)t)}{\cosh(\nu t/2)}\frac{dt}{t}.
$$

Its derivative is

$$
\int_0^\infty\frac{e^{-st}+e^{-(\nu-s)t}}{1+e^{-\nu t}}\,dt
=\frac1\nu\int_0^\infty\frac{x^{s/\nu-1}}{1+x}\,dx
=\frac{\pi}{\nu\sin(\pi s/\nu)}.
$$

Here substitute $x=e^{-\nu t}$, invert the second integral and use Euler's beta integral. This is the logarithmic derivative of $\tan(\beta s)$, and the ratio $P(s+1)/P(s)$ and the tangent both equal one at $s=\nu/2$. Thus $P(s+1)=\tan(\beta s)P(s)$.

Write $A=\Gamma(\nu)$, $C=P(1)/\beta$ and $H(s)=\Gamma(s)P(s)/C$. The recurrence continues these functions across the edges wherever used below. We have

$$
H(s+1)=s\tan(\beta s)H(s),\qquad
H(s)=s^{-2}+O(s^{-1})\ \ (s\to0),\qquad
H(\nu)=\beta A . \tag{2}
$$

Indeed $P(s)=P(s+1)/\tan(\beta s)$ has residue $C$ at zero, and $P(\nu)=P(1)$ by reflection. Vertical lines in closed interior substrips have exponential decay for $H$ up to polynomial factors by Stirling's formula and the bound on $P$. This remains true at large imaginary parts in the small continuations below by (2).

## 3. The logarithmic solution

Take $0<b<\nu$. With contours directed upwards define

$$
h(r,\phi)=\frac1{2\pi i}\int_{\Re s=b}
H(s) r^{-s}\frac{\cos(s\phi)}{\cos(\beta s)}\,ds .
$$

The angular ratio is bounded at large imaginary parts uniformly for $|\phi|\le\beta$, with polynomial losses for derivatives. The integral gives a real harmonic function by differentiation and conjugation. On either side the outward derivative equals

$$
-\frac1{2\pi i}\int_{\Re s=b} s\tan(\beta s)H(s) r^{-s-1}\,ds
=-h(r,\beta).
$$

Use (2) and shift the wall integral from $b+1$ back to $b$ inside the holomorphic strip of $H$. Thus the side condition is exactly the homogeneous Robin one.

Choose $\gamma<d<\min(1,\nu,2\nu-1)$, possible for each fixed angle. Moving the contour to $-d$ crosses only the double pole at zero. Indeed for $-d\le\Re s\le0$ use $H(s+1)/(s\tan(\beta s))$. The angular ratio has no linear term at zero. We obtain

$$
 h(r,\phi)=-\log r+c_\nu+O_\nu(r^d),\qquad r\downarrow0 .
\tag{3}
$$

Moving instead to $Q+d$ crosses first the pole of the angular ratio at $\nu$, then a pole of $H$ at $Q$. The first integrand residue is $-A r^{-\nu}\cos(\nu\phi)$ by (2). For the second use $H(s)=(s-1)\tan(\beta(s-1))H(s-1)$, giving $\operatorname{Res}_Q H=-\nu A$. The next positive angular pole $3\nu$ lies strictly to the right of $Q+d$, and $\cos(\beta Q)=-\sin\beta\ne0$. The rightward shift subtracts residues. Thus

$$
\begin{aligned}
h(r,\phi)&=A r^{-\nu}\cos(\nu\phi)+O_\nu(r^{-\nu-1}),\\
h(r,\pm\beta)&=\nu A r^{-\nu-1}+O_\nu(r^{-\nu-1-d}),\qquad r\to\infty .
\end{aligned}\tag{4}
$$

All estimates are uniform in angle where applicable. In (3) and the first line of (4) one may also apply $r\partial_r$ or $\partial_\phi$ to the remainder with the stated bound. Horizontal contour pieces vanish by exponential decay. The side moment is therefore an ordinary convergent integral,

$$
\int_0^\infty h(r,\beta)r^{\nu-1}\,dr=H(\nu)=\beta A . \tag{5}
$$

For detail, on the wall the angular ratio cancels. Shift its contour to $\nu$ inside the strip. Then $e^{\nu z}h(e^z,\beta)$ is the inverse Fourier integral of $H(\nu+i\tau)$ with negative exponential. Both functions are integrable by (3)–(4) and the vertical bounds. Fourier inversion at frequency zero gives (5).

## 4. Exact vertex identity in a finite sector

For $H^1$ functions write

$$
B_R(a,b)=\int_{\Omega_R}\nabla a\cdot\nabla b+\int_{S_R}ab
$$

with area and arclength measures respectively. Let $g_R$ be harmonic with the same homogeneous Robin condition on the rays and arc trace $h(R,\phi)$. It is the unique minimizer of $B_R(g,g)$ at this trace. Indeed the trace has an $H^1$ lift supported away from the tip and Poincaré's inequality on functions of zero arc trace gives coercivity. The same weak formulation applies to $v_R$.

Put $u=v_R-W$, with zero arc trace. Since $W$ vanishes on the sides and has outward derivative $-f(r)$ there, where $f(r)=\nu r^{\nu-1}$, we have

$$
 B_R(u,\zeta)=\int_{S_R} f\zeta
 \quad\text{for all }\zeta\in H^1(\Omega_R)\text{ of zero arc trace}.
$$

Here $f\in L^2(S_R)$ precisely in the range needed, $\nu>1/2$. There is no vertex flux from $W$, whose normal derivative on a circle of radius $\epsilon$ is $O(\epsilon^{\nu-1})$.

Set $L=\log(R/r)$ and $q=h-g_R-L$. By (3), $q\in H^1(\Omega_R)$ and has zero arc trace. Its weak equation is

$$
 B_R(q,\zeta)=-\int_{S_R}L\zeta.
$$

For tests supported away from the apex this follows from the wall conditions and $\partial_n L=0$ on the rays. Such tests are dense among zero-arc tests. First truncate a test to be bounded, then multiply by a cutoff rising linearly in $\log r$ from zero at $\epsilon^2$ to one at $\epsilon$. Its squared gradient integral is $\alpha/|\log\epsilon|$. The side terms pass to the limit by the trace inequality and $L\in L^2(S_R)$.

Take $L_\epsilon=\min(L,\log(R/\epsilon))$. Test the $u$ equation with $q+L_\epsilon$ and the $q$ equation with $u$. By symmetry,

$$
\int_{S_R} f(q+L_\epsilon)=
\int_{\Omega_R}\nabla u\cdot\nabla L_\epsilon+
\int_{S_R}(L_\epsilon-L)u.
$$

The last term vanishes in the limit. The gradient integral is $\int_{-\beta}^\beta u(\epsilon,\phi)\,d\phi$ for almost every $\epsilon$, by radial integration and the zero outer trace. Taking the limit and using the specified continuity of $v_R$ and $W(0)=0$ yields

$$
\alpha v_R(0)=\int_{S_R} f(h-g_R). \tag{6}
$$

The factor is the sector angle. In particular the proof has not inserted a Dirac evaluation into an $H^1$ variational equation.

## 5. The arc correction

Scale to $\Omega_1$ with radial variable $t$ and write $Y_R(t,\phi)=R^\nu g_R(Rt,\phi)$. Its trace at $t=1$ is $A\cos(\nu\phi)+e_R(\phi)$ where $\|e_R\|_{C^1}=O(R^{-1})$ by (4). It minimizes

$$
\|\nabla Y\|_2^2+R\|Y\|_{L^2(S_1)}^2 .
$$

The competitor $AW+\chi(t)e_R(\phi)$, with a fixed smooth cutoff vanishing below $1/2$ and equal to one near the arc, has energy at most $A^2\|\nabla W\|_2^2+O(R^{-1})$. In unit coordinates $W=t^\nu\cos(\nu\phi)$ and $f=\nu t^{\nu-1}$. Put $D_R=Y_R-AW$. Integrating the cross term against $W$ gives
$\int\nabla W\cdot\nabla D_R=\int_{C_1}\nu\cos(\nu\phi)e_R-\int_{S_1} fY_R$.
Thus

$$
\|\nabla D_R\|_2^2+R\|Y_R\|_{L^2(S_1)}^2
\le O(R^{-1})+2A\|f\|_{L^2(S_1)}\|Y_R\|_{L^2(S_1)}.
$$

Absorb half the trace term. We obtain $\|\nabla D_R\|_2=O(R^{-1/2})$ and $\|R Y_R\|_{L^2(S_1)}=O(1)$. For every zero-arc test $\zeta$ the weak equation now gives

$$
\int_{S_1}(R Y_R-A f)\zeta=-\int_{\Omega_1}\nabla D_R\cdot\nabla\zeta . \tag{7}
$$

To test against $f$ quantitatively, take $\zeta=f(t)\chi_\delta(t)$ where the cutoff is one on $[2\delta,1-2\delta]$, zero outside $[\delta,1-\delta]$ and linear in the two gaps. Then

$$
\|f-\zeta\|_{L^2(S_1)}=O(\delta^m),\qquad
\|\nabla\zeta\|_2=O(\delta^{-1/2}).
$$

The squared trace error is $O(\delta^{2\nu-1}+\delta)$. The squared gradient is bounded by a constant times
$\delta^{2\nu-2}+\int_\delta^1 t^{2\nu-3}dt+\delta^{-1}=O(\delta^{-1})$, including the logarithmic case. Use (7), the uniform trace bound and $\delta=R^{-1/(1+2m)}$ to get

$$
R\int_{S_R} f g_R
=\int_{S_1} f RY_R
=A\int_{S_1} f^2+O(R^{-\gamma})
=\frac{2 A\nu^2}{2\nu-1}+O(R^{-\gamma}). \tag{8}
$$

All radial scaling factors cancel in the first equality. Both sides of the wedge are counted.

## 6. Combining the two losses

By (5), the integral of $fh$ over the two infinite rays is $2\nu\beta A=\alpha\Gamma(1+\nu)$. By (4), the portion beyond $R$ is $2A\nu^2/R+O(R^{-1-d})$. Subtract this tail and (8) in (6). Since $d>\gamma$, division by $\alpha$ gives (1). The estimate is for fixed opening, with no uniformity asserted as $\alpha$ tends to $2\pi$.

## 7. Independent computational diagnostics

[check.py](check.py) first checks the integer polynomial recurrence from the Robin condition. For a second test it solves a truncated boundary problem for $u=v_R-W$ without using $P$ or $H$. In the coordinate $s=\log(R/r)$, the wall equation on the positive side is
$\partial_\phi u+R e^{-s}u=\nu R^\nu e^{-\nu s}$. Use evenness and truncate at $T=40$ with a Neumann condition on $u$ there. Expand the wall trace in $\sqrt{2/T}\sin(\omega_j s)$, $\omega_j=(j+1/2)\pi/T$. Harmonic extension multiplies each mode by $\cosh(\omega_j\phi)/\cosh(\omega_j\beta)$, so the outward angular derivative has multiplier $\omega_j\tanh(\omega_j\beta)$. The code uses closed formulas for the mass and forcing integrals, solves two Galerkin systems and evaluates at $(s,\phi)=(T,0)$. The [recorded numbers](check.txt) illustrate convergence, including the slow approach for reentrant angles. They are diagnostics only. Equation (1) is proved analytically.
