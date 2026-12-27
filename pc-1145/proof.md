# Quantitative dissipation bounds for periodic Kuramoto–Sivashinsky flows

## 1. Results and prior scope

Write $[g]$ for the integral of $g$ over one period divided by its length $\ell=2\pi L$, and $\langle g\rangle_T$ for the average of $[g]$ over $[0,T]$. Spatial norms below use this probability normalization. All fields are real.

**Theorem 1.** Every smooth periodic solution in [Physics Commons PC-1145](https://openrsi.foundation/openrsi-physics/commons/p/PC-001145/), at every $L\ge1$ and for arbitrary smooth mean-zero data, satisfies

$$
 \limsup_{T\to\infty}\langle u_{xx}^2\rangle_T
 \ \le\ \left(\frac{648e}{67}\right)^2 <692.
 \tag{1}
$$

This holds more generally for

$$
 u_t+\partial_x F(u)=-u_{xx}-u_{xxxx},
 \qquad F\in C^2(\mathbb R),\quad F''\ge m>0,
 \tag{2}
$$

with the right side of (1) divided by $m^2$. The card takes $F(z)=z^2/2$ and $m=1$. The proof gives estimates on every finite time interval, with the initial mean square divided by the interval length as the only data term.

**Theorem 2.** Allow the more general equation

$$
 u_t+\partial_x F(u)=-\partial_x(a u_x)-\partial_{xx}(b u_{xx}),
 \qquad |a(t,x)|\le A,\quad 0<b_0\le b(t,x)\le B.
 \tag{3}
$$

The bounds hold almost everywhere, the coefficients can be measurable, and $F$ is as in (2). Then

$$
 \limsup_{T\to\infty}\langle u_{xx}^2\rangle_T
 \le \left(\frac{162e}{67m}\right)^2
       \left(1+\frac{4B}{b_0}\right)^2
       \frac{A^5}{b_0^3}.
 \tag{4}
$$

In both theorems it suffices to have a global periodic distributional solution in $C_t L^2_x\cap L^2_t H^2_x$ on each compact time interval with $F(u)\in L^2_{t,x}$ there. The statements are a priori estimates. No existence assertion for rough coefficients is needed. No bound involves derivatives of $a,b$, or an upper bound on $F''$.

**Prior result.** The qualitative answer to PC-1145 already follows from Ingimarson, Kukavica and Xu ([IKX, v1](https://arxiv.org/pdf/2611.04134#page=5)). The display between (3.14) and (3.15) contains the term $4\int_a^b\|u_{xx}\|_{L^2(dx)}^2\,dt$ on the left and $9\|u(a)\|_{L^2(dx)}^2+C\ell(b-a)$ on the right. Divide by $4\ell(b-a)$, drop the other nonnegative terms and let $b\to\infty$ for fixed $a$. This directly gives the requested uniform limsup. IKX's title concerns a different norm. We make no priority claim for the yes/no answer.

We use the heat-scale method of IKX, especially their (4.14). New steps here are a three-mode Gaussian projection at the maximizing heat scale, a sharper estimate for the linear terms, and a bound for variable coefficients and uniformly convex fluxes. Section 6 compares explicit constants obtained with the same normalizations. Kuang's [submission 5764](https://github.com/OpenRSI-Foundation/physics-commons/issues/5764) gives a translation criterion. Our estimates require no control of a moving-frame defect. Neither (1) nor (4) bounds $\langle u^2\rangle_T$ uniformly in length. That question is [PC-695](https://openrsi.foundation/openrsi-physics/#commons/p/PC-695) and [AIM 225](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/225-kuramoto-sivashinsky-energy-density.md).

## 2. The maximizing scale

At a smoothing scale $s>0$ write $P_s=e^{s\partial_{xx}}$, $U=P_s u$, $w=U_x$, and define

$$
 R=P_s F(u)-F(U),\qquad \tau=P_s(u^2)-U^2,\qquad
 J(s)=\langle |w|^3\rangle_T .
$$

Until Section 7 take smooth data and solutions. At every point $R\ge m\tau/2$ by convexity. Fix a finite time interval. Unless $u$ is spatially constant throughout, $sJ(s)$ has a positive maximum at an interior $s_*>0$. Indeed it tends to zero at zero, and also at infinity by exponential decay of the nonconstant modes on this fixed circle. The location need not be uniform in the period or time interval.

**Scale estimate.** At any such maximizer,

$$
 \langle R|w|\rangle_T \ge m\,\frac{67}{54}\,s_* J(s_*).
 \tag{5}
$$

To prove this, let $Z$ have the standard normal law and use the periodic extension in the expectation of $u(x+\sqrt{2s}\,Z)$. Subtract $U$ and project onto $Z,Z^2-1,Z^3-3Z$, whose squared norms are $1,2,6$. By Gaussian integration by parts, the respective inner products are $(2s)^{j/2}\partial_x^j U$ for $j=1,2,3$. Bessel's inequality gives

$$
 \tau\ge 2s\left(w^2+s w_x^2+\tfrac23 s^2 w_{xx}^2\right).
 \tag{6}
$$

Here the projection is in the Gaussian displacement before reduction modulo the period. It is valid even for $s\gg\ell^2$.

Put $J_1=\langle |w|w_x^2\rangle_T$ and $J_2=\langle |w|w_{xx}^2\rangle_T$. Since $w_s=w_{xx}$, integration by parts gives $J'=-6J_1$. At the maximum $sJ_1=J/6$. Also

$$
 2J_1=-\langle |w|w\,w_{xx}\rangle_T\le\sqrt{J J_2}.
$$

Thus $s^2J_2\ge J/9$ there. Multiplication of (6) by $m|w|/2$ gives (5), with $1+1/6+2/27=67/54$. The third projection matters in this estimate. No universal gain of this form is being asserted at an arbitrary scale.

## 3. Heat-scale inequality

At fixed physical time write $Q=[u^2]$, $X=[u_x^2]$, $D=[u_{xx}^2]$, $X_s=[w^2]$, $D_s=[w_x^2]$. Define

$$
 H_S=\frac12\int_0^S [w|w|]\,ds,\qquad |H_S|\le Q/4 .
$$

The last bound follows from $\partial_s[U^2]=-2X_s$. For any fixed $S>0$ we claim

$$
 \frac{dH_S}{dt}+\tfrac12[R(S)|w(S)|]\le
 \tfrac32 D+\tfrac12 X+\tfrac12(D_S-X_S)
 \tag{7}
$$

for (2). For a general right-hand side $-p_x-q_{xx}$ the corresponding bound on the right is

$$
 \tfrac12\sqrt X\,\|p\|_2+2\sqrt D\,\|q\|_2 .
 \tag{8}
$$

Here are the details, including the sign of the flux term. Regularize the integrand by $\Phi(0)=0$, $\phi(z)=\Phi'(z)=\sqrt{z^2+\varepsilon^2}-\varepsilon$. Then $\phi\ge0$, $|\phi'|\le1$, $\phi''\ge0$, and $|\Phi(z)|\le z^2/2$. The flux contribution to $\partial_t[\Phi(w)]$ is

$$
 -[F''(U)(w^2\phi(w)-w\Phi(w))]-[\phi(w)R_{xx}].
$$

Indeed $w_t$ contains $-\partial_{xx}(F(U)+R)$. Use $R_s=R_{xx}+F''(U)w^2$ and $w_s=w_{xx}$ to obtain

$$
 \partial_s[R\phi(w)]
 =2[\phi(w)R_{xx}]+[F''(U)w^2\phi(w)]-[R\phi''(w) w_x^2].
$$

Thus the contribution equals

$$
 -\tfrac12\partial_s[R\phi(w)]
 -\tfrac12[F''(U)w(w\phi(w)-2\Phi(w))]
 -\tfrac12[R\phi''(w)w_x^2].
$$

The last two terms are nonpositive. In fact $z\phi(z)-2\Phi(z)$ vanishes at zero and has derivative $\varepsilon-\varepsilon^2/\sqrt{z^2+\varepsilon^2}\ge0$. Integrating in $s$ leaves the upper endpoint with a minus sign since $R(0)=0$. This extends the quadratic-flux calculation of IKX to (2).

For (7) the linear part of $w_t$ is $-w_s-w_{ss}$. The $-w_s$ term is bounded above after spatial integration by $D_s$ since $w_s=w_{xx}$. Integrating the $-w_{ss}$ term once in $s$ gives two boundary terms bounded in total by $D+D_S$, by spatial integration by parts, and a bulk term bounded by $\int_0^S[w_{xx}^2]\,ds$. The resulting upper bounds are $\int_0^S D_s\,ds=(X-X_S)/2$ and $\int_0^S[w_{xx}^2]\,ds=(D-D_S)/2$. Their sum with the endpoint cost gives (7).

For (8) the two terms in $w_t$ are $-\partial_{xx}P_sp$ and $-\partial_s\partial_xP_s q$. Integrate the first once in $x$ and use Cauchy–Schwarz in space and scale. Its cost is at most

$$
 \left(\int_0^S D_s\,ds\int_0^S[(\partial_xP_s p)^2]\,ds\right)^{1/2}
 \le \tfrac12\sqrt X\,\|p\|_2.
$$

Integrate the second once in $s$ and integrate the endpoints by parts in space. Its cost is at most

$$
 \sqrt{D}\|q\|_2+\sqrt{D_S}\|P_S q\|_2
 +\tfrac12\sqrt{(D-D_S)(\|q\|_2^2-\|P_S q\|_2^2)}.
$$

The last two summands together are at most $\sqrt D\|q\|_2$ by two-dimensional Cauchy–Schwarz. This proves (8). All these estimates are uniform in $\varepsilon$. Integrate first over physical time and let $\varepsilon\downarrow0$ by dominated convergence. In particular no distributional derivative of the sign function was discarded at a zero of $w$.

## 4. A finite time inequality and the limit

Write $\overline X,\overline D$ for the time averages of $X,D$ on $[0,T]$. Put $r=Q(0)/T$. For (2) we have $Q'/2=X-D$ by periodic integration, so $\overline D\le \overline X+r/2$. At a spatial frequency $k=2\pi j/\ell$, $j\in\mathbb Z$,

$$
 (k^2-1)e^{-2S k^2}\le (k^2-1)e^{-2S}.
$$

Multiply by $k^2|\widehat u_k|^2$ and sum to obtain $D_S-X_S\le e^{-2S}(D-X)$. Consequently (7) gives

$$
 \frac d{dt}\left(H_S+\frac{3+e^{-2S}}4 Q\right)
       +\tfrac12[R(S)|w(S)|]\le 2X.
$$

The modified energy lies between $Q/2$ and $5Q/4$. Integrate for each fixed $S$ and **then** select $S=s_*$ from Section 2 using the whole time interval. By (5),

$$
 \frac{67m}{108}\sup_{s>0}sJ(s)\le 2\overline X+\frac54 r.
 \tag{9}
$$

For the lower bound use a possibly different, fixed scale $s=1/3$. By the tangent inequality $e^{-2s k^2}\ge e^{-2s}(1-2s(k^2-1))$ and Parseval,

$$
 \langle w^2\rangle_T\ge e^{-2/3}\left(\overline X-\tfrac23(\overline D-\overline X)\right)
 \ge e^{-2/3}(\overline X-r/3).
$$

The time-space measure is normalized, so $J\ge\langle w^2\rangle_T^{3/2}$. With $z_+=\max(z,0)$ we get

$$
 \frac{67m}{324e}(\overline X-r/3)_+^{3/2}\le 2\overline X+\frac54r.
 \tag{10}
$$

This also holds when the spatial derivative vanishes identically. Since $r\to0$ for each fixed solution, (10) first forces $\overline X$ to be bounded for large $T$ by superlinear growth. Along a sequence realizing its limsup, the limiting value $x$ satisfies $67m x^{3/2}\le648e x$. Either $x=0$ or $\sqrt{x}\le648e/(67m)$. The inequality on $\overline D$ gives (1) without identifying separate limsups or interchanging a limit with a supremum.

## 5. Measurable coefficients

First do the calculation for smooth solutions. The energy relation becomes

$$
 Q'/2=[a u_x^2]-[b u_{xx}^2]\le A X-b_0 D .
$$

The bound (8) with $p=a u_x$, $q=b u_{xx}$ is at most $A X/2+2B D$. Add $(B/b_0)Q'$ to the estimate on $H_S'$ to cancel the latter term. Thus $H_S+(B/b_0)Q$ is nonnegative and

$$
 \frac{67m}{108}\sup_{s>0}sJ(s)
 \le A(\tfrac12+2B/b_0)\overline X+(B/b_0+\tfrac14)r,\qquad
 \overline D\le \frac A{b_0}\overline X+\frac r{2b_0}.
 \tag{11}
$$

For $A=0$ the energy bound suffices. Otherwise take $s=b_0/(3A)$ and use the tangent at $k^2=A/b_0$. This gives
$\langle w^2\rangle_T\ge e^{-2/3}(\overline X-r/(3A))$. Hence the left side in (11) is at least

$$
 \frac{67m b_0}{324 e A}(\overline X-r/(3A))_+^{3/2}.
$$

The same limiting argument gives
$\limsup\sqrt{\overline X}\le 162e(1+4B/b_0)A^2/(67m b_0)$. This proves (4).

## 6. What the quantitative changes buy

For comparison, IKX (4.1) with $m=1$ bounds the time derivative of $H_S$ plus $S[|w(S)|^3]/2$ by $X+2D$. Adding $Q'$ gives an upper cost $3X$ with a nonnegative modified energy. The same tangent at $S=1/3$ then gives $\limsup \overline D\le(18e)^2$. This is a baseline computed here from their inequality. It is **not** a numerical record quoted from their paper.

* Keeping the two heat endpoints in (7) reduces $3X$ to $2X$ after adding the energy derivative with its new coefficient. Keeping only the first Gaussian mode would now give $(12e)^2$.
* Retaining the second and third projections at the maximizing scale gives the additional factor $(54/67)^2$ on the bound. The result is (1).

These comparisons concern proved upper estimates. No sharpness of (1) or claim of global numerical priority is intended.

## 7. Passage to the stated solution class

Work initially on a closed interval strictly inside the time domain. Convolve the distributional equation in space and time with a smooth nonnegative approximate identity of small compact support. Use a subscript $j$ for this convolution, distinct from the heat convolution above. Then $u_j\to u$ in $C_tL^2_x$ and $L^2_t H^2_x$ there. Write the equation for $u_j$ with the flux $F(u_j)$ and with right-hand side $-\partial_x p^{(j)}-\partial_{xx} q^{(j)}$, where

$$
 p^{(j)}=(a u_x)_j+(F(u))_j-F(u_j),\qquad
 q^{(j)}=(b u_{xx})_j.
$$

These converge strongly in space-time $L^2$ to $a u_x$ and $b u_{xx}$. For the nonlinear assertion let $G(z)=F(z)-F(0)-F'(0)z$. Then $0\le G(u_j)\le(G(u))_j$ by Jensen. The upper bound converges in $L^2$, so its squares are uniformly integrable. Convergence almost everywhere and uniform integrability give $G(u_j)\to G(u)$ in $L^2$.

The integrated energy identity for the smooth approximations has right-hand side $[p^{(j)} (u_j)_x]-[q^{(j)} (u_j)_{xx}]$ for the half energy derivative. It therefore passes to the limit. For (3) use (8) with these two inputs, pass to the limit for each fixed endpoint scale and use the coefficient bounds on the limiting inputs. For (2) keep (7) on the principal part and apply (8) only to the extra flux defect, which vanishes in $L^2$. At a fixed positive scale the convolved fields and spatial derivatives converge uniformly by $C_t L^2_x$ convergence, and $P_S F(u_j)$ converges in space-time $L^2$. The endpoints of $H_S$ converge by the heat identity $\int_0^S[(\partial_xP_s g)^2]ds\le [g^2]/2$ and Cauchy–Schwarz applied to the difference. These arguments also permit taking the left time endpoint down to zero by continuity and integrability.

Finally $sJ(s)$ tends to zero at both ends for this solution class as well. On a fixed interval for $0<s\le1$ the periodic heat kernel gives
$\|w(s)\|_\infty\le C_\ell s^{-3/4}\sup_t\|u(t)\|_2$ by Cauchy–Schwarz, since $\sum_k k^2 e^{-2sk^2}=O_\ell(s^{-3/2})$. Also $\langle w^2\rangle_T\le \overline X$. For large $s$ the same sum decays exponentially. The differentiation at $s_*>0$ uses only smoothed fields. All length-dependent constants here serve only to ensure attainment, and none enters (9)–(11).

## 8. Scope

The bound concerns second derivatives averaged over both space and time. There is no oddness, statistical stationarity, wave ansatz, numerical truncation, or assumed uniform bound on $Q$. The order is to fix a period and initial data, take the time limsup, and use the same number for every period and datum. The separate [single-window argument](window.md) verifies existence of a uniform bound for the original smooth equation without using the heat-scale calculation.
