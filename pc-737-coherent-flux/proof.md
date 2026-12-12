# A flux-tube estimate at one-third coherence

Denis Titov (DTitovAI), Independent researcher · 13 December 2026 · With OpenAI Codex

Proposed proof for [PC-737](https://openrsi.foundation/openrsi-physics/#commons/p/PC-737). Mathematical review requested. Throughout, $C_*$ denotes a positive finite constant which can change from line to line and depends only on the coherence constant and absolute conventions.

## Statement

Let $u$ be a Leray–Hopf solution on $\mathbb R^3\times[0,T]$, unforced, of viscosity one, with divergence-free $H^1$ initial data. For a.e. space-space-time triple suppose that $w=\operatorname{curl}u$ satisfies

$$
 |w(x,t)\times w(y,t)|\le K |x-y|^{1/3}|w(x,t)|\,|w(y,t)|. \tag{1}
$$

Then $w\in L^\infty_t L^2_x\cap L^2_t H^1_x$. Thus one may use **the fixed triple** $(\beta,s,r)=(1/3,\infty,2)$, with $2/s+3/r=3/2<5/2$. Even $s=4,r=2$ works on finite intervals. The solution is strong throughout the interval. The hypothesis concerns the direction throughout space and time. It is not deduced from the initial data.

This answers the mixed-norm question on p. 205 of [Beirão da Veiga (2019)](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-127.pdf) in the setting of the card. The classical angular cancellation used below also occurs in [Beirão da Veiga and Berselli (2002)](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-79.pdf). The additional step here uses the divergence constraint *before* estimating the size of the stretching integral. A separate [proof at exponent 2/5](straight.md) avoids the moving tube entirely and also suffices for the existence question.

## 1. Unsigned local mass from signed, divergence-free vorticity

Work first at a smooth time with $w\in H^1$, $\operatorname{div}w=0$ and (1). At such times a spatial a.e. inequality extends to every pair by continuity. Write

$$
 f=|w|,\qquad M=\|w\|_2,\qquad Z=\|\nabla w\|_2.
$$

We claim, for every ball and every $\rho>0$,

$$
 \int_{B_\rho(x)} f \le C_* M \rho^{5/3}. \tag{2}
$$

The elementary Cauchy bound has exponent $3/2$. The gain in (2) is at small radii.

**An oriented chart.** Pick $d\in(0,1]$ so that $K(2d)^{1/3}\le 1/4$. If $w$ vanishes on $B_d(x)$, (2) for $\rho<d$ is immediate. Otherwise take a unit vector $e$ along any one nonzero value there. Write points as $(y,z)$ in $e^\perp\times\mathbb R$ relative to $x$, with $z$ measured along $e$. On this ball $|w_z|\ge |w|/2$, where $w_z=w\cdot e$. Define

$$
 g=|w_z|,\quad F=\operatorname{sgn}(w_z)w,\quad b=w_\perp/w_z\quad (w_z\ne0).
$$

Set $F=0$ at zeros. The field $F$ is locally Lipschitz. On a compact subball this is immediate for two points with like signs. For opposite signs the connecting segment meets a zero of $w_z$, hence a zero of $w$. The Lipschitz bound follows by adding the two distances to that point. Thus $\operatorname{div}F=0$ distributionally. Indeed this holds classically away from the zero set, and derivatives of a locally Lipschitz function vanish a.e. on its zero level set (by differentiability and density points). This argument does not require that zeros form smooth surfaces.

The slope $b$ is insensitive to reversing $w$. At nonzero points $a,a'$ its difference has norm at most

$$
 \frac{|w(a)\times w(a')|}{|w_z(a)w_z(a')|}\le 4K |a-a'|^{1/3}.
$$

Extend the two scalar components from their nonzero domain by taking the infimum over $a$ of $b_i(a)+4K|\cdot-a|^{1/3}$, then clipping to $[-2,2]$. The triangle inequality for the metric $|x-y|^{1/3}$ shows that this preserves their values and Hölder bounds. In particular $|b|\le3$ and the vector Hölder constant is at most $H=6K$. Everywhere on the chart $F=(gb,g)$ and

$$
 \partial_z g+\operatorname{div}_y(gb)=0 . \tag{3}
$$

Only $F$ needs Lipschitz regularity in (3).

**A moving disc.** Set $c=1/[8(1+H)]$ and $L=c\rho^{2/3}$. Choose $\rho_0\in(0,d)$ small enough that $3\rho+4L<d$ for $0<\rho\le \rho_0$. Fix any starting height $s\in[-\rho,\rho]$. On $[s,s+L]$ take any solution of

$$
 X'(z)=b(X(z),z),\qquad X(s)=0,\qquad
 R(z)=\rho+\frac{\rho}{L}(z-s).
$$

Continuity and boundedness give existence by Peano's theorem. The tube stays in the chart since $|X|\le3L$, $R\le2\rho$ and $|z|\le\rho+L$. No uniqueness, nonintersection, or differentiability of a family of trajectories is used.

For $D(z)=B^{(2)}_{R(z)}(X(z))$, the flux $J(z)=\int_{D(z)}g(y,z)\,dy$ is absolutely continuous. By (3), translation, dilation and the planar divergence theorem, for a.e. $z$,

$$
 J'(z)=\int_{\partial D(z)} g\,\{R'(z)+(X'(z)-b(y,z))\cdot n\}\,d\sigma\ \ge 0.
$$

In fact $R'=\rho^{1/3}/c\ge H(2\rho)^{1/3}$, which dominates the relative speed. The formula follows also by differentiating on a fixed unit disc after the change of variables $y=X+R\eta$. Both $g$ and $gb$ are locally Lipschitz, even at zeros. Therefore

$$
 LJ(s)\le \int_s^{s+L}\int_{D(z)} g\le (4\pi\rho^2 L)^{1/2} M.
$$

Use $f\le 2g$ on the initial disc, then integrate the resulting bound over $|s|\le\rho$. This gives $C M\rho^2/\sqrt L=C_*M\rho^{5/3}$. One applies the bound separately at each $s$, so there is no measurable-selection issue. For $\rho\ge\rho_0$, Cauchy–Schwarz with $\rho^{3/2}\le \rho_0^{-1/6}\rho^{5/3}$ completes (2).

## 2. A cubic estimate

Assume $M,Z>0$ since either vanishing forces $w=0$. For any fixed nonnegative smooth mollifier of integral one supported on the unit ball, (2) and translation in $H^1$ give

$$
 \|f_\rho\|_\infty\le A M\rho^{-4/3},\qquad
 \|f-f_\rho\|_2\le C\rho Z,\qquad f_\rho=\varphi_\rho*f,
$$

where $A$ depends only on $K$ and the mollifier, and $|\nabla f|\le|\nabla w|$ a.e. For any $h>0$ take $\rho=(2AM/h)^{3/4}$. Chebyshev applied first to $f$ and then to the remainder gives

$$
 |\{f>h\}|\le \min\{M^2h^{-2}, C_* M^{3/2}Z^2 h^{-7/2}\}.
$$

Integrate $3h^2$ times this bound using the first term below $h_0=M(Z/M)^{4/3}$ and the second above. The two integrals are bounded by $3M^2h_0$ and $C_* M^{3/2}Z^2h_0^{-1/2}$. In particular

$$
 \|f\|_3^3\le C_* M^{5/3} Z^{4/3}. \tag{4}
$$

## 3. The stretching term

The Biot–Savart law differentiated and contracted with $w(x)$ on both indices gives

$$
 |w(x)\cdot(w(x)\cdot\nabla)u(x)|
 \le C K f(x)^2\int |x-y|^{-8/3} f(y)\,dy . \tag{5}
$$

Indeed the derivative of the numerator in the kernel $w(y)\times(x-y)/|x-y|^3$ contracts to zero, as does the antisymmetric contact term. The other numerator is, up to sign and a constant,
$(w(x)\cdot(x-y))\,w(x)\cdot(w(y)\times(x-y))$ over $|x-y|^5$. Apply (1). One can truncate away from $x$ first. The bound is locally integrable at smooth points and integrable at infinity by Cauchy–Schwarz.

Split the positive double integral at a free length $\ell$. Inside it, Hölder on $f(x)^2 f(x-z)$ and (4) give the bound
$C_*\ell^{1/3}M^{5/3}Z^{4/3}$.
Outside, the shell $2^j\ell\le |x-y|<2^{j+1}\ell$ contributes to the inner integral at most $C_* M(2^j\ell)^{-1}$ by (2). Summation and integration against $f(x)^2$ give $C_* M^3/\ell$. Taking $\ell=M/Z$ proves

$$
 \int |w\cdot(w\cdot\nabla)u|\ \le C_* M^2 Z. \tag{6}
$$

The use of (2) on **both** sides of the split matters at this exponent.

## 4. Passage to the stated weak solutions

Use [standard local strong theory](https://arxiv.org/pdf/1108.1165) (Theorem 5.4) in $H^1(\mathbb R^3)$, weak–strong uniqueness for Leray–Hopf solutions and continuation under a bounded $H^1$ norm. More explicitly, local existence time uniform on bounded $H^1$ balls comes from the ordinary pre-coherence estimate $|((u\cdot\nabla)u,\Delta u)|\le C\|\nabla u\|_2^{3/2}\|\Delta u\|_2^{3/2}$ by Sobolev and interpolation. The comparison with a Leray–Hopf path uses the difference $v$ and
$|\int(v\cdot\nabla)v\cdot u|\le \tfrac12\|\nabla v\|_2^2+C\|u\|_6^4\|v\|_2^2$
on compact strong intervals. The unforced strong path is smooth at positive times. Thus (1) transfers to that path for a.e. time before any first breakdown by Fubini. We have imposed no alignment hypothesis on a Galerkin approximation.

On that interval write $Y=M^2=\|\nabla u\|_2^2$. The vorticity energy identity, (6) and Young's inequality imply

$$
 Y'+ Z^2\le C_*Y^2,\qquad
 \int_0^t Y(s)\,ds\le \tfrac12\|u_0\|_2^2 .
$$

Gronwall with the **integrable coefficient** $C_*Y(t)$ gives
$Y(t)\le Y(0)\exp(C_*\|u_0\|_2^2/2)$.
For integration from zero one can first start at a positive time and then use $H^1$ continuity. Integration also gives a finite bound for $\int Z^2$. The $H^1$ continuation criterion now precludes breakdown at or before $T$. Weak–strong uniqueness finishes the claim.

For viscosity $\nu>0$ the same calculation gives $Y'+\nu Z^2\le C_*Y^2/\nu$ and the exponential factor becomes $\exp(C_*\|u_0\|_2^2/(2\nu^2))$. There is no viscosity-uniform estimate here. Neither unconditional Navier–Stokes regularity nor a sharp alignment threshold is asserted.
