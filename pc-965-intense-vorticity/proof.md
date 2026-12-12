# Coherence of intense vorticity with a logarithmic loss at one third

Denis Titov (DTitovAI), Independent researcher · 13 December 2026 · With OpenAI Codex

Proposed mathematical solution to the existence question in [PC-965](https://openrsi.foundation/openrsi-physics/#commons/p/PC-965). Review requested. This manuscript extends [my PC-737 argument, issue 663](https://github.com/DTitovAI/physics-commons-research/blob/ec9a1dc5383725c683a669489731dbd07436cfbd/pc-737-coherent-flux/proof.md), which already implies the existence assertion under global one-third coherence. The additional result below allows arbitrary directions wherever the vorticity is weak and a logarithmic loss on the intense set. The earlier argument is reproduced where needed so this proof can be checked independently.

## Theorem

Let $u$ be an unforced Leray–Hopf solution on $\mathbb R^3\times[0,T]$ with viscosity one and divergence-free $H^1$ initial data. Write $w=\operatorname{curl}u$, $f=|w|$. Suppose there are finite constants $W\ge1$, $K\ge0$ and $0<r_0\le1$ such that for a.e. $(x,y,t)$ with $f(x,t),f(y,t)>W$ and $0<r=|x-y|<r_0$,

$$
 |w(x,t)\times w(y,t)|\le K f(x,t)f(y,t)\,\mu(r),\qquad
 \mu(r)=\big[r\log(e/r)\big]^{1/3}. \tag{1}
$$

Then $w\in L^\infty_t L^2_x\cap L^2_t H^1_x$ and $u$ is smooth at positive times up through $T$. In particular the card admits the fixed exponent **$\beta=1/3$**, since $r^{1/3}\le\mu(r)$ on $(0,1]$. The statement does not determine the smallest possible exponent or give unconditional smoothness.

The half-power criterion and the question below one half are discussed by [Beirão da Veiga and Berselli (2002)](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-79.pdf) and [Beirão da Veiga (2016)](https://arxiv.org/abs/1604.08083), [2019](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-127.pdf). We use the classical angular cancellation in the strain. Our additional ingredients are an entropy bound for the divergence created by choosing signs, a moving-disc inequality with that error, and a logarithmic enstrophy comparison.

Throughout, constants may depend on $W,K,r_0$ and absolute conventions. Logarithms are natural. Put $\Lambda(r)=\log(e/r)$ for $0<r\le1$.

## 1. A time-integrable allowance for sign changes

Work on the maximal strong interval up to $T$. Local $H^1$ theory, its continuation criterion and weak–strong uniqueness are recalled in Section 5. At almost every positive time (1) holds at all pairs in its open domain by smoothness and Fubini. Set
$$
 M=\|w\|_2,\quad Z=\|\nabla w\|_2,\quad
 Z_0=\|\mathbf1_{\{f\le2W\}}\nabla w\|_2,\quad A=1+M+Z_0 .
$$
Energy gives $\int_0^t M^2\le\|u_0\|_2^2/2$. To estimate $Z_0$ use
$\psi(v)=\sqrt{W^2+|v|^2}-W$. Its gradient has norm at most one. Its smallest Hessian eigenvalue is $W^2(W^2+|v|^2)^{-3/2}$, at least $1/(5^{3/2}W)$ on $|v|\le2W$. The vorticity equation gives
$$
 \frac{d}{dt}\int\psi(w)+\frac{Z_0^2}{5^{3/2}W}
 \le \int f|\nabla u|\le M^2 . \tag{2}
$$
Indeed the transport term integrates to zero and the chain rule for diffusion gives the Hessian quadratic form. One may first integrate with spatial cutoffs on compact positive-time intervals. There $\psi(w)\le f^2/(2W)$ is integrable, the velocity is bounded and derivatives of the cutoffs tend uniformly to zero. Passing to initial time uses $H^1$ continuity and $|\psi(v)-\psi(v')|\le (|v|+|v'|)|v-v'|/W$. Thus
$$
 \int_0^t Z_0^2\le 5^{3/2} W\left(M(0)^2/(2W)+\|u_0\|_2^2/2\right),\qquad
 \int_0^t A^2\le C(T,W,u_0).
$$
The bounds stay finite as $t$ approaches a putative first breakdown. No estimate of $\int Z^2$ has been assumed.

## 2. Local mass despite the absence of an axis at weak points

At a smooth time as above we claim that for every center $x$ and $0<\rho\le1$,
$$
 \int_{B_\rho(x)} f\le C A\,\rho^{5/3}\Lambda(\rho)^{1/6}. \tag{3}
$$
Choose $0<2d<r_0$ so that $K\mu(2d)\le1/4$. In $B_d(x)$ with no point of $f>W$, the claim at small scales is immediate. Otherwise take the vertical direction $e$ along any one value of $w$ with $f>W$ there. Use transverse coordinates $y\in\mathbb R^2$ and height $z$ relative to $x$, and write $q=w\cdot e$. At every high point $f>W$ we have $|q|\ge f/2$. There the sign-independent slope $b=w_\perp/q$ satisfies
$$
 |b(a)-b(a')|\le\frac{|w(a)\times w(a')|}{|q(a)q(a')|}\le 4K\mu(|a-a'|).
$$
Indeed the two numerator components are components of the cross product. Set $\mu(0)=0$ and extend constantly past 1. This increasing concave modulus is subadditive, since $r\log(e/r)$ is concave and increasing up to 1. Extend each component of $b$ by the infimum over high points $a$ of $b_i(a)+4K\mu(|\cdot-a|)$, clipped to $[-2,2]$. Then $|b|\le3$ and its vector modulus is bounded by $H\mu$ with $H=6K$.

Define on the chart
$$
 \phi(q)=\max(-1,\min(1,q/W)),\quad F=\phi(q)w,\quad
 g=F_z=\phi(q)q,\quad E=F_\perp-gb,\quad d_0=\operatorname{div}F .
$$
Here the subscript $z$ on a vector denotes its vertical component. $F,g$ are locally Lipschitz, $g\ge0$, $g\le f$ and $f\le 2g+2W$. Also $E=0$ on the high set and $|E|\le 4W$ everywhere. Using $\operatorname{div}w=0$,
$$
 |d_0|=|\phi'(q) w\cdot\nabla q|\le2\,\mathbf1_{\{f\le2W\}}|\nabla w|
 \quad\text{a.e.} \tag{4}
$$
Indeed $|q|\le W$ implies $f\le2W$ on the chart. The Lipschitz chain rule applies also at the two levels where the scalar derivative is undefined, since $\nabla q$ vanishes a.e. on each such level. This accounts for all orientation changes, including across open regions of weak vorticity.

Take $L=c\rho^{2/3}\Lambda(\rho)^{-1/3}$ with $c=1/[8(1+H)]$. Fix $\rho_0>0$ small enough that $3\rho+4L<d$ and $2\rho<1$ whenever $0<\rho\le\rho_0$. For each starting height $s\in[-\rho,\rho]$, take any Peano solution $X'=b(X,z)$ with $X(s)=0$ up to $s+L$. Its speed is at most three. Put
$$
 R(z)=\rho+\rho(z-s)/L,\quad D(z)=B^{(2)}_{R(z)}(X(z)),\quad J(z)=\int_{D(z)}g(y,z)\,dy.
$$
The entire tube is inside the chart. Differentiating on the moving disc and applying the planar divergence theorem to $F_\perp$ gives for a.e. $z$,
$$
 J'(z)=\int_{D(z)}d_0+
 \int_{\partial D(z)}\left[g\{R'+(X'-b)\cdot n\}-E\cdot n\right]
 \ge -\int_{D(z)} |d_0|-C W\rho .
$$
In this formula $n$ is the outer unit normal. The boundary speed satisfies $\rho/L\ge H\mu(2\rho)$. The identity uses the locally Lipschitz fields $g,F_\perp$ prior to substituting $F_\perp=gb+E$. No derivative of the extended slope is taken. Absolute continuity of $J$ follows by changing variables from the unit disc.

Integrate from $s$ to a later height, then average that height over $[s,s+L]$. The tube has volume at most $4\pi\rho^2L$. Cauchy–Schwarz and (4) give
$$
 J(s)\le C\left(\rho L^{-1/2}M+\rho L^{1/2} Z_0+W\rho L\right).
$$
Bound $f\le2g+2W$ on the initial disc and integrate the resulting deterministic bound over $s$. No joint choice of the Peano curves in $s$ is needed. We obtain the more precise estimate
$$
 \int_{B_\rho(x)} f
 \le C\left[\rho^{5/3}\Lambda(\rho)^{1/6} M+
 \rho^{7/3}\Lambda(\rho)^{-1/6}Z_0+
 W(\rho^{8/3}\Lambda(\rho)^{-1/3}+\rho^3)\right]. \tag{5}
$$
For $\rho_0<\rho\le1$ the bound follows by increasing the constant and applying Cauchy–Schwarz. This proves (3).

## 3. From local mass to the cubic moment

If $M=0$ the estimates below are trivial. Otherwise set
$$
 b_*=\max(1,Z/M),\quad \ell=1/b_*,\quad L_*=\log(e b_*).
$$
Use a smooth probability mollifier supported in the unit ball and denote its convolution at radius $r$ by $f_r$. For $0<r\le\ell$, (3) and $|\nabla f|\le|\nabla w|$ give
$$
 \|f_r\|_\infty\le C A r^{-4/3}\Lambda(r)^{1/6}
 \le (B/2)(\ell/r)^{3/2},\qquad
 \|f-f_r\|_2\le C rZ,\qquad B=C_1 A\ell^{-4/3}L_*^{1/6}.
$$
Here $\Lambda(r)/\Lambda(\ell)\le1+\log(\ell/r)\le\ell/r$, and $C_1$ is sufficiently large. At height $h\ge B$ take $r=\ell(B/h)^{2/3}$. Chebyshev gives
$$
 |\{f>h\}|\le C Z^2\ell^2 B^{4/3} h^{-10/3}.
$$
Below $B$ use $M^2/h^2$. Integrating the bounds against $3h^2\,dh$ and using $\ell Z\le M$ yields
$$
 \int f^3\le C M^2 B. \tag{6}
$$

## 4. Strain and the logarithm

Write $S(w)$ for the strain via Biot–Savart. Split the stretching integral first at $f(x)=W$. On $f(x)\le W$ its absolute contribution is at most $WM^2$. For $f(x)>W$, split the source into $w_{\rm lo}=w\mathbf1_{\{f\le W\}}$ and $w_{\rm hi}=w-w_{\rm lo}$. The strain operator is a matrix of order-zero singular integrals acting also on non-solenoidal inputs. Its $L^3$ boundedness and Sobolev interpolation give
$$
 \int f^2 |S(w_{\rm lo})|
 \le C\|f\|_3^2\|w_{\rm lo}\|_3
 \le C W^{1/3} M^{5/3}Z. \tag{7}
$$
The remaining term has both ends high. Differentiating the Biot–Savart kernel gives after contraction a constant times
$$
 \frac{(w(x)\cdot(x-y))\,[w(x)\cdot(w(y)\times(x-y))]}{|x-y|^5}.
$$
The antisymmetric and contact terms vanish in this contraction. Truncate first about $x$ and use (1). For $r_0\le r\le1$ enlarge the constant using $\mu(r_0)>0$. For $r>1$ the kernel $Cr^{-3}$ is square-integrable and costs at most $CM^3$ after integrating in $x$. Inside radius 1 we must bound the integral against $f(x)^2 f(y)$ of
$r^{-8/3}\Lambda(r)^{1/3}$.

For $r<\ell$, the kernel has integral at most $C\ell^{1/3}L_*^{1/3}$ by scaling and integrability of $s^{-2/3}(1+|\log s|)^{1/3}$ on $(0,1)$. Apply Hölder to $f(x)^2f(x-z)$ and (6). For $\ell\le r\le1$, use dyadic shells $R\le r<\min(2R,1)$ starting at $\ell$. By (3) their inner integrals are bounded by $C A R^{-1}\Lambda(R)^{1/2}$. Summing, both parts together cost at most
$$
 C A M^2 b_* L_*^{1/2}. \tag{8}
$$
This also justifies the angular majorization. The estimates above apply to an a.e. singular-integral representative. In particular no smooth boundary of the high set is required.

Set $Y=M^2$. In $\frac12Y'+Z^2=\int w\cdot S(w)w$, one can always use the ordinary bound $C_0 M^{3/2}Z^{3/2}$ by Hölder, interpolation in $L^4$ and $\|\nabla u\|_2=M$. If $Z/M\ge 4 C_0^2 M^2$ this costs at most $Z^2/2$. Otherwise $L_*\le C\log(e+Y)$. In this second regime use (7), (8), $b_*\le1+Z/M$ and Young's inequality. The low-source square $C W^{2/3}M^{10/3}$ is controlled by $C A^2Y$, since $A\ge1+M$. In both regimes we get
$$
 Y'+Z^2\le C A^2 Y\log(e+Y). \tag{9}
$$
At $M=0$ the inequality follows directly from the energy identity for vorticity. Dividing by $(e+Y)\log(e+Y)$ and integrating gives
$$
 \log\log(e+Y(t))\le\log\log(e+Y(0))+C\int_0^t A^2 .
$$
Thus $Y$ stays bounded up to the endpoint and (9) also bounds $\int Z^2$. The square root of the logarithm in (8) uses both the one-sixth power in (3) and the one-third power in the angle estimate.

## 5. Continuation and scope

Use [local strong theory in $H^1$](https://arxiv.org/abs/1108.1165) (Tao, Theorem 5.4). The ordinary estimate preceding (9) yields a lifespan bounded below on bounded $H^1$ balls. On each compact strong interval, the difference $v$ from a Leray–Hopf solution satisfies the usual energy comparison using
$|\int(v\cdot\nabla)v\cdot u|\le \|\nabla v\|_2^2/2+C\|u\|_6^4\|v\|_2^2$
with $u$ the strong solution. This gives equality of the two paths there. Consequently (1) transfers to the strong path at a.e. time prior to any first singularity. We used no directional hypothesis for approximations. Positive-time smoothing justifies all spatial calculations. Start integrations at positive times and pass to zero by $H^1$ continuity. Energy and (9) now keep the $H^1$ norm bounded, so strong continuation excludes a breakdown at or before $T$. The weakly continuous representative agrees at $T$ as well.

All estimates are conditional on (1) in space and time. Their constants deteriorate with decreasing viscosity if rescaled to more general equations. This is a proposed answer to the scoped directional question, without an official Lean verification or an assertion of priority over all literature.
