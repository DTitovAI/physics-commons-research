# One rejection band near equal temperatures, uniformly in the budget and the slope

## Statement and earlier work

In [PC-91097](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91097), let $H=(e^x-1)^{-1}$, $C=(e^{x/r}-1)^{-1}$, $w=x^3(H-C)$ and $W=\int_0^\infty w$. A rejected fraction $0\le u\le1$ is $L$-Lipschitz, with $\int wu=m$. For $n=H-u(H-C)$ and $s(n)=(1+n)\log(1+n)-n\log n$, the objective to maximize is
$$
 \int_0^\infty x^2[x(n-C)-r(s(n)-s(C))]\,dx .
$$

**Theorem (partial result).** There is an absolute $r_0<1$ such that for every $r_0<r<1$, every $L>0$ and every $0<m<W$, some global maximizer is
$$
 u(x)=\max(0,\min(1,L(x-a),L(b-x)))
$$
with finite $a<b$, $b>0$. The same $r_0$ works even as $L$ and either budget fraction tend to zero together. This is an existence theorem. It gives neither uniqueness nor an effective $r_0$.

* [Zhang and Cui, #9637, §§3–4](https://github.com/DelicateNorman/radiation-notch/blob/8c33c7f6435605d3bba40c60f12e91ac29284ecb/proof.md) introduced the marginal formulation and studied low budgets at fixed parameters.
* We use [Soga, #10224, fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/cb6e2b11896b10a073df848e0f94e2d490231ee0/OpenRSI-Physics/physics-commons-pc91097/solution.md), specifically the finite-ramp reduction and variations in Part I, the localization in Part III §1 and the uniform large-$L$ theorem in Part IV. Soga also treats high rejection at fixed parameters and analyzes $r\to1$ in the large-slope argument.
* [Ma, #12434](https://github.com/yuema137/physics-commons-tasks/blob/2f4108232f65374d3795e7cbff4e99b920315d4a/results/pc-091097-low-slope-band/PC-91097.md) proves low-slope uniqueness when $r\le R<1$, $t=m/W\le1-\eta$ and $L\le c(R,\eta)t$.

Here the challenge is uniformity as $r\uparrow1$, especially when the tilt of the marginal with frequency competes with an arbitrarily small $L$. We compare the first two ramps at their common price, retaining a positive term from their moving intersection. A truncated hazard estimate then gives a strict algebraic margin.

## 1. Normalization and input from the ramp reduction

Use $\beta=1/r-1$, $\omega=w/\beta$ and
$$
 p(x,t)=\frac{\ell(H-t(H-C))/x-1}{\beta},\qquad
 \ell(n)=\log(1+1/n).
$$
Up to constants at fixed budget and a positive multiplier the objective is $\int \omega(x)\int_0^{u(x)}p(x,t)\,dt\,dx$. Indeed the original derivative with respect to $u$ is $w(1-r)(p-1)$. The marginal increases from zero to one in $t$ and decreases in $x$ at interior heights. The weight is strictly log concave, $x(\log\omega)'$ is decreasing, and $(\log\omega)'>-1$. These properties follow from Part I §§1,6 and Part III §1 of Soga.

Suppose the theorem fails. Take a sequence of failures with $\beta\downarrow0$. By Soga Part IV we may suppose $L$ is bounded above. By the reduction in Part I §§3–4, for each failure there is a maximizing profile with three genuine successive ramps:

1. $D=[s,z]$, an initial descent of slope $-L$ ending at height $v$. Its zero intercept is $c=z+v/L$, and $s=\max(0,c-1/L)$. A plateau at height one precedes it if $s>0$.
2. $A=[y,e]$, an ascent of slope $L$ from $v$ to $h>v$, with $y\ge z$ and $y=z$ if $v>0$.
3. $B=[j,j+h/L]$, a descent from $h$ to zero, with $j\ge e$ and $j=e$ if $h<1$.

All other pieces are at the caps. Profiles in that reduction with fewer genuine ramps are already single bands, including a clipped descent starting at the origin. By Part III §1,
$$
 s<4,\qquad e>1.
$$
Write $M_I=\int_I\omega$, $E_I$ for normalized expectation with weight $\omega$ on $I$, and $X$ for the spatial coordinate. Independent shifts of the three lines give the common mean
$$
 \lambda=E_D p(X,u(X))=E_A p(X,u(X))=E_B p(X,u(X)).
$$
Set $k=M_D/M_A$, $G=\omega(z)(\lambda-p(z,v))>0$, and
$$
 J_D=M_D E_D p_t-
 \frac{\omega(s)(p(s,u(s))-\lambda)+G}{L}.
$$
Here and below $E_I p_t$ is evaluated on the profile. A necessary condition is
$$
 J_D+\mathbf1_{v>0}\frac{G}{2L}(1-k)^2<0. \tag{1}
$$

To see this, raise the first line by $\epsilon$ and the ascending line by $-k\epsilon+o(\epsilon)$, fixing the last line. All intersections are recomputed and the profile clipped. The exact budget correction exists by the nonzero derivative $M_A$ and continuity of the window masses. Subtract $\lambda$ times the normalized budget from the objective. Each ramp contributes its interior second derivative and the corrections from the small endpoint triangles as in Soga Part I §§2–3,6. In units of $\epsilon^2/2$, treating each end as a separate cap gives $J_D$ and $k^2J_A$, where
$$
 J_A=M_A E_A p_t+
 \frac{\omega(y)(p(y,v)-\lambda)-\omega(e)(p(e,h)-\lambda)}{L}>0.
$$
The last sign is Part I (2), obtained by translating the ascending window at fixed endpoint heights. Its quantiles move at speeds strictly between zero and one, so their positions increase and their heights decrease. The upper-end loss at $e$ can only be smaller for a meeting with the last line. For a shared positive valley the actual loss is $G(1+k)^2/(2L)$ in place of $G(1+k^2)/L$. At a shared zero valley the separate-cap loss is still an upper bound. The left endpoint at zero has zero weight. This proves (1), including cap contacts. In particular, for $s=0$ and $v>0$ we have $k<1+\sqrt2$.

## 2. Uniform estimates and localization

Let $g(x)=1/(4\sinh^2(x/2))$. Then
$$
 \omega(x)=x^4\int_0^1g((1+a\beta)x)\,da\ \longrightarrow\
 W_0(x)=x^4g(x),\qquad 0<\omega\le W_0 .
$$
The notation $W_0$ denotes a density. For $0<\beta\le1/4$ the positive derivative $p_t$ lies between $1/R$ and $R$ where
$$
 R=g(x)/g((1+\beta)x)\le(1+\beta)^2 e^{\beta x}.
$$
Indeed $p_t=(H-C)/(\beta x n(n+1))$, a ratio of an average of $g$ to a value in the same range. The bound follows from $(1-e^{-(1+\beta)x})/(1-e^{-x})\le1+\beta$.

Define $d_\beta$ by
$$
 p(x,t)=t-\beta t(1-t)d_\beta(x,t),\qquad
 d_\beta(x,t)\ \longrightarrow\ f(x)=\tfrac{x}{2}\coth(x/2).
 \tag{2}
$$
Convergence holds with first derivatives on compact $x$ intervals including zero and all heights, with removable endpoint values. To verify it, the inverse occupation relation gives
$$
 \int_0^{p(x,t)} g((1+a\beta)x)\,da=t\int_0^1 g((1+a\beta)x)\,da .
$$
Multiply by $x^2$ to remove the pole at zero and differentiate implicitly at $\beta=0$. The derivative of $p$ is $t(1-t)xg'(x)/(2g(x))$. Smooth division follows from the two fixed endpoint values and $p(x,t)=t$ at $\beta=0$. For domination, $|p-t|\le (R-1)\min(t,1-t)$ by integration from either endpoint, so $|d_\beta|\le C_1(1+x)e^{\beta x}$ for an absolute constant. The function $f$ is strictly increasing and convex, since for $a=x/2$ its derivatives have the signs of $\sinh a\cosh a-a$ and $a\coth a-1$, respectively.

The window endpoint $z$ stays bounded. For any interval $[y,e]$ the mean distance from the left endpoint is bounded by a common constant: truncation decreases this mean, and the shifted infinite-tail density relative to the density at zero shift is decreasing by log concavity. The full normalized first moments are bounded by dominated convergence. Now if $z\to\infty$, the $D$ windows include $[4,5]$ eventually. There $p_t$ is bounded below uniformly, giving
$$
 \lambda-E_D p(X,v)\ge c_1 L(z-5).
$$
On the ascent use independent $X_D,X_A$ with the indicated window laws. Since $X_D\le X_A$,
$$
 \lambda\le E_D p(X,v)+L\, E_A(X-y)\, E_D R(X)
 \le E_D p(X,v)+C_2 L .
$$
Here $M_D$ is bounded below and $R W_0$ has a common integrable envelope. This contradiction proves the bound, even if a zero plateau separates the ramps.

## 3. An initial full plateau

Pass to subsequences as needed. Suppose $s>0$. Then $z-s=(1-v)/L$. This length cannot tend to zero. Otherwise $v\to1$ since $L$ is bounded. On $B$ put $T=X-j$. By the spatial monotonicity of $p$,
$$
 p(z,v)\le\lambda=E_B p(X,h-LT)\le E_B p(z,h-LT).
$$
The compact derivative bounds $c_2\le p_t(z,t)\le C_3$ imply
$c_2 L E_B T\le C_3(h-v)\le C_3 L(z-s)$ by comparison to $p(z,h)$. But $B$ has length $h/L$ bounded below in this case, and its distance law dominates the exponential density $e^{-T}$ truncated to that length. Indeed the density ratio is increasing by $(\log\omega)'>-1$. Thus $E_B T$ stays positive uniformly.

Take limits of $s,z$ with $z-s$ bounded below. On $D$, $1-u(X)\le L(z-s)$, so (2) gives $p(X,u(X))=u(X)+o(L)$ uniformly and $p_t=1+o(1)$. Hence, denoting limiting endpoints by the same letters and using $W_0$ for the limiting weighted mean $\mu$ on $[s,z]$,
$$
 \lim J_D/M_D=
 1-\frac{W_0(s)(\mu-s)+W_0(z)(z-\mu)}{\int_s^z W_0}>0.
$$
The fraction is the derivative of the mean position when the interval translates. Subtracting one from that derivative gives the covariance of position with the strictly decreasing log derivative of $W_0$. The same calculation applies at $s=0$ by one-sided differentiation. This contradicts (1).

## 4. Initial descent without a full plateau

Let $s=0$. A zero valley is already excluded by Soga Part I §6. Thus $v>0$, $y=z$ and $k<1+\sqrt2$. Write
$$
 a_D=z-E_D X,\qquad b_A=E_A X-z,\qquad T_\beta=\beta v(1-v)/L .
$$
Once $z$ is bounded, the ascent cannot shrink to a point along a subsequence. If $z\to0$ use $e>1$. If $z$ has positive limit use $M_A\ge M_D/(1+\sqrt2)$. Take limits of $z,e$, allowing $e\to\infty$.

The equality of the two prices gives
$$
 b_A-a_D=T_\beta
 \big[E_A d_\beta(X,u(X))-E_D d_\beta(X,u(X))\big]+O(\beta). \tag{3}
$$
In fact the two linear heights are $v+L|X-z|$, and $|u(1-u)-v(1-v)|\le L|X-z|$. The error estimate after dividing by $L$ follows from (2), localization and the uniform lower bound for $M_A$. On a shrinking $D$ the integrands remain bounded. The bracket tends to $\bar f_A-\bar f_D>0$ by (2) and domination, where bars denote the limiting $W_0$ averages. If $z\to0$, use $\bar f_D=f(0)$. Consequently $T_\beta$ is bounded. This step needs no bound on $\beta/L$.

If $z\to0$, compact smooth convergence in (2) and $f'(0)=0$ give
$$
 \frac{\lambda-p(z,v)}L=a_D+o(z).
$$
Indeed varying the height contributes $(1+o(1))a_D$ and varying the position at fixed $v$ costs at most $T_\beta z\sup_{[0,z]}|\partial_x d_\beta(\cdot,v)|=o(z)$. Since $\omega(x)\sim x^2/(1+\beta)$ at zero uniformly, $a_D/z\to1/4$ and $z\omega(z)/M_D\to3$. Then $J_D/M_D\to1/4$, again impossible.

It remains to consider a positive limiting $z$. Use $a,b$ for the limits of $a_D,b_A$, now both positive, and $K$ for the limit of $k$. Write $M,N$ for the limiting $D,A$ masses. Equation (3) gives
$$
 T_\beta\to T=\frac{b-a}{\bar f_A-\bar f_D}\ge0,\qquad
 \frac{\lambda-p(z,v)}{L}\to a+T(f(z)-\bar f_D).
$$
By convexity, $f(z)-\bar f_D\le a f'(z)$ and $\bar f_A-f(z)\ge b f'(z)$. It follows that
$$
 a+T(f(z)-\bar f_D)\le \frac{2ab}{a+b}. \tag{4}
$$

Two elementary window bounds finish the proof:
$$
 \alpha=\frac{W_0(z)a}{M}\le\frac34,\qquad
 \frac{W_0(z)b}{N}\le1. \tag{5}
$$
For the first, if $\mu(z)$ is the lower-window mean then $\mu'(z)=\alpha$. The normalized mean $\mu(z)/z$ decreases because on $0<t<1$ the log derivative in $z$ of $W_0(zt)$ decreases in $t$. Indeed $x(\log W_0)'=4-2f(x)$. Thus $\alpha\le\mu(z)/z\le3/4$ by the limit at zero. For the second, the residual tail $S(x)=\int_x^e W_0$ has increasing hazard $W_0(x)/S(x)$ by log concavity: integrate the decreasing ratios $W_0(x+t)/W_0(x)$ up to $e-x$. Hence $S(z+t)/N\le \exp(-W_0(z)t/N)$, whose integral bounds $b$. This works for infinite $e$ as well.

Divide (1) by $M_D$. Its left side tends to
$$
 1-\frac{W_0(z)}{M}\big[a+T(f(z)-\bar f_D)\big]\left(1-\frac{(1-K)^2}{2}\right).
$$
If the last factor is nonpositive this is at least one. Otherwise use (4), (5) and $K=M/N$ to bound the expression below by
$$
 1-\frac{\alpha(1+2K-K^2)}{1+\alpha K}
 =\frac{1-\alpha(1+K-K^2)}{1+\alpha K}>0 ,
$$
since $1+K-K^2\le5/4$ and the numerator is at least $1/16$. This final contradiction proves the theorem.

## Scope and checks

The proof excludes a putative three-ramp maximizer near $r=1$ without restricting the budget, including moving corners, an unbounded right endpoint in the limit and a vanishing initial window. The numerical checks illustrate the estimates only. There is a definite obstacle to applying (4) directly at fixed contrast. For fixed $0<t<1$ and $\beta>0$, $p(x,t)\to0$ as $x\to\infty$, since $H-t(H-C)\sim(1-t)e^{-x}$. Thus $d_\beta(x,t)$ is strictly increasing in $x$ with finite limit $1/[\beta(1-t)]$, incompatible with convexity on the whole half-line. The limiting convexity argument does not directly extend to these exact tilts. Exclusion of a second peak in the entire remaining parameter range is open here.
