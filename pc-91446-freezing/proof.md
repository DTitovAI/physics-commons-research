# A depth-independent stability bound for least-cost freezing

Denis Titov · PC-91446

## 1. Result and relation to earlier work

Use the stopping formulation of [PC-91446](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91446). There is a unique limiting RMS pulse $g_R$ for each $R>0$. More precisely, for **every** successful nonnegative $g\in L^2(0,1)$,
$$
 \|g-g_R\|_2^2\le 50\big(\|g\|_2^2-m(R)^2\big).                 \tag{1}
$$
The power $1/2$ in the bound for distance in terms of excess squared cost cannot be increased, even at a fixed depth. We do not optimize 50.

Zhang and Cui introduced the stopping profile reduction. Xie proved selection through $R=0.852$. Ma has already given an all-depth qualitative solution in submission 15519. This paper uses Ma's smooth variation and delayed comparison arguments. The change in the edge estimate below gives a **numerical margin uniform over all depths**, which yields a convexity property at an exponent strictly below two. A second step through the witnessing rule gives (1) without any shape assumption on $g$. We also obtain a range of other costs and differentiability of the optimal value. The earlier inputs and their role are specified below.

For horizon $T>0$, start $X_s=x+\sqrt2 B_s$, with $B$ standard Brownian motion, and let $H$ be the first time $X$ hits zero. Use nonnegative stopping times of the usual Brownian filtration. For a deterministic $g\ge0$ define
$$
 G(t)=\int_0^t g(w)\,dw,\qquad W_g(x,t)=\sup_{\tau\le H\wedge t}
 \mathbb E_x[\mathbf{1}_{\tau=H}G(t-\tau)-\tau],\qquad
 S_g(t)=\sup\{x>0:W_g(x,t)>0\},
$$
with empty supremum zero. Success means $W_g(R,T)>0$. Write $m_p=m_p(R,T)$ for the infimum of the unaveraged $L^p(0,T)$ norm over successes. Set $q=49/25$.

**Theorem.** For $q<p<\infty$ there is a unique limiting pulse $g_*$ of norm $m_p$ with the following bound for every successful $g\in L^p$:
$$
 \|g^{p/2}-g_*^{p/2}\|_2^2
 \le (c_q^{-1}+c_1^{-1})(\|g\|_p^p-m_p^p),
 \qquad c_h=\min(1,p/h-1).                                      \tag{2}
$$
The pulse is bounded and nonincreasing up to null sets, with $S_{g_*}(T)=R$. With $p'=p/(p-1)$ and $V=m_p^{-p'}$,
$$
  \partial_T V=V^p g_*(0+)^p,\qquad V\in C^{1,1/2}_{\rm loc}((0,\infty)^2)
        \quad\text{in }(R,T).                                    \tag{3}
$$

## 2. The front and the smooth inputs used for comparison

We record the reduction from Ma §1. The value is nondecreasing in time. For $0\le y<x$, shorten any positive-return rule from $x$ at the first hit of $y$. The expected continuation net of subsequent time cost is at most the product of $W_g(y,t)$ and the probability of hitting $y$ by the stopping time, by the strong Markov property. The stopped second moment bounds the time spent before this truncation from below by that probability times $(x-y)^2/2$. Hence $W_g(y,t)>(x-y)^2/2$. Also positivity at $x$ persists a little to the right. First shorten the horizon slightly, truncating the rule, which preserves positive return by continuity of $G$ and bounded convergence. From $x+\epsilon$ allow the removed time for the first hit of $x$ and then use that rule. The probability of hitting tends to one and the expected initial time spent tends to zero. Thus success is equivalent to $S_g(T)>R$. Since $W_g(0,t)=G(t)$ the edge is finite, and comparison between two edges gives
$$
 |S_g(t)-S_b(t)|\le \sqrt{2\|G-B_b\|_\infty},\qquad B_b(v)=\int_0^v b .
                                                                    \tag{4}
$$
Indeed the value difference is at most the primitive difference, and at any point between the edges the larger value is at least half the squared distance to the larger edge.

We work for now with positive smooth nonincreasing inputs constant near zero, varying smoothly on a common startup interval where each is flat in time. We use Ma §§2–4, equations (3)–(11), as follows. Write $S_t=S_g(t)$, a prime for time differentiation and dots for variations of the input parameter. Write $D_F$ for caloric extension of face data $F$ into $0<y<S_t$ with zero value at the moving edge, i.e. the backward Brownian exit expectation with generator $\partial_{yy}$. Define
$$
 \Phi_t(w)=-\partial_y D_{\mathbf{1}_{[w,\infty)}}(S_t,t),\quad
 k_t=\Phi_t(0),\quad
 \Psi_t=-\partial_y D_G(S_t,t)=\int_0^t\Phi_t(w)g(w)\,dw .
$$
Set $\Phi_t(w)=0$ for $w\ge t$. The inward derivatives are limits of the exit returns divided by the starting distance $\epsilon$ from the edge. The quotient for face probability is at most $1/S_t$ by the stopped first moment. Also $\Psi_t$ is the limiting mean exit time divided by $\epsilon$, since $D_G-W$ is mean exit time and $W$ has smooth fit.

For clarity, the smooth facts used here are the following. The front is smooth and strictly increasing for $t>0$. The classical temperature integrated in time gives the obstacle value, with $W_t-W_{yy}=-1$ inside the frozen layer $0<y<S_t$ and $W=W_y=0$, $W_{yy}=1$ from inside at the edge. These assertions and twice differentiable parameter dependence follow by Ma §2, starting with the constant-input similarity solution before continuing on a fixed interval in $y/S_t$ with time increment $dt/S_t^2$. In this coordinate the heat source depends smoothly on the first spatial derivative and its boundary trace, with the integrable heat gradient bound $C/\sqrt t$. Only smooth inputs enter that continuation.

Consequently $\dot W=D_{\dot G}$ by differentiating the edge value, and
$$
 \dot S_t=\int_0^t\Phi_t\dot g,\qquad S_t\Phi_t(w)\le S_T\Phi_T(w)
                       \quad(t\le T).                             \tag{5}
$$
The first identity differentiates smooth fit. The inequality is Ma's delayed comparison (§3). In particular its hypothesis of nonincreasing input is essential here. Parabolic scaling makes $S_t/\sqrt t$ nonincreasing, and the delayed copy of the front with scale $h=(S_t/S_T)^2$ starts at $T-t/h$ and meets the original at $T$. Ma's one-crossing argument puts that copy inside the original, giving (5) by comparing face steps, since a step at $w$ is moved to $T-(t-w)/h\ge w$. This is the only profile ordering used below.

The second variation $\ddot W$ is caloric with face trace $\ddot G$ and edge trace $\dot S_t^2$ by the twice differentiated boundary value. At any parameter with $\dot S_T=0$ we have $\ddot S_T=-\partial_y\ddot W(S_T,T)$ by smooth fit. We will bound the contribution of that edge trace quantitatively.

## 3. A uniform gain from the entire earlier front

In this section write $L=S_T$ for the current edge, with no imposed target. Put
$$
 a=L^2/(2T),\quad x=L k_T,\quad z=L S'_T,\quad
 r=\Psi_T/L,\quad \beta=1-2r,\quad
 x_*=\left(\int_0^1 e^{a(1-v^2)/2}\,dv\right)^{-1}.
$$
The comparison estimates of Ma §5 (13) give
$$
 x_*\le x\le1,\qquad z\ge a\beta,\qquad
 \ell(a):=\tfrac{81}{100}e^{-247/(50a)}
 \ \le\ \tfrac{8}{\pi^2}e^{-\pi^2/(2a)}
 \ \le\ \beta\ \le\ a/(a+2).                                   \tag{6}
$$
To recall the ingredients, the inner similarity front $L\sqrt{t/T}$ has terminal face derivative times $L$ equal to $x_*$ and normalized edge mean time $1/(1+a+x_*)$, giving the corresponding two lower bounds on $x,r$. Comparing the primitive $G(\lambda t)$ to $G(t)$ at $\lambda=1+$ yields $TS'_T+\Psi_T\ge L/2$. For the bound in the other direction for $r$, the mean exit time from the fixed interval $(0,L)$ starting at $L-\epsilon$ is $(L-\epsilon)\epsilon/2$. Truncation at $T$ removes, per $\epsilon$ in the limit, at least
$4L e^{-\pi^2T/L^2}/\pi^2$, the first term of the time-integrated Dirichlet survival sine series. All odd terms have positive limiting signs and convergence of this tail is absolute. The moving edge only shortens the exit time.

Here is the useful change. Apply the truncation bound also at **every earlier time**. Since $S_t^2/(2t)\ge a$,
$$
 \Psi_t/S_t\le c=(1-\ell(a))/2,\qquad 0<t\le T.                   \tag{7}
$$
At a stationary parameter put $Q=\int_0^T\Phi_T\dot g^2/g$. Subtracting the stationary zero in (5) and applying weighted Cauchy–Schwarz as in Ma (10) gives
$$
 \dot S_t^2
 \le Q\int_0^T g(\Phi_t-\Phi_T)^2/\Phi_T
 \le Q\{\Psi_T-2\Psi_t+(L/S_t)\Psi_t\}
 \le Q\{\Psi_T-\Psi_t+c(L-S_t)\}.                               \tag{8}
$$
The last coefficient replaces $1/2$. At $t=0$ use continuity.

Start at $L-\epsilon$ and let $t$ now be remaining time at exit. Denote edge and face events by $E,F$. The first moment gives
$\mathbb E[\mathbf{1}_E(L-S_t)]/\epsilon\to1-x$. The corresponding upper limit for $\mathbb E[\mathbf{1}_E(\Psi_T-\Psi_t)]/\epsilon$ is at most $1-(z+x)r$. Indeed, as in Ma §4, the caloric functions $b=-\partial_y D_G$ and $J=-W_y$ satisfy $b\le J$ at the face by nonnegativity of the mean exit time. At the edge $b=\Psi_t$, $b_y=-S'_t\Psi_t$, $J=0$, $J_y=-1$. The two stopped heat identities give the upper bound
$\Psi_T(1-\Pr(F))-b(L-\epsilon,T)+J(L-\epsilon,T)$ before division. These identities apply down to startup by the bounded similarity profiles. Using (8) in the exit expression for $\ddot W$, whose terminal edge trace is zero, gives
$$
 \ddot S_T\le\int_0^T\Phi_T\ddot g+Q(1-\sigma),\qquad
 \sigma=(z+x)r-c(1-x).
$$
By (6) the gain satisfies
$$
 2\sigma\ge a\beta(1-\beta)+x_*(2-\beta)-1+\ell(a)(1-x_*)>2/25.  \tag{9}
$$

Here are full details of the strict numerical step. For $a\le1$, use $x_*>2/3$ and $\beta\le1/3$ to get at least $1/9$. For $a\ge6$, $\ell(a)>1/3$ and the concave term $a\beta(1-\beta)$ is at least $9/8$ by checking $1/3$ and $a/(a+2)$. This gives at least $1/8$.

For $1\le A\le a\le B\le6$ define
$$
 l=\max\left(0,\frac{81}{100}\sum_{n=0}^{25}\frac{(-247/(50A))^n}{n!}\right),\qquad
 X=\left(\sum_{n=0}^9\frac{B^n}{(2n+1)!!}
   +\frac{B^{10}}{21!!(1-B/23)}\right)^{-1}.
$$
Taylor's remainder and the integrated series for $1/x_*$ give $l\le\ell(a)$ and $X\le x_*$. These bounds also give the two outer-range checks at 6 and 1. The right hand expression in (9) increases in the two substituted quantities and is bounded below by
$$
 A v(1-v)+X(2-v)-1+l(1-X),\qquad v=\beta .
$$
Check this concave quadratic at $l,B/(B+2)$. Starting with $[1,6]$, accept if both values exceed $2/25$, otherwise bisect and repeat. The accompanying exact rational certificate terminates on 45 cells at maximum depth 9, with all lower bounds at least $80033/10^6$. It uses no floating point or transcendental functions.

## 4. From a stationary sign to a global distance bound

For positive smooth profiles as above take
$g_\lambda=((1-\lambda)g_0^q+\lambda g_1^q)^{1/q}$.
Then $\ddot g=-(q-1)\dot g^2/g$, with $q-1=24/25$. At a stationary point of the terminal front, (9) gives $\ddot S_T<0$ for distinct endpoints since $\Phi_T(w)>0$ for $w<T$ by the boundary point lemma. There is no interior minimum. Thus
$$
 S_{g_\lambda}(T)\ge\min\{S_{g_0}(T),S_{g_1}(T)\}.               \tag{10}
$$
For a constant path (10) is an equality. The same bound holds for bounded nonnegative nonincreasing profiles. Extend constantly past the endpoints, shift right slightly, convolve with a nonnegative smooth mollifier of smaller support radius and add a vanishing positive constant. This gives the prescribed startup and convergence almost everywhere with uniform bounds. Use (4) also on the interpolated path.

For a rule at $R,T$ with positive mean duration define
$$
 P(w)=\Pr_R(\tau=H,\ H\le T-w)/\mathbb E_R\tau .
$$
It is nonnegative, nonincreasing, at most $2/R^2$ by the stopped second moment, with compact closure of the family in $L^{p'}$ by monotone subsequence selection and domination. Success is equivalent to $\int gP>1$ for some rule by Fubini, equivalently for some member of the closure. Thus
$$
 m_p^{-1}=\max\|P\|_{p'},\qquad
 b_P=P^{1/(p-1)}/V_P,\qquad V_P=\int P^{p'},\qquad
 \|b_P\|_p^p=V_P^{1-p}
$$
for the maximum over the closure and pulses for its nonzero members. Indeed Hölder gives the lower cost bound and every strict upscaling of $b_P$ succeeds. The maximum is positive by $\tau=H\wedge T$. Fix a maximizer and denote its pulse by $g_*$. It satisfies $S_{g_*}(T)=R$ by (4), since strict success would survive a slight downscaling.

For any successful input $g$ take one witnessing profile and write $b=b_P$. We have
$\int b^{p-1}g\ge\int b^p$. Further, (10) applied to common strict upscalings of $g_*,b$, followed by removal of that factor, gives
$$
 \int \big((1-\lambda)g_*^q+\lambda b^q\big)^{p/q}\ge m_p^p.
$$
Differentiate at $0+$ (bounded endpoints, $p/q>1$) to get
$\int g_*^{p-q}b^q\ge\int g_*^p$. This argument also works for any nonzero profile of the closure.

For $0<h<p$ and $u,v\ge0$ one has
$$
 u^p-v^p-\frac p h v^{p-h}(u^h-v^h)
       \ge c_h (u^{p/2}-v^{p/2})^2 .
$$
When $v>0$ normalize to $v=1$. For $h\le p/2$ use the tangent at one for the concave power $2h/p$ of $u^{p/2}$. Otherwise, with $d=p/h$, use
$(2-d)u^p+2(d-1)u^{p/2}\ge d u^h$ by weighted AM–GM. The case $v=0$ is direct.

Apply the inequality with $(u,v,h)=(b,g_*,q)$ and $(g,b,1)$ and integrate. The two excess costs telescope and bound the sum of the two squared distances in power variables with weights $c_q,c_1$. The triangle inequality and weighted Cauchy–Schwarz prove (2). In particular all maximizing profiles coincide, since $b_P=g_*$ for each and the normalizations agree. Power convergence implies strong $L^p$ convergence by continuity of $f\mapsto f^{2/p}$ from nonnegative $L^2$ to $L^p$ (subadditivity for $p\ge2$, the mean value inequality and Hölder otherwise). At $p=2$ the sum of reciprocal weights is $49+1$.

For sharpness of the distance exponent in (1), choose a bounded nonzero signed $f$ on a set where the maximizing profile $P_*$ is bounded away from zero, with $\int fP_*=0$ by using two disjoint subsets of positive measure. Then $(1+\epsilon^2)g_*+\epsilon f$ is nonnegative for small $\epsilon$ and succeeds by strict pairing with $P_*$. At $p=2$, $g_*=P_*/V$, so the excess squared cost is of order $\epsilon^2$ while the distance is of order $|\epsilon|$.

## 5. Sensitivity to time and depth

Fix $R$ and use elapsed time $s$ for profiles, setting $A(s)=P(T-s)$. Thus $V(T)=\max\int_0^T A^{p'}$. Write $A_T$ for the unique maximizer in the closure and $D(T)=A_T(T)^{p'}$ using the continuous terminal representative. We justify this convention first.

On every interval $s\ge s_0>0$ these profiles are equi-Lipschitz, uniformly over the horizon. In any interval of elapsed time there, an additional counted hit requires survival of the rule to $s_0/2$, with probability at most $2\mathbb E\tau/s_0$. Conditional on the position at that time, the free first-hit density at a further lag $v\ge s_0/2$ is
$$
 \frac{y}{\sqrt{4\pi}v^{3/2}}e^{-y^2/(4v)}\le C/s_0
$$
by reflection. Dropping the remaining restrictions and dividing by $E\tau$ proves the estimate. Compactness gives the same representatives for the closure. Their $p'$ powers also have this property by the uniform bound.

Let $U=T+h>T$. Keeping the same stopping rule extends its elapsed profile constantly after $T$. This extends to the closure, by uniform convergence at the endpoint along a subsequence. Conversely truncating a longer rule at $T$ only decreases the denominator while preserving the earlier numerator almost everywhere. Passing to the supremum or using a maximizing sequence gives
$$
 hD(T)\le V(U)-V(T)\le\int_T^U A_U(s)^{p'}ds\le hD(U).         \tag{11}
$$
In particular $D$ is nondecreasing and $V$ is locally Lipschitz. Write $A_e$ for the constant extension of $A_T$, and $V_e=V(T)+hD(T)$. Set $d=D(U)-D(T)\ge0$. On compact intervals of positive horizons all these costs $V$ and $V_e$ are bounded above and away from zero. The first of the two distance estimates in §4, at horizon $U$ with this extended profile, gives
$$
 \left\|\frac{A_e^{p'/2}}{V_e^{p/2}}-
         \frac{A_U^{p'/2}}{V(U)^{p/2}}\right\|_2^2
 \le c_q^{-1}(V_e^{1-p}-V(U)^{1-p})\le C h d.
$$
Time reversal preserves the norm here. Removing the normalizations costs at most $C(hd)^2$ in squared distance since $0\le V(U)-V_e\le hd$. Boundedness then gives
$\|A_e^{p'}-A_U^{p'}\|_2^2\le C h d$.
But these two functions differ by $d$ at the right endpoint and are uniformly Lipschitz on the last half of the interval. Hence their squared distance is at least $c d^3$ by integrating on a terminal segment of length proportional to $d$ (use also the uniform upper bound on $d$). Therefore $d\le C\sqrt h$. By (11), $V'=D$ and $A_T(T)^{p'}=V^p g_*(0+)^p$. Finally Brownian scaling gives $m_p(R,T)=R^{2/p}m_p(1,T/R^2)$, so the asserted joint regularity follows.

## References

- [PC-91446, problem and admissibility](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91446).
- Xinglang Zhang and Zhiqing Cui, [proposal 14045](https://github.com/OpenRSI-Foundation/physics-commons/issues/14045) and [freezing-budget note, §§3–4](https://github.com/DelicateNorman/freezing-budget/blob/e37691f94adf3dd533bc09896ea0db3c1d994e4a/proof.md).
- Zequn Xie, [submission 15377](https://github.com/OpenRSI-Foundation/physics-commons/issues/15377) and [selection through depth 0.852](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91446/submission/proof.md).
- Jiarong Ma, [submission 15519](https://github.com/OpenRSI-Foundation/physics-commons/issues/15519) and [Selection of a single cooling pulse at every depth, §§1–5](https://github.com/JRMark-Lab/openphysics/blob/d1e673686ac137f294a939c22ef238c7e2aae874/PC-91446/proof.md). The smooth and delayed comparison results used above are taken from this manuscript. The present argument does not require the numerical estimates following its (14).
