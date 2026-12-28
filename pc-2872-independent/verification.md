# Direct lunar orbits · checks at all three ends of the parameter set

Denis Titov · Supplement to [PC-2872, submission 12173](https://github.com/OpenRSI-Foundation/physics-commons/issues/12173)

## 1. Scope and dependencies

I obtain the finite lemma of [the submitted proof, §5](https://github.com/DTitovAI/physics-commons-research/blob/a7a2b25ec20e15d2027ee5388d0010092a382326/pc-2872-all/proof.md) with a second implementation. This note spells out how it meets the analytic argument. The claim under test is existence for each $0<\mu\le 1/2$ and each $E<E_1(\mu)$ of a simple symmetric direct orbit around the lighter primary, in the bounded Hill component. At equal masses one chooses either primary by symmetry. No uniqueness or global continuation of a chosen family is asserted.

The shared inputs are the physical equations, scaling, shooting argument, angle variables, square map, six initial rectangles and sign thresholds. Both implementations use Taylor enclosures, first-exit bounds and subdivision. The new one uses its own binary64 enclosure and error arithmetic, series code, angular clock, momentum variable, subdivision decisions and energy test. It uses no code, arithmetic routines, leaf meshes or precomputed enclosures from the first implementation. This is a replication by the submitting side. An error in the common mathematical specification could survive replication.

## 2. Compact coordinates and a bound on the saddle

Use the normalization of the submitted theorem, with unit separation, total mass, angular speed and gravitational constant. Let $e=(1,0)$, $M=1-\mu$, and let $q$ be the position relative to the lighter primary in the rotating axes. In complex notation the equations are
$$
q_{tt}=-2i q_t +q-\mu q/|q|^3+M(e-(e+q)/|e+q|^3),\qquad
E=|q_t|^2/2-|Me+q|^2/2-\mu/|q|-M/|e+q|.
$$
Write
$$
d=\delta=\mu^{1/3},\quad E_0=-M-M^2/2,\quad
C(\eta)=\frac{1}{2\eta^2}+\eta=\frac{E_0-E}{d^2},
\quad s=\eta^3,\quad \rho=d\eta^2,\quad q=\rho x,\quad t=s\tau.
$$
Use the branch $0<\eta<1$, on which $C$ decreases strictly. For $q=-du e$ at rest the scaled energy difference is
$$
f_d(u)=1/u+u^2/2+(1-d^3)u^2/(1-du),\qquad C_1(d)=\min_{0<u<1/d} f_d(u).
$$
Use the infinite upper limit at $d=0$. Since $f_d''=2/u^3+1+2(1-d^3)/(1-du)^3>0$, $f_d'(0+)=-\infty$ and $f_d'(1)>0$, the unique minimizer $u_*(d)$ lies in $(0,1)$ for the whole extended range $0\le d\le 4/5$. It varies continuously by the implicit function theorem. At physical $d>0$ this is the interior collinear equilibrium, so $E_1=E_0-d^2 C_1(d)$.

**Endpoint test in the mass coordinate.** For fixed $0<u<1$,
$$
\partial_d\frac{1-d^3}{1-du}=\frac{u-3d^2+2ud^3}{(1-du)^2}.
$$
The numerator has derivative $-6d(1-du)\le0$. The function can have an interior maximum but its minimum over any closed interval $[a,b]\subset[0,4/5]$ is attained at an endpoint. The common minimization interval for $u$ therefore gives
$$
\min_{a\le d\le b} C_1(d)=\min(C_1(a),C_1(b)).
$$
A box with $\eta\in[\alpha,\beta]$, $\alpha>0$, can be discarded if **both** endpoint minima strictly exceed $C(\alpha)$. The test never discards equality. In `check.cpp` each minimum is bounded by bisection of the derivative at that endpoint, retaining the entire bracket if the sign is uncertain. This procedure only needs a valid bracket.

**Second exclusion test using rational numbers.** For every discarded box `audit.py` proves positivity on $[0,1]$ of the following polynomial at $d=a,b$ and $c=C(\alpha)$,
$$
2u(1-du)(f_d(u)-c)=2-2(d+c)u+2dcu^2+(3-2d^3)u^3-du^4.
$$
For power coefficients $a_j$ of degree at most $n$, the Bernstein coefficients on the unit interval are $\sum_{j\le i} a_j {i\choose j}/{n\choose j}$. Positivity of all coefficients suffices by the nonnegative partition of unity. Midpoint de Casteljau subdivision restricts this test to smaller intervals if necessary. All operations use rational numbers. No reported bisection slack is needed.

The same test at $d=0,4/5$ gives $C_1>2.16$. For an upper bound take $u=5/8$. The cubic $7/25-4d/5+d^3>0$ on $[0,1]$ (also checked by Bernstein coefficients after subdivision) yields $(1-d^3)/(1-5d/8)<32/25$ and hence
$$
C_1\le f_d(5/8)<8/5+25/128+1/2<2.30.
$$
Thus $C(.53)>2.30>C_1>2.16>C(.56)$ and $\eta_1(d)=C^{-1}(C_1(d))$ lies in $(.53,.56)$. The saddle is the **upper** end in $\eta$. For $.4\le d\le .6$ the quartic test improves the lower bound to $2.28>C(.545)$, certifying the empty rectangle in §6.

## 3. Component and start

The circle $|q|=du_*$ is forbidden when $E<E_1$. At radius $z=du_*<1$ the angle dependence of minus the zero-velocity energy is $M[zc+(1+2zc+z^2)^{-1/2}]$ with $c=\cos\theta$. This convex function takes its maximum at $c=-1$ because the difference of the endpoint values there and at $+1$ is $2Mz^3/(1-z^2)>0$. Thus the zero-velocity energy everywhere on the circle is at least $E_1$.

In scaled polar variables $x=r(c,b)$, $b=\sin\theta$, let the dot mean $d/d\tau$. Take $r(0)=R$, $\theta(0)=\dot r(0)=0$. Multiplying $E-E_0$ by $\eta^2/d^2$ gives $-1/2-s$. On this ray put
$$
p=sR^2,\qquad B=1+\frac{2M}{1+\rho R},\qquad
v_0=R^2\dot\theta(0)=\sqrt{R(2-R)-2p+Bp^2}.
$$
Here $s<.176$, $\rho<.251$ and $R\le1.35$. The radicand is positive since $2-1.35(1+2\cdot.176)>0$. From the primary up to $R$ the scaled potential is at most $-1/r\le-1/1.35<-.676<-1/2-s$. This gives a path to the punctured neighborhood of the primary inside the component. The separating circle then prevents escape. These assertions about the component use strict subcritical energy only.

## 4. Small $\eta$ and the exact lower end

With $h=r^2(\dot\theta+s)$, $w_r=\dot r$ and $\lambda=\rho r$ put
$$
W^2=1+\lambda(2c+\lambda),\quad
L=\frac{2c+\lambda}{W^2}\left(1+\frac1{W^2+W}\right),
\quad F=-M b L,\qquad G=M(c L-W^{-3}).
$$
For $\lambda>0$, $L=(1-W^{-3})/\lambda$, and at $\lambda=0$ the continuous value is $3c$. Resolving the acceleration in the radial and tangential directions gives
$$
\dot w_r=h^2/r^3-1/r^2+s^2 r G,\qquad \dot h=s^2 r^2 F.
$$
Put $g=h^2/r$, $Y=h w_r$, $A=c(g-1)+bY$, $sZ=b(g-1)-cY$. Thus $g=1+cA+bsZ$, $Y=bA-csZ$. In the true angle variable set
$$
D=r^2/h,\qquad Q=D/(1-sD)=d\tau/d\theta,\qquad T=sDQ.
$$
Differentiating $g,Y$ gives $g'=2gsTF-Y/(1-sD)$ and $Y'=YsTF+(g-1)/(1-sD)+sTgG$. Rotating these two components as above cancels the constant angular rotation terms. The code integrates
$$
\begin{aligned}
h'&=s hTF,& c'&=-b,& b'&=c,\\
A'&=s\{QsZ+TF(2gc+bY)+TGgb\},\\
Z'&=TF(2gb-cY)-TGgc-QA.
\end{aligned}
$$
Initially $h=v_0+p$, $A=1-R+sR[2(h-1)+(B-1)p]=h^2/R-1$, $Z=0$, $c=1$, $b=0$. No division by $s$ enters this system. At angle $\pi$ the reading is $Z=h w_r/s$ for positive $s$.

**Exact boundary value.** At $\eta=0$ we have $s=\rho=0$, $A=1-R$ and $h^2=R(2-R)=1-A^2$ constant. Hence
$$
Z(\pi)=-A h^3\int_0^\pi\frac{d\theta}{(1+A\cos\theta)^2}
       =\pi(R-1).
$$
Indeed the tangent half-angle substitution gives $I=\int_0^\pi(1+A\cos\theta)^{-1}d\theta=\pi/\sqrt{1-A^2}$, and the displayed integral is $I+A I'$. Differentiation is valid uniformly for $|A|\le.1$. The signs at $.90$ and $1.10$ are therefore strict even at the limit, with magnitude $\pi/10$. The interval program covers **all** of the closed strip starting at zero, with no asymptotic cutoff.

## 5. Flight with a different velocity variable

For $\eta\ge .35$ set $x=w^2$, $w=u+iv$, $r=u^2+v^2$, $X=u^2-v^2$, $d\tau/d\ell=2r$. Primes in this section denote derivatives in $\ell$. Write
$$
l=2X+\rho r^2,\quad W=\sqrt{1+\rho l},\qquad
H=\frac{l}{W^2}\left(1+\frac1{W^2+W}\right),\qquad
U=\frac12\left(\frac{l^2(W+2)}{W(W+1)^2}-r^2\right).
$$
For $\rho>0$ these are $(1-W^{-3})/\rho$ and $(W^{-1}-1+\rho X)/\rho^2$. The formula for $U$ follows by replacing $2\rho X$ by $W^2-1-\rho^2r^2$ and factoring $W^3-3W+2=(W-1)^2(W+2)$. The limits are $3X$ and $(3X^2-r^2)/2$.

The scaled equation and its energy give
$$
\ddot x=-2is\dot x-x/r^3+s^2[(1-M/W^3)x+MH],
\qquad |\dot x|^2=2/r-1-2s+s^2(r^2+2MU).
$$
Using $w'=\bar w\dot x$ and $w''=|w'|^2/\bar w+2r\bar w\ddot x$ yields
$$
w''=-(1+2s)w-4isrw'+s^2\{[3r^2+2M(U-r^2/W^3)]w+2MrH\bar w\}.
$$
Define $P=w'+i\kappa srw=a+ib$, $j=\operatorname{Im}(\bar w P)$. Here $b$ denotes a momentum component. Since $ir'w=2irP+2jw$, substitution gives
$$
P'=i(3\kappa-4)srP+
[-1-2s+(\kappa-1)(\kappa-3)s^2r^2+2\kappa sj+2s^2M(U-r^2/W^3)]w
+2s^2MrH\bar w .
$$
The choice $\kappa=4/3$ removes the first term. Writing $z$ for the bracket and $D=2s^2MrH$, the implemented equations are
$$
u'=a+\kappa srv,\qquad v'=b-\kappa sru,\qquad
a'=(z+D)u,\qquad b'=(z-D)v.
$$
Here $(\kappa-1)(\kappa-3)=-5/9$, $w(0)=\sqrt R$, $P(0)=i(v_0+\kappa p)/\sqrt R$. The lift of the physical solution solves this smooth system. Uniqueness identifies it with the computed flight on their common interval. If the physical solution stopped earlier, bounded $r$, $W$ bounded away from zero and avoidance of $r=0$ on the compact flight together with the energy identity would permit continuation.

At $u=0$, $v>0$, we have $b=v'$ independently of $\kappa$, and $\dot r=b/v$. Thus the section observable is unchanged from the first program ($\kappa=1$). For the whole flight up to the section we check $r<2.6$ and
$$
j-\kappa s r^2=\operatorname{Im}(\bar w w')>1/100.
$$
These imply $w\ne0$, $W\ge1-\rho r>0$ and $(\arg w)'>0$. The first zero of $u$ is exactly the first half turn of $x$. The code starts at positive $u$ and ends with strictly negative upper bound on $u$, at or before $\ell=3$.

On **every step** whose tube allows $u\le0$ the checks require $v>0$ and $u'<0$ throughout the tube. On endpoint runs they also bound the signed value of $b$ at any possible hit. For a start $(u_i,b_i)$ and a hit within the step, Cauchy's mean value theorem gives $b_{\rm hit}=b_i-(b'/u')(\xi)u_i$ at an intermediate point. This holds by continuity also for a hit at the start. An interval for the quotient over the whole tube is used with the correlated start state. A tube may give a false alarm, in which case the same checks still have to pass. There is no interpolation of an estimated crossing time.

## 6. Cover, joins and conclusion

The entries in the table are exact terminating decimals. Every row has three separate tasks. The left radius requires a negative reading, the right a positive one, and the entire closed radius interval requires regular passage.

| Row | $\eta$ | $d$ | $R$ | reading |
|---|---|---|---|---|
| 0 | $[0,.35]$ | $[0,.8]$ | $[.90,1.10]$ | $Z(\pi)$ |
| 1 | $[.35,.53]$ | $[0,.8]$ | $[.70,1.15]$ | $b$ at first hit |
| 2 | $[.53,.545]$ | $[0,.6]$ | $[.34,1.35]$ | same |
| 3 | $[.545,.56]$ | $[0,.4]$ | $[.34,.80]$ | same |
| 4 | $[.545,.56]$ | $[.4,.6]$ | $[.34,1.15]$ | excluded by §2 |
| 5 | $[.53,.56]$ | $[.6,.8]$ | $[.76,1.15]$ | $b$ at first hit |

In row 0 all tubes satisfy $h,g,1-sD>1/4$ and $r<1.45$. In the flight rows all integrated tubes satisfy the inequalities of §5. Strict outward bounds on signed readings must exceed $10^{-5}$ in row 0 and $10^{-6}$ in rows 1–5. Each split uses two closed children whose common endpoint is the exact midpoint. `audit.py` checks the full product arrangement of the rectangle endpoints and open intervals between them, then verifies every subdivision tree by rational reconstruction. The section sign and tube bounds themselves require re-running `check.cpp`.

* **$E\to-\infty$.** For fixed positive mass, $\eta\to0$. The scaled angular field remains smooth there. Section 4 evaluates its limiting reading explicitly, and row 0 includes its boundary.
* **$E\uparrow E_1$.** For fixed positive mass, $\eta\uparrow\eta_1(d)$. The saddle boundary is inside the last energy strip. Only strict exclusions are permitted, so every equality point is integrated. No estimate divides by $E_1-E$. The separating-circle argument is used only on the physical side $E<E_1$.
* **$\mu\downarrow0$.** No single $\eta$ limit is assumed when energy also varies. The scaled domains are compact and include $d=0$ and all their corner points. At $d=0$ use $M=1$, $L=3c$ and the removable values of $H,U$ in §5. The parameters $s,\rho,M$ are computed directly from $\eta,d$ with no reciprocal of $d$. Thus for any sequence of physical parameter pairs all cluster points lie in the closed cover, including simultaneous endpoint limits. The uniform estimates come from checking the entire cover. There is no physical orbit claim at zero mass or infinite negative energy.
* **Chart change.** At $\eta=.35$ and the same initial radius in the overlap, the two descriptions of the physical flight give $Z(\pi)=h(\pi)b_{\rm hit}/(s v_{\rm hit})$. The factor is positive. Existence at the interface follows from either row. The other edges at $\eta=.53,.545$ and $d=.4,.6$ also use closed rectangles. No interpolation between radii in different rows is necessary.

For any fixed physical pair take one applicable row. The full radius test ensures a continuous reading from left to right. For row 0 this follows from smooth dependence on initial data. In the other rows positivity of the angle derivative excludes an earlier competing crossing and $u'<0$ at the first hit gives local continuous dependence by transversality. Opposite signs yield a radius with zero radial velocity at the negative axis. At both axis crossings the velocity is perpendicular to the axis. Reflection in the axis combined with time reversal preserves the equations. Uniqueness therefore completes a periodic solution by reflection, with positive rotating angular speed throughout. The radial graph makes one turn and is simple. This is an existence argument separately at each parameter pair.

## 7. Arithmetic contract

The [build and run instructions](README.md) require strict IEEE 754 binary64 with round-to-nearest, gradual underflow, correctly rounded basic operations, no contraction or reassociation, and the standard binary64 bit layout. Compiling with unsafe floating point optimizations voids this check. The executable checks several environment properties and rejects unsupported cases. These tests do not replace the compiler and hardware assumptions.

1. **Endpoint operations.** `enclose.hpp` moves a rounded lower or upper bound by one adjacent representable value in the outward direction. Both signs of zero are handled explicitly. Products use four corners. A reciprocal needs a strictly positive lower endpoint above $2^{-150}$. A square root is widened and accepted only if the upper bound on the square of its positive lower endpoint is at most the input lower bound, and conversely for the upper endpoint. The square root test certifies the enclosure even independently of the last bit of `sqrt`. Stored endpoints, centers, linear coefficients and radii must have magnitude below $2^{160}$. This leaves ample room for all products and intermediate sums within one operation. Violations reject the attempted box.
2. **Shared parameters.** Each state or parameter has form $c+d\cdot\xi+e$ with $\xi\in[-1,1]^3$ and $|e|\le r$. The same three coordinates encode $\eta,d_{\rm mass},R$ from initialization throughout. For an input box a floating midpoint and an upward bound for the larger distance to an endpoint cover the original box. Other uncertainty uses a scalar radius. The local rounding allowance for a nominal result $z$ is the distance from $|z|$ to its next larger representable number. This difference is exact and covers either rounding direction, including at zero or a binade boundary. Nonnegative error sums and products round outward.
3. **Propagation.** For addition, add radii and charge the nominal errors of the center and three coefficients. For multiplication retain the nominal constant and linear terms, charging both products and additions used to compute them. With $n_x=\|d_x\|_1$ the remaining absolute bound is
$$
 |c_x|r_y+|c_y|r_x+(n_x+r_x)(n_y+r_y).
$$
For $f(x)=1/x$ or $\sqrt{x}$ take enclosures of $f(c)$ and the secant slopes $G=-1/(c I)$ or $1/(\sqrt I+\sqrt c)$ over the full range $I$ of $x$. Use their floating midpoints as constant and slope. Charge the radius of the first enclosure, $\sup |G|\,r$, the slope radius times $\|d\|_1$, and the linear-product rounding errors. This follows directly from $f(x)=f(c)+g(x-c)$ for some $g\in G$.
4. **Time steps.** The angle step encloses $\pi/N_a$ using two consecutive binary64 values bounding $\pi$. The rational audit verifies them by Machin's identity and alternating series bounds. Flight steps enclose $1/N_f$. These choices enclose the same exact step at every use. In particular after $N_a$ angular steps the enclosure includes the state at exactly $\pi$.
5. **Existence and Taylor remainder.** Each tube $B$ must pass the joint strict inclusion $X_i+[0,\Delta^+]F(B)\subset\mathrm{int}\,B$ with the full parameter ranges. Every denominator and radical used by the field is checked there. Smoothness and the first-exit argument imply existence and containment throughout the step. For Taylor coefficients divided by factorials use convolution for products, solve $y z=x$ or $z^2=x$ coefficient by coefficient for division and positive square root, and take $y_{k+1}=F_k/(k+1)$ for the state. Coefficients of orders $0$ through $P-1$ use the common parameter model at the start. The order $P$ coefficient is computed anew on the entire tube using intervals. The componentwise Taylor theorem encloses the end by Horner evaluation with this remainder even if the intermediate times differ by component.
6. **Adaptation.** Failure of inclusion, regularity, crossing, arithmetic or sign tests triggers subdivision or a failing exit. No failed step is accepted. A parent test succeeds only if both children succeed. All decisions on where to split affect cost only. Coordinates begin in thousandths and each split doubles the denominator for one axis. Depth is at most 33, keeping every integer defining an endpoint exactly representable before outward division. Excluded leaves use §2. Only complete runs over the six rows support the full claim.

## 8. Recorded evidence and limits

| order | $N_a$ | $N_f$ | left / right / full radius | energy exclusions | validated steps |
|---|---|---|---|---|---|
| 10 | 72 | 26 | 164 / 155 / 502 | 101 | 43,198 |
| 12 | 89 | 31 | 163 / 153 / 498 | 100 | 50,979 |

Counts include distinct tasks on the same rectangle. For both runs the outward lower bounds exceed $.1259$ for the signed angular reading, $.000049$ for the signed flight reading, $.00018$ for the minimum slack in the domain inequalities and $.199$ for the lower bounds on $v$ and $-u'$ in possible-hit tubes. These conservative figures round down the recorded bounds. The flight and angular readings have different scalings.

The arithmetic, initial-state and coefficient tests in `diagnostics.py` are independent diagnostics on selected inputs. They cannot certify the continuum. The argument for the continuum rests on the analytic reductions, the complete enclosures in `check.cpp` and coverage. The two runs of this new program have common source code. Agreement checks sensitivity to order and step sizes. Neither run supplies an external specialist opinion.
