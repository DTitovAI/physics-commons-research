# Simple direct orbits around the lighter primary at every mass ratio

## 1. The result

**Theorem.** In the planar circular restricted three-body problem, with separation, angular speed, total mass and gravitational constant one, let $0<\mu\le1/2$. For every rotating Hamiltonian energy $E<E_1(\mu)$ below the first collinear saddle between the primaries the bounded Hill component about the mass $\mu$ contains a collision-free periodic orbit. Its rotating position is a smooth radial graph making one strictly increasing turn in the direction of rotation of the primaries. It is symmetric about the axis of the primaries. Either component may be used at equality.

This computer-assisted argument covers the whole existence question of [PC-2872](https://openrsi.foundation/openrsi-physics/commons/p/PC-002872/). It extends [the earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/11505) from $0<\mu\le8\cdot10^{-6}$ to the whole range. The earlier scaling, angular chart and arithmetic are given again here. The new flight chart near the saddle allows a substantially different starting radius without following one chosen family.

## 2. Putting all energies on one interval

Write $M=1-\mu$ and let $E_1$ be the zero-velocity Hamiltonian at the interior collinear point. In the rotating barycentric plane put the large mass at $(-\mu,0)$ and the small one at $(M,0)$. Let $e=(1,0)$, and let $J$ be counterclockwise rotation through a right angle. With $q$ the displacement from the small mass in these axes, the equation and integral in the original time $t$ are

$$
q_{tt}+2Jq_t=q-\frac{\mu q}{|q|^3}
   +M\left(e-\frac{e+q}{|e+q|^3}\right),
\qquad
E=\tfrac12|q_t|^2-\tfrac12|Me+q|^2
   -\frac{\mu}{|q|}-\frac M{|e+q|}.                              \tag{1}
$$

Put $\delta=\mu^{1/3}<4/5$, $E_0=-M-M^2/2$. We choose $a=s^{2/3}$ by

$$
\frac{E_0-E}{\delta^2}=C(s)=\frac{1/2+s}{s^{2/3}}.              \tag{2}
$$

To check the range, set $q=-\delta u e$ between the primaries, with zero rotating velocity. The right scale for $E_0-E$ gives

$$
C_1=\frac{E_0-E_1}{\delta^2}
=\min_{0<u<1/\delta}\left(\frac1u+\frac{u^2}{2}
                         +\frac{Mu^2}{1-\delta u}\right).
$$

Write $f(u)$ for the function minimized here. It diverges at both ends, $f''=2/u^3+1+2M/(1-\delta u)^3>2$, and the stationary point $u_*$ gives the equilibrium by (1). The circle $|q|=\delta u_*$ separates the component from the exterior. Indeed for fixed radius $z<1$ the negative of the zero-velocity energy depends on the angle only through $M[zc+(1+2zc+z^2)^{-1/2}]$, convex in $c=\cos\theta$. Its value at $-1$ exceeds that at $1$ by $2Mz^3/(1-z^2)$. Thus the whole circle is forbidden for $E<E_1$.

We have $u_*\ge\delta^2$ since $\delta^4(1-\mu)f'(\delta^2)=-1+\mu+3\mu^2-2\mu^3$ increases to zero on $[0,1/2]$. Hence $M/(1-\delta u_*)\ge1$ and $C_1\ge\min_{u>0}(1/u+3u^2/2)=3\sqrt[3]3/2$. Write $\eta=s^{1/3}$. The function $C(\eta^3)=1/(2\eta^2)+\eta$ decreases strictly from infinity on $(0,1)$ and at $\eta=0.56$ is below $2.16<3\sqrt[3]3/2$. Every subcritical energy therefore determines exactly one $\eta$ in $(0,0.56)$.

Set $\rho=\delta a$, $q=\rho x$, $t=s\tau$, and write a dot for $d/d\tau$. We have $\rho^3=\mu s^2$, $a<0.32$, $\rho<0.251$. Use polar coordinates $x=r(c,b)$, $c=\cos\theta$, $b=\sin\theta$. Define

$$
\lambda=\rho r,\quad W=|e+\rho x|=\sqrt{1+\lambda(2c+\lambda)},\qquad
L=\frac{2c+\lambda}{W^2}\left(1+\frac1{W^2+W}\right).
$$

For $\lambda>0$, $L=(1-W^{-3})/\lambda$, by factoring $W^3-1$ and $W^2-1$. Thus the scaled differential attraction of the large primary is $s^2 r(G e_r+F e_\theta)$, where $e_r=(c,b)$, $e_\theta=(-b,c)$ and

$$
G=M(cL-W^{-3}),\qquad F=-MbL.                                  \tag{3}
$$

These expressions extend to $\rho=0$. The exact scaled equation is

$$
\ddot x +2sJ\dot x=s^2 x-\frac{x}{r^3}+s^2 r(G e_r+F e_\theta).
$$

With $w=\dot r$ and $h=r^2(\dot\theta+s)$, its radial and tangential parts are

$$
\dot r=w,\quad
\dot\theta=h/r^2-s,\quad
\dot w=h^2/r^3-1/r^2+s^2 rG,\quad
\dot h=s^2 r^2 F.                                                \tag{4}
$$

## 3. Departure and the angular equations

Start with $\theta=0,\ r=R,\ w=0$, positive rotating angular velocity. At the positive ray $|e+q|=1+\rho R$. After subtracting $E_0$ and multiplying the energy in (1) by $a/\delta^2$, its value is $-1/2-s$. Equivalently,

$$
\tfrac12(R\dot\theta)^2-\frac1R
 -\frac{s^2 R^2}{2}\left(1+\frac{2M}{1+\rho R}\right)=-\tfrac12-s.
$$

Hence, with $B=1+2M/(1+\rho R)$, $p=sR^2$, put

$$
v=\sqrt{R(2-R)-2p+Bp^2},\qquad h(0)=v+p.                         \tag{5}
$$

Here $v=R^2\dot\theta(0)$ is positive since $R\le1.35$ and $s<0.176$ give $R(2-R)-2p>0$. On the starting ray up to this point the scaled effective potential is at most $-1/r\le-1/1.35<-0.676$, below the prescribed energy. Each start is in the desired component.

Introduce the rotating components $A,sZ$ of the osculating eccentricity vector by

$$
g=h^2/r,\qquad X=g-1,\qquad Y=hw,\qquad
A=cX+bY,\qquad sZ=bX-cY.
$$

For $s>0$, the inverse has $g=1+cA+bsZ$, $Y=bA-csZ$, $r=h^2/g$, $w=Y/h$. With $\theta$ as independent variable and primes for its derivatives, write

$$
D=\frac{h^3}{g^2}=\frac{r^2}{h},\qquad Q=\frac{D}{1-sD},\qquad
T=sDQ.
$$

In particular $d\tau/d\theta=Q$. Equations (4) give
$h'/h=sTF$, $X'=2gsTF-Y/(1-sD)$ and
$Y'=YsTF+X/(1-sD)+sTgG$. For instance, $hr=Dg$ gives the last term. Differentiating the rotation into $A,sZ$ cancels the unperturbed Kepler rotation. We obtain

$$
\begin{aligned}
A' &=s\{Q(sZ)+TF(2gc+Yb)+TGgb\},\\
Z' &=-QA+TF(2gb-Yc)-TGgc,\\
h' &=sTFh .
\end{aligned}                                                     \tag{6}
$$

The initial values are

$$
A(0)=1-R+sR\{2(v-1)+(B+1)p\},\qquad Z(0)=0,\qquad h(0)=v+p.       \tag{7}
$$

The first expression is $(v+p)^2/R-1$ expanded with (5). The right sides in (6) have no division by $s$ and extend smoothly in independent $s,\rho,M$ on the domain used below. At $s=0$, $A=1-R$ is constant and $Z'=-DA$, which also checks the orientation of the first bracket. For $s>0$,

$$
\mathcal S(s,R,\rho,M)=Z(\pi)=h(\pi)w(\pi)/s.                    \tag{8}
$$

## 4. A second chart for the upper energy range

Regard the scaled position as complex. In this section $v,p$ from (5) are denoted by $v_0,p_0$. Use Levi-Civita coordinates
$$
x=w^2,\qquad w=u+i v,\quad r=|w|^2,\quad d\tau/d\ell=2r,\quad
P=w'+isrw=A+iB,\quad j=\operatorname{Im}(\bar wP).
$$
Here the prime is the $\ell$ derivative and $A,B$ are momentum components. Set
$$
X=u^2-v^2,\quad l=2X+\rho r^2,\quad W^2=1+\rho l,\quad
H=\frac l{W^2}\left(1+\frac1{W^2+W}\right),\qquad
U=\frac{Xl(1+1/(W+1))-r^2}{W^2+W}.
$$
The last two expressions are $(1-W^{-3})/\rho$ and $(W^{-1}-1+\rho X)/\rho^2$ for $\rho>0$. With $m=2s^2 M$ define
$$
Z=-1+2s(j-1)+m(U-r^2/W^3),\qquad D=mHr.
$$
The autonomous equations are
$$
w'=P-isrw,\quad P'=-isrP+Zw+D\bar w,\qquad
w(0)=\sqrt R,\quad P(0)=i(v_0+p_0)/\sqrt R.                       \tag{9}
$$

Indeed the scaled Cartesian acceleration and energy give
$$
\ddot x=-2is\dot x-x/r^3+s^2[(1-M/W^3)x+MH],\quad
|\dot x|^2=2/r-1-2s+s^2(r^2+2MU).
$$
Since $w'=\bar w\dot x$ and $w''=|w'|^2/\bar w+2r\bar w\ddot x$, cancellation gives
$$
w''=-(1+2s)w-4isrw'+s^2\{[3r^2+2M(U-r^2/W^3)]w+2MrH\bar w\}.
$$
Differentiating $P$ uses $r'=2\operatorname{Re}(\bar wP)$ and $-irP+i\operatorname{Re}(\bar wP)w=jw$. This yields (9). The lift of the physical solution satisfies (9) and hence agrees with its solution by uniqueness. The checked compact bounds away from both collisions permit continuation over the entire flight.

We check $j-sr^2>1/100$ and $r<2.6$. In particular $r>0$, $W\ge1-\rho r>0$, and $(\arg w)'=(j-sr^2)/r>0$. At the first $u=0$ we have $v>0$, and $x$ has made one half turn. Since $\dot r=\operatorname{Re}(\bar wP)/r=B/v$ there, the desired shooting sign is that of $B$ at this section.

## 5. Closed cover and conclusion

**Finite lemma.** Use $s=\eta^3$, $\rho=\delta\eta^2$, $M=1-\delta^3$. The parameters in each row run independently subject to $0<\delta^3\le1/2$ and $C(s)\ge C_1$ for $\eta>0$. The first row also checks the limiting angular equations at zero. Decimal endpoints are exact.

| Program | $\eta$ | $\delta$ | $R$ | negative at left, positive at right |
|---|---|---|---|---|
| angular | $[0,.35]$ | $[0,.8]$ | $[.90,1.10]$ | $Z(\pi)$ of (8) |
| flight 1 | $[.35,.530]$ | $[0,.8]$ | $[.70,1.15]$ | $B$ at first $u=0$ |
| flight 2 | $[.530,.545]$ | $[0,.6]$ | $[.34,1.35]$ | same |
| flight 3 | $[.545,.56]$ | $[0,.4]$ | $[.34,.80]$ | same |
| flight 4 | $[.545,.56]$ | $[.4,.6]$ | $[.34,1.15]$ | empty by energy |
| flight 5 | $[.530,.56]$ | $[.6,.8]$ | $[.76,1.15]$ | $B$ at first $u=0$ |

For **every** intermediate $R$ the indicated half turn is regular. In the angular row $h,g,1-sD>1/4$ and $r<1.45$. In each nonempty flight row the bounds of §4 hold up to the first transverse crossing, attained by $\ell=3$. The endpoint magnitudes exceed $10^{-5}$ in the angular row and $10^{-6}$ in the flight rows. Section 6 gives the calculation.

For each physical parameter pair take any applicable row. Smooth dependence for the angular ODE or transversality at the first crossing in (9) makes the reading continuous throughout the selected interval of radii. At a first transverse crossing, positivity of $u$ on compact intervals strictly before it rules out any earlier crossing under sufficiently small perturbations. Opposite signs imply a zero and hence zero radial velocity on the opposite ray. No gluing of zeros from adjacent rectangles is required.

Reflection $S$ across the axis reverses time in (1) since $SJ=-JS$. At each end the position is on the axis and the velocity perpendicular to it. Reflection of the finite half turn traversed backwards gives a second half returning to the initial position and velocity. The angle continues to increase to $2\pi$ and the radius stays positive. The orbit is simple, has winding number $+1$ and stays in its starting component. This proves the theorem.

## 6. Reproducible finite proof

[angular.cpp](angular.cpp) and [flight.cpp](flight.cpp) read no data. Every success decision uses integers. [checks.txt](checks.txt) records two choices of precision, order and step count using the same implementation. One complete pass of **both** programs suffices.

### 6.1 Rational parametrization of the entire half turn

For the angular row use two charts. In the first $\theta=2\arctan t$ for $t$ from 0 to 1, in the second $\theta=\pi-2\arctan t$ for $t$ from 1 to 0. The local letter $t$ here denotes a chart coordinate only. Use $N$ equal steps per chart, and local variable $\xi\in[0,1]$ on each step. With $\sigma=+1$ then $-1$, $t=t_0+\sigma\xi/N$, and
$$
c=\sigma\left(\frac{2}{1+t^2}-1\right),\quad
b=\frac{2t}{1+t^2},\quad H=\frac{d\theta}{d\xi}=\frac{2}{N(1+t^2)}.
$$

The ODE on the unit step is (6) multiplied by $H$. The function `chart` produces normalized Taylor coefficients (derivatives divided by factorials) through degree $P-1$ of these three rational functions. It uses the left $t_0$ for the point jets and the whole segment in $t$ for the remainder jets. There is no rounding of $\pi$.

### 6.2 Inclusion arithmetic

Type `I` encloses reals by closed intervals with integer endpoints divided by $K=2^{\mathrm{bits}}$. The scale is fixed for the entire run. Addition, subtraction and sign changes use endpoints. For products the extremal endpoint products are rounded down and up after division by $K$. Arithmetic right shift in C++20 implements the floor, adding $K-1$ before shifting implements the ceiling. For a positive denominator $[l,u]/K$ the reciprocal has integer endpoints $\lfloor K^2/u\rfloor,\lceil K^2/l\rceil$. The integer square root of $xK$ is bracketed by binary search between $0$ and $3K$ after checking $0\le x\le5K$. The upper endpoint uses one extra unit. Rational constants are enclosed by floor and ceiling division.

Every stored interval endpoint has magnitude at most $2^{59}$. Sums, differences, inflation and the bisection comparisons fit in signed 64 bits. Products of endpoints use signed 128 bits and have magnitude at most $2^{118}$ before rounding. Conversions back from wide products and reciprocals are guarded. Invalid domains and overlarge intervals reject the attempted integration.

For efficiency, `A` encloses a function of three independent normalized inputs $\eta_i\in[-1,1]$ by
$$
x\in x_0+\sum_{i=1}^3 x_i\eta_i + d_x
$$
with **interval** coefficients and interval remainder. The same inputs are used at every step for $\eta,R,\delta$. The mass and scales are computed with their dependence on these inputs. Each input box is centered at its rounded-down midpoint with radius large enough to include both ends. Write $u=x-x_0$, enclosed by `dev`, which adds $d_x$ to the symmetric hulls of the three linear terms.

* For a product $xy$, retain the constant and linear terms, enclosing the rest by $x_0d_y+y_0d_x+u(y-y_0)$.
* For inversion use $1/x=1/x_0-u/x_0^2+u^2/(x_0^2 x)$.
* For a square root put $q=u/(\sqrt{x}+\sqrt{x_0})$. Then $\sqrt{x}=\sqrt{x_0}+(u-q^2)/(2\sqrt{x_0})$.

In the last two identities, the linear part of $u$ goes into the linear coefficients and its remainder is included in the new remainder. All expressions are evaluated by inclusion. The identities hold pointwise for any allowed parameters, even when intervals are reused.

### 6.3 Enclosing a step

Let $X_0$ be the plain interval hull of the incoming state. The step routine requires a box $\mathcal B$ on which the denominators stay positive, $W^2>0$, and
$$
 X_0+[0,1]\ \mathcal F([0,1],\mathcal B)
 \ \subset\ \operatorname{int}\mathcal B,                       \tag{10}
$$
where $\mathcal F$ denotes the right hand side in $\xi$, with the entire parameter box understood. This uses degree one of the wide state jet. The search enlarges boxes until the strict inclusion passes or the attempt fails. For each actual initial point a first exit would contradict the integrated equation and (10). Smoothness on a neighborhood of the compact box gives continuation up to the end. The checks on $h,g,1-sD,r$ use this same whole-step box.

For any two series, `prod` evaluates the coefficient $\sum_{j=0}^i a_jb_{i-j}$. Division $y=x/z$ uses
$y_i=(x_i-\sum_{j=1}^i z_j y_{i-j})/z_0$.
The square root $W^2=U$ uses
$W_i=(U_i-\sum_{j=1}^{i-1}W_j W_{i-j})/(2W_0)$ for positive $i$.
For the angular equations, `a,z,h` store $A,Z,h$, `T1` is $T$, `fc,gc` store $TF,TG$, and `n,j,k` store the three right sides of (6). The state coefficient at degree $i+1$ is the degree $i$ coefficient of the product with $H$, divided by $i+1$. These recurrences are just differentiated identities and require no convergence assumption on an infinite series.

For autonomous flight the same enclosure uses (9) divided by $N$ and state $(u,v,A,B)$ with step length $1/N$ in $\ell$. The code stores $W^2,W^2+W,W+1$ as D,E,W1 and $H,U,Z,D$ of §4 as h,U,Z,m. The four vector field components before division by $N$ are $A+srv$, $B-sru$, $srB+(Z+D)u$, $-srA+(Z-D)v$. The geometry checks use the wide Picard box, where the checked denominators stay positive.

Compute the state coefficients through degree $P-1$ at the left endpoint in affine arithmetic. Separately enclose its degree $P$ coefficient at **any** intermediate point, starting at $\mathcal B$ with wide chart coefficients if applicable in ordinary interval arithmetic. Taylor's theorem, component by component at $\xi=1$, encloses the endpoint by the sum of the former coefficients plus the latter interval. It is safe to put the latter entirely in the affine remainder. Induct on the steps up to the stopping test.

### 6.4 Passage and signs

Flight starts at $u>0$. Whenever the whole-step box permits $u\le0$, the code requires $v>0$ and $u'<0$ throughout that box. If a zero occurs in it, Cauchy's mean value theorem from the step start to that zero gives
$$
B_{\rm hit}=B_{\rm start}-\sigma u_{\rm start},\qquad \sigma\in [B']/[u'].
$$
This also holds for a hit at the start. The derivative intervals are from degree one of the wide jet with the common time factor cancelled. Multiplying the interval slope into the incoming affine $u$ preserves the common input dependence with $B$. Every possible crossing step must pass the requested sign at a signed endpoint, even if that box actually contains no crossing. Success requires the entire endpoint interval of $u$ strictly negative by step $3N$, ensuring passage for all members.

### 6.5 Energy exclusions

For any trial point $t$ in $(0,1/\delta)$, minimizing the lower Taylor quadratic from $f''\ge2$ gives $C_1\ge f(t)-f'(t)^2/4$. The flight code's table of trial values (integers from 618 to 693 divided by 1000) merely selects a legal $t$. It evaluates the lower bound for the **whole** $\delta$ interval, or for 16 adjoining closed pieces with every comparison required to pass. A box is skipped only if $C$ at the left $\eta$ endpoint lies strictly below that lower bound. Thus no physical point is skipped. The padding up to $\delta=.8$ leaves the hypothesis $\delta^3\le1/2$ in force. In particular the fourth flight row is entirely excluded.

### 6.6 Exhaustion

Inputs are rounded outwards. Each row has two signed endpoint checks and a separate whole-interval domain check. Each unresolved box must be replaced by **both** closed children, sharing their bisection coordinate. Reaching the depth limit with any unresolved box aborts the program. The first pass gives 4, 4, 5 angular leaves and the following flight counts, omitting energy exclusions.

| Row | Left | Right | Domain |
|---|---:|---:|---:|
|1|73|88|112|
|2|34|29|179|
|3|31|13|63|
|4|0|0|0|
|5|14|9|30|

The second pass uses 46 fractional bits and order 10 in place of 43 and 8. Each angular chart uses 48 steps in place of 40 and the regularized step is $1/24$ in place of $1/20$. Full counts including exclusions and integer sign margins are in the linked output. This completes the finite proof.

## 7. Comparison and limitations

The geometric requirement is that of [Hryniewicz and Salomão, §4, Definition 4.1](https://arxiv.org/pdf/1712.01925#page=19). They discuss Birkhoff's §19 and the issue of identifying the projection of a return-map fixed point. Their mass convention in that discussion puts the lunar limit at the other end of the parameter interval.

* [Hryniewicz and Salomão, Theorem 1.12](https://arxiv.org/pdf/1505.02713#page=8) treats regularized orbits in the convexity range. [Liu and Salomão, Theorem 1.1](https://arxiv.org/pdf/2611.09034#page=5) gives a Hopf link in each regularized component for small mass. Those conclusions alone do not verify the planar graph and collision conditions in §1.
* [Joung and van Koert, Theorems 1.1–1.2 and §3](https://arxiv.org/pdf/2407.19159) prove validated results in specified parameter boxes. The present proof uses reversibility, a compactified end and a transverse-flight cover reaching the first saddle from below.
* [Our earlier proof](https://github.com/DTitovAI/physics-commons-research/blob/85d8327d0e507e799c2779bc65b73f37852d7361/pc-2872/proof.md) supplies the scaling, angular equations and underlying interval routines. It covered the small-mass quantifier printed in PC-2872 and exhibited multiplicity on a small strip. This extension removes the small-mass restriction for existence only.
* The result concerns the projection around the **lighter** body (either at equality). The disk-like global surface of section conjecture, the heavier component at arbitrary mass ratio, uniqueness, persistence of a chosen family, stability and energies above the saddle lie outside the theorem. The historical motivation is Birkhoff's §19 as quoted and discussed by Hryniewicz and Salomão.

