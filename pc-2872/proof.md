# Simple direct lunar orbits at every subcritical energy

**Scope of this version.** Full solution for $0<\mu\le8\cdot10^{-6}$ and every subcritical energy. This answers the sufficiently-small-mass quantifier in the catalogue. The Earth–Moon mass fraction and the question for arbitrary mass ratios are outside the theorem in this submission.

## 1. Statement and strategy

Use the planar circular restricted three-body problem with unit distance, total mass, gravitational constant and angular speed. The primaries rotate counterclockwise. Write $\mu$ for the smaller mass, $M=1-\mu$, and $E_1$ for the Hamiltonian value at the collinear equilibrium between the primaries.

**Theorem.** For every $0<\mu\le 8\cdot 10^{-6}$ and every $E<E_1$, there is a collision-free periodic orbit in the bounded Hill component of the smaller primary whose rotating position is a smooth simple closed curve about that primary with winding number $+1$. The orbit is symmetric about the line of centers and its polar angle increases strictly. On the subcritical interval of energies specified by $0.16\le s\le0.1605$ in (2), there are at least three such orbits, distinct even as planar curves.

This is a computer-assisted proof. Its finite part is the integer interval calculation in [certificate.cpp](certificate.cpp), specified in §5. The proof uses the exact attraction of the distant primary throughout. It treats the whole energy range by compactifying it at the Kepler end. A component of the eccentricity vector vanishes there for every starting radius at a half turn. Dividing that component by the small frequency parameter **in the equations** gives a useful shooting function even at the endpoint. Two overlapping sign brackets change orientation. No assumption of nondegenerate continuation through the change is needed.

## 2. Putting all energies on one interval

In the rotating barycentric plane put the large mass at $(-\mu,0)$ and the small one at $(M,0)$. Let $e=(1,0)$, and let $J$ be counterclockwise rotation through a right angle. With $q$ the displacement from the small mass in these axes, the equation and integral in the original time $t$ are

$$
q_{tt}+2Jq_t=q-\frac{\mu q}{|q|^3}
   +M\left(e-\frac{e+q}{|e+q|^3}\right),
\qquad
E=\tfrac12|q_t|^2-\tfrac12|Me+q|^2
   -\frac{\mu}{|q|}-\frac M{|e+q|}.                              \tag{1}
$$

Put $\delta=\mu^{1/3}\le1/50$, $E_0=-M-M^2/2$. We choose $a=s^{2/3}$ by

$$
\frac{E_0-E}{\delta^2}=C(s)=\frac{1/2+s}{s^{2/3}}.              \tag{2}
$$

To check the range, set $q=-\delta u e$ between the primaries, with zero rotating velocity. The right scale for $E_0-E$ gives

$$
C_1=\frac{E_0-E_1}{\delta^2}
=\min_{0<u<1/\delta}\left(\frac1u+\frac{u^2}{2}
                         +\frac{Mu^2}{1-\delta u}\right).
$$

Indeed the function is strictly convex, diverges at both ends, and its stationary point gives the collinear equilibrium by (1). Bounding the last denominator by one for the lower bound and testing $u=2/3$ for the upper bound gives

$$
2.15 < \tfrac32(1+2M)^{1/3}\ \le C_1
\ \le \tfrac32+\tfrac49\left(\tfrac12+\tfrac{75}{74}\right)<2.18.
$$

Now $C$ decreases strictly on $(0,1)$ from infinity, $C(0.18)<2.14$ and $C(0.1605)>2.23$ (cube the inequalities). Each subcritical energy therefore has a unique parameter in $(0,0.18)$, and the entire claimed three-orbit interval is subcritical.

Set $\rho=\delta a$, $q=\rho x$, $t=s\tau$, and write a dot for $d/d\tau$. We have $\rho^3=\mu s^2$, $a<0.32$, $\rho\le0.0064$. Use polar coordinates $x=r(c,b)$, $c=\cos\theta$, $b=\sin\theta$. Define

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

## 3. A nonsingular shooting function

Start with $\theta=0,\ r=R,\ w=0$, positive rotating angular velocity. At the positive ray $|e+q|=1+\rho R$. After subtracting $E_0$ and multiplying the energy in (1) by $a/\delta^2$, its value is $-1/2-s$. Equivalently,

$$
\tfrac12(R\dot\theta)^2-\frac1R
 -\frac{s^2 R^2}{2}\left(1+\frac{2M}{1+\rho R}\right)=-\tfrac12-s.
$$

Hence, with $B=1+2M/(1+\rho R)$, $p=sR^2$, put

$$
v=\sqrt{R(2-R)-2p+Bp^2},\qquad h(0)=v+p.                         \tag{5}
$$

Here $v=R^2\dot\theta(0)$. It is positive on the boxes below, as also checked in the program. For example $R(2-R)\ge 0.8976$ while $2p\le 0.36(1.23)^2$. The ray from the small primary up to this start belongs to its allowed component. In the same scaled units the effective potential on that ray for $0<r\le R$ is at most $-1/r\le-1/1.23<-0.68$. The scaled energy is at least $-0.68$.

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

## 4. The finite lemma and conclusion

**Interval lemma.** Take $0\le\rho\le 64/10000$ and $1-8/10^6\le M\le1$ independently. In each of the following closed rectangles the solution of (6) and (7) exists through $\theta=\pi$. Throughout the half turn $h,g,1-sD$ are each strictly greater than $1/4$ and $r<1.45$. The last two columns give strict bounds for $\mathcal S$ at the endpoints in $R$.

| $s$ | $R$ | left | right |
|---|---|---|---|
| $[0,321/2000]$ | $[0.68,1.23]$ | $<-10^{-4}$ | $>10^{-4}$ |
| $[0.16,0.18]$ | $[0.85,1.08]$ | $>10^{-4}$ | $<-10^{-4}$ |

The proof of the lemma is in §5. Given $\mu,E$ as in the theorem, take the physical $s,\rho,M$ from §2 and the appropriate row. All radii in that row lead to a regular half turn. In particular $r=h^2/g>0$, $W\ge1-\rho r>0.99$, and $\dot\theta=(1-sD)/D>0$. The solution is continuous as a function of $R$ by smooth dependence, so a zero of $\mathcal S$ lies strictly between the endpoints. Equation (8) gives $w=0$ there at the opposite ray.

Reflection in the line of centers reverses time in (1). In detail, if $S=\operatorname{diag}(1,-1)$ then $SJ=-JS$, and $q(t)\mapsto Sq(-t)$ takes solutions to solutions. Both endpoint positions lie on the axis with perpendicular velocity. Reflecting the segment backwards about the second endpoint in time therefore extends it to a full solution returning to the initial position and velocity. The elapsed half-time is finite since $Q$ is continuous on the compact arc. On the reflected half the angle continues to increase from $\pi$ to $2\pi$. Thus the curve is a positive radial graph, simple and collision-free. It stays in the indicated component by continuity from its start. This proves the assertion for every subcritical energy, without a lower energy cutoff.

On the overlap the entire radius range from $0.68$ to $1.23$ is admissible by the first row. At the four ordered radii $0.68,0.85,1.08,1.23$ the signs are $-,+,-,+$. The three disjoint open intervals therefore supply three orbits. Each oriented graph crosses the positive ray just once per revolution, so these are distinct curves.

**Example.** For $\mu=8\cdot10^{-6}$ and $s=641/4000$, the extra six sign tests at the end of the certificate isolate at least one start in each of

$$
(0.72631,0.72635),\qquad (1.00612,1.00616),\qquad (1.14053,1.14057).
$$

These are radii in units $\rho$. Cubing the rational bounds on $\rho$ in the program brackets $\mu s^2$ exactly. No uniqueness or dynamical stability assertion is made.

## 5. Proof of the interval lemma

The finite computation and this section together prove the lemma. All tests can be reproduced by compiling the single file [certificate.cpp](certificate.cpp) as in the [README](README.md). There are no external tables. Numerical approximations in the separate Cartesian diagnostic play no role here.

### 5.1 Rational parametrization of the entire half turn

Use two charts. In the first $\theta=2\arctan t$ for $t$ from 0 to 1, in the second $\theta=\pi-2\arctan t$ for $t$ from 1 to 0. The local letter $t$ here denotes a chart coordinate only. Use $N$ equal steps per chart, and local variable $\xi\in[0,1]$ on each step. With $\sigma=+1$ then $-1$, $t=t_0+\sigma\xi/N$, and
$$
c=\sigma\left(\frac{2}{1+t^2}-1\right),\quad
b=\frac{2t}{1+t^2},\quad H=\frac{d\theta}{d\xi}=\frac{2}{N(1+t^2)}.
$$

The ODE on the unit step is (6) multiplied by $H$. The function `chart` produces normalized Taylor coefficients (derivatives divided by factorials) through degree $P-1$ of these three rational functions. It uses the left $t_0$ for the point jets and the whole segment in $t$ for the remainder jets. There is no rounding of $\pi$.

### 5.2 Inclusion arithmetic

Type `I` encloses reals by closed intervals with integer endpoints divided by $K=2^{\mathrm{bits}}$. The scale is fixed for the entire run. Addition, subtraction and sign changes use endpoints. For products the extremal endpoint products are rounded down and up after division by $K$. Arithmetic right shift in C++20 implements the floor, adding $K-1$ before shifting implements the ceiling. For a positive denominator $[l,u]/K$ the reciprocal has integer endpoints $\lfloor K^2/u\rfloor,\lceil K^2/l\rceil$. The integer square root of $xK$ is bracketed by binary search between $0$ and $3K$ after checking $0\le x\le5K$. The upper endpoint uses one extra unit. Rational constants are enclosed by floor and ceiling division.

Every stored interval endpoint has magnitude at most $2^{59}$. Sums, differences, inflation and the bisection comparisons fit in signed 64 bits. Products of endpoints use signed 128 bits and have magnitude at most $2^{118}$ before rounding. Conversions back from wide products and reciprocals are guarded. The additional static comparison for the example uses integers at most $10^{36}<2^{127}$. Invalid domains and overlarge intervals reject the attempted integration.

For efficiency, `A` encloses a function of three independent normalized inputs $\eta_i\in[-1,1]$ by
$$
x\in x_0+\sum_{i=1}^3 x_i\eta_i + d_x
$$
with **interval** coefficients and interval remainder. The same inputs are used at every step for $s,R,\rho$. The mass $M$ is a plain interval. Each input box is centered at its rounded-down midpoint with radius large enough to include both ends. Write $u=x-x_0$, enclosed by `dev`, which adds $d_x$ to the symmetric hulls of the three linear terms.

* For a product $xy$, retain the constant and linear terms, enclosing the rest by $x_0d_y+y_0d_x+u(y-y_0)$.
* For inversion use $1/x=1/x_0-u/x_0^2+u^2/(x_0^2 x)$.
* For a square root put $q=u/(\sqrt{x}+\sqrt{x_0})$. Then $\sqrt{x}=\sqrt{x_0}+(u-q^2)/(2\sqrt{x_0})$.

In the last two identities, the linear part of $u$ goes into the linear coefficients and its remainder is included in the new remainder. All expressions are evaluated by inclusion. The identities hold pointwise for any allowed parameters, even when intervals are reused.

### 5.3 Enclosing a step

Let $X_0$ be the plain interval hull of the incoming state. The step routine requires a box $\mathcal B$ on which the denominators stay positive, $W^2>0$, and
$$
 X_0+[0,1]\ \mathcal F([0,1],\mathcal B)
 \ \subset\ \operatorname{int}\mathcal B,                       \tag{9}
$$
where $\mathcal F$ denotes the right hand side in $\xi$, with the entire parameter box understood. This uses degree one of the wide state jet. The search enlarges boxes until the strict inclusion passes or the attempt fails. For each actual initial point a first exit would contradict the integrated equation and (9). Smoothness on a neighborhood of the compact box gives continuation up to the end. The checks on $h,g,1-sD,r$ use this same whole-step box.

For any two series, `prod` evaluates the coefficient $\sum_{j=0}^i a_jb_{i-j}$. Division $y=x/z$ uses
$y_i=(x_i-\sum_{j=1}^i z_j y_{i-j})/z_0$.
The square root $W^2=U$ uses
$W_i=(U_i-\sum_{j=1}^{i-1}W_j W_{i-j})/(2W_0)$ for positive $i$.
In `Flow::next`, `a,z,h` store $A,Z,h$, `T1` is $T$, `fc,gc` store $TF,TG$, and `n,j,k` store the three right sides of (6). The state coefficient at degree $i+1$ is the degree $i$ coefficient of the product with $H$, divided by $i+1$. These recurrences are just differentiated identities and require no convergence assumption on an infinite series.

Compute the state coefficients through degree $P-1$ at the left endpoint in affine arithmetic. Separately enclose its degree $P$ coefficient at **any** intermediate point, starting at $\mathcal B$ with wide chart coefficients in ordinary interval arithmetic. Taylor's theorem, component by component at $\xi=1$, encloses the endpoint by the sum of the former coefficients plus the latter interval. It is safe to put the latter entirely in the affine remainder. Induction over the $2N$ steps proves the enclosure at the opposite ray.

### 5.4 Cover and reproducible totals

`cover` starts at the full closed parameter box. Each unsuccessful attempt is split into two closed boxes sharing the midpoint in one input. Both calls must return successfully. Exceeding the recursion limit terminates the program with failure. The four endpoint calls require the indicated sign with margin $>1/10000$. The two whole-rectangle calls require successful integration and the geometry checks for every $R$, with no sign condition. Here are the successful leaf counts, in execution order.

| Check | $P=8,N=40$, 43 bits | $P=10,N=48$, 46 bits |
|---|---:|---:|
| Wide left | 9 | 9 |
| Wide right | 12 | 12 |
| Narrow left | 5 | 5 |
| Narrow right | 11 | 11 |
| Wide domain | 133 | 133 |
| Narrow domain | 24 | 24 |

On the first run the smallest lower numerator over all four signed endpoint tests was $5509094981$ in units $2^{-43}$, greater than $0.0006$ after scaling. The six extra point tests for the example require only strict signs. The complete integer outputs for both runs are in [checks.txt](checks.txt). Either run suffices. This proves the finite lemma.

## 6. Scope and relation to earlier results

The geometric requirement is that of [Hryniewicz and Salomão, §4, Definition 4.1](https://arxiv.org/pdf/1712.01925#page=19). They discuss Birkhoff's §19 and the issue of identifying the projection of a return-map fixed point. Their mass convention in that discussion puts the lunar limit at the other end of the parameter interval.

* [Hryniewicz and Salomão, Theorem 1.12](https://arxiv.org/pdf/1505.02713#page=8) treats regularized orbits in the convexity range. [Liu and Salomão, Theorem 1.1](https://arxiv.org/pdf/2611.09034#page=5) gives a Hopf link in each regularized component for small mass. Those conclusions alone do not verify the planar graph and collision conditions in §1.
* [Kandel, arXiv:2612.30195, Theorems A and C](https://arxiv.org/pdf/2612.30195#page=2) and [Liu and Salomão, arXiv:2612.32098, Theorem 1.1](https://arxiv.org/pdf/2612.32098#page=1) establish dynamical convexity and disk-like global sections with retrograde binding on both regularized components for every mass ratio and every subcritical energy. For the symmetric orbit in [Kandel, Corollary E(1)](https://arxiv.org/pdf/2612.30195#page=3), the term “direct” is topological ([Remark 3.19](https://arxiv.org/pdf/2612.30195#page=23)), leaving open the collision avoidance and single planar turn that §1 proves here for the lighter primary in the stated small-mass range.
* Write $\eta$ for the mass parameter of [Joung and van Koert, arXiv:2407.19159v3](https://arxiv.org/pdf/2407.19159v3). They use $H=-c$ and test direct motion in sidereal coordinates about the body of mass $1-\eta$ ([Definition 2.1](https://arxiv.org/pdf/2407.19159v3#page=4)). For symmetric direct orbits [Theorem 1.1](https://arxiv.org/pdf/2407.19159v3#page=2) covers $0.1\le\eta\le0.5$ from the first critical $c$ through $2.1$ inclusive. [Theorem 3.1(2)](https://arxiv.org/pdf/2407.19159v3#page=12) also covers $(\eta,c)\in[0,0.9]\times[2.1,2.1+10^{-5}]$ and $[0,10^{-4}]\times[1.52,2.1]$. [Theorem 1.2](https://arxiv.org/pdf/2407.19159v3#page=2) adds action and index information for $[0,0.5]\times[2.1,2.1+10^{-6}]$. Matching their [chosen component](https://arxiv.org/pdf/2407.19159v3#page=6) to ours requires $\eta=1-\mu\in[0.999992,1)$, outside those boxes. We cover every $c=-E>-E_1(\mu)$ about that lighter body, with winding $+1$ measured in the rotating frame.
* The conclusion is for the small-mass quantifier of [PC-2872](https://openrsi.foundation/openrsi-physics/commons/p/PC-002872/). It leaves the unrestricted mass question, the stability of the curves and identification of a particular regularized fixed point outside its scope. The value $8\cdot10^{-6}$ is a sufficient bound.
