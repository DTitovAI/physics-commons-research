# A sharp global separation bound for five Kerr diameters

Denis Titov · PC-91426 · proposed solution for review

## 1. Statement

Use the definitions of [Physics Commons PC-91426](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91426), proposed by X. Zhang and Z. Cui in [#14111](https://github.com/OpenRSI-Foundation/physics-commons/issues/14111). Their [note, §§2–6](https://github.com/DelicateNorman/kerr-five-diameters/blob/c682a678155b89e2e2f3b35845405de6db55d426/proof.pdf) establishes the sharp constant for sufficiently small minimum projected spin. I use their profile and Taylor coefficients. I obtain the inequality throughout the open physical domain, by transporting *squared projections* between different inclinations. This is a computer-assisted proof. The interval calculation is part of the proof.

For $d\ge0,\ 0\le p<1-d$, define
$$
 T(r)=\sqrt{r(r^2-d)},\quad N(r)=r^2(r-3)+d(r+1),\quad U(r)=N(r)/(2T(r)).
$$
Let $r(u)$ be the specified root of $U(r)=u$ in $(1,4)$,
$h(u)=r(u)(r(u)^2+d)/T(r(u))$ and
$$
 W_d(p)=\frac{h(\sqrt p)+h(-\sqrt p)}{2h(0)},\qquad f(d,p)=-\log W_d(p).
$$
Write $\langle\cdot\rangle$ for the average over the five labelled points $t_j=2\pi j/5$, and $\|z\|^2=\langle z^2\rangle$ for real data. For $P=b^2,\ \beta=2\psi$, the squared projections are
$x_j=P(1+\cos(t_j-\beta))/2$. Put $S=\langle W_d(x)\rangle,\ Y=W_d(x)/S$. This divides by the model's own mean as required.

**Theorem.** For any two models $H,L$ with $d_H\ge d_L$, setting $P=b_H^2,\ Q=b_L^2,\ \Delta=d_H-d_L$,
$$
 \|Y_H-Y_L\|\ge k\min(P,Q)^2\Delta,\qquad k=\frac7{13122\sqrt2}.
$$
This concerns the ideal limiting curve. No absolute width, calibrated angle or astrometric centre is required. The proof below uses a scalar derivative certificate (§§6–7), a shape comparison valid for finite changes of $d$ (§§3–4), and an ordering argument (§5).

## 2. Scalar estimates

In this section primes mean $p$ derivatives. Define
$$
 B=1/f_p,\quad A=f_d/f_p,\quad B_0=B(d,0),\quad a=A'(d,0),\quad b_0=B'(d,0),\qquad c_0=112/729.
$$
Here $f_d$ is a partial derivative. The index $d$ on $W_d$ is a parameter. Use continuous limits at zero. The following are the scalar facts needed:
$$
\begin{gathered}
 A(0)=0,\quad 11/2<B_0\le18,\quad B>0,\quad b_0<-1,\quad B''<0,\\
 A''\ge c_0(1+13p/10+13p^2/10),\qquad (A+B/20)''>0, \tag{1}\\
 0\le A-ap\le (74/1000)B_0p,\qquad A+B/20\le1,\\
 A(p)/p+B_0/48\le4(a+(1-d)b_0/48)\quad(p>0). \tag{2}
\end{gathered}
$$
The suppressed parameter is the same in each line. In particular $B/W_d$ is decreasing, since its derivative is $(B'+1)/W_d$. Inverting $W_d$ on its range costs at most 18 in Lipschitz norm. Extend this inverse to smaller positive arguments by the constant $1-d$. Call it $I_d$. All inversions below have arguments in $(0,1]$.

For $c\ge0$, $J_c(x)=I_d(e^{-c}W_d(x))$ is increasing in the weak sense, concave, and $J_c(x)-x$ is nonnegative and decreasing. Indeed before the cap this map flows with velocity $B$, so its derivative is $B(J_c(x))/B(x)\le1$ and its second derivative has the sign of $B'(J_c(x))-B'(x)$. At the cap the derivative drops to zero or meets zero continuously.

## 3. Two linear tests

Let $z=\cos(t-\beta)$, $w=\cos(2(t-\beta))$, and define
$$
 {\cal W}g=\langle wg\rangle,\qquad
 L_\gamma g=\langle(1-2\cos(t-\gamma))g\rangle .
$$
Their norms are $1/\sqrt2,\sqrt3$. For $x=P(1+z)/2$,
$L_\gamma x=P(1-\cos(\beta-\gamma))/2$, and $\mathcal W$ kills every constant and first harmonic, in every orientation. The average negative part of the weight of $L_\gamma$ is at most $1/4$. There are at most two negative entries. One contributes at most $1/5$ and two contribute at most $(4\cos(\pi/5)-2)/5$ together.

For convex $g$ on $[0,P]$, $\mathcal W g(x)\ge0$. Subtract the line through the two points with $z=\pm1/\sqrt2$. The residual has the sign of $w=2z^2-1$ wherever it is nonzero. A second useful inequality is $L_\beta g(x)\le0$ for convex $g$ with $g(0)=0$. Subtract the line through zero and the value at $3P/4$. The residual and $1-2z$ have opposite signs.

Discrete orthogonality, including the alias of frequency three, gives
$$
 \mathcal W x^2=P^2/16,\quad
 \frac{\mathcal W x^3}{\mathcal W x^2}=P\frac{6+\cos5\beta}{4},\quad
 \frac{\mathcal W x^4}{\mathcal W x^2}=P^2\frac{28+8\cos5\beta}{16}.
 \tag{3}
$$

## 4. A flow and its upper barrier

Write $d=d_H-s$, $0\le s\le\Delta$. For a constant $\alpha\in[0,1/48]$ first solve from $P_0=P$
$$
 \dot P_s=A(d,P_s)+\alpha P_s B(d,P_s).
$$
With this same time-dependent $c_s=\alpha P_s$ transport all $0\le u\le P$ by
$$
 G_0(u)=u,\qquad \dot G_s(u)=V_s(G_s(u)),\qquad V_s=A(d,\cdot)+c_s B(d,\cdot).
$$
The top trajectory is $G_s(P)=P_s$. Both velocities are between zero and one by (1)–(2), so the strict initial gap to $1-d$ persists. Standard scalar flow theory applies on this compact interior strip with smooth extension at zero. The endpoint scale $C_\alpha=\int_0^\Delta c_s\,ds$ varies continuously from zero to $C_{1/48}$. Direct differentiation gives
$$
 W_{d_L}(G_\Delta(u))=e^{-C_\alpha}W_{d_H}(u). \tag{4}
$$

Set $m_s=a+c_s b_0$. By (1)–(2),
$$
 V_s'\ge m_s\ge\dot P_s/(4P_s)>0,\qquad
 V_s''\ge (1-20c_s) A''.
$$
Thus $G_s$ is convex by the twice differentiated flow equation, $G_s(u)\ge u$ and $G_s'(u)\ge(P_s/P)^{1/4}$. Here derivatives of $G_s$ are with respect to the initial scalar $u$ at fixed top trajectory. Consequently
$$
 (\dot G_s)''(u)\ge c_0(1-5P_s/12)\sqrt{P_s/P}\,(1+13u/10+13u^2/10).
$$
Subtract the corresponding double primitive and use convexity in §3. By (3),
$$
 {\cal W}\dot G_s(x)\ge \frac{c_0P^2}{32}
 (1-5P_s/12)\sqrt{P_s/P}\,(1+13P/24+13P^2/48).
$$
The product after the fraction is at least one. Minimize $(1-5t/12)\sqrt{t/P}$ on $[P,1]$ at an endpoint. At $P$ multiply out and use $P^3\le P$. At 1 use $\sqrt P\le(1+P)/2$ and the positive quadratic $48-106P+91P^2$. Integration gives
$$
 {\cal W}G_\Delta(x)\ge c_0P^2\Delta/32. \tag{5}
$$

For the upper barrier $\alpha=1/48$, subtract the tangent $c_s B_0+m_s u$ from $V_s(u)$. The residual is nonnegative by convexity and at most $(74/1000)B_0 P_s$ by (2) and concavity of $B$. Hence for every $\gamma$,
$$
 \frac{d}{ds} L_\gamma G_s(x)
 \ge m_s L_\gamma G_s(x)+(1/48-74/4000) B_0 P_s .
$$
The initial value is nonnegative. Since $(1/48-74/4000)(11/2)>18\sqrt3\,k$,
$$
 L_\gamma G_\Delta(x)>18\sqrt3\,k P\Delta\qquad(\Delta>0). \tag{6}
$$

## 5. Independent angles and independent means

Assume for contradiction $\Delta>0$ and $\varepsilon=\|Y_H-Y_L\|<k\min(P,Q)^2\Delta$. Write $\gamma=\beta_L,\ \beta=\beta_H$, $x'=Q(1+\cos(t-\gamma))/2$, and let $\delta\in[0,\pi]$ be the angle between $\beta,\gamma$.

First $\delta<\pi/3$. Otherwise take a multiple of $\pi/5$ nearest the midpoint of the shorter angle arc. It bisects a pair of distinct sampling points, with half separation (on the arc through that bisector) having sine at least $\sin(\pi/5)$. The directions $\beta,\gamma$ lie on opposite sides, each at distance between $\pi/15$ and $3\pi/5$. Thus the order of these two data is reversed, with each squared-projection difference at least $\min(P,Q)\sin(\pi/15)\sin(\pi/5)$. For the corresponding normalized widths this loses at most a factor 18 since the means are at most one. Even one such contrast exceeds $\sqrt{10}\varepsilon$, an upper bound on the difference between contrasts, a contradiction.

Two ordering observations will be used:

* When $\delta<\pi/3$, $L_\gamma$ is nonnegative on any nonnegative decreasing function of $x$, and likewise with the two models interchanged. Check indicators of bottom sets of the ordered $x$. For any proper nonempty such set, the corresponding unit vectors are consecutive with mean direction at most $\pi/5$ away from $\beta+\pi$. This follows by taking the consecutive points closest to $\beta+\pi$, with either choice at a tie. Their mean component toward $\gamma$ is at most $\cos(7\pi/15)<1/2$. The full set has mean vector zero.
* When $\delta<\pi/20$, $\mathcal W$ is nonpositive on any concave function of $x'$. In descending order of $x'$, the nearest and farthest angles from $\gamma$ give positive $w$, and the middle angle gives negative $w$. Indeed their respective distances are in $[0,\pi/5]$, $[4\pi/5,\pi]$, $[2\pi/5,3\pi/5]$ before a displacement of at most $\pi/20$. The signs thus have one central negative block, ignoring zeros. Since $\mathcal W$ kills affine functions of $x'$, subtract a secant separating the two sign changes as in §3. At tied nodes take limits from generic orientations.

Put $C_*=\log(S_H/S_L)$.

**Intermediate scale.** For $0\le C_*\le C_{1/48}$ choose $\alpha$ with $C_\alpha=C_*$. By (4) and the inverse Lipschitz bound, $\|G_\Delta(x)-x'\|\le18 S_L\varepsilon$. Apply (5) and $\mathcal W x'=0$. Since $\sqrt2 c_0/(32\cdot18)=k$, this contradicts the assumed error.

**Scale above the barrier.** Take the top barrier and apply $J_{C_*-C_{1/48}}$ at $d_L$ to its output. Again the distance to $x'$ is at most $18 S_L\varepsilon$, also if the inverse clips. The increment is nonnegative decreasing in $x$. Hence (6) remains true by the first observation. Since $L_\gamma x'=0$, this is impossible.

**Negative scale.** Take $\alpha=0$ and $y=J_{-C_*}(x')$ at $d_L$. Then $\|G_\Delta(x)-y\|\le18S_H\varepsilon$. By §3, $L_\beta G_\Delta(x)\le0$ since $G_\Delta(0)=0$. The first observation gives $L_\beta y\ge L_\beta x'=Q(1-\cos\delta)/2$. It follows that
$$
 1-\cos\delta \le 36\sqrt3\,\varepsilon/Q
 <36\sqrt3\, k P\Delta\le9\sqrt3\,k<1-\cos(\pi/20),
$$
using $P\Delta\le(1-d_H)d_H\le1/4$. The second observation gives $\mathcal W y\le0$. Now (5) yields the same contradiction as in the intermediate case. These elementary trigonometric comparisons also follow from $3<\pi<22/7$ and the first alternating Taylor bounds at the small angles. This proves the theorem, subject to the scalar certificate.

## 6. Derivation of the certificate

The rest of the proof specifies the universal sign tests performed by [check.cpp](check.cpp). It does not use a grid of model pairs. Let $R=r(0)$ and $\rho=1/((R^2+d)(R-1))$. Direct differentiation gives
$$
 d=R^2(3-R)/(R+1),\quad 1+\sqrt2<R\le3,\quad
 U_r=\frac{(r-1)[3(r^2-d)^2-4d^2]}{4T^3}.
$$
As $U(1)=-\sqrt{1-d}$ and $U(4)\ge\sqrt{1-d}$, the root is on the increasing branch. In particular $3(r^2-d)^2-4d^2>0$ there. Differentiating $h=(2ru+2T)/(r-1)$ at fixed $d$ or fixed $u$, using stationarity in $r$, gives
$h_u=2r/(r-1)$ and $h_d=-r/(T(r-1))$. Hence $W$ is positive and strictly decreasing for positive $p$, with smooth extension at zero by evenness.

Write $x=r(-\sqrt p),\,y=r(\sqrt p)$ (local scalar variables in this section), $m=(y+x)/2,\ v=(y-x)^2/4,\ t=m^2-v,\ D=t-2m+1,\ M=(t+d)^2-4dm^2$. Thus $M=(x^2-d)(y^2-d)$ and $D=(x-1)(y-1)$. Put
$$
 H=3m^2-6m+d+v,\quad E=m^2(m-3)+d(m+1)+3(m-1)v.
$$
The identities used by the code are
$$
 \begin{aligned}
 B&=D(H/2+d+2d^2(1-d-D)/M),\\
 A&=1-2mdD/M-\rho B,\\
 F&=3m^2-12m+9+v+d(3+1/t)-4d((1+d)(t+d)-4dm)/M=0,\\
 p&=EH/[2(3m^2+v-d)].
 \end{aligned} \tag{7}
$$
For the first two substitute the derivatives of $h$ into $B=\sqrt p D(h_++h_-)/(y-x)$ and $A=-B(\rho+(h_{+,d}+h_{-,d})/(h_++h_-))$, where $\pm$ refers to evaluation at $\pm\sqrt p$. Use $N/(r^2-d)=r-3+2d(r-1)/(r^2-d)$. The third line is the divided difference of $N^2/T^2$ between $x$ and $y$, equal to zero. The last follows by differencing $N^2=4pT^2$ before division. All identities at coincident radii are limits.

At zero the Zhang–Cui expansion (§3 of their note) reads $W=1-Cp+K C^2 p^2+O(p^3)$, where
$$
 C=\frac{R+1}{2R(R-1)(R^2-3)},\quad
 2K=\frac{-11R^6+28R^5-5R^4-40R^3+15R^2+12R+9}{(R^2-3)^3}.
$$
These expressions can also be obtained by differentiating $h_u$ successively with $U_r^{-1}\partial_r$ at $R$. Therefore $B_0=1/C$, $b_0=2K-1$, $a=\partial_d\log C$, $A''(0)=-2C\partial_d K$. The formula for $a$ in the program uses $d_R=-2R(R^2-3)/(R+1)^2$. We have $C\ge1/18$ by monotonicity and $-\partial_d K\ge112/81$ by the positive-coefficient test in that same §3. Explicitly $81R(R^2-3)^5(-\partial_d K-112/81)/(3-R)$ has descending coefficients in $R-2$ equal to
$112,2576,25536,143703,509217,1195815,1919049,2141829,1637139,776429,171091$.
Thus $A''(0)\ge c_0$.

Set $w=\sqrt{1-d}$. At $p=w^2$ the limiting radii are
$$
 x_*=\max(1,1-w+\sqrt{2(1-w)}),\qquad y_*=1+w+\sqrt{2(1+w)} .
$$
Indeed $N^2-4w^2T^2$ factors as $(r-1)^2$ times the two quadratics $(r-1\pm w)^2-2(1\mp w)$. Select the outer crossing on each monotone branch. Thus $x_*\le x\le R\le y\le y_*$. The routine labelled edge encloses the zero-ray constants including $\rho>1/20$, implying $A+B/20\le1$ by (7). For $w>0.03$ it also tests (2) for the largest quotient $A(p)/p$ using $(x_*,y_*)$, since convexity makes the quotient increasing. For small $w$ it instead uses $a>2$, $A'<2.3$ on $w\le1/32$ (checked in the regular chart), and $B_0>11/2$. The two treatments overlap.

## 7. How the interval calculation verifies (1)

The cover starts at $0\le w\le1,1\le x\le3$, subdividing into closed rectangles. The routine base brackets $R$ at each end of the $w$ interval by the sign of $N$ on $[2.4,3]$ and uses monotonicity. The interval for $x$ is clipped by the endpoint formulas. The bracket for $y$ starts at the bounds from $R,y_*$ and shrinks only by strict comparisons with $-U(x)$, using that $U$ increases on $[2.4,4]$ for the entire parameter range. No correctness depends on how many bisections are done. The endpoints with $d=1$ only serve to enclose limits.

**Regular chart.** Polynomial jets store coefficients through degree three in an increment in $v$. First compute the partial $F_m$ by setting the linear coefficient of $m$ to one at constant $v$. Check $F_m>0$. Then set the linear coefficient of $v$ to one. At successive orders $i=1,2,3$ set the unknown coefficient of $m$ to minus the current coefficient of $F$ divided by $F_m$. This is implicit differentiation of (7). The code checks $w_1=p_v>0$. For any $g$, set $T_g=g_{vv}w_1-g_v p_{vv}=w_1^3g_{pp}$. Check $T_B<0$ and $T_{A+B/20}>0$. With $k_0(p)=c_0(1+13p/10+13p^2/10)$ form
$$
 L=T_A-k_0(p)w_1^3 .
$$
Check either $L>0$ or $L_v>0$. The latter uses
$A_{vvv}w_1-A_v p_{vvv}-k_0'(p)w_1^4-3k_0(p)w_1^2p_{vv}$.
This alternative is sufficient. At fixed $d$, $L$ starts nonnegative by §6. On any interval where it were negative, it would be strictly increasing in $p$ there and could not enter from a nonnegative left endpoint. The other chart proves strict positivity of $A_{pp}-k_0$ directly.

**Left chart.** Close to $x=1$ the derivative of $p$ can approach zero. Write $Q(r)=3(r^2-d)^2-4d^2$ and $j(r)=N(r)/T(r)^4$. Then $4p_x=(x-1)Q(x)j(x)$ and $4p=(N/T)^2$. Differentiating this last expression at $y$ as well gives the first two coefficients of $y(x)$ in the routine left_edge. For $g=A,A+B/20$ the program verifies $g_x<0$ and
$$
 (x-1)(g_{xx}-k_g p_x^2)-(1+(x-1)j'/j)g_x>0,
$$
where $k_g=k_0$ for $A$ and zero otherwise. It verifies the reversed signs for $B$ with $k_g=0$. Subtracting $(x-1)Q'g_x/Q$ only improves these inequalities. The resulting left side is $(x-1)p_x^2(g_{pp}-k_g)$, as required. The proof concerns $x>1$ and $p>0$ so no division at the degenerate corner is needed.

**Arithmetic.** The [driver](check.py) checks the low-degree polynomial identity and the numerical margins with integers and fractions. For the cover use round-to-nearest IEEE binary64, no contraction or fast math, gradual underflow and correctly rounded basic operations and square root. In the first run of type I, each computed lower or upper endpoint $z$ is moved out by $2^{-50}|z|$ and an absolute $2^{-900}$. This encloses one rounding error: the relative increment is eight unit roundoffs, with at most one unit roundoff lost at each of the two additions. Below the normal range the absolute pad dominates subnormal spacing. Endpoint negation, max and min require no rounding. Subdivision points are shared and need not be exact midpoints. Comparisons to choose a chart or stop a bisection do not assert a sign at an untested point.

To limit repeated-variable overestimation the auxiliary type F represents
$z+\sum_{i=0}^3 a_i \xi_i+e$, $|\xi_i|\le1$, with interval coefficients and interval remainder. In the regular chart the four inputs are $m,v,d,\rho$, in the left chart $x,y,d,\rho$. Each initial radius is rounded outward from the chosen centre. For multiplication retain the centre product and both linear terms. Include the product of the two full deviations and the centres times opposite remainders in the new remainder. For inversion with full deviation $t=\sum a_i\xi_i+e$, use
$$
 (z+t)^{-1}=z^{-1}-z^{-2}\sum a_i\xi_i + z^{-2}(t^2/(z+t)-e).
$$
All these operations use type I including the linear coefficients. A denominator interval containing zero forces subdivision. Failure of a chart, an invalid range, or an unresolved sign is never counted as a successful cell. A depth failure terminates without PASS. The driver repeats the cover with rounding out by one adjacent floating-point value via nextafter, different initial partitions, the other first subdivision axis and a different chart switch. Each run separately has to certify the entire domain. They share the formulas and are an internal cross-check. The extra 392 rational evaluations of (7) check algebraic consistency and play no part in domain coverage. See the [run report](check.txt).
