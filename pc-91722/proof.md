# The square maximizes the first attractive Robin eigenvalue among simple quadrilaterals

Denis Titov · PC-91722 · Proposed proof with an integer interval certificate

**Theorem.** Let $Q$ be the interior of a simple planar quadrilateral of area one. For every $\beta>0$, with the outward convention $\partial_n u=\beta u$,
$$
 E_\beta(Q)\le E_\beta((0,1)^2).
$$
The comparison is strict except for squares. Scaling gives the fixed-area version.

This addresses the four-sided attractive case of Question 2 of [Clutterbuck and Larsen-Scott](https://arxiv.org/abs/2309.06446), with $\alpha=-\beta$. Their Theorems 1–3 give local, fixed-competitor asymptotic and far-competitor results. [Laugesen](https://arxiv.org/abs/1905.07658) treats rectangles. We need a particular *trial function* inequality even on rectangles. No shape derivative theorem or assumption of a maximizing polygon is used here.

The argument first removes concave shapes. For convex shapes it compares the **same physical product function** on the quadrilateral, a trapezoid, and a rectangle. The comparison error consists of two endpoint terms and a signed integral. The actual lengths of two sloping sides pay for the adverse part of that integral. Only a pair of three-variable inequalities on a bounded box requires a finite computation. The accompanying [check.py](check.py) is part of the proof.

## 1. Two preliminary exclusions

Determine $k>0$ uniquely by
$$
 T=\tanh(k/2),\qquad \beta=kT,\qquad s=\sqrt2 k.
$$
The positive ground state on the centered unit square is $\cosh(kx)\cosh(ky)$ and its eigenvalue is $-s^2$. It suffices to find a nonzero real $u$ with
$$
 \int_Q (|\nabla u|^2+s^2 u^2)\le\beta\int_{\partial Q}u^2.       \tag{1}
$$
If the perimeter $P\ge 2k/T$, use 1. Equality of the quotient in this test still gives a strict eigenvalue comparison since 1 is not a ground state for $\beta>0$.

**Angle test.** Suppose the convex hull has a vertex of angle $2\gamma<\pi$ with $\sqrt2\sin\gamma\le T$. Use inward bisector coordinate $z$ from this vertex and $u=e^{-s z}$. Put $h=\max z$, $w=e^{-2s z}$, $I=\int_0^h w\,dz$, $M=\int_Q w$. The transverse width is at most $2z\tan\gamma$, so $M< I\tan\gamma/s$ by integration. The normal flux in the negative $z$ direction is $2sM$, and the weighted integral of the absolute transverse normal component is at least $2I$ by projecting the closed boundary onto the $z$-axis. The triangle inequality in two coordinates gives
$$
 \int_{\partial Q}w\ge\sqrt{(2sM)^2+(2I)^2}>2sM/\sin\gamma .
$$
This proves (1) strictly, even when the domain is not convex.

**Triangular hull.** Such a hull has an angle at most $\pi/3$, so it remains to consider $k\le k_0=2\operatorname{arctanh}(1/\sqrt2)$. Its perimeter is at least $2\,3^{3/4}$ by the triangular isoperimetric inequality (or Heron's formula), and $P$ is at least as large. Put $d=\mathrm{dist}(\cdot,\partial Q)$ and $L=1/P$. Use $u=\cosh(s(L-d)_+)$.

Here are details of the inner parallel bound used in this test. For a simple polygon, the length of the level $d=t$ inside it is at most $P$ for almost every $t>0$. Indeed the boundary of $\{d>t\}$ consists of parts of inward parallel segments and of radius-$t$ arcs about reflex vertices. At regular radii it is a finite union of piecewise smooth simple curves with no holes: the complement is the closed $t$-neighborhood of the connected exterior including the boundary. Junctions have nonnegative exterior turn $\xi<\pi$ since locally the constraints intersect. Along smooth pieces the length variation at inward unit speed is minus the integral of signed curvature. At a corner the two tangent lengths lost per unit time total $2\tan(\xi/2)$, by intersecting the two moving tangent lines. Thus by total turning the length derivative is at most $-2\pi$ per component, since $2\tan(\xi/2)\ge\xi$. These formulas apply between finitely many changes of the segment and arc arrangement: the candidates are finitely many lines and circles with algebraic endpoints and intersections as functions of $t$, merging coincident pieces. One can equivalently partition the radius axis by the ordering and incidence tests on those algebraic functions. There are no upward jumps. On each normal ray from a side point, or each admissible radial ray at a reflex vertex, the radii for which the base point is nearest form an initial interval by the triangle inequality. The contributing side lengths and angular measures therefore have no upward jumps, and the latter are multiplied by the continuous radius. Ties have zero length at regular radii. The limiting initial length is $P$.

By coarea and $|\nabla d|=1$ almost everywhere, the density of distance has total mass one and is bounded by $P$. The integrand in (1) as a function of $d$ is decreasing up to $L$ and then constant. Its integral is at most that for density $P$ on $[0,L]$. On integrating the one-dimensional energy, the resulting quotient by the boundary norm is $s\tanh(s/P)$. This suffices because
$$
 \frac{\sqrt2 k}{\operatorname{arctanh}(T/\sqrt2)}
 \le \frac{\sqrt2 k_0}{\operatorname{arctanh}(1/2)}
 <4.55<2\,3^{3/4}\le P .
$$
The denominator on the left is increasing concave in $k$ (differentiate), and vanishes at zero. For example $k_0<1.763$, $\operatorname{arctanh}(1/2)>0.549$ and $\sqrt2<1.415$ suffice. The decimal bounds follow by the series for $\operatorname{arctanh}$, bounding the tail after 24 terms by a geometric progression, with $1/\sqrt2<0.70711$.

This treats concave and redundant-vertex cases. In the rest assume strict convexity and that neither the constant nor the angle test applies.

## 2. Coordinates and projected lengths

Translate the vertex average to zero. Define dimensionless coordinates $(X,Y)=2k(x,y)$ and label the four vertices by $(u,v)=(\pm1,\pm1)$ in square order. After rotating and labeling they are given by
$$
 X=Au+vW(u),\qquad Y=vL(u),\qquad W(u)=p+cu,\quad L(u)=B+Du.      \tag{2}
$$
Here the longer of the two vectors joining opposite side midpoints has been made horizontal. The other midpoint vector has positive vertical component, and we may reflect and relabel to take $D\ge0$. Indeed the vertex array is a linear combination of $u,v,uv$, and its area in these coordinates is $4AB$ by the shoelace formula. Consequently
$$
 AB=k^2,\quad A\ge k,\quad B\le k,\quad 0\le D<B .
$$
For the last inequality the two sides indexed by $u=\pm1$ cross the horizontal line through their midpoints transversally and with the same direction when $v$ increases, by convexity. Write $L_\pm=B\pm D,\ W_\pm=W(\pm1)$.

Set $b=B/k$, $r=D/B$, $q=k/T$, and $e=1-T^2$. The remaining parameters satisfy
$$
 \sqrt{b^{-2}+b^2r^2}+b\le q,\qquad
 (b^2r)^2(1-e^2)\le e^2.                                     \tag{3}
$$
Indeed the two sides $v=\pm1$ together have physical length at least $2\sqrt{A^2+D^2}/k$ by the triangle inequality, and the other two at least $2B/k$. For the second bound every angle is at least $\pi/2-\arcsin e$ by the angle test. When $D>0$ the two angles on the right sum to $\pi-\alpha_+-\alpha_-$, where $\alpha_\pm=\arg(A\pm c+iD)\in(0,\pi)$. This follows by taking the two adjacent edge directions relative to the right edge. The sum $\alpha_++\alpha_-$ is minimized at $c=0$ by differentiation, so $\arctan(D/A)\le\arcsin e$. The result also holds for $D=0$.

Use $u_0(x,y)=\cosh(kx)\cosh(ky)$ on the physical domain. Write
$$
 f(x)=1+\cosh x,\quad F(x)=T f(x)-\sinh x,\quad
 H(x)=f(x)-F'(x)=1+2\cosh x-T\sinh x.
$$
Since $\Delta u_0=s^2u_0$, (1) asks for nonnegativity of the residual
$$
 R=4\int_{\partial Q}u_0(\beta u_0-\partial_n u_0).
$$
Write $\langle\cdot\rangle$ for averaging the free edge parameter on $[-1,1]$. On $u=\epsilon$, $\epsilon=\pm1$, the contribution is
$$
 \left\langle
 T\sqrt{L_\epsilon^2+W_\epsilon^2} f(X) f(Y)
 -\epsilon L_\epsilon\sinh X f(Y)+\epsilon W_\epsilon f(X)\sinh Y
 \right\rangle.                                                \tag{4}
$$
On $v=\tau$, $\tau=\pm1$, it is
$$
 \left\langle T\sqrt{(A+\tau c)^2+D^2}f(X) f(Y)
 + D\sinh X f(Y)-\tau(A+\tau c) f(X)\sinh Y\right\rangle.         \tag{5}
$$
These factors follow from $4u_0^2=f(X)f(Y)$ and the directed edge vectors.

Let $R_0(W,D)$ use $L_\epsilon$ and $A+\tau c$ respectively in place of the square roots. Both discarded terms are nonnegative, even if a horizontal projection is signed. Denote the discarded terms in (4) by $Z_\epsilon$. We will keep these two, so
$$
 R\ge R_0(W,D)+Z_-+Z_+ .
$$

## 3. The rectangle and a one-variable comparison

Directly,
$$
 R_0(0,0)=2[F(A)(B+\sinh B)+F(B)(A+\sinh A)]\ge0,             \tag{6}
$$
strictly for $A>B$. For a proof put $x=A/2,\ y=B/2,\ z=k/2=\sqrt{xy}$ and $d(t)=\sinh t+t/\cosh t$. For $x>y$ (6) is equivalent to
$$
 \frac{d(x)}{d(y)}\ge\frac{\sinh(x-z)}{\sinh(z-y)}.
$$
The function $\sqrt{t}\,d(t)/\sinh t$ is strictly increasing. Differentiating reduces this to
$\sinh^2 v+3v\sinh v-2v^2\cosh v>0$ at $v=2t>0$. The coefficient of $v^{2n}/(2n)!$ is $2^{2n-1}+10n-8n^2$, positive for $n\ge4$ by induction. After division by $v^2$ the terms through $n=5$ give
$$
 P(w)=2-w/6-w^2/72+w^3/1008+362 w^4/3628800,\qquad w=v^2 .
$$
All five coefficients of both $(1+t)^4P(8t/(1+t))$ and $P(8+t)$ are positive by expansion (also checked in the script). Finally $\log(\sinh t/t)$ is increasing convex for $t>0$. Its increment from $z-y$ to $x-z$ is at most its increment from $y$ to $x$: use the larger upper endpoint and larger interval length. Since $(x-z)/(z-y)=\sqrt{x/y}$, this proves (6).

For positive $a,l$ and even $m\ge2$ define
$$
 K_m(l)=\int_0^1 t^m f(lt)\,dt,\qquad
 G_m(a,l)=T f(l)+\frac{l}{m+1}-(2-T\coth a)\,l K_m(l).
$$
We need
$$
 G_m(B,A)>0.                                                   \tag{7}
$$
Convexity of $t\mapsto\coth(e^t)$ gives $2/T-\coth B\le\coth(A/4)$, since $\sqrt{(A/4)B}=k/2$. Also $1/T\ge\coth(A/2)$. Hence
$$
 G_m(B,A)/T\ge f(A)-A\int_0^1 t^m[\coth(A/4)f(At)-\coth(A/2)]\,dt .
$$
The bracket is positive, so take $m=2$. Integration gives
$$
 J(l):=lK_2(l)=l/3+\sinh l-2\cosh(l)/l+2\sinh(l)/l^2 .
$$
With $w=A/2$, positivity of the last lower bound is equivalent to
$$
 (1+\cosh w)\left(\frac{\cosh A}{A}-\frac{\sinh A}{A^2}\right)
 >\cosh w\sinh w + A/6 .
$$
The linear terms agree. For $n\ge1$ multiply the coefficient of $A^{2n+1}$ by $(2n+1)!$. Keeping just $2+A^2/8$ from $1+\cosh w$ gives at least $2/(2n+3)+n/4>1/2$, which proves the assertion.
## 4. Isolating the endpoints

Write $\Phi(w)=\cosh w-1$. The exact identity behind the comparison is
$$
\begin{aligned}
 R_0(W,D)-R_0(0,D)
  ={}& \sinh A\sum_{\epsilon=\pm1}
       \sum_{m\ge2\ {\rm even}}G_m(A,L_\epsilon)\frac{W_\epsilon^m}{m!}\\
     &+D\int_{-1}^{1}\sinh(Au)\Phi(W(u)) H(L(u))\,du.             \tag{8}
\end{aligned}
$$
To verify it, in (5) sum the two projected sides, subtract their $W=0$ values, and use addition formulas. The resulting integral is
$$
 \int_{-1}^1 \left[(\sinh(Au)\Phi(W(u)))' F(L(u))
              +D\sinh(Au)\Phi(W(u))f(L(u))\right]du .
$$
Integration by parts leaves the integral in (8) and the endpoints $\sinh A\,\Phi(W_\epsilon)F(L_\epsilon)$. For (4) with projected lengths, subtract the $W=0$ value and expand. The coefficient of $\sinh A\, W_\epsilon^m/m!$ for each even $m\ge2$ is, at $l=L_\epsilon$,
$$
 l(T\coth A-1)K_m(l)+m\int_0^1 v^{m-1}\sinh(lv)\,dv .
$$
The last term is $\sinh l-lK_m(l)+l/(m+1)$, giving (8) after addition. Odd terms vanish by parity and all series converge absolutely on the edges.

Interchanging coordinates and the two parameters of the square in (2) when $W=0$ turns $D$ into the linear tilt $W(v)=Dv$ and the new width variation into zero. Thus (8) and (7) give
$$
 R_0(0,D)-R_0(0,0)=2\sinh B\sum_{m\ge2\ {\rm even}}G_m(B,A)\frac{D^m}{m!}\ge0,      \tag{9}
$$
strictly if $D>0$. This application of the identity does not require the interchanged first length to be the larger one.

Since $A\ge k$, $h=2-T\coth A\ge1$. Thus $G_m(A,l)=Tf(l)-l\int_0^1 t^m(h f(lt)-1)\,dt$ is bounded below by $G_2(A,l)$. For the signed integral of (8), $H$ is positive and convex on the nonnegative axis. Drop the nonnegative half and set $u=-t$. For $0\le t\le1$ use
$$
 \frac{\sinh(At)}{\sinh A}\le t,\quad
 \Phi(W(-t))\le\tfrac{1+t}{2}\Phi(W_-)+\tfrac{1-t}{2}\Phi(W_+),\quad
 H(B-Dt)\le (1-t)H(B)+tH(B-D).
$$
On integration the loss is at most $\sinh A\sum_\epsilon N_\epsilon\Phi(W_\epsilon)$ where
$$
 N_-=\frac D{24}(3H(B)+7H(L_-)),\qquad
 N_+=\frac D{24}(H(B)+H(L_-)).                                 \tag{10}
$$

Now keep the length surplus $Z_\epsilon$ of (4). With $l=L_\epsilon,w=W_\epsilon$ it is at least
$$
 T\frac{w^2}{\sqrt{l^2+w^2}+l}\cosh A\,\frac{\sinh w}{w}
 \left(1+\frac{\sinh l}{l}\right).
$$
Indeed average opposite $v$ and use the nonnegative covariance of $\cosh(wv)$ and $f(lv)$ on $[0,1]$, both increasing. The two other horizontal sides together cost at least $2A$ in units $1/k$, and the opposite side costs at least $L_{-\epsilon}$. Therefore
$$
 \sqrt{l^2+w^2}+l\le kP-2A+2\epsilon D
 <2(k^2/T-A+\epsilon D).
$$
Using $w\sinh w\ge2\Phi(w)$ and $1+\sinh(l)/l\ge 2+l^2/6$ yields
$$
 Z_\epsilon\ge \sinh A\,\Phi(w)\,Z_\epsilon^*,\qquad
 Z_\epsilon^*=\frac{\coth A\,(2+l^2/6)}{q(q-1/b+\epsilon b r)} .      \tag{11}
$$
All denominators are positive by the preceding strict inequality. The zero-tilt case follows by continuity.

We have reduced the entire convex comparison to
$$
 G_2(A,L_\epsilon)+Z_\epsilon^* > N_\epsilon,\qquad\epsilon=\pm1.     \tag{12}
$$
In fact (6), (8), (9), (10), (11) and (12) imply $R\ge0$, with strict inequality unless $A=B,\ D=W_-=W_+=0$, exactly the square.

## 5. Large parameters without computation

Let $k\ge8$. We have $1-T\le 2e^{-k}\le1/(100k)$. By (3),
$$
 D\le A\frac{1-T^2}{\sqrt{1-(1-T^2)^2}}
 \le4.1 k^2 e^{-k}\le\frac{3}{4k}<0.1
$$
using $A\le k^2/T$ and monotonicity of $k^3 e^{-k}$ here. Write $l=L_\epsilon\le k+D$. Since $h\le 2-T$, substitution of $J$ gives
$$
 G_2(A,l)\ge T-\frac{(1-T)l}{3}-2(1-T)\cosh l
       +\frac{2}{l}\left(\cosh l-\frac{\sinh l}{l}\right).
$$
For $l<2$ the last term is positive, the first three together exceed $0.98$, and both arguments of $H$ in (10) are below $2.1$. Thus $N_\epsilon\le (5/12)D\,(1+2\cosh(2.1))<0.42$.

For $l\ge2$, $2(l-1)/l^2$ is decreasing and at $k+D$ it is at least $1.5/(k+D)>1.45/k$. Thus $G_2(A,l)>1.4\cosh(l)/k$. In (10) both arguments are at most $l+D$, so $H$ there is bounded above by $(1+2e^{0.1})\cosh l<3.25\cosh l$. Consequently $N_\epsilon<1.02\cosh(l)/k$. This proves (12) without the bonus in this range.

## 6. Finite rational certificate for the remaining range

For $0<k\le8$ the inequalities (3) imply $1/9\le b\le1$, since $q=k\coth(k/2)$ increases from 2 to less than 9. The certificate covers the entire closed box
$$
 0\le k\le8,\qquad 1/9\le b\le1,\qquad 0\le r\le1
$$
with the eliminations (3). Only the positive-$k$ points satisfying the geometric assumptions need comparison. The lower face $k=0$ is included in enclosures without evaluating $\coth(0)$.

Run **python3 check.py** with assertions enabled. The proof part is the function certify and its integer helpers. No transcendental library values, numerical quadratures or input data enter that calculation. Here is a guide for checking or reimplementing it.

* The integer scale is $U=2^{56}$. Inputs of box are lower and upper endpoints, in pairs for $k,b,r$. The initial lower bound for $b$ is rounded down. Every split creates two closed subintervals meeting at their shared endpoint. The stack must empty. Depth or arithmetic exceptions give no certificate.
* For an exact dyadic $x$ between 0 and 16, functions bounds $\cosh x,\sinh x,J(x)$ by nonnegative series. In particular $J(x)=x/3+\sum_{j\ge0} x^{2j+1}/((2j)!(2j+3))$. The loop encloses $x^i/i!$ through $i=72$ by rounding each multiplication and division down and up. Twice the upper bound for term 73 covers the entire exponential tail since successive ratios are below $1/2$. For $J$ multiply that tail allowance by $x$. The elementary functions are increasing. The helper tanlo bounds $\tanh(x/2)$ from below using $e^x=\cosh x+\sinh x$. The helper cothlo bounds $\coth x$ from below, with 1 sufficient above 8.
* In box, $t$ bounds $T$ below and $q$ bounds $k/T$ above, using the upper $k$ endpoint for the latter by monotonicity. The code uses the lower bounds $a,d$ for $1/b,br$ respectively. The two exclusion tests use smaller left sides and larger right sides of (3) with positive denominators cleared.
* The pairs mid, low and high enclose $B,L_-,L_+$ respectively. The integer D bounds $D$ above. A lower bound ct for $\coth A$ comes from an upper bound on $k/b$. Thus h bounds $2-T\coth A$ above. For $H$ the positive cosh contribution uses an upper endpoint, while the subtracted sinh contribution uses a lower one.
* In enough, $l,L$ encode the lower and upper arguments for a given endpoint. The argument z bounds $q-1/b+\epsilon br$ above. If this upper bound is nonpositive the box cannot contain an admissible point, by (11). Otherwise the bonus is rounded down with that upper denominator. The linear and positive terms of $G_2$ are bounded below, its subtracted term $hJ$ above. The right sides (10) are rounded up. Only a strict comparison for each sign permits the residual exit.

The exhaustive computation terminates with 18,330 leaves: 4,031 excluded by angle, 692 by perimeter and 13,607 certified by residual. See [output](check.txt). This completes (12) and the theorem.

A useful failure test is $k=1.36$, $b=1$, $r=0.82$. This point passes (3), yet deleting the two terms (11) leaves both endpoint margins negative (below $-0.4$). This is a failure of that reduced sufficient test.

The separate floating-point diagnostic in the script compares the exact decomposition, including both length corrections, with direct integration using the original directed sides on a deterministic collection of polygons. This diagnostic is only a sign and normalization check. The certificate uses the analytic reduction and the integer inequalities above.
