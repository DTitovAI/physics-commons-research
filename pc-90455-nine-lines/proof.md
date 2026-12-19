# Nine tangent lines: a parallelism obstruction and a strict local maximum

Write $\tau=\sqrt{2-\sqrt2}=2\sin(\pi/8)$ and $R(d)=d/(2-d)$. On the unit sphere we consider tangent lines, with the minimum distance $d$ of two lines as objective. Under the scaling in [PC-90455](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90455), the common physical radius is $R(d)$. The target is $d\ge\tau$.

**Theorem 1.** In any nine-line configuration meeting the target, for every unit vector $z$ at most four directions satisfy $\|v_i\times z\|\le 0.000005$, and at most five satisfy $\|v_i\times z\|\le0.0045$. Thus even five nearly parallel axes are impossible within the smaller cone.

**Theorem 2.** There is a strict local maximum modulo simultaneous rotation with 21 contacts of gradient rank 20 in the 24 free coordinates. Its physical radius is strictly between
$$
 0.61196307717412998519607808832266893513849
 \quad\text{and}\quad
 0.61196307717412998519607808832266893513850 .
$$
The rounded rational witness itself gives a strict lower bound on $R_9$ equal to the left endpoint. The local maximum is near the [integer example of Huai-Ming Yu](https://github.com/hmyuuu/OP/tree/49fe7f1cd78183a0a5521e468a9b2e4c5ffb42b1/research/OP-0005-nine-cylinders-unit-ball), which was the starting point.

Neither theorem decides the eight-ring question in [Matić, Radoičić and Spomer, Conjecture 13.1](https://arxiv.org/abs/2610.13972). The arguments are independent.

## 1. A quantitative restriction on clustering of axes

Write $z$ for any vertical direction, and measure inclination by $\|v\times z\|$ (the sine of the acute angle between the axis and the vertical). A line of inclination sine at most $h$ has a foot $p$ with $|p\cdot z|\le h$, by orthogonality. Write $u$ for the unit vector along the horizontal component of $p$. The distance between any two feet is at least $\tau$. Thus the smaller longitudinal gap $\omega$ between any two such $u$ satisfies
$$
 \cos\omega\le(\cos(\pi/4)+h^2)/(1-h^2). \tag{1}
$$
In particular at least one inclination sine exceeds $0.17$. Otherwise two longitudes differ by at most $2\pi/9$, and the foot chord squared is at most $4(\sin^2(\pi/9)+0.17^2\cos^2(\pi/9))<\tau^2$. Even the weaker bound $\sin(\pi/9)<0.343$ suffices, by the alternating Taylor series and $\pi<22/7$.

**Projection estimate.** An exterior axis with inclination sine at least $s>0$ projects to a horizontal line $n\cdot x=a$ with horizontal unit normal $n$ and $0\le a\le1$. The point of this line closest to $u$ is reached at a height of magnitude at most $2/s$. Indeed, put $m=z\times n$ and write its direction and foot as
$$
 v=\sin\beta\,m+\cos\beta\,z,\qquad
 p=a n+b(\cos\beta\,m-\sin\beta\,z),\qquad b=\sqrt{1-a^2}.
$$
This is possible by choosing the sign of the direction. At projected $m$-coordinate $m\cdot u$, the height is $(\cos\beta\, m\cdot u-b)/\sin\beta$. The other axis, of inclination sine at most $h$, passes at the same height within horizontal distance
$$
 \epsilon(h,s)=\frac{1+2h/s}{\sqrt{1-h^2}}-1
$$
of $u$. In fact the foot's horizontal displacement is at most $1-\sqrt{1-h^2}$ and following the line adds at most $(2/s+h)h/\sqrt{1-h^2}$. Hence
$|n\cdot u-a|\ge\tau-\epsilon(h,s)$.
No near-parallel denominator was discarded: the division is only for axes with the specified exterior lower bound.

**First scale.** At most five inclination sines can be at most $0.0045$. Otherwise project six such feet and use the far axis with $s=0.17$. By (1) their gaps are at least $\arccos(0.708)$, and the projection estimate gives $|n\cdot u-a|\ge0.71$ (use $\tau>0.76536$). Thus the six points lie in at most two arcs, about $n$ and $-n$, of half-widths $\arccos(0.71+a)$ and $\arccos(0.71-a)$ where defined. If both are used then $a\le0.29$, so concavity of arccosine on $[0,1]$ bounds the sum of the widths by $4\arccos(0.71)$, too short to include the four within-arc gaps. A single arc has width at most $\pi+2\arcsin(0.29)<\pi+0.6<5\arccos(0.708)$, also impossible.

**Second scale.** Suppose five inclination sines are at most $0.000005$. The other four exceed $0.0045$ by the first scale. Project the five feet and take $h=0.000005$, $s=0.0045$. Their gaps are at least $\gamma=\pi/4-10^{-6}$ radians by (1), and for every exterior axis $|n\cdot u-a|\ge t_0=0.7631$ by the projection estimate. The decimal cutoffs follow directly by squaring the positive bounds. In the angular comparison one may use $\cos\gamma>0.707107$.

The five points must lie in the arcs $n\cdot u\ge a+t_0$ or $(-n)\cdot u\ge t_0-a$. The first holds at most two points since its width is below $2\gamma$. If both are occupied then $a\le1-t_0$, so the second has width at most $2\arccos(2t_0-1)<3\gamma$ and holds at most three. All four exterior axes must use the same type of covering. In the split case the two gaps separating the groups each exceed $95^\circ$ since the chord is at least $2t_0$. Three such gaps are impossible with the two others at least $\gamma$. In the one-arc case the omitted gap exceeds $150^\circ$, since the covering arc has width at most $2\arccos(t_0-1)<210^\circ$. Such a gap cannot coexist with another exceeding $95^\circ$ and three more of at least $\gamma$. Thus the group of three in the split case or the omitted gap in the one-arc case is common to the four exterior axes.

**Split.** Fitting the group of two about $n$ and three about $-n$ gives
$$
 t_0-\cos\gamma\le a\le\cos(\gamma/2)-t_0,
 \qquad 0.054\le a\le0.163 .
$$
Relative to the opposite of the midpoint of the extreme feet of the triple along its arc, $n$ deviates by at most $\arccos(t_0-a)-\gamma$. The sine of this angle is below $0.15$ since $t_0-a>0.60$ and $\sin(\arccos u-\pi/4)=(\sqrt{1-u^2}-u)/\sqrt2$. Hence any two normals have chord distance at most $0.30$.

**One arc.** The span of its extreme feet through the five points is at least $4\gamma$. Take $e$ opposite the midpoint of that span. The deviation $\phi$ of $n$ from $e$ satisfies
$$
 |\phi|\le\arccos(t_0-a)-2\gamma=\arcsin(a-t_0)+2\cdot10^{-6}\le\arcsin(a-0.763)
$$
because the derivative of arcsine is at least one. In particular $a\ge0.763$.

At most one exterior axis has $a\ge0.986$. Indeed the foot $p$ of such a line satisfies $p\cdot n=a$, so its angular distance from $e$ is at most $\arccos a+\arcsin(a-0.763)$. This decreases on the indicated interval. At $a=0.986$ the cosine of the sum is
$0.986\sqrt{1-0.223^2}-0.223\sqrt{1-0.986^2}>0.92398>\cos(\pi/8)$.
Two such feet would be closer than $\tau$. Keep at least three exterior axes with $a\le0.986$. For a pair with parameters $a,c$, their normals have chord distance at most
$$
 q=1.01(a+c-2\cdot0.763).
$$
Indeed, for $\alpha=\arcsin(a-0.763),\ \eta=\arcsin(c-0.763)$ use $2\sin((\alpha+\eta)/2)=(\sin\alpha+\sin\eta)/\cos((\alpha-\eta)/2)$ and $\sec((\alpha-\eta)/2)<1.01$ by the half-angle formula. Both sine arguments lie in $[0,0.223]$.

### A pair test

For each exterior axis take the angle $\beta$ in the projection estimate. All angles $\beta$ lie on the same parameter circle. In the split case some two of the four have circular separation $\Delta\le90^\circ$. In the one-arc case some two of the retained three have $\Delta\le120^\circ$.

Write $a,c$ for their offsets, $b=\sqrt{1-a^2}, f=\sqrt{1-c^2}$, and $\delta$ for the signed angle from the first normal to the second. Put
$$
 x=2\sin(\Delta/2),\quad H=\sqrt{(b-f)^2+bf x^2},\quad d_0=|a-c|,\quad T=0.763<\tau .
$$
Let $q$ be the respective upper bound for the chord of $\delta$. Two necessary inequalities are
$$
 d_0^2+H^2\ge (T-q)^2,\qquad
 \big(T\sqrt{1-q^2/4}-d_0\big)x\sqrt{1-x^2/4}\le q^2/2+qH. \tag{2}
$$
For the first rotate the second normal onto the first about $z$. Its foot moves by at most $q$ and the new chord between feet is $\sqrt{d_0^2+H^2}$. For the second, write $s_i=\sin\beta_i$, $c_i=\cos\beta_i$. The scalar product of the directions is a convex combination of $\cos(\beta_1-\beta_2)$ and $\cos(\beta_1+\beta_2)$ with weights $1-\sin^2(\delta/2)$ and $\sin^2(\delta/2)$. Concavity of $1-t^2$ gives $\|v_1\times v_2\|\ge\sqrt{1-q^2/4}\sin\Delta$. Direct expansion gives
$$
 (p_1-p_2)\cdot(v_1\times v_2)
 =(a-c)\sin(\beta_1-\beta_2)
 +(1-\cos\delta)(a c_1s_2+c c_2s_1)
 +\sin\delta(f s_1-b s_2).
$$
The middle bracket has magnitude at most one by Cauchy–Schwarz and the last at most $H$. The absolute left side is at least $T\|v_1\times v_2\|$, also true when parallel. This proves (2) without dividing by a small angle.

### Exact finite cover

[parallel.py](parallel.py) uses integers at scale $S=10^8$. For split it starts with $a,c\in[0.054,0.163]$ and $0\le x\le\sqrt2$. For one arc it uses $a,c\in[T,0.986]$ and $0\le x\le\sqrt3$. Irrational endpoints are rounded outward. Each box is split along a longest side until one of (2) is impossible. To check the bounds, use upper endpoints for $d_0,q,H$ (for absolute differences, take the farther cross endpoints). For $H^2$ add the upper bounds on $(b-f)^2$ and $bf x^2$. For the second left side multiply the lower bounds on the positive coefficient, $x$, and $\sqrt{1-x^2/4}$. The last comparison in the code clears denominators by multiplying by $4S^4$. The two children cover the closed parent. Exactly 5 and 701 terminal boxes respectively cover the domains. This proves Theorem 1.

## 2. A local maximum of the unrestricted objective

This certificate describes a particular configuration with no parallel pair. It puts no symmetry or parallelism constraints on its perturbations.

### Coordinates and equations

For a nonzero scalar-first quaternion $Q$ use the first and third columns of its rotation for $p,v$. For a pair let $(w,x,y,z)=\overline Q_i Q_j$. Then for nonparallel lines
$$
 d_{ij}^2=N/C,\qquad N=4y^2z^2,\qquad C=(x^2+y^2)(w^2+z^2).
$$
Indeed rotate the first frame to identity. The signed numerator $(p_i-p_j)\cdot(v_i\times v_j)$ is $-4yz/(w^2+x^2+y^2+z^2)$ and the squared normal length is $4C/(w^2+x^2+y^2+z^2)^2$. The proof below verifies $C>0$.

Take the nine rational quaternions in [witness.json](witness.json) as bases $Q_i^0$, numbered 0 through 8. Fix the first at identity by an overall rotation. For the others use $Q_i=Q_i^0(1,u_i)$ with $u_i\in\mathbb R^3$ a right chart, writing $u$ for the 24 variables together. These are local coordinates since the scalar part can be normalized near the identity. Each unoriented line can be given the nearby choice of direction. The quotient by simultaneous rotation thus loses no nearby perturbations.

Let $E$ be the 21 listed edges. Set $g_e=N_e-tC_e$ where $t$ is squared minimum distance. The 46 unknowns $z=(u,t,\mu)$ satisfy the square system
$$
 F(z)=\left((g_e)_{e\in E},\ \sum_{e\in E}\mu_e\nabla_u g_e,\ \sum_{e\in E}\mu_e-1\right)=0.
$$
[contact.py](contact.py) computes the values and Jacobian by the product rule for triples (value, first derivative, second derivative) on the at most six incident coordinates per edge. In the relative quaternion, the only nonzero second derivatives are mixed derivatives between the two frames. The Jacobian includes the $t$ and weight columns.

### Existence at an exact nearby point

Let $z_0$ have $u=0$ and the supplied rational $t,\mu$. Use the maximum norm and induced maximum absolute row sum. [certify.py](certify.py) verifies the following strict bounds in rational arithmetic. It uses numerical linear algebra only to propose rational matrices, which are then tested exactly.
* With $\rho=10^{-44}$ and $B$ an approximate inverse, $\|B\|<10^5,\ \|I-BF'(z_0)\|<1/4,\ \|BF(z_0)\|<\rho/2$.
* Every $C_e>10^{-4}$ and every inactive $g_e>10^{-7}$ at the centre. Each weight is above $10^{-4}$ and below $3/4$. The full ball stays inside the unit coordinate cube.
* Writing $r_-,r_+$ for the endpoints in Theorem 2 and $\phi(r)=4r^2/(1+r)^2$, the interval $[t_0-\rho,t_0+\rho]$ lies strictly inside $(\phi(r_-),\phi(r_+))$. Also $N_e>\phi(r_-)C_e$ for all 36 edges at the centre.

For explicit derivative bounds write $\|P\|_1$ for the sum of absolute monomial coefficients. Each component of a chart quaternion has this norm at most $4(1.01)$, so each component of a relative quaternion has norm below 66. Thus $C_e,g_e$ have norms below $10^9$ (use $8\cdot66^4$) and degrees at most 9 in the full variables. Each scalar component of $F$ has degree at most 9 and norm below $10^{12}$. On the unit coordinate cube the sum of absolute ordered derivatives of order $j$ is bounded by $\deg(P)^j\|P\|_1$, by summing for each monomial. In particular $\|F'(z)-F'(z_0)\|\le10^{14}\rho$ on the ball. The map $z\mapsto z-BF(z)$ is a contraction of this closed ball into itself with Lipschitz constant below $1/2$. The first inverse test implies $B$ is invertible. The fixed point $z_*$ therefore solves all equations. The bounds on inactive gaps, denominators and weights persist by the same estimates. This proves existence and the radius enclosure.

### Strictness in all directions

Fix $t_*,\mu_*$ and let
$$
 L(u)=\sum_{e\in E}\mu_{*,e}\big(g_e(u,t_*)-10^5g_e(u,t_*)^2\big).
$$
At $u_*$ both the value and gradient vanish. Write $A$ for the rows of contact gradients and $H=\sum_e\mu_e\nabla_u^2 g_e$. Because $g_e=0$ at the root, the negative Hessian there is
$$
 M(z_*)=2\cdot 10^5 A^t\operatorname{diag}(\mu)A-H.
$$
We test **this polynomial expression** at the centre, without assuming any exact tangencies there. For $P=M(z_0)-10^{-4}I$ the script provides a rational matrix $W$ with $\|I-WPW^t\|<1/2$. Symmetry implies $WPW^t$ is positive definite, hence $W$ invertible and $P$ positive definite. The change in $M$ is below $10^{30}\rho$. For instance the sum of coefficient norms of all entries is bounded by
$21(2\cdot10^5(9\cdot10^9)^2+9^2\cdot10^9)$
and degree is at most 19, so one further differentiation suffices. This proves strict negative definiteness of the Hessian of $L$ at the root.

Consequently $L<0$ at all sufficiently close distinct points in the chart. Any such point with minimum distance at least $\sqrt{t_*}$ would have all active gaps nonnegative and, by continuity, below $10^{-5}$. Then $L\ge0$, a contradiction. In particular no differentiable path or nonsmooth perturbation staying in this neighborhood can improve the radius.

Finally the first 20 rows of $A$ have invertible Gram matrix $S$ at the root. At the centre an approximate inverse $T'$ satisfies $\|T'\|<10^{13}$ and $\|I-T'S\|<1/4$ exactly. The variation of $S$ is less than $10^{24}\rho$ by the derivative bound above (per row use $20\cdot2\cdot9\cdot10^9\cdot9^2\cdot10^9$). The inverse test persists. The 21st gradient is dependent by the positive stationary weights. Passing from the gaps to squared distances only divides the rows by the positive denominators at the root. This gives rank 20 and four directions invisible to the first derivative test. It completes Theorem 2.

