# A joint-curvature bound for the cubic saving in Newton drag

## 1. Result and scope

Use the cell problem of Zhang and Cui [1, §§2, 8, 10] with any spatial period. Write brackets for the normalized spatial integral. For a smooth periodic $w(x,t)$ on $0\le t\le1$ require
$$
 w(x,0)=0,\quad w\ge0,\quad w_{tt}\le0,\quad 1+w_{xx}\ge0 .
$$
The saving and its supremum are
$$
 J(w)=\int_0^1\langle2w-w_t^2(1+w_{xx})\rangle\,dt,\qquad
 \Gamma=\sup_w J(w).
$$
I prove
$$
 \boxed{\quad 41/75\le\Gamma < 14493/25000=0.57972.\quad} \tag{1}
$$
The lower bound is from [1]. The upper bound holds without symmetry or a restriction on the number of spatial oscillations. In [2, Theorem 4] the unrestricted upper bound is $1206964/1583631$. Section 6 below gives the sharp $41/75$ under two additional integral conditions, with a quantitative remainder in general.

The cell estimates are independent of the physical reduction. Using the expansion in [1], the coefficient of $M^3$ is $-\pi\Gamma/2$, hence greater than $-14493\pi/50000$ and at most $-41\pi/150$. Its exact value in the unrestricted problem remains open. References are in [sources.md](sources.md).

## 2. Transform in the height variable

We may take $w_t\ge0$, since replacing the decreasing tail at each $x$ by the running maximum increases the reward and suppresses the cost there. The running maximum preserves spatial semiconvexity (add $x^2/2$) and temporal concavity. For the smooth approximation see [1, §§10–11]. For clarity, first mix a smooth cell with a small positive fraction of $2t-t^2/2$. This makes the maximizer on each time prefix unique, with Lipschitz dependence on its arguments by strict concavity. The running maximum has continuous Lipschitz first derivatives. On its rising set it has the old cost and on its plateau its time derivative vanishes. Convolve in space and use Bernstein polynomials in time as in [1, §11]. The latter preserve concavity, monotonicity, the zero initial condition and spatial semiconvexity by positive averaging. The time derivatives converge by the first-difference formula, and after fixed spatial smoothing the spatial second derivatives converge uniformly. Thus these approximants recover the clipped score. For the calculation below mix the resulting smooth nondecreasing cell with a small positive fraction of $2t-t^2/2$ to ensure $w_t>0$ and $w_{tt}<0$.

At speed $s\ge0$ set
$$
 B(x,s)=\max_{0\le t\le1}(w(x,t)-st),\qquad
 T=-B_s,\quad p=B_x,\quad m=1+B_{xx},\quad D=m B_{ss}-T_x^2 .
$$
Here $T$ is the maximizing time. The function $B+x^2/2$ is jointly convex as a supremum of jointly convex functions. Thus $m,D\ge0$ almost everywhere. Strict time concavity makes $T$ Lipschitz, including at either clamped endpoint, so $B$ is $C^{1,1}$. Beyond the largest initial speed it vanishes. At zero speed $B=w(\cdot,1)$ and $T=1$.

The following identities use time integration by parts, followed by a layer integral for the nonnegative, decreasing velocity $f=w_t$:
$$
 \begin{aligned}
 J&=\int_0^1\langle2(1-t)f-f^2\rangle\,dt
   +\langle f w_x^2\rangle_{t=1}-\int_0^1\langle f_t w_x^2\rangle\,dt\\
 &=\int_0^\infty\langle 2(1-s)T-T^2+p^2\rangle\,ds\\
 &=2\langle B(\cdot,0)\rangle-\int_0^\infty\langle 2B-p^2+T^2\rangle\,ds . \tag{2}
 \end{aligned}
$$
Indeed the spatial integration of $-f^2 w_{xx}$ gives $f\partial_t(w_x^2)$ in mean. The clamped interval $0\le s\le f(x,1)$ gives exactly the endpoint term. The same integration on $s\ge b$ in the second line gives the last line with first term $2(1-b)\langle B(\cdot,b)\rangle$ and lower limit $b$.

## 3. A curvature identity and two squares

Let $\lambda=2/13$, $a=1-\lambda/2=12/13$, $b_1=3\lambda/2=3/13$, so $4b_1=a$ and $3a+b_1=3$. Suppress the spatial variable. Differentiation and periodic integration give
$$
 \frac{d}{ds}\langle BTm\rangle
 =\left\langle -BD+\tfrac12 T^2-\tfrac32 mT^2\right\rangle . \tag{3}
$$
In fact the term $-\langle BT T_{xx}\rangle$ contributes $\langle B T_x^2-(m-1)T^2/2\rangle$. This preserves the nonnegative determinant $D$, essential in the estimate.

Set $\phi=\sqrt{(2B+p^2)/3}$ and
$$
 L=\tfrac a2\langle\phi^3\rangle+(a+b_1)\langle m\phi^3\rangle.
$$
Differentiating $h=B+p^2/2$ gives $h_x=pm$. Consequently for smooth $F$,
$$
 \langle F(h)\rangle=\langle m(F(h)+p^2F'(h))\rangle,\qquad
 (\langle mF(h)\rangle)'=-\langle m T F'(h)\rangle. \tag{4}
$$
The first follows by integrating $(pF(h))_x$, the second by using $m_s=-T_{xx}$ and $h_s=-T-pT_x$. Taking $F=\phi^3$ with $F'(h)=\phi$ and differentiating the unweighted term as well gives
$$
 -2L'=2\left\langle a\phi T + m\left(b_1\phi+\frac{aB}{3\phi}\right)T\right\rangle .
$$
All quotients here take their continuous limit at $\phi=0$. Now
$$
\begin{aligned}
 &\langle 2B-p^2+aT^2+b_1mT^2\rangle+2L'\\
 &=\left\langle a(T-\phi)^2
 +b_1m\left(T-\phi-\frac{aB}{3b_1\phi}\right)^2
 +mB\left(\frac{2a}3-\frac{a^2 B}{9b_1\phi^2}\right)\right\rangle\ge0 . \tag{5}
\end{aligned}
$$
For the constant terms use $\langle mp^2\rangle=\langle p^2\rangle$ and $\langle Bm\rangle=\langle B-p^2\rangle$. The last sign uses $B/\phi^2\le3/2$ and $4b_1=a$.

The calculations apply to the clamped envelope. On compact interior strips, smooth it by an ordinary positive mollifier, preserving nonnegativity and joint semiconvexity. The bounded second derivatives converge almost everywhere at Lebesgue points and in every finite local $L^p$. This proves the differentiated identities distributionally and the integrated inequalities by dominated convergence. For (4)–(5) one may first replace $B$ by $B+\epsilon$ locally and then take $\epsilon$ to zero. Endpoint expressions involving $m$ are continuous in $s$ because $m\,dx$ is a positive measure of fixed mass varying weakly continuously, and its multipliers are continuous. Thus one may integrate to any cutoff including zero.

## 4. Endpoint inequality

By (3) the integrand of the last integral of (2), in mean, equals
$$
 \langle 2B-p^2+aT^2+b_1mT^2+\lambda BD\rangle
 +\lambda(\langle BTm\rangle)' .
$$
Also (4) gives $\langle\phi^3\rangle=\langle m(4\phi^3-2B\phi)\rangle$. Thus $2L=\tfrac32\langle\phi^3\rangle+(1+\lambda)\langle mB\phi\rangle$. Combining (2)–(5), the part of the second line of (2) above speed $b$ satisfies
$$
 J_{\ge b}\le
 \left\langle 2(1-b)B-\tfrac32\phi^3
     +mB(\lambda T-(1+\lambda)\phi)\right\rangle_{s=b}. \tag{6}
$$
In particular $2\langle B\rangle=2\langle\phi^2\rangle+\tfrac23\langle m B\rangle$ gives
$$
 J\le\left\langle2\phi^2-\tfrac32\phi^3
 +mB(\alpha-\beta\phi)\right\rangle_{s=0},\qquad
 \alpha=32/39,\quad \beta=15/13. \tag{7}
$$
## 5. Paying for the curvature at the valleys

For a nonnegative argument $v$, put $v_0=8/15$,
$$
 G(v)=
 \begin{cases}
  \tfrac32v^2(\alpha-\beta v),&v\le v_0,\\
  C/v,&v\ge v_0,
 \end{cases}
 \qquad C=2048/43875.
$$
Indeed $C$ is the maximum of $3v^3(\alpha-\beta v)/2$, attained at $v_0$. Hence $G$ is continuously differentiable, $G+vG'\ge0$ and $G\ge 3v^2(\alpha-\beta v)/2$.

Apply (4) to $F(h)=G(\sqrt{2h/3})$. In its right hand side the factor multiplying $m$ is
$$
 G(\phi)+\left(\phi-\frac{2B}{3\phi}\right)G'(\phi).
$$
For fixed $\phi$ this is affine in $0\le B\le3\phi^2/2$. At both endpoints it dominates $B(\alpha-\beta\phi)$ by the preceding inequalities. The zero case follows by continuity. This proves from (7)
$$
 J\le\max_{v\ge0}\{2v^2-3v^3/2+G(v)\}.
$$
On the lower branch the expression is $(42/13)v^2(1-v)$, increasing up to $v_0$. On the upper branch it suffices to prove positivity of
$$
 P(v)=\tfrac32 v^4-2v^3+\tfrac{14493}{25000}v-C.
$$
On $[8/15,2/3]$ the polynomial is concave and positive at both ends. On $[2/3,\infty)$ it is convex. Its tangent at $8733/10000$ has negative slope and is positive at $874/1000$. The derivative of $P$ at $874/1000$ is positive. These rational sign tests imply strict positivity everywhere on this branch. The maximum exists since the expression tends to minus infinity. This proves (1) with a uniform strict margin.

## 6. A sharp restricted theorem and a defect inequality

Now let $b=1/5$, $\tau=1-b=4/5$, and $R(s)=\langle B_x(\cdot,s)^2\rangle$. Write $B,p,m,\phi$ without a speed argument for their values at $s=b$. The following suffices for $J\le41/75$:
$$
 \langle mB\rangle=0,\qquad
 \int_0^b R(s)\,ds\le bR(b). \tag{8}
$$
The first condition means the curvature measure is carried by the zero set of the envelope. The second compares the mean squared slope on a speed interval with its value at the cut. Neither condition requires reflection symmetry.

More generally the bound is
$$
\begin{aligned}
 J-41/75\le{}&
 \int_0^b (R(s)-R(b))\,ds
 +\left(\tfrac{4\tau-2}3+\lambda\right)\langle mB\rangle
 - (1+\lambda)\langle mB\phi\rangle\\
 &-\left\langle(\phi-\tau)^2(\tfrac32\phi+\tfrac34\tau)\right\rangle . \tag{9}
\end{aligned}
$$
To see this, the contribution below $b$ in (2) is at most $(1-\tau^3)/3+\int_0^b R(s)\,ds$ by completing a square. In (6) bound $T$ by one. Use
$$
 \langle B\rangle=\langle\phi^2\rangle+\langle mB\rangle/3,\qquad
 R(b)=\langle\phi^2\rangle-2\langle mB\rangle/3 .
$$
The scalar expression left is $(1+\tau)\phi^2-3\phi^3/2$. Since $1+\tau=9\tau/4$, its loss from the maximum $3\tau^3/4$ is the last square in (9). Adding $(1-\tau^3)/3$ gives $41/75$.

Inequality (9) holds for nondecreasing smooth cells and for the nondecreasing periodic Lipschitz cells of [1, §11], with $w_t$ jointly continuous on each of finitely many closed time strips using one-sided values. Use their smoothing procedure as above. The approximants converge uniformly with converging scores. This gives uniform convergence of envelopes. At every fixed speed their spatial slopes converge at differentiability points of the limit by convexity after addition of $x^2/2$. Periodicity and semiconvexity bound the slopes uniformly, so $R$ passes to the limit also under the speed integral. In the third term, $p$ may jump on the support of $m$. Define the product by continuous approximation, equivalently
$$
 \langle mB\phi\rangle=
 \tfrac12\big(4\langle m\phi^3\rangle-\langle\phi^3\rangle\big),
 \qquad
 \langle m\phi^3\rangle=\langle\phi^3-p\,\partial_B U(B,p)\rangle,\quad
 U(B,p)=\int_0^p ((2B+z^2)/3)^{3/2}\,dz .
$$
The last identity integrates $\partial_x U$ and passes by dominated convergence. The limit is nonnegative and bounded by $\|\phi\|_\infty\langle mB\rangle$ with a uniform approximating bound for the norm. The first condition of (8) makes this term zero.

The benchmark (5) of [1, §13] at $\tau=4/5$ attains equality. On $[-\ell,\ell]$, $\ell=\sqrt3\,\tau$, it gives $B_b=(\ell^2-x^2)/2$, periodically continued, and below the cut $B_s=B_b+((1-s)^2-\tau^2)/2$ (subscripts here label speeds). Its curvature is at the valleys. Its score is $1/3+\tau^2-5\tau^3/6$ by [1, §14].

For a different class take this same periodic parabola $P_0=B_b$. Before time $\tau$ set $w=bt+(2t/\tau-t^2/\tau^2)P_0$, and afterwards take $bt+P_0-(t-\tau)^2/2$. Both first time derivatives match and the curvature and time inequalities hold. Smooth asymmetric perturbations of sufficiently small $C^2$ norm supported strictly inside $0<t<\tau$, $|x|<\ell$, away from the strip edges, preserve $w_t>b$ there, the constraints and the entire envelope at speeds $s\le b$. This yields profiles in (8) with strictly negative time curvature and strictly positive ordinary spatial curvature density on the same open set. In contrast, the single-front family in [1, §15] has one of these two curvatures zero on each regular piece.

A counterexample to the cubic prediction must overcome the last two nonpositive terms in (9). I have no general control of the two possible positive defects at the required strength.
