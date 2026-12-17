# A critical tail test for globally invariant Lipschitz graphs

## Setting and results

On a flat two-torus take the real mean-zero solenoidal velocity space $H$ with normalized $L^2$ norm. Let $A=-\Delta$, with distinct eigenvalues $0<\lambda_1<\lambda_2<\cdots$, and let $B$ denote the Leray projection of advection. Consider the actual equation
$$
 u_t+\nu Au+B(u,u)=f,\qquad \nu>0
$$
with a fixed smooth force in $H$. Let $M=\{p+\Phi(p):p\in PH\}$ be a positively invariant graph with a finite-rank orthogonal $P$ and a globally Lipschitz $\Phi:PH\to (I-P)H$. No spectral assumption on $P$ is implicit. Put $R_\Lambda=1_{A\le\Lambda}$, $Q_\Lambda=I-R_\Lambda$, for an eigenvalue $\Lambda$, and write $\Lambda^+$ for its successor. Let $u_\lambda,f_\lambda$ be the spectral components.

**Theorem 1.** Suppose for some $K<\infty$, $\delta>0$ and all sufficiently large $u\in M$,
$$
 b_\Lambda(u):=\frac{\|Q_\Lambda u\|^2}{\|u\|^2}
 \le \frac23+K\|u\|^{-\delta}. \tag{1}
$$
Every trajectory on $M$ continues on $M$ through all negative times, with at most exponential growth. For every $\Lambda<\mu<\Lambda^+$ the entire graph satisfies
$$
 Z_\Lambda(u):=\|A^{1/2}u\|^2-\Lambda\|u\|^2
 \le C_\mu:=\frac{1}{4\nu^2\mu}
 \sum_{\lambda\ne\Lambda}\frac{\lambda-\Lambda}{\lambda-\mu}\|f_\lambda\|^2. \tag{2}
$$
For $\Lambda=\lambda_1$, any $0<\mu<\lambda_2$ works with the same omission of the first shell. At any cutoff, (1) can be weakened to a uniform low fraction $\|R_\Lambda u\|^2/\|u\|^2\ge\alpha>0$ at large norm and the integral criterion below.

* If $PH\subset R_\Lambda H$, the slope bound $\operatorname{Lip}\Phi\le\sqrt2$ suffices, including equality. Indeed $\|Q_\Lambda u\|^2\le\|\Phi(p)\|^2\le2\|p\|^2+O(1+\|p\|)$, and $\|p\|^2\le\|u\|^2-\|Q_\Lambda u\|^2$.
* For arbitrary $P$, a slope strictly below $\sqrt2$ suffices for some finite cutoff. Approximate $PH$ in operator norm by low modes. More precisely $\|Q_\Lambda P\|\to0$ and $\|Q_\Lambda u\|\le \|\Phi(p)\|+\|Q_\Lambda P\|\|p\|$. The asymptotic upper bound on $\|\Phi(p)\|/\|u\|$ is $L/\sqrt{1+L^2}$ for Lipschitz constant $L$. For any finite $L$, some cutoff captures a positive fraction at large norm.

**Escape alternative and integral criterion.** Fix a cutoff capturing a uniform positive fraction at large norm. A violation of (2) forces finite backward escape on the graph. Every finite backward escape, whether or not detected by (2), must satisfy
$$
 \int_{x_0}^\infty (b_\Lambda(u(x))-2/3)_+\,dx=\infty,
 \qquad x=\log\|u\|^2. \tag{3}
$$
The last part of an escaping trajectory can be parametrized this way. Thus integrability of the positive excess on each possible escaping tail suffices in place of (1). For example a uniform excess bounded by $C(1+\log\|u\|)^{-1-\eta}$ with $\eta>0$ suffices. The number $2/3$ is the borderline of the moment comparison proved here. Sharpness for actual invariant graphs is open.

**Corollary 2.** Over $P=R_{\lambda_1}$, slope at most $\sqrt2$ forces a uniform bound on the high part in $H^1$, independent of the first-mode amplitude. For $f$ in the first eigenspace the only such graph is that eigenspace. It meets all the attraction requirements. For a proper subspace of the first eigenspace the corresponding graphs in this slope class are exactly the translated positively homogeneous Lipschitz graphs inside the first eigenspace through $u_*=f/(\nu\lambda_1)$ (with the same slope bound). This includes the zero force and the rank-zero case. For general forcing neither existence nor nonexistence of the graph in the question follows.

## 1. Local negative times and a bound on speed

For $p_0$ in the base, consider $F_t(p)=PS(t)(p+\Phi(p))$. On each compact base ball $F_t$ converges uniformly to the identity as $t\downarrow0$, by joint continuity of the two-dimensional semiflow. On the closed unit ball about $p_0$, the map $p\mapsto p_0+p-F_t(p)$ maps into that ball for all sufficiently small $t>0$. Brouwer gives a solution of $F_t(p)=p_0$. Positive invariance lifts this to an exact predecessor in $M$. A common time works on bounded base sets by using the ball enlarged by one. Thus every graph point is smooth by parabolic smoothing at positive times. We use standard global well-posedness and smoothing for two-dimensional periodic Navier–Stokes with smooth steady force.

Choose a fixed, possibly larger, cutoff $J$ so that $\|P Q_J\|<(2\sqrt{1+L^2})^{-1}$. For $u,w\in M$,
$$
 \|R_J(u-w)\|\ge \|P(u-w)\|-\|P Q_J\|\|u-w\|
 \ge c\|u-w\|,\qquad c=(2\sqrt{1+L^2})^{-1}.
$$
On bounded graph sets the projected vector field is Lipschitz in $R_J u$. Indeed integrating by parts puts the derivative on a fixed smooth test mode, giving $\|R_J B(u,w)\|\le C_J\|u\|\|w\|$. Gronwall on a common orbit interval in either time direction gives uniqueness of predecessors. Iteration therefore defines one maximal backward trajectory. A bounded subsequence approaching a finite endpoint would give a uniform extension past it. Hence a finite endpoint means $\|u\|\to\infty$.

Let $s=-t$ increase backwards. Apply the distance estimate to two points on the orbit and pass to the time derivative. This does not differentiate $\Phi$. We obtain
$$
 \|u_s\|\le c^{-1}\|R_J u_s\|\le C(1+\|u\|^2).
 \tag{4}
$$

## 2. Escape or the spectral bound

Put $y=\|u\|^2$, $z=\|A^{1/2}u\|^2$. The energy and enstrophy cancellations, the latter by scalar vorticity transport in two dimensions, give
$$
 y'=2\nu z-2(f,u),\qquad z'=2\nu\|Au\|^2-2(f,Au).
$$
Thus $z\le C y^{3/2}$ for $y\ge1$ by (4). With $Z=z-\Lambda y$, completing squares gives
$$
 Z'-2\nu\mu Z
 =2\sum_{\lambda\ne\Lambda}(\lambda-\Lambda)
 \{\nu(\lambda-\mu)\|u_\lambda\|^2-(f_\lambda,u_\lambda)\}
 \ \ge -2\nu\mu C_\mu. \tag{5}
$$
Both factors in the quadratic coefficient have the same sign, even below the cutoff. For $\Lambda=\lambda_1$, the conclusion for $\mu\le\lambda_1$ follows directly from the upper shells in (5) when the trajectory is already known complete with the required growth control. For $\mu<\lambda_1$ the growth comparison below uses a separate argument given in Section 4.

For $y>0$ put $v=u/\sqrt y$, $D=z/y$, $U=\|Av\|^2$, $V=U-D^2=\|(A-D)v\|^2$. Direct differentiation yields
$$
 D'=2\nu V-\frac{2}{\sqrt y}((A-D)v,f),\qquad
 (\log y)'=2\nu D-\frac{2}{\sqrt y}(f,v). \tag{6}
$$
At large $y$ the latter is positive since $D\ge\lambda_1$. For $D\ge\Lambda+d$ with any fixed $d>0$, the low fraction gives $V\ge\alpha(D-\Lambda)^2\ge c_d D^2$. For $y$ sufficiently large the error in $D'$ is at most $\nu V$, so $D'\ge\nu c_d D^2$ in that region. Once entered at large $y$, this region cannot be left in backward time and implies a finite endpoint.

If $Z>C_\mu$ with $\mu>\Lambda$ and the trajectory were complete backwards, then $Z-C_\mu$ would grow at least as $e^{2\nu\mu s}$ by (5). Thus $y\to\infty$ by (4) and the energy equation. If eventually $D\le\Lambda+d$ for $0<d<\mu-\Lambda$, (6) would give a strictly smaller upper exponential rate for $y$, hence for $Z\le d y$. Otherwise the finite-endpoint test applies. This proves the alternative for $\mu>\Lambda$. Conversely on any finite escape $D$ is unbounded by (6), and hence tends to infinity by the same test. On a complete trajectory satisfying (2) for just one $\mu>\Lambda$, $y'\le2\nu(\Lambda y+C_\mu)+2\|f\|\sqrt y$ gives at most exponential growth.

## 3. The endpoint $2/3$

Suppose there is finite escape and $\int e(x)\,dx<\infty$ on its tail, where $x=\log y$ and $e=(b_\Lambda-2/3)_+$. Write $b=b_\Lambda$. Equations (4) and (6) give $D\le C e^{x/2}$ and
$$
 \frac{d\log D}{dx}
 =\frac{V-((A-D)v,f)/(\nu\sqrt y)}
 {D(D-(f,v)/(\nu\sqrt y))}
 \ge (1-Ce^{-x/2})\frac{V}{D^2}-Ce^{-x/2}. \tag{7}
$$
This follows from $\sqrt V\le 1+V$ and the positive lower bound on $D$. Since $D\to\infty$, $V/D^2$ is bounded below by a positive constant. Hence $D\ge c e^{c' x}$ eventually, so $1/D$ is integrable in $x$.

For $D>\Lambda$ the high fraction is nonzero. Cauchy–Schwarz on the high spectral component gives
$$
 U/D^2\ge (1-\Lambda/D)^2/b,\qquad
 1/b\ge 3/2-(9/4)e .
$$
The second inequality is the tangent bound at $2/3$ with the favorable part dropped. Multiplying the bounds shows that for a fixed sufficiently large $K_1$,
$$
 F=U/D^2-3/2+K_1(1/D+e)\ge0.
$$
In (7) use $V/D^2=U/D^2-1$. For all sufficiently large $x$,
$$
 (\log(D e^{-x/2}))_x
 \ge \tfrac12 F-C(1/D+e+e^{-x/2}). \tag{8}
$$
The logarithm is bounded above. Adding the primitive of the integrable error gives a nondecreasing bounded function. Thus $F\in L^1(dx)$ on the tail and $De^{-x/2}\to d_0\in(0,\infty)$. This is the case that a comparison of exponents alone would allow.

By (4), $\|v_s\|\le\|u_s\|/\sqrt y\le C\sqrt y$. By (6), $x_s\ge cD$. Therefore $v$ is uniformly Lipschitz in $x$ on this tail, with some finite constant $L_v$. Fix $h>0$ with $h L_v<1/2$. There are $x_n\to\infty$ with $F+e$ tending to zero at both $x_n$ and $x_n+h$, by integrability of the sum with its translate. At both sequences $U/D^2\to3/2$ and $b\to2/3$ by the high-component inequality and the vanishing excess. The low component has bounded spectral support, so
$$
 \|(A/D-3/2)Q_\Lambda v\|^2
 = U/D^2-3+(9/4)b+o(1)\longrightarrow0.
$$
Thus for every fixed $\eta>0$ all but $o(1)$ of the high squared norm lies in the interval $[(3/2-\eta)D,(3/2+\eta)D]$ of eigenvalues. Yet $D(x_n+h)/D(x_n)\to e^{h/2}>1$. Choose $\eta$ so the intervals at the two times are disjoint for large $n$. Projection onto the first interval gives $\liminf\|v(x_n+h)-v(x_n)\|\ge\sqrt{2/3}$, contradicting the choice of $h$. This proves (3). Under (1) the excess is at most $K e^{-\delta x/2}$, ruling out escape, and hence proving (2) for $\mu>\Lambda$.

## 4. First-shell rigidity and attraction

Now let $\Lambda=\lambda_1$. A complete backward trajectory under the positive-fraction condition already satisfies $0\le Z\le C_{\mu_0}$ for fixed $\lambda_1<\mu_0<\lambda_2$, by Section 2. A violation at any $0<\mu\le\lambda_1$ would force unbounded $Z$ by (5). This proves the stated extension, including the implication from a violation to finite escape. Since $\lambda-\lambda_1\ge(1-\lambda_1/\lambda_2)\lambda$ above the first shell, (2) bounds the high $H^1$ norm. If $f$ is supported in the first shell then $C_\mu=0$ and $M$ is contained in that shell.

On the first eigenspace the vorticity is proportional to the stream function, so $B(a,a)=0$ and $S(t)a=u_*+e^{-\nu\lambda_1t}(a-u_*)$. Invariance and closure give $u_*\in M$. After translating, the graph map obeys $\Psi(rp)=r\Psi(p)$ for $0<r\le1$ and every $p$, hence for every $r>0$ by rescaling $p$. Conversely each such Lipschitz graph contained in that shell is positively invariant.

To check attraction for the full dynamics, in forward time the equalities preceding (5) give
$$
 \frac{d}{dt} Z_{\lambda_1}\le -2\nu\lambda_2 Z_{\lambda_1}.
$$
For bounded initial $L^2$ sets the value at time one is uniformly bounded. This follows also by the energy inequality up to time one and monotonicity of $Z_{\lambda_1}$ at positive times. Hence $b=Q_{\lambda_1}u$ decays in $L^2$ at rate $\nu\lambda_2$ for $t\ge1$. The low part $a=R_{\lambda_1}u$ satisfies
$$
 \|a_t+\nu\lambda_1(a-u_*)\|\le C(2\|a\|\|b\|+\|b\|^2)
$$
by first-shell cancellation and the low-test-mode estimate. Energy bounds $\|a\|$ uniformly on forward bounded-set trajectories. Integrating proves exponential convergence to $u_*$ at rate $\nu\lambda_1$, also in the required bounded-set sense after enlarging the prefactor for $0\le t\le1$. The attractor is $\{u_*\}$. This last attraction fact is elementary. The restriction on all possible extended graphs above the equilibrium is the point of the corollary.

## Scope

The argument only uses positive invariance and the global graph geometry for the necessity result. A graph over an arbitrary plane can have arbitrarily large slope. The proof gives no upper bound on that slope from exponential attraction of bounded sets. Even membership in the spectral region (2) does not construct a graph. See [source comparison and audit](review.md).
