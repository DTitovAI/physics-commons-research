# A three-interval optimum for dissipative qubit transfer

## 1. Answer

Consider [PC-1389](https://openrsi.foundation/openrsi-physics/commons/p/PC-001389/). We use the local thermal up/down generator of [Qian, #6589](https://github.com/OpenRSI-Foundation/physics-commons/issues/6589). In units with $\hbar=1$ the Hamiltonian and dissipator are
$$
 H=\epsilon(n_S+n_R)+u(t)(s_+r_-+s_-r_+),\qquad
 \mathcal D_R=\gamma_+\mathcal D[r_+]+\gamma_-\mathcal D[r_-],\qquad
 \mathcal D[L]\rho=L\rho L^\dagger-\tfrac12\{L^\dagger L,\rho\}.
$$
Lowercase letters act on the indicated sender or receiver. The receiver starts in $|0\rangle$. The two rates are positive. Put
$$
 \kappa=\gamma_++\gamma_-,\quad \delta=\kappa/4,\quad
 p=\gamma_+/\kappa,\quad \ell=\log((1-p)/p)=\epsilon/(k_BT).
$$
The bound is $|u(t)|\le U$ with real measurable controls on $[0,\tau]$. Neither an extra dephasing channel nor extra Hamiltonian controls are included. The usual positive temperature and gap give $0<p<1/2$. The formulas also work with every $0<p<1$ using $\ell$ as the thermal parameter.

**Theorem.** The following six triangles of protocols suffice for every input to the problem. In chronological order use the amplitudes
$$
  (v,-v,v)\quad\text{or}\quad(v,0,w),\qquad v,w\in\{-U,U\}
  \tag{1}
$$
for durations $x,y,z\ge0$ summing to $\tau$. The image of these triangles under the fidelity formula below is exactly the reachable fidelity interval. At **every** feasible fidelity some protocol in (1) attains the minimum entropy production among **all** bounded measurable protocols. The bound of three constant intervals is sharp, even allowing arbitrary constant amplitudes for a proposed shorter protocol.

Here is a value and protocol formula. For a constant amplitude $v$, set
$$
 H_d=\operatorname{diag}(1,-1),\qquad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad A_v=\delta H_d+vJ,
 \qquad E_v(t)=C_v(t)I+S_v(t)A_v.
$$
With $d=\delta^2-v^2$, $C_v,S_v$ are $\cosh(\sqrt d\,t),\sinh(\sqrt d\,t)/\sqrt d$ if $d>0$, are $1,t$ if $d=0$, and are $\cos(\sqrt{-d}\,t),\sin(\sqrt{-d}\,t)/\sqrt{-d}$ if $d<0$. For a row $(v_1,v_2,v_3)$ of (1) compute
$$
 M=e^{-\delta\tau}E_{v_3}(z)E_{v_2}(y)E_{v_1}(x)
   =\begin{pmatrix} A&C\\-B&Z\end{pmatrix},\qquad d_0=e^{-2\delta\tau}.
$$
Read
$$
 R=(1-2p)B+2p d_0 C,\quad
 F=\frac{1+B^2+2\eta R}{4},\quad \eta=-\sin(\epsilon\tau),\quad
 m=(1/2-p)(A^2+B^2)-p(C^2+Z^2). \tag{2}
$$
This is laboratory-frame entanglement fidelity against the identity transfer. A specified reference phase just changes the known coefficient $\eta$. In the rotating frame with no other phase correction take $\eta=0$. With optional optimal phase recovery replace $\eta R$ by $|R|$, handled by two signs with the corresponding sign constraints.

Write $h(t)=-t\log t-(1-t)\log(1-t)$ with continuous endpoints and
$$
 \lambda_\pm=p+\tfrac12\left(m\pm\sqrt{m^2+4p(1/2-p)d_0^2}\right),\qquad
 L(m)=h(\lambda_+)+h(\lambda_-)-\log 2-\ell(m+2p-1/2).
 \tag{3}
$$
At the requested $f$ retain exactly $F=f$ in (1). Let $m_-,m_+$ be the smallest and largest retained $m$. If the set is empty the request is infeasible. Otherwise the answer in physical units is
$$
 \boxed{\displaystyle\Sigma_{\min}(f)=k_B\min\{L(m_-),L(m_+)\}.} \tag{4}
$$
Use the durations giving the winning endpoint. Section 6 reduces evaluation to a scalar sweep with at most quartic level equations and gives a finite root prescription. There is no time-discretization limit. For $U=0$ or $\tau=0$ simply use the unique evolution. For a fidelity **floor** the same formula works with $F\ge f$ throughout, though our main question is equality.

Section 7 certifies an example with $f=7/20$ in which every optimizer starts with negative exchange, waits with exchange off and finishes with positive exchange.

## 2. From the channel to three independent real coordinates

We include the channel reduction to make the physical conventions checkable. The population, coherence and entropy equations below through the scalar cost are from [Qian's pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e392ba1892808afc52181dd31f1200a785295524/problems/PC-001389-result/proof.md). We close the remaining coherences using the same two-by-two matrix, then solve the fixed-time boundary problem.

Remove the bare rotation, which commutes with the exchange and preserves the dissipator. Define
$$
 \dot M=\begin{pmatrix}0&u\\-u&-\kappa/2\end{pmatrix}M,\qquad M(0)=I.
$$
Then $g=e^{\delta t}M$ solves $\dot g=A_u g$ on $\mathrm{SL}_2(\mathbb R)$ and $\det M=e^{-2\delta t}$. The squared norm of any column solution decreases at rate $\kappa$ times the square of its second entry. In particular $M$ is a contraction.

For a diagonal sender let $a,b$ be the two occupations and $\langle s_+r_-\rangle=i c$. The real part vanishes identically. The master equation gives
$$
 \dot a=2uc,\quad\dot b=-2uc-\kappa(b-p),\quad
 \dot c=u(b-a)-\kappa c/2,\quad
 \dot d_{11}=\kappa(pa-d_{11})
$$
for double occupation $d_{11}$. Thus for $V=\left(\begin{smallmatrix}a&c\\ c&b\end{smallmatrix}\right)$,
$$
 V-pI=M(V(0)-pI)M^T,\qquad d_{11}=ab-c^2.
$$
The second identity follows by differentiating and using the empty receiver. Changing the input excitation from zero to one changes $b(\tau)$ by $B^2$. For the mixed input $V(0)=\operatorname{diag}(1/2,0)$ the trace offset is $m$, and the eigenvalues of $V$ are (3). The single-excitation block of the density matrix has eigenvalues $\lambda_\pm-d_{11}$. Together with $d_{11}$ and $1-a-b+d_{11}$ these give the product spectrum of Bernoulli parameters $\lambda_\pm$, since $d_{11}=\lambda_+\lambda_-$. The only bare energy change is heat, $Q=\epsilon(a+b-1/2)$, because the exchange conserves total excitation. This proves (3) for the joint state with the receiver retained.

For the initial operator $|10\rangle\langle00|$, the expectations of $s_-,(1-2n_S)r_-,s_-(1-2n_R),r_-$ are $s,-iB,q,-iR$. Commuting each with the exchange and using $\mathcal D_R^*(1-2n_R)=-\kappa((1-2n_R)-(1-2p)I)$ gives
$$
 \dot s=-uB,\quad\dot B=us-\kappa B/2,\qquad
 \dot q=-uR-\kappa q+\kappa(1-2p)s,\quad \dot R=uq-\kappa R/2.
$$
The initial vector is $(1,0,1,0)$. With matrix entries now at time $t$, $s=A$ and
$$
 \binom{q}{R}=(1-2p)\binom{s}{B}+2p e^{-\kappa t/2}\binom{Z}{C}. \tag{5}
$$
Indeed the last summand solves the homogeneous second pair and supplies the missing initial data. Taking the Bell overlap restores the factor $-i e^{-i\epsilon\tau}$ multiplying $R$, proving (2). Conflating $R$ and $B$ would change the optimum.

## 3. Why a boundary theorem suffices

The reachable set at $\tau$ is compact. For a sequence of controls take a weak-star convergent subsequence in the bounded ball of $L^\infty$ (the predual is separable). Matrix solutions are uniformly bounded and equicontinuous, hence also converge uniformly on a subsequence. In the integral equation, uniform convergence of the matrices followed by weak-star convergence of the controls gives an admissible limit. Interpolating controls continuously gives a connected fidelity range.

For $p<1/2$ put $b_*=\lambda_+-p$ and $c_*=p-\lambda_-$. They are positive with constant product. Increasing $m$ increases $b_*$ and decreases $c_*$. The sign of $L'$ in the physical interior is the sign of
$$
 b_*[h'(p+b_*)-h'(p)]+c_*[h'(p-c_*)-h'(p)].
$$
The first summand is negative and decreases strictly as $b_*$ increases. The second is positive and decreases strictly as $c_*$ decreases. The denominator removed in taking this sign is $b_*+c_*>0$. Thus $L$ has no local minimum in the interior and its minimum on any compact set occurs at an extreme offset. The physical interval between feasible extremes has valid eigenvalues by monotonicity of both $\lambda_\pm$. Endpoint claims follow by continuity.

If $p=1/2$ one eigenvalue stays at $p$ and the other is $p+m<p$, so $L$ increases with $m$. For $p>1/2$ both eigenvalues lie below $p$. Write them as $p-b_*,p-c_*$ with $b_*\ge c_*>0$ of fixed product. Along $b_*=r e^t,c_*=r e^{-t}$ for $t>0$, $m$ decreases, and so does $L$, since $s[h'(p-s)-h'(p)]$ is strictly increasing for $s>0$ in its domain. The physical interval follows by the same parametrization. Thus for $p\ge1/2$ only a minimum of $m$ is needed.

For $p<1/2$ no extreme offset at fixed fidelity can occur in the interior of the reachable set relative to $\det M=d_0$. Hold $B,C$ fixed, hence keep fidelity unchanged. Unless both diagonals vanish, scale $A,Z$ by $e^t,e^{-t}$. The derivative of $m$ at zero is $2(1/2-p)A^2+2pZ^2>0$. If both vanish, vary either diagonal separately to get opposite changes. For $p>1/2$ the same scaling gives a strictly concave function when either diagonal is nonzero, excluding an interior minimum. At two zero diagonals turn on $Z$.

At $p=1/2$ increase $|Z|$ by the same argument if possible. The only outstanding case is $Z=0,A\ne0$. Then $BC=d_0\ne0$. Keep $A$ fixed, set $Z=(d_0-BC)/A$ and increase $|C|$ slightly, varying $B$ to keep $B^2+2\eta d_0 C$ fixed. This is possible since $B\ne0$, also with the sign in the phase-recovered formula locally fixed. It decreases $m$. All these variations preserve any fidelity floor as well.

Consequently **every** optimizer ends on the relative boundary. The argument also works at extreme fidelities, without a multiplier regularity hypothesis on the fidelity constraint.

## 4. Boundary controls at fixed final time

Assume $U,\tau>0$. Work in relative coordinates $g(\tau)^{-1}\widetilde g(\tau)$ near the identity and use the matrix logarithm there. These are three real coordinates in the trace-zero algebra. Define $J_t=g(t)^{-1}Jg(t)$ and similarly for any matrix. The endpoint differential in a direction $v-u$ with $|v|\le U$ is
$$
 \int_0^\tau J_t(v(t)-u(t))\,dt. \tag{6}
$$
This follows by variation of constants. Dependence on finitely many affine parameters in the control is smooth by the absolutely locally uniformly convergent iterated-integral series, with the same convergence after any fixed number of differentiations.

At a boundary endpoint some nonzero real functional $P$ is nonpositive on all vectors (6). Here are details to avoid a regularity assumption on the boundary. If no such functional existed, each unit covector would be positive on one vector from (6). Finitely many suffice by compactness, so zero lies in the interior of their convex hull by separation. They span, with a strictly positive combination equal to zero (offset a small multiple of their sum inside that hull). Write the controls as $u+\sum_i a_i(v_i-u)$ and the endpoint chart as $\Phi(a)$ with $\Phi(0)=0$. For small $r>0$, solve $\Phi(rb)/r=0$ near the positive coefficient vector $b$ of that combination. At $r=0$ the smooth extension is $D\Phi(0)b$, surjective in $b$. The implicit function theorem gives a solution with $rb$ positive and sum below one, still of full rank. Nearby controls then fill a neighborhood of the endpoint, a contradiction.

Let $K=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$ and write $h_0(t)=P((H_d)_t)$, $j(t)=P(J_t)$, $k(t)=P(K_t)$. Equation (6) gives $u=U\operatorname{sign}(j)$ almost everywhere where $j\ne0$, by maximizing the integrand. Using $[H_d,J]=2K$, $[H_d,K]=2J$, $[J,K]=2H_d$ and $\dot X_t=g^{-1}[X,A_u]g$ gives
$$
 \dot h_0=2u k,\qquad \dot j=-2\delta k,\qquad
 \dot k=-2\delta j-2u h_0 . \tag{7}
$$
In particular $j$ is continuously differentiable. Both $\delta h_0+U|j|$ and $h_0^2+k^2-j^2$ are constant by differentiation almost everywhere. On the zero set the derivative of $j$ vanishes almost everywhere there. The triple never vanishes since the three conjugated matrices form a basis.

All zeros of $j$ thus have the same $h_0$ and the same $|j'|$. If there are no zeros we have a constant pulse. If all zeros are simple there are finitely many, including possible endpoint zeros, by compactness and continuous differentiability. Section 5 shows that at most two are internal.

Suppose the zeros instead have $j'=0$. On their set $k=0$ and $h_0\ne0$, so (7) implies $u=0$ almost everywhere there (an absolutely continuous function has zero derivative almost everywhere on each level set). Between consecutive zeros on a component of $\{j\ne0\}$, the drive is a constant $v=\pm U$. Starting at a zero with $h_0=h_*$ and differentiating (7) gives
$$
 j(t)=2\delta v h_* S_v(t)^2
$$
in elapsed time. Hence any component bounded at both ends by zeros has length $\pi/\sqrt{U^2-\delta^2}$, possible only for $U>\delta$. Its normalized matrix is $-I$. There are only finitely many such components. At most two other components abut the time endpoints. The rest is a pause. Move all complete $-I$ pulses to the beginning, commuting them through the other factors, and use the sign of the initial pulse for all of them. They concatenate with that pulse, or form one if it was absent. This preserves both duration and endpoint. We obtain the second family in (1), including a pure pause. For $U\le\delta$ no merging is necessary.

## 5. Three simple switches imply an interior endpoint

Assume there are three consecutive internal simple switches at $t_1,t_2,t_3$. By conjugation with $H_d$ and changing the sign of the drive we may consider the sequence $-U,+U,-U,+U$. This change preserves interior and boundary. Let $j'(t_1)=s>0$. The next two slopes are $-s,s$. Both middle intervals have the same length $l$. In fact on a constant arc
$$
 j''=4(\delta^2-U^2)j+4v(\delta h_0+U|j|).
$$
The two initial-value problems coincide after changing sign, up to the first return to zero. With $C=C_U(l)$, $S=S_U(l)$ that return satisfies
$$
 0=sCS+2\delta U h_*S^2,\qquad h_*=h_0(t_1).
$$
Here $S\ne0$. Indeed in the oscillatory case $s C_U(t)+2\delta U h_* S_U(t)$ changes sign before the first positive zero of $S_U$ since it starts at $s$ and ends at $-s$. There are no positive zeros of $S_U$ in the other cases. Thus $h_*=-sC/(2\delta U S)$.

### 5.1. Differential and quadratic term

Use the common change of basis that makes $g(t_1)$ the identity (right multiply the trajectory by $g(t_1)^{-1}$, transporting $P$ accordingly). Denote the switch vectors $J_{t_i}$ in this basis by $V_i$. Set $c=1+2\delta^2 S^2>1$. Direct conjugation gives
$$
 V_1=J,\qquad V_2=cJ-2\delta CS K+2\delta U S^2 H_d,\qquad
 V_1+V_3=2cV_2. \tag{8}
$$
For the last equality conjugate to the second switch. The first and third vectors there are $E_U(l)J E_U(-l)$ and $E_{-U}(-l)J E_{-U}(l)$, whose non-$J$ components cancel. Thus the three vectors span precisely $\ker P$. With $k(t_1)=-s/(2\delta)$ we obtain
$$
 w=P([V_2,V_1])=4\delta CS h_*+4\delta U S^2 k(t_1)
 =-\frac{2s}{U}(1+\delta^2 S^2). \tag{9}
$$

Shift the switch times independently by $d_i$. Write $\Delta_i=u(t_i-)-u(t_i+)$ and $x_i=\Delta_i d_i$. The first derivative of the endpoint chart in this direction is $\sum x_iV_i$. Its second derivative evaluated by $P$ is
$$
 \sum_i\frac{j'(t_i)}{\Delta_i}x_i^2+
 \sum_{i>r}x_i x_r P([V_i,V_r]). \tag{10}
$$
To check the sign and factor, insert at each unshifted switch the matrix $\exp(-d_i A_{\rm after})\exp(d_i A_{\rm before})$ between the existing propagators. In the relative endpoint they are conjugated back by $g(t_i)$, latest on the left. The single-factor log has first derivative $\Delta_i V_i$ and second derivative the transported $[A_{\rm before},A_{\rm after}]=\Delta_i[J,A_{\rm before}]$. Expanding the log of the product through second order gives exactly (10).

For $x=(1,-2c,1)$ the first derivative vanishes. Each diagonal coefficient is $-s/(2U)$. By (8) the three bracket evaluations in order $(2,1),(3,1),(3,2)$ are $w,2cw,w$. The second derivative is therefore
$$
 -\frac{s}{2U}(2+4c^2)-2cw=\frac{s}{2U}(4c-2)>0. \tag{11}
$$
The strict sign holds even for arbitrarily short switch spacings.

### 5.2. Openness of the endpoint family

Choose also a closed subinterval strictly inside one of the nonzero arcs where $j$ has one strict sign. On it replace $u$ by $(1-\rho)u$ with $\rho\ge0$ small, leaving the three shifts free. This gives a smooth endpoint family, extending algebraically to signed $\rho$. Its $\rho$ derivative has strictly negative pairing with $P$ by (6).

Use two shift directions spanning $\ker P$, plus the null direction of (11) with parameter $t$. By the implicit function theorem set both tangential endpoint coordinates and the $P$ coordinate to zero, solving for the first two directions and $\rho$ as functions of $t$. The three first derivatives vanish at zero. The $P$ equation at second order gives $\rho''(0)>0$ by (11) and the negative $\rho$ derivative. For small nonzero $t$ the solution has $\rho>0$, strictly ordered switches and full rank in the three solved variables. All those variables can now vary in an open neighborhood while keeping the control admissible. The original endpoint is interior. This contradiction proves the bound of two simple switches.

Sections 3–5 prove (1)–(4). In particular each feasible equality has its own attaining protocol in the list. The proof never has to replace an exact-fidelity condition by a tolerance.

## 6. Finding the endpoint values

Here are explicit ways to use the six small problems. Feasibility can also be tested using the overall least and greatest $F$ on the six triangles. Indeed the original fidelity image is connected and the optimal-protocol theorem gives a representative in the list for every point of that image.

**One-dimensional sweep.** Choose the middle duration $y$. Put $r=z-x$, so $|r|\le\tau-y$ and $x,z=(\tau-y\mp r)/2$, respectively. The first and last generators have the same squared frequency $d=\delta^2-U^2$. For $d\ne0$, each entry of the product is affine in $C_U(r),S_U(r)$ at fixed $y$. Expand the four products of $C_U,S_U$ at $x,z$ by the addition rules, for example $2d S_U(x)S_U(z)=C_U(x+z)-C_U(r)$. For $d=0$ the entries are quadratic or lower in $r$.

When $d>0$ use the coordinate $q=\tanh(\sqrt d\, r/2)$. When $d<0$ cover $[-\tau,\tau]$ by finitely many closed intervals of length less than $\pi/\sqrt{-d}$, with centers $r_0$, and use $q=\tan(\sqrt{-d}(r-r_0)/2)$ on each. For $d=0$ take $q=r$. The entries have a common positive denominator and numerators of degree at most two in $q$, by the half-angle formulas. Thus $F=f$ is polynomial of degree at most four after clearing denominators. Use both sign branches with sign checks if allowing phase recovery. Keep the allowed roots, invert the coordinate, and use (2). When the equation vanishes identically, minimize and maximize the rational function $m$ on the permitted intervals by endpoints and derivative roots. Include isolated feasible points. A constant objective needs only one feasible point. This rule also applies to the intervals resulting from a floor. It leaves a single real parameter $y$.

**Finite scalar root characterization, including degeneracies.** The following details specify how to take that last extremum without assuming simple crossings. All root and sign operations in this paragraph are exact mathematical operations. We give no bit-complexity or zero-decision claim for arbitrarily supplied real data.

1. On each chart split the $y$ interval at the finitely many changes of which $r$ endpoints are active. The bounds on $q$ are analytic on a neighborhood of each resulting closed nonempty interval. The polynomials in $q$ for feasibility and the numerator and denominator of $m$ have real analytic coefficients there. Include both endpoint polynomials and the numerator of $\partial_q m$ in the list.
2. Work over the field of fractions of real analytic functions on such a neighborhood, shrinking to a connected interval if needed. Drop identically zero polynomials for root finding, retaining their truth values in the tests. Take distinct monic irreducible factors of the nonconstant polynomials in $q$. Cut at zeros and poles of nonzero scalar factors, leading coefficients, denominators, discriminants and pairwise resultants. These cuts are finite since each relevant numerator or denominator is analytic across the closed interval and not identically zero. Handle cut points directly by the fixed-$y$ rule, including the original endpoints.
3. Between cuts the ordered real roots are simple separate analytic branches of the factors. All feasibility signs on a branch or between consecutive branches are constant (including identically zero signs). A fiber extremum can be taken on a root branch by the preceding sweep, also when the entire feasible interval is constant in cost. For a factor $P(y,q)$ add cuts from its resultant with the cleared numerator of
$$
  m_y P_q-m_q P_y .
$$
Only branches on which the denominator of $m$ is nonzero are needed. If the resultant vanishes identically, irreducibility implies that the numerator vanishes on the entire branch, so its offset is constant. Otherwise include all exceptional zeros and poles as before. The implicit derivative formula now makes each remaining feasible branch constant or strictly monotone in offset.
4. Evaluate all special fibers and one representative for each constant branch. Extrema exist by compactness, and a strictly monotone open branch cannot contain a global extreme in its interior. This proves the prescription. In the zero-dimensional case only special fibers are needed.

This characterization involves univariate real roots including transcendental ones in $y$. In particular, the three-interval result neither presupposes numerical detectability of a multiple root nor promises elementary expressions for durations. An optimizer is obtained directly from its two durations.

## 7. A certified example requiring three intervals

Take $\tau=U=1$, $\gamma_+=1$, $\gamma_-=3$, $\epsilon=3\pi/2$ and $k_BT=\epsilon/\log 3$. Then $\delta=1$, $p=1/4$, $\eta=1$. At $f=7/20$ our result is
$$
 0.308135216 < \Sigma_{\min}/k_B < 0.308135218 .
$$
The optimizer is unique up to null sets. Its successive amplitudes are $(-1,0,1)$ and its first and last durations obey
$$
 0.0098170 < x < 0.0098174,\qquad
 0.4864642 < z < 0.4864647.
$$
The middle duration is $1-x-z$. The first and last durations are the unique joint root of $G=2/5$ and $H=0$ in the displayed duration rectangle. The narrow numerical bounds in [checks.txt](checks.txt) are rounded outwards.

**Certificate and its logic.** Run [check.py](check.py) with Python 3.9 or newer and assertions enabled. All bounds use integer operations. In this case $E_{\pm1}(t)=I+tA_{\pm1}$, $E_0(y)=\operatorname{diag}(e^y,e^{-y})$. Write
$$
 G=B^2+B+e^{-2}C,\qquad W=A^2+B^2-C^2-Z^2=4m,\qquad
 H=G_xW_z-G_zW_x.
$$
The target is $G=2/5$. The two offset extremes on the triangles are on an edge or satisfy $H=0$ in the interior, by the implicit function theorem, including the case $\nabla G=0$. Every optimizer must realize an extreme offset by the strict sign test of Section 3. In differentiating the product $E_3 E_2 E_1$ with $y=1-x-z$, the $x$ derivative is $(v_1-v_2) E_3 E_2 J E_1$ and the $z$ derivative is $(v_3-v_2) E_3 J E_2 E_1$. Both get the common scale $e^{-1}$.

The program covers all triangles by recursive bisection of $x,z$ and also covers all three edges separately. Empty boxes and boxes excluding the level are discarded. In the two-dimensional search only, boxes excluding $H=0$ are discarded too. The retained offset hull bounds the true extremes. Evaluating $L$ at the two hull endpoints gives a lower bound by Section 3. All logarithm arguments are checked positive. The edge-only lower bound exceeds $0.308173$. For an upper bound fix a dyadic $x$ near $0.00981715$ in the $(-1,0,1)$ pattern and bracket a sign change of $5G-2$ in $z$. The interval estimate covers an actual equality by continuity. This witness need not itself minimize.

Only interior boxes in the indicated pattern can match that upper bound. The hull of their time boxes lies strictly inside the displayed duration rectangle. Round this larger rectangle outwards to the integer grid for the final box. The routine called "unique" encloses the four entries of the derivative matrix of $(G,H)$ on this **whole** box by differentiating the explicit product twice. The interval determinant excludes zero. The same enclosure applies to the entrywise average of the derivative along every segment there. Integrating along a segment rules out two different roots. Existence follows from attainment and the exclusions already proved. In this example the full-return arcs of Section 4 are impossible since $U=\delta$. Therefore every optimizer itself has a listed form. In particular an optimal protocol using two arbitrary constant amplitudes would have to use an edge of one of the patterns. All such edges have strictly higher cost at the requested level. This proves sharpness.

For reproducibility the integer scale is $2^{70}$. Products and divisions round outwards. The exponential on $[-1,1]$ uses monotonicity and a degree-25 Taylor polynomial with error at most $3/26!$. Logarithms are scaled to $[1,2]$ by powers of two and evaluated as twice the first thirty terms of the inverse hyperbolic tangent at $(t-1)/(t+1)$. The positive tail is below $3(1/3)^{61}$. Square roots use integer square roots. The program checks both tail allowances against its scale. The finite certificate is used for the example and necessity of three pieces only. The general bound and optimization formula are analytic.

### What if the two rates are only part of the noise model?

The specification by rates matters. If further arbitrary Markovian terms are allowed without being specified, the two rates alone cannot even decide feasibility. Add a pure dephasing term $(\Lambda/2)\mathcal D[1-2n_R]$, keeping both rates unchanged. This adds $\Lambda$ to the damping of $c,B,R$ in the physical equations of Section 2 (here $B$ denotes the first coherence amplitude there, and the matrix reduction is no longer used). Put $\nu=\kappa/2+\Lambda$. For each of the two diagonal inputs $|c|\le U/\nu$ by $|b-a|\le1$. Thus the difference of final receiver populations has absolute value at most $4U^2\tau/\nu$. Also $|q|\le1$ since the adjoint channel is unital completely positive and contracts operator norm, and this expectation is a matrix entry of the evolved observable. Consequently $|R|\le U/\nu$. Taking the Bell overlap directly gives
$$
 |F-1/4|\le (U^2\tau+U/2)/\nu .
$$
At $\Lambda=20$ the example's fidelity is impossible, whereas it is attained for the two-jump model. Thus the above answer specifies precisely the generator for which it gives a frontier. We do not claim a three-piece theorem for individually specified additional dissipators.

## 8. Prior work and scope

* [Qian #6589](https://github.com/OpenRSI-Foundation/physics-commons/issues/6589) obtained the seven-variable dynamics, the trace-offset objective and the endpoint sign test in the positive temperature case, and an outer approximation converging with the time mesh. We use these results and give derivations in Sections 2–3. The extra column identity, fixed-time endpoint argument, bounded list of protocols and sharp three-piece example are the steps beyond that approximation.
* [Agrachev and Motta, Sections 3–5](https://arxiv.org/pdf/2312.11317) analyze the switching geometry on the same matrix group for maximal growth. The classification of switching patterns is classical. For second-order switching tests in the Agrachev–Gamkrelidze tradition see also [Sachkov on the Cartan group](https://control.botik.ru/wp-content/files_mf/1580461956SF_Cartan3.pdf). Sections 4–5 prove the sign and the fixed-time interior conclusion here directly, without a free-time or asymptotic transversality condition.
* A useful geometric comparison is the planar Dubins car, for which the analogous circular–straight–circular and three-circular-arc boundary patterns are known. See [Bae and Choi, Proposition 1, crediting Patsko et al.](https://arxiv.org/pdf/2509.17076#page=4). The planar dynamics differ from the matrix evolution in Section 2. We claim the control reduction for this thermal channel, with the explicit calculation for its matrix group, without claiming priority for the pattern types.
* For the thermodynamic communication context see [Roadmap, Section XIX](https://arxiv.org/pdf/2504.20145#page=44), [Yadav and Wolpert](https://arxiv.org/pdf/2410.14920), and [Freitas, Harunari and Esposito](https://arxiv.org/pdf/2609.25934). These provide motivation and related costs. The detailed two-qubit control specification used here is the Commons statement.
* The result is for retained output, the stated exchange and the two thermal jumps. Extra pure dephasing, a bandwidth or slew-rate constraint, a second quadrature or input-dependent controls would give different problems. The reported year on the site does not date this precise model.
