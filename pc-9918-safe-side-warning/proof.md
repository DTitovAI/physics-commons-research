# How close is the basin boundary? Early warning from the safe side with joint inputs

**PC-9918.** We give a sufficient-conditions answer, with an abstaining diagnostic and limits of identification. It covers a multidimensional slow mode approaching a regular fold or an interacting, cusp-scale regime. Both signals are estimated at the **same joint input**. The distance is to the complement of the actual frozen basin in a specified state metric. In particular fast transients and a tilted separator matter. No fitted normal form is assumed to be exact in the general result. One needs a uniform local remainder bound and enough information in the relevant directions. All the drift probes can lie on the attracting side, even with exactly correlated controls.

## 1. What is predicted

Write $\dot x=f(x,u)$ in fixed physical state units, $x\in\mathbb R^p,\ u\in\mathbb R^j,\ j\ge2$. Allow arbitrary smooth interaction of the drivers. For the frozen input $u$, a tracked attracting equilibrium $e$, its attraction basin ${\cal B}$ and the spectral abscissa of its Jacobian, use
$$
 \lambda=-\max\Re\sigma(D_x f(e,u)),\qquad
 D=\inf_{x\notin{\cal B}}\|x-e\|_2.
$$
Require existence of a unique forward flow at least until exit from the verification region. Convergence to $e$ includes forward existence. A small $D$ specifies the least size of an initial displacement that can prevent recovery. We choose this geometric notion of basin resilience. Noise escape times and potential barriers require other information.

**Rule.** For each specified window obtain simultaneous drift and derivative bounds at the current joint input (Section 4). Certify a local stable branch and the distance interval (Section 2), bounding the recovery rate over the same set of admissible fields. Report a loss only when the new upper endpoint is below the previous lower endpoint, and a threshold warning only when the upper endpoint is below the chosen safety margin. Report a change of recovery separately. If intervals overlap on a requested comparison or any test fails, withhold that comparison. Under the observation model all asserted comparisons are simultaneously valid with probability at least $1-\alpha$. In Section 3 the relative widths tend to zero under explicit scaling, so fixed relative changes can be resolved. For a supported family of control directions a further test measures distance to a fold in **driver space**.

This is a diagnostic of frozen equilibria. The forcing need not move along a known one-parameter normal form. To identify these equilibria with a changing regime, require branch continuity and tracking, for example by monitoring that the actual state lies in the certified inner core below at each window. A sufficient continuous-time bound is available if the drift contracts in a fixed norm with logarithmic norm at most $-\kappa(t)<0$ on a convex tube around the moving branch. The tracking error is then bounded by
$$
 e^{-\int_{t_0}^t\kappa}\|x(t_0)-e(t_0)\|
 +\int_{t_0}^t e^{-\int_s^t\kappa}\|\dot e(s)\|\,ds.
$$
Use this only if the bound stays inside that tube, by the scalar differential inequality and first exit. A physical state error at most $\rho$ changes the distance to the frozen complement by at most $\rho$ by the triangle inequality. No guarantee about tracking follows from a slow external clock alone. No date of collapse or rate-induced transition is inferred.

## 2. A finite certificate, valid in fitted coordinates

All checks are on a bounded domain at one frozen input. Choose a tentative origin $e_0$, a unit vector $v$, a covector $w$ with $wv=1$ and $Q=I-vw$. Use
$$
 x=e_0+tv+y,\quad t=w(x-e_0),\quad y=Q(x-e_0),\quad
 \dot t=l(t,y),\quad \dot y=g(t,y).
$$
Let $\gamma=\|w\|_2$. Give $\ker w$ a fixed inner-product norm $|\cdot|_f$, possibly adapted to a nonnormal fast block. Use $\|Q\|_{2\to f}$ in conversions. These coordinates can be estimated. They need not be the true eigencoordinates.

Require the following strict margins, uniformly for the drift enclosure. Choose positive $L,Z,\beta_0$, nonnegative $P,d,m$. On $|t|\le L, |y|_f\le P+Z$, assume the symmetric part of $D_y g$ in the fast metric is at most $-\beta_0 I$, and
$$
 |g(t,0)|_f\le\beta_0 P,\quad |g_t|_f\le\beta_0 d,\quad
 \|D_y l\|_{f\to\mathbb R}\le m.
$$
For each $t$ there is a unique $\psi(t)$ in the fast ball of radius $P$ with $g(t,\psi(t))=0$. Indeed the frozen-fast vector field points inward or tangent there by the symmetric-part bound, and its time-one map contracts. Its fixed point is an equilibrium by uniqueness and time translation. For $P=0$ it is zero. Then $\psi'=-g_y^{-1}g_t$ has norm at most $d$. Set $F(t)=l(t,\psi(t))$. Choose $k>0$ with
$$
 \beta=\beta_0-dm>0,\qquad k\beta>m,\quad kd<1,\qquad \beta Z>d\sup_{|t|\le L}|F(t)|.
$$
Find $0<\eta,\ a,\ b$ such that
$$
 2\eta+kZ<a<b,\qquad b+kZ\le L.
$$
Require $F(-\eta)>0>F(\eta)$, $F'<0$ on $[-\eta,\eta]$, $F>0$ on $[-a,-\eta]$, $F<0$ on $[\eta,a]$, and $F>0$ on $[b,b+kZ]$. Reflect the coordinate if needed. Define
$$
 D_-=\frac{a-2\eta-kZ}{\gamma},\qquad D_+=\frac{b+\eta+kZ}{\gamma},
 \qquad \|Q\|_{2\to f}D_+ +2P < Z.                    \tag{1}
$$

**Finite theorem.** The selected root $t_0\in[-\eta,\eta]$ determines an attracting equilibrium $e=e_0+t_0v+\psi(t_0)$, and $D_-\le D\le D_+$.

**Proof.** With $z=y-\psi(t)$ and $r=|z|_f$, we have
$$
 |\dot t-F(t)|\le mr,\qquad D^+r\le-\beta r+d|F(t)|.
$$
Use the one-sided upper derivative also at zero. In particular $r=Z$ points inward. In $[-a,a]$, $V=|t-t_0|+kr$ satisfies
$$
 D^+V\le-(1-kd)|F(t)|-(k\beta-m)r.
$$
This holds also at $t=t_0$. Points within $D_-$ of $e$ have $r<Z$ by (1), and $V<a-\eta$. They stay inside, and converge by strict decrease on compact sets away from the equilibrium (locally $F'(t_0)<0$). This also proves local exponential stability.

For the upper bound consider the closed tube
$$
 t+kr\ge a,\qquad t-kr\le b,\qquad r\le Z.
$$
On the first face, $a-kZ\le t\le a$, the upper derivative of $t+kr$ is strictly negative by the same estimates. On the second, $b\le t\le b+kZ$, the lower derivative of $t-kr$ is strictly positive. Only these two faces permit exit. They are disjoint. Follow the segment $e+s w^*/\gamma,\ 0\le s\le D_+$. It stays within the coordinate domain, with $r<Z$, and goes from strictly left of the first face to or beyond the second. Up to first contact with the second, take the subsegment beginning at the last contact with the first. It is inside the tube. First exits by either face are relatively open sets of initial points on that subsegment, by strict transversality, continuous dependence and the inward fast face. Each set contains its own endpoint, counting immediate exit. Connectedness forces a point with no exit. Its trajectory stays in the compact tube, disjoint from $e$, and cannot converge to $e$. This is the upper bound, regardless of what happens to trajectories that leave the chart. In particular the argument does not presume that all escaping points never return. $\square$

**Implementation with intervals.** Enclose $\psi$ by solving the contracting fast equation or by testing residuals: error is at most the residual norm divided by $\beta_0$ in the domain. For intervals of $t$, enlarge by the slope bound. Evaluate $F$ and
$F'=l_t-l_y g_y^{-1}g_t$ on the resulting boxes. One can bound root locations by subdivision of $[-\eta,\eta]$. Bound the spectral abscissa of the original Jacobian there, e.g. by isolating its simple slow root with the block equation in Section 3 and excluding other roots near the axis. The trial coordinates and bounds are shared, the unknown field and its root may vary. All sign and separation decisions must hold for the entire enclosure. With strict margins, finer subdivision and rigorous residual bounds can be used. A failed enclosure gives no decision.

## 3. Why the test works near interacting folds

We give a quantitative regime in which this procedure resolves a shrinking basin. The hypotheses may be imposed on a reference field fitted from observations, with simultaneous errors below. They also give a deterministic theorem with zero fitting error.

Center at a stable equilibrium of the reference field, suppressing the input. Assume a simple slow eigenvalue $-\lambda<0$ tending to zero, normalized right and left vectors $v,w$ as before, and uniformly bounded projections and fast metrics with uniformly bounded inverses on their spaces. Require the fast block $A_f$ to have symmetric part uniformly negative in that metric. A uniformly separated Hurwitz block with bounded entries in fixed dimension admits such metrics by the Lyapunov equation and compactness. Assume a uniform fourth derivative bound and bounded lower derivatives on the design box. Write $B=f''/2,\ C_3=f'''/6$ for the reference state derivatives there at the origin. Then
$$
 \psi(t)=K t^2+O(t^3),\quad K=-A_f^{-1}QB(v,v),\qquad
 F(t)=-\lambda t+q t^2+c t^3+O(t^4),
$$
$$
 q=wB(v,v),\qquad c=wC_3(v,v,v)+2wB(v,K).
$$
These formulas follow by substituting in the fast equation and then in the slow one, using $w D_x f\,Q=0$. The Taylor derivative errors have orders one lower by differentiating the implicit equation. Omitting the fast correction can give the wrong leading distance.

Choose a scale $h\downarrow0$, with a state box of sufficiently large constant times $h$, and put
$$
 P_h(s)=-s+Q_hs^2+C_hs^3,\qquad Q_h=qh/\lambda,\quad C_h=ch^2/\lambda.
$$
Require bounded $Q_h,C_h$, $h^3=o(\lambda)$, and a positive simple root $R$ bounded above and away from zero, with $P'_h(R)\ge c_0>0$. Require a uniform inward margin before the first exit on both sides, for example
$$
 -\operatorname{sgn}(s)P_h(s)\ \ge c_0 |s|\min(1,R-|s|),\qquad 0<|s|<R .
$$
One can decrease $c_0$ for this last condition. Tied distances on the two sides are allowed. These conditions are tests on a cubic. Degeneracy of its outer root or loss of control of the remainder triggers abstention.

Suppose the admissible drifts differ from the reference on the box by at most $\delta$ in value and $\delta/h$ in state derivative, in equivalent fixed norms, with $\delta=o(\lambda h)$. Set
$$
 \varepsilon=h+h^3/\lambda+\delta/(\lambda h).
$$
Then for each admissible field, writing $D_{\rm true},\lambda_{\rm true}$ at its nearby stable equilibrium,
$$
 D_{\rm true}=\frac{h}{\gamma}(R+O(\varepsilon)),\qquad
 \lambda_{\rm true}=\lambda(1+O(\varepsilon)).               \tag{2}
$$
In particular the center and slow direction need not be observed exactly.

**Derivation.** In the reference coordinates the slow-fast off-diagonal derivatives are $O(h+\delta/h)=O(h)$. Here $\lambda=O(h)$ follows from $P_h(R)=0$ and bounded derivatives. The fast contraction remains uniform, with $P=O(h^2+\delta)$, $d,m=O(h)$. The fast nullclines of an admissible and the reference field differ by $O(\delta)$ by the residual bound and their derivatives by $O(\delta/h)$ using the inverse formula and bounded reference second derivatives. Therefore every true scalar reduction divided by $\lambda h$, at $t=hs$, differs from $P_h(s)$ by $O(h^3/\lambda+\delta/(\lambda h))$ in value and first $s$ derivative on fixed bounded intervals.

Take $k=K_1h$ sufficiently large in coefficient, then $Z=K_2h$ with $K_2$ large enough for (1), and $L$ a fixed multiple of $h$ extending beyond the roots tested. These choices are consistent: choose the domain and $K_2$ first from the bound on $R$ and norm conversions, then choose $K_1$ for that domain. The fast inward inequality holds since $\sup|F|=O(\lambda h)$. Choose $\eta=K_3h\varepsilon$, $a=h(R-K_4\varepsilon)$, $b=h(R+K_4\varepsilon)$, with constants large enough for the strict inequalities. The scaled derivative is negative near zero, and positive uniformly just beyond $R$. The inward margin gives the remaining signs. Since $kZ=O(h^2)$, (1) proves the distance estimate.

In the same coordinates the true Jacobian at its equilibrium has blocks $l_t,l_y,g_t,g_y$. It has one real simple eigenvalue $\nu$ near zero, by uniform separation and continuity from the reference block form. All other eigenvalues stay uniformly in the left half-plane. The equation
$$
 \nu=l_t-l_y(g_y-\nu I)^{-1}g_t
     =F'(t_0)+O(h^2|\nu|)
$$
follows by the resolvent identity. The scaled derivative bound at $t_0/h=O(\varepsilon)$ gives the rate in (2). This avoids estimating a small cusp eigenvalue by a generic matrix perturbation bound on the center displacement.

Thus a rate trend predicts a distance trend when the multiplier $hR/(\lambda\gamma)$ is stable enough relative to the trend, as can be tested by intervals. At a regular fold with $q$ positive and bounded away from zero, $h\asymp\lambda$, one obtains $D\sim\lambda/(q\gamma)$. At the cusp scale $\lambda\asymp h^2,\ q=O(h)$ the cubic affects the leading coefficient. This distinguishes two sources of error in a rate-only warning, changing softening and changing tilt.

### Optional control-space output

At a regular fold let $U$ be a subspace of joint control variations in fixed units. For a specified oriented branch suppose $q>q_0>0$ and the restricted gradient $\ell=wD_u f|_U$ has norm bounded below. Now demand bounds in a neighborhood in $U$, including $C^2$ bounds certifying positive scalar curvature and transversality. If $h\asymp\lambda$, then the distance along $U$ to the nearest local saddle-node of this branch is
$$
 \frac{\lambda^2}{4q\|\ell\|}(1+o(1)).
$$
Indeed in the present chart eliminate the fast variables for input increment $b\in U$ of size $O(\lambda^2)$. At $|t|=O(\lambda)$ the reference reduction is
$-\lambda t+q t^2+\ell b+O(\lambda^3)$, since the slow-fast linear term vanishes at the origin, and mixed remainders are $O(|t|\|b\|+\|b\|^2)$. The minimum in a fixed sufficiently large multiple of this interval is $-\lambda^2/(4q)+\ell b+o(\lambda^2)$ uniformly including admissible field errors $o(\lambda^2)$ in value. The interval endpoints can be made positive throughout that control ball. Curvature stays positive and the derivative in the direction $\ell^*/\|\ell\|$ stays positive. Thus smaller radii by a fixed relative amount cannot reach a fold, and a displacement along that direction larger by the same fraction crosses one. At the minimum the fast block is invertible, the Schur complement vanishes and the simple zero and nonzero curvature and forcing derivative give the saddle-node. For finite certification bound the minimum on the smaller ball and test it on a crossing ray with interval bounds on these derivatives. This output concerns the chosen supported directions and the local branch. It cannot be inferred from current-input coverage alone.

## 4. A drift enclosure with simultaneous, adaptive and singular designs

Assume resolved state coordinates (or a known reconstruction with errors charged below). One observation of coordinate $a$ has form
$$
 Y_{ia}= f_a(x_i,u_i)+b_{ia}+\xi_{ia},\qquad |b_{ia}|\le b_0.
$$
States and forcings are available before the corresponding innovation. Conditional on the past and these predictors, each innovation has centered sub-Gaussian moment bound $\exp(\sigma^2 z^2/2)$ at argument $z$. Cross-coordinate independence is unnecessary. Examples include short tendency measurements with known averaging error, or increments divided by the sampling time with a justified bias bound for changing forcing and state and a corresponding noise proxy. If a driver is unavailable, one needs a justified error bound for its effect, or an identifiable effective drift at the target. Endogenous unmeasured forcing correlated with the innovations is outside the guarantee. Driver-dependent noise variances can use a uniform upper bound or predictable whitening with the bias and design rescaled too.

For a finite predeclared menu of $M$ designs (windows, scales, centers and boxes), use all joint monomials of degree at most three in scaled state and input coordinates. Include mixed terms. Centers may instead use independent pilot information. Keep the scaled sample and evaluation boxes bounded. Use scale $h$ for all coordinates here. More general widths are allowed with their own Taylor error bounds. Let $\phi$ be a column of features, $X$ the matrix of sample rows, $G=I+X^*X$. For each output coordinate assume the joint Taylor coefficient vector has known norm bound $S$ and a known fourth-derivative bound gives value remainder $B_4 h^4$ on the boxes. Include a bound of the same form for each scaled first derivative, and scaled second derivative if used, enlarging $B_4$ as needed. Use
$$
 \hat\theta=G^{-1}X^*Y,\quad
 A=S+\sqrt n(b_0+B_4 h^4)+
 \sigma\sqrt{\log\det G+2\log(pM/\alpha)}.
$$
For every target row $r$, a transposed feature or scaled derivative feature, enclose the corresponding value by
$$
 r\hat\theta\ \pm\ \left(B_4h^4 + A\sqrt{rG^{-1}r^*}\right).             \tag{3}
$$
Divide derivative bounds back by their coordinate scales. The supremum for the relevant rows on the verification box, with fixed norm conversion, gives the $\delta$ of Section 3. For a comparison at the current joint input only state derivatives and values are needed. The control-space test requires coverage for its extra rows.

Here are details of the probability bound, following the self-normalized method of [Abbasi-Yadkori, Pál and Szepesvári](https://arxiv.org/abs/1102.2670). For fixed vector $z$ the expectation of $\exp(z^* X^*\xi/\sigma-\|Xz\|^2/2)$ is at most one by sequential conditioning. Mixing $z$ against a standard Gaussian yields
$\exp(\|X^*\xi\|^2_{G^{-1}}/(2\sigma^2))/\sqrt{\det G}$ by completing the square. Markov's inequality and a union bound give the stated stochastic term, with zero noise handled directly. The design may depend on previous observations subject to predictability. For the bias and remainder vector $b'$, $\|X^* b'\|_{G^{-1}}\le\|b'\|$, and regularization costs at most $S$. Cauchy-Schwarz now proves (3) simultaneously for every evaluation in the boxes, including points selected after fitting. Use fixed windows or predictable inclusion rules, and include any choice among designs in the coverage budget. One may use summable error allocations in place of a finite menu.

**Information needed.** It suffices that the requested row leverages in square-root form are $O(n^{-1/2})$, with
$$
 b_0+B_4h^4+(S+\sigma\sqrt{\log(n+1)+\log(pM/\alpha)})/\sqrt n
       =o(\lambda h)
$$
in fixed dimension with fixed design bounds. Full joint rank is unnecessary. For example probe a fixed scaled tensor grid in an open subset of the stable side with four distinct levels per state coordinate, and at four offsets on a joint forcing line leading to the current input, then repeat. On this subspace every required value and state derivative of a cubic lies in the span of the sample rows by interpolation. The nonzero normalized design eigenvalues are bounded below on the repeated grid. If co-variation forces the samples onto a line, a transverse driver derivative generally has nonvanishing leverage. The actual samples must stay on a usable attracting branch. When keeping probes safe requires much smaller driver offsets, use narrower known widths, accounting for their effect on the requested driver derivatives. One-sided sampling is an information condition, not a guarantee that a single uncontrolled trajectory supplies it.

## 5. Checks and boundaries of inference

**Exact tilted example.** Use physical coordinates $(x,y)$, $t=x+12y/5$, $\dot y=-y,\ \dot x=F(t,u)-(12/5)\dot y$. Then $\gamma=13/5$, $|Q(x,y)|_f=|y|$ in the scalar fast coordinate. Let $h=1/16$ and
$$
 F=-h(1+u_1)t+(1+3u_1u_2)t^2.
$$
At the joint inputs $(0,0),(1,1)$ the rate doubles from $h$ to $2h$. The positive root moves from $h$ to $h/2$, and the true distance to its entire invariant line is the root divided by $13/5$. It halves. The distance to the unstable equilibrium would be too large by the factor $13/5$. These are comparisons of frozen snapshots. An ordinary fold with these frozen relative drifts is also obtained by translating about the stable root of $\dot T=qT^2-\mu,\ \mu=\lambda^2/(4q)$, where $q=1+3u_1u_2$.

For a cusp-scale check use $F=-h^2(1+u_1)t+(3+u_2)ht^2-t^3$ at $(0,0)$. This is the drift of the cusp $\dot T=-T^3+2h^2T+h^3$ in $t=T+h$. The first positive separator has $R=(3-\sqrt5)/2$. To test the fast correction separately use
$$
 \dot t=-h^2t+3ht^2-2t^3+ty,\qquad \dot y=-y+t^2.
$$
The fast nullcline gives exactly the preceding scalar cubic, whereas setting $y=0$ predicts the first positive root $h/2$. The correct nearest saddle coordinate is $hR$. Equation (2) estimates the distance in this coupled case, without asserting the stable manifold is a straight line.

**Reproducible finite margins.** For the first two scalar drifts in the tilted example assume the fast law and triangular structure are known, and the unknown slow drift on the driver line is of degree at most three separately in $t$ and in $u_1=u_2=r$. This permits an elementary deterministic alternative to (3). At target $r_0$, the code takes observations at $t=ih,\ r=r_0+jh$ for $i,j$ from $-1,-2,-3,-4$. Every probe has negative $t$ and restores toward the stable zero. The central data are the exact values given by the examples. Allow absolute errors $10^{-16}$ in these drift readings. The sum of absolute Lagrange weights in the driver at the target is 15. On $|t/h|\le2$ the sum in state is at most $6^3(1/6+1/2+1/2+1/6)=288$ and the scaled derivative sum at most $3\cdot6^2(4/3)=144$. Thus the drift error is at most $4320\cdot10^{-16}$ and the derivative error $2160\cdot10^{-16}/h$.

Use $L=Z=2h,\ k=10^{-5},\ P=d=m=0,\ \beta_0=1,\ \eta=h/10000$. Enclose the scaled first root by $[R_l,R_u]$, exact in the fold examples and $[0.38196,0.38197]$ at the cusp. Use $a=h(R_l-0.001)$, $b=h(R_u+0.001)$. On the sign strips factor the nominal drift as $-\lambda t(1-t/(hR))$ times a positive factor at least one for the fold and at least $1/2$ for the cusp. The lower bound on magnitude is
$$
 \lambda\eta\min(1-a/(hR_l),\,b/(hR_u)-1)
$$
times this factor bound. The script compares this with the error using rational arithmetic. The central derivative interval includes the possible displacement of the stable root. The resulting distance intervals have width below $h/1000$, and the opposite rate and distance trends are certified. The numerical checks of design rank and fast correction are separate illustrations.

**Why abstention matters.** On $u_1=u_2$, adding a drift proportional to $u_1-u_2$ cannot be detected and can change the transverse fold. Measurements at $t=0$ alone cannot even distinguish two curvatures at equal rate. Without known smoothness or a model, modifying the unobserved side by a smooth bump can move a remote boundary while leaving the observed drift unchanged. Changing the unresolved noise level alone changes fluctuation variance at fixed linear recovery. Neither variance nor the slow eigenvalue by itself identifies $D$.

Even inside smooth families the noise scale has content. With independent Gaussian tendency errors of common variance $\sigma^2>0$, compare $\dot t=-ht+qt^2$ at $q=1,2$ on probes $|t|\le Ch$, or compare $-h^2t+ht^2+c t^3$ at $c=1,2$. The distances in each pair differ by a constant factor. For a common adaptive probing policy using only previous readings and independent randomness, the chain rule for likelihood ratios gives relative entropy at most $O(nh^4/\sigma^2)$ or $O(nh^6/\sigma^2)$ respectively, by squared conditional mean differences divided by $2\sigma^2$. If the corresponding quantity tends to zero, total variation tends to zero by Pinsker's inequality. No such diagnostic can then reliably distinguish the two distances. These examples address the tendency experiment, not arbitrary observation protocols.

## 6. Scope and sources

The [review motivating the entry](https://arxiv.org/abs/2511.01168) discusses the failure of single-driver indicators with interacting drivers. [Sieber and Thompson](https://arxiv.org/abs/1103.3064) already study nonlinear softening, [van Kan et al.](https://arxiv.org/abs/2112.03260) study nonlinear stability estimation from records, and [Gamot and Van Dooren](https://arxiv.org/abs/2606.13921) give local scaling relations near bifurcations. [Qian's earlier PC-9918 contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/3110) gives scalar fold relations and finite brackets with coverage extending to the repeller or a known global form, as well as an identification limitation. We do not claim these prior observations as new.

The added construction bounds the distance to the actual multidimensional basin complement from an interior design, using a shrinking domain, quantified smoothness, fast contraction, and inward and outward signs. This is why it can work without observing the saddle. It includes interacting curvature, imperfectly fitted centers and exactly co-moving driver designs. It answers the conditions-and-construction question in [PC-9918](https://openrsi.foundation/openrsi-physics/commons/p/PC-009918/) in the stated class. It does not imply an unconditional warning from arbitrary climate records, an attribution of individual drivers under collinearity, or validation on a particular Earth system.
