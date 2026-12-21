# Exact transport with noisy marks and a finite controller

## 1. Statement and physical convention

I take the finite classical alternative of [PC-3071](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3071). The main point is that an observed mark may leave the two *opposite* currents indistinguishable. Charging for the mean amount of feedback alone would lose this constraint.

Let the controlled state $i$ belong to a finite set (possibly system and a persistent register jointly). Fix **both** strictly positive joint laws $p^0,p^1$, time $\tau>0$ and inverse temperature $\beta>0$. A finite list of bare bidirectional thermal edges $e=(i,j)$ is given. There can be parallel channels. At time $t$ we can switch an edge off, or choose two finite positive rates $k_+,k_-$ freely. The heat to the bath per forward bare jump is $\beta^{-1}\log(k_+/k_-)$ by local detailed balance, negated in reverse. Independent biases and kinetic scales are allowed. Even a single energy landscape at each time suffices for the optimizing construction since only one edge need be on. With all other edges disabled, set the energy difference on that edge and its symmetric kinetic prefactor. Time-dependent driving and fast reversible permutations can exchange work. No extra bath heat is assigned to the instantaneous permutations.

A bare jump in direction $\sigma$ produces a fresh symbol $m$ with given probability $P_{e\sigma}(m)$. This includes losses and false alarms. A **single table** $h$ in a finite allowed family assigns a permutation $U^h_m$ of states to each symbol, identity for a compulsory null symbol if present. It acts on the post-jump state. The same symbol has the same response for all active jumps. No response between jumps. The table and rates are scheduled in advance, with deterministic time sharing allowed. The realized trajectory and the hidden direction cannot control this schedule. Updates of a persistent register can be included among the permutations. The fresh readout, its erasure and the external scheduler are outside the thermodynamic system. All probabilities in the open-loop protocol can be computed in advance. Use piecewise continuous bounded rates and finitely many switches, up to changes on null sets. Results extend as lower bounds to integrable admissible protocols with the same identities.

Write $l=(e,h)$, let $o_\sigma,t_\sigma$ be the bare origin and target, and let $\delta_i$ be a coordinate vector. Define
$$
u_l^\sigma=\sum_m P_{e\sigma}(m)\delta_{U_m^h(t_\sigma)}-\delta_{o_\sigma},
\qquad b_e^\sigma=\delta_{t_\sigma}-\delta_{o_\sigma}.
$$
Every bare event counts, even if undone. For the current table let $x_l=p_i k_+$, $y_l=p_j k_-$, setting both zero for inactive pairs. Then
$$
\dot p=\sum_l(x_lu_l^++y_lu_l^-)=\sum_{e,h}(x_l-y_l)b_e^+ +R .
$$
This defines the *dynamical feedback* $R$, the sum of the changes $u-b$ weighted by the corresponding traffic. Bound $\sum_l(x_l+y_l)\le\alpha$ instantaneously in ensemble mean, $0<\alpha<\infty$. Write $A=\alpha\tau$. Additional bounds are on integrated nonnegative linear resources with coefficients $c_l^\pm$, caps $B$ (vectors). For instance include the probabilities of using a nonidentity permutation, separately for each symbol if desired. No peak bound on an individual rate, compulsory noise floor, minimum dwell time or pathwise bound on the number of events is imposed.

### Information balance

Let $S=-\sum p_i\log p_i$. For a short interval record the mark (including a distinct no-event record). Denote by $I^-,I^+$ the rates of mutual information between this record and the system immediately before and after the instantaneous control, respectively. More precisely use the bare one-step law through first order in $dt$, then apply the mark permutation, and divide the two mutual informations by $dt$ in the limit. With strictly positive $p$ the rates exist, since the no-event posterior differs by $O(dt)$ from the marginal and the other records have mass $O(dt)$. Conditional entropy given the mark is invariant. The two marginal laws differ by $R\,dt+o(dt)$. Hence
$$
I^- - I^+=\sum_i R_i\log p_i .
$$
The external record here is fresh at each step. A persistent memory included in the state contributes through $\Delta S=\Delta S_X+\Delta S_M-\Delta I(X:M)$ and the joint rates. Thus there is no second charge for consuming its initial correlations. Direct substitution gives
$$
\Sigma=\Delta S+\beta Q+\int_0^\tau(I^- - I^+)\,dt
=\int_0^\tau\sum_l(x_l-y_l)\log(x_l/y_l)\,dt . \tag{1}
$$
Here $Q$ is bare bath heat. In the convention using information gain $I=\int(I^+-I^-)$ the correction is $-I$. This is an information-corrected cost, not the full cost of operating a cyclic laboratory controller.

## 2. Exact static transport theorem

Put $g(z)=z\log((1+z)/(1-z))$ for $|z|<1$, and $+\infty$ at or outside the endpoints. Let $C(X,Y)=(X+Y)g((X-Y)/(X+Y))$ for nonnegative counts, with $C(0,0)=0$. The following convex program gives the **minimum** of (1), with infinity denoting no finite-cost implementation.
$$
\begin{split}
V(\Delta p,A,B)=\min_{X_l,Y_l\ge0}\quad &\sum_l C(X_l,Y_l)\\
\sum_l(X_lu_l^++Y_lu_l^-)&=\Delta p=p^1-p^0,\\
\sum_l(X_l+Y_l)&\le A,\qquad
\sum_l(X_l c_l^++Y_l c_l^-)\le B . \tag{2}
\end{split}
$$
The transport columns are signed changes of probability, potentially splitting a directed unit over several destinations. Each pair of columns is coupled through the *same table*. In particular this is not a graph with an independent, freely allocated feedback current.

**Proof.** Integrate $x_l,y_l$ to give $X_l,Y_l$. The constraints follow from the dynamics. Jensen with weight $x_l+y_l$ proves the lower bound since $g''(z)=4/(1-z^2)^2$. The extended cost is lower semicontinuous, including at the origin by nonnegativity. The box of counts is compact. For a finite minimizer both counts are positive at every used pair.

Split time into $N$ equal cycles. In each cycle, for each used $l$ in fixed order, turn on just its edge with table $h$ for duration $(X_l+Y_l)/(N\alpha)$. Give the two directions constant ensemble fluxes $\alpha X_l/(X_l+Y_l)$ and $\alpha Y_l/(X_l+Y_l)$. Idle for the rest. Each cycle moves the initial law for that cycle by exactly $\Delta p/N$. During a cycle the change of any coordinate is at most $2A/N$ by the column norm bound. Take $N>2A/\min_i\min(p_i^0,p_i^1)$. This keeps the whole polygon strictly positive. Dividing the prescribed fluxes by the corresponding origin probabilities on that polygon gives finite piecewise continuous predetermined rates. The polygon solves the resulting linear master equation, hence is the actual law. The budgets are exact, and every Jensen step is tight. This realizes the optimum with finite switching, without knowing the direction when selecting the permutation.

In general equality holds precisely when the integrated counts solve (2) and, on each used pair, $(x_l-y_l)/(x_l+y_l)$ is constant almost everywhere with respect to its own activity. In particular the zero-cost region consists exactly of displacements $\sum_l w_l(u_l^++u_l^-)/2$ with $w_l\ge0$, $\sum_l w_l\le A$, and $\sum_l w_l(c_l^++c_l^-)/2\le B$. The possibility of balanced traffic doing transport is a property of the measurement and response together.

### Dual, speed and erasure

Include activity as the first component of the coefficients $d_l^\pm=(1,c_l^\pm)$ and write $b=(A,B)$. For a potential $\varphi$ and nonnegative prices $\lambda$, put $v_l^\pm=\varphi\cdot u_l^\pm-\lambda\cdot d_l^\pm$. With $g^*(s)=\sup_{|z|<1}(sz-g(z))$,
$$
V=\sup\{\varphi\cdot\Delta p-\lambda\cdot b:\ 
(v_l^++v_l^-)/2+g^*((v_l^+-v_l^-)/2)\le0\text{ for every }l\}. \tag{3}
$$
Indeed the extended value in displacement and budgets is closed, convex and positively homogeneous. For closedness along any converging sequence of epigraph points, the first budget bounds all counts, so a subsequence and lower semicontinuity suffice. A proper closed sublinear function is the supremum of its linear minorants by finite-dimensional separation. These have nonpositive budget coefficients by free disposal. Testing a single column pair with arbitrary imbalance gives exactly (3), and summing these tests proves sufficiency. Dual attainment is unnecessary. With an attaining certificate, equality requires complementary slackness and maximizing imbalances on the used columns with their dual inequalities tight.

For budgets per unit time $\bar b=(\alpha,\bar B)$ and dissipation allowance per unit time $s\ge0$, compute the least time by minimizing $t\ge0$ subject to the displacement constraint, resource use $\le t\bar b$, and $\sum C\le st$. Equivalently
$$
\tau_{\min}=\sup_{(\varphi,\lambda)\ {\rm feasible\ in}\ (3)}
\frac{(\varphi\cdot\Delta p)_+}{s+\lambda\cdot\bar b} . \tag{4}
$$
Take $0/0=0$ and positive over zero infinite. This follows by testing all the linear inequalities (3) at the proposed time. For fixed total extra caps and total dissipation allowance instead, retain them unchanged in the minimization. The time inequality is attainable whenever the least time is finite and positive by closedness and the construction. With no dissipation constraint one takes the infimum over finite paired counts, which can have an unattained boundary. A sharp erasure inequality for prescribed endpoints is
$$
\beta Q+\int(I^- -I^+)\,dt\ \ge S(p^0)-S(p^1)+V . \tag{5}
$$
For a uniform bit reset to error $\epsilon$ the entropy term is $\log2-H_2(\epsilon)$ with $H_2$ binary entropy in nats. If a joint register is specified one uses the joint difference instead.

## 3. Checks against known limits

**No feedback.** Allow only identities and drop extra caps. Write $D=W_1(p^0,p^1)$ for unit graph distances, infinite across incompatible components. The minimum sum of absolute bare net counts is $D$ by path decomposition (remove cycles, route along shortest paths). Jensen on the absolute imbalances and monotonicity of $w g(D/w)$ downwards with $w$ yield
$$
V=A g(D/A)=2D\,\operatorname{artanh}(D/A)
$$
for $0<D<A$. Use a shortest flow and allocate activities proportional to its absolute edge currents. Zero displacement costs zero. For $D\ge A>0$ no finite-cost protocol exists. This is the [activity formula of Dechant](https://arxiv.org/abs/2110.01141).

For clarity the [Van Vu–Saito](https://arxiv.org/abs/2206.02684) distance identity has a different normalization. Write $\ell(x,y)=(x-y)/\log(x/y)$ with the continuous value $x$ at equality and zero off. Let $m=\sum_l\ell_l$ and $\mathcal M=\int m$. Then
$$
D\le\int\sum_l|x_l-y_l|\le\int\sqrt{m\dot\Sigma}\le\sqrt{\mathcal M\Sigma}.
$$
All three equalities hold for the shortest flow above with common absolute force $F=2\operatorname{artanh}(D/A)$. It gives $\mathcal M=D/F$ and $\Sigma=DF$. Without the activity cap one can prescribe any $\mathcal M>0$ at $D>0$ by taking $F=D/\mathcal M$. Thus the minimum of either middle integral involving the square root or of $\sqrt{\mathcal M\Sigma}$ is $W_1$, also with any feasible activity cap. At $D=0$ idling proves the distance identity. An immutable initial label corresponds to disconnected layers. If only the final system marginal is prescribed one can minimize over final joint laws with the same layer masses, subtracting the joint entropy change for heat. This is the retained-label setting of [#254](https://github.com/OpenRSI-Foundation/physics-commons/issues/254).

**Current and fixed-response checks.** With feedback, Cauchy–Schwarz gives for arbitrary time-dependent antisymmetric bare weights $w_l$
$$
\left(\int|\sum_l w_l(x_l-y_l)|\,dt\right)^2
\le\Sigma\int\sum_l w_l^2\ell_l\,dt .
$$
Equality for a nonzero bound requires proportionality of $(x_l-y_l)/\sqrt{\ell_l}$ to $w_l\sqrt{\ell_l}$ with constant absolute factor in time, allowing a common sign change. Taking $w_l=z_j-z_i$ bounds $z\cdot(\dot p-R)$. For $z_i=\operatorname{sgn}(\Delta p_i)$ this gives $\|\Delta p\|_1\le\sqrt{\Sigma\int\sum w_l^2\ell_l}+\int\|R\|_1$. These are the classical current and drift bounds of [Liu et al.](https://arxiv.org/abs/2611.08564).

For their diagonal qubit reset always undo excitation and leave relaxation unchanged. Set $p$ to excited population, $x=\Gamma p R_0(\beta E)$ and $y=\Gamma(1-p)e^{-\beta E}R_0(\beta E)$ with response function $R_0$. Then $\dot p=-x$, $\xi=\log(x/y)=\beta E-\log((1-p)/p)$ and
$$
\Sigma=\int_\epsilon^{1/2}\xi(1-e^{-\xi})\,dp .
$$
At zero force the counts are $2D$ bare and $D$ undone for $D=1/2-\epsilon$, $Q=0$, and the duration is $\Gamma^{-1}\int_\epsilon^{1/2}dp/[pR_0(\log((1-p)/p))]$. This reproduces the fixed-response trajectory when admissible, without asserting free rate control under that extra restriction.
## 4. A sharp noisy-detector law and a necessary change of policy

Take just the resetting bit, no extra budgets and no register. The detector emits one of two marks on every jump. The alarm has probability $q$ on excitation and $r$ on relaxation, $0<r<q<1$. Permit flip or identity on each mark. For activity one with relaxation imbalance $z=(x-y)/(x+y)$, the four possible downward progresses are
$$
z,\quad \delta+s z,\quad -\delta+(1-s)z,\quad 0,
\qquad \delta=(q-r)/2,\qquad s=1-(q+r)/2 .
$$
Indeed flip on alarm cancels a fraction $r$ of downward jumps as well as a fraction $q$ of upward ones. In particular we cannot spend the same alarm only on upward jumps. At nonnegative prices for progress the last two choices cannot improve the support value over the first two, since replacing $z$ by $|z|$ preserves cost.

Write $u=(g')^{-1}$, defined on the whole real line. There is one positive $L$ satisfying
$$
\int_s^1 u(Lt)\,dt=\delta,\quad
\text{equivalently}\quad g^*(L)-g^*(sL)=L\delta .
$$
In fact the integral increases strictly from zero to $1-s>\delta$. Put
$$
z_1=u(sL),\quad z_2=u(L),\qquad d_1=\delta+s z_1,\quad d_2=z_2 .
$$
We have $\delta<d_1<d_2<1$ because $(1-s)u(L)$ strictly exceeds the integral. For $d=(1/2-\epsilon)/A\ge0$,
$$
\frac{V}{A}=
\begin{cases}
0&0\le d\le\delta,\\
g((d-\delta)/s)&\delta<d\le d_1,\\
L d-g^*(L)& d_1<d<d_2,\\
g(d)& d_2\le d<1,\\
+\infty&d\ge1 .
\end{cases} \tag{6}
$$

For a price $t>0$, the supremum of price times progress minus cost per activity, including idling, is
$\max\{g^*(t),t\delta+g^*(st)\}$. The second branch wins below $L$, the first above, by the integral test. Their unique maximizers have progress $\delta+s u(st)$ and $u(t)$ respectively. This proves the supporting bounds in (6). Use balanced alarm feedback with idling on the zero plateau. On either curved branch operate at its specified imbalance with full activity. On the intervening line use the alarm response for fraction $\theta=(d_2-d)/(d_2-d_1)$ of the activity and ignore the alarm for the rest. These choices attain all the bounds. At and above unit progress positive reverse traffic precludes finite cost. With only the activity bound the sharp supremum speed is $\alpha$, and for an additional dissipation-rate bound it is $\alpha$ times the rightmost progress allowed by (6).

**Necessity.** In the open linear interval the price $L$ has strictly positive support value. All available activity must be used. Only the two indicated table and imbalance pairs maximize the support expression, so both must be used in those proportions. Even independent coin randomization of the response at a single fixed bias ratio cannot reproduce the optimum, since $z_1\ne z_2$. At $r=0$ the positive crossover escapes to infinity and the alarm formula continues to unit progress (the efficient undo-only limit with $q$ the efficiency). For $q=r$ the detector carries no directional information and the best cost is $g(d)$.

### What this says about actual heat

On the open linear interval, the corrected optimum fixes the split but leaves a nontrivial *interval* of bath heats. In descending excited population from $1/2$ to $\epsilon$ let $E$ be the portion traversed under the alarm response. Its length is $h=A\theta d_1$ and let $\kappa=z_1/d_1<1$. The latter inequality follows also from $g(z_1)<g(d_1)$ since the ignore curve is strictly above its tangent there. From (1), or from $\log(k_+/k_-)=\log(x/y)+\log((1-p)/p)$, one obtains
$$
\beta Q=V+\int_\epsilon^{1/2}\log((1-p)/p)\,dp
 -(1-\kappa)\int_E\log((1-p)/p)\,dp . \tag{7}
$$
All optimal trajectories there are monotone since both progresses are positive. The logarithm decreases in $p$, so the minimum is attained at $E=[\epsilon,\epsilon+h]$ and maximum at $E=[1/2-h,1/2]$. Sliding this interval realizes every intermediate value by at most three time blocks, using rates equal to the required fluxes divided by the actual scheduled populations. In particular equally optimal corrected protocols need not dump equal heat. This is a range conditional on minimizing (1).

### Scope and comparison

[The earlier retained-label calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/254) optimizes actual heat for a different endpoint prescription. Related work includes [#394](https://github.com/OpenRSI-Foundation/physics-commons/issues/394), the retained-label edge caps described for [the catalog entry for contribution 1268](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3071) and the [#1533 verifier](https://github.com/OpenRSI-Foundation/physics-commons/issues/1533). The closest previous solution [#871](https://github.com/OpenRSI-Foundation/physics-commons/issues/871) already gives sharp classical and quantum results with monitored reversals, loss, and its own resource constraints. Here a single observed signal can confuse reverse events, arbitrary response tables may redirect transport, and the common response is enforced in the exact program. Equations (6)–(7) show the effect of that distinction even on two states. I claim a solution for the specified classical model only. I make no general claim for quantum instruments, fixed kinetic prefactors, memory erasure, or feedback depending on an unbounded history.
