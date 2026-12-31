# Fourier conduction with spatially varying contact laws

**Partial result for a heterogeneous collision chain.**

## 1. The statement

We address the **end-reservoir alternative** of [PC-1134](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1134). Our example is a singular Hamiltonian collision system of pinned classical rotors. Contacts are symplectic identifications at surfaces. There is no claim for a smooth potential on the usual Euclidean phase space, in particular for the separate pinned quartic-chain test.

Take sites $i$ at $hi$, $h=1/2$. The sample from 0 to $L$ has sites $0,\ldots,2L$, unit cross section and $2L$ edges. Time, the length of a cell and Boltzmann's constant are normalized so that one turn, one cell and $k_B$ are all one. Each edge $e=(i,i+1)$ carries a **fixed parameter**, a partition of the unit interval into consecutive strips of positive lengths $w_{e,j}$, at least two. For simplicity all partitions are drawn from a fixed finite menu. Set
$$
 p_e=\frac{1-\sum_j w_{e,j}^2}{2},\qquad
 r_e=\frac{1-p_e}{p_e},\qquad
 R_L=\sum_{i=0}^{2L-1}r_{(i,i+1)}.                         \tag{1}
$$
Thus $0<p_*\le p_e\le p^*<1/2$ and $1<r_*\le r_e\le r^*<\infty$. In the infinite medium let the menu choices be stationary ergodic under shifts by a cell, including constant choices. Denote the mean resistance per cell by $\rho=\mathbb E(r_{(0,1)}+r_{(1,2)})$.

**Theorem.** For the autonomous bulk in §2 with thermal contacts only at 0 and $2L$ there is a stationary state with exact mean current at all positive bath temperatures
$$
 J_L=\frac{T_H-T_C}{1+R_L}.
 \tag{2}
$$
This holds for every sample, with the same period mean for every regular choice of the timing angles. For almost every medium and every $T>0$ the conductivity is
$$
 \lim_{L\to\infty}\lim_{\delta\downarrow 0}
 \frac{L J_L(T+\delta/2,T-\delta/2)}{\delta}
 =\rho^{-1}
 =\frac1{T^2}\lim_{t\to\infty}\lim_{L\to\infty}
 \int_{[0,t]}^{*} C_L(ds).
 \tag{3}
$$
Here $C_L$ is the **ordinary equilibrium covariance per physical length of the total energy current** on the closed ring with the same edge data. For impulsive currents it is a measure, with half of the zero-lag atom in the starred integral. We prove convergence with a sharp time cutoff. A fixed short smooth observation window gives the same ordinary integral for continuous current signals. For a homogeneous sample the cutoff error is $O(t^{-1/2})$, uniformly in the ring length. At fixed ring size the infinite-time answer divided by $T^2$ is exactly $L/R_L$.

For reflection-symmetric partitions we also prove convergence of every fixed stationary local marginal to the product Gibbs law in the interior, including the angles (§6). This concerns a stationary temperature gradient.

For two equal strips everywhere $p=1/4$, $r=3$. Thus $J_L=(T_H-T_C)/(6L+1)$ and $\kappa=1/6$. Three equal strips give $\kappa=1/4$. A medium with limiting equal frequencies of the two kinds and the hypotheses above gives $\kappa=1/5$. There are two active rotors per cell and one local timing rotor per cell. Timing actions are conserved. They contribute to stored energy and have zero current. The local Gibbs conclusion concerns all active rotors. No relaxation of timing actions from a nonuniform initial profile is asserted.

## 2. A local canonical collision

At site $i$ put one angle $q_i\in\mathbb R/\mathbb Z$ with positive action $X_i$. Put one additional timing angle $\theta$ with positive action $I$ at each odd site. Use $dq\wedge dX$ and $d\theta\wedge dI$ and the sum of all actions for the Hamiltonian in free charts. All angular velocities are one turn per time unit. When a timer crosses 0 the odd site encounters its left neighbor. At $1/2$ it encounters its right neighbor. Both neighboring actions participate. The timing variables are unchanged by encounters. Only relative timer offsets matter. In the Gibbs ensemble they arise from independent uniform phases. Timers at the same point as active rotors contribute to their sites' energies.

For an oriented edge let $x,y$ be its left and right active actions and take
$$
 W=x+y,\quad v=q_{\rm right},\quad \xi=q_{\rm left}-q_{\rm right}\pmod1.
$$
The pair form is $d\xi\wedge dx+dv\wedge dW$. In the strip $a_j<\xi<a_j+w_j$, $a_j=\sum_{k<j}w_k$, set
$$
 \xi'=(\xi-a_j)/w_j,\qquad x'=w_j x+a_j W,\qquad
 v'=v-a_j\xi'\pmod1,\qquad y'=W-x'.                            \tag{4}
$$
The two output actions are positive. $x'/W$ belongs to strip $j$ and gives the inverse branch. The correction to $v$ is essential. The extra $a_j d\xi'\wedge dW$ in $d\xi'\wedge dx'$ cancels against the term from $dv'\wedge dW$. Thus (4) preserves the full pair form even as $W$ varies. It commutes with free flight.

These formulas define a time-independent Hamiltonian collision manifold. Cut at the timer sections. Glue the regular incoming and outgoing faces using (4), retaining the timer and its action. A crossing chart uses signed timer distance $s$ and incoming free-chart coordinates continued across the face by the inverse of (4) on the outgoing side. On either overlap the form and Hamiltonian agree since (4) is symplectic, independent of the timer coordinates and energy preserving. The Hamiltonian vector field translates through this chart. Relative phases are invariant in free flight. One may omit coincident timer events and the strip boundaries on both sides. Away from these deleted faces the collars can be taken sufficiently small to meet only one face, with a single inverse branch on each regular patch. The local quotient is Hausdorff since distinct points at a regular face can be separated using the face diffeomorphism, and points away from the faces have the ordinary interior charts. Countably many charts suffice. Each finite system has finitely many contacts on bounded time intervals. The union of all forward and backward preimages of singular faces under section returns is null by the regular volume-preserving maps. Thus there is a common invariant set of full Liouville measure with complete bulk dynamics. Only this set is needed.

This is a collision law, of the type allowed in the written problem. It is nonlinear in the one-particle oscillator coordinates $z_i=\sqrt{X_i}\exp(2\pi\mathrm i q_i)$. It changes the energies on open sets and has branch cuts. There are no external coins. The canonical law at temperature $T$ is the product of uniform angles and independent exponentials of mean $T$ for all actions. Invariance follows from the form and energy, or from the fact that at fixed $W$, the fraction $x/W$ is uniform and (4) stacks the strips into the unit square.

**Fresh digits and the exclusion of a quadratic realization.** Conditional on a regular schedule, start with all active phases uniform and independent of the energies. Given an incoming strip, $(\xi',v')$ has uniform product law independently of the incoming actions. Hence by induction the successive strip indices are independent, each with probabilities $w_j$, and the phases remain product uniform independently of the past indices and the updated energies. This applies to every finite history and still holds with the end resets in §3. Conditioning on an exact phase trajectory would invalidate this averaging argument.

On a finite equilibrium ring, sample once per period and record the strip used at one designated edge during each period. This produces an iid nonconstant two-sided symbolic factor. For comparison, independent stable quadratic normal modes at finite volume have pure point time-one dynamics at fixed parameters. In action-angle variables finite Fourier sums in the angles with square-integrable action coefficients are dense, and each term evolves by a fixed phase. Every centered observable therefore has a precompact orbit in mean square. The iterates of a centered nonconstant strip indicator are pairwise orthogonal. Even if additional parameters are frozen, an independent rotation model conditional on them has zero entropy. For clarity, one can avoid an entropy theorem here. For any invariant parameter the conditional distribution of the strip sequence is the same iid distribution almost surely. Indeed empirical frequencies of every finite word converge to the iid frequencies almost surely, so conditioning and stationarity fix their probabilities. Conditional precompactness again fails. This excludes reduction to a set of frozen stable harmonic modes.

**Mean evolution.** Averaging over the strip gives the symmetric matrix
$$
 B_e=\begin{pmatrix}1-p_e&p_e\\p_e&1-p_e\end{pmatrix}
$$
since $\sum_j w_j a_j=p_e$. At each actual collision (4) is instead a nonnegative, column-stochastic linear map on the two actions once the strip is specified. Every product of strip maps can therefore be coupled using the same independent sequence, including for different bath temperatures.
## 3. Only the ends are thermostated

Just before each end contact replace the outermost active pair $(q_i,X_i)$ at that end by a fresh uniform angle and exponential action with mean $T_H$ at 0 and $T_C$ at $2L$. The reset and contact are one event in that order. All supplies are independent. The Gibbs state is preserved at equal temperatures. Only these two sites have bath operations.

For fixed regular timer data consider the return over one time unit, starting between events. Following §2, evolve the actions first with independent strip draws. A difference under shared randomness is bounded componentwise in absolute value by propagation of its absolute initial values, with zero replacements. Its expected total is bounded by the mass of a walk with transition matrices $B_e$, killed at resets. From any site a prescribed path to an end, followed by killing, has probability bounded below by a positive constant depending only on this finite sample within $2L+2$ periods. At each scheduled edge the path can wait or take the required step, and both probabilities are bounded below. Consequently the expected surviving mass decays geometrically in periods. The sum of the contributions of bath draws from the infinite past converges in first mean, by this estimate and finite expected input per period. It constructs a unique periodic energy law in this finite-mean, fresh-phase description. More explicitly, at unit bath temperatures it has the product exponential law by invariance and contraction. For general baths the same series is squeezed coordinatewise between the minimum and maximum bath temperatures times that unit-bath field. All moments used below exist. The marginals are positive and finite.

Taking independent product phases at a cut, evolving with (4) and restoring phase independence in law at every contact constructs the periodic law for the actual deterministic bulk and the stated bath dynamics. Mixing over uniform initial timer angles gives a stationary continuous-time state. The timing actions can have any fixed invariant law, for example independent exponentials. We do not need uniqueness on singular sets of specially selected phases.

Let $j_e$ be the mean transfer from left to right at one encounter. Each edge fires once per period. Balance over a period at interior sites makes all $j_e$ equal to $j$. Let $b_i$ be the mean just after sending to the right, up to the next receipt from the left. It then equals $b_i+j$ until sending again. For the end bookkeeping set $b_0=T_H-j$, $b_{2L}=T_C$. The pre-contact means on edge $e=(i,i+1)$ are then $b_i+j,b_{i+1}$. Hence
$$
 j=p_e(b_i+j-b_{i+1}),\qquad b_i-b_{i+1}=r_e j.
$$
Summing gives (2) with the end correction **one**. All equalities hold also at zero bias. The ergodic theorem for the integrable cell resistances gives the left-hand side of (3). The result holds for deterministic constant or periodically repeated unit cells as well, with their period average. No parameter has been adjusted with the sample size.

## 4. The equilibrium current and its exact sum rule

Use a ring of $L\ge3$ cells and orient the seam in increasing index order. Site energy includes any local timer. At one contact write $\Delta=x-x'=y'-y$. The microscopic current through the edge is an impulse of weight $\Delta$ by the continuity equation. The **spatially integrated** current has weight $Q=h\Delta$ there. The factor $h$ is required because there are two links per unit length. For a time interval $A$ denote the total impulse by $\mathcal J(A)$. Define the lag measure by
$$
 C_L(B)=\frac1L\mathbb E_T
 \sum_{a:\ t_a\in[0,1)} Q_a\sum_{b:\ t_b-t_a\in B} Q_b .       \tag{5}
$$
Take bounded Borel sets $B$, and use the two-sided stationary closed dynamics. The mean current is zero even conditional on timer offsets. This is the stationary covariance per length, with one unit of integration over origins. It is even by stationarity and interchange of the factors. Equivalently the covariance of currents tested against time functions $f,g$ is $L\int C_L(ds)\int f(u)g(u+s)\,du$. The definition never multiplies two Dirac distributions at a point. In the one-sided integral count equal times with weight $1/2$ and include a positive upper endpoint in full.

At a specified contact, conditional on the schedule, let $\mathbf X^+$ denote the vector of active actions just afterwards and $\mathbf d_e$ the right unit vector minus the left one. Product equilibrium before and after, and the mean matrix, give
$$
 \mathbb E_T Q^2=2h^2 p_e T^2,\qquad
 \mathbb E_T[Q\,\mathbf X^+]=h p_e T^2\mathbf d_e.              \tag{6}
$$
For instance $\operatorname{Cov}(x,x')=(1-p_e)T^2$, while $\operatorname{Cov}(x,y')=p_e T^2$. The outgoing phases are independent even of $Q,\mathbf X^+$ jointly, so future conditional first moments use the same walk.

**Space-time coordinate.** On the lifted lattice let $K=L/R_L$ in the periodic case, and $K=1/\rho$ in the infinite case. Put $b^*_0=0$, $b^*_{i+1}-b^*_i=K r_e$ and
$$
 s_i(t)=\mathbf1\{\text{the last incident event was on the left of }i\},
 \quad H_i(t)=b^*_i+K s_i(t),\quad g_i(t)=H_i(t)-hi .
 \tag{7}
$$
The two incident edges alternate, as each fires once per period. Take right limits at events. In a ring $g$ is periodic in space. At a firing edge the two bits go from $(1,0)$ to $(0,1)$. The post-contact difference of $H$ is $K(r_e+1)=K/p_e$. Thus
$$
 H^-=B_e H^+,\qquad
 g^--B_e g^+=h p_e(\mathbf e_i-\mathbf e_{i+1}).
 \tag{8}
$$
Outside the pair the operator is the identity. These identities also hold across the lifted seam. The walk that steps along the firing edge with probability $p_e$ if incident, and otherwise waits, therefore has martingale coordinate $H$. The second identity expresses the conditional mean of a current impulse as a drop in the $g$-weighted energy.

Fix an origin event $a$ on $e=(i,i+1)$ and a positive cutoff $t$. Let $F_j$ be the expectation of $g$ at time $t_a+t$ for the walk started at $j$ just after $a$. Telescoping (8) makes the conditional mean of all future impulses up to the cutoff, given the post-contact energies and origin impulse, equal to $(g^+-F)\cdot\mathbf X^+$. By (6) the contribution of this origin, including half its self-term and divided by $T^2$, is exactly
$$
 h^2 p_e+h p_e(K/p_e-h)-h p_e(F_{i+1}-F_i)
 =hK-hp_e(F_{i+1}-F_i).                                      \tag{9}
$$
There are $2L$ origins per period. After division by $L$ the leading term is $K$. A proof of the gradient limit for the error is necessary, especially when the size limit is taken first.
## 5. Removing the cutoff, including spatial disorder

We first give a bound uniform over regular schedules and all media in the fixed finite menu. Use the lift for both a periodic and a nonperiodic environment. Couple walks starting at $i,i+1$ in order until meeting, then identify them. At a single shared edge with the walkers at its two ends, move just the left walker with probability $p_e$, just the right with probability $p_e$, and neither with probability $1-2p_e$. Other single-walker contacts have the usual probabilities. Disjoint simultaneous updates of periodic copies can use independent randomness. This preserves both one-walk laws.

Write $\tau$ for meeting time measured from the start. The $H$-gap $D$ is a nonnegative martingale. Before meeting it is bounded below by $K(r_*-1)>0$, and any one jump has bounded size. At an incident contact while separated its conditional jump variance is bounded below by a positive constant. For a single walker this is $p_e(1-p_e)(K/p_e)^2$. On the shared edge the two possible outgoing gaps are zero and $K/p_e$ with probabilities $2p_e,1-2p_e$. Both bounds are uniform since $K$ stays between two positive constants. At least one such update occurs per complete unit of time while separated.

Stop on hitting zero or reaching a gap $R>D(0)$. The upper exit probability by any horizon is at most $D(0)/R$. Up to that horizon the stopped second moment is at most $(R+C)D(0)$ by bounded overshoot. Summing conditional variances therefore bounds the expected number of incident updates up to exit or the horizon by $C'(R+1)$. Starting one edge apart, using $R\asymp\sqrt{1+t}$ with sufficiently large prefactor yields
$$
 \mathbb P(\tau>t)\le C(1+t)^{-1/2}.                          \tag{10}
$$
All stopping arguments use finite horizons. There is no explosion. A path traversing consecutive whole cells must spend at least half a turn between the two distinct contacts of every intervening odd site. Its range on a time interval of length $t$ is $O(1+t)$, and it sees only a bounded number of possible updates per unit interval. This also justifies the martingales on the infinite system via finite cones.

If $g$ is bounded, the error gradient in (9) is at most $2\|g\|_\infty\mathbb P(\tau>t)$. This proves the fixed-ring result and the stated uniform bound for homogeneous samples, for which $b^*_i=hi$.

**Thermodynamic limit first.** At fixed time the expression (5) per origin, after averaging the phases, depends only on a bounded spatial neighborhood by finite propagation and the zero means of impulses outside the cone of dependence. Equivalently use (6) and propagate its signed source forward by the mean matrices. For fixed $t$ the total variation of the lag measure per length on $[-t,t]$ is bounded uniformly in $L$ by counting these neighboring events and using (6). Seam origins in a finite ring make a vanishing correction. The ergodic theorem applied to frequencies of the countably many finite words in the menu gives convergence to the expected two-origin sum for the infinite medium, simultaneously for all finite cutoffs. Timer phases are integrated with their product law. No space mixing assumption is used. In this limit one can apply (9) directly with the infinite coordinate (7). To see this, sum only over the cone of the signed source in (6), with the endpoint formula for each of the two walks. There is no sum of $g$ against an infinite background.

By the two-sided ergodic theorem, with the origin fixed,
$$
 \sup_s |g_j(s)|=o(|j|)\quad (|j|\to\infty)
$$
almost surely. A pointwise survival bound alone would not justify discarding this unbounded corrector. Let $Z_u$ be either lifted position in the coupling. For $u\le v$, conditional on the past at $u$, the square displacement has expectation at most $C(1+v-u)$. Indeed bounded jumps and the bound on updates per unit interval give this for the martingale coordinate, whose spatial slope is bounded below uniformly and whose temporal oscillation at any site is at most $K$. For a dyadic subinterval $[u,v]$ of $[1,t]$ with $v\le 2u$, Cauchy–Schwarz and (10) imply
$$
 \mathbb E\big[|Z_v-Z_u|\,\mathbf1_{\tau>t}\big]
 \le \big[C(1+u)\mathbb P(\tau>u)\mathbb P(\tau>t)\big]^{1/2}
 \le C'((1+u)/(1+t))^{1/4}.
$$
Sum over $u=1,2,4,\ldots$ up to the possibly truncated last interval and include the initial unit interval. This gives
$$
 \sup_{t\ge0}\mathbb E[(1+|Z_t|)\mathbf1_{\tau>t}]<\infty       \tag{11}
$$
uniformly for origins in the reference cell. After meeting the difference of terminal $g$ values is zero. Outside any sufficiently large fixed box its absolute value per walker is at most $\epsilon(1+|Z_t|)$ by sublinearity, and inside the box (10) suffices. Thus $F_{i+1}-F_i\to0$. The deterministic linear growth bound on $g$ and (11) give domination for the environment average. This proves (3) at every positive temperature with the required order of limits.

**Continuous measurements.** A smooth compactly supported pulse $\eta$ of integral one can be convolved with each local energy and its current. This is an exact continuity equation on local observables of the autonomous state, by finite propagation and invertibility. Its covariance has density $\eta*\widetilde\eta*C_L$, where $\widetilde\eta(s)=\eta(-s)$. The one-sided integral to $t$ is half the integral over $[-t,t]$. The latter averages the original integrals over translates by bounded shifts. Both endpoint cutoffs go to infinity, and evenness and the proved convergence give the same limit. For finite cutoffs the volume limit follows by the same finite-word argument. No exponential regularization of the time integral is used.
## 6. A local Gibbs theorem in the stationary gradient

Assume now that each edge partition has palindromic widths. Fix the schedule, and let $m_i$ denote the phase-dependent stationary mean, with the pre- and post-event convention of §3. If $A=a_j+w_j$ and $B=a_j$ for a width-weighted strip draw, the outgoing pair is
$$
 (A x+B y,\ (1-A)x+(1-B)y).
$$
The distribution of $(A,B)$ equals that of $(1-B,1-A)$. Use the monomials $X_iX_k/(1+\mathbf1_{i=k})$. For the three possibilities that two indices are on the firing pair, their normalized products have conditional expectations given by a stochastic matrix, with rows
$$
 \mathbb E(A^2,AB,B^2),\qquad
 \mathbb E(2A(1-A),A(1-B)+(1-A)B,2B(1-B)),\qquad
 \mathbb E((1-A)^2,(1-A)(1-B),(1-B)^2).
 \tag{12}
$$
Each row sums to one by invariance at unit temperature. A single index on the edge moves by $B_e$. At a bath reset every index there is absorbed and its value becomes the bath temperature, with two absorbed indices contributing its square. Distinct endpoints on the same edge pose no convention issue if the inverse order is used, encounter first and then absorption.

To interpret (12) backwards with labels, a pair starting together splits its labels fairly when it separates. Its one-label left probability for the first row is $\mathbb E(A^2+AB/2)=1-p_e$. Indeed $\mathbb E(A^2-B^2)=\mathbb E(A-B)=1-2p_e$ by reflection and the row sum is one. The third row follows by reflection. For the middle row the two extreme probabilities agree, say $q$. We have
$$
 q=2\mathbb E[B(1-B)],\qquad
 p_e-q=\mathbb E[B(2B-1)].
$$
This difference is always nonnegative. Integrating $z^2$ over the strips and using $\sum_j a_j w_j^2=\sum_j(w_j^2-w_j^3)/2$ by reflection gives
$$
 p_e-q=\frac{1-3\sum_j w_j^2+2\sum_j w_j^3}{6}
       =\sum_{i<j<k}w_iw_jw_k\ge0 .
$$
Thus for the middle row choose both labels left with probability $q$, both right with probability $q$, exchange with probability $p_e-q$ and keep both in place with probability $1-p_e-q$. Each label then follows the correct backward single-index walk. Both are eventually absorbed by finite-sample accessibility of a bath in a bounded number of periods. Iterating the moment equations back to absorption is justified by the uniform moment bound in §3.

For the estimate, compute the deterministic mean profile for auxiliary baths $(1,0)$, multiplied by $1+R_L$, and denote it by $d$. Use values $1+R_L,0$ at absorbed labels. The vector averages backwards at each single-index step because the mean profile updates forwards by $B_e$ and the reset rule. Hence $|d_i-d_k|$ is a bounded submartingale, with changes computed in the corresponding time-dependent profiles. The difference on the firing pair before the contact is $1/p_e$. When both labels start a reverse encounter at one site of that pair, the expected distance increases by $\mathbb E[AB]/p_e>0$ (or the equal reflected value). The increase has a strictly positive minimum over the finite menu. If $N_s$ counts such shared encounters and $N_a$ counts shared encounters with labels at opposite ends of the pair, then
$$
 \mathbb E N_s\le C(1+R_L),\qquad
 2\min_e q_e\,\mathbb E N_a\le \mathbb E N_s+1 .               \tag{13}
$$
Here $q_e$ denotes the middle row's extreme probability on edge $e$, positive for every partition. Indeed the adjacent pair coincides afterwards with probability $2q_e$, and each such success has a distinct next coincident encounter unless both labels are absorbed first. The bound follows first with stopping and then by monotone convergence.

For arbitrary baths the product of the two mean temperatures along these backward walks has zero conditional drift unless both indices use the firing edge. At a shared contact the drift is the covariance of the two pre-contact mean values selected by the two walks. Its absolute value is at most $j^2/p_*^2$, since both values lie in a common interval of length $|j|/p_e$. Resets have zero error. By (13) and absorption,
$$
 \left|\frac{\mathbb E[X_i X_k]}{1+\mathbf1_{i=k}}-m_i m_k\right|
 \le C\frac{(T_H-T_C)^2}{1+R_L}.                              \tag{14}
$$
In particular, this argument includes the case of two equal strips, where the expected distance can fail to grow at an adjacent encounter.

To go beyond moments, write the coupled series from §3 as $X_i=T_H A_i+T_C B_i$ for nonnegative random coefficients including the unit bath draws. Put $U_i=A_i+B_i$ and $\alpha_i=\mathbb E A_i$. The entire $U$ field has independent exponential coordinates of mean one. Apply (14) at $i=k$ to baths $(1,0)$ and $(0,1)$, allowed by continuity of this linear coupling. Using $\mathbb E U_i^2=2$ to recover the mixed moment gives
$$
 \mathbb E (X_i-m_i U_i)^2\le C(T_H-T_C)^2/(1+R_L).
$$
The phases are independent and uniform in law, and can be coupled identically. In any fixed window about sites with $hi/L\to z\in(0,1)$ the means converge almost surely in the medium to $(1-z)T_H+zT_C$ by (2) and the ergodic theorem for prefix sums. This proves the asserted local convergence for active rotors, for bounded continuous local tests and with an explicit mean-square coupling to the local means. Timing actions retain their initial law.

## 7. Scope and dependence on prior constructions

[Purohit, two-reservoir theorem, part (c), source label thm:res](https://github.com/ShivanshuPurohit/fourier-law-hamiltonian-crystal/blob/9188d42cfd8558e1b49efa2b609291cf9c8f5b90/submission/fourier.tex#L167-L174) already gives the stationary local Gibbs coupling estimate $O((T_+-T_-)^2/L)$ in mean square for equal strips. His proof counts visits of backward paths, an antecedent of the argument at (13). The extension here allows spatially varying strip laws, with the local Gibbs statement restricted to reflection-symmetric partitions. Fourier conduction for the pinned anharmonic chain remains open.

The background question is the [mechanical derivation of Fourier's law](https://arxiv.org/abs/math-ph/0002052). The two earlier harmonic examples [#628](https://github.com/OpenRSI-Foundation/physics-commons/issues/628) and [#669](https://github.com/OpenRSI-Foundation/physics-commons/issues/669) are excluded in the current formulation. Two nonlinear examples already appear in the catalogue.

* [Purohit, #10905](https://github.com/ShivanshuPurohit/fourier-law-hamiltonian-crystal/blob/9188d42cfd8558e1b49efa2b609291cf9c8f5b90/submission/fourier.tex) gives a phase-difference baker mechanism, local clocks in one dimension, reservoir and hydrodynamic results and a Green–Kubo argument. In particular the half-share mechanism is prior work. [#10906](https://github.com/OpenRSI-Foundation/physics-commons/issues/10906) uses a related three-arc mechanism. Our strip collision generalizes that type of map, with a distinct timing layout and spatially varying strip laws.
* [Chen, #10788](https://github.com/bochencs/pc1134-fourier-law-nonlinear-hamiltonian-collision-chain/blob/f18df2b9186c5548b0ff2de4af750dc72cec8460/FOURIER.md) already derives stationary conduction and an absolutely convergent equilibrium formula using autonomous collision pulses, timing variables and additional canonical memories. Here the claim on the integral is ordinary cutoff convergence. No absolute integrability claim is needed.
* [Misaki](https://hexagonmath.org/abs/2612.09599v1) treats a different closed system, including energy exchange in all energy-carrying momenta, a dyadic canonical transition and a bulk hydrodynamic law. We keep timing actions conserved. Their energy is counted in the continuity equation.
* The related [moving-collision construction, #11170](https://github.com/DTitovAI/physics-commons-research/blob/61e8db402466f230f56b2fd3091e72f936d4eb8e/pc-3837/proof.md) concerns inverse-length stationary transport. We use period balance again, now with pinned rotors and no moving gaps.

For the nonmixing example, the unbounded corrector and a separate finite covariance solve, see [the supplementary check](heterogeneous.md).

The proposed addition is the joint finite-sample resistance formula, undamped thermodynamic-first identification in stationary ergodic heterogeneous media without a mixing-rate assumption, and the stationary local limit for symmetric strip laws. We claim no priority for the first collision example, for the baker mechanism or for deriving a heat equation in a generic anharmonic crystal.
