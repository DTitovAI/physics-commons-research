# A volume crossover for two shear clocks at matched stationary rates

Denis Titov · Independent researcher

Partial answer to [PC-3056](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3056) in a family of reversible thermal slip models. See [comparisons](review.md) for the roles of contributions #448, #605 and #3784. The coupling and observables are part of the statement.

## 1. Result

Take a connected undirected simple graph of $M\ge3$ cells with degree bounded by $d_*$. Let $B\ge0$, $J>0$ and $\beta>0$. In physical time units with attempt frequency one put
$$
\rho=e^{-\beta J},\quad r=\rho^2,\quad \delta=\rho^4,\quad
D_a=\rho^a,\quad a=0,1,\qquad p=1/8,\quad h=1-p.
$$
One input selects which of two coexisting mobility fields controls plastic rearrangements. Both dynamics have the same Gibbs law. Every named primitive sign has the same reversal intensity at the same full configuration, counting participation in a simultaneous flip. The joint equilibrium law of the actual rates of the labeled actions, separating simultaneous from individual reversals, also agrees under the labeling in Section 2. The fraction of single-sign shear flips attributed to the last local enabling rearrangement is the same.

Write $C(t)$ for the normalized equilibrium autocorrelation of shear and
$$
T=\inf\{t:C(t)\le e^{-1}\},\qquad \tau=\int_0^\infty C(t)\,dt .
$$
These may refer to one cell or any nonzero linear combination of cell stresses. For either mechanical choice below, with its value of $1\le\lambda\le2$, define
$$
m_M=h^{M+1}/2,\qquad q_M=Mpr+(p+1+\lambda)\delta .
$$
We prove the uniform bounds
$$
 e^{-\beta B}T\asymp D_a^{-1},\qquad
 e^{-\beta B}\tau=\frac{m_M}{q_M}+R,\qquad
 cD_a^{-1}\le R\le C_*D_a^{-1}.                         \tag{1}
$$
The constants depend at most on the degree bound. The coefficient of the exceptional term is specified, including at the crossover. The bounded remainder in units of $D_a^{-1}$ need not have a universal coefficient.

Along any sequence with $M/\beta\to v\in[0,\infty]$ as $\beta\to\infty$, (1) gives the activation barriers
$$
 \lim\beta^{-1}\log T=B+aJ,\qquad
 \lim\beta^{-1}\log\tau=B+\max\{aJ,2J-v\log(8/7)\}.      \tag{2}
$$
Indeed $\delta/r\to0$ and $\log M=o(\beta)$ for finite $v$. For infinite $v$ use $m_M/q_M\le h^{M+1}/(2Mpr)$. On a fixed graph the intervention changes the crossing barrier by $J$ while the integral retains $B+2J$. The difference in integral barriers starts increasing from zero at $v=J/\log(8/7)$ and attains $J$ at $2J/\log(8/7)$. Taking infinite volume first gives barriers $B+aJ$ for both clocks. Section 8 extends the barrier conclusions to elastically coupled coordinates with stress feedback. Section 9 gives the supremum universal stiffness contrast for the 1/e conclusion.

## 2. Equilibrium, events and intervention

Use reduced time $u=e^{-\beta B}t$. At each cell keep both channels $j=0,1$. Each has one transport color and one relay color in the additive group of residues modulo eight, all independent uniform in equilibrium. A color is active if it is zero. Denote these indicators by $\eta_i^j,c_i^j$. The colors represent degenerate internal states. All rates below are in reduced time.

* For each edge and each channel, exchange its two transport colors at rate $D_j$ if they differ. At each site add each nonzero increment to the transport color at rate $r/8$.
* At site $i$ in channel $j$, add each nonzero increment to its relay color at rate $g(\eta_i^j)/8$, where $g(0)=\delta$, $g(1)=1$. Thus the active relay indicator refreshes to Bernoulli $p$ at rate $g(\eta_i^j)$.
* Each site contains two independent fair precursor signs $U_i,V_i$. Set $b_i=1_{\{U_i=V_i\}}$. Write $z_i=g(c_i^a)$. Reverse $U_i$ alone or $V_i$ alone at rate $z_i/2$ each. Reverse both simultaneously at rate $(1-z_i)/2$. Thus $b_i$ flips at rate $z_i$. Equipping the two signs with separate and simultaneous moves uses the mechanism of [Bo Chen, #3784](https://github.com/OpenRSI-Foundation/physics-commons/issues/3784). Here both precursor signs are degenerate, and the permission comes from a stirred field through a relay.
* At a neighboring shear element of the cell the slip is $\ell s_i$ with $s_i=\pm1$ and energy $\kappa(\gamma-\ell s_i)^2/2$ at imposed strain $\gamma$. Take $\ell,\kappa>0$. At zero strain reverse the sign at rate $g(b_i)/2$. The local stress is $-\kappa\ell s_i$. The precursor and the receiver are distinct adjacent elements. Elementary variables other than the receiver have zero direct projection on this measured shear.

All moves have detailed balance at zero strain. At positive temperature the finite system is irreducible. Exchanges and the nonzero increments are symmetric, the precursor rates do not depend on the precursor signs, and the shear sign is unbiased at zero strain. The channels are autonomous. The intervention only changes the input $a$ to the precursor pair throughout the sample. In particular both transport speeds occur in both systems. The two fields can be distinguished dynamically, for instance by the rates of moves of an isolated active color to an adjacent site.

For clarity the action labels are edge and channel for an exchange, channel, site, variable and increment for a color change, cell and flipped subset for the pair, and cell and flipped sign for the mechanics. A pair reversal of both signs is one action. The two primitive reversal rates for $U_i,V_i$, each counting any reversal of that coordinate, equal $1/2$ pointwise. Every other primitive intensity is unchanged pointwise as well. For the vector distinguishing all action labels, condition at equilibrium on both transport fields, the precursor signs and the mechanical configuration. The rates for changing relay colors are independent of their own colors. Only the three pair rates use a relay color, and either selected field of relay colors is conditionally independent uniform across cells. This proves equality of the full joint vector law under the specified labels, including the actual exchange rates with zero for equal colors. The proof works jointly at any finite set of temperatures evaluated on the same sampled configuration of the internal variables, conditional on a fixed mechanical configuration. Hence rate-based local barrier statistics agree, also under weighting by event rate.

The separate and joint move rates can differ at a given pair of relay values. We do not match the full state paired with its complete outgoing kernel. Such matching would identify the generator on the support. Neither the input nor the waiting-time history is hidden from an observer of the whole trajectory.

## 3. Same-configuration veto

As in [#605](https://github.com/OpenRSI-Foundation/physics-commons/issues/605), provide independent receiver proposals at rate $1/2$ with uniform marks, accepted up to $g(b_i)$. Use a two-sided stationary process. At each $0\to1$ flip of $b_i$ clone the entire configuration immediately before the event, veto just the precursor move in the clone and use identical clocks and marks until the next change of $b_i$. The colors evolve identically. The next individual precursor reversal occurs simultaneously in both copies since pair rates ignore the signs. Joint reversals preserve $b_i$. Throughout this episode the factual gate is one and the counterfactual gate zero.

Only marks in $(\delta,1]$ are removed. Assign zero attribution on off-episodes. The mean removed intensity is $(1-\delta)/4$ and the total flip intensity is $(1+\delta)/4$, so the attributed fraction of receiver flips, a ratio of expected counts, is
$$
 F=(1-\delta)/(1+\delta).
$$
The physical rate factor cancels. This counts actual reversals, including later reversals of a previously flipped sign. The event, attribution window and coupling are specified. A different convention for merged rearrangements could give another fraction.

## 4. Projection and a second elastic observable

At a target $o$, retain the selected channel's active transport bits on all vertices, $c=c_o^a$ and $b=b_o$. Write $D=D_a$, $\eta=\eta^a$. The projection is Markov with generator $Q$ given by exchanges of unequal bits at rate $D$, Bernoulli $p$ refreshes at rate $r$, relay Bernoulli $p$ refreshes at rate $g(\eta_o)$, and gate flips at rate $g(c)$. Its product law $\mu$ has independent Bernoulli $p$ transport and relay bits and a fair gate.

Conditional on the environment the single shear sign has decay rate $g(b)$, so $\lambda=1$. Alternatively use the interacting pair of [#605](https://github.com/OpenRSI-Foundation/physics-commons/issues/605) in every cell, with energy $\kappa(\gamma-\ell(s_1+s_2))^2/2$. Refresh either sign from its conditional Gibbs law at rate $g(b)$ per sign. Actual flips with their respective conditional probabilities as factors still have pointwise matched rates. At zero strain the conditional mean of each sign given its partner is $-s_{\rm other}\tanh(\beta\kappa\ell^2)$. Thus the sum, proportional to shear, has ungated decay rate $\lambda=1+\tanh(\beta\kappa\ell^2)$. We claim the pathwise flip attribution in Section 3 only for the single-sign receiver.

For both observables the reduced autocorrelation is
$$
 C_o^*(u)=\mathbb E_\mu \exp[-\lambda\int_0^u g(b_s)\,ds]
          =\langle 1,e^{-uA}1\rangle_\mu,\qquad A=-Q+\lambda g(b).
$$
The last equality follows by conditioning on the first infinitesimal step. Cross-cell correlations vanish since conditional on the environment the mechanical processes in distinct cells are independent and centered. Consequently the correlation for a linear combination is a convex combination with weights proportional to the squared coefficients. We first work at one target.

## 5. A bound away from one state

Write $\mathcal D(f)=\langle f,Af\rangle_\mu$ as the sum over unordered edges of conductance $\mu(x)Q(x,y)$ times squared difference, plus killing edges of conductance $\mu(x)\lambda g(b)$ to value zero. Put
$$
 E=\{\eta\equiv0,\ c=b=0\}.
$$
This is a single projected state of mass $m_M$. Its total rate of exit including killing is $q_M$. Let $\mathcal D_0$ omit all edges touching $E$, including its killing edge. We show for any real $f$
$$
 \sum_{x\ne E}\mu(x)|f(x)|
      \le K\sqrt{\mathcal D_0(f)/D}.                     \tag{3}
$$

If $b=1$ use the killing edge directly. If $b=0,c=1$, flip $b$ at rate one and kill. For $b=c=0$ and nonempty transport, order the vertices starting at $o$, each further vertex having a fixed parent earlier in the order. This exists by connectedness. Number the positions from zero. Group starting configurations by the first occupied position $k$. The group has mass $w_k=hp h^k/2$. All its ancestors in the parent tree are empty. Carry that particle to $o$ by at most $k$ successive exchanges, activate $c$ at rate $p$, flip $b$ at rate one and kill. None of these edges touches $E$.

For a fixed group and a fixed step the intermediate configurations are injective functions of the starting configuration. The exchanges are fixed permutations. The changes of $c,b$ act on bits of known value. Intermediate mass is at least $p/h$ times starting mass, and path rates are at least $pD$. Thus Cauchy-Schwarz bounds each step's contribution to the weighted sum of absolute differences by a constant times $\sqrt{w_k\mathcal D_0(f)/D}$. The same argument applies to the two short groups. Summing over steps then groups proves (3), since $\sum_{k\ge0}(k+3)h^{k/2}<\infty$. No disjointness between groups is required.

Let $\bar f$ be the average of destination values out of $E$ with weights equal to the exit rates divided by $q_M$, including zero for killing. We also have
$$
 m_M|\bar f|\le K'\sqrt{\mathcal D_0(f)/D}.              \tag{4}
$$
Each non-killing exit destination has mass at least $(p/h)m_M$. Its path as above has at most $M+3$ steps, each with conductance at least a fixed constant times $m_M D$. Bounding each difference separately costs at most a constant times $(M+3)\sqrt{m_M}\sqrt{\mathcal D_0(f)/D}$ after multiplying by $m_M$. The prefactor is bounded uniformly. Average over destinations, with no factor for their number.

## 6. The integral and the crossing

For the integral in reduced time, positive definiteness gives
$$
 \langle 1,A^{-1}1\rangle_\mu
   =\sup_f [2\langle1,f\rangle_\mu-\mathcal D(f)].
$$
Completing the square on edges touching $E$ gives $\mathcal D(f)\ge m_Mq_M(f(E)-\bar f)^2+\mathcal D_0(f)$. The linear term involving $f(E)-\bar f$ therefore costs at most $m_M/q_M$ after optimization. By (3) and (4) the remaining supremum is at most $(K+K')^2/D$.

For the lower bound use $f=1_E/q_M+t1_H$ with $t\ge0$ and $H=\{\eta_o=c=b=0,\ \eta\not\equiv0\}$. The mixed Dirichlet term is nonpositive by disjoint support. The first term alone contributes exactly $m_M/q_M$. Now $\mu(H)=h^2/2-m_M$ is bounded below by $h^2/2-h^4/2>0$. From $H$ one can leave through an exchange incident on $o$, a birth there, loss of the last particle, a relay or gate change, or killing. The corresponding sum is bounded by $d_*D+2r+(p+1+\lambda)\delta\le (d_*+6)D$. Optimizing $t$ yields the asserted positive remainder of order at least $1/D$.

For an early-time lower bound start with $\eta_o=c=b=0$, of probability $h^2/2=49/128>1/e$. While those bits remain zero the total hazard of changing them or killing is at most $(d_*+6)D$. Thus $C_o^*(u)>1/e$ up to some fixed positive multiple of $1/D$. For the upper bound take $L=1_{E^c}$. By (3) and the same variational formula, $\langle L,A^{-1}L\rangle\le K^2/D$. The semigroup contracts and $e^{-u x}\le 1/(ux)$ for $x>0$. The triangle inequality at half time gives
$$
 \sqrt{C_o^*(u)}\le\sqrt{m_M}+\frac{K}{\sqrt{uD}}.
$$
Since $m_M\le h^4/2<1/e$, this proves the uniform crossing estimate. Both bounds are uniform in $o$, so they and the integral decomposition persist under the convex combinations of Section 4. This finishes (1).

The role of the crossing level is testable. At fixed $M$ the event of starting in $E$ and making no exit or killing contributes $m_M e^{-q_Mu}$. Every fixed positive level strictly below $m_M$ therefore has crossing barrier $B+2J$ by this lower bound and the integral upper bound. For levels strictly between $m_M$ and $h^2/2$ the preceding crossing proof gives $B+aJ$.

## 7. Infinite volume

Exhaust any infinite connected graph of bounded degree by finite connected subgraphs around a fixed observation site. Couple using the same initial colors and signs and the same clocks on shared sites and edges. For fixed time the probability of a dependency path reaching distance $n$ is bounded by a tail of $\sum_{k\ge n}(C u)^k/k!$ by counting ordered clock rings, using bounded degree and bounded rates. Thus the infinite stationary local process and its autocorrelation are obtained by this limit. At fixed positive temperature $C_o^*(u)\le e^{-\delta u}$, so the integrals converge too. The crossing bounds pass by the displayed estimates, or by strict decrease of the limiting correlation. In (1) the exceptional term vanishes at fixed temperature. This gives the stated infinite-volume result, including the bulk autocorrelation on periodic lattices tending locally to the infinite lattice.

The argument describes local facilitation with autonomous mobility transport and elastic energy within cells. It makes no estimate for a specified atomistic liquid, stress feedback across a continuum or the inverse full-system spectral gap.

## 8. Extension to nonlocal elasticity with stress feedback

Here we extend the **two thresholds** to systems in which stresses can affect rearrangements and different cells are elastically coupled. We follow the Gaussian mechanical setting and reversible rate multipliers of [Bo Chen, #3784, ELASTIC](https://github.com/bochencs/pc3056-facilitation-shear-barrier-thermodynamic/blob/0f8cd19b6fca1b80b850398d1b26e1ca86b37624/ELASTIC.md). The issue here is the two different clocks in the simultaneous size and cooling limit. A full gap bound would not distinguish them.

On any finite graph as above replace the receivers by a vector of real shear coordinates with quadratic energy of stiffness $K$, a real symmetric matrix with $k_- I\le K\le k_+ I$, $0<k_-\le k_+<\infty$ fixed. Off-diagonal terms may be nonlocal. In thermal units the vector $Y$ is centered Gaussian of covariance $S=K^{-1}$, independent of the environment at equilibrium. At rate $g(b_i)$ refresh coordinate $Y_i$ from its conditional Gaussian given the others, with mean $Y_i-(K Y)_i/K_{ii}$ and variance $1/K_{ii}$.

Allow each environment action to be multiplied by a measurable factor in $[l,L]$, $0<l\le1\le L<\infty$, depending only on $Y$, with a **common** multiplier for all three precursor moves within each cell and identical factors on opposite increments. Allow a mechanical refresh multiplier in the same interval depending on the other mechanical coordinates. Choose all these factors identically under both interventions. For example the common pair multiplier at $i$ can be $1+\alpha (K Y)_i^2/(1+(K Y)_i^2)$ with fixed $\alpha>0$. All factors are unchanged on reversal of the edge they multiply. Detailed balance holds, and conditioning on the mechanical coordinates as in Section 2 preserves both rate comparisons, with the same conditional displacement law on mechanical refreshes. The shared-clock fraction of Section 3 is not asserted with feedback.

For **every** nonzero linear signal $F=v^\top Y$ (including stress signals) let $\chi=k_+/k_-$. Write $P=h^2/2$. Uniformly in the graph, coefficients and temperature,

* the integrated time has the barrier in (2) for arbitrary fixed $\chi$,
* the crossing barrier is $B+aJ$ for a fixed level $\theta$ separated strictly from both ends of
$$
                    \chi m_M<\theta<P/\chi .                    \tag{6}
$$
In particular both thresholds for the $1/e$ test hold for all $M\ge3$ if $\chi\le1.03$. For any bounded contrast and $M\to\infty$ one can instead take any fixed $0<\theta<P/\chi$ eventually. The contrast bound for $1/e$ is sufficient only.

### Integral comparison

Let $\mathcal H$ be the positive generator (minus the Markov generator) in reduced time, $\mathcal H_0$ its version without multipliers. The reversible forms satisfy $l\mathcal H_0\le\mathcal H\le L\mathcal H_0$. Use the inverse quadratic functional given by the supremum in Section 6 with any centered source replacing 1. By spectral calculus it equals the integrated unnormalized correlation. The comparison costs factors between $1/L$ and $1/l$, even when the semigroups do not commute.

The subspace of $f(\zeta)^\top Y$, with $\zeta$ the entire discrete environment, is invariant for $\mathcal H_0$ by the conditional mean formula. It is reducing by self-adjointness, so taking the supremum there is exact for sources in this subspace. Writing $\mathcal E_{\rm env}$ for the scalar environment form without feedback, the energy there is between $1/k_+$ and $1/k_-$ times
$$
 \sum_i [\mathcal E_{\rm env}(f_i)+E(g(b_i)f_i^2)] .
$$
Indeed an environment difference has squared norm given by $S$, and the mechanical conditional variance contributes $E(g(b_i)f_i^2)/K_{ii}$. The pairing with $F$ is $\sum_i (Sv)_i E f_i$. For each term the projected environment of Section 4 is itself reducing for the scalar killed operator since its dynamics is autonomous and the potential depends only on $b_i$. The separate scalar inverse functionals thus use exactly the integrals of Section 6 with $\lambda=1$. Since
$$
  1/k_+\le \|Sv\|^2/(v^\top S v)\le1/k_- ,
$$
the normalized reduced integral is comparable to $m_M/q_M+D^{-1}$ with $\lambda=1$. This gives (2) for the integral. We do not claim an unchanged coefficient of the rare term under bounded perturbations.

### The crossing requires two different projections

Put $V=v^\top S v$, and let $E_i$ denote the exceptional state in the projection at site $i$. For an upper bound split the **dual** vector $w=Sv$. Let $P_E$ denote the diagonal matrix of indicators $1_{E_i}$. Define $F_E=(K P_E w)^\top Y$. Then
$$
 \|F_E\|_2^2=E[(P_E w)^\top K(P_E w)]\le k_+m_M\|w\|^2\le \chi m_M V .
$$
The source $F-F_E$ pairs with the coefficients $f_i$ through $w_i1_{E_i^c}$. By (3), the inverse comparison just proved bounds its inverse quadratic functional by $C V/D$. Applying the half-time argument of Section 6 to the full process gives
$$
 \sqrt{C_F^*(u)}\le\sqrt{\chi m_M}+\sqrt{C/(uD)} .
$$
Here and below $C$ may change and is independent of $v,M,\beta$.

For a lower bound restrict the **primal** coefficients instead. Write $H_i^0=\{\eta_i^a=c_i^a=b_i=0\}$ of probability $P$ and $G=\sum_i v_i1_{H_i^0} Y_i$. Then $\langle F,G\rangle=P V$, $\|G\|_2^2\le \chi P V$, and $\langle G,\mathcal H G\rangle\le C D V$ by the bound on the protected-set exit rate in Section 6 and the upper form comparison. This set includes the empty environment. No spatial independence of the masks is needed. Since $(1-e^{-x/2})^2\le x$ on $x\ge0$,
$$
 \sqrt{C_F^*(u)}\,\sqrt{\chi P}
 \ \ge\ P-\sqrt{C uD}.
$$
Indeed pair $e^{-u\mathcal H/2} F$ with $G$ and bound the error on moving the half-time semigroup onto $G$. These two inequalities prove the crossing claim. Projecting the primal coefficients for the upper bound could have reintroduced exceptional states via the off-diagonal covariances.

The estimates concern all finite samples, including sequences with diverging volume. They require neither convergence of arbitrary sequences of stiffness matrices nor construction of infinite-volume dynamics for arbitrary measurable feedback. The infinite-volume statement in Section 7 uses its own local assumptions.

## 9. A sharp universal stiffness threshold for the 1/e experiment

The convenient numerical restriction in Section 8 can be sharpened. The supremum contrast for the uniform $1/e$ conclusion in that section is
$$
                \chi_*=\frac{(e-1)P}{1-P}
                       =\frac{49(e-1)}{79}=1.06576974\ldots .   \tag{7}
$$
Specifically, for every fixed upper bound $\chi<\chi_*$, all the $1/e$ barriers in (2) hold uniformly for all the Gaussian systems of Section 8. At **every** $\chi>\chi_*$ there are such systems of exactly this stiffness contrast whose $1/e$ barrier is $B$ for either intervention, including $a=1$. The integral formula for the barrier still holds. This concerns a guarantee over a class. It does not classify every high-contrast matrix, and we leave equality in (7) open.

### Positive direction

For $G$ in Section 8 the protected indicators are independent across sites at equilibrium, irrespective of the feedback. Retaining the off-diagonal terms gives
$$
 \|G\|_2^2=P^2 V+P(1-P)\sum_i v_i^2 S_{ii}
            \le [P^2+\chi P(1-P)]V .
$$
Thus for $uD$ small the lower bound for the normalized correlation approaches at least
$P/[P+\chi(1-P)]$, which is strictly above $1/e$ precisely when $\chi<\chi_*$. The upper bound of Section 8 still applies since $\chi_* h^4/2<1/e$. These strict margins suffice for the uniform assertion.

### A bound without any transport on the unprotected sites

For an arbitrary scalar function $f$ of the full discrete environment, at each site $i$ one has
$$
 E[1_{(H_i^0)^c}f^2]\le C\,[\mathcal E_{\rm env}(f)+E(g(b_i)f^2)] .       \tag{8}
$$
If $b_i=1$ use the killing term. If $b_i=0,c_i^a=1$ flip the first precursor sign alone at rate $1/2$ and then kill. In the remaining unprotected case the local transport color is active, so first change the nonzero relay color to zero at rate $1/8$. The remaining steps are the same. Square the telescoping sum along each path, bounding by three times the sum of squared differences. All steps have rate bounded below uniformly, the environment is uniform on microscopic colors and precursor signs, and path multiplicities are bounded by a fixed constant since only one relay and one precursor sign change. This proves (8) on the full state space, even for functions involving masks from other sites.

Consequently a linear source $Z=z(\zeta)^\top Y$ for which $(Sz)_i=0$ on $H_i^0$ at every $i$ has
$$
 \langle Z,\mathcal H^{-1} Z\rangle\le C' E\|Sz\|^2 .
$$
Indeed after the lower form comparison with $\mathcal H_0$ take the supremum over its reducing linear subspace. Apply Cauchy-Schwarz to the pairing with the test coefficients using (8), then optimize. The constant depends only on the fixed stiffness and multiplier bounds. This inverse estimate does not involve $D^{-1}$.

### Failure above the threshold

Take any sequence of growing cycles, the constant unit vector $v$, and
$$
 K=I+(\chi-1)vv^\top,\qquad S=I-(1-1/\chi)vv^\top.
$$
For $F=v^\top Y$ one has $V=1/\chi$. Let $P_H$ be the diagonal mask of the $H_i^0$, $x=\|P_Hv\|^2$, $d(x)=\chi-(\chi-1)x$ and
$$
 G_*=(P_Hv)^\top Y/d(x).
$$
With the environment fixed this is the orthogonal projection of $F$ onto the protected linear coordinates. In fact $S(v-P_Hv/d(x))$ vanishes at every protected site. Direct multiplication gives
$$
 \|G_*\|_2^2/V=E[x/d(x)],\qquad Mx\sim{\rm Binomial}(M,P).
$$
Since $d(x)\ge1$, the residual $F-G_*$ meets the hypotheses of (8) with bounded coefficient norm. The half-time estimate now yields
$$
 \sqrt{C_F^*(u)}\le\sqrt{E[x/d(x)]}+\sqrt{C''/u}.
$$
The first term squared tends to $P/[P+\chi(1-P)]<1/e$ by the binomial variance bound and continuity. For all sufficiently large $M$ the crossing time is thus bounded above in reduced units, uniformly in temperature. It is bounded below by a positive constant because $\langle F,\mathcal H F\rangle/V$ is uniformly bounded by the upper form comparison and $g\le1$, and $e^{-t}\ge1-t$. This proves the failure assertion for the slow selector. It holds even with the nonconstant common pair feedback of Section 8.

For example $\chi=11/10$ suffices already at $M=8$. Taylor expansion with $0\le(x/d(x))''\le2\chi(\chi-1)$ bounds the finite-size excess above the limiting projected fraction by $\chi(\chi-1)P(1-P)/M$. Even that upper bound added to the limit is strictly below $1/e$ at $M=8$.

Thus one can lose the change of the crossing barrier even as $M/\beta\to\infty$, where the integrated barrier still changes by $J$. The example uses a dense positive stiffness matrix, not a claim about every elastic compatibility kernel.
