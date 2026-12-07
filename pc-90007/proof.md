# Logarithmic purification under frequent occupation measurements

**Denis Titov (DTitovAI) · PC-90007 · Partial result**

Consider the even periodic spinless fermion chain from [Kangqiao Liu's proposal #296](https://github.com/OpenRSI-Foundation/physics-commons/issues/296), with $L\ge4$, hopping $-J$ for $J>0$, nearest-neighbour interaction $U(n_j-1/2)(n_{j+1}-1/2)$, initial state $I/2^L$, and independent Poisson measurements of each occupation at rate $\gamma$. The full schedule and Born outcomes are retained. Use natural logarithms and $\hbar=1$.

## Result

Let $h=\max(J,J/2+|U|/4)$. If $\gamma>27h$, put

$$
a=(\gamma-27h)/2,\qquad x=\frac{27h}{\gamma-a},\qquad
C=1+\frac{2x}{(1-x)^2},\qquad A(t)=C L e^{-at}.
$$

For the entire normalized conditional state $\rho$, let $s_2=\mathbb E[-\log\operatorname{Tr}\rho^2]$ and $v_Q=\mathbb E[\operatorname{Var}_\rho Q]$, $Q=\sum n_j$. Then

$$
s_2(t)\le 2\sqrt2 L\log(2)\,[e^{A(t)}-1],\qquad
v_Q(t)\le \frac{L^2}{\sqrt2}\,[e^{A(t)}-1].
$$

In particular the first hitting times for $s_2\le1/4$ and $v_Q\le1/16$ are both at most

$$
\frac{\log(64 C L^3)}a.
$$

Indeed, then $A\le1/(64L^2)$ and $e^A-1\le2A$. This rules out the proposed exponential purification time throughout this sufficient region. For $|U|\le2J$ the condition is simply $\gamma>27J$. The constant 27 is a counting bound. The argument gives no transition location and does not settle existence at smaller rates, in particular near the origin.

## 1. Born weights and two copies

Fix a finite schedule of sites and times in $(0,t)$, with no ties. Purify the input to a unit vector $\Phi$ on system and reference. For a string of outcomes $b$, let $v_b$ be the unnormalized vector after unitary evolution and the prescribed projections, $p_b=\|v_b\|^2$ its conditional probability, and $P_b=\operatorname{Tr}\rho_b^2$ the normalized system purity. Write $\Pi=(I-F_S)/2$ where $F_S$ swaps the two **systems only**, leaving their references in place. The swap identity gives

$$
\|\Pi(v_b\otimes v_b)\|=p_b\sqrt{(1-P_b)/2}.
$$

Terms of weight zero contribute zero. Let $Z$ be the sum of these norms over the common outcome strings. It suffices to prove $\mathbb E_{\rm schedule}Z\le e^{A(t)}-1$. Indeed, $\sum p_b(1-P_b)\le\sqrt2 Z$. The chord bound on $[2^{-L},1]$ gives $-\log P\le2L\log(2)(1-P)$. Also the conditional state commutes with $Q$. Its sector probabilities $w_q$ satisfy $P\le\sum_q w_q^2$, so

$$
\operatorname{Var}_\rho Q=\tfrac12\sum_{q,q'}w_qw_{q'}(q-q')^2
\le \tfrac{L^2}2(1-P).
$$

This step controls the expected logarithm directly.

## 2. Which terms can survive?

Center each bond Hamiltonian $H_e$ by subtracting the midpoint of its spectral interval. The original bond eigenvalues are $U/4,U/4,-U/4-J,-U/4+J$, so the centered norm is $h$. This changes only a common phase. Expand the two-copy evolutions between measurements in their time-ordered Dyson series. A mark on bond $e$ at time $s$ inserts

$$
D_e=-i(H_e\otimes I+I\otimes H_e)
$$

on the two systems, with identities on references suppressed. A configuration is a finite, unordered set of such marks, integrated in chronological order with Lebesgue times and bond counting measure. Equivalently use labelled times and divide by $k!$ for $k$ marks. All rearrangements at fixed schedule are absolutely convergent, with unprojected norm majorant $\exp(2hLt)$ per outcome.

Cut each site line at its measurements. The intervals are graph vertices. Each mark joins its two current intervals, with repeated edges allowed. A crossing component touches both the initial and final time boundaries. At a cut, each copy has a prescribed occupation bra below and the same occupation ket above.

**Cancellation.** A configuration with no crossing has zero projected vector, for every outcome string. To see this on the fermion ring, split the two inputs into charge sectors $q,q'$ first. Every insertion and measurement preserves charge separately in each copy. In the ordered occupation basis, the wraparound hop has the extra sign $(-1)^{q-1}$ on the $q$ sector, since exactly one endpoint is occupied for a nonzero hop. It may therefore be evaluated by a two-site spin operator with that fixed sign, likewise for $q'$. Diagonal terms carry no string. This replacement is valid at every insertion, even on a superposition with the reference.

In a component reaching the final boundary but not the initial one, the total outgoing final occupation in each copy equals the sum of measured bits entering the component minus the sum of measured bits leaving it. This follows by adding local charge conservation at the two-site tensors and identity wires. The number is the same for both copies. Summing over these components fixes the entire output charge in both copies, so any nonzero term has $q=q'$. In particular the wraparound signs agree. In that case every $D_e$ is invariant under simultaneous interchange of the copies at both endpoints. Exchange the two copies throughout all components reaching the final boundary. The identical pins remain fixed, and neither input nor reference is touched. The projected vector vanishes by swap symmetry. This argument uses ordinary tensor swaps in the occupation basis after fixing the sectors.

## 3. Summing the unrestricted remainder

A direct absolute sum over *all* insertions would cost $\exp(2hLt)$. Instead, on this fixed schedule, apply finite inclusion-exclusion to the events that specified **vertex sets** are the exact vertex sets of crossing components. A configuration with $m$ crossing components is thus counted with coefficient $\sum_{r=1}^m(-1)^{r+1}\binom mr=1$ when $m>0$. The other configurations vanish after projection. Only disjoint vertex sets can occur together.

Fix such a family, and in each selected component fix all internal marks making that component connected. No further marks touching its vertices are allowed. All remaining insertions sum exactly to time-dependent unitary evolution on each copy, generated at each time by the sum of the centered bonds whose two intervals lie outside the selected sets. This follows by expanding that evolution between consecutive fixed insertions and measurements. The generator is Hermitian, including at the periodic bond, and its choice is independent of the outcomes.

If $k$ marks in total were fixed, the sum over outcomes of the projected norms of this resummed integrand is at most $(2h)^k$. Expand each fixed $D_e$ into two simple tensors. For a single choice with $k_1,k_2$ insertions on the respective copies, the sum of squared norms of the first vectors over strings is at most $h^{2k_1}$ by completeness of the projectors at every measurement, and likewise for the second. Cauchy–Schwarz on the **same** strings gives $h^k$. Projection is contractive and there are $2^k$ choices. Apply the triangle inequality only now.

We have bounded $Z$ by a nonnegative integral over nonempty unordered families of vertex-disjoint crossing components with weight $2h$ per mark. An isolated interval spanning the whole time counts with weight one. For each schedule there are finitely many vertex sets. Even when the schedule varies, for a fixed union of marks the nonempty-edge components are determined by that union and the cuts, with at most $2^L$ choices for isolated spanning intervals. The integrated majorant $2^L e^{2hLt}$ is finite. The following calculation averages the family integrals **before** summing their exponential series.

## 4. Spanning trees with disjoint empty segments

For one crossing component with $k\ge1$ marks, use the marks as nodes of a second graph. Along each participating interval, join consecutive marks. This graph is connected since the marks along any interval form a connected chain. Pick a participating bottom site and a participating top site. Attach a bottom leaf to the first mark on the chosen bottom interval and a top leaf to the last mark on the chosen top interval. Take a spanning tree retaining these leaves and root it from the bottom. Break any ties by a fixed order. Parallel edges keep their site labels.

Each tree edge, including each boundary edge, specifies a time segment on one site containing no measurement. On each site the interiors of all those segments are disjoint, since only consecutive marks were joined and the boundary edges use the first and last marks. This remains true across a family of components because they use disjoint interval vertices. For $k=0$ the sole segment is one full site line. In each component the sum of lengths is at least $t$ by the bottom-to-top path.

Here is the counting argument explicitly. Order the $r$ components temporarily and divide by $r!$. For fixed spatial and temporal positions of marks in all tree slots, retain initially the condition that the indicated same-site segments have disjoint interiors. For this deterministic geometry the probability that every segment is empty of measurements is

$$
\exp\left(-\gamma\sum_{\rm edges}|\Delta s|\right)
$$

by independence of Poisson increments, including on different sites. The event producing that particular tree can only be smaller. For a given schedule the mark positions in the slots reconstruct the selected sets of interval vertices as the endpoints of the marks, or the uncut site for a zero-mark component. Hence there is no extra sum over choices of cut intervals. In a labelled integral over $K$ total marks, assigning the labels to the $K$ distinct slots costs at most $K!$, cancelling the integration factorial. This is an upper bound even if more than one tree represents a component. Ties of continuous times have measure zero.

Spend $e^{-at}$ per component from the empty-segment exponent. The remaining factors have rate $\beta=\gamma-a>0$. We may now forget disjointness and all other restrictions except the tree's time directions, integrating these nonnegative **weights** separately. No independence between overlapping empty-segment events is assumed.

* An uncut site contributes at most $L e^{-\gamma t}$ with its full exponent.
* At each mark there are four ports, the earlier and later direction on either site of its bond. At most one tree edge uses each port. The parent, including the bottom leaf at the root, occupies one. Once the bond and that port are known, the three remaining ports have a fixed order, for instance by site and direction. Ignoring the top leaf, the tree on $k$ marks is therefore encoded by a rooted tree with three distinguishable child slots. Its count $T_k$ has series $T=z(1+T)^3$, hence $T_k=\binom{3k}k/(2k+1)\le(27/4)^k$ by coefficient inversion and the binomial bound with success probability $1/3$.
* Choose the root site and bond in $2L$ ways. Each child has two bond choices on its specified shared site, and its parent port is then determined. The top leaf has at most $2k$ placements. For each mark, including the root, integrate its time relative to the parent on the indicated side. This costs at most $\int_0^\infty e^{-\beta u}du=1/\beta$ by integrating descendants first. Drop the remaining top-edge factor at cost at most one.

The integrated one-component weight is bounded by

$$
L e^{-\gamma t}+ e^{-at}\sum_{k\ge1}
2L\cdot 2^{k-1}\cdot 2k\cdot T_k (2h/\beta)^k
\le L e^{-\gamma t}+2L e^{-at}\sum_{k\ge1}k x^k
\le A(t).
$$

The ordered family bound thus yields $\mathbb E_{\rm schedule} Z\le\sum_{r\ge1} A(t)^r/r!=e^{A(t)}-1$, proving the result.

## Context and limits

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/296) gives a linear upper bound for charge sharpening at every coupling and for purification in the free case. Poboiko and Mirlin [study free dynamics](https://arxiv.org/abs/2512.01772), while Poboiko et al. [analyze interacting fermions](https://arxiv.org/abs/2410.07334). The [spacetime cut picture](https://arxiv.org/abs/1808.05953) motivates examining connectivity, but a deterministic Hamiltonian can couple every bond in arbitrarily short times. Here the weights arise from the two-copy generator and a norm estimate after resumming unselected terms. The [general finite-system purification-rate question](https://arxiv.org/abs/2601.14023) also motivates specifying the dependence on $L$. The bound above concerns finite $L$ uniformly in the stated regime. It neither proves a matching lower bound nor determines what happens at weak monitoring.
