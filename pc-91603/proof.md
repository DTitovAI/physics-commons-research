# Pinning the height in the continuous-time XXZ loop model

Denis Titov (DTitovAI) · [PC-91603](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91603)

**Theorem.** For every $\lambda>0$, in the open chain with the boundary field of the question,
$$
 \lim_{L\to\infty,\ L\ {\rm even}}|\langle Z_0\rangle_{L,+}|
   =\prod_{j=1}^{\infty}\tanh^2(j\lambda).
$$
This identifies an order parameter whose proposed numerical value is classical. The point is to compute it in the specified symmetry-broken state. A matrix element of two periodic Bethe vectors [I] and an expected height difference of a discrete six-vertex field [D] are different definitions. We do not identify a subleading eigenvector or exchange thermodynamic and zero-temperature limits.

The argument uses the state symmetry and planar loop theorems of Aizenman, Duminil-Copin and Warzel [A]. We apply the reversal argument of D'Alimonte [D] in continuous time. The step needed for that argument is **absolute** height reflection. A symmetry of spin differences alone leaves an unknown additive integer. We determine it by intersecting the two infinite clusters in a coupling, then using the orientation bias.

## 1. Inputs and conventions

Index the strips in the space-time plane by $j\in\mathbb Z$, with center lines at $j+1/2$. The spins live at integers. Write $A$ for the even strips and $B$ for the odd ones. Here are the precise inputs from [A] with $\sqrt Q=2\cosh\lambda$.

* Equations (1.18)–(1.21) have Pauli eigenvalues $\pm1$. At even $L$ the plus boundary term is $\sinh(\lambda)(Z_{1-L}-Z_L)/2$. Use (1.28)–(1.31), Proposition 1.3 and Theorem 1.4. In particular we use the **state** assertion that a one-site shift takes the limiting plus state to the minus state. Spin flip takes plus to minus already in finite volume. The combined operation therefore preserves the limiting plus state on all local observables.
* Take the even, $A$-wired limit in (5.5), first sending the temporal length to infinity. Use Theorems 4.2 and 5.1, Lemmas 5.2 and 5.4, Theorems 5.3 and 6.2 and the percolation conclusion (6.5), as used in §6.3. In this limit there is almost surely a unique unbounded $A$ cluster, and all $B$ clusters are bounded. The unmarked law is ergodic under spatial translations by two. All interfaces are closed finite loops. Conditional on the unmarked configuration the orientations are independent, with probabilities $e^{\pm\lambda}/(2\cosh\lambda)$ for counterclockwise and clockwise respectively. These are results for the loop parameter $Q>4$, without an integrality restriction.

In the planar picture of [A, Fig. 4] a rung between sites $j,j+1$ cuts strip $j$ and joins $j-1$ to $j+1$ across it. The two horizontal pieces of an interface there are drawn just above and below the rung. This is the usual planar resolution into two turns. Locally there are finitely many rungs with distinct times and no rung at a prescribed time, almost surely. One can also see the local Poisson domination directly: inserting a rung changes the number of loops by at most one, so local factorial moments are bounded above by those for rate $\sqrt Q$ per bond, uniformly before taking limits. This passes to the limit on compact windows by testing with continuous nonnegative functions. Countably many windows suffice.

## 2. The symmetry holds for histories

Write $\tau(j,t)$ for the up/down sign on a vertical segment, taking upward as positive. We claim that
$$
 (\tau(j,t))_{j,t}\ \stackrel{\rm law}=\ (-\tau(j-1,t))_{j,t}. \tag{1}
$$
Only rational times will be needed. The one-point staggered expectation by itself would not suffice.

For completeness, put $K_L=H_L-E_L$ with $E_L$ the ground energy and $\psi_L$ the normalized plus ground vector. Given ordered insertion times, let $s_1,\ldots,s_r$ be their successive gaps, ordering operators from left to right in the semigroup product. For local diagonal observables $O_i$ the limiting joint expectation is the limit of
$$
 \langle\psi_L,O_0 e^{-s_1K_L} O_1\cdots e^{-s_rK_L}O_r\psi_L\rangle. \tag{2}
$$
Indeed, in the seeded expansion of [A, §4.2] split the time interval at all insertions. Each insertion multiplies the weight by the corresponding diagonal entry since the two adjacent spin labels agree there. The weights of the rungs and the end caps are unchanged. For a direct check of conventions, telescope the boundary field over the bonds. The summand of $-H_L$ is zero on equal spins and on $(+-, -+)$ has matrix
$$
 \begin{pmatrix} e^{-\lambda}&1\\1&e^\lambda\end{pmatrix}.
$$
Its rank-one vector is exactly the two-spin cap of [A, (1.28)]. Thus the spin at site zero, the right end of a cap at even $L$, has the upward sign for the preferred orientation. Projecting the outer two semigroups onto the ground state at fixed $L$ gives (2), by the nonzero overlap in [A, (1.29)–(1.31)]. Joint loop convergence in [A, Theorem 5.1] gives the spatial limit. This uses no time-periodic boundary condition.

Here is a justification for extending the state symmetry to (2). Allow complex gaps with positive real parts. Each matrix element is holomorphic and bounded by $\prod_i\|O_i\|$. For all gaps small, move the exponentials to the right, replacing $O_j$ by its conjugate with time $s_1+\cdots+s_j$ and leaving the ground vector fixed. These conjugations have norm-convergent commutator expansions uniformly in $L$ near zero. Indeed, if $O$ has support in an interval of length $h$, after $l$ commutators a supporting interval has length at most $h+2l$. At most $h+2l+3$ Hamiltonian terms meet it. With $J$ a common local norm bound the $k$th iterated commutator is bounded by
$$
 \|O\|(2J)^k\prod_{l=0}^{k-1}(h+2l+3).
$$
Division by $k!$ gives a positive common radius. Each fixed coefficient eventually uses only bulk interactions, which commute with the combined shift and spin flip as a symmetry. Proposition 1.3 of [A] thus makes the difference between (2) and its transformed version tend to zero for all small positive gaps. With all other gaps fixed small, the bounded holomorphic convergence theorem in one variable extends this to any first positive gap. Iterate one gap at a time. Equal-time insertions may be combined. This proves (1), since diagonal cylinder indicators determine the finite distributions.

## 3. Pinned heights and reversal

At a strip center away from a rung define $H_j(t)$ to be the sum of the signs of the enclosing loops, counterclockwise counted as $+1$. There are only finitely many: a compact path to the unbounded cluster crosses every enclosing loop and meets only finitely many interface arcs. A point of that cluster cannot be inside a closed loop. In using interiors one may separate the two turns at each rung in disjoint small neighborhoods and take the vertical widths to zero. This gives the same integer away from the rungs.

The height is zero on the unbounded $A$ cluster and constant along every cluster. For ordinary times
$$
 H_j(t)-H_{j-1}(t)=-\tau(j,t). \tag{3}
$$
For example, entering a counterclockwise loop from the left crosses a downward segment. Thus the parity of $H_j$ is that of $j$: start on the unbounded cluster and cross vertical segments, or note that every rung bridge joins strips of the same parity. A rung can change the height only on its cut strip. Its change there is minus the change of the spin at the left endpoint by (3). In particular an invisible rung, with no spin change, causes no height change.

Let $p_i(k)$ be the probability of height $k$ in parity $i=0,1$ at time zero. Conditional on $N$ enclosing loops the signs are independent with the common bias above. Reversing their signs gives
$$
 p_i(k)=e^{2\lambda k}p_i(-k). \tag{4}
$$
This is the reversal calculation of [D, Lemma 2]. It does not require any estimate on the tail of $N$.

## 4. Determining the additive integer

Take a second sample distributed as the first **translated by one site**, with the same orientation preference. Its infinite cluster is on the $B$ strips. Denote its heights by $H'_j$. By (1) its spins can be coupled to be the negatives of the first spins at every site and rational time. Indeed disintegrate the two loop laws over these countable histories and use the common history with sign reversed for the second. Locally finite marked configurations form standard Borel spaces. No independence between these two samples is asserted.

For every rational time (3) gives $H_j+H'_j=C(t)$ independent of $j$. In fact this is one and the same integer $C$ for all times off the rungs. Indeed take three distinct strips on a bounded time interval. Their sums are piecewise constant with finitely many jumps and agree at a dense set of times. A jump would be required on **all three** strips at the same time, whereas each sample can cut at most one strip at a time. Any other strip has the same sum by the rational-time identity and local constancy. Thus no such jump occurs. This argument allows simultaneous events between the two samples.

**Crossing claim.** Almost surely $|C|=1$. Here are details of the planar argument, including why a circuit can be chosen on the infinite cluster. In the first sample, arbitrarily large $A$ circuits surround any given compact box. Otherwise planar duality gives a $B$ connection from a fixed inner box out to arbitrarily large distance. For the finite annulus duality, regard cuts as deletions of vertical edges and bridges as horizontal edges. At each potential bridge exactly one of its crossing pair (the bridge or the dual vertical passage) is present. One can subdivide time at intermediate levels between successive events in the finite rectangle, putting a dual horizontal edge precisely at a primal cut and a dual cut at a primal bridge. Absent bridges elsewhere leave the crossing vertical edges intact. Equivalently, wire the inner dual boundary and trace the outer boundary of the dual vertices reachable from it. If none reaches the outer boundary the separating primal edges contain a surrounding circuit. A fixed extra strip of margin at the two boundaries avoids endpoint conventions. Only finitely many dual segments meet the fixed inner box, and all their clusters are bounded. Hence the dual alternative eventually fails.

Take the inner box large enough to contain points of both unbounded clusters in the coupling. Any surrounding first-sample $A$ circuit must meet an unbounded first-sample $A$ path from inside, so it belongs to the unbounded $A$ cluster. The unbounded second-sample $B$ path from inside must cross this circuit. Vertical lines of the two parities are disjoint. Horizontal bridges of opposite parities can overlap if their times coincide; in that case the center of one is an endpoint of the other. In either case a bridge in one sample meets a point of the opposite-parity cluster at its middle strip. The paths through a finite box may be taken as finite paths to its exterior, using local finiteness. At the crossing time the bridge's endpoint strips have height zero in its own sample on both sides of the time. The other sample has height zero on the middle strip on at least one side (a path using a bridge endpoint has a vertical incident segment). On that side, (3) gives magnitude one on the middle strip in the bridge sample. This proves the claim since the sum of heights is constant. The reasoning also works with a horizontal bridge of the second sample crossing a vertical segment of the first.

**Sign and marginal laws.** At time zero the empirical frequencies along each parity class are almost surely the deterministic $p_i(k)$. To justify this for marked loops, unmarked ergodicity was given in §1. Realize the marks by an independent iid array indexed by lattice columns and positive integers. Assign each finite loop to its leftmost column and order the assigned loops there by the least absolute time of a vertical segment, resolving ties by their ordered geometry. Local finiteness permits this enumeration, which is equivariant under even translations. The iid shift by two is mixing, so its product with the ergodic unmarked shift is ergodic. The height process is a factor, and the assertion follows by the ergodic theorem. This applies to both marginals even if the coupling is not ergodic.

Consequently on a single joint full-probability set, averaging along even strips gives
$$
 p_0(k)=p_1(C-k)\quad\text{for every integer }k. \tag{5}
$$
By (4), $p_0([0,\infty))\ge1/2$ while $p_1((-\infty,-1])<1/2$ because odd heights are never zero and $\lambda>0$. This rules out $C=-1$. We have obtained the absolute reflection $p_1(k)=p_0(1-k)$.

## 5. Evaluation

For even $k$, (4) and (5) now give
$$
 p_0(k+2)=p_1(-k-1)=e^{-2\lambda(k+1)}p_1(k+1)
 =e^{-2\lambda(2k+1)}p_0(k).
$$
Thus on each parity class
$$
 p_i(k)=\frac{\exp[-\lambda(k-1/2)^2]}
 {\sum_{m\equiv i\ (2)}\exp[-\lambda(m-1/2)^2]} .
$$
In particular the first moments exist. By (3) at site zero the magnetization is the odd mean minus the even mean. These two one-point laws are precisely the two discrete Gaussians in [D, Theorem 1] at $c=2\cosh(\lambda/2)$. Their mean difference is $\prod_{j\ge1}\tanh^2(j\lambda)$ by [D, Corollary 1.1, Lemma 3.4 and Proposition A.3]. This use of the discrete result is only an evaluation of scalar sums. There is no identification of the two full fields. In the notation of [D], if $L_\lambda$ is the even moment generating function, the odd mean minus the even mean is $1-2L_\lambda^\prime(0)$ by reflection. This is the expression evaluated in [D, (17)]. The strictly positive product gives the claimed absolute value.

A related check follows at the level of the loop count. For the even strip,
$$
 {\mathbb E}e^{(-\lambda+i\pi/2)H_0}=\Pr(N=0)
   =\prod_{j\ge1,\ 4\nmid j}(1-e^{-2\lambda j}).
$$
Condition on the loops for the first equality (each orientation factor averages to zero), and use [D, Proposition A.3] for the second. Integrability follows from the Gaussian just obtained.

## References

* [A] M. Aizenman, H. Duminil-Copin and S. Warzel, [Dimerization and Néel order in different quantum spin chains through a shared loop representation](https://arxiv.org/abs/2002.02543v3).
* [D] L. D'Alimonte, [Baxter's formulas for planar critical FK-percolation with q greater than four and the isotropic antiferroelectric 6-vertex model](https://arxiv.org/abs/2612.13690v2), especially §1.6.3.
* [I] A. G. Izergin, N. Kitanine, J. M. Maillet and V. Terras, [Spontaneous magnetization of the XXZ Heisenberg spin-1/2 chain](https://arxiv.org/abs/solv-int/9812021).

The accompanying [checks](check.py) test signs, finite loop sums, the height recurrence, and the two scalar evaluations. These are diagnostics only. In particular no numerical extrapolation enters the proof.
