# Optimal order of local readout width for mobile Bell sectors

**Denis Titov · [PC-3063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3063)**

**Main result and prior work.** [Qian, issue 2968](https://github.com/OpenRSI-Foundation/physics-commons/issues/2968) already gives the basic criterion and a high-density and dilute comparison. Our strengthening is **Section 9**, using the model of Sections 5–6. In that model the optimal order of the probe width for a fixed nonzero gap below two is $(L+1)/N$, uniformly over all states of either sector and over all window positions. For fixed bounded support, positive lower density is necessary and sufficient. Sections 1–8 give the framework, supplementary calculations and scope.

## 1. What can be decided

For the given sequence, sector labels, couplings and preparation rule there is an exact necessary and sufficient test using **linear commutator equations and finite preparation constraints**. One takes two ordered limits of finite-block feasibility thresholds. These limits enforce the same limiting energy and a separation at every sufficiently large size. All finite tests for algebraic data and ordinary bounded-depth unitary preparations are decidable. Their size can be exponential or worse. A universally terminating yes/no algorithm on arbitrary computably specified sequences is impossible, even for fixed labels in a single local family.

We also give a spin chain with exponentially many mobile sectors. No bounded-depth basis spans an individual sector at filling $4/5$, yet it contains depth-one preparations. Two labels in the same ordinary symmetry sector yield identical one-site data for the chosen preparations at all times, and a three-site long-time signal with limiting lower bound $4/5$ anywhere on the chain. In a dilute version *every* fixed-size probe fails for every preparation. These statements use the finite-size infinite-time average before taking large size.

## 2. Finite certificates without energy eigenvectors

Write $P,Q$ for the supplied orthogonal sector projections in the specified ordinary charge block at length $L$. Test membership in that block, orthogonality and $[h_a,P]=[h_a,Q]=0$ term by term. One can find the common commutant by linear equations if needed. Which projections to compare must be specified when a multiplicity admits many choices. For late-time averages use $H=\sum_a g_a h_a$ at the couplings of interest. Projecting onto the common commutant alone could lose a resonance of this $H$.

Take a local Hermitian probe $A$ with norm at most one. For each $S=P,Q$ compress to its range, writing $H_S,A_S$. Solve in Hermitian matrices
$$
 A_S=B_S+i[H_S,X_S],\qquad [H_S,B_S]=0. \tag{1}
$$
The map $X\mapsto i[H_S,X]$ is skew-adjoint in the real Hilbert space with inner product $\operatorname{Tr}(XY)$. Its range is the orthogonal complement of its kernel. Thus a solution exists and $B_S$ is unique, regardless of degeneracy. In any state $\psi$ in the sector, the time integral of the commutator is a difference of two expectations of $X_S$. Dividing by time proves that the desired average equals $\langle B_S\rangle_\psi$. No choice of basis inside an energy eigenspace is made. One may instead work on the full space and compress the result.

For a construction with a single local seed put $D=i[H,\cdot]$. Form a maximal independent initial list from $DA,D^2A,\ldots$ until the first dependence. Project $A$ orthogonally off the list using its Gram matrix. The span is $D$-invariant and contains $DA$, so the residual has derivative in the span. Skew-adjointness also puts its derivative in the orthogonal complement. This gives (1), with $X$ obtained by lowering the powers in the fitted combination by one. Nested commutators can start from local interactions directly. The list can be empty. A truncated certificate is rigorous if $B_S$ commutes exactly and the first equation has operator-norm residual at most $\eta_S$. The error on the gap is then at most $\eta_P+\eta_Q$. A small commutator by itself gives no such infinite-time guarantee.

**A simultaneous calculation for multiple probes.** There is a second option that avoids iteration in the larger commutator space. For either compressed Hermitian matrix $H$ find the first power relation
$
 H^r=\sum_{j=0}^{r-1}c_j H^j
$
by the first singular leading Gram matrix of $I,H,\ldots$ under the trace inner product. This gives the monic minimal polynomial $f$. Take its Newton sums $s_k$ through $2r-2$, including $s_0=r$, and set $G_{ij}=s_{i+j}$ for $0\le i,j<r$. Then the required answer for **every** probe is
$
 \mathcal E_H(A)=\sum_{i,j=0}^{r-1}(G^{-1})_{ij} H^i A H^j . \tag{1a}
$
To prove it, write $V_{\lambda j}=\lambda^j$ with one row for each distinct energy. Hermiticity gives exactly these simple roots of $f$, so $V$ is square, $G=V^\mathsf{T}V$ and $VG^{-1}V^\mathsf{T}=I$. The multiplier on a block between two energies is precisely their Kronecker delta. All elements of every equal-energy block survive. One never has to evaluate the roots. Using $\operatorname{Tr} H^k$ in place of $s_k$ in the **second** Gram matrix would divide each equal-energy block by its multiplicity. For real hopping and diagonal probes the transition weights between position lists $x,y$ are the quadratic forms $v_{xy}^{\mathsf T} G^{-1}v_{xy}$ with $v_{xy,j}=(H^j)_{xy}$.

The projection principle is established, see [Nebendahl](https://arxiv.org/abs/1503.01658) and the [Mazur–Suzuki discussion](https://arxiv.org/abs/2007.04562). The next test adds exact preparation, common-energy and size quantifiers.

## 3. One energy, one witness and all large sizes

Fix a depth and gate range bound $b$ independent of $L$, including depth zero. Let $\mathcal P_{S,L}(b)$ be the allowed preparations in $S$. For pure circuits these are normalized product inputs with the admissible gates followed by the **constraint** $S\psi=\psi$. No physical postselection is assumed. If the protocol requires symmetry-preserving gates impose that too. Write $u_L(\psi)=\langle H\rangle_\psi/L$. For a fixed bounded probe prescription $A$, a rational gap $\delta>0$, and lengths $m\le n$, compute
$$
 r_{m,n}=\min_{e,\{\psi_L,\phi_L\}_{L=m}^n}
 \max_{m\le L\le n}
 \max\{|u_L(\psi_L)-e|,|u_L(\phi_L)-e|\}. \tag{2}
$$
Here $e\in[-C,C]$ for a finite positive integer $C$, and at **each** size the constraints are
$$
 \psi_L\in\mathcal P_{P,L}(b),\quad \phi_L\in\mathcal P_{Q,L}(b),\quad
 |\langle B_P\rangle_{\psi_L}-\langle B_Q\rangle_{\phi_L}|\ge\delta .
$$
An infeasible minimum is $+\infty$. For a signed requirement use the desired sign throughout. The test is
$$
 \boxed{\quad \exists b,C,A,\delta>0\ \text{as above with}\
        \lim_{m\to\infty}\lim_{n\to\infty}r_{m,n}=0.\quad} \tag{3}
$$
Here $b$ includes the option of depth zero. A fixed observable on a fixed finite support can be taken from a countable dense list, with its placement rule fixed. Replacing it in norm by $\epsilon$ costs at most $2\epsilon$ in signal. When the convention permits a size-dependent bounded-support probe, put the probe choice inside each size's constraints with one common support bound. On a given allowed support one can equivalently use the trace norm of the difference of time-averaged reduced states, recovered by (1) on a local operator basis. This latter optimization need not give a single fixed observable for all lengths.

All finite tests at rational tolerance are polynomial feasibility problems over the reals for algebraic input. Use real and imaginary parts of the amplitudes and gate entries, unitarity, the finite union of allowed gate layouts, (1), and the stated inequalities. Norm constraints on Hermitian probes are matrix inequalities. Real quantifier elimination suffices. Compactness gives attainment in (2) for the usual gate sets (arbitrary local unitaries or finite sets). For other preparation sets use infima and arbitrarily small slack. This is a construction from finite data, with no nondegeneracy promise or lower bound on level spacings.

**Proof of (3).** Witness sequences with common limiting energy give the test by restricting their tails. Conversely the inner limit increases in $n$ and the resulting numbers decrease in $m$. If (3) holds, choose increasing $m_j$ so all blocks starting at $m_j$ admit tolerance $2^{-j}$ (choose the limits strictly smaller). For each size the feasible common energies at this tolerance form a compact subset of $[-C,C]$. The nested finite intersections are nonempty, so a single $e_j$ works on the entire tail. For nonclosed preparation sets take closures of the energy sets and double the tolerance. Take a convergent subsequence $e_j\to e_*$. On the lengths from one selected $m_j$ to the next use its witnesses. The errors relative to $e_*$ tend to zero and the gap remains at least $\delta$. This gives the required sequences, ignoring a finite prefix. If inputs are required at the finitely many initial sizes as well, add the corresponding nonemptiness tests. Checking merely that the two energies approach each other at each size could allow both to oscillate with size.

## 4. Sector-resolved thermalization

The criterion itself requires no ETH assumption. Here is a sufficient hypothesis under which it tests the difference of thermodynamic sector values exactly. Suppose the interaction strength per site and range are uniformly bounded and the circuits are built from product states. For a common reachable density $e$ and each probe assume that in each sector the dephased probe in a fixed small energy-density neighborhood approaches a continuous function $f_S(H_S/L)$ in operator norm, with error $o(1)$. Equivalently require uniform operator-norm control on each full equal-energy block in the neighborhood, including its internal coherences. A shrinking neighborhood also works if the preparations concentrate inside it.

At bounded depth the variance of $H/L$ is $O(1/L)$, since separated terms with disjoint input cones factorize and only $O(L)$ total weighted nearby pairs remain. Hence the mass outside any fixed neighborhood of the limiting energy tends to zero. Boundedness of $B_S$ follows from time averaging, and continuity now gives $\langle B_S\rangle\to f_S(e)$. Under this hypothesis at all matched reachable densities, the labels are distinguishable exactly when one of the allowed local functions differs at such a density. In its absence (3) tests operational memory. A positive test alone does not imply thermalization inside either sector.

## 5. Mobile entangled sectors

Consider an open chain with site states $0,A_\uparrow,A_\downarrow,B_\uparrow,B_\downarrow$. A particle can hop into a neighboring vacancy with its type and spin unchanged. Particles cannot pass each other. Work at $N_A=N_B=M$ and restrict attention to the same ordered species string $(AB)^M$. Put $N=2M<L$. At each ordered pair of ranks $(2j-1,2j)$ use the four real Bell states
$$
 \Phi^\pm=(|\uparrow\uparrow\rangle\pm|\downarrow\downarrow\rangle)/\sqrt2,\qquad
 \Psi^\pm=(|\uparrow\downarrow\rangle\pm|\downarrow\uparrow\rangle)/\sqrt2.
$$
For a word $w$ of $M$ such letters let $S_w$ project onto the span of $|x;w\rangle$ for every ordered list $x$ of $N$ occupied positions. At each list the internal state is the indicated product of Bell states in **particle order**, irrespective of spatial gaps.

Use the following independently tunable local Hermitian generators, with all valid translates.

1. Site projectors onto each species and the ordinary spin-preserving vacancy hopping plus its adjoint on each bond.
2. The projector onto a neighboring $AB$ in a specified Bell state $b$, for each $b$.
3. The two Hermitian quadratures $V+V^\dagger$ and $i(V-V^\dagger)$ of each directed move
$$
        A0B\longrightarrow AB0,\qquad A0B\longrightarrow 0AB
$$
projected onto letter $b$ on input and carrying that Bell state to the occupied output sites. Each $V$ is the rank-one map between the corresponding normalized three-site vectors.

Every $S_w$ commutes with every generator. A neighboring $AB$ in particle order is always one of the designated pairs, and hopping preserves the ordered list of internal spins. The sector projectors are independent of all coefficients. In fact these sectors are minimal central blocks in the chosen order. Site projectors isolate any typed position list. By the connected vacancy moves and those projectors one has position matrix units acting as the identity on ordered spins. Transport a contact projector from packed positions to test any one letter, and multiply the tests to isolate a word. Thus the family algebra contains all position matrix units on each word and acts inside it as a full matrix algebra. Each block has dimension $\binom L N$ and there are $4^M$ blocks.

Take $M$ even and compare the two constant words $\Phi^+$ and $\Phi^-$. The ordinary number charges agree. Even if all common on-site unitary symmetries of the generators are included these words have the same characters. Indeed the site projectors require type blocks. Dividing out the vacancy phases, hopping forces identical spin matrices $U_A,U_B$ at each site. Invariance of the $\Phi^+$ ray requires $U_B$ proportional to $\overline{U_A}$. Preserving the other Bell rays thus requires conjugation by $U_A$ to preserve each Pauli axis up to sign. The matrices are Pauli matrices up to phases, by removing a Pauli with the same conjugation signs. The relative signs of Bell letters disappear in an even constant word. The Hamiltonian at special couplings may have more symmetries than this independently tunable family.

**Shallow inputs and a deep obstruction.** Occupying adjacent pairs and applying one layer of disjoint pair gates gives a state in either sector. But no basis of bounded-depth local circuit states can span either sector for $L-N$ growing linearly. Use the leftmost site and the rightmost $N-1$ sites. A vector from a circuit on product input with disjoint backward cones for these sets has a product reduced state across them. Locally test that the left site holds one particle and the right interval holds $N-1$. Success forces every intervening site to be empty by the exact charge. If the vector belongs to $S_w$, successful projection would therefore give a Bell pair between the left site and the first site of the right interval. Separate local filters on a product marginal cannot do that, so success has probability zero. Yet a sector vector with precisely those positions has probability one. All such shallow vectors lie in the kernel of that event, and cannot span. For fixed gate range the necessary depth for a spanning family is at least of order $L-N$. This rules out simultaneous finite-depth conversion of the specified sector decomposition to a product-basis partition, even though its particular inputs are simple.

## 6. A fixed three-site witness

Give the plain hops amplitude one. For each move in item 3 add $(z_b-1)V+(\overline{z_b}-1)V^\dagger$, with distinct unit phases, for example $i,-i,1,-1$ in the displayed Bell order. Set the diagonal couplings to zero. A hop creates or destroys at most one designated contact, and a creation is exactly one of the two directed moves. In sector $w$ the Hamiltonian is
$$
 H_w=D_w H_0 D_w^\dagger,\qquad
 D_w(x)=\prod_{j:x_{2j}=x_{2j-1}+1} z_{w_j}, \tag{4}
$$
where $H_0$ hops hard-core particles with amplitude one. Indeed the ratio of diagonal entries for a move is its required phase. On the open ordered coordinates $H_0$ is free spinless fermion hopping, since nearest vacant hops have positive fermion sign in increasing order.

Take $M=2\lfloor L/5\rfloor$, start at identical packed positions $1,\ldots,N$ and prepare the two constant words. Both initial energies are exactly zero. At every time position probabilities are independent of the word by (4). All one-site marginals agree. A one-site reduction is diagonal between vacancy and the two types by the charges, the occupied spin is maximally mixed, and the remaining sites fix the position list for any contribution to such a block.

Let $\overline n_j$ denote long-time mean occupation. For any position input with occupied set $X$,
$$
 \overline n_j=\sum_{k\in X}\sum_{m=1}^L |u_m(j)|^2 |u_m(k)|^2
 =\frac{N+(\mathbf1_{j\in X}+\mathbf1_{L+1-j\in X})/2}{L+1}. \tag{5}
$$
Here $u_m(j)=\sqrt{2/(L+1)}\sin(\pi mj/(L+1))$ have distinct one-particle energies $2\cos(\pi m/(L+1))$. The initial one-body matrix is the occupation projector. Dephase this matrix in the sine basis. The last identity follows by expanding the two sine squares, using $\sum_{m=1}^L\cos(2\pi ma/(L+1))=-1$ unless $a$ is divisible by $L+1$, when the sum is $L$. No assumption on many-body gaps enters.

On any three consecutive sites use the following single norm-one Hermitian probe. On types $ABA$ read $\Pi_{\Phi^+}-\Pi_{\Phi^-}$ on the first two spins, and on $BAB$ read it on the last two. Set the probe to zero otherwise. On every fully occupied triple this reads the corresponding word sign. The time-averaged signal difference is therefore twice the mean full-occupation probability. By the union bound and (5) it is at least
$$
 2\left(\frac{3N}{L+1}-2\right), \qquad
 \liminf_{L\to\infty}\text{gap}\ \ge\ 4/5. \tag{6}
$$
This holds for a fixed edge triple and uniformly over bulk placements. The two sectors differ in an internal phase and share both their ordered species and their classical spin-pair parities. The label gives local memory in an active sector. The example does not assume or assert ETH for the hopping dynamics.

There is also a coupling-independent version if the location may be chosen with size. Take $L=5m$ with $m$ even, $M=2m$. Choose words that differ from $\Phi^+$ to $\Phi^-$ on just the first $m$ pairs, and put exactly one vacancy inside each of those pairs initially. The remaining pairs are packed. Such states use bounded-depth circuits. Each local generator has the same expectation in the two states, and the ordinary symmetry characters agree. In this variant the common sequence of energy densities must itself converge, or one can work along a convergent subsequence. In the first $2m$ sites at any time there are at least $m$ particles, all of rank at most $2m$ and hence from the changed pairs. Partition this prefix into blocks of length eight and a shorter remainder. A block with at least three particles contains a designated pair, even across vacancies. On a block, read the sign of the first complete $AB$ pair in its occupied list, returning zero if none exists. With $k=\lfloor 2m/8\rfloor$, the number $R$ of full-length blocks containing at least three particles obeys
$$
 m\le 2k+6R+7.
$$
The sum of signed mean differences over the $k$ probes is at least twice $(m-2k-7)/6$ by applying this inequality separately in each word. Thus some block has limiting lower gap at least $2/3$ when chosen optimally at each size. This uses no dephasing formula or restriction on the independent couplings. It asserts a bound for a movable window only.

## 7. Invisibility and a limit on algorithms

Use (4) with $M=2$ and any nonzero overall hopping scale at each finite length. Arbitrary inputs in a word sector correspond to arbitrary four-fermion states after the diagonal transformation. For their one-body density matrix $C$, positivity and $\operatorname{Tr} C=N$ give
$$
 \overline n_j=\sum_m|u_m(j)|^2\langle u_m,C u_m\rangle
 \le \frac{2N}{L+1}.
$$
The diagonal gauge commutes with occupation. On a set of $k$ sites the time-averaged state is block diagonal in its particle count because total count is fixed. Its nonvacuum weight is at most $2kN/(L+1)$. Its trace-norm distance to the pure vacuum there is thus at most $4kN/(L+1)$. The gap for any norm-one probe between *any* two word preparations tends to zero. The same estimate works for $N=o(L)$. In contrast, at zero hopping and zero diagonal couplings the two packed four-particle preparations have a static two-site gap of two. The independently tunable family and its central projections remain fixed.

For any program take the scale at length $L$ to be $1/L$ if it halts within $L$ steps and zero otherwise. All local coefficients are finitely computable algebraic numbers, uniformly bounded and tending to zero. The configuration spaces and projections are fixed by the preceding model. Every preparation has limiting energy density zero. Distinguishability holds precisely for nonhalting programs. Thus no algorithm that always terminates on finite descriptions of general computable sequences can answer the test. This elementary obstruction uses size-dependent data and the order of limits. It does not show undecidability for a fixed rational translation-invariant bulk interaction. Even with one size-independent *computable real* scale given by an approximation algorithm one can take $2^{-t}$ for halting time $t$ and zero for nonhalting, with accuracy $2^{-n}$ obtained by running $n$ steps. This second statement uses a different input representation.

## 8. Comparison and limits

* [Moudgalya, Bernevig and Regnault](https://arxiv.org/abs/2109.00548) discuss the dynamics of quantum fragmentation. [Moudgalya and Motrunich](https://arxiv.org/abs/2309.15167) construct the common commutant using a local superoperator. [Their work on scars](https://arxiv.org/abs/2209.03377) and [Chen, Wang and Lian](https://arxiv.org/abs/2601.00294) further motivate specifying the algebra and decomposition. Here the interaction family fixes the sectors and a single dynamical generator fixes (1).
* [Han et al., Sec. IV](https://arxiv.org/abs/2604.06461) study local verification using entangled frozen states. See also [Zhou, Yang and Chen](https://arxiv.org/abs/2604.05218). [Rakovszky et al.](https://arxiv.org/abs/1910.06341) establish statistical localization of ordered-particle labels. The example tested here encodes Bell phases on ordered particles in exponentially large moving sectors, with a shallow input, a linear-depth spanning obstruction and a uniform bulk signal.
* The construction reuses the check of a sector projector against each permitted local action and the separation of degeneracy from dynamics in [PC-3769, issue 2167](https://github.com/OpenRSI-Foundation/physics-commons/issues/2167). Here a projected local time average has to work with attainable inputs. A spectral multiplicity or a large commutant by itself is insufficient.
* For other approaches to averages and decision problems see [Çakan, Cirac and Bañuls](https://arxiv.org/abs/2011.01257) and [Shiraishi and Matsumoto](https://arxiv.org/abs/2012.13889). The reduction here concerns the specific two-sector preparation test. It uses much more permissive input sequences than fixed-interaction thermalization problems.

The result is a criterion with finite algebraic tests and an explicit thermodynamic quantifier. It supplies no uniform finite cutoff for the limits, no efficiency claim and no universal classification of thermalizing Hamiltonians.

## 9. Main strengthening — the size of a reliable local detector

Consider the two constant words of Section 5, for $4\mid N$, $4\le N<L$. The following holds at the hopping point (4), including **plain hopping** with all phases one as in [Qian, issue 2968](https://github.com/OpenRSI-Foundation/physics-commons/issues/2968). We compare infinite-time means with arbitrary initial density matrices in the two blocks. Thus all stationary ensembles in the blocks are also covered. Use $h=L+1$ and write
$$
    \alpha = Nk/h
$$
for a consecutive window $W$ of $k$ sites.

**Theorem.** In every such window the following bounds hold.

* Any norm-one probe has absolute signal difference at most $\min(2,4\alpha)$.
* If $\alpha\ge9$, a single norm-one probe, specified by the window and independent of the inputs, has directed signal difference at least
$$
                  \frac{4\alpha}{2\alpha+81}. \tag{7}
$$
* Consequently, for any fixed $0<\gamma<2$, the smallest width $k_\gamma$ permitting a guaranteed gap $\gamma$ for all input pairs satisfies
$$
 \frac{\gamma h}{4N}\ \le\ k_\gamma\
 \le \min\left(L,\left\lceil\max\left(9,\frac{81\gamma}{4-2\gamma}\right)\frac hN\right\rceil\right).
 \tag{8}
$$
The result applies whether the window can be chosen or its location must be arbitrary. In the latter case use the same translated readout rule. Thus the optimal **order** is the inverse filling, not a claim of optimal constants. For example, $k=\lceil9h/N\rceil$ if it fits gives a gap at least $4/11$.

For sequences of these two sectors a common bounded window with nonvanishing signal exists **if and only if** $\liminf_L N/(L+1)>0$. For the forward implication apply the upper bound on a subsequence. For the reverse implication take a sufficiently large constant width at the left edge or any fixed placement and use the depth-one, energy-matched inputs of Section 6. When $N/L$ tends to zero, (8) specifies the cost of retaining a signal once growing detectors are allowed. Such detectors are outside the bounded-support definition. If $\alpha\to\infty$ the guaranteed gap tends to the largest possible value, two.

### 9.1. A count bound uniform over the entire many-body energy block

The diagonal phase in (4) preserves position statistics and commutes with all local counts. After conjugating it away we can work in the stationary time-averaged state of the open free fermions. Write $\langle\cdot\rangle$ for expectations in that state. No assumption that it is a mixture of Slater determinants will be made. Denote the number in the window by $X$, with mean $\mu$. We prove
$$
 |\mu-\alpha|\le\sqrt\alpha,\qquad \mu\le 2\alpha,\qquad
 \operatorname{Var}(X)\le 7\alpha+9. \tag{9}
$$
The transfer decomposition is related to [Benoist et al., Sections 4–5 and 7](https://arxiv.org/abs/2611.12701) including their Dirichlet extension. Theorem 7.1 there gives an order-$N$ bound in one dimension. Proposition 7.3 retains a volume fraction on periodic lattices, and reflection offers a related route here. We claim the readout result and give a direct calculation with explicit constants. We use the open sine basis, an explicit resonance bound and estimates in terms of **the expected scale in the window**, even when it is much smaller than the total particle number.

Let $a_m$ annihilate sine mode $m$, $e_m=2\cos(\pi m/h)$, $1\le m<h$. Let $P$ be the one-body projection onto $W$ in that basis, and $n_m=a_m^\dagger a_m$. Split
$$
 X=D+\sum_{\omega\ne0} B_\omega,\qquad
 D=\sum_m P_{mm}n_m,\qquad
 B_\omega=\sum_{e_m-e_n=\omega} P_{mn}a_m^\dagger a_n .
$$
The one-body energies are distinct. Thus $D$ is the entire zero-frequency part. Stationarity kills expectations of nonzero transfers and inner products between different transfers, even with degeneracies in the many-body spectrum. In particular $\mu=\langle D\rangle$ and
$$
 \langle (X-\alpha)^2\rangle=
 \langle(D-\alpha)^2\rangle+
 \sum_{\omega\ne0}\langle B_\omega^\dagger B_\omega\rangle.
$$

For the diagonal terms
$$
 P_{mm}=\frac{k}{h}-\frac1h\sum_{j\in W}\cos(2\pi mj/h).
$$
By discrete Parseval on the $h$ residues, summing the squared real parts over $m=1,\ldots,h-1$ gives
$\sum_m(P_{mm}-k/h)^2\le k/h$.
Indeed one may bound by the squared moduli and include frequency zero. On every occupation vector $D$ sums $N$ diagonal entries. Cauchy–Schwarz gives $\|D-\alpha I\|\le\sqrt\alpha$ on the whole $N$-particle space. Also $P_{mm}\le 2k/h$.

For any **nonzero** $\omega$, at most six ordered pairs occur in $B_\omega$. To see this take the adjacency matrix of the square discrete torus of side $2h$. Each pair $(m,n)$ gives the torus eigenvalue
$$
 2\cos(2\pi m/(2h))+2\cos(2\pi(h-n)/(2h))=\omega .
$$
Both coordinates lie strictly between $0$ and $h$. Independent sign changes give four distinct torus frequencies, disjoint for distinct ordered pairs. [Xie, Zhao and Zhao, Theorem A and Proposition 2.6](https://arxiv.org/abs/2411.18874) bound this **adjacency** multiplicity by 24. This argument would fail at zero, which was separated first.

By the squared norm inequality for a sum of at most six vectors, the fermion relations and $P^2=P$,
$$
\begin{aligned}
 \sum_{\omega\ne0}\langle B_\omega^\dagger B_\omega\rangle
 &\le 6\sum_{m\ne n}|P_{mn}|^2\langle n_n(1-n_m)\rangle\\
 &\le 6\sum_n P_{nn}\langle n_n\rangle=6\mu .
\end{aligned}
$$
For a mixed state apply the norm inequality to each pure component, or in the state inner product. This controls interference within each transfer. Consequently
$$
 \operatorname{Var}(X)\le\alpha+6\mu-(\mu-\alpha)^2
       =7\alpha+9-(\mu-\alpha-3)^2.
$$
This proves (9). In fact it holds for any subset of $k$ sites. Contiguity is used to find an ordered pair.

### 9.2. From fluctuations to a local sign

On the window resolve the *types*, including vacancies. In each type pattern containing a complete ordered $AB$ pair, use the first such pair in the list after ignoring vacancies. On its two spins take $\Pi_{\Phi^+}-\Pi_{\Phi^-}$ and act as the identity on other spins. On patterns with no such pair use zero. This direct sum is one fixed Hermitian contraction. A consecutive window sees a consecutive substring of the alternating species word. Three or more particles necessarily include a designated pair. Thus the signal in the positive word is at least $\Pr_+(X\ge3)$ and the negative of the signal in the negative word is at least $\Pr_-(X\ge3)$. This argument is block diagonal in the position patterns and holds for arbitrary coherences.

For $\alpha\ge9$, (9) gives $\mu-2\ge\alpha-\sqrt\alpha-2\ge4\alpha/9$ and $\operatorname{Var}(X)\le8\alpha$. Write $p=\Pr(X\ge3)$. If $p<1$, conditioning on the two events gives $\operatorname{Var}(X)\ge(1-p)(\mu-2)^2/p$, since the lower conditional mean is at most two and $p>0$. Thus in either state
$$
      p\ge\frac{(\mu-2)^2}{\operatorname{Var}(X)+(\mu-2)^2}
        \ge\frac{2\alpha}{2\alpha+81}.
$$
This proves (7). If the width in (8) exceeds $L$, use the whole chain, which contains a complete pair with certainty.

Conversely the reduced state on $W$ is a direct sum of a scalar vacuum weight and a positive nonvacuum block. Write $p_+,p_-$ for the respective nonvacuum probabilities, each at most $2\alpha$ by (9). The trace norm of the difference is at most
$$
 |p_+-p_-|+p_++p_-=2\max(p_+,p_-)\le4\alpha.
$$
This sharpens the elementary triangle estimate of Section 7. It holds for arbitrary choices of probe and input pair. Inverting both estimates proves (8). The proof gives the same lower guarantee for any window in the chain, not just a window whose position can be adapted to the preparation.

### 9.3. Attribution and scope

[Qingyun Qian's submission 2968](https://github.com/OpenRSI-Foundation/physics-commons/issues/2968) and its [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/b74e614f5692c32e69af9815d5a473f518a06372/problems/PC-003063-local-sector-memory/proof.md) already give the commutator/preparation criterion, a mobile Bell-sector construction, the separated-end basis obstruction, a two-site boundary lower bound $1-4H_0/(L+1)$ for $H_0$ vacancies, and a dilute invisibility example. We assign no priority to those parts. Sections 1–7 are included to define the test and model, including a contact-phase variant, the distinct-energy calculation and an algorithmic qualification.

The new claim against that baseline is a **two-sided width law** at every filling, with a readout uniform over both position and arbitrary states in the two specified blocks. The previously posted high-density lower bound remains useful for short windows. Equation (8) gives the order for a prescribed gap and also covers sequences with $N\to\infty$ but $N/L\to0$. We make no universal density claim for unrelated fragmented models or arbitrary couplings.
