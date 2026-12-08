# Exponential passive storage and short equilibrium conditional information

**PC-1406 · Denis Titov (DTitovAI)**

## 1. What is being separated

The [catalogue question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1406) compares a lifetime **after encoding** with the range of a topological correlation diagnostic **in the Gibbs state**. We give an example separating them. The distinction between the initial state and the equilibrium state is essential.

**Theorem.** There is a family of finite-range commuting Hamiltonians on six-dimensional periodic lattices of side $L$, with uniformly bounded local dimension and a fixed finite list of local interactions, at inverse temperature one, with the following properties for all sufficiently large $L$.

1. The ground space encodes six qubits. Under the specified primitive local thermal dynamics each data qubit and each auxiliary spin has single-site thermal moves, with allowed flip rates bounded above and below by strictly positive constants independent of $L$. There is an encoding and a single final decoder for which the probability of a logical fault by time $\exp(cL)$ is at most $\exp(-cL)$ for some $c>0$. In particular the decoded channel preserves entanglement with a reference. No interventions occur during storage.
2. In the **full** Gibbs state, for arbitrary disjoint regions $A,B,C$ with $r=\operatorname{dist}(A,C)$,
$$
I(A:C\mid B)\ \le\ K_0 (1+|A|+|C|)^2 e^{-c_0 r}. \tag{1}
$$
The constants are independent of $L$ and $B$. Distance is lattice distance and sizes count local registers. Thus the equilibrium conditional-information diagnostic on scaled annular partitions, including a buffer that consists of two separated pieces, has bounded range. The result also covers ordinary mutual information by taking $B$ empty. For scaled regions of diameter $O(r)$ the prefactor is polynomial in $r$, absorbed by a change of decay rate. The same decay holds for linear combinations of a bounded number of such separated tests.

We use $I(A:C\mid B)=S(AB)+S(BC)-S(B)-S(ABC)$. We allow a fourth, discarded, region of arbitrary shape. This matters for annular tests where there is a path around the buffer through discarded sites.

The memory is initialized in a long-lived ordered sector selected by the encoder. The equilibrium weight of that sector is very small. This answers the stated existence question for passive storage after encoding and the indicated equilibrium diagnostic. We do **not** prove storage starting from typical thermal equilibrium, storage from an exact undressed ground vector, a temperature interval of stability against arbitrary Hamiltonian perturbations, or a three-dimensional implementation.

## 2. A switch for each check

Use a periodic four-dimensional cubical toric code of side $L$ with a data qubit on each square. For each edge take the $X$ check on its six incident squares. For each cube take the $Z$ check on its six boundary squares. Denote these checks by $S_a$. They commute since incidences of a boundary with a coboundary have even parity. There are $6L^4$ data qubits and $8L^4$ checks. We use binary chains throughout. The logical $Z$ surfaces are closed two-chains modulo boundaries of cubes. This is $H_2(\mathbb T^4;\mathbb F_2)$ of rank six, with the dual description for $X$.

Give each check an independent square Ising torus of side $L$, with spins $\sigma_v=\pm1$ diagonal in the computational basis. The extra two lattice coordinates parameterize the sheets. Place the data at extra coordinates $(0,0)$ and anchor each sheet to the base cell of its check. There are only eight types of sheet per base cell. Use a distinguished row of each sheet, say the row with second coordinate $\lfloor L/2\rfloor$. At every site of that row include four further bits $z_j$. Data, sheet spins and bits can all be taken as individual qubits. Inactive space needs no degrees of freedom.

Define $Q=2^{32}$, $t=1-2^{-12}$ and bit probabilities
$r_+(0)=3/4,\ r_+(1)=1/4,\ r_-(0)=r_-(1)=1/2$.
For a sheet with all its bits $y=(\sigma,z)$ set

$$
w(y)=\prod_{\langle v,w\rangle} Q^{\sigma_v\sigma_w}
       \prod_{v\ {\rm on\ row}}\left(2^{-\sigma_v}\prod_{j=1}^4 r_{\sigma_v}(z_{vj})\right),
\qquad g(y)={\bf1}_{\sigma_{(0,0)}=+}.
$$

The same letter $w$ in a neighbor pair denotes a site. Define the Hamiltonian by the product of its commuting Boltzmann factors,
$$
e^{-H}=\prod_a w(y_a)\,[I+t\,g(y_a) S_a]. \tag{2}
$$
That is, take minus the natural log of each positive local factor and sum. The check factor has spectrum in $[1-t,1+t]$. The toric base and sheets have periodic boundary conditions, with checks and spins of different types at a cell distinguished by local indices. All interaction norms and the number of affected terms per move are bounded independently of size. All couplings in (2) are fixed.

At zero temperature the largest weight of a row cell for plus relative to minus is $(3/2)^4/4=81/64>1$. Every bond is optimized by alignment. The check factor has maximum $1+t$ with a plus center and satisfied check. These simultaneous maxima force every sheet to be all plus, its row bits zero, and the data to be in the code. The model even has a size-independent spectral gap by simultaneous attainment of all local maxima and the finite list of local weights.

At inverse temperature one, summing the bits instead gives the *opposite* preference, a factor four per row site in favor of minus. A long-lived plus sheet activates its check, whereas an equilibrium sheet usually deactivates it. The check dependence in (2) is bounded and occurs only at one point of each sheet.

## 3. Sheet estimates

Let $\mu$ be the normalized law proportional to $w$ before coupling to the data. Write $u=Q^{-2}=2^{-64}$, $\rho=16u=2^{-60}$ and $s=\lfloor L/16\rfloor$. All constants below are independent of $L$.

The spin disagreements are dual edges forming an even graph. Group edges by connected components, joining also at a degree-four vertex. Call a sheet regular if every component has fewer than $s$ edges. Each such component $\gamma$ of length $\ell$ lifts to a small box in the plane, since every cycle is shorter than a winding cycle. The even graph bounds a binary set of faces in that box. Equivalently it is the domain wall of a spin flip on a set $F_\gamma$ of original sites. Use the bounded filling in the plane and project back. Its box has at most $\ell+3\le2\ell$ sites along either axis, hence meets at most $2\ell$ sites of the distinguished row. Coordinates on boxes are understood periodically. The components can be nested. Multiplying the spin flips for all of them into the configuration leaves a constant background sign. Let $\mathcal P$ and $\mathcal M$ be the two regular sectors with background plus and minus.

We give uniform estimates rather than assume phase coexistence.

**Large components.** First remove the row weight after summing the bits. The law of the wall set is proportional to $u^{|D|}$ on even dual subgraphs of zero total homology, since each allowable set has two spin preimages. On all even subgraphs without the homology condition, deleting a specified connected component is injective and costs exactly $u^\ell$ in relative weight. There are at most $L^2 4^\ell$ such components of length $\ell$, by enumerating closed Euler walks. Nonzero total homology requires a component of length at least $L$. Thus the zero-homology event has probability at least $1-L^2(4u)^L/(1-4u)$, eventually above $1/2$. Reintroducing the row field changes event probabilities by at most $4^L$. It follows that

$$
\mu(\text{irregular})\le 2\,4^L L^2 (4u)^s/(1-4u)=O(e^{-cL}). \tag{3}
$$

**Deletion in a given sector.** For any specified collection of distinct small components, conditional on either sector, their joint occurrence probability is at most $\rho^{\sum\ell}$. Delete them by flipping their bounded fillings modulo two. This keeps the other walls and the background unchanged and is injective for the specified collection. Each removed wall edge contributes $u$ in the old to new weight ratio and the row costs at most $4^{2\ell}$ per component. Only the spin law after summing row bits is used here.

In particular at any fixed site the chance to differ from the background in either sector is at most
$$
p_*=\sum_{\ell\ge4}(4\ell+9)^2 4^\ell \rho^\ell < 2^{-200}. \tag{4}
$$
To count, start an Euler walk within distance $\ell+3$ in each coordinate of the site if its filling contains that site. The sum counts more than necessary.

**The background at equilibrium.** Let $W$ sum the lengths of the small components whose boxes meet the row. The number of possible length-$\ell$ components in this sum is at most $L(4\ell+9)4^\ell$. Expanding $\prod_\gamma(1+(2^{|\gamma|}-1){\bf1}_{\gamma\ {\rm present}})$ and using deletion gives, in either sector,

$$
\mathbb E\,2^W
\le \exp\left(L\sum_{\ell\ge4}(4\ell+9)(8\rho)^\ell\right)
\le \exp(L/1000).
$$

At most $2W$ row spins disagree with the background. With conditional probability $1-O(e^{-cL})$, $W<L/8$. On this typical part of $\mathcal P$, flipping all spins after summing the bits maps injectively into $\mathcal M$ and multiplies the weight by at least $2^L$. Hence $\mu(\mathcal P)\le 2^{1-L}$ for large $L$. With (3) and (4),

$$
\mu(\mathcal M^c)\le C e^{-cL},\quad
p=\mu(g=1)\le p_*+C e^{-cL},\quad
p_+=\mu(g=1\mid\mathcal P)\ge 1-p_* . \tag{5}
$$

**Exits.** Conditional on $\mathcal P$, the probability that *some* single spin flip could exit $\mathcal P$ is $O(e^{-cL})$. In fact if all components are shorter than $s/16$, a flip toggles four edges. All touched old components meet one of the four vertices of this square, so there are at most four. The changed components have total length at most $4+4s/16<s$ for large $L$. Their old and new bounded fillings together with the flipped spin are confined to a proper box of diameter less than $L/2$ about that flip. Away from this box the background reconstruction is unchanged. Thus the flip stays in the same sector. The claimed probability follows from $L^2\sum_{\ell\ge s/16}(4\rho)^\ell$ by deletion. Multiplying the conditioned sheet law by a check factor and renormalizing changes this bound by at most $(1+t)/(1-t)$.
## 4. Passive storage

### Local noise and encoding

Use continuous time with single-site Pauli proposals, $X,Z$ separately at each qubit (including the auxiliary ones), each with clock rate one. For a Pauli $P$, let $\Pi_{P,\Delta}$ be the spectral projector of $PHP-H$ at $\Delta$. This is local because only factors meeting the site change, and it commutes with $H$. Use Lindblad jumps

$$
J_{P,\Delta}=\sqrt{\min(1,e^{-\Delta})}\,P\Pi_{P,\Delta}
$$

and Hamiltonian part $-i[H,\cdot]$. The adjoint move has the opposite frequency and the forward to reverse rate ratio is $e^{-\Delta}$. These are local thermal jumps with the Gibbs state stationary by detailed balance. All attainable moves have a uniform positive lower rate since $|\Delta|$ is bounded independently of $L$. The local Pauli operators are linear combinations of the jumps. In particular the dynamics is primitive: for any fixed Heisenberg observable $O$, the dissipation identity for $O^\dagger O$ in the faithful stationary state gives $\sum_J\langle[J,O]^\dagger[J,O]\rangle=0$. This holds also for a purely imaginary Heisenberg eigenvalue because the eigenvalue terms cancel. Thus such an observable commutes with all single-site Paulis and is scalar.

In a sector with fixed check signs and classical sheet registers all jump rates and no-jump factors are scalars on the logical space. A jump acts by a Pauli and takes the sector to a definite next sector. The resulting classical process on syndrome and sheets is exactly the local Metropolis process, independent of the encoded state. The random Pauli description holds for a qubit entangled with an external reference too.

For preparation use the joint Gibbs distribution of syndrome and auxiliary registers restricted to $\mathcal P$ on **each** sheet. This is a choice of initial distribution. It does not require waiting for a sample from unrestricted equilibrium to land in this sector. One can first sample the syndrome from the law below, then sample sheets independently from $\mu(\cdot\mid\mathcal P)$ reweighted by their own check factors. Finite enumeration suffices for this prescription. No preparation complexity guarantee is needed or asserted.

For the chosen syndrome $D$ put an arbitrary logical state into the standard code space and apply the inverse of the fixed Pauli correction $R(D)$ described below. On bad syndromes use any fixed Pauli representative. The correction map depends only on the current syndrome, so a final measurement, correction and ordinary code readout need no copy of the initial random choices. Five logical qubits may be fixed and one used. The encoding is a channel on all inputs.

**How atypical is the initialization?** Let $\mathcal A$ require $\mathcal P$ on every sheet and let $\pi$ be the unrestricted Gibbs law on syndrome and sheets. Reversing every spin on a minus sheet after summing out row bits sends $\mathcal M$ onto $\mathcal P$, at a cost of at most $4^L$ in probability ratio. Hence $\mu(\mathcal P)\ge 4^{-L}\mu(\mathcal M)$. Conditional on any allowed syndrome, the sheets in $\pi$ are independent and their densities relative to $\mu$ lie between $1/D_*$ and $D_*=(1+t)/(1-t)$. Thus, for large $L$,
$$
\left(\frac{4^{-L}}{2D_*}\right)^{8L^4}
\le \pi(\mathcal A)
\le \left(D_*\,2^{1-L}\right)^{8L^4}.
$$
For a maximally mixed input on all six logical qubits the initialization is exactly the Gibbs state conditioned on $\mathcal A$, since Pauli correction maps the maximally mixed code to the maximally mixed syndrome subspace. Its relative entropy to equilibrium is $-\log\pi(\mathcal A)=\Theta(L^5)$, subextensive compared to the $\Theta(L^6)$ system size. Fixing logical qubits adds at most $6\log 2$. The entropy cost per site therefore vanishes even though a typical equilibrium sample would almost never initialize this memory.

### Syndrome law and decoder

Every allowed syndrome has the same logical degeneracy. Integrating the restricted sheets therefore gives weights proportional to
$\prod_a(1+t p_+ S_a)$ on check eigenvalues. The violated $X$ checks form a set of edges that is a boundary of a binary two-chain. The violated $Z$ checks form such a boundary on the dual lattice. Indeed a single $Z$ on a square toggles its boundary edges and a single $X$ does so on the dual lattice. Conversely the check relations impose precisely these image constraints by binary linear algebra, since the image of a matrix is the orthogonal complement of the kernel of its transpose. The two sectors are independent, each an even subgraph of zero homology in four dimensions with weight $q^{|D|}$, where

$$
q=\frac{1-tp_+}{1+tp_+}<2^{-10}.
$$

Call the syndrome good if every connected defect component in both sectors has length below $h=\lfloor L/100\rfloor$. Just as in (3), first sum over all even subgraphs, delete a component and enumerate Euler walks, now with eight choices per step. A nontrivial homology class requires length at least $L$. Conditioning on zero homology costs a factor at most two for large $L$. Thus the probability of a bad syndrome in the prepared distribution is at most

$$
4 L^4 (8q)^h/(1-8q). \tag{6}
$$

A small component lifts into a contractible cubical box spanned by its coordinates, where every cycle bounds a two-chain. Choose such a filling deterministically for each component separately, using a fixed tie-breaking order. Use these fillings as $Z$ corrections and the dual fillings as $X$ corrections. This defines $R(D)$ on good syndromes.

For a single data flip between two good syndromes, untouched components have identical corrections. In the affected sector the old and new touched components all meet vertices of the toggled square. Each has length below $h$. Their chosen fillings and this square lie in a common box of side at most $2h+6<L$ in a consistent lift around the square. The sum modulo two of the changed fillings and the square is a closed two-chain there, hence is a boundary of cubes. Its Pauli is a stabilizer, with the dual statement for $X$. Thus $R(D')P R(D)^\dagger$ acts as a scalar on the code for every good-to-good step. Auxiliary moves leave the correction unchanged. A path staying good preserves the entire logical state after final recovery.

### Exponentially long time

For the proof only, reflect the classical process at attempted exits from the all-$\mathcal P$ set. Detailed balance makes the prepared syndrome and sheet distribution stationary for this reflected chain. Couple it with the actual, unmodified chain up to the first attempted exit. The probability of a discrepancy by time $T$ is at most $T$ times the stationary mean exit rate. The sheet exit bound in Section 3 holds conditional on all check signs. Summing over $8L^4$ sheets and all their spin clocks costs only a polynomial in $L$.

For clarity, uniformize with the total proposal rate $R_{\rm tot}=O(L^6)$, adding self-loops for rejected moves. The reflected discrete chain is stationary at every step, independently of the Poisson clock. The probability to see a bad syndrome at any step up to $T$, including time zero, is at most $(1+R_{\rm tot}T)$ times (6). Together these bounds give

$$
\Pr(\text{exit or bad syndrome by }T)\le (1+T)\operatorname{poly}(L)e^{-c_1 L}
$$

for some $c_1>0$. Choosing $T=e^{cL}$ with $0<c<c_1/3$ proves the lifetime claim, absorbing the polynomial for large $L$. The decoded channel differs from the identity in half diamond norm by at most this failure probability. If a single deterministic initial syndrome and register configuration is desired, averaging over the preparation gives at least one choice with the same bound, simultaneously for every logical input because the bad event is input independent.

Only the mathematical comparison chain reflects at the boundary. Physical storage has no reflection, record of the jump path, feedback or active correction.

## 5. Equilibrium information reduces exactly to two classical calculations

We now use **unrestricted** equilibrium in (2). Form two classical models $P_X,P_Z$. In each one give every square a binary sign $x_f$ with uniform base weight. Include only that type's sheets. The normalized law is proportional to

$$
2^{-6L^4}\prod_{a\ {\rm of\ that\ type}}
\mu(y_a)\left(1+t\,g(y_a)\prod_{f\in a}x_f\right), \tag{7}
$$

where $f\in a$ specifies the support of the check. These are two separate models, with separate copies of the square signs.

For any region $U$, let $R$ be its data squares and $W_X,W_Z$ the observed parts of its two sets of sheets. A classical entropy in (7) is taken on $R$ and the corresponding $W$. In nats,

$$
S(\rho_U)=H_{P_X}(x_R,Y_{W_X})+H_{P_Z}(x_R,Y_{W_Z})-|R|\log 2 . \tag{8}
$$

Here is a verification that also treats cuts through sheets. Expand the two products of check factors into $X$-only and $Z$-only Pauli strings. Under the normalized trace on discarded data, a product survives precisely if both strings separately vanish there, since a nonidentity $X$, $Z$ or $XZ$ has zero trace. Sum the discarded sheet variables independently in the two families. In each block of the remaining classical labels the two resulting data operators commute, since the surviving strings have their entire support inside $R$ and commuted before restriction. Each separate operator is diagonal in its corresponding product basis with the classical marginal weights. The same trace rule on the whole system factorizes the normalization.

More explicitly the block is $2^{-|R|}D_X D_Z$, where $D_X$ and $D_Z$ are diagonal in those bases with entries $2^{|R|}$ times their respective normalized classical marginal probabilities for the block and square signs. The normalized trace of any $X$-diagonal times any $Z$-diagonal operator is the product of their normalized traces, by mutual unbiasedness of the bases. Apply this to $\log(D_XD_Z)=\log D_X+\log D_Z$ in the entropy. All weights are positive. Summing the labels proves (8). In particular the quantum conditional mutual information is exactly the sum of the two classical conditional mutual informations, with the volume term cancelling. No hidden sheet or sign is given to the observer.
## 6. Conditional replica bound, including arbitrary cuts

Work with either model (7). Given the square signs, the sheets are independent. The density of each relative to $\mu$ is bounded by $(1+t)/(1-tp)\le3$ for large $L$. Thus for any specified list of $k$ distinct checks, the probability that every center in the list is plus is at most $(3p)^k$. The probability that a specified sheet is outside $\mathcal M$ is at most $3\mu(\mathcal M^c)$.

Draw the observed variables in $B$ from the model, then draw two independent full configurations conditioned on this same observation. Each replica separately has the original law after averaging over $B$. Form a graph of the **variables on which the two draws differ**. Join differing endpoints of every Ising bond and every row bit to spin bond. In a check factor join all its differing variables to each other if at least one replica's center is plus. If both centers are minus, that factor is constant in the data and needs no edges.

Swap between replicas every disagreement component touching $C$. This is an involution preserving their conditional joint law. Each nonconstant interacting factor has all its differing arguments swapped together or none. The graph itself is unchanged, since the differing variables and the unordered pair of center values are unchanged. After swapping, replica one's $C$ equals the old replica two's $C$. Its $A$ is unchanged unless a disagreement component joins $A$ to $C$. By coupling,

$$
\mathbb E_B\left\|P_{AC\mid B}-P_{A\mid B}P_{C\mid B}\right\|_{\rm TV}
\le \Pr(A\leftrightarrow C). \tag{9}
$$

The right-hand side is averaged over $B$. We do not assume small disagreement probabilities uniformly over imposed configurations of $B$.

### Long connections on a sheet

First fix a starting spin in a given sheet. Outside an event of probability $O(e^{-cL})$, both copies of this sheet are in $\mathcal M$ by (5). A disagreeing spin is plus in one of the replicas, hence lies in a bounded filling of at least one of that replica's components. A disagreement path on the sheet reaching lattice distance $d$ therefore yields a chain of touching or nearest-neighbor boxes of **distinct replica-labeled components** from the starting site to that distance. Repetitions may be deleted in the graph of boxes. If their total length is $j$, then $d\le5j$ because each box has side at most twice its component length.

For a specified such chain, use Cauchy-Schwarz on the two replica events, with no independence assumption after averaging over $B$. The probability is at most $3\rho^{j/2}$ by the one-sheet density bound and the joint deletion estimate in each minus sector. For completeness the number of candidate chains of total length $j$ from the specified point is at most $2^{16j}$. Indeed for lengths $\ell_i\ge4$, with $\ell_0=0$, a starting dual vertex for component $i$ can be chosen in at most $[8(\ell_i+\ell_{i-1}+2)]^2$ ways given the preceding box or starting site. This overcounts the enlargement needed for neighboring boxes. The product is bounded by $\prod_i 64(\ell_i+1)^4$ using $\ell_i+\ell_{i-1}+2\le(\ell_i+1)(\ell_{i-1}+1)$ when $i>1$, and allowing the first box to meet the specified site directly. For the first box the sharper bound $(4\ell_1+9)^2\le 64(\ell_1+1)^2$ suffices. Multiply by $4^j$ for Euler walks, at most $2^j$ for replica labels and at most $2^j$ for compositions. The stated coarse bound follows, for example from $64(\ell+1)^4\le 2^{6\ell}$ for $\ell\ge4$. Thus the path probability is bounded by

$$
O(e^{-cL})+3\sum_{j\ge d/5}2^{16j}\rho^{j/2}=O(e^{-c'd})
$$

for possible sheet distances $d\le L$. A row bit is a leaf and adds at most one step at an endpoint.

### Connections using data

A sequence of check factors connecting distant data sites must use a path of distinct checks adjacent by sharing a data square. Each check contains six squares, each square belongs to four checks of the chosen type, and the check adjacency degree is at most 18. Every check used must be active in at least one replica. For $k$ prescribed distinct checks, sum over the choice of one activating replica per check. Cauchy-Schwarz and the marginal estimate following (8) bound the probability by
$$
2^k(3p)^{k/2}.
$$
There are at most $4\cdot 18^{k-1}$ such paths of $k$ checks starting at a specified data square, and a specified sheet center starts with its own check. By (4)–(5), $36\sqrt{3p}<1/2$ for sufficiently large $L$. This gives exponential decay in the required number of checks.

Every sheet has just one attachment to this base graph. For a simple path between sites at distance at least $r$, either a sheet segment from one of the endpoints has displacement at least $r/4$ (including a sheet-only path), or the base part must span at least $r/2$ up to fixed endpoint offsets. Each check spans bounded lattice distance, hence the latter requires a constant times $r$ distinct adjacent checks for large $r$. One may shorten the walk in the graph of active checks before counting. Union bound over endpoints gives

$$
\Pr(A\leftrightarrow C)\le K_1(|A|+|C|)e^{-c_2r}.
$$

The rare irregular-sheet terms have the same form since the full lattice diameter is $O(L)$ and only endpoint sheets need these terms.

Finally for two distributions on a finite alphabet of size $D$ and total variation distance $v$, their entropy difference in magnitude is at most $v\log D+h_2(v)$ by maximal coupling and conditioning on disagreement. Here $h_2$ is binary entropy in nats. Apply this at fixed $B$ to the distributions in (9). The product has the same marginals, so the entropy difference is conditional mutual information averaged over the conditioning variable. Since $\log D\le (|A|+|C|)\log 2$ per classical model and $h_2(v)\le 2\sqrt v$, Jensen's inequality and (8) prove (1) with a possibly smaller decay rate.

## 7. Relation to prior work and limitations

[Brown et al., Sec. VI](https://arxiv.org/abs/1411.6643) ask whether the correlation range must diverge even in the weaker form of thermal topological order. [Hong, Guo and Lucas](https://arxiv.org/abs/2403.10599) establish a separation involving the absence of a thermodynamic transition for LDPC families. Absence of a free-energy singularity alone does not establish (1). Here the lattice has fixed finite dimension and the bound concerns all tripartitions of the unrestricted equilibrium state. Conditional information as a thermal diagnostic is related to [Sang and Hsieh](https://arxiv.org/abs/2404.07251). We make no claim of invariance of this diagnostic under arbitrary channels, an issue studied by [Newsom and Levin](https://arxiv.org/abs/2610.12929).

The low-temperature code and good-path argument use the established four-dimensional toric memory mechanism of [Alicki et al.](https://arxiv.org/abs/0811.0033) and related thermal-memory work by [Chesi et al.](https://arxiv.org/abs/0908.4264). The conditional replica estimate uses the idea of [disagreement percolation](https://ir.cwi.nl/pub/1472). The proposed construction combines a metastable sector, separate sheets for individual checks and an entropy reduction to control even partially observed auxiliary registers.

Equilibrium-based protection results such as [Ma, Khemani and Sang](https://arxiv.org/abs/2509.15204) and [Liu, Ma and Fang](https://arxiv.org/abs/2611.36879) concern different hypotheses. Our initial memory is far from typical equilibrium. In particular this example does not settle a version of PC-1406 requiring an encoder that leaves the Gibbs state invariant on maximally mixed logical input. The fixed geometry, local rates, explicit initialization and choice of diagnostic are parts of the claim.

The [rational and combinatorial tests](verify.py) check the counting estimates, code ranks, local rates and component swap. A [dense independent calculation](entropy.py) tests the entropy reduction with a redundant set of checks on all 4,096 subsystems of a small model. These finite tests cannot replace the large-size argument.
