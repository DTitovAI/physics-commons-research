# PC-1404. Thermal storage behind a symmetry-constrained magnetic slab

## 1. Answer and quantifiers

Consider the local spin and reservoir model below. Write $L$ for the side of a planar periodic code and $W$ for the depth of each of its two auxiliary magnets. Impose an exact symmetry of the coupling. Start in constrained thermal equilibrium with a logical overwrite, allow no intervention during storage and give the receiver only the code. Use the finite-volume weak-coupling limit followed by $L\to\infty$. Let $\tau$ be the first time the best entanglement fidelity for the two-qubit register falls to $3/4$ or less.

For fixed positive local energies and sufficiently large fixed inverse temperature $\beta$, in the regime

$$
\log L=o(W),\qquad W\le L/100,
$$

there is an absolute constant $C$ and size-independent positive constants $c_1,c_2$ (allowed to depend on the fixed physical parameters) such that

$$
\frac{c_1\exp[2(\beta J-\log C)W]}{L^6(W+1)}
\ \le\ \tau\ \le\
c_2(W+2)\exp(2\beta JW).
$$

The upper bound holds for every $W\ge1,L\ge4$ and finite positive inverse temperature. Thus keeping depth fixed puts a ceiling on recoverable time even as the area grows without bound. At low temperature the lower bound also works if $W=\lceil A\log L\rceil$ for $A>3/(\beta J-\log C)$ and large enough $L$. This is a sufficient thickness without a claim of necessity.

In particular one may take $W=\lfloor L/100\rfloor$. Both the lower and upper limiting slopes of $\log\tau/(\beta W)$ as $L\to\infty$ tend to $2J$ as $\beta\to\infty$. All logarithms here are natural. The bounds are uniform over the attempt factors below. We give a propagation test for generic local parameters, separately from the bounds.

The protected sector, extra volume of order $L^2W$, bath selection rule and preparation are part of the specification. We make no claim for generic symmetry breaking, a strictly two-dimensional medium, an initially empty slab, or the full finite-coupling dynamics before the weak-coupling limit.

## 2. Degrees of freedom, energy and dynamics

Take the ordinary square toric code on the edges of the $L$ by $L$ torus. For the primal graph, $a_v$ is the indicator of the negative star eigenvalue and the string Pauli is $Z$. For the dual graph, use negative plaquette eigenvalues and $X$ on the crossed primal edge. Work over the binary field for chains and write addition as $\oplus$. There are two independent slab graphs, one per species, each a copy of its surface lattice times the path with levels $0,\ldots,W$. Level 0 is the top. Place a magnetic spin on every slab edge with classical bit $b_e=(1-Z_e^{\rm mag})/2$. Write $m_v$ for the vertical bit just under surface vertex $v$. The commuting Hamiltonian is the sum over species of

$$
E(a,b)=J |b|+\Delta |a|+g\sum_v a_v m_v
       + K\sum_{\langle v,w\rangle}(m_v\lor m_w).
$$

Here sums involving $v,w$ are on the surface, a bond is counted once, and $J,\Delta,g,K>0$. The last term is a ferromagnetic Ising interaction with a field, since $m\lor n=m+n-mn$. The code itself has no direct long-range interaction.

Use the invariant sector

$$
(\partial b)_{\rm top}=a,\qquad
(\partial b)_{0<z<W}=0 .
$$

The bottom is free. Total top parity per species is even by the code identities. All constraints are local except this automatic global identity. The following involutions are the independent local system coupling operators.

* On every top edge in either direction apply its string Pauli and flip its magnetic edge.
* On every elementary square of the slab flip the four magnetic edges of its boundary. This includes vertical faces and both boundary planes.
* On every horizontal bottom edge flip its magnetic spin alone.

Each preserves the sector. In particular the reservoir can act on the magnet alone, and every physical edge has both Pauli error types with nonzero rate. The selection rule forbids a bare surface Pauli. Horizontal magnet edges on the top are distinct from the code spins.

For specificity each flip $F$ couples weakly to an independent thermal reservoir with attempt factor $1\le c_F\le2$. Choose the bath spectrum for energy released $\omega$ to have value $c_F/(1+e^{-\beta\omega})$ at all local frequencies, including the zero-frequency limit, and multiply by an even smooth cutoff equal to one there. This is a positive KMS spectrum. For a boson realization take the positive-frequency spectral weight proportional to $c_F\tanh(\beta\omega/2)$ with the cutoff, before the Bose occupation factor. Locality gives a bounded frequency range independent of size. The temperature is fixed when specifying each bath. Equivalently the same rates can be taken as the definition of the thermal Markov limit.

Indeed $FHF-H$ is diagonal in the syndrome and magnet variables. Grouping equal Bohr frequencies in the secular weak-coupling generator gives jumps

$$
\sqrt{c_F w(D)}\,F\,{\bf1}_{FHF-H=D},\qquad
w(D)=(1+e^{\beta D})^{-1}.
$$

Each rate multiplies the jump term minus the usual half anticommutator with its initial projector. The free and Lamb-shift Hamiltonians are scalar within each syndrome and magnet block. On initially block-diagonal data this gives the exact lifted process in that limit. From $b$ apply the appropriate mask $q_F$ with rate $c_Fw(E(b\oplus q_F)-E(b))$, where $a$ is read from the boundary and the energy includes both species. Multiply the code state by the surface Pauli on the two sides for an assisted flip. Noncommuting Pauli products differ by irrelevant phases. This derivation works with a reference. Tracing out the magnet gives a history mixture of accumulated Pauli errors with these state-dependent transition probabilities. There is no assumption of independent noise on the code. The classical chain is reversible for the constrained Gibbs measure $\pi$ since $w(D)/w(-D)=e^{-\beta D}$.

## 3. Interaction and a remote response test

For one species fix exactly two top endpoints $u,v$ at graph distance $r$ and call the corresponding partition function $Z_{uv}$. Write $Z_0$ for no endpoints and $z=e^{-\beta J}$. For $6z<1$,

$$
 e^{-\beta(Jr+2\Delta+2g)}
 \le {Z_{uv}\over Z_0}
 \le e^{-2\beta\Delta}
 \left({(6z)^r\over 1-6z}+
       \left({(6z)^W\over 1-6z}\right)^2\right).
$$

For the lower bound toggle a fixed shortest top path from the empty-syndrome ensemble. For the upper bound delete an occupied simple path between the endpoints if connected. Otherwise each component contains a path to the bottom by parity. Delete one such path from each. These deletions land in the empty-syndrome ensemble, decrease all auxiliary penalty terms weakly, and are injective for fixed paths. Count walks from the specified endpoints. Thus there is an effective distance cost up to the depth scale. The symmetry sector participates in producing it.

Here is a separate dynamical test so that a local reservoir acting on the magnet has an explicit remote observable on the code. Start with empty bits and compare with the state just after flipping the vertical face $p_0$ under row edge $(0,1)$ of one species. Both have zero syndrome. Take $p_i$ under $(i,i+1)$ and count assisted flips at edge $(m+1,m+2)$, $1\le m<L/2-2$. Such flips change the surface syndrome. Equivalently one may test the probability of an anyon at vertex $m+2$ at time $t$ with the same monomial below. Take the difference, perturbed minus empty. In the coefficient of $t^{m+1}/(m+1)!$ extract the attempt monomial for that top edge and faces $p_1,\ldots,p_m$, each once.

At $K=0$ the result is

$$
[w(2J)-w(4J)]^m
[w(2\Delta+J+g)-w(2\Delta+J)]\ne0.
$$

To see this, expand the integrated expected receiving rate by powers of the generator. On the observable of the target bit the receiving generator has to act first in backward order. Then only $p_m$ touches the rate, next only $p_{m-1}$ can extend the dependence, and so on. With unvisited edges empty, each face changes the next vertical bit from 0 to 1 at a rate with the displayed contrast according to its preceding bit. Taking the finite difference between the initial states gives the product. Diagonal holding terms are included in each rate times difference operator. This argument does not condition on future jumps.

The finite coefficient is polynomial in attempt factors and analytic in $K$. For fixed temperature and almost every $K>0$ it is a nonzero polynomial for all the countably many finite tests. Independent continuous attempt factors drawn once in $[1,2]$ and then fixed therefore give nonzero response at all these separations almost surely. The same choice works for almost every temperature by Fubini, or for a prescribed countable sequence of temperatures. Bounds on time below hold even at exceptional choices. This tests transmission, without claiming a size-independent amplitude.

## 4. Encoding, retrieval and the witness

For each attainable syndrome choose a minimum-cardinality surface correction $D(a)$ separately on each lattice, with deterministic ties. Use the constrained Gibbs state, measure the two surface syndromes, apply their corrections, replace the logical register by the input, then undo the corrections. Equivalently sample $b$ from $\pi$ and apply the Pauli of $D(a)$ to the encoded input. Writing and reading can use global code operations. No magnet access is needed at either operation given the initial thermal resource. The magnet remains distributed as $\pi$ at every deterministic time. In particular the initial label carries no information about the logical register. Entanglement fidelity means overlap with the normalized maximally entangled register-reference pair after decoding. We optimize over all code-only recovery channels at each time. There is no record of bath jumps available.

Call a magnet bad if any occupied connected component touches both the top and the bottom, or has at least $s=\lfloor L/20\rfloor$ edges. Check either species. For a good magnet let $P(b)$ be the mod-two vertical projection onto the surface of the components touching the top, forgetting vertical edges and cancelling duplicate projections. Its boundary is $a$ because no selected component touches the bottom.

For a jump between good states let $p$ be the surface Pauli chain, zero on magnet-only jumps. Then

$$
P(b')\oplus P(b)\oplus p
$$

is a homologically trivial cycle. Its boundary vanishes. All components disjoint from the mask vertices cancel. At most four old components contain mask vertices, and all affected new edges lie in their union with the mask. The surface support is contained in its projection, including $p$ for an assisted jump. Its size is at most $4(s-1)+4<L$, below the length of a winding cycle. This also handles merging with a component that used to be invisible to the projection.

Consequently, throughout a good trajectory the cumulative Pauli, including the initial preparation, agrees in homology with the final projection if $D(a)$ and $P(b)$ agreed initially. At the final time apply $D(a)$ and decode. This succeeds with unit fidelity whenever the trajectory is good and both endpoint comparisons agree. Other trajectories may also succeed.

## 5. Two equilibrium bounds and a time bound

Erasing a specified union of occupied components that has globally even top parity preserves the constraints. It only removes charges, decreases the interactions weakly, and is injective for that specified edge set. Its original Gibbs probability as a union of components of total mass $M$ is at most $z^M$. A connected edge set with $j$ edges from a given root has at most $6^{2j}$ choices by traversing doubled edges. The number of roots is polynomial in $L$. We use constants independent of temperature and size, enlarging a common $C$ when necessary.

If a component crosses the slab and has even top parity, every cut between adjacent levels has a positive even number of occupied edges of that component, by taking the boundary sum above the cut. It costs at least $2W$ edges. An odd component crosses and has at least $W$ edges. By total parity another odd component exists, so erase two, counting two rooted sets and summing over the possible mass split. Large components of even parity can be erased individually and $s\ge 2W$. The geometric sums therefore give

$$
\pi({\rm bad})\le c_3 L^4(Cz)^{2W}.
$$

For the readout bound restrict to good magnets. A nontrivial $D(a)\oplus P(b)$ has a simple winding cycle of length $\ell\ge L$ in an edge decomposition. At least half the edges of that cycle belong to $P(b)$, since toggling the cycle cannot improve $D$. Choose one occupied preimage for each such projected edge. Include each corresponding top component in its entirety, just once. Their total mass $M$ is at least $\ell/2$. Each has even top parity. Construct a connected counting set from the cycle at the top, these components and one vertical connector per component at one selected preimage. The height of a preimage is bounded by the component size because it touches the top. The union has at most $\ell+2M\le4M$ edges. Mark the edges to erase within this connected set in at most $2^{4M}$ ways. This costs only a constant to the power $M$ beyond the polynomial root factor. No arbitrary placements of $M$ separate errors are counted. Thus

$$
\pi({\rm good\ and\ failed\ comparison})
 \le c_4 L^3(Cz)^{L/2}.
$$

To check the prefactors, a single component can use any of $L^2(W+1)$ roots. Every odd component has a top vertex, so two odd components use at most $L^4$ ordered root pairs. The decoder animal needs only one root. The split count for mass $M$ is at most $M+1$. The marked animal cost is at most $4M\,72^{4M}$ per root. For example one may use the loose common $C=10^{10}$ in these counts, with the geometric tail constants absorbed into $c_3,c_4$. Take $Cz<1$. By reversibility the stationary entrance flux into the bad set equals the exit flux, bounded by its probability times the maximum total rate $R=O(L^2 W)$. Thus the probability of any visit by time $t$ is at most $(1+Rt)\pi({\rm bad})$. Only the two endpoint comparison errors need to be added. The resulting failure bound is below $1/4$ throughout the claimed lower time interval with $c_1$ sufficiently small, provided $L^4(Cz)^{2W}=o(1)$ and $W\le L/100$. Indeed $R\le c_5 L^2(W+1)$ and the readout term vanishes exponentially in $L$. The stated regimes satisfy these conditions and make the lower time diverge.

## 6. A converse without a mixing assumption on the magnet

Lift the process to $(b,h)$, with $h\in\mathbb F_2^4$ the two winding bits for each species of the physical Pauli chain, including initialization, closed with $D(a(b))$. A jump adds the homology of $D(a)\oplus p\oplus D(a')$ to $h$, independently of $h$. The reversible measure is $\mu=\pi$ times uniform on 16 labels. The initial density relative to $\mu$ is $16{\bf1}_{h=0}$. Translation in the four labels commutes with the generator.

For each logical direction realize translation by that bit with exactly $N=L(W+2)$ allowed moves returning the magnet to itself. Follow a straight winding row or column. At each step do the assisted top edge, flip successively the $W$ faces of the vertical strip immediately below this edge, then flip the bottom edge alone. At completed steps the magnetic mask is the two vertical columns at the starting and current vertices, cancelling on coincidence. Within a step one column is replaced from top down and one horizontal edge is present. At most $2W+1$ bits have changed, even on the first and last step. Only two top endpoints and at most two top vertical bits change. Hence at every prefix the energy rise from any initial state is at most

$$
B=J(2W+1)+2\Delta+4g+8K .
$$

The syndrome correction cancels telescopically around the row. Each prefix map on lifted states is bijective, since each move is an involution. All individual rates have a positive size-independent lower bound $\rho_\beta$ from the bounded local energy changes.

In any nontrivial label character choose a translation on which it is odd. Apply the translated-loop comparison used for equilibrium field dynamics in [Qian, PC-1403, #4302](https://github.com/OpenRSI-Foundation/physics-commons/issues/4302), here to paths in the joint magnetic and code process. Take all $L$ parallel rows in this direction. Each path has the same action on the lifted states. Importantly, all $LN$ move labels in these paths are distinct. The row, edge within the row, and stage (top, depth of vertical face or bottom) uniquely specify a generator. Neighboring faces can share edges without sharing a generator.

For a function $f$ in this sector telescope from $f$ to $-f$ along each path and apply Cauchy-Schwarz with factor $N$. Average under $\mu$ and sum the resulting inequalities over rows. At each step change variables by the preceding prefix. The ratio of the original to current measure is at most $e^{\beta B}$. Denote a lifted state by $y$ and the action of a move by $T_F$. With $\mathcal E$ the reversible Dirichlet form (half the stationary sum of rates times squared differences), we obtain

$$
4L\Vert f\Vert_2^2
\le N e^{\beta B}\sum_{F\ {\rm used}}
\sum_y\mu(y)|f(T_F y)-f(y)|^2
\le \frac{2N e^{\beta B}}{\rho_\beta}\mathcal E(f).
$$

The last inequality uses the absence of repeated labels before comparison with the full form. All nontrivial sectors therefore contract with rate at least $\lambda=2\rho_\beta e^{-\beta B}/(W+2)$. The trivial component of the initial density is exactly one, so no spectral bound for it is needed. The total variation distance to $\mu$ is at most $\sqrt{15}\exp(-\lambda t)/2$.

Under $\mu$, conditionally on any magnet the logical Pauli is uniform, hence completely depolarizing. Even revealing the magnet leaves optimal entanglement fidelity $1/16$. Any fixed recovery has success difference bounded by total variation, since the overlaps per label lie in $[0,1]$. Optimizing preserves this bound. At $t=\log(4\sqrt{15})/\lambda$ the fidelity is below $3/4$, proving the upper estimate. The proof never requires monotonicity of the reduced channel's recoverability.

## 7. Scope

The two bounds use the same Hamiltonian, jumps, initialization and readout criterion. They pin down the leading low-temperature depth coefficient in the stated order of limits. This is an answer for a specified magnetic coupling with an exact selection rule. Arbitrary mediators, symmetry leakage and cold-start kinetics would require further arguments. See [comparisons and stress tests](review.md).
