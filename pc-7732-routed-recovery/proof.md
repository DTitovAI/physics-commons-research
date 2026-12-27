# A routed four-cut entropy test for one global PEPS

[Physics Commons PC-7732](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7732)

## 1. The spectral test (partial result)

A sufficient criterion for a given routed layout with small conditional mutual informations. The applications to linear-time dynamics have explicit exact PEPS representations.

Use an open square grid with $L^2$ sites, physical dimension $d$ fixed, $0<\varepsilon\le1$, and a normalized pure target $\psi$. For every set below, let $s(X)$ be the Shannon entropy in nats of its **squared** Schmidt coefficients. Set $s(\varnothing)=s(V)=0$. All the data in the test, apart from a layout on the grid, are these spectra.

A layout consists of an ordered partition into nonempty sets $C_j$, prefixes $P_j=\bigcup_{i\le j} C_i$ starting at $P_0=\varnothing$, and helper sets $B_j\subseteq P_{j-1}$. Choose a root in each $C_j$. Draw a grid path from each site in $C_j$ to that root with weight one, and from each site in $B_j$ to it with weight two. A path at the root is empty. Use simple paths. Define $w$ to be the maximum, over grid edges, of the total weight crossing the edge over **all** steps. Paths can cross or run through any site. This defines which collections of cuts are allowed together. For example, at each step the four sides of the cut relation are the old prefix, the new prefix, the helper part of the old prefix, and that same part with the new sites attached. The intersection of the old prefix with the latter set is precisely the helper part and their union is the new prefix. Sets need not be connected.

Define
$$
 h_j=s(P_{j-1})+s(B_j\cup C_j)-s(B_j)-s(P_j),\qquad
 u=\sum_j\sqrt{1-\exp(-h_j)}.
$$

**Theorem.** It suffices that for one layout
$$
 w\le c\log_d(2L/\varepsilon),\qquad
 u\le\varepsilon\sqrt{1-\varepsilon^2/4}
 \tag{1}
$$
with $c$ independent of $L,\varepsilon$. There is then a single normalized PEPS $\phi$ with
$$
 D\le d^w\le (2L/\varepsilon)^c,\qquad \|\psi-\phi\|_2\le\varepsilon .
$$
Take $d\ge2$, since $d=1$ is trivial. At most $4L^2$ spectra are needed for a given layout. One may replace the second test by the stricter $\sum_j\sqrt{h_j}\le \varepsilon/\sqrt 2$ or use certified upper bounds on the $h_j$. For instance, an absolute entropy error at most $\eta$ per region costs an additive $4\eta$ per difference before taking the square root. This is a sufficient test. It requires neither knowledge of any Schmidt basis for testing nor a claim that the spectra determine the approximating tensors.

## 2. Recovery, purity and edge dimensions

Write $\rho_X$ for the exact target marginal on $X$. For $A=P_{j-1}\setminus B_j$, $B=B_j$, $C=C_j$, the quantity $h_j$ is $I(A:C\mid B)$ in $\rho_{P_j}$. In particular it is nonnegative. By [Fawzi and Renner, Eq. (3) and Theorem 5.1](https://arxiv.org/abs/1410.0664), a channel from $B$ to $BC$, extended by the identity on $A$, maps $\rho_{P_{j-1}}$ to a state with root fidelity at least $\exp(-h_j/2)$ to $\rho_{P_j}$. Empty helpers allow a channel preparing a state on $C$. At the first step simply prepare its marginal.

Use $p(\rho,\sigma)=\sqrt{1-F(\rho,\sigma)^2}$ with $F=\|\sqrt{\rho}\sqrt{\sigma}\|_1$. This is the minimum trace distance (half trace norm) of pure purifications. Indeed the pure-state formula follows on their two-dimensional span and the maximum purification overlap is $F$ by polar decomposition of $\sqrt{\rho}\sqrt{\sigma}$ in canonical purifications. One can fix the middle purification in both minimizations on a common enlarged space by a unitary on the purifying system. This proves the triangle inequality. Channel dilation by an isometry gives contractivity.

Apply the chosen channels successively starting with the scalar state. At each step the incoming error in $p$ cannot increase under the channel, and the new error on the exact input is at most $\sqrt{1-\exp(-h_j)}$. Thus the final density operator $\sigma$ satisfies
$$
 \langle\psi|\sigma|\psi\rangle\ge1-u^2
$$
under (1). Resolve **every** channel into Kraus operators, also the first preparation. Since the input is scalar, $\sigma=\sum_a |v_a\rangle\langle v_a|$, where $a$ is a complete list of Kraus choices and each $v_a$ is the output of one sequence of linear maps. The weights $\|v_a\|^2$ sum to one. The displayed overlap is a weighted average of squared overlaps with normalized nonzero branches. Some branch has squared overlap at least $1-u^2$. After normalization and phase choice it has squared vector error at most $2-2\sqrt{1-u^2}\le\varepsilon^2$. No inverse probability factor enters the error.

For that fixed list of choices put the tensor of each linear map at its root. Send the existing $d$-level helper legs to the root and return the output legs to the corresponding sites. Send each new leg to its site. The incoming and outgoing legs at a helper are different indices. At each site link its successive uses in chronological order and keep its last leg as the physical output. Route a wire through other sites with identity tensors, independently of their chronological use. Multiple wires on one edge become one tensor-product index. Multiplying and contracting everything local to each site leaves exactly one tensor there. This is a static contraction, so a wire through an as yet unused site needs no initialized spin at that site. The edge dimensions are at most $d^w$. The global scalar for normalization and phase can be absorbed at any site. This proves the theorem for arbitrary pure targets, hence for the evolved states in the question.

## 3. A bounded, time-independent example with linear evolution time

For $L\ge2$ use six qubits per site, so $d=64$ for the entire family. Four ports face the grid neighbours, with unused ports left idle. The other two are a reference and a transport qubit. Take $1\le k\le\lfloor L/2\rfloor$. The initial state is a product **over sites**. All ports start at zero. On each of the first $k$ sites of each row the reference and transport qubit are in an on-site Bell state, and they start at zero elsewhere. Equivalently conjugate the Hamiltonian throughout by the inverse of the on-site preparation circuit for an all-zero input, and undo this basis change when describing the output. This preserves all cut spectra, locality and bond dimensions.

Use units with $\hbar=1$. On every pair of facing ports put the term
$$
 (L+1/2)L^{-1} (|11\rangle\langle 00|+|00\rangle\langle 11|).
$$
On consecutive transport qubits $i,i+1$ in each row put
$$
 J_i(|01\rangle\langle10|+|10\rangle\langle01|),
 \qquad J_i=\sqrt{i(L-i)}/L.
$$
There are no other terms. The two kinds act on separate registers. The port coefficient is bounded by $5/4$ and $J_i\le1/2$. At time $T=\pi L/2$ each facing pair is maximally entangled since its rotation angle is $\pi L/2+\pi/4$.

For clarity we verify the transport, following the perfect-transfer construction of [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131). Identify the one-excitation position $i$ with the normalized symmetric vector of Hamming weight $i-1$ on $L-1$ auxiliary qubits. On this symmetric subspace $L^{-1}\sum_a X_a$ has exactly the displayed hopping entries, by counting single flips. At $T$ it acts as $(-i)^{L-1}$ times reflection of the position. In the sector with $m$ excitations the hopping Hamiltonian is the sum of the one-particle operators on the exterior power in the ordered-position basis. Indeed hopping to an occupied position gives zero, and a nearest-neighbour move to an empty position never reorders the other particles. Exponentiating and putting the reflected positions back in increasing order gives the phase
$$
 (-i)^{m(L-1)}(-1)^{m(m-1)/2}.
$$
Thus each row carries a pure factor on the first and last $k$ sites, with exactly $k$ ebits between its reference and arriving registers. The phase may depend on the entire input string. The middle transport registers return to zero. For $k=1$ the endpoint transfer is genuinely long range. For example the probability at the last site for an initially occupied first site is $\sin^{2(L-1)}(t/L)$, tending to zero at sublinear times.

## 4. Verify the layout and rule out every linear ordering

Make one step per row for its $2k$ endpoint sites, top to bottom, rooted at the leftmost site. For these steps use as helpers their already added grid neighbours in the preceding row. Then add the remaining sites individually in any order, using all their already added grid neighbours. Every Bell port paired to a new site from the past has its partner in $B_j$. Every row transport factor is introduced in full in one step. Entropies add over independent factors, even when several factors use different registers of the same site. For each port pair the conditional mutual information is zero since it never directly joins $A$ to $C$. For every row factor its nontrivial support belongs entirely to the past, to the new set, or to the future. Thus $h_j=0$ throughout.

**Cost and independent construction.** Every helper set satisfies $2|B_j|+|C_j|-1\le4w$ by counting the paths entering its root. Thus logarithmic load permits only $O(\log(L/\varepsilon))$ helpers per step and the aggregate error budget forces small conditional mutual informations. The Section 4 states already have exact PEPS of bond dimension $2^{k+1}$ (four for $k=1$). Indeed all helper paths and all nonroot output paths must use a last edge into the root. For $J$ steps, concavity of $1-e^{-h}$ on $[0,1]$ and monotonicity thereafter give $\sum_j\min(1,\sqrt{h_j})\le u/\sqrt{1-e^{-1}}$. In particular, when all $h_j$ have a common value at most one, it is at most of order $\varepsilon^2/J^2$.

For an exact representation, carry the $k$-bit input string along the row, require the reference bits on the left and the reflected transported bits on the right to match it, and put the string-dependent amplitude and phase at one site. This is a sum over $2^k$ products per row. Each nearest-neighbour pair needs just one additional two-dimensional bond. The vertical bonds can be padded. This direct representation does not require the recovery theorem.

Route the row steps along their own row, with a single vertical hop first for each helper. Each horizontal edge carries weight at most $2k+4k$ from the row step and each vertical edge at most two. Individual later steps use a grid edge at most once, with weight two. Consequently $w\le 6k+2$. Both $k=1$ and $k=\lfloor\log_2 L\rfloor$ satisfy the polynomial budget. With $k=1$ one can also add sites singly in row order using the earlier endpoint as an extra helper at the last site of each row. Each edge then has weight at most four.

For $k=1$ every region crossing $b$ grid edges has entropy between $b\log 2$ and $2b\log 2$. A separated pair of row endpoints forces at least one horizontal cut edge in that row. All nonzero squared Schmidt coefficients are equal. In any ordering take the prefix of $\lfloor L^2/2\rfloor$ sites. If at least $L/2$ rows are mixed then $b\ge L/2$. Otherwise there is both a full and an empty row by the two cardinalities, so every column is mixed. For any state of Schmidt rank at most $R$ across this prefix, squared approximation error is at least $1-R/2^b$ by projecting onto the complement of its left Schmidt space. Hence an open-chain MPS in **any** site order requires bond dimension at least $(1-\varepsilon^2)2^{L/2}$. Even allowing two cut bonds on a ring still gives exponential cost for fixed $\varepsilon<1$.

For general $k$, a central vertical cut has flat rank $2^{(k+1)L}$ from port pairs and transport together. A PEPS of error $\varepsilon<1$ must have $D\ge 2^{k+1}(1-\varepsilon^2)^{1/L}$. This second example demonstrates a growing bond requirement within the criterion. The first example gives the strict length law requested.

## 5. Nonzero-error regime

For an explicit noisy-cut example use the singleton order at $k=1$, $L\ge4$. An idle outward port at each of two top-row sites 1 and 3 can be coupled by a single extra range-two term of the same pair-rotation form with coefficient $\theta/T$. These sites are not helpers of one another. The two ports contribute $2H_2(\sin^2\theta)$ to $h_j$ at site 3 only, with $H_2$ binary entropy in nats. In all other steps the factor has no new register or has no past register. Choosing any sufficiently small fixed nonzero angle for a given tolerance satisfies (1), uniformly in $L$. This modification keeps bounded local terms and length-law scaling. A further bond of dimension two can carry this pair along the two top edges. The extra pair of Section 5 also has a short exact representation. I have not established another family of evolved states beyond the constructed examples that meets the test. Efficient discovery of a layout is open.

## 6. Relation to earlier work

The question takes up item (9) of the outlook of [Kim et al.](https://harvest.aps.org/v2/journals/articles/10.1103/8fcr-5tf4/fulltext). Separate entropy bounds have serious limitations, as shown by [Ge and Eisert](https://arxiv.org/abs/1411.2995). The flat-spectrum projection estimate is also used in [PC-255, #2216](https://github.com/OpenRSI-Foundation/physics-commons/issues/2216). The recovery input is established. Related uses of local consistency or recovery include [I. H. Kim](https://arxiv.org/abs/1609.08579) and [Brandão and Kastoryano](https://arxiv.org/abs/1609.07877). Here the target supplies all the compatible marginals. The extra steps are to impose a simultaneous edge-load budget, extract a single pure branch at global accuracy, and verify this layout in a long-time family with the all-order obstruction above.

Compare general dynamical bounds in [Holzäpfel and Plenio](https://arxiv.org/abs/1712.04396), the local approximation goals of [Huang](https://arxiv.org/abs/1903.10048) and [Alhambra and Cirac](https://arxiv.org/abs/2106.00710), and the variational dynamics of [Wu and Nys](https://harvest.aps.org/v2/journals/articles/10.1103/tggc-8fjx/fulltext). The time-dependent upper bound in the question is superpolynomial at $T=\pi L/2$. Our claim concerns the state at the given time. It gives no lower bound on the cost of the evolution operator and no efficient procedure for learning all the spectra or finding a good Kraus branch.
