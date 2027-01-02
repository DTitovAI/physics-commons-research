# Isospectral spin baths with different optimal state-transfer exponents

Denis Titov · [PC-3400](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3400)

## Answer and conventions

Yes, even after separately optimizing over the **entire same control class**. Fix any $2<\alpha<3$. On qubit sites $0,\ldots,L$ allow all bounded measurable Hamiltonians with one on-site term of norm at most one per site and one Hermitian term of norm at most $|a-b|^{-\alpha}$ per unordered pair $a,b$. No extra systems participate. Controls can depend on the known bath state, but not on the unknown input or its inaccessible reference. Take $\hbar=1$. Use the question's half diamond error $\epsilon(U,\sigma)$ from 0 to $L$, with the other $L$ sites initially in $\sigma$. Write $e_\sigma(T)$ for its infimum over controls of duration at most $T$, and $t_\sigma(\epsilon_*)$ for the infimum duration at a fixed error at most $\epsilon_*$.

**Theorem.** For any $0<\eta<(\alpha-2)/3$, along an unbounded sequence of lengths there exist two full-rank, diagonal, fully separable isospectral baths $F,S$. Every marginal on fewer than $m/8$ sites is maximally mixed in both, with $L^\eta/2<m\le L^\eta$. Nevertheless

$$
 e_F(C_\alpha L^{\alpha-2})\le L^{-1},\qquad
 e_S(T)\ge \tfrac34\left(1-C'_\alpha\sqrt{T\log L/L}-O(1/L)\right)
 \quad(0\le T\le L).
$$

The first constant may also depend on the fixed choice of $\eta$. At the displayed fast time the second optimum tends to $3/4$. For every fixed $0<\epsilon_*<1/2$ the limits of $\log t_\sigma(\epsilon_*)/\log L$ are respectively $\alpha-2$ and 1. The same choices of baths work at all those errors. The slow construction is existential and may have very high preparation complexity. No entanglement resource in the bath or complexity bound on specifying the controls is assumed.

This addresses the existence question via its power-law alternative. It does not classify all spectra, and makes no claim of a separation of exponents at finite range.

## 1. Spectral orientation and a channel witness

For $P=X,Y,Z$ set $A_P=U^\dagger P_L U$ and

$$
 m_P(\sigma)=\operatorname{Tr}[(P_0/2\otimes\sigma) A_P].
$$

These real numbers lie in $[-1,1]$. Opposite input eigenstates give $\epsilon\ge(1-m_P)/2$. For $C=i[A_X,Z_0]/2=\sum_\lambda\lambda\Pi_\lambda$, cyclicity and $[Z,Y]=-2iX$ give exactly

$$
 m_X=\operatorname{Tr}[(Y_0/2\otimes\sigma) C]
 =\sum_\lambda\lambda\operatorname{Tr}[(Y_0/2\otimes\sigma)\Pi_\lambda].
$$

This is a signed test of the spectral projections in the physical tensor product. The factor $1/2$ in $C$ just fixes the norm scale. Expanding the Bell projector as $\tfrac14\sum_{P=I,X,Y,Z}P^T\otimes P$ shows that its overlap after transfer of one half is $(1+\sum_P m_P)/4$, summing the three nonidentity terms. Measuring this projector yields

$$
 \epsilon \ge (3-m_X-m_Y-m_Z)/4. \tag{1}
$$

With a maximally mixed final site and no gates the channel is completely depolarizing. Its error is $3/4$ by (1) and the uniform four-Pauli realization.

## 2. Two baths built from the same local labels

Choose a fixed power of two $b\ge8$ with $b^{\alpha-2}>3$, take $L=b^j$, and let $m$ be the largest power of two at most $L^\eta$. Work at large enough $j$ that $m$ is divisible by eight. Divide sites $1,\ldots,L$ into contiguous blocks of length $m$. In each block take $k=m/4$ parity labels on the computational string, specified by a binary matrix of $k$ rows such that every nonzero row combination has weight at least $m/8$. Such matrices exist. For independent fair entries, a fixed nonzero combination is a uniform binary word, and the probability of any failure is at most

$$
 2^k 2^{-m(1-H_2(1/8))}<1,
$$

where $H_2$ is binary entropy in bits, by the usual binomial sum bound ($H_2(1/8)<0.55$). This gives full row rank, even after deleting fewer than $m/8$ columns. Each fixed label fiber thus has a uniform marginal on any such deleted sites: fixing their bits leaves a surjective system with a constant number of completions.

Separate the first and second halves of the labels in each block and concatenate across blocks, obtaining two strings $u,v$ each of length $q=L/8$. For any function $f$ on $q$-bit strings, choose $u$ uniformly, set $v=f(u)$ and draw uniformly from the corresponding product of block fibers. Call the diagonal bath $\rho_f$. Every allowed microscopic string has mass $2^{-(L-q)}$ and all other strings have mass zero. The marginal assertion persists under this mixture. Put

$$
 \sigma_f=(1-L^{-1})\rho_f+L^{-1}\tau,\qquad \tau=2^{-L} I .
$$

All spectra are identical and strictly positive. Use $f=0$ for $F$ and a single suitable fixed $f$ from §4 for $S$.

## 3. An allowed fast protocol

On the $\rho_0$ component extract $m/8$ known zeros in each block by completing the prescribed $v$-rows to an invertible linear transformation of the physical bits. Output these rows on positions divisible by 8. Gaussian elimination uses $O(m^2)$ swaps and additions of one bit into another. Routing and undoing each via adjacent swaps costs $O(m)$ time. Adjacent two-qubit gates cost at most $\pi$ each by Hermitian logarithms. Parallel disjoint blocks therefore take $O(m^3)=o(L^{\alpha-2})$. The clean sites are in a fixed pure product state. Unused sites can be ignored by setting all their couplings to zero.

Take the ordered active sites $0,2b,3b,\ldots,L$ (omitting $b$), a power-of-$b$ count $L/b$ with spacing at most $2b$. Here are details adapting the block encoding of [Tran et al.](https://arxiv.org/abs/2010.02930). On a group of $s=b^\ell$ successive active sites encode an arbitrary representative qubit at one endpoint, with all other sites zero, by the isometry $|z\rangle\mapsto|z\rangle^{\otimes s}$ for $z=0,1$. Singletons need no operation.

Split into $b$ groups of $r=s/b$ sites. The first group contains the input (reverse ordering if necessary). Prepare the other representatives in $|+\rangle$, then recursively encode all groups concurrently. Apply to every pair crossing from the first group to another a term $(2bs)^{-\alpha}|11\rangle\langle11|$ for time $\pi(2bs)^\alpha/r^2$. Their separations are at most $2bs$. All terms commute and each target group receives a logical controlled phase of $\pi$, by summing $r^2$ equal contributions. Decode the target groups concurrently, apply Hadamards to their representatives, then reencode. Conditional on input bit $z$ each target has become its repetition encoding. Linearity gives coherent copying of the basis label including relative phases on superpositions, as required for the encoding.

Thus $T(s)\le3T(s/b)+O_b(s^{\alpha-2})$, hence $T(s)=O_b(s^{\alpha-2})$. Invert the encoding made with the other endpoint as representative to transfer the input to $L$. This implements the identity even on entangled inputs on the clean component. Convexity of diamond error gives the stated $1/L$ bound after mixing.

## 4. One slow bath for all controls

We prove that a single function $f$ makes all three responses indistinguishable up to $O(1/L)$ from those of $\tau$, uniformly for every allowed protocol of duration at most $L$. This is where the location of the constraints in the physical tensor product matters.

For a fixed $U,P$ let $g(u,v)$ be the average response within the fiber $(u,v)$. It is in $[-1,1]$. Choose $f(u)$ independently and uniformly for each $u$. Then

$$
 m_P(\rho_f)=2^{-q}\sum_u g(u,f(u)),\qquad
 \mathbb E m_P(\rho_f)=m_P(\tau).
$$

Hoeffding's inequality gives failure probability at most $2\exp(-2^q/(2L^2))$ at tolerance $1/L$. The independent variables are fiber averages, not microscopic configurations.

For clarity, build a finite cover of every allowed propagator. Pad by zeros to time $L$. The Hamiltonian norm is bounded by $c_\alpha L$ by summability. Divide into $L^7$ intervals of length $h=L^{-6}$. Replacing each term by its interval average leaves the first Dyson term unchanged. The error per interval is at most $2(e^{c_\alpha Lh}-1-c_\alpha Lh)$ by bounding the higher terms of both series. Telescoping unitaries costs $O(L^{-3})$ overall, without a bandwidth assumption on the controls. For each averaged local term take an internal operator-norm $L^{-6}$-net of the allowed ball. Its size is at most $(1+2L^6)^{16}$ by volume in real dimension at most 16. An integrated norm bound costs another $O(L\cdot L^2 L^{-6})=O(L^{-3})$. Thus the log cardinality is $O(L^9\log L)$. The union bound over this net and three Paulis has probability of failure tending to zero. Each response changes by at most twice the propagator norm error since $\|P/2\otimes\sigma\|_1=1$. Mixing with $\tau$ preserves the estimate. Choose any successful function once for each length, before optimizing the dynamics. In particular the proof allows an optimizer knowing that function.

## 5. Converting overlap to speed

For $\tau$, $m_P$ is the normalized Hilbert–Schmidt inner product of $P_0$ and $A_P$. Reflect the chain so the observable starts at coordinate zero. The test Pauli is then supported at distance $L$, in the projector $Q_R$ onto strings reaching $R=L-1$ or further. By Cauchy–Schwarz and [Chen and Lucas, Theorem 4.1, (4.1)–(4.5)](https://arxiv.org/abs/2105.09960v2), for $\alpha>2$,

$$
 |m_P(\tau)|\le\|Q_R A_P\|_{F,\mathrm{normalized}}
 \le C_\alpha\sqrt{T\log L/L}.
$$

Here $R$ is one less than a power of two, the initial Pauli has norm one, and the qubits have fixed local dimension. One may embed by zero couplings beyond the endpoints. On-site terms can be removed by product rotations in the interaction picture, preserving pair bounds, Pauli norms and support projectors. If using a forward Heisenberg generator for a final conjugation, evolve back through the reversed schedule. Piecewise-constant estimates extend by norm approximation, as also seen in §4. Equation (1) now gives the slow bound. Adjacent swaps transfer exactly in $O(L)$ for any bath, so the slow time has exponent one.

For the fast lower exponent, error $\le\epsilon_*<1/2$ forces $\|[A_X,Z_0]\|\ge2(1-2\epsilon_*)$. Apply [Tran et al., Theorem 1 and its commutator implication](https://arxiv.org/abs/2103.15828) in dimension one with radius $L/2$ and diameter $L$. For $2<\alpha<3$ a constant commutator costs $\Omega_\xi(L^{\alpha-2-\xi})$ for each sufficiently small fixed $\xi>0$ (pad to time one if needed). Indeed the part supported inside the ball commutes with the far site. The same interaction-picture reduction applies. This proves the claimed exponents. Infima can equivalently be treated with a slightly relaxed fixed error below $1/2$.

Finally hold the **fast control itself** fixed. The slow state's signed spectral-projection test gives error at least $1/2-o(1)$ for this control. A valid lower bound based only on the commutator Schatten norms, the bath eigenvalues and the common geometry and time must give exactly the same value for both baths, hence at most $1/L$. This separates the two kinds of information directly. The optimized time separation additionally survives replacing the entire control schedule.

## Relation to previous work

[Upadhyaya et al.](https://arxiv.org/abs/2608.19315) give the transfer/commutator framework. [Feng-Yuan Kuang, #6580](https://github.com/fykuang02/PC-3400/blob/689a528aaaee834952556745ef46136bb0b1ff97/README.md) already distinguishes isospectral baths for fixed dynamics, even with every proper marginal identical, and gives a Schmidt-number test. I do not claim that fixed-dynamics distinction as new. Here fewer marginals are matched but the **optimized exponents** separate under the same allowed controls. Related [PC-2715](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2715) studies weakly polarized product baths, including [this block analysis](https://github.com/bochencs/pc2715-thermal-powerlaw-qst/blob/8b8ca7d574d7f4e6e24e8d1ddc5e47ba3e525501/main.tex). My earlier [#1687](https://github.com/OpenRSI-Foundation/physics-commons/issues/1687) used evolving regional purity for that product problem. Here the two correlated classical baths have no one-site polarization. The block encoding and the two light cones are imported results credited above. [Finite checks](check.py) test conventions, not the asymptotic quantifiers.
