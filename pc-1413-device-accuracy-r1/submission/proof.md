# Sampling a random cubic phase together with its Fourier outcome on a noisy local circuit

## 1. Accuracy theorem and scope

**Partial result.** The classical hardness claim in the original version is withdrawn. This version concerns the output accuracy of a particular physical implementation and decoder. The classical complexity comparison in PC-1413 remains open here.

Consider a uniform family with no instance input except its size and desired accuracy, for fixed efficiently specified noise bounds. There are $q$ logical bits, $Q=2^q$, and $D=q+\binom q2+\binom q3$. Write $D_3=\binom q3$. Let $f$ range over the $2^D$ square-free Boolean polynomials of degree at most three with zero constant term. Addition in the phase is over $\mathbb F_2$. The **joint** target is
$$
 J(f,z)=2^{-D} P_f(z),\qquad
 P_f(z)=\left|Q^{-1}\sum_x(-1)^{f(x)+z\cdot x}\right|^2.
$$
The output is one sample of both strings. Discarding either string changes the task. In particular the marginal of $z$ is uniform by the random linear coefficients.

**Theorem.** There is a geometrically local constant-depth circuit on a three-dimensional grid followed by deterministic polynomial-time processing of its final measurement. It has no intermediate classical input and accepts every shot. The noise consists of independent amplitude damping of strength $\eta$ on one input per occurrence of a term, and independent Pauli $Z$ noise of probability $p$ on every qubit immediately before terminal measurements. Noise at both stages can be present in the same shot. Take $0\le\eta\le1$, $0\le p\le1/2$. The other operations, including the coherent writes of parity bits, are trusted.

Use $r\ge1$ occurrences per term and odd readout length $h\ge1$. There are $m=\sum_i m_i=\Theta(qDr)$ data qubits, with $m_i\ge Dr$ on tree $i$, and $O(mh)$ physical sites and gates. Define
$$
 e=\Pr[\operatorname{Bin}(h,p)>h/2],\quad
 \alpha_i=\tfrac12[1-(1-2e)^{m_i}],\quad u=1-\prod_i(1-\alpha_i).
$$
Let $\tau_j(b)$ be the total variation distance of $j$ independent bits of zero probability $(1+b)/2$ from $j$ fair bits. Set $\tau_0=0$. The variation distance $d$ of the device sample from $J$ satisfies
$$
 \max\{\tau_{D_3}(\eta^r),u/30\}\le d\le\tau_D(\eta^r)+u.                 \tag{1}
$$
Consequently, as $q\to\infty$, including varying noise and redundancy,
$$
 d\to0\quad\Longleftrightarrow\quad
 D\eta^{2r}\to0\quad\text{and}\quad m e\to0.                           \tag{2}
$$
These are necessary and sufficient accuracy conditions for this implementation and decoder. At fixed $\eta<1$ and $p<1/2$ logarithmic redundancy at both stages suffices even for inverse-polynomial TV error. At zero terminal noise $h=1$ works with no readout redundancy.

This addresses the device side of the sampling option in [PC-1413](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1413). Quantum depth refers to the hardware before the final polynomial-time classical processing, which uses long parities. The noise model excludes fresh noise on arbitrary gates. The construction uses neither general correction of arbitrary logical states nor universal fault tolerance. No classical separation or claim about correlation estimation follows from (1) or (2).

## 2. A local source of random polynomials

Make a tree of physical data bits for each logical variable, with one distinguished root. Every nonempty term $S$ of size at most three has $r$ private cells. In each cell make two copies $A,B$ for the least index in $S$, and a single copy for each other index. Here a copy means a site in the corresponding tree. The tree includes the edge $AB$, with $B$ a leaf. There are also routing sites. All data sites start in $|+\rangle$. On each $B$ alone apply the relaxation channel with Kraus operators
$$
 K_0=|0\rangle\langle0|+\sqrt{1-\eta}|1\rangle\langle1|,\qquad
 K_1=\sqrt\eta\,|0\rangle\langle1|.
$$
Apply $X_B$ and CNOT from $A$ to $B$. No jump record is provided. On each cell apply a diagonal gate of phase
$$
 (-1)^{A B\prod_{j\in S\setminus\{\min S\}} C_j}
$$
in computational coordinates. These gates have disjoint supports and arity at most four.

Coherently write the two-bit differences on each tree edge to fresh zero ancillas with two CNOTs. They will be read in $Z$ and never used as controls. Data are read in $X$, with a possible last stage described below. The earlier parity writes can be analyzed as projective measurements since their targets are untouched until readout. Random terminal $Z$ on those targets leaves the observed law invariant. For analyzing the joint law the diagonal gates commute with the computational parity projections.

A layout uses $q$ parallel spines of length $Dr$, with one column per cell. For each of at most three selected rows per column run a separate track along that column to a term cell at one end. Connect the track to its own row only. Use a distinct site at a crossing. The root is on the spine. There is a constant number of sites per unit square even at crossings, including parity targets. All incidences are within a square or between neighboring squares. The readout chains go into the third direction with a constant number of tracks per square. A fixed enlargement of each grid box accommodates the sites and temporary swaps. One may schedule gates by coloring their bounded-radius box neighborhoods, routing inside disjoint neighborhoods by swaps and reversing the routing. Each color uses constant depth, as do the bounded-arity phase decompositions. The tree edge operations also have bounded incidence. No sequential traversal of a whole tree is performed on the quantum device.

## 3. Exact decoding before terminal flips

Given the tree differences, every data value on tree $i$ is $x_i\oplus a_v$ for a common root bit $x_i$ and known offset $a_v$, obtained by adding edge labels. To see the distribution, undo the CNOT on a computational string just for this calculation. The pre-CNOT second value is $b=A\oplus B$. It is pinned by the differences, and has probability $(1+\eta)/2$ of being one after the $X$ on the relaxed input. This is an odd-parity probability, **not** the probability of a damping jump.

All sites except the $B$ sites were independent plus states before the CNOTs. Relative to each root, their nonroot offsets are independent fair bits, also independent of the independent $b$ bits. This follows by the bijection from those computational values to roots and offsets. The same argument gives the conditional coherences. A matrix element between two compatible root strings uses the identical diagonal entry $\langle b|\rho_B|b\rangle$ of each pre-CNOT second state, independent of both roots. Thus each nonzero outcome leaves a pure uniform superposition over the $Q$ roots before the phases. This argument also permits dephasing between distinct tree parity sectors immediately before recording them.

For $b=1$ the cell phase is trivial. For $b=0$ its Boolean exponent is $\prod_{j\in S}(x_j\oplus a_j)$, using the $A$ offset for the first variable. Sum the exponents over the cells, discard the constant and report the resulting coefficient string $f$. Measure the data in $X$. In the absence of terminal flips, write the outcomes as $y$ and report $z_i=\bigoplus_{v\in i}y_v$. Up to a common phase, each root string in the amplitude for $y$ contributes $(-1)^{f(x)+z\cdot x}$. Its probability after summation is $2^{q-m}P_f(z)$. There are $2^{m-q}$ strings per fiber. Thus, conditional even on the full set of differences, the parity sample has exactly law $P_f$. Tree propagation, expansion of at most eight monomials per cell and the output parities take polynomial work.

For each $S$ let $L_S$ be the XOR of its $r$ activity bits $1-b$. The $L_S$ are independent with bias $\mathbb E(-1)^{L_S}=\eta^r$. They are precisely the leading contributions to the coefficients indexed by $S$. In degree three there are no other contributions. This proves the lower bound $\tau_{D_3}$ on the coefficient distance $d_f$.

For the upper bound, given $L$, independently draw each term group's internal bits conditional on its XOR. For an impossible conditioning value choose any consistent internal bits. Expand and sum as above. This stochastic map sends the actual $L$ to the actual coefficients. It sends uniform $L$ to uniform coefficients. Indeed, reveal groups in descending degree, including all their internal bits. Each new coefficient is its own fresh fair leading bit plus a function of previously revealed strictly larger groups. Contraction gives $d_f\le\tau_D$. With perfect final measurements $d=d_f$.

## 4. The terminal detector

For each data site append $h-1$ independent helpers in computational zero. Along this chain starting at the data site, write every adjacent $XX$ difference to a fresh zero ancilla. This is the computational parity circuit conjugated on the chain by Hadamards before and after the entire write. All earlier tree targets remain separate. These new records are measured in $Z$, and all chain sites in $X$. The records are compatible with the ideal $X$ measurements. Joint ideal probabilities are exactly those of measuring the original data and independent fair helper bits in $X$ and recording their differences. This holds even though the earlier $ZZ$ checks on data need not commute with these checks, because their records were already written in the stipulated order.

Add the independent terminal $Z$ noise now. Each chain bit is flipped with probability $p$ in the observed $X$ basis, while the $Z$ records are intact. Using the records to express every reading in the frame of the first bit and taking the majority gives independent errors of probability $e$, independent of all ideal outcomes. The final word is shifted by a vector $V$ with independent coordinate flip probabilities $\alpha_i$ and $\Pr[V\ne0]=u$. This gives $d\le d_f+u$ by coupling. The coefficient marginal still gives $d\ge d_f$.

To prove a converse for the detector, temporarily replace the coefficient distribution by uniform, keeping the same independent shift. For uniform $f$ put $X_z=Q P_f(z)$. Then
$$
 \mathbb E X_z=1,\qquad
 \mathbb E X_z X_w=1-2/Q+2{\bf1}_{z=w},\qquad
 \mathbb E X_z^3\le15.                                               \tag{3}
$$
Here is a direct proof. In a product of up to six phase factors of even length the only surviving tuples are those in which all points have even multiplicity. Otherwise the set of odd-multiplicity points has even size $2\le s\le6$ and sums to zero against every monomial through degree two, including the constant. Translate one such point to zero, which preserves these constraints. The binary matrix of the other $s-1$ columns has mutually orthogonal rows of zero self-product. Its rank is at most $\lfloor(s-1)/2\rfloor$ by nondegeneracy of the dot product. This permits at most $2^{\lfloor(s-1)/2\rfloor}-1<s-1$ distinct nonzero columns. This contradiction proves the pairing rule. Two factors give the first identity. With four, the three pairings give $1,{\bf1}_{z=w},{\bf1}_{z=w}$ by character orthogonality, with two excess counts of the all-equal diagonal. Six factors have at most $15Q^3$ paired tuples before normalization.

For $u>0$ put $Y=\sum_{v\ne0}\Pr[V=v\mid V\ne0]X_{z+v}$. Equation (3) gives $\mathbb E(X_z-Y)^2=2(1+\sum_{v\ne0}\Pr[V=v\mid V\ne0]^2)\ge2$. By nonnegativity and convexity, $\mathbb E|X_z-Y|^3\le30$. Cauchy-Schwarz gives $\mathbb E|X_z-Y|\ge4/30$. Summing over $z$ with weight $1/(2Q)$ and restoring the zero shift gives distance at least $u/15$ from $J$ with uniform coefficients. Switching back costs exactly $d_f\le d$ since $f$ itself is reported. Hence $2d\ge u/15$, also true at $u=0$. This proves (1).

## 5. Accuracy, cost and failure regimes

The chi-square upper bound and the product Hellinger affinity lower bound are
$$
 1-\exp(-jb^2/8)\le
 1-\left(\tfrac{\sqrt{1+b}+\sqrt{1-b}}2\right)^j
 \le\tau_j(b)\le\tfrac12\sqrt{(1+b^2)^j-1}.
$$
Indeed the second moment of the fair-reference likelihood ratio factors as $(1+b^2)^j$. The square of the one-bit affinity is $(1+\sqrt{1-b^2})/2\le1-b^2/4$. Since $D_3/D\to1$, the first condition of (2) follows in both directions. Also $u\le me$. Conversely $u\to0$ implies $\sum_i\alpha_i\to0$ by the product bound, and $\alpha_i\ge(1-\exp(-2m_i e))/2$ first gives $\max_i m_i e\to0$, then $\sum_i m_i e\to0$. This proves (2).

In fact if $\sqrt D\,\eta^r\to c<\infty$ and $me\to0$, then $d\to2\Phi(c/2)-1$ with $\Phi$ the standard normal CDF. For $j=D,D_3$ the fair-reference log likelihood is $\sum_{a=1}^j\log(1+\eta^r R_a)$ with independent fair signs. Taylor expansion and the central limit theorem give the limit $cG-c^2/2$ for a standard normal $G$. The bounded continuous function $(1-\exp(t))_+$ has limiting expectation $2\Phi(c/2)-1$ by integration. Use (1).

For TV tolerance $0<\delta\le1$ with $\eta<1$ and $p<1/2$, choose $r\ge1$ with $\eta^r\le\delta/(2\sqrt D)$ and then odd $h$ with $2h(1/2-p)^2\ge\log(2m/\delta)$, or $h=1$ for $p=0$. The bounds above and Hoeffding give $\tau_D\le\delta/2$ and $me\le\delta/2$. Fixed subcritical rates give $r,h=O(\log(q/\delta))$. At $\eta=1$ all phases vanish and $f=0$. At $p=1/2$ the final word is uniform independent of the classically generable coefficients. Even at fixed $0<p<1/2$ with $h=1$ replacing the final word by uniform costs at most $\sum_i(1-2p)^{m_i}/2$, exponentially small in $Dr$. These endpoint descriptions assume efficiently specified rates. Equation (2) characterizes the device error alone.

## 6. Withdrawal of the classical comparison

I withdraw the original §6 in full, including its premise, the downstream argument and the claimed classical comparison for both output laws. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/4902#issuecomment-7965029870) points out that a constant estimate already exceeds the success fraction in the former premise. The relevant moment result is [Dalzell, Harrow, Koh and La Placa, Quantum 4, 264 (2020), Appendix C, Theorem 8](https://doi.org/10.22331/q-2020-05-11-264). No replacement conjecture, reduction or complexity conclusion is asserted here. Sections 2–5 derive the physical error bounds independently of that premise.

## 7. Relation to prior work

The ideal joint distribution has a direct antecedent in [Kurkin, Molteni and Dunjko, arXiv:2612.02404v1 (1 December 2026)](https://arxiv.org/abs/2612.02404v1), §3.1, Theorem 1, Remark 1 and Appendix A.1. In their notation $b$ labels the quadratic and cubic terms of $h_b$. Write $f(x)=h_b(x)+a\cdot x$ and $s=z\oplus a$. Then $P_f(z)=D_b(s)$, so in normalized probability notation our ideal law on $(a,b,z)$ is their joint IQP law on $(b,s)$ with an independent uniform linear label $a$ and this change of coordinates. They also discuss a single fixed circuit. Neither the joint target nor a fixed circuit for the ideal law is claimed as new here.

[Dalzell et al. (2020)](https://arxiv.org/pdf/1805.05224v3) provide the earlier moment analysis for random cubic phases. Section 4 includes the low-order identities used for the detector calculation. The original classical comparison is withdrawn in §6. The two references identified by the reviewer are credited here for comparison and correction of scope.

The physical target differs from the adaptive resource constructions in [#1902](https://github.com/OpenRSI-Foundation/physics-commons/issues/1902) and [#4897](https://github.com/OpenRSI-Foundation/physics-commons/issues/4897). There is no graph selection between quantum layers. For the cubic ensemble see [Bremner, Montanaro and Shepherd](https://arxiv.org/abs/1504.07999). For related random-instance sampling and robust shallow sampling see [Miller, Sanders and Miyake](https://arxiv.org/abs/1703.11002), [Haferkamp et al.](https://arxiv.org/abs/1908.08069) and [Paletta et al.](https://arxiv.org/abs/2307.10729). The [local noisy relation separation](https://arxiv.org/abs/2312.09209) addresses a different classical class. The use of classical redundancy for terminal noise has a direct precedent in [Bremner, Montanaro and Shepherd](https://arxiv.org/abs/1610.01808). One-dimensional [depolarizing simulation](https://arxiv.org/abs/2609.39448) has different geometry and noise. The contribution here is the activity construction from unflagged relaxation, the triangular coefficient comparison, and the matching readout criterion for the joint sample. There is no claim of priority for noisy shallow sampling in general or tolerance to fresh depolarization after each gate.
