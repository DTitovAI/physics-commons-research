# The cost of locally placing a single excitation after preparing a quantum resource

**Local research draft · 12 December 2026 · PC-3083 · Partial lower bound**

[Physics Commons PC-3083](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3083) asks for exact deterministic preparation of $W_N=N^{-1/2}\sum_i |e_i\rangle$ in constant quantum depth on a square grid with linear workspace, allowing global classical control. Here $e_i$ has a single 1 at output $i$. The construction by [Buhrman et al., §4.2](https://arxiv.org/pdf/2307.14840#page=18) broadcasts an address, writes position flags, and erases the address. We give a lower bound for a class of protocols organized around such a stage. A binary address is not required by the theorem.

## 1. Exact scope and result

Condition on any positive-probability history just before writing the flags. Suppose the remaining pure resource $|\psi\rangle$ is prepared on $Q$ qubits from product inputs in $D$ layers, including any measurements and resets used so far. The resource may use the whole two-dimensional grid and unrestricted global classical feedforward during this stage. Count the output qubits in $Q$. Take elementary nearest-neighbor gates with at most two qubits and disjoint supports within each layer. A discarded measured qubit can be kept with a known pure state. For a mixed preparation one must first justify a pure refinement to which the hypotheses apply.

The **readout hypothesis** is as follows, for a horizontal radius $b\ge0$ in columns.

* For every output $i$ there is an effect $0\le E_i\le I$ on the strip of columns $[i-b,i+b]$ of the resource. Its expectation is the probability of a 1 at that output, which is positive.
* For outputs with disjoint strips, the joint probability of both 1's equals $\langle E_i E_j\rangle_\psi$ and is zero.

This holds, for example, for local decoders whose backward cones, including new classical signals, stay in these strips and whose randomness is local once the preparation record is fixed. Fresh product ancillas can be absorbed into the effects. Global erasure and phase corrections after writing the flags are allowed if they preserve the flag distribution. The argument even allows arbitrary computation within the vertical extent of a strip. The hypothesis concerns factorization of the joint effects, not statistical independence of the outcomes. The exact $W_N$ output gives probabilities $1/N$ and zero coincidences in every preparation branch whenever flag probabilities are preserved. The proof uses only positivity and zero coincidences, so it also applies to nonuniform single-excitation targets with full support.

Let $s=Q-\dim S$ be the stabilizer nullity of the resource, where $S$ is its group of Pauli stabilizers with eigenvalue $+1$, viewed as a binary vector space. Set $w=2b+1$, $M=N-w-1$, and suppose $M>0$. All logs are base two.

**Theorem.**

1. For $s=0$, $2DQ\ge M\log_2(M/w)$.
2. For arbitrary $s$, put $G_0=M-2sw$ and $K=w(2s+1)$. When $G_0\ge K$,
$$
 4DQ\ \ge\ G_0\,\log_2\!\left(\frac{1+G_0/K}{2}\right). \tag{1}
$$

In particular, at fixed $b,D$, stabilizer resources require $\Omega(N\log N)$ qubits. If $Q=O(N)$, every resource branch satisfying the hypotheses needs $s=\Omega(N)$. For $s=O(N^{1-\gamma})$ with fixed $\gamma>0$ and $b=O(1)$, the logarithmic overhead persists. These conclusions concern the resource **before** the local readout.

## 2. Two elementary budgets

For $j=1,\ldots,N-1$ let $A_j$ contain all columns through $j$, including any to the left of the output row segment. Write $R_j$ for the Schmidt rank across this cut and $r_j=\log_2 R_j$. With a transcript fixed, local operations on one side cannot increase Schmidt rank. A gate crossing the cut multiplies rank by at most four by expansion in a one-qubit operator basis. Each horizontal gate crosses at most one counted cut and there are at most $Q/2$ gates per layer. Thus
$$
 \sum_{j=1}^{N-1} r_j\le DQ . \tag{2}
$$
For a strip $C=(u,v]$ its marginal has rank at most $R_uR_v$. Indeed the complementary left and right subsystems have marginal ranks $R_u,R_v$, and the global state is pure.

Suppose a set of disjoint strips $C_i$ is in a state $\rho$ with each strip marginal flat on its support of rank at most $B_i$. First compress each $E_i$ to the support of its marginal. Compression preserves the single and disjoint-pair probabilities, since the joint state is supported on the product of the local supports. Let $P_i$ be the projector onto the positive eigenspace of the **compressed** effect. The product of two compressed effects has the same kernel as $P_iP_j$ on disjoint strips. Thus zero pairwise coincidences put the support of $\rho$ in all these kernels. The projectors commute, and at most one of them can register 1 on this support, so their expectations sum to at most one. Flatness gives $\operatorname{Tr}(\rho P_i)\ge 1/B_i$ whenever the original event has positive probability. Consequently
$$
 \sum_{i:\operatorname{Tr}\rho E_i>0} 1/B_i \ \le\ 1 . \tag{3}
$$
The order of compression and projection is essential.

For a stabilizer resource all marginals are flat on their supports. The Pauli expansion is a normalized sum of the stabilizers supported in the subsystem, proportional to their common eigenspace projector. Apply (3) to strips $(u,u+w]$ containing the central output $i=u+b+1$, for $1\le u\le M$. Group the starting cuts by residue modulo $w$ so the strips in each group are disjoint. This gives
$$
 \sum_{u=1}^M 2^{-(r_u+r_{u+w})}\le w .
$$
Jensen's inequality and (2) yield the first claim.

## 3. Controlling the nonstabilizer degrees of freedom

We give the algebra to specify exactly which parts of the low-nullity structure are used. In binary Pauli notation let $S^\perp$ be the space commuting with $S$, with orthogonality for the symplectic form. The space of logical Paulis $S^\perp/S$ has dimension $2s$. For a region $A$ define $L(A)$ to be the subspace of classes with a representative supported in $A$. The spaces $L(A_j)$ are nested. They change at most $2s$ times along the row.

**Interval lemma.** Suppose $A=A_a$, $B=(a,c]$ and $L(A)=L(A_c)$. Then the marginal on $B$ is a mixture of at most $R_a$ normalized stabilizer projectors. This counts only components of positive weight.

Indeed, consider all Pauli labels supported on $B$ commuting with $S$. Their classes can each be represented on $A$ by hypothesis. Any two of them commute, since one can move the first to $A$ without changing their symplectic pairing. Their subgroup is therefore abelian. All Pauli coefficients of the $B$ marginal outside this subgroup vanish by anticommutation with a stabilizer. Consequently the marginal is scalar on each joint eigenspace of the subgroup and is a mixture of the stated projectors.

To count the sectors, first impose the stabilizers supported on $B$, whose eigenvalues are fixed. For each independent remaining generator $P_B$ take a corresponding representative $P_A$ on $A$, with sign chosen so $P_AP_B\in S$. The representatives on $A$ commute by the same symplectic argument. Their joint outcomes must agree with those of their partners on $B$. Each populated sector on $B$ thus uses a distinct orthogonal sector of the marginal on $A$, whose rank is $R_a$. This proves the lemma.

For any disjoint readout strips within this interval, apply (3) in each sector separately. Pairwise zeros survive a positive mixture, and every positive single event occurs in at least one sector. In each sector the strip marginals are flat, by partial trace of a stabilizer projector, and their supports are contained in the full marginal supports. Hence
$$
 \sum_{i} 2^{-(r_{u_i}+r_{v_i})}\le 2^{r_a},\qquad C_i=(u_i,v_i].\tag{4}
$$
This is where the bound uses both the dimension of the boundary and the number of distinguishable sectors. A general low-rank marginal alone need not obey (3).

## 4. Summation and consequences

Among the $M$ starting cuts discard those for which $L(A_u)\ne L(A_{u+w})$. At most $2sw$ are discarded since each change affects at most $w$ starts. Group the remaining $G\ge G_0$ starts by residue modulo $w$ and by the common subspace. There are at most $K$ groups.

In one group of size $m>0$ order the starts $u_1<\cdots<u_m$ and let $v_i=u_i+w$, $x_i=r_{u_i}+r_{v_i}$. For every suffix beginning at $k$ the interval $(u_k,v_m]$ satisfies the interval lemma by nesting. By (4),
$$
 \sum_{1\le k\le i\le m}2^{-r_{u_k}-x_i}\le m.
$$
There are $m(m+1)/2$ terms. Jensen gives a lower bound of $\log_2((m+1)/2)$ on their average exponent $r_{u_k}+x_i$. The sum of the exponents is at most $(m+1)\sum_i x_i$, since $r_{u_i}$ appears $m+1$ times and $r_{v_i}$ appears $i$ times counting their roles separately. Thus
$$
 \sum_i x_i\ge \tfrac m2\log_2((m+1)/2).
$$
Sum over groups, pad with empty groups, and apply convexity of $z\log_2((z+1)/2)$ on $z\ge0$. The left side summed over groups is at most $2DQ$ by (2). This gives (1) with $G$ in place of $G_0$. The expression increases for $G\ge K$, proving (1).

For fixed $b,D$ and $Q/N$ bounded, even a subsequence with $s/N\to0$ would force $G_0/N\to1$ and $G_0/K\to\infty$, a contradiction. In particular, preparing the resource from stabilizer inputs by Clifford operations, Pauli measurements, classical control and $o(N)$ arbitrary one- or two-qubit gates is insufficient in this architecture at linear cost. Each arbitrary gate on $k$ qubits can destroy at most $2k$ independent stabilizers by keeping the subgroup trivial on those qubits. Conditioning on a nonzero Pauli measurement outcome preserves the dimension or increases it, replacing one anticommuting generator if needed. A measured qubit may be reset by a conditional Pauli. Nonstabilizer input qubits must be counted separately for this corollary.

## 5. Comparison and remaining question

For $N=2^m$, $m$ horizontal GHZ registers can give a coherent copy of a uniform address in every column. An equality test in each column followed by erasing the address writes one excitation. That intermediate resource has $R_j=N$ at every interior cut, consistent with the logarithmic cost. The bound makes no assumption about the complexity of an individual column decoder. It does not certify any particular circuit layout.

The unrestricted question allows new global classical traffic during readout, and arbitrary product inputs or an intermediate state with extensive nullity. Neither case is excluded in general. In particular the argument cannot simply be applied to the last layer of a general adaptive circuit and then propagated backwards through global corrections. It also requires exact zero coincidences.

**Background.** [Beverland, Campbell, Howard and Kliuchnikov](https://arxiv.org/abs/1904.01124) introduced stabilizer nullity. [Cao, Cheng and Zhou](https://arxiv.org/abs/2510.06318) describe the stabilizer and logical contributions to subsystem spectra. The interval count and its application to local flags are derived above. The earlier [PC-3082 single-excitation calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/374) concerns continuous-time interactions. Its time bound does not apply to this grid problem.
