# A sharp copy bound for Majorana estimation under sparse conjugation, including extensive non-Gaussian measurements

Denis Titov · Independent researcher · [Physics Commons PC-90300](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90300)

## 1. Claim

Use the two calibrated systems of $2n$ Majoranas on $n$ qubits each. Write $C_g$ for the product of one quadratic observable $i a_j a_k$ and one $i b_\ell b_m$. These are signed global quartic words when a parity prefix is attached to the second system, since the prefix cancels. Use the resulting standard Majorana Pauli frame. The target is simultaneous error $1/8$ with probability at least $2/3$ on every state, one incoming copy per round, unlimited adaptive classical storage and a persistent quantum register.

For a single Kraus branch $M$ mapping memory and fresh copy to the new memory let $W$ be the subspace of the fresh system spanned by the adjoints of its source rows, with both memory indices varying. Equivalently $W$ is the smallest space for which $M=M(I\otimes\Pi_W)$. At every history assume a Kraus refinement with each nonzero branch satisfying either of the following conditions. The type and all the choices can vary with the branch.

* **Sparse conjugation.** $W\subseteq U\mathcal C$ where $\mathcal C$ is a Pauli stabilizer code encoding at most $h$ qubits. For **each target** $C_g$, the Hermitian operator $U^\dagger C_g U$ has at most $L$ nonzero coefficients in the Hermitian Pauli basis. $U$ is a source unitary. There is no constraint on the spatial extent, Pauli weight or size of the coefficients.
* **Gaussian option of Zhang and Cui.** $W$ lies in a code encoding at most $h$ qubits obtained by fixing disjoint mode parities after an arbitrary real orthogonal change of the global Majoranas.

Let $N$ be the worst-case number of copies. For integers $1\le L\le\sqrt n$ one has
$$
 \boxed{\quad N=\Omega\left(\frac{n^4\log(1+\lfloor\sqrt n/L\rfloor)}
                           {2^{L-1}(n^2+h^4)}\right).\quad}             \tag{1}
$$
In particular, for bounded $L$, $0\le k\le2n$ persistent qubits and $h=2k$, the optimal rate in this class is
$$
                  \Theta_L\left(\frac{n^4\log n}{n^2+k^4}\right).      \tag{2}
$$
The same holds for $2k\le h\le C(\sqrt n+k)$ with constants depending also on $C$. At the requested memory dimension $K=n^3$ use $k=\lceil3\log_2 n\rceil$ for a lower bound. With $h=O(\sqrt n)$ the bound is $\Omega(n^2\log n)$ at fixed $L$, and still $\Omega(n^2)$ when $2^{L-1}=O(\log n)$. The matching upper bound at this memory uses no quantum memory.

[Prior #3180](https://github.com/OpenRSI-Foundation/physics-commons/issues/3180) treats Pauli codes. [Zhang and Cui #3183](https://github.com/OpenRSI-Foundation/physics-commons/issues/3183) add the Gaussian option. We retain both by allowing $U=I$ and the second branch type. The change here is a phase-selection lemma that permits an extensive change of the source support outside both classes. Section 6 proves strict separation. The condition is substantive and the unrestricted question remains open.

## 2. A phase-selection lemma

All Pauli representatives are Hermitian, with phases ignored when taking binary commutation ranks. Suppose a family $Q_g$ of Hermitian operators commutes or anticommutes pairwise. For each $g$ choose **any** Pauli $P_g$ appearing in $Q_g$, with its sign making the corresponding coefficient positive. If each $Q_g$ has at most $L$ terms, there is a subfamily of size at least $2^{1-L}$ times the original size on which all pairwise commutation signs agree between $Q$ and $P$.

To see this, use the normalized Hilbert–Schmidt inner product and expand $X_g=P_gQ_g$. The identity coefficient is positive. Every other coefficient lies on the real or imaginary axis, as multiplication by $P_g$ permutes Pauli labels up to fourth roots of unity. Assign a fair independent sign to each real and each imaginary axis of each nonidentity Pauli coordinate, **once for all rows**. Retain a row when all its nonzero coordinates other than the identity match the assigned signs on their axes. The expected fraction retained is at least $2^{1-L}$. Any two retained rows have strictly positive real inner product part, because all contributions to that part are nonnegative and the identity contributes strictly.

On the other hand the inner product is proportional to
$\operatorname{Tr}(Q_g P_g P_j Q_j)$. Its complex conjugate is $\operatorname{Tr}(Q_j P_j P_g Q_g)$. By cyclicity and swapping the two $P$ factors and the two $Q$ factors, these traces differ by the product of the two commutation signs. Disagreement would give real part zero. This proves the lemma even for arbitrarily small selected coefficients.

## 3. Sparse branches on a deletion graph

Use the signed deletion graph of [Tao and Shen, §6](https://arxiv.org/abs/2612.21355) with a smaller base size
$$
 q=\lfloor\sqrt n/L\rfloor,\qquad r=n-q,\qquad \theta=3/8.
$$
Take $n\ge4$. A base $B$ is a set of $q$ signed targets with mutually disjoint Majorana positions. An extension adds one target $g$ on unused positions, with either sign $z$. The states are
$$
 \rho_B=2^{-2n}\prod_{e\in B}(I+\theta z_e C_e),\qquad
 \rho_V=\rho_B(I+\theta z C_g).
$$
Disjoint words commute. Nonempty products are traceless and products of two or more have degree at least eight, so these are strictly positive states with the prescribed signed means and all remaining target means zero. There are $m=[r(2r-1)]^2$ unsigned extensions per base and $q+1$ bases per extension.

Fix the base and one sparse branch. A necessary condition for a nonzero compressed signal after weighting by the base is
$$
               \Pi_W\rho_B C_g\Pi_W\ne0.                               \tag{3}
$$
In the conjugated frame put $Q_g=U^\dagger C_g U$. Expand $U^\dagger\rho_B C_g U$ in products of Pauli terms. When (3) holds, at least one product has nonzero compression to $\mathcal C$. Choose its free representative $P_g$ from $Q_g$. The complete product commutes with every stabilizer check, since anticommuting with a check gives zero compression.

Let $H$ be the binary subspace of check labels and $R$ the span of Pauli labels in all occupied $Q_e$. Then $\dim R\le Lq$, and all chosen free Pauli labels lie in $H^\perp+R$ for the symplectic form. The rank on $H^\perp$ is at most $2h$, since its radical is $H$ and the ambient symplectic dimension is $4n$. Extending a basis by $\dim R$ vectors adds at most $2\dim R$ to the rank, one row and one column per vector. The commutation matrix of the $P_g$ thus has binary rank at most $2h+2Lq$.

Apply §2 to these selected representatives. On a fraction at least $2^{1-L}$, the intersection-parity matrix of the original four-subsets has rank at most $2h+2Lq$. Indeed conjugation preserves commutation, and the bit for two even Majorana words is their intersection size modulo two. Leaving $q$ of order $\sqrt n/L$ retains a logarithmic terminal cost at fixed $L$ while keeping this added rank at most $2\sqrt n$.

For completeness, the counting argument of [#3180, §3](https://github.com/OpenRSI-Foundation/physics-commons/issues/3180) gives $O(t^2+p^4)$ four-subsets of $t$ positions for an intersection-parity matrix of rank at most $p$. Take a spanning set of rows and their union of at most $4p$ marked positions. Sets with the same trace on the marks give identical columns, hence have even mutual intersections. For a fixed trace of size $j$ count tails:

* For $j=0$ distinct tails intersect in zero or two points. The polynomials $(v\cdot x)(v\cdot x-2)$ for their incidence vectors $v$ are diagonal and nonzero on their own vectors. Multilinearizing on binary inputs gives dimension at most $1+t+\binom t2$.
* For $j=1$ distinct triples intersect in one point. Their real Gram matrix is twice the identity plus the all-ones matrix, giving at most $t$ tails.
* For $j=2$ distinct pairs are disjoint. For $j=3,4$ there is at most one tail.

Sum over at most $\binom{4p}{j}$ traces of size $j$ and use $tp^2\le(t^2+p^4)/2$. Taking $t=4r$ and $p=2h+2Lq$ yields the per-branch upper bound
$$
             \#\{g\text{ satisfying (3)}\}\le C_0\,2^{L-1}(n^2+h^4).    \tag{4}
$$
The selection used no common support or choice of phases across different branches.
## 4. The combined channel bound

We detail the hidden-record argument from [Zhang and Cui, §§3–5](https://github.com/DelicateNorman/pc-90300/blob/5d1d60529c4a4c44a5d78ad5e6ec262094bf666a/submission/proof.md) since the two branch types use different source factorizations. Fix an original history, base and extension. On each branch choose maps $T$ so its two completely positive updates on incoming memory $\sigma$ are sums of terms
$$
             T(\sigma\otimes I)T^\dagger,\qquad
             T(\sigma\otimes(I+\theta zG_g))T^\dagger .
$$
The maps $T$ are independent of the extension. Write $P$ for the projection onto their respective source row spaces.

* On a sparse branch use $T=M(I\otimes\sqrt{\rho_B})$, $G_g=C_g$. Its row space is $\sqrt{\rho_B}W$. Hence $P G_g P$ vanishes unless (3) holds. Each term has operator norm at most one.
* On a Gaussian branch order the occupied mode pairs first. This diagonalizes the occupied bilinears, with the parity prefix cancelling for the free even words. The base is a mixture over the occupied strings $b$ with probabilities $p_b$ and maximally mixed free state in dimension $D=2^{2r}$. Use one $T$ per $b$ by inserting the ket $|b\rangle$ in the source input of $M$ and multiplying by $\sqrt{p_b/D}$. Here $G_g$ is the free quartic word.

For the Gaussian branch, conditioning on those bits leaves the row space contained in a Gaussian code on $2r$ modes with at most $h$ logical qubits, or zero. To recall the argument, $s$ fixed pair parities give $s$ independent linear annihilators $c(u)=\sum u_i c_i$ in the global Majoranas with totally isotropic complex coefficient space for the bilinear dot product. An orthonormal basis in the Hermitian metric gives orthogonal real and imaginary parts of length $1/\sqrt2$, recovering the pair description. For the first conditioned bit take a nonzero two-coordinate null vector $v$ with $\langle b_1|c(v)=0$. Impose $u\cdot v=0$ on the annihilators, losing at most one dimension. The first-pair part is now proportional to $v$ and can be deleted, since the remaining prefix evaluates to a sign. Deletion is injective on this restriction for a nonzero image, since having $v$ among the ket annihilators would force the opposite bit. This proves the assertion by iteration.

For a unit vector $w$ in this conditional row space, enlarge $P$ to the containing code projector and sum over all free quartics. This sum of squares is invariant under real orthogonal changes of generators by orthogonality of the fourth exterior power. In the basis with $\ell\le h$ logical modes and $s=2r-\ell$ fixed modes, only words meeting every fixed pair in zero or two positions survive. Thus by the identity of Zhang and Cui, Eq. (5a), the enlarged sum is
$$
                 \binom s2+s\binom{2\ell}2+\binom{2\ell}4
                   =O(n^2+h^4).
$$
In both types, for every map $T$ and unit vector in its source row space,
$$
                 \sum_g\|P G_g w\|^2\le B_* = C_1\,2^{L-1}(n^2+h^4).  \tag{5}
$$

For each comparison separately, diagonalize $P G_g P$ on its support space $P$ with basis $v_i$ and eigenvalues $\lambda_i$ including zeros. Refine a term into Kraus operators $T(I\otimes|v_i\rangle)$, with the extension weights multiplied by $1+\theta z\lambda_i$. Along a common refined path the normalized conditional memories coincide by induction. The receiver uses only its original record. A final readout has identical conditional probabilities on that path.

At a given node the likelihood multiplier has base mean one by normalization, and
$-\log(1+x)\le-x+x^2/[2(1-\theta)]$ for $|x|\le\theta$. Hence the conditional classical relative entropy on the enlarged record is at most
$$
 \frac{\theta^2}{2(1-\theta)}
       \sum_T \operatorname{Tr}\!\left[T(\sigma\otimes P G_g P G_g P)T^\dagger\right].
$$
This is linear in the incoming memory. Sum first over hidden paths reaching a fixed original history, with their base probabilities. The resulting conditional $\sigma$ is exactly the original base memory there, independent of $g,z$, even though the refined paths can depend on them. Now average over extensions using (5) in operator form on $P$. The branch masses $\operatorname{Tr}T(\sigma\otimes I)T^\dagger$ sum to one. The chain rule and forgetting hidden indices give for the final decoded laws
$$
         \mathbb E_{B\sim V} D(P_B\|P_V)
              \le N\,\frac{\theta^2 B_*}{2(1-\theta)m}.
$$
Stopped paths may simply end early. For general measurable outcome spaces use Kraus densities against the trace of the Choi measure and measurable refinements. Eigenbases can be selected measurably by ordering eigenvalues and orthogonalizing projected coordinate vectors. The split into types can be made measurably, since the Gaussian containment test projects a closed constraint over compact orthogonal matrices with finitely many choices of fixed modes and signs. Sums then stand for integrals.

Under the base the event of decoding that base has probability at least $2/3$, by thresholding the estimates at $\theta/2$ and reading the signs. At an extension the probabilities of declaring the different neighboring bases sum to at most $1/3$. Binary data processing and convexity of the negative logarithm therefore yield
$$
      \mathbb E_{B\sim V} D(P_B\|P_V)
        \ge\tfrac23\log(3(q+1))-H_2(1/3)
        \ge\tfrac23\log(q+1).
$$
Here edges are uniform, entropy is in nats, and $m=\Theta(n^4)$. This proves (1).

## 5. Matching upper bound

We rely on the existing upper bound of [#3180, §§5–6](https://github.com/OpenRSI-Foundation/physics-commons/issues/3180) and [#3183](https://github.com/OpenRSI-Foundation/physics-commons/issues/3183), which fits the Pauli option with $U=I$. In brief, pairs of perfect matchings on the two sides give $(2n-1)^2$ commuting groups, each needing $O(\log n)$ fresh copies by concentration. For $k\ge4$, also partition the modes into blocks of size at most $\lfloor k/4\rfloor$ and use all unions of up to four blocks. Every word belongs to a union, which is moved to the front by fermionic swaps. Bell measurements of two reduced copies estimate squared means, storing the first copy on the union. At fixed accuracy drop words with estimated square below $1/128$ after estimating to $1/512$. Retained words have bounded anticommuting clique number since their squared means are at least $3/512$ on the good event. The bounded-degree fractional coloring result of [King et al., Lemma 9 and Theorem 10](https://arxiv.org/abs/2404.19211) gives commuting samples with constant inclusion probability for signed estimation. The procedure can abort if the required coloring fails. Concentration and a union bound cost $O(\log n)$ copies per union. These stabilizer operations have a Kraus refinement with source rows in codes encoding at most $2k$ qubits by the stabilizer Choi vector argument of #3180. The smaller of the two bounds gives (2).

## 6. Strict enlargement and a limit of the method

Let $n$ be even and group the $2n$ modes into $n/2$ consecutive blocks of four. In occupation qubits set
$$
           U=\bigotimes_{\rm blocks}\exp(i\pi X^{\otimes4}/6).
$$
Measure in the basis of $U$ applied to computational strings. Every quartic word has at most four bit flips. On blocks with no flips it could still have $Z$ factors. For a block containing no Majorana endpoint, each Jordan–Wigner prefix covers either the whole block or none of it, so its restriction is identity or four $Z$ factors. These commute with the block rotation. Only blocks containing endpoints can double the Pauli list. Thus $L\le16$ and $h=0$.

Each basis vector on each block has two complementary strings with unequal nonzero moduli $\sqrt3/2,1/2$. A Pauli stabilizing that vector must preserve both strings individually in modulus, so it has no flips and has even $Z$ weight. Across blocks a product Pauli fixing a product ray must fix every factor ray. The stabilizer rank **of the check group** is therefore exactly three per block. A containing Pauli code needs at least $n/2$ logical qubits.

The real antisymmetric covariance matrix with off-diagonal entries $\langle i c_i c_j\rangle$ has singular values all $1/2$. A bilinear on different modes flips two bits, which cannot connect strings in the support, while the same-mode pairs have expectation of modulus $1/2$. No rotated pair parity is deterministic, so a containing Gaussian code requires all $2n$ logical qubits. Refining the rank-one projective effects cannot change their source lines. Hence even outcome-dependent switching between the two old types cannot include this measurement at sublinear width.

Finally, a small memory alone places no useful uniform bound of this kind on sparse visibility. As in #3180 §7, on the free modes take the vacuum plus the two-particle basis vectors confined to either side, a subspace of dimension $1+2\binom r2$. Every free target maps some vector of this space to another up to phase. A projection onto this space followed by storage and the complementary outcomes is allowed at dimension $n^3$. It has a branch with every free target visible. This defeats the sparse count at bounded $L$ and small $h$, without yielding a fast estimator. Bounding the total information of general dense branches is the remaining issue.
