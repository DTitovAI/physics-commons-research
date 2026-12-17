# Uniform finite entry into the stabilizer polytope

A lemma for [the sampling result](proof.md) which also holds for states outside the PPT Pauli output set. We use the ordinary odd qubit convolution of [Bu, Gu and Jaffe](https://arxiv.org/abs/2306.09292), especially Propositions 10, 13 and 14 and Theorem 19. Their central limit estimate (30) is an approximation in terms of a state-dependent magic gap. The statement below concerns exact membership, uniformly over different inputs and arbitrarily small syndrome probabilities.

Write $\mathrm{STAB}_n$ for the convex hull of pure stabilizer projectors. On $t$ independent $n$-qubit registers, $t$ odd, keep the algebra
$$
 X_j\longmapsto X_j^{\otimes t},\qquad Z_j\longmapsto Z_j^{\otimes t}.
$$
Identify its state on $n$ qubits with $C_t(\rho_1,\ldots,\rho_t)$. This is a Clifford decoding and a partial trace, by symplectic extension. For Hermitian $P=i^{u\cdot v}X^u Z^v$ its coefficient is
$$
 \langle P\rangle_{C_t}=(-1)^{(t-1)u\cdot v/2}\prod_i\langle P\rangle_i. \tag{1}
$$
The dot in the power of $i$ is the integer dot product.

**Theorem.** For $n\ge1$, odd $t\ge 32768(n+1)^4$, one has $C_t\in\mathrm{STAB}_n$ for **every** product of input states. This sufficient bound is deliberately conservative.

Two reductions will be used. Independent Pauli corrections and a common Clifford on the inputs induce a Clifford on the retained algebra, by their action on its generators. Also, if an odd sublist already has a stabilizer mixture as output, so does the whole list. Each extra pair contributes the commuting $X_jX_j,Z_jZ_j$ bits. Their joint spectral distribution multiplies the Pauli moments by random character signs, i.e. adds Pauli noise. This includes the sign in (1).

## 1. Separating nearly deterministic coordinates

Put $R=n+1$, $\alpha=1/(2R)$ and $\delta=1/(128R^2)$. Initially retain every register. At each step consider its normalized state on the remaining qubits conditional on all previously chosen bits being zero in that register. If there is a nonidentity Pauli whose absolute expectation is at least $1-\delta$ in at least a fraction $1-\alpha$ of these states, retain only those good registers. By a common Clifford on remaining wires take that Pauli to the next $Z$, with individual Pauli sign corrections making zero likely. Continue on the zero outcome. This is an analysis of the input matrices, with no physical postselection. Stop when no such Pauli exists or the wires run out.

After $h\le n$ steps trim at most one more register to have odd size $L$. Since $(1-\alpha)^h\ge1-h\alpha\ge1/2+1/(2R)$,
$$
 L\ge t/2\ge 16384 R^4.
$$
In these coordinates each retained input has a syndrome distribution $p_i$ on $\mathbb F_2^h$ with
$$
 p_i(0)\ge1-\beta,\qquad \beta=1/(256R),
$$
by the conditional union bound $h\delta/2\le\beta$. Every nonidentity Pauli on the remaining $n-h$ qubits has magnitude at most $1-\delta$ in at least $L/(4R)$ of the **zero-syndrome** conditional states, by the stopping test and the possible last deletion. For $h=n$ this condition is empty. It suffices to prove the theorem on this retained sublist after the indicated Clifford and Pauli changes.

## 2. Relative bounds in every syndrome sector

Write $p_s$ for the probability that independent syndrome draws $y_i$ sum to $s$ over $\mathbb F_2$. By the retained $Z$ generators this is the output syndrome law. Let $\eta=2^{-2R-2}$.

First, given **any** $s$ of positive probability, the conditional probability of more than $L/(8R)$ nonzero draws is at most
$$
 (L+1)^h\,2^{-L/(32R)} . \tag{2}
$$
Indeed any word with sum $s$ has a subset $I$ of at most $h$ indices with the same sum, by extracting a basis. Keep just those entries and fill the others with zeros. For fixed $I$ the sum of the compressed word weights is at most $p_s$. Outside $I$ there must have been at least $L/(16R)$ nonzero entries. Relative to zeros the sum of the odds for the nonzero choices at each place is at most $q=\beta/(1-\beta)\le1/(255R)$. Weight each nonzero choice by two, then remove this weight to get the bound $2^{-L/(16R)}(1+2q)^L\le 2^{-L/(32R)}$. There are at most $(L+1)^h$ choices for $I$. All sums used as upper bounds have nonnegative terms.

The conditional logical output in the diagonal syndrome block is a mixture, over the words with this sum, of the odd convolutions of their normalized conditional logical inputs. This follows by expanding the syndrome projector in the computational basis and applying (1) to the other wires. Outside the event (2) each nontrivial logical Pauli still has at least $L/(8R)$ small factors. Hence every such normalized coefficient has modulus bounded by
$$
 \exp(-L/(1024R^3))+(L+1)^h 2^{-L/(32R)}\ \le\ \eta. \tag{3}
$$

## 3. Off-diagonal blocks and the parity correction

For $x\ne0$ every matrix entry coupling syndrome $s$ to $s+x$ is bounded by
$$
 B_{s,x}=\sum_{\oplus y_i=s}\prod_i\sqrt{p_i(y_i)p_i(y_i+x)}. \tag{4}
$$
Indeed the output matrix unit between computational words $u$ and $u+v$ lifts to the sum of input matrix units between tuples of XOR $u$ and the same tuples translated by $v$ at **each** position. This is the lift of a diagonal projector times $X^v$. Apply positivity to each scalar entry, drop the logical XOR restriction in the absolute sum, and use Cauchy-Schwarz on the logical labels at each site. We need $B_{s,x}\le\eta p_s$, even if $p_{s+x}$ is much larger than $p_s$. A symmetric absolute bound alone is insufficient.

Choose $I$ as in Section 2. The word supported on $I$ with entries $y_i$ represents $s$. A second word using $y_i+x$ on $I$ represents $s$ if $|I|$ is even. If it is odd, choose a nonempty zero-sum subset $D$ of the complement of size at most $h+1$. It exists by dependence of $h+1$ labels. On $D$ append the labels $y_i$ to the second word, changing exactly **one** to $y_i+x$. This adds $x$ and corrects the parity. Take $D$ empty in the even case. Fill all unused positions in each word with zero.

For a fixed choice of $I,D$ and the changed position, sum (4) on $I\cup D$ with just these representation conditions retained. Under the square root put the first word's factors on $I$ and the unused partners on $D$ on one side of Cauchy-Schwarz, and the second word's factors on $I\cup D$ on the other. The first squared sum is at most $p_s(1-\beta)^{-(L-|I|)}$ since the unused partners sum to one on $D$. The second is at most $p_s(1-\beta)^{-(L-|I|-|D|)}$ since the shifted labels are bijective coordinatewise and that word has XOR $s$. For an index outside the union, summing both paired factors costs at most
$$
 \sum_y\sqrt{p_i(y)p_i(y+x)}\le 2\sqrt\beta+\beta
$$
by separating $0,x$ and using Cauchy-Schwarz for the rest. Thus
$$
 B_{s,x}\le p_s(L+1)^{2h+2}(1-\beta)^{-L}
 (2\sqrt\beta+\beta)^{L-2h-1}\le p_s\eta. \tag{5}
$$
The count allows padded lists for $I,D$ and one position or an empty choice. We have only enlarged positive sums. If $p_s=0$ the entire row already vanishes.

For explicit slack in (3),(5), use
$(2R+2)\log_2(L+1)\le L/(64R)$ for $L\ge16384R^4$. The ratio $\log(L+1)/L$ decreases, and at the endpoint use $\log_2(L+1)\le15+4R$. Thus (3) is at most $2^{-16R}+2^{-L/(64R)}$. In (5) use $2\sqrt\beta+\beta\le1/4$, $(1-\beta)^{-1}\le2$ to get at most $2^{-L+4h+2+L/(64R)}$ after dividing by $p_s$.

## 4. Exact membership

Put $d=2^{n-h}$. In sector $s$ the diagonal entries are at least $p_s(1/d-\eta)$, and each within-sector off-diagonal entry is at most $p_s\eta$ in modulus by (3) and the Pauli expansion (at most $d$ terms for a fixed bit difference, with normalization $1/d$). Equation (5) gives the same absolute row bound between sectors. Hence each diagonal covers the sum of the absolute real **and** absolute imaginary parts of every other entry in its row, since
$$
 1/d-\eta\ \ge\ 2(2^n-1)\eta .
$$
For each unordered pair of computational basis vectors, pay the real and imaginary entries separately using projectors onto their equal superpositions with relative phases $\pm1,\pm i$. The weight for each part is twice its magnitude. These are stabilizer states by an affine binary change of coordinates. The diagonal remainder is nonnegative, paid by computational projectors. Trace one normalizes the weights. Undo the Clifford and restore the discarded pairs. This proves the theorem. $\square$
