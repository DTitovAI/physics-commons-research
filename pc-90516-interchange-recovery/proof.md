# Recovering the ordinary Laplacian, and hence triangles, from interchange eigenvalues

Denis Titov · [PC-90516](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90516)

## 1. Claims

All graphs are finite, simple, undirected and unweighted. The data are the **unlabelled** multiset of eigenvalues of the sum $A_G$ of the allowed transpositions in the regular representation of $S_n$, including multiplicities. No sector labels, eigenvectors, weights or smaller graphs are supplied. Write $L_G$ for the ordinary graph Laplacian and $0=\lambda_1\le\cdots\le\lambda_n$ for its eigenvalues.

If $G$ satisfies any one of the following sufficient conditions, **every** interchange-cospectral graph $H$ on the same number of vertices has the same ordinary Laplacian spectrum and the same triangle count as $G$.

1. $G$ is connected of prime order. One may also add any number of isolated vertices to such a graph.
2. $G$ is connected, $n=p^a$ for a prime $p$, and each positive Laplacian eigenvalue has multiplicity less than $p$ **or** $\lambda_2\ge n/p$. The two tests are alternatives.
3. $n\ge4$ is arbitrary and $\lambda_2\ge n/2+1$. A more general sufficient test using the observed multiplicities alone is given in Section 5.

Without either extra test in case 2, we still obtain a canonical compressed spectrum and a congruence for triangle counts. The full question of [Shapiro, Question 4](https://arxiv.org/abs/2610.14373v1) remains open here for unrestricted graphs. These results use the whole spectral measure. [Submission 4436](https://github.com/OpenRSI-Foundation/physics-commons/issues/4436) treats the distinct finite-moment question.

## 2. Translation to positive energies and the last step

Write $m=|E(G)|$, $P=\sum_v\binom{\deg v}{2}$, and $T$ for the number of triangles. From the spectrum read $m=\max\operatorname{spec} A_G$ (constant eigenvector and row-sum bound). Work with the nonnegative interchange generator
$$
 \mathcal L_G=mI-A_G=\sum_{e\in E(G)}(I-R_e)
$$
where $R_e$ denotes a swap. Let $b_E$ be the observed multiplicity at energy $E$. If the connected component sizes are $n_i$, then $b_0=n!/\prod_i n_i!$. Each kernel vector is invariant under every generating swap by positivity, and swaps along a connected graph generate all permutations of its vertices. This also detects connectedness.

Once the ordinary Laplacian spectrum is known,
$$
 P=\tfrac12\Big(\sum_i\lambda_i^2-4m\Big),\qquad
 12T=W_4-m-6\binom m2+2P,\qquad W_4=\operatorname{tr}(A_G^4)/n!.
$$
Indeed $\operatorname{tr}L_G^2=\sum_v\deg(v)^2+2m$. For the fourth moment sum the squared coefficients of the two-step group-algebra walk. The identity contributes $m^2$, each disjoint edge pair contributes 4, each adjacent pair gives two oriented three-cycles of coefficient one before collisions. A triangle combines three occurrences of each orientation, adding $2(3^2-3)=12$. Thus $W_4=m^2+4(\binom m2-P)+2P+12T$, in agreement with Shapiro.

## 3. What the regular multiplicities reveal at prime-power order

Let $X^t$ be formal monomials with real nonnegative exponents, multiplied by adding exponents. Only finite sums occur. For $n=p^a$ with $a\ge1$ we claim the coefficientwise identity
$$
 \boxed{\ \sum_E b_E X^E\ =\ \prod_{i=2}^n(1-X^{\lambda_i})\quad\text{over }\mathbb F_p.\ } \tag{1}
$$

**An exact trace before reduction.** Realize the generator by right multiplication in the group algebra, and let $C$ be commuting left multiplication by an $n$-cycle $c$. For a real polynomial $f$, expand $f(\mathcal L_G)$ as right multiplication by $\sum_g a_g g$. In the permutation basis,
$$
 \operatorname{tr}(C f(\mathcal L_G))=n\sum_{g\text{ an }n\text{-cycle}}a_g.
$$
Indeed $c\sigma g=\sigma$ has solutions only for $g$ conjugate to $c^{-1}$ and then has $n$ solutions. On the standard zero-sum space $V$, let $\rho$ denote the action of permutations. The class function $\det(I-\rho(g))$ has exactly the same values, $n$ on an $n$-cycle and zero otherwise. The dimension of the fixed space on $V$ is the number of cycles minus one, and for a full cycle evaluate $(x^n-1)/(x-1)$ at one. Expand the determinant as the alternating sum of exterior characters and use linearity in $a_g$.

For a single transposition, $\rho(e)$ is a reflection. In a basis diagonalizing it, an exterior basis vector uses the negative line either once or zero times. Therefore $I-\bigwedge^k\rho(e)$ equals the **additive** action of $I-\rho(e)$ on the $k$ slots. Sum over edges, then diagonalize $L_G|_V$. The eigenvalues on the $k$-th exterior power are the sums of $k$ distinct indexed entries from $\lambda_2,\ldots,\lambda_n$. In particular
$$
 \operatorname{tr}(C f(\mathcal L_G))=
 \sum_{S\subseteq\{2,\ldots,n\}}(-1)^{|S|} f\left(\sum_{i\in S}\lambda_i\right).
$$
This is the full-cycle identity underlying [Alon and Kozma, Theorem 1](https://arxiv.org/abs/1009.3723). The additional step below extracts information from the untwisted spectrum.

Take $f$ to be one at an energy $E$ and zero at all other distinct values in the union of regular energies and subset sums. Polynomial interpolation suffices. The left side is the trace of $C$ on the $E$-eigenspace, zero if absent. The right side is the integer coefficient of $X^E$ in the product. The eigenvalues of $C$ on this space are $p^a$-th roots of unity. In $\mathbb Z[\zeta_{p^a}]$ reduction by $\zeta_{p^a}\mapsto1$ into $\mathbb F_p$ is well defined since the cyclotomic polynomial has value $p$ at one. Hence the integer trace is congruent to its dimension $b_E$. This proves (1), with collisions included. The only supplied quantities in its left side are the ordinary regular eigenvalues with multiplicity.

## 4. Inverting (1) and accounting for carries

Assume connectedness, so the exponents in the factors are positive. Replace $p$ copies of any exponent $u$ by one copy of $pu$ as often as possible. This preserves the product by the Frobenius identity, and decreases the length by $p-1$ at each step. The resulting multiset with multiplicities in $[0,p-1]$ is uniquely determined by (1). For a nonempty reduced multiset the smallest positive monomial in the product has exponent equal to the smallest remaining entry and coefficient the negative of its multiplicity modulo $p$. Read this multiplicity in $\{1,\ldots,p-1\}$ and cancel those factors. Finite formal sums with real nonnegative exponents have no zero divisors, as seen from the smallest term. Exact division here can also be performed from the largest term by ordinary subtraction of multiples, since a finite quotient exists. Repeat until the product is one.

* For $n=p$ the length $n-1$ forbids all carries. More generally, if reduction yields length $n-1$, **no** preimage of length $n-1$ could have used a carry. This proves the multiplicity test without imposing it on a competitor.
* For a prime core of size $p$ and isolates, $n!/b_0=p!$. The product of the component factorials forces a component of size at least $p$ because $p$ is prime, none larger, and all others trivial. The regular representation restricted to that subgroup consists of $b_0$ copies of its regular representation. Divide all multiplicities by $b_0$ and apply the prime result.
* In the prime-power case, the least positive interchange energy equals $\lambda_2$ by [Caputo, Liggett and Richthammer](https://arxiv.org/abs/0906.1238). Thus its value is shared by any competitor. Also every ordinary eigenvalue is at most $n$, since on $V$ we have $L_G+L_{\overline G}=nI$. Group reduced entries into equivalence classes under multiplication by integer powers of $p$. Within each class the **sum** is known because every carry preserves it. If $\lambda_2\ge n/p$, each class has at most one possible original value in $[\lambda_2,n]$, except possibly the single endpoint class $\{n/p,n\}$. For singleton classes division gives the multiplicities. The remaining count and remaining sum determine both endpoint multiplicities. This includes equality.
* Without either test the number of carries $(n-1-\text{reduced length})/(p-1)$ is known. The loss of information need not be harmless. For example the formal multisets $(1,1,4)$ and $(2,2,2)$ reduce identically in characteristic two. This is only an example of ambiguity of the product, not a graph counterexample.

There is still a constraint for every connected pair at order $p^a$. Write $S_2$ for the sum of squares of the reduced entries. A carry changes the sum of squares by $p(p-1)u^2$. The Laplacian eigenvalues and all their carried multiples are algebraic integers. The multiset of carried entries at every simultaneous round is Galois invariant, since conjugation preserves equality, multiplicities and multiplication by $p$. All conjugates are present in the original rational characteristic polynomial. Thus the sum of the $u^2$ over carries is a rational algebraic integer, hence an integer, and so is $S_2$. Consequently
$$
 \operatorname{tr} L_G^2\equiv S_2\pmod{p(p-1)},\qquad
 T(G)\equiv T(H)\pmod{\,p(p-1)/\gcd(12,p(p-1))\,}.
$$
The last assertion uses the common $W_4,m$. A modulus of one gives no restriction.

## 5. A second recovery mechanism for arbitrary order

For a connected graph put $r_x=b_x$ at each observed energy $0<x<n$. The natural permutation representation consists of the trivial and standard representations. Every ordinary nonconstant Laplacian eigenvalue occurs in the standard representation, which occurs $n-1$ times in the regular representation. Thus if $u_x$ denotes its ordinary multiplicity, $u_x\le\lfloor r_x/(n-1)\rfloor$. A sufficient **observable** certificate is
$$
 \sum_{0<x<n} (n-x)\left\lfloor\frac{r_x}{n-1}\right\rfloor
       = n(n-1)-2m . \tag{2}
$$
Indeed replacing the floors by $u_x$ gives equality from the ordinary trace. Positive weights force equality at every term if (2) holds. Fill the remaining $n-1-\sum_{0<x<n}u_x$ slots with $n$ and add a single zero. Every interchange-cospectral graph has the same certificate.

Here is a uniform sufficient condition for (2). Write $\rho=\|L_{\overline G}\|=n-\lambda_2$. Suppose $\rho\le n/2-1$. Consider any irreducible partition $\mu$ of $n$ at level $k=n-\mu_1\ge2$. It occurs in the $k$-fold tensor power of the natural permutation space. Indeed the ordered distinct $k$-tuples span the permutation module of shape $(n-k,1^k)$ and $\mu$ dominates this partition. Equivalently fill its first row with $n-k$ ones, then its remaining boxes in row order with the distinct entries $2,\ldots,k+1$ to apply Young's rule (see [Alon and Kozma, §3](https://arxiv.org/abs/1009.3723)).

On this tensor power, for each transposition matrix $P_e$,
$$
 I-P_e^{\otimes k}\ \preceq\
 \sum_{j=1}^k (I-P_e)^{(j)} .
$$
In a tensor eigenbasis the left side is twice the parity of the number of negative slots, the right side twice that number. Consequently the complement generator on $\mu$ is bounded above by $k\rho I$. On the complete graph the generator on $\mu$ is a scalar
$$
 c_\mu=\binom n2-\sum_i\binom{\mu_i}2+\sum_i(i-1)\mu_i
 \ \ge\ k\max(n-k+1,n/2+1).
$$
For the identity see [Cesi, (4.1) and Proposition 4.1](https://arxiv.org/abs/0902.0727). For the first bound group the lower rows into one row of length $k$ in the binomial sum. For the other use $\mu_i\le n-k$ in every term. The last sum is at least $k$.

Subtract the complement generator. If $2\le k\le n/2$ the lower bound on the energy is
$$
 k(n-k+1-\rho)\ge k(n/2+2-k)\ge n
$$
by concavity and equality of the endpoint values. If $k\ge n/2$ the other bound is at least $2k\ge n$. Thus all observations in $(0,n)$ are pure standard contributions, proving (2). No purity assertion is made at $n$.

**Boundary test.** Take $n=2t+2$, $t\ge2$, and delete the edges of two disjoint $t$-cliques from $K_n$. Then $\rho=t$ and $\lambda_2=n/2+1$. Let $f,g$ be nonzero zero-sum vectors supported on the respective cliques. The symmetric array $f_i g_j+g_i f_j$ is supported on distinct pairs and has all row sums zero. On unordered pairs the complete graph generator is $2(n-1)$ on such arrays, by summing swaps of either endpoint with each outside vertex. The complement acts by $2t$, since swaps in either clique change only the corresponding vector. The difference is exactly $n$. This sector is orthogonal to the constants and to the standard arrays $h_i+h_j$. The pair module contains just one standard copy by Young's rule for $(n-2,2)$. Thus a nonstandard eigenvalue really does reach the endpoint simultaneously with ordinary eigenvalues there. Counting all multiplicities at $n$ as ordinary would be unsafe.

The restriction cannot simply be removed from this proof. For $n=2t$, deleting two $t$-cliques instead gives the same array at energy $n-2<n$. In particular $K_{3,3}$ is a test where (2) fails. Neither test asserts that the complete spectrum loses the triangle count.
