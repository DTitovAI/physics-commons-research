# An effective elimination construction and linear spectral cuts for absolute separability

Denis Titov · Independent researcher · [PC-10067](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10067)

**Partial result.** This gives a way to generate a spectral sign test. Even for two qutrits the outer matrix in this construction has order greater than $10^{67}$. The requested usable explicit characterization remains open here. [Comparison with general quantifier elimination](comparison.md) gives the common formula, polynomial counts and degree bounds.

## 1. The test

Exchange the factors if necessary so that $m\le n$. Set $N=mn$. The input is the list $\lambda$ in the question. The following gives a Boolean combination of signs of **specified integer polynomials in that list alone**. All index sets and all polynomial coefficients can be generated from $m,n$ before the input arrives. There is no assumption on multiplicities or rank. The number of tests and their degrees are each bounded by $N^{O(mN^2)}$. The sign list is specified algorithmically. Its expansion is infeasible even at the first requested dimensions.

Here is the evaluation rule. Sections 2–5 specify the polynomial list and decoder.

1. In the outer table of §5, read the signs of the coefficient polynomials at $\lambda$. Compute signed counts using §2. Recover the occupied sign words by the rounding rule (8).
2. For each occupied word require its **ball** and **loss** signs to be positive and its **discriminant** sign nonzero to continue. Discard all other words.
3. On a retained word use its remaining signs to compute the two inner signatures in (4).
$$
 \boxed{\quad\text{Absolutely separable}\quad\Longleftrightarrow\quad
 \text{no retained word has }s_2-s_1=0.\quad} \tag{1}
$$

In particular “no retained word” gives a yes. The table construction implements quantifier elimination. Once the coefficients are generated, evaluation needs only sign tests and the finite decoder. Section 7 gives a second, simpler family of linear spectral cuts with a uniform error bound. It can sometimes avoid the large decision table. The finite decision rule (1) also covers cases with no strict margin on the separable side.

## 2. One algebraic building block

Take an integer polynomial $F$ in $p$ real variables $X$ with possible real parameters, an odd $d>\deg_X F$ and a positive formal variable $e$. Work in the monomial basis $X^\alpha$, $0\le\alpha_i<d$. For taking products use
$$
 X_i^d\longmapsto -e^{-1}\partial_i F. \tag{2}
$$
Write $M_g$ for the matrix with columns the reductions of $gX^\alpha$. Define the real symmetric matrix and the sign table of a weight $g$ by
$$
 H_g[\alpha,\beta]=\operatorname{Tr}(M_{gX^{\alpha+\beta}}),\qquad
 {\cal T}(F,d,g)=\text{all Laurent coefficients in }e
 \text{ of every coefficient in }u\text{ of }\det(u I-H_g). \tag{3}
$$
Keep the indices, including zeros, and clear any rational denominators by positive factors. Construction uses formal polynomials, so zero polynomials are recognized by their coefficients.

To decode the signature, for each coefficient in $u$ take the sign of the lowest *nonzero* Laurent coefficient **after specialization**, or zero if none. In descending order let $V$ count sign changes ignoring zeros. Return $V$ for this list minus $V$ for the list after multiplying each degree-$j$ entry by $(-1)^j$. This uses no small numerical $e$.

Here are the facts justifying the block. Reduction lowers degree. The leading monomials are pairwise coprime, so the relations form a Gröbner basis for a graded order (each pair ambiguity reduces to the same product after replacing both powers). The algebra has dimension $d^p$ for each $e>0$. Its points are the critical points of $F+e\sum_i X_i^{d+1}/(d+1)$. The trace pairing counts each distinct real point with weight $\operatorname{sign}g$. To see this, decompose the complex finite algebra into local summands. Multiplication on a summand is its value at the point plus a nilpotent. The trace therefore weights evaluation by the positive length of the summand. Evaluation onto the distinct points is surjective by interpolation, pairing conjugates over the reals. A conjugate pair contributes either a zero form or one sign of each kind. The evaluation kernel adds only null directions. This proves the signature assertion also at multiple roots. Descartes' rule is exact for a real-rooted polynomial when zeros are discarded (the two variation counts sum to at most the degree after removing powers of $u$). Symmetry gives real-rootedness here. The Laurent decoder therefore returns the signed count for all sufficiently small $e>0$.

## 3. Witness coordinates with no unitary equations

Call a Hermitian $W$ block positive if all product expectations are nonnegative. By separation from the compact convex hull of pure products, failure of absolute separability means some orbit point has negative pairing with such a $W$. In an eigenbasis of $W$ the diagonal of that orbit point is a doubly stochastic image of $\lambda$. Hence some permutation of the eigenvalues already gives a negative pairing, by the doubly stochastic decomposition theorem. Conversely such a pairing suffices. This is the witness duality in [Johnston and Patterson](https://arxiv.org/abs/1708.05901).

Add a sufficiently small positive scalar multiple of $I$ to make the witness **strictly** block positive while preserving loss. Normalize to trace one. Write $w_1,\ldots,w_{N-1}$ as free variables, $w_N=1-\sum_{i<N}w_i$. No sorting of $w$ is imposed. The eigenvectors are parametrized by an arbitrary Hermitian $B$ with zero diagonal, one real and one imaginary coordinate per entry above the diagonal. These and the $w_i$ give $r=N^2-1$ real variables $Z$. Define
$$
 V=(I+iB)\operatorname{adj}(I-iB),\qquad
 W_0=V\operatorname{diag}(w)V^*,\qquad
 W=W_0/|\det(I-iB)|^2.
$$
The denominator is positive. The Cayley matrix $(I+iB)(I-iB)^{-1}$ is unitary.

Every eigenframe $U$ can be represented up to column phases in this chart with $\|B\|_{\rm op}\le2^N$. In fact maximize $|\det(I+UD)|$ over diagonal phases $D$. The maximum is at least one since its complex determinant has constant Fourier coefficient one. Write $Q=UD$ at a maximizer. Then $B=-i(Q-I)(Q+I)^{-1}$ is Hermitian. The derivative of $\log|\det(I+Q)|$ with respect to phase $j$ is the real part of $i[(I+Q)^{-1}Q]_{jj}$, equal to $-B_{jj}/2$. Hence the diagonal vanishes. All singular values of $I+Q$ are at most two and their product is at least one. This proves the norm bound.

For a trace-one block positive $W$, every unit product expectation is at most one by completing a product basis. For fixed unit first vector its compression is a positive contraction. Polarization in the first vector now bounds every computational-basis entry of $W$ in modulus by two (use four phases and the sum of the four squared lengths). Thus $\|w\|_2=\|W\|_F\le2N$. In particular a strictly detecting choice lies strictly inside
$$
 b(Z)=(2^{N+2}N)^2-\|Z\|^2>0,\qquad
 h_\lambda(Z)=-\sum_i\lambda_i w_i>0.
$$
These are the ball and loss factors. The strict constraints and strict block positivity persist in an open neighborhood in $Z$ by compactness of unit product pairs.

## 4. One determinant for the inner test

Write $a=(1,x_1+ix_2,\ldots,x_{2m-3}+ix_{2m-2})^t$ and set
$$
 C(x)=(a^*\otimes I_n)W_0(a\otimes I_n),\quad
 F(x,y)=\det(C(x)+y^2 I_n),\quad
 \Delta=\operatorname{disc}_u\det(u I_n-C(0)).
$$
These are real integer polynomials after expanding in real coordinates. Use the two tables
$$
 {\cal T}(F,2n+1,F),\qquad {\cal T}(F,2n+1,F^2)
 \quad\text{with }p=2m-1,\ \text{signatures }s_1,s_2. \tag{4}
$$
Here the variables being reduced are $(x,y)$. Only $Z$ occurs as parameters.

For $\Delta\ne0$, block positivity is equivalent to $F\ge0$ everywhere. The forward implication follows from positive semidefinite compression. Conversely any strictly negative product expectation persists on the dense chart with first coordinate nonzero, after rescaling. Near a negative compression there is one with simple spectrum since the compression discriminant is nonzero at zero and cannot vanish on an open set. With a simple lowest eigenvalue below zero, a nonnegative shift strictly between the crossing of the lowest and the next eigenvalue (or zero and the lowest crossing) gives a negative determinant. Repeated negative eigenvalues at one particular $x$ are harmless.

By (2)–(3), $s_2-s_1$ counts twice the real critical points with $F<0$ for the perturbed objective at small positive $e$. If $F$ is negative anywhere, comparison with that fixed point shows the perturbed coercive objective has negative minimum for every sufficiently small $e$. At the minimizing point $F$ is negative too. If $F\ge0$, no negative point can be counted. Thus equality of the two signatures is exact.

The restriction $\Delta\ne0$ is used only in the witness chart. This polynomial is nonzero, as seen at $B=0$ and generic diagonal weights. Form a list
$$
 g_0,\ldots,g_{K-1}=(b,h_\lambda,\Delta,\ \text{entries of both (4) after deleting identically zero polynomials}). \tag{5}
$$
Remember deleted positions as zeros for decoding. Every genuine failure has a strictly detecting open set from §3. The union of zeros of the finitely many nonzero polynomials in (5) cannot cover it. Thus it suffices to look for words with no zero letters. Nothing has been deleted by a genericity assumption on $\lambda$. In particular the loss is $-1/N$ at uniform $w$ for every input, so is never identically zero in $Z$.

## 5. The outer spectral polynomials

Use
$$
 R=\prod_{j=0}^{K-1}g_j,\qquad G=-R^2,\qquad
 d=2\deg_Z R+1,\qquad M=d^{\,r} . \tag{6}
$$
Take degrees symbolically before specializing $\lambda$. Apply §2 to $G$ with variables $Z$ and a fresh perturbation parameter. There are at most $M$ distinct points. Every realized word with **positive ball letter** and no zero letters occurs at a real critical point for all sufficiently small positive perturbations. Indeed, maximize $R^2$ on the weakly oriented inequalities for that word inside the closed ball. A positive value is available, while a zero factor gives value zero. Subtracting a sufficiently small positive multiple of the even-power penalty keeps the maximum positive and away from all faces. This gives an unconstrained critical point of the required sign word. There are only finitely many words. Conversely counted real points do realize their signs. Inner signatures have already been converted to polynomial signs before this step. No common rate for two perturbation parameters is assumed.

For clarity the full parity table would use (3) on $G,d$ for every weight $R^2\prod_jg_j^{a_j}$ with $a_j$ zero or one. The signature sums the parity of the corresponding letters at real points avoiding the factors, and character inversion would recover all counts. The following smaller fixed table is part of the criterion.

Choose $Q$ the smallest power of two strictly exceeding $2KM$. Construct $\mathbb F_Q$ by the first monic irreducible binary polynomial in coefficient order of the required degree. Use its polynomial basis and the ordinary binary dot product of coordinate strings. For $u,v\in\mathbb F_Q$ put $\eta_j(u,v)=v\cdot u^j$ over $\mathbb F_2$, with $u^0=1$. For $1\le l\le K$ form
$$
 \boxed{\quad {\cal T}\left(G,d,\,R^2\prod_{j<l}g_j^{\eta_j(u,v)}\right)
 \quad (u,v\in\mathbb F_Q).\quad} \tag{7}
$$
These Laurent coefficient polynomials have **only $\lambda$** as indeterminates. Denote the decoded signatures by $D_l(u,v)$. For a length-$l$ prefix $\sigma$ of signs in $\{-1,+1\}$ take
$$
 c_l(\sigma)=\operatorname{nearestInteger}
 \left(Q^{-2}\sum_{u,v}D_l(u,v)\prod_{j<l}\sigma_j^{\eta_j(u,v)}\right). \tag{8}
$$
Start from the empty prefix, extend each retained prefix both ways, keeping those with positive $c_l$. At length $K$ these are the occupied words of (1).

Indeed $R^2$ kills points on any zero factor. A matching prefix contributes one to the average per distinct real point. For a different prefix the positions of disagreement give a nonzero binary polynomial of degree at most $l-1$. Averaging over $v$ vanishes unless $u$ is a root, so each such point contributes at most $(l-1)/Q$ in magnitude. Total error is strictly less than half. This is the elementary small-bias construction of [Alon, Goldreich, Håstad and Peralta](https://johanhastad.se/almostindep.pdf) used as a sparse sign-count decoder. At most $M$ prefixes survive any level. Equations (2)–(8) now prove (1).

## 6. Size and boundary checks

See the [comparison](comparison.md) for the explicit bounds, the Basu–Pollack–Roy baseline for the same formula and the two-qutrit matrix size.

The inner quotient order is $L=(2n+1)^{2m-1}$. The input determinant has degree $O(nN)$ in $Z$ and at most $2n$ in the inner variables. In a trace entry one reduces the weight times at most three basis monomials. Each reduction path has length at most the starting degree in the reduced variables since each replacement lowers degree. Thus the inverse perturbation exponents and $Z$-degrees in each inner entry are polynomial in $N$ and those in its characteristic polynomial are at most $L$ times those bounds. The number of Laurent coefficients stored is polynomial in $N,L$. Therefore $K,d$ are polynomial in $N,L$ and $M=N^{O(mN^2)}$.

Likewise each outer weight has $Z$-degree at most $3\deg_Z R$ and spectrum degree at most three. Each replacement in the outer table adds at most two to the spectrum degree, since only the loss contains $\lambda$. The entries have degree and Laurent range polynomial in $r,d$, multiplied by at most $M$ at the characteristic polynomial step. There are $KQ^2$ tables with $Q\le4KM$. This proves the claimed bounds on orders, number of coefficient tests and their degrees. These bounds concern the specified polynomial tests. They are not small bit-complexity estimates. Exact signs of reals are understood as in any polynomial membership test.

As consistency checks the uniform spectrum never has a positive loss. For the family $(1-t)I/N+t|\psi\rangle\langle\psi|$, $0\le t\le1$, the decision boundary is $t=2/(N+2)$. To see this for all orientations take Schmidt amplitudes $s_i$. The average product projector formed from the unnormalized vectors with entries $\sqrt{s_i}e^{i\theta_i}$ and $\sqrt{s_i}e^{-i\theta_i}$ for independent uniform phases equals $|\psi\rangle\langle\psi|+\sum_{i\ne j}s_i s_j|ij\rangle\langle ij|$. The missing diagonal is nonnegative when $(1-t)/N\ge t/2$. Above that threshold choose two equal Schmidt amplitudes, for which partial transposition gives a strictly negative eigenvalue. This test family has large multiplicities including at the threshold. It is a calibration, not the justification of (1).

## 7. Linear spectral cuts with an additive error guarantee

Here is an optional approximation avoiding perturbations. Let $\mu$ be the minimum of $\sum_i\lambda_i w_i^\uparrow$ over trace-one block positive matrices with ordered eigenvalues $w_i^\uparrow$. The entry bounds in §3 ensure compactness, and (1) tests $\mu\ge0$.

For an integer $h>\sqrt{2n}$ take, in local dimension $k$, all nonzero complex integer vectors with real and imaginary coordinates in $[-h,h]$ and normalize them. Impose nonnegative expectations on the finite product grid on Hermitian trace-one matrices, with real and imaginary entries bounded in magnitude by two. This is a rational polytope since normalization is irrelevant to sign. Enumerate vertices by full-rank active linear systems in the trace hyperplane. Store each vertex's increasingly ordered eigenvalues. Let $\mu_h$ be the smallest dot product of the input list with these stored lists. Then for $\epsilon=12N(m+n)/h^2$,
$$
 \mu_h\le\mu\le\frac{\mu_h+\epsilon}{1+N\epsilon}. \tag{9}
$$
Indeed the ordered dot product is concave in the matrix by minimization over unitary orbits, so its minimum on the polytope occurs at a vertex. The true feasible set is included. At a vertex the operator norm is at most $3N$. Rounding $h$ times a unit vector then normalizing gives error at most $\sqrt{2k}/h$. For any Hermitian compression of norm at most $3N$, replacing a lowest unit eigenvector by a grid point raises the Rayleigh quotient by at most $6N$ times the squared error, by resolving along and perpendicular to the eigenvector. First round a minimizing first vector with second fixed, then re-minimize the second vector for the rounded first and round it too. Thus the minimum product expectation is at least $-\epsilon$. Adding $\epsilon I$ to the minimizing vertex and dividing by $1+N\epsilon$ proves (9). In particular $\mu_h<-\epsilon$ certifies failure and $\mu_h\ge0$ certifies success.

For a spectrum proportional to $I+tP_k$ with $t\ge0$ and $\operatorname{rank}P_k=k$, only the sum of the $k$ smallest witness eigenvalues matters in (9). If a sharp boundary touches a known decomposable witness, the one-sided linear screens need not settle equality at any finite grid. The finite polynomial test does not rely on their terminating. I make no claim that absolute PPT and absolute separability coincide.
