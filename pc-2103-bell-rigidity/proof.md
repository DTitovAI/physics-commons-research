# The Bell basis is the only two-qubit basis without a postselection advantage

## 1. Result

Let $\mathcal B=(e_1,\ldots,e_4)$ be an orthonormal basis of two qubits whose diagonal family contains entangled mixed states. Suppose that for every pair of entangled mixed states diagonal in $\mathcal B$, successful conversion with positive probability by a trace-nonincreasing product-Kraus operation implies deterministic conversion by LOCC.

**Theorem.** Then $\mathcal B$ is the Bell basis up to reordering, phases and local unitaries. Conversely the Bell basis has the property. For each other basis under consideration there is a relatively open set of pairs of full-rank entangled diagonal states, with simple spectra, convertible with positive probability but impossible even for a deterministic separable channel. The probabilistic branch can be implemented with local filters and classical communication.

This answers [PC-2103](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2103). The positive Bell case is given in the question. The new direction is necessity, including bases in which all four vectors have equal entanglement. We work throughout with the bipartition fixed. Interchanging the parties is not among the allowed basis equivalences.

## 2. A reversible test

Identify a vector $x$ with its two-by-two coefficient matrix $X$. Write $b(x,y)=x^{\mathsf T}Jy$ for the symmetric bilinear polarization of
$$
 b(x,x)=2\det X,\qquad
 J=\begin{pmatrix}0&0&0&1\\0&0&-1&0\\0&-1&0&0\\1&0&0&0\end{pmatrix}.
$$
The null vectors are the product vectors and zero. A product operator $A\otimes B$ scales $b$ by $\det A\det B$. Every invertible product operator can be scaled down to filters on the two sites, with strictly positive success probability on any state. The reverse filters also exist.

**Lemma 1.** If two entangled two-qubit states are deterministically convertible in both directions by separable channels, they are locally unitarily equivalent.

Use the homogeneous concurrence
$$
 C(\rho)=\min_{\rho=\sum_j x_jx_j^\dagger}\sum_j |b(x_j,x_j)|.
$$
The minimum exists by compactness of the convex hull of the graph on normalized pure states and homogeneity. It is positive on entangled states, since a zero decomposition consists of product terms. For product Kraus operators $A_r\otimes B_r$ of a trace-preserving channel $\Phi$, use a minimizing ensemble and the determinant scaling law to get
$$
 C(\Phi(\rho))\le C(\rho)\sum_r|\det A_r\det B_r|
 \le \frac{C(\rho)}4\sum_r\operatorname{Tr}(A_r^\dagger A_r)
                      \operatorname{Tr}(B_r^\dagger B_r)=C(\rho).
$$
The middle inequality applies the arithmetic-geometric mean bound to the two squared singular values at each site. Two-way convertibility forces equality. For each nonzero product Kraus operator both factors have equal singular values at their respective sites. Thus the channel is a convex mixture of local unitary conjugations. Such a mixture cannot increase the Hilbert-Schmidt norm, and the reverse channel forces equality of norms. Strict convexity of the squared norm makes all positive-weight conjugates identical. This proves the lemma. The argument applies to deterministic LOCC and its limits since trace-preserving separable channels form a compact set by the separable Choi representation.

This is the two-qubit equality argument behind [Gheorghiu and Gour, Lemma 2 and Theorem 1](https://arxiv.org/pdf/1205.2667). The [Commons index](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) also credits R. Asagiri with a quantitative stability result including zero loss (PC-2102, entry 1090). Only the indexed statement was available to us. No quantitative stability result is needed.

Assume for the necessity proof even the weaker condition that every successful conversion in the question can be achieved by a deterministic separable channel. Thus **any two entangled mixed states diagonal in our basis related by invertible product filtering must be locally unitarily equivalent**, by the lemma in both directions.

## 3. Comparing the two-dimensional supports

At least two basis vectors are entangled. If exactly one were entangled, partial transposition would carry the sum of the other three orthogonal product projectors to another orthogonal projection of rank three. Its complement would be positive, whereas the partially transposed entangled pure projector has a negative eigenvalue, minus the product of its two Schmidt coefficients. If none were entangled the diagonal family would be separable.

Consider any ordered pair $(e_i,e_j)$ with $e_i$ entangled and $j\ne i$. Put $S_{ab}=b(e_a,e_b)$ and take
$$
 \rho_{ij}(p)=p e_i e_i^\dagger+(1-p)e_j e_j^\dagger,\qquad 0<p<1 .
$$
All these states sufficiently close to $p=1$ are entangled by closedness of the separable set. We distinguish the rank of the restriction of $b$ to this plane.

**Rank one.** The plane contains just one product ray, a double zero of the determinant. By local unitaries take it to $|00\rangle$. The other spanning vector, after subtracting its $00$ component, has zero $11$ component by bilinear orthogonality to the radical. Its $01$ and $10$ components are both nonzero. Invertible local diagonal scaling gives the plane spanned by $u=|00\rangle$ and $v=|01\rangle+|10\rangle$.

Every state of rank two on this plane is filter equivalent to every other. Indeed, in the column representation $[u\ v]H[u\ v]^\dagger$, $H>0$, a local shear $|1\rangle\mapsto |1\rangle+t|0\rangle$ on the first qubit implements $v\mapsto v+t u$. Choose $t=-H_{12}/H_{22}$ to diagonalize $H$ by congruence. Applying $\operatorname{diag}(1,s)$ on each side rescales $v$ by any $s>0$ and balances the weights. Normalization removes the common factor. Two different $p$ close to one now contradict Lemma 1 because their purities differ. So this case cannot occur under the assumption.

**Rank two.** The plane contains two distinct product rays, with independent local factors on both sites. Otherwise the entire plane would consist of product vectors. Invertible product operators carry those rays to $|00\rangle,|11\rangle$. Every rank-two state there can be brought by diagonal local filtering and a phase to
$$
 \omega(r)=\tfrac12\begin{pmatrix}1&r\\r&1\end{pmatrix},\qquad 0\le r<1
$$
in those two coordinates. Indeed $r$ is the absolute off-diagonal entry divided by the geometric mean of the diagonal entries.

For a full column factor $Y$ of a rank-two state $\rho=YY^\dagger$ define
$$
 D(\rho)=\frac{|\det (Y^{\mathsf T}JY)|}{\|Y^{\mathsf T}JY\|_F^2}.
$$
Another such factor is $YU$ for a unitary $U$, which effects a unitary congruence. Invertible product filtering and renormalization multiply the matrix by a nonzero scalar up to this congruence. On $\omega(r)$ its singular values are $(1+r)/2,(1-r)/2$, as seen using the two Bell eigenvectors. Hence $D=(1-r^2)/(2(1+r^2))$, strictly decreasing on $[0,1)$. Equal $D$ is sufficient for filter equivalence of these rank-two states, even on different planes.

Using the weighted basis columns for $Y$ gives
$$
 D(\rho_{ij}(p))=
 \frac{p(1-p)|S_{ii}S_{jj}-S_{ij}^2|}
 {p^2|S_{ii}|^2+2p(1-p)|S_{ij}|^2+(1-p)^2|S_{jj}|^2}.
$$
At $p=1$ the continuous extension is zero and the derivative with respect to $1-p$ is strictly positive. Since there are finitely many ordered pairs under consideration, a single sufficiently small positive value of $D$ is achieved on each, at some $p_{ij}>1/2$ with entangled input. By Lemma 1 all the resulting mixtures are locally unitarily equivalent. Their two distinct positive eigenvalues identify the ordered eigenrays, so **all these ordered pairs of rays are locally unitarily equivalent**. Comparing second rays with one entangled second ray shows every basis vector is entangled. In particular all twelve ordered pairs are covered.

## 4. The remaining symmetry and its orientation

Choose phases so $S_{ii}=c>0$ for every $i$, possible by the equivalence just proved. The matrix $S$ is symmetric unitary because $J$ is and the basis is orthonormal. A local unitary can be written up to global phase with both factors in $SU(2)$, in which case it preserves $b$. Mapping one ordered pair of rays to another therefore maps each chosen vector up to a sign, by its nonzero diagonal value $c$. All off-diagonal entries of $S$ agree up to signs.

If they vanish then $S=I$ and $c=1$. Otherwise write $S=cI+sH$, $s\ne0$, where $H$ has zero diagonal and real signs off diagonal. By switching signs of the basis vectors make the first row of $H$ positive off diagonal. Unitarity implies all three numbers $(H^2)_{1j}$ for $j=2,3,4$ agree, because
$$
 0=c(s+\bar s)H_{1j}+|s|^2(H^2)_{1j}.
$$
They are the three pair sums of the last three edge signs. Those signs are therefore equal. If negative, switch the first basis sign and replace $s$ by $-s$ and $H$ by $-H$. All off-diagonal entries of $S$ are now the same nonzero number.

Let $U$ transpose two of these basis vectors and fix the rest. It preserves $b$ and has determinant $-1$. Choose a full-rank diagonal $\rho$ with four distinct weights sufficiently near an entangled basis projector, so $\rho$ and $\sigma=U\rho U^\dagger$ are entangled. We next exhibit reversible product filtering between them.

**Lemma 2.** For any positive definite two-qubit state $\rho$ there is a complex linear map $F$ preserving $b$ with determinant $-1$ and $F\rho F^\dagger=\rho$.

Write $\rho=XX^\dagger$ with $X$ invertible. Maximize $|z^{\mathsf T}X^{\mathsf T}JXz|$ over the complex unit sphere. The maximum is nonzero by polarization. For a maximizer $v$, varying along $v\cos t+w\sin t$ and along $v\cos t+iw\sin t$ for any unit $w\perp v$ shows $v^{\mathsf T}X^{\mathsf T}JXw=0$ by differentiating the squared modulus. Thus the unitary reflection $D=I-2vv^\dagger$ preserves $X^{\mathsf T}JX$ by transpose congruence. Take $F=XDX^{-1}$, which has all required properties.

**Lemma 3.** A complex linear isometry of $b$ of determinant $+1$ is an invertible product operator.

It preserves the cone of product vectors in both directions. Its maximal product subspaces are $a\otimes\mathbb C^2$ and $\mathbb C^2\otimes b'$ for fixed nonzero factors. This follows since the sum of two products with both factor pairs independent has rank two. Distinct planes of one kind meet only at zero, while opposite kinds meet in a line. Thus the map preserves the two kinds or exchanges them. In the first case the images of the four coordinate products are $t_{ij}a_i\otimes b_j$ for two local bases and nonzero $t_{ij}$. The image of the sum of all four is a product, so the matrix $(t_{ij})$ has rank one. Absorbing its factors proves the map is a product. In the exchanging case composition with the swap is a product. Every product preserving $b$ has determinant $(\det A\det B)^2=1$, whereas the swap preserves $b$ and has determinant $-1$. This proves the lemma.

Now $UF$ is an invertible product operator by Lemmas 2 and 3 and maps $\rho$ to $\sigma$ by congruence. Under the assumption, Lemma 1 would give a local unitary with the same action on states. After discarding global phase, that local unitary preserves $b$, has determinant $+1$, and must implement the same permutation of eigenrays by simplicity of the spectrum. Each phase must be a sign, and every two signs must multiply to one since all off-diagonal entries are the same nonzero number. The signs are all equal. The determinant is therefore $-1$, a contradiction.

We are left with $S=I$. A Bell basis can also be phased to have bilinear Gram matrix $I$. The unitary taking it to our basis preserves $b$ and has determinant $\pm1$. Changing one column sign if necessary makes the determinant positive. Lemma 3 makes it a product, and a unitary product can be rescaled on its two factors to a product of unitaries. This proves necessity exactly up to the equivalences in the question.

## 5. Full rank, stability and the positive case

The contradiction produced some entangled mixed pair $\rho,\sigma$ with a successful filter $K\rho K^\dagger=p\sigma$, $p>0$, and no deterministic separable channel in that direction. The set of deterministically achievable pairs is compact, as the continuous image of the compact state and trace-preserving separable-channel sets. The exclusion persists for nearby pairs.

Choose a sufficiently small fixed $\delta>0$ and target $\sigma_\delta=(1-\delta)\sigma+\delta I/4$ still within this neighborhood and entangled. For $\rho',\sigma'$ close to $\rho,\sigma_\delta$ respectively, the unnormalized correction
$$
 Z=p\sigma'-(1-\delta)K\rho'K^\dagger
$$
lies close to $p\delta I/4$. The latter is interior to the separable cone since all 36 tensor products of the single-qubit Pauli eigenprojectors span the real Hermitian space and their uniform average is $I/4$. Hence $Z$ is separable. The map $T\mapsto (1-\delta)KTK^\dagger+\operatorname{Tr}(T)Z$ has product Kraus operators and maps $\rho'$ to $p\sigma'$. Scale it down for trace nonincrease. A finite list of product operators can be randomized as local filters with a common overall success scaling, by selecting an index with probability proportional to the squared product of the two operator norms. Thus the conversion is operationally probabilistic even by LOCC. Full-rank simple diagonal states are dense in the diagonal simplex. Taking small neighborhoods inside its interior yields the asserted open set.

For sufficiency use the given Bell case, also obtained from [Liang, Masanes and Doherty, Eqs. (20)–(22) and Theorem 4](https://arxiv.org/pdf/0710.5350#page=5). The accessible normalized Bell weights lie in the convex hull generated by permuting the input Bell weights and preparing separable Bell-diagonal states. Bell permutations are local unitary operations up to phases, also by the sign adjustment in Section 4. Separable states can be prepared locally with shared classical randomness. The hull is consequently attained deterministically, and conjugating by local unitaries preserves this fact. This applies to product-Kraus success branches by the finite randomization above.

The earlier [question by Y. Lin, concluding discussion](https://arxiv.org/pdf/2402.08166#page=4) motivates the classification. The related [PC-2102 submission 4399](https://github.com/OpenRSI-Foundation/physics-commons/issues/4399) concerns a different comparison between two deterministic operation classes. No counterexample from it is assumed here.
