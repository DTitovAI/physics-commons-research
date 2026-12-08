# Exact communication depth for a class of multipartite pure-state conversions

## 1. Result

For normalized pure states of full single-party ranks on the same finite local spaces, consider an exact deterministic conversion by local operations and classical communication (LOCC). Count **sequential steps**. At one step one party can apply an arbitrary local instrument and broadcast its outcome. Arbitrary local isometries and final local corrections conditioned on the transcript are free. The cost is the maximum number of such steps along a branch. There is no bound on the size of a classical message. The parties can adapt the sender, keep quantum memory, use local ancillas and revisit earlier senders.

We give a terminating criterion when the normalized terminal effects have the finite character representation in Section 2. The criterion returns the exact minimum sequential depth, including infinity if no finite protocol exists. For a five-cycle graph state with local dimensions $d=p^m$, $p$ an odd prime, we exhibit a single **pure** target requiring exactly $m+1$ steps, for every $m\ge1$. The number of parties is fixed and the local dimension grows. A second example passes a deterministic separable-operation test and permits a last local measurement, yet an obstruction on a proper subset rules out finite LOCC from the specified source.

This is a partial answer to [PC-2372](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2372). The character condition is an assumption on the **complete** set of terminal effects. We prove it for the examples, including all invertible local symmetries. The theorem does not decide arbitrary rank-reducing conversions.

## 2. A finite test

For source $\psi$ and target $\phi$, let $\mathcal E$ consist of the tuples

$$
D_i=\frac{d_i K_i^\dagger K_i}{\operatorname{Tr} K_i^\dagger K_i},
\qquad (\otimes_i K_i)\psi\propto\phi\quad\text{with nonzero scalar}.
$$

The $K_i$ are square and invertible. This is a description in terms of the two states, independent of any protocol. For example, given an invertible map $h$ from source to target, all product maps are $hS$ up to scalars, with $S$ in the projective product stabilizer of the source.

**Character hypothesis.** There is a finite abelian group $G$, written additively, and sets $S_i$ of nontrivial characters of $G$ such that the tuples in $\mathcal E$ are exactly the values, as $g$ ranges over $G$, of

$$
D_i(g)=I_i+\sum_{\chi\in S_i}\chi(g) B_{i\chi}.
$$

At each site the coefficient matrices are linearly independent over $\mathbb C$. The matrices $D_i(g)$ are positive definite, Hermitian and have trace $d_i$. Conjugate terms are included as needed. In particular, the characters are recoverable by affine linear functionals of the local matrices and averaging the matrices over the whole group gives the identity. A parameterization need not be injective.

Use the dual group $\widehat G$ in additive notation, so a sum of characters evaluates as the product of the phases. Write $S=\bigcup_i S_i$. For $C\subseteq S$ define

$$
\operatorname{cl}(C)=\langle C\rangle\cap S .
$$

Form the finite directed graph whose vertices are closed subsets. From $C$ one can move to $C'\supsetneq C$ if

$$
\#\{i:S_i\cap(C'\setminus C)\ne\varnothing\}=1 .
$$

The new characters must be confined to a single site. This test also handles a character occurring at two different sites.

**Theorem.** The least sequential depth is the shortest directed path from $\varnothing$ to $S$. If there is no path, no finite deterministic protocol realizes the conversion. An affirmative instance has a protocol with at most $|S|$ steps. Given the finite representation, the test uses finite group operations and graph search. For algebraic state entries and supplied algebraic data one can even verify the hypothesis by real quantifier elimination. Express the product-map equation with a nonzero complex proportionality scalar and nonzero local determinants, and clear the positive trace denominators. Require that every such tuple be among the finitely many listed values and that each listed value have a realizing map. These are finite first-order tests over the real closed field. No efficient algorithm for finding a character representation is assumed.

### Necessity, including adaptive strategies

Along a refined transcript write $A_i$ for the accumulated local map out of the initial space. One may purify local operations into private memory and retain local environments. At a positive-probability leaf the required pure output factors off from that memory. Its single-party ranks already equal the initial ranks. Since Schmidt ranks across each single-party cut cannot increase along a product branch, the residual pure memory has local rank one at every site. Thus the leaf maps can be identified on their ranges with square maps to the specified outputs, up to local isometries. Their normalized input effects belong to $\mathcal E$. Any uncommunicated final local operation giving the pure target is covered by the same argument.

At every positive-probability prefix each $A_i$ is injective on the original space, by the same rank argument. The local reduced state has support exactly $\operatorname{ran} A_i$. A zero-probability outcome therefore has zero effect on this range. In particular, for a measurement by $i$, the child input effects $F_{i,b}=A_{i,b}^\dagger A_{i,b}$ sum to the parent $F_i=A_i^\dagger A_i$ after discarding such outcomes. Every other site's input effect is unchanged. Normalize to $D_i=d_i F_i/\operatorname{Tr}F_i$. Then the **entire tuple** at a node is a convex average of the child tuples with auxiliary weights

$$
w_b=\operatorname{Tr}(F_{i,b})/\operatorname{Tr}(F_i).
$$

These need not equal the physical outcome probabilities. They have the same null sets. For general outcome spaces the positive matrix-valued measure of input effects has a density with respect to its normalized trace measure. The same identity holds as a conditional integral. In finite dimensions a purified local instrument can equivalently be formed using densities of its Choi measure and keeping the Kraus label coherently. At finite depth it suffices to work almost surely. Alternatively, each conditional barycenter lies in the convex hull of the full-measure set of child tuples in finite real dimension. To see this, first take the closed convex hull, restrict to a supporting hyperplane of full measure if the mean is on its relative boundary, and iterate in decreasing dimension. The relative interior lies in the ordinary convex hull. Thus finite branching suffices for this argument.

Multiplying auxiliary weights down the tree makes each node's tuple a conditional mean of terminal tuples. Choose a label $g$ at each leaf. Recover the coordinate $z_\chi$ of a node by applying the linear decoder to $D_i-I_i$ for any occurrence $\chi\in S_i$. This gives the conditional mean of $\chi(g)$, hence the same value at every occurrence. It has modulus at most one. Call a character fixed at this node when $|z_\chi|=1$. This happens exactly when its terminal phase is constant almost surely below the node, by equality in the disk convexity bound.

The set of fixed characters is closed under the specified closure, since all products and inverses of fixed phases remain fixed. It can only grow along a branch. At the root no character is fixed, since all $D_i=I_i$ and the decoders return zero. Every leaf fixes all characters. At a step by $i$ a character occurring at another site cannot become fixed, as its decoder there did not change. Removing steps without new fixed coordinates produces a directed path. This also explains why the lower bound applies to measurements whose intermediate effects are not subgroup averages.

### Construction from a path

For each closed $C$ let $L_C=\{g:\chi(g)=1\ \forall\chi\in C\}$. Average the terminal tuples uniformly over a coset $g+L_C$. Exactly the phases in $C$ survive among the listed characters. Indeed a character averages to zero on a subgroup unless trivial there, and the annihilator of $L_C$ is $\langle C\rangle$ by finite abelian duality. This last identity also follows by character orthogonality and counting the elements of the annihilator twice.

Start with the whole group. Along an edge $C\to C'$ refine each current coset into its $L_{C'}$ subcosets. Only the acting party's matrix changes. The other matrices agree exactly across children. If the acting party's matrix is $D$ and the child means are $D_b$ with relative sizes $w_b$, use the local Kraus operators

$$
M_b=\sqrt{w_b}\,D_b^{1/2}D^{-1/2}.
$$

They are complete, since $\sum_b w_bD_b=D$. The accumulated product map is proportional to the tensor product of the positive square roots of the current tuple, by cancellation at each step. All means are positive definite. At the end choose any representative label and use local polar-decomposition unitaries to reach the target. This proves sufficiency with exactly the path length.

**Useful obstruction.** If a nonempty selection of listed coordinates is such that each of them is generated by selected coordinates at *other* sites, no path exists. In a putative path, consider the last step that fixes any selected coordinates. The selected coordinates at all other sites were fixed beforehand, which forces the newly fixed ones to have been fixed already.

## 3. Full terminal orbit for an odd prime-power five-cycle

All indices below are modulo five, and local labels are in $\mathbb Z_d$ with $d=p^m$ for an odd prime $p$. Set $X|j\rangle=|j+1\rangle$, $Z|j\rangle=\omega^j|j\rangle$, $\omega=\exp(2\pi i/d)$. Use the source

$$
|\Psi_d\rangle=d^{-5/2}\sum_{j\in\mathbb Z_d^5}\omega^{\sum_i j_i j_{i+1}}|j_0j_1j_2j_3j_4\rangle .
$$

The commuting operators $K_i=Z_{i-1}X_i Z_{i+1}$ fix it by direct substitution. Their products, indexed by $t\in\mathbb Z_d^5$, are up to scalar phases

$$
S(t)=\bigotimes_i X_i^{t_i} Z_i^{t_{i-1}+t_{i+1}} .
$$

Averaging the actual stabilizer products gives the rank-one state projector, since only the identity has nonzero trace. A stabilizer product is supported inside a consecutive triple centered at $i$ only when all $t_j$ except possibly $t_i$ vanish. Indeed the shifts at the two outside sites must vanish and the two remaining outside phase equations set the shifts at the two ends of the triple to zero. Every pair is in such a triple. Consequently every two-site reduction is maximally mixed and the triple reduction is $d^{-3}\sum_{s=0}^{d-1} K_i^s$ on the triple.

**All product stabilizers are locally unitary up to scalars.** Write one by local polar decomposition and remove positive scalar factors so the positive part is $\exp(L)$ with $L=\sum_i L_i$ a sum of traceless local Hermitian operators. The squared norm of $\exp(tL)\Psi_d$ has derivative zero at zero and at one, since both normalized endpoints have maximally mixed single-site marginals. The second derivative is $4\|L\exp(tL)\Psi_d\|^2$. Thus $L\Psi_d=0$. Pairwise maximal mixing gives $\langle L^2\rangle=\sum_i\operatorname{Tr}(L_i^2)/d$, so all $L_i$ vanish.

**All relevant unitary symmetries.** Each product unitary preserving the state preserves each triple reduction. In that reduction the operator span obtained at a single factor by applying all linear functionals to the other two factors is exactly the span of the powers of $Z$ at an end, or of $X$ at the center. This follows from linear independence of the other two-site Pauli products. Thus at every site the local unitary normalizes both algebras.

Normalizing the diagonal algebra means the unitary is monomial. Its conjugate of $X$ is then a monomial circulant matrix, necessarily a scalar times $X^{\lambda_i}$ for a unit $\lambda_i$ modulo $d$, as the spectrum is simple. The permutation of the basis therefore has the form $j\mapsto \lambda_i j+t_i$ and its phase sequence has a constant ratio, a $d$th root of unity. Conjugation sends $Z$ to a scalar times $Z^{\lambda_i^{-1}}$. Matching the Pauli terms of each triple reduction gives $\lambda_{i-1}^{-1}=\lambda_i=\lambda_{i+1}^{-1}$. The odd cycle forces a common $\lambda$ with $\lambda^2=1$. For odd prime powers, $\lambda=\pm1$ since $d$ divides $(\lambda-1)(\lambda+1)$ and $p$ cannot divide both factors.

Simultaneous inversion $J:|j\rangle\mapsto|-j\rangle$ on all five sites preserves the quadratic phase. Removing that symmetry if necessary leaves a product of Pauli operators. It must commute with all $K_i$ since the state is fixed projectively, giving the phase labels $t_{i-1}+t_{i+1}$ above. Hence the full projective product stabilizer consists of the $S(t)$ and their products with simultaneous inversion.

For local target effects $H_i>0$ of trace $d$ define the target as the normalization of $(\otimes_i H_i^{1/2})\Psi_d$. Its normalized terminal effects are exactly $S_i^\dagger H_i S_i$ for the full stabilizer just computed. Our filters are invariant under local inversion, which at most negates the common label $t$. Thus Pauli shifts alone generate the entire effect set. At sites $0,2,1$ use respectively $Z_0,Z_2,X_1^\dagger$. Under conjugation $S^\dagger(\cdot) S$ their phases are $\omega^a,\omega^b,\omega^{a+b}$ with $a=t_0,b=t_2$. The two labels vary independently.

## 4. Exactly m+1 sequential steps

Write $A=0$, $B=2$, $C=1$ for the three active sites. At level $r=1,\ldots,m$ let $k_r=p^{m-r}$. Start each $H_i$ at the identity. With $\epsilon=1/(4m)$ add at each level the following terms.

* At $C$ add $\epsilon((X^\dagger)^{k_r}+X^{k_r})$.
* At $A$ for odd $r$, or at $B$ for even $r$, add $\epsilon(Z^{k_r}+Z^{-k_r})$.

All filters have trace $d$, and spectra in $[1/2,3/2]$ by the norm bound. The powers and their negatives at each site are distinct, so the corresponding Pauli matrices are orthogonal and the character hypothesis holds. Parameterize the phases by

$$
c_r=e^{2\pi i(a+b)/p^r},\qquad
u_r=\begin{cases}e^{2\pi i a/p^r}&r\text{ odd},\\ e^{2\pi i b/p^r}&r\text{ even}.\end{cases}
$$

The conjugates have identical fixing times. For $r<m$ there is the relation

$$
c_r=u_r u_{r+1}^{p}.
$$

The three coordinates belong to three distinct parties, so their fixing steps along a path are distinct. Neither $c_r$ nor $u_r$ can be last among the three, since each is determined by the other two. Thus $u_1,\ldots,u_m$ must be fixed in that strict order. Site $C$ must act at least once in addition. This gives a lower bound of $m+1$ even with adaptive choice of senders.

For the matching upper bound first reveal the coset label $a+b\bmod d$, then successively $a\bmod p^r$ for $r=1,\ldots,m$. The first step fixes exactly the $c_r$ and their conjugates. Given the sum and $a\bmod p^r$, precisely the $u_j$ with $j\le r$ are fixed, since the residual shifts are $(a,b)\mapsto(a+p^r t,b-p^r t)$. Thus each new step changes only the indicated site. The uniform coset construction gives a first instrument with $d$ outcomes and then $m$ instruments with $p$ outcomes each, with all $d^2$ leaves reaching the same pure target after local corrections.

In particular these transformations need arbitrarily many sequential steps as the local dimension increases with **five parties**. The lower bound concerns the maximum number of individual sender steps. If several parties may measure simultaneously, a layer can be serialized using at most five steps with the same outputs, so the number of layers is also unbounded under that convention. No unbounded-depth assertion at fixed local dimension is made.

## 5. A proper-subset obstruction even with a separable conversion

Take $d=5$. Set $H_i=I+(U_i+U_i^\dagger)/4$ on sites $0,1,2,3$ with $U_i$ equal respectively to $Z^2,X^\dagger,Z,Z$, and $H_4=I$. The four phase labels are

$$
2a,\quad a+b,\quad b,\quad c\qquad\text{in }\mathbb Z_5,\qquad c=t_3 .
$$

Any two of the first three characters determine the third, since two is invertible modulo five. They block a finite LOCC path from the source by Section 2. The fourth character can change alone at a terminal tuple. Indeed, averaging only over $c$ gives a distinct predecessor from which one local measurement and corrections suffice. This shows why a test for *some* possible last step does not decide conversion from the specified source.

Nevertheless there is a deterministic separable channel. Average the tensor product of the four effects uniformly over $a,b,c$. Each nonconstant term has nonzero character, since

$$
(2r+s,\ s+t,\ u)=0\bmod 5,\quad r,s,t,u\in\{-1,0,1\}
$$

forces all four coefficients to vanish. The product average is therefore the identity. With $h=\otimes_i H_i^{1/2}$, use Kraus operators $5^{-3/2}h S(a,0,b,c,0)$. They are products, are complete by that average, and send the source to the desired target ray. There are no null outcomes in this construction.

## 6. Context and checks

[Nielsen](https://arxiv.org/abs/quant-ph/9811053) gives the bipartite pure-state criterion. [Sauerwein et al.](https://arxiv.org/abs/1711.11056) explain the special status of nongeneric local symmetries. [Spee et al.](https://arxiv.org/abs/1606.04418) and [de Vicente et al.](https://arxiv.org/abs/1607.05145) give finite-round reachability conditions and examples beyond simple measurement orders. [Hebenstreit et al.](https://arxiv.org/abs/1911.00004) analyze zero-probability branches. [Englbrecht and Kraus](https://arxiv.org/abs/2001.07106) and [Li et al.](https://arxiv.org/abs/2302.03139) study symmetries and transformations. See also [Chitambar on infinite-round transformations](https://arxiv.org/abs/1105.3451). [Chitambar and Hsieh](https://arxiv.org/abs/1610.01998) give arbitrarily large finite round costs with a bipartite mixed source in their quantum examples. Our earlier [PC-861 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/208) also concerns bipartite mixed states. The claim here concerns the minimum sequential depth for a specified pure input and a single specified pure target under the stated terminal-effect hypothesis.

The [finite calculation](verify.py) computes annihilators directly as bit sets, enumerates all distinct closed sets and tests every admissible inclusion. It also checks the coset phases, the proper-subset obstruction and small cycle stabilizers. [Dense replay](simulate.py) independently constructs the five-party vectors for $d=3,9$ and checks every instrument and every corrected leaf. These checks complement the proofs of the full symmetry group and the depth bound for arbitrary $m$.
