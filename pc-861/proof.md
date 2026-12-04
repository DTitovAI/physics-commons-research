# A finite conversion test at fixed negativity and a sharp cycle example

Denis Titov · Physics Commons PC-861 · 4 December 2026

## 1. Statement

Write $V|i\rangle=|i\rangle_A|i\rangle_B$ and $\widehat R=VRV^\dagger$ for a positive semidefinite $d\times d$ matrix of trace one. The parties have fixed, known local bases. Use the same notation for the output $\widehat T$. A smaller output can be embedded by appending zero rows and columns. The partial transpose has diagonal eigenvalues $R_{ii}$ and a pair $\pm|R_{ij}|$ for every $i<j$. Thus the normalization of negativity here is $N(\widehat R)=(\|\widehat R^{\Gamma}\|_1-1)/2=\sum_{i<j}|R_{ij}|$.

Let $G_R$ be the undirected graph on all $d$ indices, with $ij$ an edge when $i\ne j$ and $R_{ij}\ne0$. Suppose $R$ is positive definite, $G_R$ is connected, and $N(\widehat R)=N(\widehat T)$. Assume one of the following.

1. Every pair of distinct source indices is adjacent or has a common neighbor (graph diameter at most two).
2. On every nonzero target edge, $T_{ab}/|T_{ab}|=u_a\bar u_b$ for unit phases $u_a$. Equivalently, a diagonal change of basis makes the target entries nonnegative.

**Theorem.** An exact deterministic separable channel converts $\widehat R$ into $\widehat T$ if and only if the finite test below is feasible. The same equivalence holds for LOCC. A feasible test supplies a protocol using a shared random choice of local unitaries.

For every permutation $\pi$ of the $d$ indices, retain it only if each source edge maps to a nonzero target edge and there are phases $z_i$ obeying

$$
\frac{T_{\pi(i),\pi(j)}}{|T_{\pi(i),\pi(j)}|}
= z_i\bar z_j\frac{R_{ij}}{|R_{ij}|}\qquad(ij\in G_R).
$$

This is a finite test of phases. Set the root phase to one, determine the others along a spanning tree, and check the remaining edges. For the retained permutations solve the linear system

$$
w_\pi\ge0,\qquad \sum_\pi w_\pi=1,\qquad
|T_{ab}|=\sum_\pi w_\pi\,|R_{\pi^{-1}(a),\pi^{-1}(b)}|\quad(1\le a\le b\le d).
$$

The diagonal equations use the populations. The system involves at most $d!$ weights. The theorem applies to one-way conversions even when the purities differ.

## 2. Necessity for arbitrary separable channels

Take a product Kraus representation $A_s\otimes B_s$. Finite-dimensional separable channels admit a finite such representation, and LOCC channels and limits of LOCC channels are separable. Each positive output summand has range in the correlated output subspace. Because $R$ is invertible on the correlated input subspace, each product Kraus operator maps that entire subspace into the correlated output subspace. A nonzero product vector in this latter subspace is proportional to a single $|aa\rangle$ (its diagonal coefficient matrix has rank one). The restricted map therefore has columns

$$
W_s|i\rangle=c_{si}|f_s(i)\rangle,\qquad
\sum_s W_s^\dagger W_s=I,\qquad T=\sum_s W_s R W_s^\dagger .
$$

A zero column can be assigned any label. At this stage $f_s$ can identify different input indices. Put $a_{si}=|c_{si}|$. The triangle inequality in each off-diagonal output entry and Cauchy–Schwarz give

$$
\sum_{a<b}|T_{ab}|
\le \sum_{i<j}|R_{ij}|\sum_{s:f_s(i)\ne f_s(j)}a_{si}a_{sj}
\le \sum_{i<j}|R_{ij}|.
$$

Indeed $\sum_s a_{si}^2=1$ for each $i$. Equality of the end terms forces the following for every source edge $ij$. The two nonnegative column-length vectors $(a_{si})_s,(a_{sj})_s$ coincide, and no branch with positive lengths identifies $i$ and $j$. Connectivity propagates this equality. After discarding branches zero on the input, $c_{si}=\sqrt{p_s}\,z_{si}$ with $|z_{si}|=1$ for every $i$ and $\sum_s p_s=1$. All contributions to each ordered off-diagonal entry of $T$ have its phase whenever nonzero. This also rules out cancellation to a zero target entry.

**Common-neighbor step.** Let $i,j$ be distinct and share a neighbor $h$. If $f_s(i)=f_s(j)=a$, the edge condition gives $f_s(h)=b\ne a$. The two terms $c_{si}\bar c_{sh}R_{ih}$ and $c_{sj}\bar c_{sh}R_{jh}$ both enter $T_{ab}$ and have the same phase. Consequently $\bar c_{si}c_{sj}$ has the phase of $R_{ih}/R_{jh}$, fixed independently of the branch. But trace preservation gives

$$
0=(\sum_s W_s^\dagger W_s)_{ij}
=\sum_{s:f_s(i)=f_s(j)}\bar c_{si}c_{sj}.
$$

Every summand on the right has modulus $p_s>0$ and the same phase. The sum must be empty. Under assumption 1 this makes every $f_s$ injective.

Under assumption 2, put $v_{si}=z_{si}/u_{f_s(i)}$. Edge alignment gives $v_{si}\bar v_{sj}=\overline{R_{ij}/|R_{ij}|}$ on every source edge. Connectivity implies that for each branch the vector $v_{si}$ agrees with a fixed vector $v_i$ up to one overall phase. Thus for any colliding pair the term $\bar c_{si}c_{sj}=p_s\bar v_i v_j$ has a branch-independent phase. The same off-diagonal trace-preservation equation proves injectivity.

An injection between the two sets of $d$ indices is a permutation. Each branch now acts on the coefficient matrix as $\sqrt{p_s}$ times a monomial unitary (a permutation and diagonal phases). Edge alignment gives the phase test. Adding the weights for identical permutations gives the displayed linear system. Conversely, choose a feasible permutation at random with its indicated weight. Alice maps $|i\rangle$ to $z_i|\pi(i)\rangle$ and Bob maps $|i\rangle$ to $|\pi(i)\rangle$. The diagonal equations and the aligned off-diagonal sums reproduce $T$. One classical message suffices to coordinate the choice.

## 3. A diameter-three counterexample and a cycle family

For every $m\ge3$ take $2m$ indices $j=v+mb$, with $0\le v<m$ and $b=0,1$. Let $R_{jj}=1/(2m)$. On each oriented edge $j\to j+1\pmod {2m}$ put $R_{j,j+1}=t$ if $v<m-1$ and $R_{j,j+1}=it$ if $v=m-1$. Fill the reverse entries by conjugation and all other off-diagonal entries by zero. For $0<t<1/(4m)$ strict diagonal dominance gives $R>0$. The source graph is the cycle $C_{2m}$.

Each party treats $b$ as a qubit, measures it in the $X$ basis, and keeps $v$. For local outcome $s\in\{0,1\}$ the local Kraus map is $L_s|v,b\rangle=(-1)^{sb}|v\rangle/\sqrt2$. With outcomes $s,r$, the coefficient-space map before normalization is $|v,b\rangle\mapsto(-1)^{(s+r)b}|v\rangle/2$. All four outcomes have probability $1/4$. There are two input edges for each output edge. In the normalized output they give $2t$ on $v\to v+1$ for $v<m-1$, and $(-1)^{s+r}2it$ on $m-1\to0$. The diagonal is $1/m$.

When the parity is odd, both parties apply the reflection $v\mapsto m-1-v$. It reverses the imaginary edge into its conjugate and permutes the real edges. Thus every outcome gives the same target $T$. The source and target have negativities $2mt$ and $m(2t)$ respectively. Each local output occupies only $m$ levels. Embedded back into $2m$ levels, $T$ has rank $m$ by strict diagonal dominance, whereas every convex mixture of unitary conjugates of $R$ is at least $\lambda_{\min}(R)I$. This is an exact LOCC conversion outside the permutation criterion. For $m=3,t=1/24$ the diameter is three and both negativities are $1/4$. Thus diameter two is sharp as a uniform sufficient hypothesis on the source graph.

## 4. A pair that stays incomparable at every finite copy number

Let $R$ have diagonal $(1/2,1/3,1/6)$ and entries $R_{12}=R_{23}=1/24$, $R_{31}=i/24$, with conjugate reverse entries. Strict diagonal dominance gives a positive definite matrix with complete support graph. Set $S=\bar R$ in this basis.

**Corollary.** For each $n\ge1$, neither of $\widehat R^{\otimes n},\widehat S^{\otimes n}$ can be converted exactly and deterministically to the other by a separable channel. This remains true if both sides are tensored with the same exactly returned, uncorrelated catalyst $\widehat C$, where $C$ is positive definite and its graph has diameter at most two. A one-dimensional $C$ covers the case without a catalyst.

Write the coefficient matrices as $X=R^{\otimes n}\otimes C$, $Y=\bar R^{\otimes n}\otimes C$. They have the same entrywise magnitudes and purity. They are positive definite. For distinct product indices, the system factor has every entry nonzero. If the catalyst indices coincide or are adjacent, the product indices are adjacent. At catalyst distance two, inserting any system index above a common catalyst neighbor gives a path of length two. The theorem therefore applies. Equality of purity further forces every member of the unitary mixture to equal the target: the weighted sum of squared Hilbert–Schmidt distances to $Y$ is $\operatorname{tr}(X^2)-\operatorname{tr}(Y^2)=0$. Hence $X$ and $Y$ would be related by a single monomial unitary.

For a coefficient matrix $M$ set $D_M=\operatorname{diag}(M_{11},\ldots,M_{dd})$. For each positive integer $k$ the scalar

$$
F_k(M)=\operatorname{tr}\left(D_M^k M D_M^{2k} M D_M^{3k} M\right)
$$

is invariant under monomial conjugacy, multiplicative under tensor product, and complex conjugates when $M$ does. If $p_i=R_{ii}$, expansion of the trace gives

$$
\operatorname{Im}F_k(R)
=\operatorname{Im}(R_{12}R_{23}R_{31})\,
\det\!\left[(p_i^{k},p_i^{2k},p_i^{3k})_{i=1}^3\right]\ne0.
$$

Terms with repeated indices are real. The six remaining ordered triples contribute the signed determinant. Factoring $p_i^k$ from each row leaves a Vandermonde determinant on three distinct numbers. For any density matrix $M$ with largest diagonal $p>0$, $p^{-6k}F_k(M)\to\operatorname{tr}(M_J^3)>0$, where $M_J$ is the principal block on the indices with diagonal $p$. This follows termwise in the finite sum since all three exponents grow. The block is positive semidefinite and has positive trace.

In particular $F_k(C)$ is nonzero for all sufficiently large $k$. The argument of $F_k(R)$ tends to zero and is nonzero for every sufficiently large $k$. For fixed $n$ we can choose $k$ with $0<|\arg F_k(R)|<\pi/n$. Then $F_k(R)^n$ differs from its complex conjugate. Multiplying both sides by the same nonzero $F_k(C)$ preserves the inequality. This disproves monomial equivalence and excludes both conversions. The statement concerns exact finite-copy conversion with the specified catalysts. Asymptotic rates with vanishing error and general catalysts are separate questions.

## 5. Relation to prior work

* Chitambar and Gour, Proposition 10, show how strictly incoherent operations yield one-way LOCC on maximally correlated states. The necessity argument in Section 2 begins with all separable channels, where collisions of input labels are possible. [Paper](https://arxiv.org/abs/1602.06969)
* Zhu, Hayashi and Chen relate negativity and the entrywise coherence norm. We use the standard eigenvalue formula for the maximally correlated subspace. [Paper](https://arxiv.org/abs/1704.02896)
* Bai and Du, Theorem 2.1, characterize freezing of the coherence norm for strictly incoherent operations on their state class. Their Kraus maps already use permutations. We use their phase-alignment principle. The common-neighbor trace-preservation argument decides when general separable Kraus maps must be injective, and Section 3 exhibits physical LOCC maps that do merge indices. [Paper](https://arxiv.org/abs/2301.05891)
* Song, Zong and Yang classify **reversible** single-copy LOCC for two qutrits. Conjugating every local operation takes a protocol for $R\to\bar R$ to a reverse protocol. Thus their classification is directly pertinent to the one-copy qutrit example. Sections 2–4 address directed conversions in arbitrary dimension, a rank-reducing family, and all finite tensor powers with specified catalysts. [Paper](https://arxiv.org/abs/2610.05234)
* The catalogue also cites the Schur–Weyl approach to mixed-state entanglement measures and LOCC criteria. It optimizes functions over ensembles. The test here uses the support and phases in the correlated basis. [Paper](https://arxiv.org/abs/2610.37785)

The literature and public issue search located the cited related results. It did not locate the common-neighbor criterion, the cycle compression protocol or the stated finite-copy catalyst obstruction in these forms.
