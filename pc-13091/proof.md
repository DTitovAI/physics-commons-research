# Two moment conditions on a graph and Paz's bound for complex matrix pairs

**Partial result for [PC-13091](https://openrsi.foundation/openrsi-physics/commons/p/PC-013091/).** Write $n$ for matrix size, $V$ for the complex span of $I$ and the given generators, and $L_k=V^k$ for cumulative word spaces, with $L_0=\mathbb C I$. Generation always means that the union of these spaces is $M_n(\mathbb C)$.

## 1. The result

Let $n=2m$, $m\ge2$. Suppose that $V$ contains a pair $A,B$ that itself generates $M_n(\mathbb C)$ and, in a common basis, has the form

$$
A=\operatorname{diag}(\lambda_1 I_2,\ldots,\lambda_m I_2),
\qquad B_{kj}=\operatorname{adj}(B_{jk}),
\qquad \lambda_j\ne\lambda_k\quad(j\ne k).
$$

Here $\operatorname{adj} X=(\operatorname{tr} X)I_2-X$ on two by two matrices. In particular $B_{jj}$ is scalar. The off-diagonal support of $B$ defines an undirected simple graph $G$ on $m$ vertices. Write $\lambda$ and $\mathbf1$ as columns. Define

$$
\mathcal H(G,\lambda)=
\{H\in M_m(\mathbb C): H^{\mathsf T}=-H,\ 
H_{jk}=0\ \text{off the edges},\
H\mathbf1=H\lambda=0\}.
$$

Let $Q_j$ project onto block $j$. Call a matrix $C$ in the linear span of $I,A,B$ eligible if it has $m$ distinct eigenvalues and each of its spectral projectors $P$ satisfies $Q_jP\ne0$ for every $j$. Section 2 shows that each such $C$ is diagonalizable with rank-two spectral projectors. The condition concerns nonzero maps. It does not require their ranks to be two.

**Theorem.** If an eligible $C$ exists and $\dim\mathcal H(G,\lambda)\le1$, then

$$
L_{2n-2}=M_n(\mathbb C).
$$

In particular this holds whenever the pair generates, the edge blocks are invertible, there is a unique shortest path between every two vertices, and repeatedly deleting a vertex of degree at most two reduces $G$ to at most four vertices. The graph test and a more general weighted path test are proved in Section 4. They use only the original blocks and eigenvalues.

[Examples](examples.md) give such generating pairs at **every even size $n\ge10$**, show that the nullity-one case occurs and give a dense-graph limitation. This proves the upper bound on this class. We do not assert that equality is attained in it. We do not settle the maximum over all generating sets in the question.

## 2. Two preliminary facts

It suffices to use only $I,A,B$ as the degree-one space, since this can only shrink word spaces. Use that convention below. Put $J=\operatorname{diag}(J_2,\ldots,J_2)$ with $J_2=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. The block hypothesis is precisely $B^{\mathsf T}J=JB$, since $J_2^{-1}X^{\mathsf T}J_2=\operatorname{adj}X$. The same identity holds for every $X\in V$. For the nondegenerate alternating form $\omega(u,v)=u^{\mathsf T}Jv$ one has

$$
\omega(X^a u,X^b u)=\omega(u,X^{a+b}u)=0.
$$

The last equality follows by moving the power to the first variable and using alternation. Thus every cyclic subspace is isotropic and has dimension at most $m$. The minimal polynomial has degree at most $m$ (take the sum of a cyclic vector from a largest Jordan block at each eigenvalue). Equality occurs for $A$. When $X$ has $m$ distinct eigenvalues the minimal polynomial therefore has only simple roots. Distinct eigenspaces are orthogonal for $\omega$, so the restriction to each is nondegenerate. Each has even dimension, necessarily two. Interpolation gives the spectral projectors in $L_{m-1}$.

We recall the rank argument of [Vorotnikov, Glebskii, Shipova and Afanasev, Section 7.1, Lemma 7.2](https://arxiv.org/pdf/2612.41381v1#page=16). Suppose the claimed bound fails. There is a nonzero $T$ with $\operatorname{tr}(XT)=0$ on $L_{2n-2}$. Then

$$
X\in L_n\quad\Longrightarrow\quad XT=0\text{ or }\operatorname{rank}(XT)\ge2. \tag{1}
$$

Indeed, for $u\ne0$ the subspaces $F_k=L_k u$ grow strictly until full by generation. If $F_{n-2}$ is proper, the dimensions from $F_0$ to $F_{n-1}$ must be $1,2,\ldots,n$. For each proper $F_k$, the elements of $V$ preserving it form a proper linear subspace. Choose $X\in V$ avoiding this finite union. Then $F_{k+1}=F_k+XF_k$ at every step, making $u$ cyclic of dimension $n$, impossible by isotropy. Thus $L_{n-2}u=\mathbb C^n$. If $XT=u\varphi$ has rank one, then $\varphi(Yu)=\operatorname{tr}(YXT)=0$ for every $Y\in L_{n-2}$, a contradiction.

## 3. How a trace functional would force a common invariant subspace

Take an eligible $C$. Since its spectral projectors sum to $I$, some $P$ satisfies $PT\ne0$. By (1), $PT$ maps onto $\operatorname{im}P$. Let $R$ be a $2m$ by $2$ matrix whose columns are a basis of this image, with two by two block rows $R_j$. For any $W\in L_2$,

$$
Q_j W P\in L_{(m-1)+2+(m-1)}=L_n,\qquad
\operatorname{rank}(Q_j W P T)=\operatorname{rank}((WR)_j).
$$

Thus the linear space of blocks $(WR)_j$ contains no rank-one matrix. It contains $R_j\ne0$, which is therefore invertible. The space is a line. Indeed, from any independent second member $D$ subtract $\alpha R_j$ for an eigenvalue $\alpha$ of $R_j^{-1}D$ to get a nonzero singular matrix. Apply this conclusion with $W=B$ and $W=BA$. There are scalars $c_j,d_j$ such that

$$
\sum_k B_{jk}R_k=c_j R_j,\qquad
\sum_k \lambda_k B_{jk}R_k=d_j R_j. \tag{2}
$$

For each ordered pair put $F_{jk}=\operatorname{adj}(R_j)B_{jk}R_k$ and $Z_{jk}=F_{jk}-\tfrac12\operatorname{tr}(F_{jk})I_2$. Because adjugation reverses products and is an involution in size two, $F_{kj}=\operatorname{adj}(F_{jk})$ and $Z_{kj}=-Z_{jk}$. The diagonal terms $Z_{jj}$ vanish. Multiplying (2) by $\operatorname{adj}(R_j)$ makes both right sides scalar, giving

$$
\sum_k Z_{jk}=\sum_k\lambda_k Z_{jk}=0.
$$

Each of the three coordinate matrices of $Z$ in a basis of traceless two by two matrices belongs to $\mathcal H(G,\lambda)$. If this space has dimension at most one, all $Z_{jk}$ are multiples of one traceless matrix $Z_*$, allowing $Z_*=0$. Conjugate $A,B$ by $D=\operatorname{diag}(R_1,\ldots,R_m)$. The first matrix is unchanged, and

$$
(D^{-1}BD)_{jk}=(\det R_j)^{-1} F_{jk}\in
\operatorname{span}_{\mathbb C}\{I_2,Z_*\}.
$$

All blocks preserve a common complex line $\ell$ in $\mathbb C^2$, including when $Z_*$ is nilpotent. The direct sum of $m$ copies of $\ell$ is a proper nonzero subspace preserved by both conjugated generators. This contradicts generation and proves the theorem.

## 4. Checking the two conditions

**The skew equations.** At a vertex with at most two remaining neighbors, $H\mathbf1=H\lambda=0$ forces every entry there to vanish, since the neighboring labels are distinct. Delete that vertex and repeat. If at most four vertices remain, the space has dimension at most one. On a complete graph of order $r\ge2$ it is the space of alternating forms on $\mathbb C^r/\langle\mathbf1,\lambda\rangle$, of dimension $\binom{r-2}{2}$ (zero for $r=2,3$). Removing edges can only decrease dimension. Orders zero and one have no nonzero skew matrices.

**The spectral overlaps.** The graph is connected by generation. For each starting vertex $i$ define $D_{ii}=I_2$ and recursively in distance $d=d(i,j)>0$ define

$$
D_{ji}=\frac{1}{\lambda_i-\lambda_j}
\sum_{k:\,d(i,k)=d-1}B_{jk}D_{ki}. \tag{3}
$$

If all $D_{ji}\ne0$, an eligible $C$ exists. This includes the unique shortest path case with invertible edge blocks.

To prove the test, take $C=A+tB$. For all sufficiently small complex $t$, there are $m$ disjoint clusters of two roots counted with multiplicity, by continuity of roots. Section 2 allows at most $m$ distinct roots, so each cluster is a single double eigenvalue $\mu_i(t)$ with a two-dimensional eigenspace. The spectral projector is analytic near zero by the contour integral of $(zI-C)^{-1}$ around its cluster, and $\mu_i(t)$ is analytic by taking half the trace of $C$ times that projector. Apply the projector to block $i$ and normalize its frame on the right so $R_i(t)=I_2$. This is possible since the block is $I_2$ at zero. For $j\ne i$ the eigenvalue equation reads

$$
R_j(t)=\frac{t}{\mu_i(t)-\lambda_j}\sum_k B_{jk}R_k(t).
$$

Taylor coefficients of order $a$ vanish at vertices farther than $a$ from $i$, by induction using the prefactor $t$. At distance $d$ the coefficient of $t^d$ is exactly (3). Thus each required block is nonzero throughout a sufficiently small punctured neighborhood if the test passes. There are finitely many blocks and branches, so one $t$ works for all of them. This proves the stated graph corollary.

## 5. Position relative to prior bounds

The cumulative formulation and 1984 attribution are in [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013091/). The blanket sharp bound through size 33 and for odd sizes through 43, as well as the general bound $3n/\sqrt2-2$, are in [Vorotnikov et al., Theorem 1.1](https://arxiv.org/abs/2612.41381). Their Proposition 7.1 narrows any counterexample to first-space maximal minimal-polynomial degree at most $n/2$. Here that degree equals $n/2$. The contribution proposed here is to impose the rank exclusion simultaneously on two spectral decompositions, turn words of cost two into the two skew moment equations and get a common invariant line from their nullity. The number of blocks is unbounded.

The nonderogatory case discussed in [Shitov](https://arxiv.org/abs/1807.09310) cannot apply to the first space of this pair. At $n=2m$, the degree-$m$ estimate in [Wang](https://arxiv.org/abs/2504.17348) gives $7n/2-4$. [Sprung](https://arxiv.org/abs/2607.16679) concerns general asymptotic bounds. [Generic quantum Wielandt bounds](https://arxiv.org/abs/2301.08241) do not imply a uniform bound on every member of this special family. Repeated eigenvalues in generating Hermitian pencils also appear in the [Kippenhahn literature](https://arxiv.org/abs/1809.02779). That is a related structural issue. Our conclusion concerns cumulative word length. No priority claim is made for the examples of such pencils.
