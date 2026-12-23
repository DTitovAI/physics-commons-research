# Eliminating hidden labels in average mixing by equitable partitions

Denis Titov · Independent researcher

## 1. Question and results

[PC-90548](https://openrsi.foundation/openrsi-physics/commons/p/PC-090548/) asks whether a connected simple undirected unweighted graph with $n\ge3$ and simple adjacency spectrum can have average mixing matrix $M$ of nonnegative rank $n$. We give **partial exclusions**. Nonnegative rank means the least inner dimension in a factorization into two entrywise nonnegative real matrices.

* If there are $b$ disjoint regular modules of sizes at least two, then $\operatorname{rank}_+ M\le n-b$. A regular module induces a regular subgraph and each vertex outside it is adjacent to all or none of it. The whole vertex set is allowed. For a regular graph the construction also gives completely positive rank at most $n-1$.
* More generally, a test on an equitable quotient eliminates a label by using a nonnegative combination of the residual spectral columns. It involves only the quotient, cell sizes and degrees. On a two-cell quotient it is a scalar ratio test.
* There is an unbounded sequence of irregular examples with no cospectral vertex pair, no two coincident squared eigenvectors and no certificate by the weighted inscribed-cone test of [#5408, Theorem 2](https://github.com/QingyunQian/OpenProblemHunter/blob/1e5dc7f284cafbe1fe569db1e6a5426db903187a/problems/PC-090548-order10-and-obstructions/proof.md). A separate 16-vertex example passes the degree-weighted test even though the unweighted version fails and there is no proper nonsingleton module.

The general existence question remains open here. In particular, we impose no lower bound beyond the existing enumeration.

## 2. Reduction to a small cone

Let $A$ be the adjacency matrix. With a real orthonormal eigenbasis, form $B$ by squaring each entry of the eigenvector matrix. Distinct eigenvalues imply
$$
 M=BB^\top.
$$
Indeed all terms with unequal frequencies average to zero. See [Coutinho and Guo, §4.1](https://arxiv.org/abs/2404.02236). Ordinary rank can drop because $B\lambda=\operatorname{diag}(A)=0$. The cone restriction on the factors is essential.

Take an equitable partition into $q$ cells of sizes $s_i$. Each vertex in cell $i$ has $d_{ij}$ neighbors in cell $j$. Write $d_i=\sum_j d_{ij}$. Put $T_{vi}=1$ for $v$ in cell $i$ and zero otherwise, $D=\operatorname{diag}(s_i)$ and $P=TD^{-1/2}$. The subspace of cell-constant vectors is invariant, with real symmetric quotient
$$
 C=P^\top AP,\qquad C_{ij}=\sqrt{s_i/s_j}\,d_{ij}.
$$
It has simple spectrum as a restriction. Let $Z$ be the entrywise square of an orthonormal eigenvector matrix of $C$ and $K=ZZ^\top$. Split off the quotient eigenvectors in $B$. The remaining $n-q$ columns form $R$, with residual eigenvalues $\eta_\alpha$. Thus
$$
 B=[R,\ TD^{-1}Z],\qquad
 M=RR^\top+TD^{-1}KD^{-1}T^\top. \tag{1}
$$

Suppose $Y\ge0$ has $n-q$ rows and $RY=TD^{-1}W$ for some matrix $W\ge0$. Let $F\ge0$ have $q$ rows and $h$ columns. If there exist entrywise nonnegative $U,V$ with
$$
 K=WU+FV,
$$
then
$$
 M=[R,\ TD^{-1}F]
 \begin{bmatrix}R^\top+YU D^{-1}T^\top\\ V D^{-1}T^\top\end{bmatrix},
 \qquad \operatorname{rank}_+ M\le n-q+h. \tag{2}
$$
This follows by multiplication. Zero-width factors are allowed. The small cone test concerns columns of $K$, so it need not express the individual quotient columns of $Z$.

**A test from second moments.** For real $a,b$ choose $Y_\alpha=(a+b\eta_\alpha)^2$ as one column. Then $W=w$ is given by
$$
 w_i=s_i(a^2+b^2d_i)-[(aI+bC)^2]_{ii}. \tag{3}
$$
The diagonal of $(aI+bA)^2$ is $a^2+b^2d_i$ in that cell. Subtraction of the quotient contribution proves (3), including its nonnegativity. Multiple choices may be used together.

With a single column $w$ take $F$ to consist of the standard coordinate vectors except for position $t$. It suffices that $w_t>0$ and
$$
 K_{ij}w_t\ \ge\ w_iK_{tj}\qquad(i\ne t,\ 1\le j\le q). \tag{4}
$$
Indeed use $U_j=K_{tj}/w_t$ and put the residual rows into $V$. This saves at least one label.

With two cells write $C$ with diagonal entries $c_1,c_2$ and off-diagonal $h>0$. Orthogonal diagonalization gives
$$
 K=\begin{pmatrix}1-\beta&\beta\\ \beta&1-\beta\end{pmatrix},
 \qquad \beta=\frac{2h^2}{(c_1-c_2)^2+4h^2}.
$$
For example, the off-diagonal entry is $2\cos^2\theta\sin^2\theta$ for the diagonalizing angle. For $w_t>0$ and the other index $i$, (4) becomes
$$
 w_t\ \ge\ \left(1+\frac{(c_1-c_2)^2}{2h^2}\right)w_i. \tag{5}
$$
The unweighted choice $a=1,b=0$ gives $w_i=s_i-1$. Allowing all $a,b$ amounts to comparing two quadratic forms of order two, subject to $w_t>0$.

## 3. Disjoint modules and a completely positive special case

Partition into the $b$ modules and all remaining singletons. This is equitable. Indeed, between two different modules either all cross edges occur or none occur. The zero-sum subspace supported on each module is invariant, since the internal graph is regular and the external rows are constant there. These subspaces sum orthogonally to the residual space. Simple spectrum permits us to assign each residual eigenvector to its module.

On a module of size $s_i$, the corresponding $s_i-1$ columns of $R$ sum to $(1-1/s_i){\bf1}_i$ by the diagonal of the orthogonal projector. Thus $W$ may contain the coordinate vector $e_i$ for every such module, by taking weight $1/(s_i-1)$ on its columns. Take $F$ to consist of the singleton coordinates. All columns of $K$ are then covered because they are nonnegative. Equation (2) gives $n-b$.

If a unit eigenvector has constant absolute value, its squared column is $u={\bf1}/n$ and the others, collected in $R$, sum to $(n-1)u$. In particular this applies to any regular graph. Put $v={\bf1}_{n-1}/(n-1)$. Then
$$
 M=R(I+vv^\top)R^\top,\qquad
 (I+vv^\top)^{1/2}=I+\frac{vv^\top}{1+\sqrt{1+\|v\|^2}} .
$$
The square root is entrywise nonnegative. This gives a nonnegative Gram factor with $n-1$ columns. The ordinary-rank bound $n-3$ for regular simple-spectrum graphs of order at least four is already in [Coutinho, Godsil, Guo and Zhan, Lemma 5.1](https://arxiv.org/abs/1709.03591). That bound concerns unrestricted real factors. For multiple modules we only assert (2).

## 4. An infinite family separating several tests

Use the cubic 14-vertex graph $H$ specified in [check.py](check.py). It is connected, has simple spectrum, no pair of cospectral vertices and no two coincident squared eigenvectors. Section 6 specifies the finite checks.

Append a path of $t\ge2$ new vertices, joining the first to every vertex of $H$. The module theorem applies whenever the full spectrum is simple. The old nonconstant modes are unchanged, with characteristic polynomial $g(x)=\det(xI-A_H)/(x-3)$. The complementary restriction is a real symmetric tridiagonal matrix of size $t+1$ with diagonal $3,0,\ldots,0$ and off-diagonal $\sqrt{14},1,\ldots,1$. It is simple because its first coordinate determines an eigenvector by recurrence. Its successive leading characteristic polynomials satisfy
$$
 f_1=x-3,\quad f_2=x(x-3)-14,\quad
 f_{j+1}=xf_j-f_{j-1}\quad(j\ge2).
$$

Reduce modulo 1009 and $g$. On pairs of elements of this finite ring the transition $(u,v)\mapsto(xu-v,u)$ is invertible. Thus $(f_2,f_1)$ is periodic from the start. For every positive multiple $t$ of the period, $f_{t+1}=f_1$ in the ring and is a unit there because $g(3)\ne0$ modulo 1009. So $f_{t+1}$ and $g$ are coprime modulo the prime, hence over the rationals by monicity. This gives unbounded orders with simple spectrum.

In this sequence the following assertions hold.

1. Degrees distinguish the module (degree four), first path vertex (degree fifteen), last (one) and internal path vertices (two) as classes. Within the module the old distinguishing spectral weights persist after removing the common uniform mode. The modulus of the Perron eigenvector distinguishes all path vertices. The graph has spectral radius $\lambda>3$ (use the Rayleigh quotient of the positive constant vector on the module with a sufficiently small positive first path entry). The Perron entries along the path increase strictly when read from the last vertex toward the first. This follows from the eigenvalue equation starting with $v_{t-1}=\lambda v_t$ and then $v_{i-1}=\lambda v_i-v_{i+1}$. Thus no path pair is cospectral.
2. The old nonconstant squared columns vanish on the path and are mutually different. The new ones are nonzero at the last vertex. If two new columns coincide, the ratio at the last two vertices gives equal $|\lambda|$, and the first row of the quotient gives equal $|\lambda-3|$, since the module coordinate is nonzero. Hence the eigenvalues coincide.
3. A unit vector meeting the weighted cone criterion of #5408 would make cosine at least $\sqrt{(n-2)/(n-1)}$ with every normalized row of $B$ (take the vector $B^\top y/\|B^\top y\|$). Every pair of such rows would then have cosine at least $1-2/(n-1)$, by resolving along that vector and using Cauchy-Schwarz. For a module vertex the quotient part has norm at most $1/14$, its sum. Its old part has sum $13/14$ on thirteen coordinates and norm at least $\sqrt{13}/14$. A path vertex uses only quotient coordinates. The cosine between the two rows is at most $1/\sqrt{13}$, too small.

## 5. A weighted example without modules

Use graph $G$ on sixteen vertices in [check.py](check.py). The two cells are the first and last eight with quotient
$$
 C=\begin{pmatrix}1&5\\5&4\end{pmatrix}.
$$
The constant weights give equal coordinates $7,7$, which fail (5) in both orders. With $a=0,b=1$ the coordinates are $8\cdot6-26=22$ and $8\cdot9-41=31$. Their ratio $31/22$ exceeds the required $59/50$, so the rank is at most fifteen. This example has simple spectrum, no cospectral vertex pair, no coincident squared columns, no proper nonsingleton module and no eigenvector of constant absolute value. This separates the weighted construction from the unweighted one. We do not claim failure of all possible transport tests.

## 6. Exact finite checks

[check.py](check.py) and [checks.txt](checks.txt) supply both edge lists, the two characteristic polynomials and checks. For reproducibility the arithmetic is specified here.

For each graph, compute the monic polynomial $f$ and the vertex-deleted polynomials $f_i$ by the integer Faddeev-LeVerrier recurrence with exact division and zero final matrix. The $f_i$ are pairwise different. By the diagonal resolvent cofactor formula this excludes cospectral vertices. Multiplication by $f'$ is invertible modulo $f$ over the field of 1009 elements, proving simplicity in characteristic zero. Set $h=\sum_{i=0}^{n-1}(i+1)f_i$. The $n$ polynomials
$$
 h^j(f')^{n-1-j}\pmod f,\quad 0\le j<n,
$$
have full coefficient rank modulo 1009 and hence in characteristic zero. Evaluation at the distinct roots followed by division by $(f')^{n-1}$ gives an invertible Vandermonde matrix. Thus $h(\lambda)/f'(\lambda)$ are distinct. Each is the weighted sum of one squared column by the residues $f_i(\lambda)/f'(\lambda)$, proving the column claim.

For $G$ the least module containing each pair is grown by adjoining outside vertices distinguishing two current members. Every module containing that pair must include each such vertex. Each closure is the whole graph. Finally any real flat mode, scaled to signs, would give an integer eigenvalue of modulus at most nine. All these integers are excluded by evaluation.

The proofs use the finite checks for the two examples only. The cone and module statements are symbolic and independent of enumeration.
