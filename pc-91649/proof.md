# Pairwise-real quantum states: the exact threshold through dimension five and a uniform improvement

Denis Titov · PC-91649 · partial result

## 1. Result

For every number of states $n\ge3$, under the pairwise and simple-pencil hypotheses of [PC-91649](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91649), I obtain
$$
\boxed{2d-1\le L(d,n)\le\max\{2d-1,3d-6\}.} \tag{1}
$$
In particular the exact answers for $d=3,4,5$ are $5,7,9$. For $d=6$ the interval from (1) is $[11,12]$. Section 6 gives an additional necessary condition for the upper endpoint in every dimension $d\ge6$. The general exact value remains open.

Shen, Fei and Ma [S, Theorems 1, 3, Appendix A] give $[2d-1,3d-3]$ under these hypotheses and the sharp $3d-3$ without pairwise reality. I use their spectral-projector and cyclic-basis strategy. The new steps are to force a wide first layer by varying the simple pencil, then to detect a possible complex phase on the last edge without paying the full projector cost. The test uses all ordered words including repetitions. A real basis always means an orthonormal basis in which matrix entries are real.

## 2. Two conventions and a reduction

Work with a real space $V$ of Hermitian matrices spanned by the input matrices and $I$. Reality of traces up to length $L$ extends by expansion to products of at most $L$ elements of $V$. The cost of a real linear combination of words is at most the largest length used. Taking adjoints reverses words.

For an irreducible tuple on a space of dimension $m$, fix a unit vector $v$ and let $F_j$ be the complex span of words of length at most $j$ applied to $v$, including the empty word. Write $F_{-1}=0$. The dimensions strictly increase to $m$, since equality of consecutive spaces gives invariance. Write $h$ for the last layer and $r_j=\dim F_j-\dim F_{j-1}$. Each generator is block tridiagonal in the orthogonal layers, by Hermiticity.

Suppose $v$ is a simple eigenvector of a simple-spectrum pencil element $T$ on the current space of dimension $D$, possibly larger than its irreducible block. Its projector is a real polynomial in $T$ of degree $D-1$. Consequently
$$
\langle W_i v,W_jv\rangle,\qquad
\langle W_i v,H W_jv\rangle\quad(H\in V)
$$
are real when respectively $D-1+i+j$ and $D-1+i+j+1$ are at most $L$, for words of lengths $i,j$. In a layer-adapted basis selected from the words, diagonal entries are real automatically. Where all Gram entries are real, orthonormalization uses only real coefficients. In particular the entire block is real if $L\ge D-1+2m-2$, by bounding the two largest distinct basis-vector lengths by $m-1,m-2$. This is the block argument of [S].

Take a common orthogonal decomposition into irreducible blocks. A simple pencil remains simple on every restriction. Peel off blocks of size at most $d/2$ one at a time using the preceding argument and subtract their real traces. The cost is at most $2d-1$. If a block remains it has dimension $m>d/2$ and the same trace tests now hold on it alone.

On this last block, if $\dim(V/\mathbb R I)\le2$, choose at most two original generators spanning that quotient on the block. If one generator suffices we are done. Otherwise the two act irreducibly there. By the given pairwise hypothesis there is a conjugation on the original space commuting with both. Its image of the block is another invariant space of dimension $m$ and intersects the block nontrivially since $2m>d$. Irreducibility makes the two spaces equal. Restrict the conjugation and take a real orthonormal basis of its fixed space. All the restricted generators are real. This avoids assuming pairwise realifiability on an arbitrary smaller block.

Henceforth work just on this last irreducible block, with $\dim(V/\mathbb R I)\ge3$. We can use the budget $L_m=\max(2m-1,3m-6)$ since $L_m\le L_d$.

## 3. A root with two independent outgoing directions

There is a simple $T\in V$ with a unit eigenvector $v$ for which $\dim F_1\ge3$.

To see this, diagonalize any simple $T$ with eigenvalues $\lambda_i$. For $H,K\in V$ the skew array $B_{ij}=\operatorname{Im}(H_{ij}K_{ji})$ satisfies
$$
\sum_{ij}\lambda_i^a\lambda_j^b B_{ij}=0\qquad (0\le a,b\le m-1).
$$
Indeed when $a\ne b$ the word has length at most $2m-1$. For $a=b$ use skew symmetry. Inverting the two Vandermonde matrices shows that $B=0$. At each edge of the joint off-diagonal support graph, the complex entries of all the generators lie on one real line.

Suppose every eigenvector of every simple $T$ has $\dim F_1\le2$. At each vertex the off-diagonal columns then have complex span at most one. The edge conclusion makes their real span at most one too, by reading off any nonzero coordinate. The graph is connected by irreducibility. At adjacent vertices the kernels in $V$ of the respective off-diagonal column maps are identical, since each is the kernel of evaluation on the common edge. Thus $H\mapsto[T,H]$ has real rank one on $V$. This holds for every simple $T$ and hence the rank is at most one for every $T\in V$ by density (the discriminant is a nonzero polynomial).

Fix a simple $T$ and let $U$ be its commutant in $V$. It is abelian of codimension one. For $K\in V\setminus U$ the map $H\mapsto[K,H]$ on $U$ has rank at most one. Its kernel commutes with all of $V$ and therefore consists of scalars. It follows that $\dim V\le3$, a contradiction. This proves the assertion.

## 4. Detecting a phase on a single leaf

Suppose all matrices are real on a core of dimension $m-1$, with a last coordinate $\ell$ coupled only to one unit basis vector $p$ of the core. If the coupling entries $z_H=H_{p\ell}$ lie on one real line, rephase $\ell$. Otherwise choose $A,B$ with $\operatorname{Im}(z_A\overline{z_B})\ne0$. The real map $H\mapsto z_H$ has rank two. Since $\dim V\ge4$, its kernel contains a nonscalar. Subtracting the leaf diagonal gives a nonzero $D\in V$ supported on the real core.

Choose the shortest length $r$ with $D W p\ne0$ for a word $W$ of that length. The compressed core tuple is cyclic at $p$, since the orthogonal complement of its cyclic span would be invariant for the full tuple. In computing $D W p$, a visit to the leaf would leave a shorter segment from $p$ to $D$, annihilated by minimality. Formally one may first choose the minimal length using core compressions, then expand full words by inserting core and leaf projections. Thus $r\le m-2$, $DW$ is real and $DW\ell=0$. Put $M=W^\dagger D^2W$. It is a real symmetric core matrix and $M_{pp}>0$. Then
$$
\operatorname{Im}\operatorname{Tr}(MAB)=M_{pp}\operatorname{Im}(z_A\overline{z_B})\ne0 .
$$
This costs $2r+4\le 2m-1$ unless $r=m-2$. In that case $D$ kills a space of dimension at least $m-2$ in the core, by strict growth up to depth $r-1$ (use the zero space if $r=0$). Thus $D$ has rank one and $D^2=(\operatorname{Tr}D)D$. The cost drops to $2r+3=2m-1$. The two noncollinear couplings are therefore impossible.


## 5. Proof of (1)

Use the root of Section 3. Now $r_0=1,\ r_1\ge2$, so $h\le m-2$. For $m=3$ the full cost is at most $2+1+1+1=5$. For $m=4$ the two longest distinct basis vectors have lengths summing to at most three, giving cost at most seven. Suppose $m\ge5$.

* If $h\le m-3$, the cost is at most $(m-1)+2(m-3)+1=3m-6$.
* If $h=m-2$, the widths are $1,2,1,\ldots,1$. Take the core through layer $m-3$. Its Gram matrix and all compressed generators have real entries in the selected word basis, with cost at most $(m-1)+2(m-3)+1=3m-6$. Real orthonormalization preserves the flag. The last layer couples only to the one-dimensional penultimate one. Section 4 finishes the proof.

For completeness the matching lower bound in small dimensions is the lower bound of [S, Appendix C.1]. Here is an explicit finite-difference choice for its moments. Index $j=0,\ldots,d-1$, take $A=\operatorname{diag}(j)$, $u_j=1$ and $v_j=(-1)^j{d-1\choose j}(j+\mathrm i)$. Use $A,uu^\dagger,vv^\dagger$. Each pair is realifiable since a rank-one factor can be rephased after diagonalizing the other matrix. The cross moments $u^\dagger A^p v$ vanish through $d-3$, are real nonzero at $d-2$ and have nonzero imaginary part at $d-1$, by taking finite differences. A trace with both rank-one labels factors into scalar transitions around a cycle. Crossings occur in opposite pairs. A nonzero product requires powers of at least $d-2$ at each crossing. Through length $2d-2$ two such crossings can only have equal minimal powers, giving real trace. At length $2d-1$ use the two different powers $d-2,d-1$. Adding identities and normalizing gives strictly positive states, preserving the first nonreal length by expansion in both directions. Adjoin extra distinct mixtures of the first state with $I/d$ for larger $n$.

## 6. What would be needed to attain $3d-6$?

Let $d\ge6$ and suppose all tests through $3d-7$ pass but there is no common real basis. The tuple must be irreducible: the reduction in Section 2 and Sections 3–5 work on every smaller remaining majority block within this budget. Choose a root from Section 3. A height at most $d-4$ would suffice for reality. Height $d-2$ is again handled by the leaf argument: in its core the two largest lengths sum to at most $(d-3)+(d-4)$, enough at $3d-7$. Height $d-3$ with a singleton last layer also has this bound. Thus the widths must be
$$
1,2,1,\ldots,1,2,\qquad h=d-3 .
$$
The Gram cost $(d-1)+2h=3d-7$ is available. All entries except those internal to the last plane are real in a layer basis. Denote the preceding singleton by $p$, and let $b_H\in\mathbb R^2$ be the column from $p$ to the plane. These columns span the plane by growth. Write $H_t$ for the last two-by-two compression.

In fact **every** $D\in V$ with $b_D=0$ must satisfy its tail characteristic polynomial on the entire space:
$$
D^2-(\operatorname{Tr}D_t)D+(\det D_t)I=0 . \tag{2}
$$
For otherwise the left side $E$ is a nonzero real core matrix of cost at most two. As in Section 4 take a shortest word with $EWp\ne0$. The core of size $d-2$ is cyclic at $p$. We have $r\le d-3$ and $M=W^\dagger E^2W$ is supported on the core, real, with $M_{pp}>0$. Here too any visit to the terminal plane requires a return through $p$ with fewer than $r$ steps left. Choose $B$ with nonreal $B_t$ (otherwise we are done), and $A,C$ with independent $b_A,b_C$. The only nonreal contribution in the core compression of $ABC$ is through the terminal plane:
$$
\operatorname{Im}\operatorname{Tr}(MABC)=M_{pp}\operatorname{Im}(b_A^\top B_t b_C)\ne0 .
$$
The cost is at most $2r+7\le2d-1$ for $r\le d-4$. At $r=d-3$, $E$ has rank one as above, saving two units and giving $2d-1$. This proves (2). In particular the restriction to the plane is injective on $\ker b$ by Hermiticity, so $\dim V\le 2+4=6$ is necessary. With at least seven real linearly independent elements in the span including $I$, length $3d-7$ suffices.

This remaining two-dimensional obstruction is a necessary pattern, not an example attaining the upper bound. The argument supplies no exclusion of all matrices satisfying (2).

## 7. A further all-dimension case

If two original states act irreducibly and a real pencil in those two has simple spectrum, $2d-1$ suffices on that subclass. In their common real basis, diagonalize the pencil by a real orthogonal transformation. For each eigenvector $e_i$, all words in this pair up to length $d-1$ applied to $e_i$ span, by cyclicity. They are real vectors. For any new state $H$, $\langle e_i,HWe_i\rangle$ is real by the projector test at cost $(d-1)+1+(d-1)$. This makes each row of $H$ real. This extra pair hypothesis does not follow from a simple pencil in the full tuple.

## References and verification

* [S] J. Shen, S.-M. Fei and S. Ma, [Detecting set imaginarity via Bargmann invariants](https://arxiv.org/abs/2612.46435), Theorems 1 and 3, Appendices A and C.1, and the question in Section III.
* [Background on the simple-spectrum test](https://arxiv.org/abs/2612.22054), supplemental results on spectral nondegeneracy.
* [Checks](check.py) evaluate the finite-difference construction, the flag budget and the extremal rank-one shortening. The dimension-independent assertions above are proved algebraically.

