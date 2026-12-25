# The diagonal quantum Ramsey number is asymptotic to the cube

Write $M_k=M_k(\mathbb C)$. A complex linear subspace of $M_n$ containing the identity and closed under adjoints is an operator system. For a subspace $S$, its compression is the linear space of restrictions of the forms $u^* A v$ to $u,v\in S$, equivalently the matrices in an orthonormal basis of $S$. The $k$-dimensional spaces yielding dimensions $k^2$ and 1 are the cliques and anticliques, respectively. Write $QR(k,k)$ for the least ambient dimension forcing one of the two for every operator system. This property persists in larger dimensions by first compressing to any fixed subspace of the given dimension.

**Theorem.** For $k\ge2$,
$$
 (k-1)(k^2-1)+1\ \le\ QR(k,k)\ \le\ k^3+k-1.
$$
In particular $QR(k,k)/k^3\to1$. For $k=1$ the answer is 1.

The ingredient that connects the two scales is a compression of small codimension in the absence of a clique. We prove it first. All ranks and dimensions in this part are complex.

## 1. Compressing a large space of matrices

**Lemma.** Let $V\subset M_n$ be any linear space and $n\ge k$. Unless some rank $k$ orthogonal compression has image $M_k$, there exists a subspace $S\subset\mathbb C^n$ of codimension at most $2(k-1)$ on which the compressed space has dimension at most $k^2-1$.

Take independent matrices $X$ of size $n\times k$ and $Y$ of size $k\times n$. Let $r$ be the maximum rank of
$$
 L_{X,Y}: V\longrightarrow M_k,\qquad A\longmapsto YAX .
$$
The maximum persists on a nonempty open set, by an $r$-rowed minor in fixed bases. If $r=k^2$, such a minor is a nonzero polynomial. It cannot vanish for all $Y=X^*$. Indeed the substitution $X=U+iW,\ Y=(U-iW)^T$ is invertible over the complex numbers, and a complex polynomial vanishing for every real $U,W$ is zero. At a resulting pair $X,X^*$ with full image, $X$ is injective, since otherwise all compressed matrices have a common null vector. Replacing it by $X(X^*X)^{-1/2}$ gives the required orthogonal compression by an invertible congruence.

Suppose $r<k^2$. Near a maximizing pair $X_0,Y_0$ choose a nonzero matrix $C=C(X,Y)$ holomorphically such that
$$
 \operatorname{tr}(C Y A X)=0\quad(A\in V).
 \tag{1}
$$
Indeed, use the $r$ rows with the fixed nonsingular minor as a row basis of the matrix of $L$. Express any other row in that basis using just the pivot columns. Subtract this combination from that row to obtain a row relation with a coefficient 1, valid on all columns. Its coefficients are rational with nonvanishing denominator locally. Represent the relation by the nondegenerate bilinear trace pairing. The case $r=0$ uses any constant nonzero $C$. Fix a row $b$ and column $d$ with $b C(X_0,Y_0)d\ne0$, and divide the entire matrix function by $b C d$, so throughout the neighborhood
$$
 b C(X,Y)d=1.
 \tag{2}
$$

Keep this choice fixed for **all** $A\in K=\ker L_{X_0,Y_0}$. For an ambient column $v$ and row $u$ put
$$
 X=X_0+t v b,\qquad Y=Y_0+s d u,\qquad
 C=C_0+t C_x(v)+s C_y(u)+\cdots .
$$
Here the two first coefficients are complex linear in their arguments. Take the coefficient of $st$ in (1). The mixed coefficient of $C$ multiplies the zero matrix $Y_0 A X_0$. The three remaining terms, using (2) and cyclicity of trace, give
$$
 0=uAv+uAX_0 C_x(v)d + b C_y(u)Y_0 A v. \tag{3}
$$
The map $v\mapsto C_x(v)d$ has image in $\ker b$, and $u\mapsto b C_y(u)$ has image in the rows killing $d$, both by differentiation of (2). Each therefore has rank at most $k-1$. Define
$$
 S=\{v:C_x(v)d=0,\quad b C_y(v^*)=0\}.
$$
The second condition is conjugate linear, with a complex linear kernel of the same codimension as its row counterpart. Thus $\operatorname{codim} S\le 2(k-1)$. Taking $u=w^*$ for **any** $w\in S$ and $v\in S$ gives $w^* A v=0$ for every $A\in K$. Consequently compression to $S$ factors through $V/K$, of dimension $r$. This proves the lemma.

## 2. Scalar compression

We use a weaker version of the variational scalar-compression result of Yuxuan Zhang [3]. Here is the argument for the strict inequality we need.

If an operator system on $\mathbb C^m$ has complex dimension $a$ and $m>ak$, it has a rank $k$ scalar compression. Choose a Hermitian basis $H_1,\ldots,H_a$, possible by taking the real form of self-adjoint elements. For isometries $Q:\mathbb C^k\to\mathbb C^m$, put $B_j=Q^*H_jQ$ and minimize
$$
 F(Q)=\sum_j\left\|B_j-k^{-1}\operatorname{tr}(B_j)I_k\right\|_{\rm HS}^2
$$
on the compact set of such frames. At a minimizer pick a unit vector $y$ perpendicular to all columns of all $H_j Q$, possible by the dimension inequality. Since $I_m$ is in their operator span, $y\perp\operatorname{ran}Q$.

For each $i$ separately replace column $q_i$ by $\sqrt{1-t}\,q_i+\sqrt t\,y$ for $0\le t\le1$, always starting at the same minimizing frame. In one summand write $B=B_j$, $h=y^*H_j y$, $\mu=\operatorname{tr}B/k$. Only the $i$-th diagonal entry changes, to $B_{ii}+t(h-B_{ii})$, and off-diagonal entries meeting index $i$ acquire a factor $\sqrt{1-t}$. Thus its right derivative at zero is
$$
 2(B_{ii}-\mu)(h-B_{ii})-2\sum_{\ell\ne i}|B_{i\ell}|^2.
$$
Summing in $i$ cancels the term with $h$ and gives $-2\|B-\mu I\|_{\rm HS}^2$. Summing also in $j$ gives $-2F(Q)$. Each of the $k$ variations of the total objective has nonnegative derivative, hence $F(Q)=0$. This proves the assertion.

## 3. Matching leading terms

Set $n=k(k^2-1)+2(k-1)+1=k^3+k-1$. Without a clique, the lemma gives an operator system on $m\ge k(k^2-1)+1$ dimensions of dimension $a\le k^2-1$. Section 2 supplies an anticlique. Compression in a subspace followed by compression in a smaller one is compression in that smaller subspace.

For the lower bound use Weaver's projection construction [2]. Split $(k-1)(k^2-1)$ coordinates into $k^2-1$ blocks of size $k-1$. Their orthogonal projections span an operator system with dimension below $k^2$. On a rank $k$ anticlique each compressed projection would be scalar of rank at most $k-1$, hence zero. Their sum compresses to the identity, a contradiction. This proves both bounds and the limit. No exact finite formula is asserted.

## Provenance

1. N. Weaver, [A “quantum” Ramsey theorem for operator systems](https://arxiv.org/abs/1601.01259), Theorem 4.5, gives the earlier degree-eleven bound.
2. N. Weaver, [The “quantum” Turán problem for operator systems](https://arxiv.org/abs/1802.07394), introduction and Proposition 2.1, gives the block obstruction.
3. Y. Zhang, [Scalar compressions and asymptotically optimal tough error models](https://yuxuanzhang1995.github.io/agentic-research/tough-error-models/), gives the scalar-compression variational method and a stronger dimension threshold. See also [PC-862, submission 945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945) for further improvements in certain regimes. No sharpened endpoint is used here.
4. For the distinct fixed-rank question see [Allen and Kornell](https://arxiv.org/abs/2507.04128), Theorem 2.6. For the rank-two scalar problem see [Liu](https://arxiv.org/abs/2612.14414).

Section 1 and its use to obtain the diagonal asymptotic are the proposed contribution.

A related second-order method appears in A. Sahmoud, [Upper Quantum Turán Numbers](https://arxiv.org/abs/2612.30075), Sections 3.3.3–3.4. That paper uses a Hermitian incidence relation and second derivatives to prove surjectivity of a compression of the **orthogonal complement** and to bound the total dimension of a clique-free system. Section 1 above varies two independent frames and obtains a common subspace on which the **original space** has compressed dimension below $k^2$, regardless of the ambient dimension. We do not infer this compression bound from the total dimension bound.
