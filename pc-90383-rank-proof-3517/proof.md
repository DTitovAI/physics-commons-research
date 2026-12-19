# The second loss at the cube-root separable-rank budget

Denis Titov · Independent researcher · [PC-90383](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90383)

## Answer

In the finite-matrix formulation of the question the limit is **strictly positive and finite**. The following characterization uses a scalar profile and a one-dimensional maximization independent of matrix size. Computability is proved below.

Use the first-loss functional from [Zhang and Cui, sections 5–6](https://github.com/DelicateNorman/separable-rank-wigner/blob/744c354240d364de39468bc56fcab23d65ce0cfb/proof.md). For locally absolutely continuous $u$ with $u(0)=1$ put
$$
 B(x)=\int_0^x u'^2,\quad t=B(\infty),\quad
 \Phi(b,t)=bt/(b+t),\qquad
 J(u)=\int_0^\infty [u^2+\Phi(B(x),t)/x^2]\,dx .
$$
Use $\Phi(b,\infty)=b$ and $\Phi(0,0)=0$. Only finite costs enter. Write $I=\inf J$. There is a unique minimizer $u$. Set
$$
 v=-u',\quad b(x)=B(x)/t,\quad Z(x)=v(x)/(1+b(x)),\qquad c(x)=Z(x)^2/x^2 .
$$
For $a\ge0$ define
$$
 g_a(c)=\inf_{k=1,2,\dots}\left[c(k-1)+a/k\right],
 \qquad
 K=\max_{a\ge0}\left[\int_0^\infty g_a(c(x))\,dx-a\right]. \tag{1}
$$
My answer is
$$
 \boxed{\displaystyle\lim_{n\to\infty}\sqrt n\,(M_n-M_{n,2\lfloor n^{1/3}\rfloor})=2\sqrt2\,K .}
$$
In particular the integer $k$ in (1) should not be relaxed to a real variable. It is a local spacing in mesh cells, not the matrix rank.

The ingredients are [uniqueness and evaluation of the profile](profile.md), [a lower bound for every matrix](lower.md) and [recovery by actual symmetric matrices](upper.md). These files form one proof.

## Common expansion

Write $h=n^{-1/3}$, $s_n=n^{1/6}/(2\sqrt2)$, $\gamma_*=2\sqrt2/\pi$ and $L_n(A)=s_n(W_n-R_n(A))$. For both optima we show
$$
 \inf L_n= I +h\left(-\frac12+\frac14\int_0^\infty c(x)\,dx+K_{\rm rank}\right)+o(h),
 \tag{2}
$$
where $K_{\rm rank}=0$ with unrestricted rank and $K_{\rm rank}=K$ at the prescribed budget. Subtraction gives the stated coefficient since $\sqrt n\,h/s_n=2\sqrt2$. The distinction between the two terms involving $c$ is essential. The common quarter-cell correction is already present without any rank restriction.

In fact $\int c=1$. With $w$ from (4) one has $(wv)'=-u$ and
$
 (u^2-wv^2)'=w'v^2=-c .
$
The endpoints are 1 and 0 by (4)–(5), so the common coefficient is $-1/4$. This identity is an additional check independent of the spacing problem.

## Matrix inputs

Use the given $h_i=p_i(0)^2$ and $d_i$. Thus $d_i=2\sqrt2\,\Gamma(i+1)/\Gamma(i+3/2)$ and $d_i h_i=8/(\pi(i+1/2))$. Write $\alpha_i=S_i-S_{i-1}=\sqrt{h_i}q_i$, with $S_{-1}=0,S_n=1$. Let $m=\lfloor(n-1)/2\rfloor$. For $0\le j\le m$ set
$$
 A_j=\gamma_*\sqrt h\sum_{i\le j}q_i^2,\quad
 D_j=\gamma_*\sqrt h\sum_{i\le j}q_{n-i}^2,\quad T=D_m,\quad F_j=\Phi(D_j,T),\quad U_j=S_{n-j}.
$$
The letter $A$ without subscript is the interaction. Prefixes at $-1$ are zero. Mark high rows $n-j$ in order of increasing $j$ whenever a row increases the span of the previous ones. Denote the last mark through $j$ by $l(j)$, or $-1$ if absent. Then
$$
 \#\{\text{marks}\}\le\operatorname{rank}(A)/2,\qquad A_{l(j)}/4\ge F_j . \tag{3}
$$
These are the marked cuts of [the source note](https://github.com/DelicateNorman/separable-rank-wigner/blob/744c354240d364de39468bc56fcab23d65ce0cfb/proof.md), sections 4 and 7. Here are the details and the converse needed in the construction.

### Necessity of the marked cuts

The high indices $n-j$ for $0\le j\le m$ have a zero high-high block, and their rows vanish outside low columns $0,\ldots,m$. The marked rows form a basis of their row space. If there are $r$ marks, choose $r$ low columns yielding an invertible minor $C$ on these rows. The principal block on the chosen low indices and marked high indices has the form $\left(\begin{smallmatrix} *&C^t\\ C&0\end{smallmatrix}\right)$ and is invertible, by solving its homogeneous equations starting with the lower rows. Thus $2r\le\operatorname{rank}A$. By the triangle each marked row has support through its own mark, so all high rows through $j$ are supported in columns through $l(j)$, including the case of no marks.

Normalize $q$ in Euclidean norm to $z$, write $A=zz^t+R$ and $P=I-zz^t$. Then $Rz=0$ and $\|R\|\le1/2$, so $P/2\pm R\succeq0$. Equivalently the two-copy block matrix with diagonals $P/2$ and off-diagonal blocks $R,R^t$ is positive semidefinite, by taking the sum and difference of the two copies. Fix a zero rectangle of $A$ with rows complementary to a low prefix and columns in a high prefix. Write $H,B$ for the fractions of squared norm on these two prefixes. The rectangle of $R$ equals the negative outer product of the restrictions of $z$. On the two restricted unit directions the diagonal entries are $H/2,(1-B)/2$ and the off-diagonal entry is $-\sqrt{(1-H)B}$. Therefore
$$
 4(1-H)B\le H(1-B),\qquad H\ge\frac{4B}{1+3B}.
$$
If one restricted direction vanishes the inequalities hold directly. Using both full prefixes at $m$ gives $H+B\le1$ and hence $(1-3B)(1+B)\ge0$. Thus $Q_*=\gamma_*\sqrt h\,\|q\|^2\ge3T$. At a marked cut, $H=A_{l(j)}/Q_*$ and $B=D_j/Q_*$. This yields
$$
 \frac{A_{l(j)}}4\ge \frac{Q_*D_j}{Q_*+3D_j}
 \ge \frac{TD_j}{T+D_j}=F_j .
$$
Use zero for the last expression when $T=0$. This proves (3).

### Sufficiency on the packet space

Let $N=2r$, $r\ge1$. Use orthonormal packets in order $L_1,\ldots,L_r,H_r,\ldots,H_1$, with matrix coordinates numbered $0,\ldots,N-1$. All low-low entries are allowed. High packet $H_j$ may couple only to $L_1,\ldots,L_j$. Thus precisely the entries $i+j\ge N$ in zero-based coordinates are forbidden for the **interaction**. Write $z$ for any real unit vector in packet coordinates, $P=I-zz^t$, and define
$$
 H_p^*=\sum_{j=0}^{p-1}z_j^2,\qquad B_p^*=\sum_{j=N-p}^{N-1}z_j^2,\qquad 0\le p\le r .
$$
Assume $4(1-H_p^*)B_p^*\le H_p^*(1-B_p^*)$ at each paired cut. We construct a symmetric $R$ with $Rz=0$, $\|R\|\le1/2$ and $R_{ij}=-z_i z_j$ for $i+j\ge N$. This makes $zz^t+R$ vanish in the required triangle.

**Rectangle tests.** Seek a positive semidefinite matrix
$$
 \mathcal G(X)=
 \begin{pmatrix}P/2&X\\ X^t&P/2\end{pmatrix},
 \qquad X_{ij}=-z_i z_j\quad(i+j\ge N).
$$
At first $X$ need not be symmetric. For each $0\le i<N$, form suffixes $I_i=[i,N)$ in the first copy and $J_i=[N-i,N)$ in the second, taking integer indices. Every cross entry on $I_i\times J_i$ is prescribed. For $i\le r$ their squared masses are $1-H_i^*$ and $B_i^*$. For $i>r$ exchange the two copies and use $p=N-i$ to obtain the same description. With $p=\min(i,N-i)$ the restriction of $\mathcal G$ to these suffixes is $1/2$ times the identity on the two perpendicular complements of the restricted $z$ vectors. On their normalized directions, after the possible exchange, it is
$$
 \begin{pmatrix} H_p^*/2&-\sqrt{(1-H_p^*)B_p^*}\\
 -\sqrt{(1-H_p^*)B_p^*}&(1-B_p^*)/2
 \end{pmatrix}.
$$
Both diagonal entries and its determinant are nonnegative by hypothesis. When a restricted vector is zero, including an empty suffix, the cross block vanishes and both diagonal blocks are principal submatrices of $P/2$. This handles singular cuts as well.

**Gram insertion.** Realize the entire second copy of $P/2$ by Gram vectors. Insert the first-copy vectors in order $N-1,\ldots,0$. On inserting index $i$ the neighbors with prescribed inner products are exactly the first-copy indices greater than $i$ and the second-copy indices in $J_i$. Their mutual products are already fixed, including all cross pairs since $j>i$ and $k\in J_i$ imply $j+k\ge N$. Their Gram matrix with the new vector is exactly the positive semidefinite suffix matrix just tested. Take a temporary Gram realization of that matrix. Sending the temporary neighbors to the corresponding existing vectors gives an isometry of their spans, since every linear combination has the same squared norm in both realizations. In particular the map is well defined for linearly dependent neighbors. Project the new temporary vector onto their span, map that projection by the isometry, and add an orthogonal vector of the length of the residual in a new ambient direction if needed. This preserves its diagonal entry and all prescribed products. Its remaining products with existing vectors are free. All previously inserted vectors are unchanged. The enlarged matrix is a Gram matrix, so positivity is preserved at each step. This constructs $\mathcal G(X)$.

**Symmetry and rank.** Interchanging the two copies is an orthogonal congruence, giving $\mathcal G(X^t)\succeq0$. Their average $\mathcal G(R)$ with $R=(X+X^t)/2$ is positive semidefinite by convexity and retains every prescribed cross entry by symmetry of the pattern and data. Splitting into equal and opposite copies gives $P/2\pm R\succeq0$. Their quadratic forms on $z$ add to zero, so both vanish there. A positive semidefinite matrix annihilates a vector on which its quadratic form vanishes, by taking its square root. Thus $Rz=0$, and $|y^tRy|\le y^tPy/2\le\|y\|^2/2$ for every $y$. It follows that $zz^t+R$ has simple eigenvalue $1$ on $z$ and all other eigenvalues in $[-1/2,1/2]$.

If $U$ has the physical packet vectors as columns, $U^tU=I_N$, then $U(zz^t+R)U^t$ has these eigenvalues on the packet span and zero on its orthogonal complement. Its rank is at most $N=2r$, regardless of the auxiliary dimension used for the Gram vectors. Section 2 of [upper.md](upper.md) verifies the paired cuts, support, eigenvector overlap and count for the construction.

## The spacing problem

The profile proof gives $c>0$, real analytic on $(0,\infty)$, bounded at zero and exponentially decreasing in the sense of an upper bound at infinity. For $a>0$ a minimizing integer in (1) satisfies
$$
 k(k-1)\le a/c(x)\le k(k+1).
$$
Ties have measure zero by analyticity and nonconstancy. Thus the derivative of the objective in (1) is $\int 1/k(x)\,dx-1$, by dominated convergence locally in $a>0$, using $1/k\le\sqrt{2c/a}$. The integral tends to infinity as $a\downarrow0$ and to zero as $a\to\infty$. The objective is concave, continuous at zero since $0\le g_a(c)\le 2\sqrt{ac}$ by rounding up $\sqrt{a/c}$, and vanishes there. Hence a finite positive maximizing $a$ exists and $0<K<\infty$. At a maximum the selected integer function obeys
$$
 \int 1/k=1,\qquad \int c(k-1)=K.
$$
Any integral with $\int 1/k\le1$ costs at least $K$ by (1). This is also the dual lower bound we use for nonuniform discrete partitions. For the recovery proof one may approximate this optimum with strict slack and polynomially bounded spacings, as shown there.

## Consequence for other fixed budget factors

The same proof works with $2\lfloor\rho n^{1/3}\rfloor$ for each fixed $0<\rho<\infty$. Replace $-a$ in (1) by $-\rho a$, and call the new maximum $K(\rho)$. The derivative is now $\int 1/k-\rho$, with both endpoint signs unchanged. The lower bound uses $\sum h/k_i\le\rho$, and recovery requires strict slack below $\rho$. The same small changes of block length give this slack at arbitrarily small extra cost. All mesh estimates hold for fixed choices of those changes. For the enclosure in [profile.md](profile.md) the upper bound on the search parameter can be replaced by $1024/\rho^2$.

In particular, with $C=\int\sqrt c$, the arithmetic-geometric mean inequality and rounding give
$$
 C^2/\rho-1\ \le\ K(\rho)\ \le\ C^2/\rho .
$$
Indeed $2\sqrt{ac}-c\le g_a(c)\le 2\sqrt{ac}$ and $\int c=1$. This comparison concerns the resulting limit function. It makes no uniform assertion for $\rho$ varying with $n$.
