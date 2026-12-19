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

Write $h=n^{-1/3}$, $s_n=n^{1/6}/(2\sqrt2)$, $a_0=2\sqrt2/\pi$ and $L_n(A)=s_n(W_n-R_n(A))$. For both optima we show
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
 A_j=a_0\sqrt h\sum_{i\le j}q_i^2,\quad
 D_j=a_0\sqrt h\sum_{i\le j}q_{n-i}^2,\quad T=D_m,\quad F_j=\Phi(D_j,T),\quad U_j=S_{n-j}.
$$
The letter $A$ without subscript is the interaction. Prefixes at $-1$ are zero. Mark high rows $n-j$ in order of increasing $j$ whenever a row increases the span of the previous ones. Denote the last mark through $j$ by $l(j)$, or $-1$ if absent. Then
$$
 \#\{\text{marks}\}\le\operatorname{rank}(A)/2,\qquad A_{l(j)}/4\ge F_j . \tag{3}
$$
These are the marked cuts of [the source note](https://github.com/DelicateNorman/separable-rank-wigner/blob/744c354240d364de39468bc56fcab23d65ce0cfb/proof.md), sections 4 and 7. Here are the details and the converse needed in the construction.

The high-high block vanishes. A nonsingular minor of order $r$ in the high-to-low block gives an invertible principal block of order $2r$ by adjoining the corresponding low coordinates. All high rows through $j$ are supported in columns through $l(j)$. Normalize $q$ in Euclidean norm to $z$ and write $A=zz^t+R$, $P=1-zz^t$. On two copies the block matrix with diagonals $P/2$ and off-diagonal $R,R^t$ is positive semidefinite by the spectral condition. On a zero rectangle of $A$ formed by the complement of a low prefix and a high prefix, denote the two prefix fractions of squared norm by $H,B$. The determinant on the two restricted directions gives
$$
 4(1-H)B\le H(1-B),\quad\text{equivalently}\quad H\ge4B/(1+3B).
$$
Using the full low and high prefixes at $m$ gives $B\le1/3$ since $H+B\le1$. The total scaled norm is thus at least $3T$. Applying the rectangle test to every marked cut gives (3).

Conversely take disjoint unit low vectors and disjoint unit high vectors, $r$ of each, on opposite sides of the split. Put them in low order followed by reverse high order. Allow high packet $j$ to couple only to low packets through $j$ and allow all low-low entries. Require the displayed prefix tests at the paired cuts in the packet coordinates. These are sufficient. Indeed in dimension $2r$ the forbidden entries form the triangle $i+j>2r-1$ with zero-based indices. The other cuts are the transposed rectangles. Start with a Gram realization of the second copy of $P/2$, and insert first-copy indices in decreasing order. The prescribed neighbors are the earlier insertions and a terminal segment of the second copy. Their joint Gram matrix with the new vector is prescribed on a rectangle and is positive semidefinite by the displayed test, since the off-diagonal block there is minus the outer product of the restricted vectors. The test is automatic on orthogonal complements and when one restricted vector vanishes. Extend by isometry of Gram realizations, adding a new dimension if needed. The completed block matrix remains positive after averaging with its copy interchanged, giving symmetric $R$ with $Rz=0$, norm at most $1/2$. Extend the resulting interaction by zero off the packet span. In [upper.md](upper.md) every allowed product also obeys the original triangle. Signs inside the packets are arbitrary.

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
