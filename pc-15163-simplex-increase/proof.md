# Strict increase of the simplicial density in every hyperbolic dimension

**Theorem.** In curvature $-1$, let $d_n(r)$ be the fraction of a regular geodesic $n$-simplex of side $2r$ covered by the balls of radius $r$ about its vertices. For each integer $n\ge2$ it is strictly increasing on $0<r<\infty$.

For $n=2,3$ we invoke the established strict monotonicity results recorded by Marshall, p. 32. Below we prove positive derivative for every $n\ge4$. The finite part uses [check.py](check.py) with integers and rationals. It bounds whole intervals including the two limiting parameter values. It does not test sample radii.

## 1. A ratio of three expectations

Write $c=\cosh(2r)$, $x=1-1/c$, $s=\sinh r$, so $2s^2=cx$ and $x$ increases from 0 to 1. For uniform barycentric coordinates $(t_1,\ldots,t_m)$, nonnegative with sum 1, set
$$
T_m=\sum t_i^2,\qquad D_m(z)=\mathbb E(1-zT_m)^{-m/2}.
$$
Independently let $Y$ have density $ny^{n-1}$ on $(0,1)$. Put
$$
A(x)=D_n(x-1),\qquad
B(x)=\mathbb E[1-x(1-Y^2/2)]^{-1/2},\qquad
D(x)=D_{n+1}(x).
$$
We claim
$$
d_n(r)=(n+1)2^{-n/2}\frac{A(x)B(x)}{D(x)}. \tag{1}
$$

Here are the volume factors. Use the hyperboloid model with positive timelike norm squared, and write $J$ for the all-ones matrix. The vertices have Gram matrix $G=cJ-(c-1)I$. Radial projection of their positive combinations parametrizes the simplex. In the first $m-1$ barycentric coordinates the volume element is
$$
\sqrt{|\det G|}\,(t^\top Gt)^{-m/2}\,dt_1\cdots dt_{m-1}
$$
for $m=n+1$. Indeed the columns $t,e_i-e_m$ have determinant of absolute value one. After mapping to the vertex basis, normalize the radial column and differentiate the normalized vector. Each column acquires a factor $(t^\top Gt)^{-1/2}$, and the radial additions to the derivatives disappear in the determinant. The normalized radial column has unit norm and is orthogonal to all derivatives. The same argument works for a spherical simplex with positive definite Gram matrix. Integrating and using the two eigenvalues of $G$ gives the simplex volume
$$
\frac{\sqrt{n+1-x}\ x^{n/2}}{n!}D(x).
$$

At a vertex, projecting the other vertices to its tangent space and normalizing gives mutual Euclidean inner product $c/(c+1)$. Thus a common rescaling gives the link Gram matrix $J+(1-x)I$ of size $n$. Its spherical area is
$$
\frac{\sqrt{n+1-x}\,(1-x)^{(n-1)/2}}{(n-1)!}A(x).
$$
For any point of the opposite face, take its unnormalized convex combination of the other vertices. Its squared timelike norm is at most $c$ and its product with the chosen vertex is $c$. Thus the distance to the normalized point has hyperbolic cosine at least $\sqrt c>\cosh r$. Each sector extends to radius $r$ without truncation. Substituting $\sinh u=s y$ gives
$$
\int_0^r\sinh^{n-1}u\,du=s^n\sqrt{1-x}\,B(x)/n.
$$
The balls have disjoint interiors. Multiplication by the link area and by $n+1$, followed by division by the simplex volume, proves (1).

Every positive kernel above has convex logarithm in $x$. Hölder's inequality gives log convexity of each expectation. Thus on any interval $[l,b]\subset[0,1]$ it suffices to prove
$$
A'(l)/A(l)+B'(l)/B(l)>D'(b)/D(b). \tag{2}
$$
At the endpoints we use one-sided limits. Finiteness for $D,D'$ at 1 is proved below. The radial factor has finite value and derivative there for $n\ge4$ by direct integration (the derivative integrand is $O(y^{n-4})$ near zero).

## 2. Series and derivative tails

Write $(a)_k$ for the rising factorial. With $a=m/2$, let $d_{m,k}=(a)_k\mathbb E T_m^k/k!$. Integration of the multinomial expansion using $\mathbb E\prod t_i^{p_i}=\prod p_i!/(m)_{\sum p_i}$ yields
$$
d_{m,k}=\frac{f_{m,k}}{\prod_{i=0}^{k-1}(m+1+2i)},\quad
f_{m,k}=[z^k]F(z)^m,\quad F(z)=\sum_{i\ge0}(2i-1)!!z^i.
$$
Here $(-1)!!=1$ and $F$ is only formal. From $F=1+zF+2z^2 F'$ we obtain
$$
f_{m,k}= f_{m-1,k}+\frac{m+2k-2}{m} f_{m,k-1}\quad(k\ge1).
$$
Start with $f_{0,k}=\mathbf1_{k=0}$ and $f_{m,0}=1$. The resulting $d_{m,k}$ are the coefficients of $D_m$ at zero. For $B$, the coefficients are $(1/2)_kp_k/k!$ where $p_k=\mathbb E(1-Y^2/2)^k$. Integrating the derivative of $y^n(1-y^2/2)^k$ gives
$$
p_0=1,\qquad p_k=(n2^{-k}+2kp_{k-1})/(n+2k).
$$

For $m\ge6$ and $k\ge1$, weighted Jensen gives $T_m^k\le\sum_i t_i^{k+1}$, hence
$$
d_{m,k}\le(k+1)\frac{(a)_k}{(m+1)_k}=(k+1)\mathbb E Z^k,\qquad Z\sim\operatorname{Beta}(a,a+1).
$$
Consequently $\sum_{k\ge K}k d_{m,k}\le R_m(K)$ where
$$
R_m(K)=\frac{(a)_K}{(m+1)_K}\frac{m+K}{a}
\left[K(K+1)+\frac{2(K+1)(a+K)}{a-1}
+\frac{2(a+K)(a+K+1)}{(a-1)(a-2)}\right].
$$
Indeed sum $k(k+1)z^k$ from $K$ as $z^K$ times
$K(K+1)/(1-z)+2(K+1)z/(1-z)^2+2z^2/(1-z)^3$, then take beta integrals.

For $m=5$ use a sharper estimate. Where $u=\max t_i\le9/10$, $T_m\le9/10$. Otherwise $T_m\le u^2+(1-u)^2\le1-(9/5)(1-u)$. Each coordinate has density $4(1-u)^3$. Sum over the five possible large coordinates, substitute $v=(9/5)(1-u)$ and extend the integral to $v=1$. This yields
$$
\mathbb E T_5^k\le (9/10)^k+5(5/9)^4 k!/(5)_k.
$$
For the first contribution to the derivative sum the ratio of successive terms is $(9/10)(1+a/k)$. For the second use $\operatorname{Beta}(a,a)$ and sum $kz^k$. Thus with $a=5/2$ and $K>9a$ we may take
$$
R_5(K)=\frac{K(9/10)^K(a)_K/K!}{1-(9/10)(1+a/K)}
+5(5/9)^4\frac{(a)_K}{(5)_K}\frac{4+K}{a-1}
\left(K+\frac{a+K}{a-2}\right).
$$
The positive series converge with finite first derivatives up to 1 in all cases needed.

## 3. All $n\ge80$

At $x=0$ set $T=T_n$, $a=n/2$, $f(t)=(1+t)^{-a}$, and let $\mathbb E_f$ denote expectation tilted by $f(T)$. The same simplex moments give
$$
\mathbb ET=\frac2{n+1},\quad \mathbb ET^2=\frac{4(n+5)}{(n+1)(n+2)(n+3)}\le\frac4{n^2},\quad
\operatorname{Var}T=\frac{4(n-1)}{(n+1)^2(n+2)(n+3)}\le\frac4{n^3}.
$$
Convexity gives $\mathbb Ef\ge f(\mathbb ET)>e^{-1}>1/3$. With an independent copy of $T$, the half-expectation of the product of the two differences gives $\operatorname{Cov}(T,f)\ge-a\operatorname{Var}T$ by the Lipschitz bound. Likewise $\operatorname{Cov}(T^2,f)\le0$. Thus
$$
A'(0)/A(0)=a\mathbb E_f[T/(1+T)]\ge
a\left(\frac{2}{n+1}-3a\frac4{n^3}-\frac4{n^2}\right)\ge1-\frac6n.
$$
Also $B'(0)/B(0)\ge1/4$. At the other endpoint, now with $m=n+1$,
$$
D(1)\ge\left(\frac{m+1}{m-1}\right)^{m/2}\ge e>27/10
$$
by Jensen and $\operatorname{arctanh}(u)\ge u$.

To bound $D'(1)$ from above, use $M=80$ and $K=16$. In the first fifteen coefficients of $D_m$ group monomials by the number $j$ of positive indices. Use $\binom mj\le m^j/j!$ and bound the denominator by $m^k$ from below. Since $j\le k$, replacing $m^{j-k}$ by $M^{j-k}$ increases the bound. For the rest, $R_m(K)\le (M+1)R_M(K)/M$ term by term in the beta moment sum. Indeed in the product $(m/2+i)/(m+1+i)$ the factor for $i=0$ is at most $1/2$, the one for $i=1$ is constant and every later one decreases with $m$. Therefore, with $P(z)=\sum_{i=1}^{15}(2i-1)!!(z/M)^i$,
$$
D'(1)\le
\sum_{k=1}^{15} k\sum_{j=1}^k\frac{M^j}{j!}[z^k]P(z)^j+\frac{M+1}{M}R_M(16)<31/10.
$$
The last rational comparison is computed in the function **large_dimensions**. The floor of one million times the upper bound is 3099738. Now $31/27<5/4-6/80$, proving (2) on the whole interval.

## 4. The remaining 76 dimensions

Use the following rational certificate for each interval $[l,b]$. Write $P_A$ for the degree 128 Taylor polynomial of $D_n$ at zero, $P_B$ for the degree 511 Taylor polynomial of $B$, and $P_D$ for the degree $K-1$ one of $D_{n+1}$. Use $K=2048,1024,512,128$ respectively for $n=4,5,6\ldots8,9\ldots79$.

* At $u=l-1\in[-1,0]$, $D_n(u)\le P_A(u)$ and $D_n'(u)\ge P_A'(u)$. These follow from Taylor remainders of orders 129 and 128 respectively, since all derivatives of the kernels are positive there. No convergence at $-1$ is needed. Positivity of both polynomial values used in the ratio is checked.
* $B'(l)/B(l)\ge P_B'(l)/P_B(l)$. For $l>0$, multiplying the ratio by $l$ gives the weighted mean degree with weights equal to the terms of the positive series. Removing the highest degrees can only lower the mean. At zero the first two coefficients are exact.
* $D'(b)/D(b)\le [P_D'(b)+b^{K-1}R_{n+1}(K)]/P_D(b)$ by Section 2.

Subtract the third bound from the sum of the first two ratio bounds. In **cover**, begin with $[0,1]$, accept an interval when the resulting lower bound exceeds $1/1000$, and otherwise bisect. The computation fails if a split is needed at depth 14. It checks adjacent endpoints, both extreme endpoints, and all signs. To reproduce exactly, run from this directory

    python3 -I -B check.py

In **evaluate**, enclose each coefficient between the floor and ceiling on the grid $10^{-24}\mathbb Z$. For each Horner step update the derivative by $v+xv'$ and the value by $c+xv$, both using the old $v$. Reverse the interval endpoints when multiplying by a negative argument. Integer division rounds down and negated division of the negative rounds up. All ratios and remaining tail terms are rational, with the lower bound on $P_D$ converted back from its grid units. The complete run accepts 133 intervals. The floor of one million times the smallest certified lower bound is 1749. See [output](checks.txt).

This proves (2) throughout the open parameter range, and (1) gives strict increase for every positive radius. The theorem concerns the simplicial bound itself. It does not assert attainability by a global packing.

## References and scope

* [Physics Commons PC-15163](https://openrsi.foundation/openrsi-physics/commons/p/PC-015163/) uses ball radius as its parameter.
* [T. H. Marshall, Asymptotic volume formulae and hyperbolic ball packing, 1999](https://www.acadsci.fi/mathematica/Vol24/marshall.pdf), especially p. 32, Theorem 2 and the density analysis on pp. 39–43. His parameter is edge length. His theorem proves eventual monotonicity in the sense of all sufficiently high dimensions. Page 32 attributes the two established low-dimensional facts we use to Krammer (via Fejes Tóth, Regular Figures, §37) and Böröczky and Florian (1964), and the higher-dimensional question to R. Kellerhals (1995). Those attributions and the two low-dimensional results are used through Marshall.
* [G. Fejes Tóth, L. Fejes Tóth and W. Kuperberg, Ball packings in hyperbolic space](https://arxiv.org/abs/2202.10797), Section 1, for context and the all-dimension question.

The parameter change and separation into volume, link and radial factors have precedent in the literature. The proof here uses the ratio of positive expectations, explicit endpoint controls and a finite rational certificate. It does not require an unspecified dimension cutoff.
