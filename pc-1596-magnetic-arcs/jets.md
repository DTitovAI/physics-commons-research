# Exact algebraic obstruction at periods 10 through 20

This completes Theorem B of [local.md](local.md). The proof uses rank over a finite field to show that finitely many explicitly defined minors are nonzero **as rational functions**. It does not assume that testing one real radius decides the problem.

## 1. Positive modes

At order $q$ in (6) only positive frequencies matter. Use a formal parameter $\tau$ for the base angle, with a mode of index $j$ carrying $\tau^j$. At vertex $\ell$ replace $\tau$ by $\tau z^\ell$, $z=\exp(2\pi i/q)$. Work with the angular multiplier $x=\exp(i h)$, where $h$ is the angular shift of the zero-mean solution. Before using the equation at weight $q$, solve only for the positive input terms of weights $2,\ldots,q-2$ of $x-1$. Their vertex dependence is exactly $z^{\ell j}$ at weight $j$ by uniqueness and cyclic equivariance. They have zero cyclic mean, as do the corresponding terms of $\log x$. Terms at weight $q-1$ cannot feed weight $q$ since there is no weight one. Any weight-$q$ correction enters linearly by the cyclic Laplacian and drops out on averaging. Thus there is no need to prescribe an angular gauge at weight $q$ in this calculation.

In complexified Cartesian coordinates $X=X_1+iX_2$, $Y=X_1-iX_2$, suppress the base rotation at vertex zero. With radial coefficients $c_j$ put
$$
 R=1+\sum_{j=2}^{q-1} c_j\tau^j x^j,\quad X=Rx,\quad Y=R/x.
$$
Use $v=\log x$. In taking a vertex derivative, $R_v=\sum j c_j\tau^j x^j$, $X_v=(R_v+R)x$, $Y_v=(R_v-R)/x$. A neighbor at sign $\epsilon=\pm1$ has coordinates
$$
 B=z^\epsilon X(\tau z^\epsilon),\qquad
 D=z^{-\epsilon}Y(\tau z^\epsilon).
$$
For this edge define $U=(X-B)(Y-D)$ and $A=YB-XD$. Thus $U$ is squared chord length, $A$ twice $i$ times signed cross product, with orientation reversed on the previous edge. Set $b=\rho_*^2$ and $K^2=1-4b/U$. The two branches use opposite constant terms
$$
 u_0=2-z-z^{-1},\qquad k_0=\pm i\sqrt{4b/u_0-1}.
$$
Both neighbors use the same branch. The residual at this vertex is the sum over neighbors of
$$
                      K\,U_v +\epsilon A_v .                       \tag{7}
$$
Here the neighbor is held fixed in the derivative. Indeed (7) differentiates $4i\rho_* S_\sigma$ from [the chord formula](geometry.md) in $v$, so is $4\rho_*$ times the real angular gradient continued algebraically. The radical with positive imaginary part corresponds to the short arc.

## 2. Elimination

For one edge at the disk put
$$
 H=-k_0(z+z^{-1})+\frac{2b(z-z^{-1})^2}{k_0u_0^2}+z-z^{-1}.
$$
This is the second derivative in the log step of $4i\rho_* S_\sigma$. For example, the squared distance as a function of the log step increment $w$ is $2-ze^w-z^{-1}e^{-w}$, and $K_U=2b/(KU^2)$. At weight $n$ the coefficient of the new unknown $(x-1)_n$ in (7) summed over both edges is
$H(2-z^n-z^{-n})$. It is nonzero for $2\le n<q$ by (2). Solve successively by negating the residual with that unknown zero and dividing by this coefficient. The constant inverse iteration for $K$ subtracts
$(K^2 U-U+4b)/(2k_0u_0)$, gaining at least two weights per pass.

At weight $q$ the coefficient of the missing radial mode $c_q$ is
$$
                           2q(k_0u_0+z-z^{-1}).
$$
Indeed the outgoing edge's scaled radial derivative at one endpoint is $k_0u_0+z-z^{-1}$ and the two contributions add, with a factor $q$ from log differentiation. Equivalently this is $8i\rho_*qB_\sigma$ in the notation of (2). All these denominators are nonzero in the stated open interval.

Start with $c_2,\ldots,c_9$ indeterminate, of respective weights $2,\ldots,9$. For each $q=10,\ldots,20$ let $x_q,y_q$ be the prescriptions for $c_q$ obtained by the two signs. Set $c_q=(x_q+y_q)/2$ for use in later steps and impose $x_q-y_q=0$. This operation retains all common solutions. The equation has weight $q$. Over characteristic zero we may divide the difference by $k_0$, since $k_0\ne0$. Both the average and this divided difference are unchanged by switching signs, hence rational over $\mathbb Q(\zeta_L)(b)$, $L=\operatorname{lcm}(10,\ldots,20)$. This also follows by rationalizing each denominator with its sign conjugate. The modular test can leave the difference undivided since this only multiplies rows by nonzero factors.

## 3. A certificate by linear algebra

For each weight $w$ take as columns all monomials of weight $w$ in $c_2,\ldots,c_9$. For each $q$ take rows given by the equation at $q$ multiplied by **each** monomial of weight $w-q$. Evaluate over the prime field
$$
     P=232792561,\quad b=5750,\quad z_q=71^{(P-1)/q}\pmod P .
$$
Here $b$ is a field element. No physical trajectory at 5750 is intended. The code checks primality by trial division, the exact orders of $z_q$, the square-root identities and all inversions. In particular these roots are compatible specializations of the complex roots since $L\mid P-1$ and $71^{(P-1)/L}$ has order $L$ by the checked orders. The substitution of the primitive $L$-th root therefore respects its cyclotomic polynomial. Every division used before averaging also succeeds for the sign-conjugate branch. Thus rationalization introduces no bad denominators at the specialization.

[The recurrence](jets.py) and [the rank test](check.py) give the following [exact results](checks.txt).

| Weight | Rows | Columns | Rank modulo P |
|---:|---:|---:|---:|
| 36 | 1392 | 1042 | 1042 |
| 40 | 2667 | 1690 | 1690 |
| 42 | 3608 | 2130 | 2130 |

For each weight at least one square minor of column size is nonzero in this reduction. The corresponding rational function is therefore nonzero, as its zero numerator would reduce to zero. Let $E$ be the radii where at least one of the three characteristic-zero matrices drops column rank. These lie among finitely many roots of nonzero polynomials with algebraic coefficients. No claim that $E$ is nonempty is needed.

Outside $E$ the evaluation vector of all monomials at each listed weight must vanish, since it is in the matrix kernel. Each index $2,\ldots,9$ divides at least one of $36,40,42$. The corresponding pure power forces $c_j=0$. Successive elimination then forces every $c_j$ through 20 to vanish. This is inconsistent with the normalized limit.

## 4. Checks that are separate from the rank proof

The scalar replay uses $v=\log x$ directly, builds the two-edge gradient from a single oriented edge and its translate, and solves each shift by measuring the effect of adding one unit. It also differentiates the full edge action by $\tau\partial_\tau$. Its weight-$q$ coefficient agrees with the gradient residual since lower orders are stationary, the constant part of angular differentiation is a common rotation, and cyclic averaging retains the $q$ mode. The code checks two evaluations at every period on each branch. Finally it compares the five alternating-mode coefficients with the independent second-order formula. These checks can detect errors in signs, orientation and normalization. Only the full ranks, not the sample evaluations, are used for elimination.
