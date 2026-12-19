# Exact current equations and the order-one trim correction

Use the notation of [the main proof](proof.md), with $0<\rho<d$ fixed. The first two estimates use ZC Section 3. All little-oh bounds in this file are uniform in centers and permitted samples for the indicated fixed parameters.

## 1. Filter and free band

Let $D$ be the pitch derivative on the length-$N$ grid, multiplier $i\theta$ for $\theta=2\pi n/N$, $|n|\le M$. At shift amplitude $0\le u\le t$ put $S=u\operatorname{diag}(X)$. Exact interpolation from the grid to the displaced points is $A=\sum_{j\ge0} S^j D^j/j!$. Its real transpose has $D$ replaced by $-D$ on the left of $S^j$. The normalized grid Fourier coefficients of $A^T w$ are precisely the physical moments through $M$.

Use the multiplier $i\theta$ up to $|\theta|=\pi-2\pi\rho/\lambda$ and continue linearly to zero at $\pm\pi$. Call the resulting operator $D_\rho$. Integration of the two linear pieces gives the absolutely summable convolution on periodically extended vectors with coefficients
$$
 d_h=(-1)^h k_\rho(h/\lambda)/\lambda\quad(h\ne0),\qquad d_0=0 .
$$
This is the ZC filter with real $R=\lambda/(2\rho)$, since the multiplier formula and its Fourier integration do not require integer $R$. In $A^T$ replace $D^{2j+1}$ by $D_\rho D^{2j}$, obtaining $A_\rho^T$. Both transposes are within $e^{\pi u}-1$ of identity in Euclidean operator norm. For large $N$ both have inverse norm at most two. The filtered equation preserves the physical moments through $K_d$ and
$$
 A_\rho^T w=w-uD_\rho(Xw)+O(u^2)\|w\|_\infty \tag{6}
$$
in maximum norm. Indeed $\sum |d_h|\le2\ell+O_\rho(1)$, while $D^2$ has absolute row sum at most $\pi^2$ by the absolutely summable Fourier coefficients of $-\theta^2$. The tails are $O(u^2+u^3(1+\ell))=O(u^2)$.

Write $\theta_j^*=(-1)^j$ and $Y_j=\theta_j^* X_j$ with $X$ periodically extended. Then $Y_{j+N}=-Y_j$. Use
$$
 F_j(Z)=\sum_{h\ne0}\lambda^{-1} k_\rho(h/\lambda) Z_{j-h}.
$$
Thus $D_\rho(Xw)_j=\theta_j^* F_j(Yw)$. For exact cancellation through $K_d$, define the real residual $f_j=\theta_j^*((A_\rho^T w)_j-1)$. It is the restriction at $j/\lambda$ of an antiperiodic polynomial $f(x)$ on the line with frequencies $|\xi|<d$. Indeed each free physical index $|n|>K_d$ shifts by half a grid cycle, giving frequencies of magnitudes $(N/2-|n|)\lambda/N$. Conversely any samples of a real such polynomial with frequencies in $(\lambda/N)(\mathbb Z+1/2)$ can be used on the right of the filtered system without changing the required moments, including total current. At trim $\tau+o(1)$, (6) gives bounded residual samples. Bernstein's inequality for trigonometric polynomials gives $\|f'\|_\infty\le2\pi d\|f\|_\infty$ in the rescaled coordinate. Comparing a maximum to its nearest grid point shows both norms are $O_d(1)$ for large $N$. Hence
$$
 w_j-1=\theta_j^*\{u F_j(Yw)+f(j/\lambda)\}+O(u^2). \tag{7}
$$

## 2. Mass and local sign

At any trim bounded by $1/3$ and exact cancellation through $K_d$, every cyclic interval of length at most $N$ satisfies
$$
 \left|\sum_{j\in J}(w_j-1)\right|\le C. \tag{8}
$$
To see this choose a smooth even cutoff supported in $(-\pi/2,\pi/2)$ with value one at zero. The grid kernel $N^{-1}\sum_n\phi(2\pi n/N)e^{2\pi i n x/N}$ partitions unity under integer translates over the period. It is bounded by $C(1+\operatorname{dist}(x,N\mathbb Z))^{-4}$ by four differences of the coefficients. Its sum over translates in $J$, evaluated at each shifted point $j+uX_j$, differs from the indicator at $j$ by at most $C(1+\operatorname{dist}(j,\partial J))^{-3}$, measured cyclically to the interval ends. The summed absolute error is bounded. Exact low moments give weighted sum one for each translate, proving (8). In particular the harmonic tail of $w-1$ between lengths $L$ and $\lfloor\lambda\rfloor$ on either side is $O(1/L)$ by summation by parts.

For fixed integer $h$ we have
$$
 w_{j-h}-1=(-1)^h(w_j-1)+o(1).
$$
Indeed the convolution coefficients for $F$ have uniformly bounded total first difference on the integer line. For $1\le |l|\le\lambda$ use the derivative bound $C_\rho/l^2$ for the interpolated coefficients away from zero, and for larger $|l|$ use the same bound from differentiating the sine divided by the square. The jump across zero is bounded. Thus $F$ changes by $O_\rho(|h|)$ on bounded data. Apply (7) and the derivative bound on $f$. Taking fixed-length sums first and then applying the tail estimate following (8) gives
$$
 \sum_{1\le |h|\le\lambda}\frac{w_{j-h}-1}{|h|}
 =-2\log 2\,(w_j-1)+o(1). \tag{9}
$$

## 3. Weighted defects

Write $L=\lfloor\lambda\rfloor$, $H_L^{\rm har}=\sum_{h=1}^L1/h$ and
$$
 e_{j,h}^\sigma=\frac{1-\sigma\operatorname{sgn}(h)
          \operatorname{sinc}(2\pi\rho h/\lambda)Y_{j-h}}{|h|},
 \quad 1\le|h|\le L,\qquad \operatorname{sinc}(s)=\sin(s)/s .
$$
They are between zero and $2/|h|$. Define
$$
 U_j^\sigma=2H_L^{\rm har}-2\ell-\sum_{1\le|h|\le L} e_{j,h}^\sigma
    +\sigma\sum_{|h|>L} k_\rho(h/\lambda)Y_{j-h}/\lambda
 =\sigma F_j(Y)-2\ell.
$$
Let $\widetilde U_j^\sigma$ be the same expression discounting the subtracted defects by the factor $1-\tau$ for $|h|\le \lambda/\sqrt\ell$ only. Both are bounded above by a constant. Formula (9) gives the exact asymptotic decomposition
$$
 \sigma F_j(Yw)-2\ell
 =2H_L^{\rm har}-2\ell-2\log2\,(w_j-1)
 -\sum_{1\le|h|\le L} e_{j,h}^\sigma w_{j-h}
 +\sigma\sum_{|h|>L} k_\rho(h/\lambda)Y_{j-h}w_{j-h}/\lambda+o(1). \tag{10}
$$

A local estimate controls the nonsingular terms. For any interval of length at most $C\lambda$ the root mean square with denominator $\lambda$ of $w-1$ on it is at most
$$
 O_C(u)+O_C(\sup_{\text{interval}} |f|).
$$
Use (7). For $Yw$ within an enlarged interval with margin $2\lambda$, the grid Euclidean operator bound $\|D_\rho\|_2\le\pi$ applies after modulation and periodization, with input Euclidean norm $O_C(\sqrt\lambda)$. The omitted data contribute $O(1)$ pointwise to $F$ by absolute summability beyond $\lambda$. Intervals are interpreted on the lifted grid. Copies of the local data one period away also cause only a bounded tail.

In particular if $f(j/\lambda)=u v_j$ with $\|v\|_\infty$ bounded by a fixed constant and the trim is at most $\tau$, this implies
$$
 \sigma F_j(Yw)-2\ell\le \widetilde U_j^\sigma-2\log2\,(w_j-1)+o(1). \tag{11}
$$
For the inner region use $w\ge1-\tau$. From $\lambda/\sqrt\ell$ out to $\lambda$ the error in replacing $w$ by one is at most $O(u\ell^{1/4})$ by Cauchy–Schwarz. For the tail sum, use the local estimate on successive blocks of length $\lceil\lambda\rceil$ with coefficients bounded by $C_\rho/(\lambda l^2)$ on block $l\ge1$. For necessity we use (10) directly, since an arbitrary feasible current can have a residual of order one.
