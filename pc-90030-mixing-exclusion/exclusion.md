# A finite-time exclusion for sorted mixing in the no-slip channel

Denis Titov · Independent researcher · PC-90030

## 1. Result

Use [the fixed problem and its second calibration](https://github.com/OpenRSI-Foundation/physics-commons/issues/406), $U=1-z^2$, viscosity and diffusivity $\nu=1/500$, horizontal period $4\pi$, walls $z=\pm1$, no slip, insulating scalar. Write $\langle\cdot\rangle$ for the area average, $B(t,z)$ for the unperturbed buoyancy and $\beta=B_z$. Denote sorted background potential energy by $\mathcal B$ to avoid confusing it with the buoyancy. In particular $D=-\mathcal B(B(100))>0$.

**Theorem.** No initial velocity disturbance of energy per unit area $E_0\le 2.5\cdot10^{-12}$ reaches $F_{\rm mix}\ge0.10$ at time 100. Thus $E_*\ge 2.5\cdot10^{-12}$. The exclusion allows the full nonlinear evolution, and does not need the specified finite-dimensional restriction on initial velocities.

The bound is small. The [numerical construction in issue 809](https://github.com/OpenRSI-Foundation/physics-commons/issues/809) is at approximately $0.00324$, over nine orders of magnitude away. The earlier numerical construction addresses the upper side of the threshold. The second result in [sorting.md](sorting.md) describes what the small-energy optimization actually sees.

## 2. Equation and metric

Write $v=(u,w)$ for the disturbance, $q=3(b-B)$ and $a=(u,w,q)$. The background vertical force is a pressure gradient and the applied horizontal force maintains $U$. The exact equations, up to the velocity pressure projection, are
$$
 a_t=\nu\Delta a-Ua_x+(2zw,q/3,-3\beta w)-(v\cdot\nabla)a-(p_x,p_z,0).
 \tag{1}
$$
Initial $q=0$. Use the averaged $L^2$ scalar product and a time-independent positive operator $\mathcal P$ on velocity-scalar pairs (velocity solenoidal and impermeable). Write
$$
 X^2=(a,\mathcal P a),\quad R=(\mathcal P-I)a.
$$
The correction is finite rank, with smooth, divergence-free, no-slip velocity components. Scalar tests for the Neumann Laplacian only require the form domain $H^1$. The certificate below proves
$$
 I\le\mathcal P\le16I,\qquad \mathcal P_{qq}\le(64/25)I .
 \tag{2}
$$
For the linear part $L_{\tilde\beta}$ of (1), a continuous piecewise linear combination of polynomial profiles $\tilde\beta$ will satisfy
$$
 \operatorname{Re}(\mathcal P a,L_{\tilde\beta}a)\le g(t)X^2,\qquad g\ge0 .
 \tag{3}
$$

For profile error $\epsilon(t)=\|\beta-\tilde\beta\|_\infty$, the additional term is at most $(12/5)\epsilon X^2$. Indeed in coordinates $y=\mathcal P^{1/2}a$, use the two maps $A y=(\mathcal P^{1/2}y)_q$ and $C y=(\mathcal P^{-1/2}y)_w$. They have norms at most $8/5$ and 1. The ranges of their adjoints are orthogonal since $AC^*=0$ (the scalar projection annihilates every velocity). Thus $\|Ay\|\|Cy\|\le(4/5)\|y\|^2$ by projecting onto the closures of those two ranges. Multiply by $3\epsilon$.

For nonlinear advection the ordinary energy term cancels. After integrating by parts the remaining term is the pairing of
$$
 \mathcal D R=\left(\partial_x R_u,\frac{\partial_z R_u+\partial_x R_w}2,
       \frac{\partial_x R_q}{\sqrt2},\frac{\partial_z R_q}{\sqrt2}\right)
$$
with $(u^2-w^2,2uw,\sqrt2 qu,\sqrt2 qw)$. This uses $\operatorname{div} R_v=0$. The second vector has squared length $|a|^4-q^4$. Section 5 bounds $\|\mathcal D R\|_\infty\le165 X$. Consequently
$$
 X'\le (g+(12/5)\epsilon)X+165X^2.
 \tag{4}
$$
All tests can first be done on smooth solutions. In the energy class the two-dimensional $L^4$ space-time bound gives the energy identity and permits the same tests, including finite-rank corrections, by time regularization. Alternatively use positive times and continuity at zero. In two dimensions the usual velocity and scalar Galerkin proof applies here. The bounded coefficients in (1) allow a Gronwall estimate, transport cancels in the sum of squares, the two-dimensional interpolation inequality bounds the tensor products in $L^2$ space-time, and compactness gives a limit. Testing a difference by itself and bounding the two transport cross terms by the same interpolation inequality and the integrated squared gradient of the reference solution gives uniqueness. The finite bound below is stronger than this existence estimate.

## 3. Time and profile enclosure

Here $\delta=1/40$ and $b_0$ is specified by the question. The derivative $\beta$ evolves by the Dirichlet heat equation. Write $p_j=(j+1/2)\pi$, $r_j=p_j^2/500$. Up to uniform error $10^{-100}$ on the whole space-time slab it equals
$$
 \sum_{j=0}^\infty b_j e^{-r_jt}\cos(p_j z),\qquad
 b_j=\tfrac1{10}\left(1+\frac{\delta^4p_j^2}{4(1-\delta^2/2)}\right)
 e^{-p_j^2/6400}.
 \tag{5}
$$
Indeed start with $(1-z^2)e^{-z^2/\delta^2}/[10\sqrt\pi\delta(1-\delta^2/2)]$ on the line and sum its translates by $2m$ with signs $(-1)^m$. The Gaussian transform differentiated twice gives (5), since the cosine modes have squared integral one on $[-1,1]$. The omitted absolute mass outside this interval and the sup norm of all image terms inside it are each below $10^{-600}$. For example bound the absolute line profile for $|z|\ge1$ by $3(1+z^2)e^{-1600|z|}$ and sum from $|z|\ge 2|m|-1$. Renormalizing the central term to integral $0.1$ costs less than $10^{-590}$. Apply the maximum principle. The true gradient is nonnegative.

For $t\ge1$ sum the first 64 modes. The tail is below $10^{-30}$ by $p_j\ge3.14(j+1/2)$ and a geometric ratio bound of $1/5$ for successive terms at $j\ge64$ (the polynomial factor increases by at most $(1+1/64)^2$). At $t=0$ use 256 modes for the early-time integral, with tail below $10^{-30}$ by a ratio bound $1/2$ for $j\ge256$.

All times, even degrees $d$ and nonnegative rates are listed as integers in [thermal.py](thermal.py). At each time knot $t_i$ interpolate the truncated sum at the $d+1$ zeros of $T_{d+1}$, the first-kind Chebyshev polynomial. Only even coefficients are needed. With $\alpha=\frac12\operatorname{asinh}(4(t_i+5/64)d/500)$ the ellipse of radius $e^\alpha$ has imaginary semiaxis $\sinh\alpha$. Bound the function there by
$$
 M_i=\sum_{j<64} b_j e^{-r_j t_i}\cosh(p_j\sinh\alpha).
$$
The interpolation error is at most $4M_i e^{-\alpha d}/(e^\alpha-1)$, checked below $21\cdot10^{-6}$. To see this, the Laurent expansion after $z=(\zeta+\zeta^{-1})/2$ bounds coefficient $l>0$ by $2M_i e^{-\alpha l}$, and each higher Chebyshev mode aliases to zero or to a signed mode of norm one on this grid. Use $22\cdot10^{-6}$ including both tails and normalization. Each knot polynomial lies in $[-0.000022,0.610022]$ by positivity of the true profile and the checked sum of coefficients in (5) at the knots. In particular $|1/3-3\tilde\beta|\le1.51$.

Linearly interpolate the polynomials and rates in time. Inequality (3) is affine in this pair. On $[t_i,t_{i+1}]$ of length $h_i$ the integral of $\epsilon$ is bounded by
$$
 22\cdot10^{-6}h_i+\frac{h_i^3}{12}
             \sum_{j<64}r_j^2 b_j e^{-r_jt_i}.
$$
This is the integrated linear-interpolation remainder applied to the truncated series. On $[0,1]$ freeze the first knot. Positivity of the Fourier coefficients bounds the integrated discrepancy by
$$
 22\cdot10^{-6}+\sum_{j<256} b_j\left((1-e^{-r_j})/r_j-e^{-r_j}\right)<0.351 .
$$
Here the padding also covers the initial series error and the 256-mode remainder. With $G(t)=\int_0^t (g+(12/5)\epsilon)$, summation gives
$$
 e^{G(100)}<7.7,\qquad \int_0^{100} e^{G(t)}dt<643.
 \tag{6}
$$
The computation uses a right-endpoint upper sum for the nondecreasing exponential.
## 4. The infinite-dimensional linear check

Use Fourier coefficients at $k=n/2$ with $n$ integral and vertical inner product $\int_{-1}^1/2$. At $n=0$ we have $w=0$ and ordinary dissipation. For $|n|\ge51$ the pointwise production $2z\operatorname{Re}(\bar u w)+(1/3-3\tilde\beta)\operatorname{Re}(\bar q w)$ is bounded by $\sqrt{1+(1.51/2)^2}|a|^2$, smaller than $\nu k^2 |a|^2$. Use identity metric there. Negative frequencies use the conjugate of the positive-frequency metric.

For $1\le n\le50$, write $u=\psi'$, $w=-ik\psi$, where $\psi=\psi'=0$ on the walls in the form domain. Use both parities $j=0,1$ of $\psi$ and $q$, which decouple in the linear problem. Let $P_l$ be the Legendre polynomials normalized by $P_l(1)=1$. Use
$$
 I P_l=(P_{l+1}-P_{l-1})/(2l+1)\quad(l\ge1),\qquad I P_0=P_1.
$$
In each parity, columns indexed by $l\ge0$ are
$$
 S_l=P_{2l+j+2},\qquad A_l=I S_l,\qquad F_l=I A_l,
 \qquad H_l=I P_{2l+j-1}
$$
with $H_0=1$ instead when $j=0$. Put $C_l=H_l'$. The velocity columns are $(A_l,-ikF_l,0)$, the scalar columns $(0,0,H_l)$. These span a form core. Indeed $\psi''$ is orthogonal to $P_0,P_1$ by the clamped traces, and conversely integrating any such expansion twice yields those traces. For the scalar, expand its derivative and add the integration constant if even.

In the formulas below a star between column families means the Gram pairing, including a displayed multiplier when present. Put
$$
 M=\operatorname{diag}(A^*A+k^2F^*F,H^*H),\quad
 D_0=\operatorname{diag}(S^*S,C^*C),\quad
 D_1=\operatorname{diag}(2k^2 A^*A+k^4 F^*F,k^2 H^*H).
$$
The weak matrix (test index first) from (1) is
$$
 L=-\nu(D_0+D_1)+ik
 \begin{pmatrix}
 -A^*UA-k^2F^*UF-2A^*zF & F^*H/3\\
 3H^*\tilde\beta F &-H^*UH
 \end{pmatrix}.
 \tag{7}
$$

Take the first $N=15$ columns of each component, with field synthesis $B$ and index set $J$. Set $\mathcal P=I+BYB^*$ on that block. The candidate Hermitian $Y$ comes from [metric.py](metric.py), using a Lyapunov equation at the trial profile $0.088(1-z^2)^2$. Its generation has no bearing on validity. In [certify.py](certify.py) every binary float entry is treated as a point value and the array is checked for exact Hermitian symmetry. Put $M_0=B^*B=M_{JJ}$. Check
$$
 Y>0,\quad 15 M_0-M_0YM_0>0,\quad
 ((39/25)M_0-M_0YM_0)_{qq}>0 .
$$
By orthogonal decomposition into the column span and its complement, including the same decomposition on the scalar component, these imply (2). On finite expansions (3) is equivalent to nonnegativity of the Hermitian part of
$$
 (gM-L)+M_{:,J}Y(gM-L)_{J,:}.
 \tag{8}
$$

### Tail estimate for (8)

At a knot of degree $d$ let $h=26$, $r=h+3+d/2$. Keep indices $0\le l<r$ in each component. In the finite block make two conservative changes.

* In the positive terms $gM+\nu D_1$ retain only the Gram contributions of output Legendre degrees $<2r-2$. Higher columns cannot reach those degrees. In $\nu D_0$ keep its full weight below $h$ and $1/10$ of it from $h$ to $r-1$.
* Use all retained entries for the shear and buoyancy terms. In the purely skew terms $-ikU$ the retained Legendre representation of multiplication by $z$ may be truncated at dimension $2r+4$ before squaring. It is self-adjoint in the weighted Legendre metric and this only changes a skew term outside the low rows.

The correction term in (8) is unchanged. Indeed multiplication by a polynomial of degree $d$ couples Legendre degrees at distance at most $d$ by orthogonality. The degrees in $F_l$ lie between $2l+j$ and $2l+j+4$, those of $H_l$ between $2l+j-2$ and $2l+j$, with the constant exception already specified. Thus all required entries of rows $J$ and columns $J$ of the mass matrix and rows $J$ of (7) are exact, with no reach outside the retained block. The same observation applies to the two conservative changes since $N<h$.

It remains to dominate discarded shear and buoyancy pairs with one or both indices at least $r$. Both indices in any such pair are at least $h$. Write $D_{\rm tail}$ for $D_0$ evaluated on the coefficients from $h$ on. For any subset of these coefficients,
$$
 \|A a_v\|,\ \|H a_q\|\ \le D_{\rm tail}^{1/2}/48,\qquad
 \|F a_v\|\le D_{\rm tail}^{1/2}/48^2 .
$$
Here $a_v,a_q$ denote column coefficients. In the orthonormal Legendre basis each integration is the sum of two weighted shifts with magnitudes $1/\sqrt{(2l+1)(2l\pm2+1)}$ at input degree $l$. All integration inputs in these bounds have degree at least 51. Split each missing bilinear expression into the first index at least $r$ paired with all tail indices, and the first index in $[h,r)$ paired with indices at least $r$. Cauchy–Schwarz bounds their total absolute real production by
$$
 2|k|(2+1.51) D_{\rm tail}/48^3 < (9/10)\nu D_{\rm tail}.
$$
This fits inside the reserved dissipation. This argument includes cross terms, and imposes no truncation on nonlinear evolution.

The code checks strict positivity of the conservative finite block of (8) for each of 50 horizontal indices, two parities and 23 knots. It uses $zP_l=((l+1)P_{l+1}+lP_{l-1})/(2l+1)$ and $\|P_l\|^2=1/(2l+1)$. For weighted scalar Gram entries it converts Legendre polynomials to Chebyshev coordinates and uses $2T_i T_j=T_{i+j}+T_{|i-j|}$ and the average $1/(1-n^2)$ of even $T_n$, zero for odd. For each positivity test, an approximate inverse Cholesky factor proposes a congruence. Arb checks that every resulting real diagonal exceeds the sum of the upper bounds on the absolute off-diagonal entries in that row. This also proves that the proposed square congruence factor has full rank. No floating eigenvalue or unverified positivity tolerance enters the conclusion.

## 5. Nonlinear coefficient and endpoint

For any block, with $y=B^*a$, orthogonal projection gives
$$
 X_{\rm block}^2\ge y^*(M_0^{-1}+Y)y.
$$
An upper bound for the squared dual evaluation norm of a row acting on $Yy$ therefore uses
$Z=Y(M_0^{-1}+Y)^{-1}Y$. For $\mathcal D R$ the four polynomial rows on the respective parts of $Yy$ are
$$
 ikA,\qquad (S+k^2F)/2,\qquad ikH/\sqrt2,\qquad C/\sqrt2 .
$$
Take each row times $Z$ times its adjoint, sum over the rows and parity blocks, and double the positive-frequency sum to include negative modes. The phase cancels from each row norm. This uses a sum of squared norms for the four outputs, with Cauchy–Schwarz across **all** input blocks for each output. The resulting real polynomial bounds $\|\mathcal D R(x,z)\|^2/X^2$ pointwise. The code collects it in the Legendre product basis and converts to Chebyshev coefficients. The sum of their absolute values is below $165^2$.

Integrate (4) by applying the reciprocal inequality to $Xe^{-G}$. For $E_0\le2.5\cdot10^{-12}$ take $a_0=4\sqrt{2(2.5\cdot10^{-12})}$ as the upper bound on $X(0)$. Equations (4) and (6) give
$$
 165\cdot643 a_0<0.96,\qquad
 X(100)\le\frac{7.7 a_0}{1-165\cdot643 a_0}<0.002 .
$$
The denominator stays positive throughout the interval. The zero solution follows directly by uniqueness.

Sorting maximizes the correlation with height, so
$\mathcal B(b)-\mathcal B(B)\le-\langle z(b-B)\rangle\le X/(3\sqrt3)$.
For the denominator,
$$
 D=\frac14\int_{-1}^1(1-z^2)\beta(100,z)\,dz
 \ \ge\ \frac{0.05}{4}\exp(-\pi^2/20).
$$
Indeed $1-z^2\ge\cos(\pi z/2)$ follows by concavity of sine on $[0,\pi/4]$, and the first cosine coefficient at time zero exceeds $0.05$ by (5). The last bound on $X/(3\sqrt3)$ is strictly smaller than $0.1D$. This proves the theorem.
