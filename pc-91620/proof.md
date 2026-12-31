# Four tests on the half orbit of a concave kite

## 1. Claim and scope

Consider [PC-91620](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91620), with all planar modes allowed. Use the shape coordinates $(x,t)$ of [#16159, §§1–2](https://raw.githubusercontent.com/sultan11th/physics-commons-research/fbb93c47e09d4ab0d9c5fffde7819d94352fe228/pc-91620/proof.md), recalled below. Decimal endpoints in the mathematical statements are exact.

**Computer-assisted theorem.** For every shape in
$$
D=([0.414,0.768]\times[0.86,0.961])\setminus
([1/2,21/32]\times[0.86,0.92])
$$
and every $7/8\le e\le 2047/2049$, the full planar return has a multiplier with modulus greater than one. This theorem uses no test on the sign of the shape determinant.

**Implication using earlier results.** The statement and enclosure of the exceptional set $\mathcal E$ in [#16159](https://github.com/OpenRSI-Foundation/physics-commons/issues/16159) give $\mathcal E\subset D$ and instability off $\mathcal E$ for all $7/8<e<1$. Taking those results as inputs, this gives instability at **all** strictly concave kites through $2047/2049$ in the requested range. I have not rerun the separate certificates for the complement. [#16105](https://github.com/OpenRSI-Foundation/physics-commons/issues/16105) gives all-eccentricity mass bands and additional estimates. The present calculation targets the residual shapes, including the region where a single trace can be small.

[Hu and Wu, Theorem C](https://arxiv.org/abs/2612.05960v2) treat $[0,7/8]\cup(e_H,1)$ uniformly and also cover the centered equilateral case. I have no explicit upper bound $e_H\le 2047/2049$. A possible gap on $\mathcal E$ is therefore
$$
2047/2049<e\le e_H .
$$
Its length is at most $2/2049$, or $16/2049$ of the length of $(7/8,1)$. This is a partial answer. No extrapolation in $e$ enters the proof.

## 2. Shape reduction and normalization

Normalize the wings to $\pm i$ of mass one, the inside body to $x$ of mass $m$, and the remaining body to $b>x$ of mass $n$. Write
$$
k=\sqrt3,\quad r=\sqrt{1+x^2},\quad b=k+t(x+r-k),\quad
h=\sqrt{1+b^2},\quad g=b-x.
$$
Equating the axial accelerations to the common affine law determined by the wings gives
$$
m(1-g^3/r^3)=2bg^2(1/8-h^{-3}),\qquad
n(1-g^3/h^3)=2xg^2(r^{-3}-1/8).
$$
The second equation requires $0<x<k$. In the first, $b-k$ and $x+r-b$ must have equal signs, unless both vanish. Thus $0<t<1$. For use also at the coincidence $x=1/k$, factor the first equation to get
$$
m_*=(1-t)m=\frac{2bg^2(b+k)(h^2+2h+4)r^3t}
 {8h^3(h+2)(r^2+rg+g^2)}.
$$
At coincidence this parametrizes the free positive mass by $m_*=t/(2k)$. The vertical acceleration at a wing gives $\lambda=1/4+m/r^3+n/h^3$.

For clarity, the following implements the quotient used in #16159, in a symmetric frame. Let $F$ denote the vector of gravitational accelerations. Divide a physical perturbation by the rotating Kepler factor and use true anomaly $\theta$ as time. The angular momentum identity $\rho^2\dot\theta=\text{constant}$ for radius $\rho$ cancels the radial first derivative and $\lambda/(\rho^3\dot\theta^2)=1/(1+e\cos\theta)$ gives the equation
$$
 y''+2J y'=\frac{R y}{1+e\cos\theta},\qquad
 J=\begin{pmatrix}0&-I_2\\ I_2&0\end{pmatrix}.
$$
Here $R$ represents $I+DF/\lambda$ modulo translations and complex multiples of the configuration. This removed subspace is invariant by translation invariance, homogeneity and rotation covariance of $F$. The time and frame changes agree at successive pericenters. A multiplier on the quotient is a multiplier of the full system by block triangularity.

The quotient map subtracts the unique complex affine interpolant through the two wing perturbations from the perturbations at $x,b$. It intertwines multiplication by $i$ with $J$. For a separation $D_0$, differentiation maps an increment $\delta$ to
$$
-|D_0|^{-3}(\delta/2+3D_0\bar\delta/(2\bar D_0)).
$$
Apply this to representatives with zero wing entries and then subtract the wing accelerations by the same interpolation. With $s=+1,-1$ for real and imaginary parts, $d_s=(1+3s)/2$, $p_x=1-2/r^2$, $p_b=1-2/h^2$, the diagonal and upper off-diagonal entries of the resulting block are
$$
\begin{aligned}
 A_s&=1+\lambda^{-1}[nd_s/g^3+(1+3sp_x)/r^3+m(1-3s)/(2r^3)],\\
 B_s&=(n/\lambda)[(1/2+3sp_b/2-3sbx/h^2)/h^3-d_s/g^3],\\
 C_s&=1+\lambda^{-1}[md_s/g^3+(1+3sp_b)/h^3+n(1-3s)/(2h^3)] .
\end{aligned}
$$
For example $p_x/2-x^2/r^2=-1/2$ in the last contribution to the first diagonal. The code scales numerator and denominator by $1-t$.

The inverse of the induced metric is the quotient map times the inverse mass matrix times the adjoint map. Directly it is
$$
G_0=\begin{pmatrix}1/m+(1+x^2)/2&(1+xb)/2\\
(1+xb)/2&1/n+(1+b^2)/2\end{pmatrix}.
$$
Put $c=(G_0)_{12}/(G_0)_{11}$, $w=\sqrt{(G_0)_{22}/(G_0)_{11}-c^2}$. The lower triangular matrix $L$ with rows $(1,0),(c,w)$ satisfies $G_0=(G_0)_{11}LL^T$. The mass Hessian is symmetric, so the quotient operator is self-adjoint for the induced metric. Conjugation by $L$ (new coordinates $L^{-1}y$ in each block) gives
$$
 R=\operatorname{diag}(R_+,R_-),\qquad
 R_s=\begin{pmatrix}A_s+cB_s&wB_s\\wB_s&C_s-cB_s\end{pmatrix}.
$$
Indeed the first row and the trace determine the symmetric block. Both parity blocks are retained and are coupled by $J$.

## 3. Four necessary inequalities for a unit spectrum

Use $p=y'+Jy$. The first order equations are Hamiltonian for $\Omega=\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)$, with diagonal blocks $-J$ and symmetric off-diagonal blocks $I$ and $R/(1+e\cos\theta)-I$. Let $H=\operatorname{diag}(1,1,-1,-1)$ and $S=\operatorname{diag}(H,-H)$. Since $HJ=-JH$, $HR=RH$ and the scalar denominator is even about $\pi$, the half return $U$ from $0$ to $\pi$ yields the full return $M=S U^{-1}S U$.

Suppose there is no expanding multiplier. Symplecticity gives unit modulus for every multiplier. Also $SMS=M^{-1}$, whence $(M+M^{-1})/2$ is block diagonal in the two $S$ eigenspaces. Its eigenvalues are real in $[-1,1]$, including in the presence of Jordan blocks. Write $G$ for its plus block, which equals $M_{++}$. Then
$$
 |\operatorname{tr}G|\le4,\qquad |\operatorname{tr}(G^2)|\le4 .
$$
The implementation uses $U^{-1}=-\Omega U^T\Omega$. In zero-based indices the plus columns are $(0,1,6,7)$ and their partners are $(4,5,2,3)$. For the $i$-th plus index and $j$-th plus index, with partner $i^*$, the entry is
$H_{ii}\sum_r H_{rr}(p_{r,i^*}y_{r,j}+y_{r,i^*}p_{r,j})$, where the subscripts of $H$ denote the positions in the respective lists, and $y,p$ use the corresponding columns of $U$.

Write $U$ in this plus/minus ordering as $\left(\begin{smallmatrix}A&B\\C&D'\end{smallmatrix}\right)$. Since $USM=SU$ and $|\det US|=1$,
$$
 |\det(I-M)|=2^8|\det B\,\det C|,\qquad
 |\det(I+M)|=2^8|\det A\,\det D'|.
$$
Each left side is at most $2^8$. The other two necessary inequalities are therefore
$$
 |\det B\,\det C|\le1,\qquad |\det A\,\det D'|\le1 .
$$
It suffices to violate any one of the four inequalities locally. In particular the two determinant products can certify instability where the traces suffer cancellation. The calculation works with four separate determinants to avoid unnecessary polynomial multiplication.


## 4. Differential enclosure for a full parameter box

Set $d=(1-e)/(1+e)$. Use $z=\tan(\theta/2)$ from 0 to 1, then $z=\cot(\theta/2)$ from 1 to 0. Put $\sigma=+1,-1$ on the two arcs. Write $P=a+b_0z^2$, taking $(a,b_0)=(1,d),(d,1)$ respectively, and $Q=(1+z^2)P$. Substitution gives
$$
 Q y_{zz}+P(2zI+4\sigma J)y_z=2(1+d)R y .
$$
Start with the identity in $(y,p)$, so $V=y_z=2(p-Jy)$. Negate $V$ at the join. At the end $p=-V/2+Jy$.

Use the Euclidean norm of $(y,\sqrt Q V/K)$ with $K=25/8$, summed in squares over the eight columns. The code bounds the norm of each symmetric block of $R$ by $4.5$ via positivity of $4.5 I$ minus its entrywise absolute majorant. The two off-diagonal operator norms in the scaled differential system are bounded by $K/\sqrt Q$ since $2(1+d)4.5<K^2$ throughout the cover. The lower diagonal block has a skew part and a scalar
$$
 \frac{b_0z}{P}-\frac{z}{1+z^2}.
$$
The scalar is nonpositive on the first arc and nonnegative on the second where the direction is reversed. Differentiating the squared norm along the integration direction therefore gives a growth exponent at most $K/\sqrt Q$ per unit distance. The two norms coincide at the join.

On a step $z=z_0+h_0\tau$, $0\le\tau\le1$, let $l,L_0$ be a lower and upper bound on $\sqrt Q$ over the step. The endpoints in $z$ suffice by monotonicity. Use the growth bound
$$
 \exp(K|h_0|/l)\ \le\ (1-K|h_0|/(2048l))^{-2048},\qquad K|h_0|/l<2.
$$

For each column propose $F_0(\tau)=\sum_{i=0}^{25} f_i\tau^i$ with $f_0=Y,f_1=h_0 V$ from the current polynomial data. Its differential residual is the polynomial
$$
 E=QF_0''+h_0P(2zI+4\sigma J)F_0'-2(1+d)h_0^2 R F_0
$$
of degree at most 27, with derivatives in $\tau$. At degree $i\le23$, write the coefficient as $q_0(i+1)(i+2)f_{i+2}-T_i$ where $q_0=Q(z_0)$. The program forms $T_i$ by coefficient multiplication, encloses the quotient, and uses its center polynomial as $f_{i+2}$. Multiplying the quotient error by an upper bound for $q_0(i+1)(i+2)$ bounds this coefficient of the residual. The last four coefficients are bounded directly. Thus no convergence assumption for a power series is involved.

If the coefficient norms for column $j$ are bounded by $e_{ij}$, put
$$
 \beta=\left(\sum_j\left(\sum_{i=0}^{27}\frac{e_{ij}}{i+1}\right)^2\right)^{1/2}.
$$
In the scaled first order equation, the forcing due to the residual is bounded by $\|E\|/(K\sqrt Q\,h_0^2)$ per unit $z$. Integrating and applying the growth bound separately to each column, then the triangle inequality in the column norm, gives the update
$$
 \epsilon_{\rm next}\le (1-K|h_0|/(2048l))^{-2048}
       \left(\epsilon_{\rm old}+\frac{\beta}{lK|h_0|}\right)+\epsilon_{\rm end}.
$$
Here $\epsilon_{\rm end}$ bounds dropping the arithmetic errors when $F_0(1),F_0'(1)/h_0$ are saved as the new polynomials, weighting derivative errors by $L_0/K$. All steps are signed powers of two: the first arc uses eighths, the second starts at 1, halves the trial size from an eighth to meet the scale test in `integrate`'s caller, and clips at zero. The sequence stays on a dyadic grid (the allowed scale is nonincreasing until clipping). Thus multiplying the initial derivative by $h_0$ is exact apart from possible subnormal errors. At the endpoint the errors on $Y,V$ are bounded entrywise by $\epsilon$ and $K\epsilon/\sqrt d$, respectively.

## 5. Polynomial and arithmetic certificate

The executable part of the proof is `kite.cpp`. The following specifies the error model so the certificate can be audited. Use strict IEEE 754 binary64, round to nearest with gradual underflow, correctly rounded square root, no excess precision, reassociation, fast math or contraction. Keep the assertions. This is a computer-assisted proof under that arithmetic model, not a machine-checked formal proof.

1. A scalar `T` consists of a polynomial of total degree at most six in the three normalized box variables in $[-1,1]$ (84 monomials), plus a uniform error radius. Write $A$ for the sum of absolute coefficients of $p$ and $B$ for that of $q$. Constant coefficient plus or minus all other absolute coefficients and the radius bounds the range. For a product with radii $\alpha,\beta_0$, charge
   $$
    \sum_{|i|+|j|>6}|p_i q_j|+\alpha(B+\beta_0)+A\beta_0
   $$
   in addition to arithmetic error. The degree suffix sums in `operator*` compute this tail without evaluating discarded coefficients.
2. A reciprocal proposal $b_1$ is checked by $\|1-a_1b_1\|_\infty/\inf a_1$ on positive input. A positive square-root proposal is checked by $\|a_1-b_1^2\|_\infty/\inf b_1$. Both residuals use the same enclosure arithmetic. The quality of the Newton proposals only affects subdivision.
3. For normal results one rounding error is at most $U=1.12\cdot10^{-16}$ times the absolute rounded result. The code adds this multiple of the resulting coefficient sum for addition and scalar multiplication. In convolution, with $n\le84$ coefficients in the shorter operand, at most $n$ terms contribute to each output monomial. The sum of absolute roundoff errors is at most $(n+1)UAB$ by the product and sum bound $(1+2^{-53})^{n+1}-1\le(n+1)U$. For the floating reciprocal of the integer in the recurrence an extra $U$ times the coefficient sum is included, with slack on the entire radius. Other coefficients supplied as scalars in the differential polynomial are dyadic or small exact integers.
4. The nonnegative error budgets are inflated by $1+10^{-9}$. For detail, a coefficient norm uses at most 84 additions, the suffix and discarded sums use fewer than 200 along a dependency chain, and the residual aggregation has four rows, 28 levels and eight columns with squaring and square rooting. Even counting the 11 squarings in the exponential majorant as 2048 copies, the relative loss between inflations is less than $(1-2^{-53})^{-10000}-1<2\cdot10^{-12}$. For the base $1-u/2048$ here $u<2$, so errors in $u$ have relative sensitivity below $1/1023$ in the base. The outward bounds for $l,L_0$ are separately padded. In `lo` and `hi` the radius also pays for rounding the final addition or subtraction via $U$ times the center magnitude and slack on the tail. Guards of $10^{-260}$ cover absolute per-operation underflow in the coefficient arithmetic (fewer than $10^5$ elementary terms per operation). In the aggregate norm estimates, even square roots of underflow errors are covered by the $10^{-100}$ step guard: $l>0.02$, $|h_0|\ge 2^{-10}$ here. There is no subtraction of nearly equal positive budgets in the propagation of $\epsilon$.
5. Before expanding each four-by-four determinant by complementary minors, the program makes up to two pivot permutations and column eliminations. Each elimination adds a polynomial multiple of another column. This preserves the determinant pointwise for **any** choice of the polynomial. Discarding errors in selecting the multiplier is legitimate, while the subsequent column update is enclosed. Only absolute values of determinants are used. This step reduces the loss from correlated entries.
6. To test smaller boxes without reintegration, `half` substitutes $(v\pm1)/2$ for a variable. Each monomial maps to coefficients of absolute sum one. Binomial weights are exactly representable through degree six, so $20U$ times the old coefficient sum more than covers one product and up to seven summands per entry. The test reduces the absolute center by the remaining coefficient sum, the radius, and an additional $10^{-10}$ times the absolute majorant. It requires a lower bound above 4.001 for a trace test or two positive determinant lower bounds whose product exceeds 1.001. These strict margins also cover scalar comparison roundoff. An unresolved test bisects the polynomials cyclically to depth 13. If a whole integration box cannot be certified, `cover` bisects one input range and reintegrates both children. Depth 12 without success there is a reported failure.

## 6. Finite cover and reproduction

Use the 10 by 6 rectangles with lower corners $(423+37i,880+18j)/1024$, starting at indices zero, and widths $(37,18)/1024$. Omit a rectangle if its first interval is inside $[512,672]/1024$ and its second upper endpoint is at most $942/1024$. Its intersection with the target outer rectangle would be entirely in the removed notch. There are 51 remaining rectangles. The outer endpoints enclose $D$.

For layers $i=1,\ldots,36$, let $m_i=10-(i\bmod5)$ and $\delta_i=2^{-7-\lfloor i/5\rfloor}$. Use closed intervals $[(m_i-1)\delta_i,m_i\delta_i]$ for $d$. These abut and cover $[1/2048,9/128]$, containing $[1/2048,1/15]$. Every bisection uses closed halves. The separate Python driver verifies these endpoint relations with fractions and rejects missing or malformed layer records and nonzero failure counts.

Run `python3 check.py` in this directory with a conforming C++17 compiler (override the executable with `CXX` if needed). It compiles the included source, independently runs disjoint layer batches, and verifies all 36 results. The run in `check.txt` had 2,392 integration trials, including internal nodes, and 2,114 successful integration leaves, with no failures. The leaf count follows also from the full binary forests with $36\cdot51$ roots. Each accepted leaf certifies at least one failed necessary condition at every point, permitting different witnesses on different subboxes. This proves the claim in §1.

