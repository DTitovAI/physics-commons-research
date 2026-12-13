# 3. Exponentially accurate physical comparison

This step is needed because the slope changes the divergence constraint. It would not suffice to compare weak solutions to a field that is only approximately solenoidal. The constants in this note may depend on $B$. All comparisons are for real data. Use [the frame](frame.md) and [the uniform bounds](bounds.md).

## A calculus for discarded products

Write $f^\#=f(X,N(z-F(X,t)),t)$. For $\alpha\ge0$ use the notation
$$
 |f|_{\alpha,r}=\sum_h e^{\alpha |h|}|f|_{h,r},\qquad
 \mathcal L_\alpha(f)=\sum_r\left[\sup_t |f|_{\alpha,r}
       +\int_0^T(1+r^2)|f|_{\alpha,r}\,dt\right].
$$
We can also place each supremum inside the sum over $h$ in the estimates below. Write $\mathcal J_\alpha(f)=\int\sum_r|f|_{\alpha,r}\,dt$. The letter $X$ as an argument refers to physical position.

The bounds give $\mathcal L_1(V)+\mathcal J_1(V_t)\le C_B$, with room for fixed slow derivatives from the extra radius in (8). Slopes have small analytic sup norm in the strip $|\operatorname{Im}X|\le1$, in particular $|q|\le1/4$. The slow functions $q_t$ and $F_t$ are bounded there by (2). Below we can reduce the strip to any fixed smaller positive width. For $\mathcal L$-bounded profiles, the sum of the block norms of a single fast derivative belongs to $L^2_t$ by Cauchy–Schwarz. Also
$$
 \int_0^T \sum_r (1+r)^{3/2}|f|_{\alpha,r}\,dt
 \lesssim T^{1/4}\mathcal L_\alpha(f)
 \qquad(T\le1).
$$
This follows by interpolation of time integrals and summation. In particular, the angular Fourier $\ell^1$ norm costs at most $C\sum_r\sqrt{1+r}|f|_{\alpha,r}$ and is in $L^2_t$. Products of two such profiles with at most one fast derivative **in total** are bounded in $\mathcal J_\alpha$ by the block convolution sum in the proof of (7), putting the square-root weight on the undifferentiated factor. Two fast derivatives on a single profile with only slow multipliers also belong to $\mathcal J_\alpha$.

Reducing a radius from $\alpha$ to $\alpha'<\alpha$ makes an omitted slow tail at most $e^{-(\alpha-\alpha')L}$ times its bound at $\alpha$. Fixed slow derivatives use a further arbitrarily small strip reduction. A finite chain of products and cuts can use finitely many fixed reductions. In the following, "exponentially small" means bounded by $C_B e^{-\gamma N}$ for a fixed $\gamma>0$, absorbing any fixed polynomial in $N$. One may first estimate discarded terms at radius $1$ and pass to $1/2$, then use the remaining radius for derivatives and final evaluations.

The chain rule and the change of variable $z\mapsto z-F$ give
$$
 \|f^\#\|_{L^2_X}\le2\sum_r |f|_{0,r},\qquad
 \|f^\#\|_\infty\le C\sum_r \sqrt{1+r}\, |f|_{0,r}.
$$
Indeed handle one $h$ at a time, remove its unit-modulus factor, change the angular variable in $z$ at fixed $x,y$, and use periodicity and integer $N$. In particular the evaluation does not require pointwise convergence in the angle at $t=0$.

## Residual for the raw evaluation

For $v=V^\#$ and pressure $p^\#$ of (4),
$$
 \|v_t-\nu\Delta v+v\cdot\nabla v+\nabla p^\#\|_{L^1_tL^2_X}
 \le C_B e^{-\gamma N}. \tag{9}
$$
Here is a list of all errors before evaluation.

1. The drift left after the time chain rule is
$N(I-\Pi)[(e_3-q)\cdot V]\,\partial_\theta V$, in addition to $G$. This follows by applying (2) and the compressed divergence identity to $M$ and $w$ separately. The discarded factor is exponentially small in $\mathcal L_{1/2}$ apart from the harmless factor $N$. The tail $(I-\Pi)G$ is exponentially small in $\mathcal J_{1/2}$.
2. The diffusion difference is $\nu(\mathcal D\cdot\mathcal D-D\cdot D)V$. Insert one missing cut at a time. For each component the difference before multiplication by $\nu$ is $\mathcal D_i(I-\Pi)\mathcal D_i V+(I-\Pi)\mathcal D_i\Pi\mathcal D_i V$. This contains only slow multipliers and at most two fast derivatives. Apply the tail bound, reserving a radius for any outer slow derivative.
3. The pressure error is $(I-\Pi)\mathcal D p$. Equation (4) and (7) give $\mathcal J_1(D^0 p)+\mathcal J_1(N\partial_\theta p)\le C_B$ since the two constant multipliers after $S$ are bounded. Thus the discarded pressure gradient is exponentially small in $\mathcal J_{1/2}$.

These operations hold by block convergence in the indicated norms. A small divergence error in $v$ still needs correction.

## A divergence-free reconstruction without pressure estimates on the weak flow

For $n\ne0$ the third compressed derivative
$D_3=\partial_z+N\partial_\theta-N\Pi(q_3\partial_\theta\,\cdot\,)$
is invertible on retained modes. At zero slope the inverse costs at most $8/(7N|n|)$ and a Neumann series gives the same order at small slopes. Define $C_i=D_3^{-1} w_i$ on those modes for $i=1,2$, zero on the mean. Thus $\mathcal L_1(N\partial_\theta C_i)\le C_B$. The differentiated equation
$D_3\partial_t C_i=(w_i)_t+N\Pi((q_3)_t\partial_\theta C_i)$
gives $\mathcal J_1(N\partial_\theta\partial_t C_i)\le C_B$. Put
$$
 U=M+\left(\partial_z C_1^\#,\ \partial_z C_2^\#,\
                   -\partial_x C_1^\#-\partial_y C_2^\#\right).
$$
This is exactly solenoidal, including high slow frequencies discarded in the pressure equation. To compare with $v$, form the same vector of derivatives with $\mathcal D$ before evaluation. For the first two components its difference from $w$ is $(I-\Pi)\mathcal D_3 C_i$. For the third component the discarded part is again a tail, while the retained defect
$Z_3=-D_1 C_1-D_2 C_2-w_3$ satisfies
$$
 D_3 Z_3=\sum_{i=1}^2[D_i,D_3]C_i
 =\sum_{i=1}^2\Pi\left(\mathcal D_3(I-\Pi)\mathcal D_i
            -\mathcal D_i(I-\Pi)\mathcal D_3\right)C_i . \tag{10}
$$
Here $[A,B]=AB-BA$. Use $D\cdot w=0$ and commutation of the full derivatives because $q=\nabla F$.

For precision, in each nonzero block every full derivative divided by $N\partial_\theta$ is a bounded multiplier plus a slow product, allowing a strip reduction for an uncut slow derivative. The operator $(N\partial_\theta)D_3^{-1}$ is bounded. After dividing the right of (10) by $N\partial_\theta$, both terms therefore have one slow tail and act by these bounded factors on $N\partial_\theta C_i$. This proves exponential smallness in $\mathcal L_{1/4}$ for the entire difference profile $E$ with $U-v=E^\#$. It also proves smallness for $\mathcal J_{1/4}(E_t)$ by the differentiated bounds above and the inverse derivative identity. For example, the internal tail can first be estimated at $3/4$ using inputs at $1$, then at $1/2$ to gain the exponential, and the remaining derivatives or products at $1/4$. The same reasoning applies to the outer tails. All inverse factors preserve $n$. There is no loss of a positive power of $|n|$ in this correction.

Physical differentiation now costs at most two fast derivatives and fixed powers of $N$ in the linear residual, including the time chain rule. Products with $E$ have at most one such derivative. Consequently (9) holds with $U$ in place of $v$, decreasing $\gamma$ if necessary. At $t=0$ the slope vanishes and all projection errors in the reconstruction are zero. Also
$$
 \sup_t \|U\|_2\le C_B,\quad
 \int_0^T\|\nabla U\|_\infty\,dt\le C_B(1+N)T^{1/4}.
$$
The second bound uses the $(1+r)^{3/2}$ estimate. For fixed $N$, $U$ is continuous into $L^2$, belongs to $L^2_t H^1$, and has time derivative in $L^1_tL^2$ by the same estimates. One can pass to these statements by finite angular truncation, using the uniform evaluation bounds and summable tails.

## Every physical Leray–Hopf solution

Subtract the comparison equation in the relative energy inequality with solenoidal test $U$. Smooth spatial mollification and then time approximation justify the test by the preceding bounds. In particular the term paired with $u\otimes u$ is dominated using $\int\|\nabla U\|_\infty$ and the energy bound. For residual $R_U$ the norm estimate is
$$
 \sup_{t\le T}\|u(t)-U(t)\|_2
 \le \left(\|u(0)-U(0)\|_2+\int_0^T\|R_U\|_2\,dt\right)
          \exp\left(\int_0^T\|\nabla U\|_\infty\,dt\right).
$$
This follows from the squared inequality with terms $2\|\nabla U\|_\infty\|u-U\|_2^2+2\|R_U\|_2\|u-U\|_2$ by scalar comparison, regularizing the square root. Weak continuity extends the bound to all times. Choose $T(B)>0$ small enough that the linear-in-$N$ part of the exponent uses less than half the available exponential decay. The preceding constants are uniform for decreasing $T$. Thus
$$
 \sup_{0\le t\le T}\|u(t)-V^\#(t)\|_2\le C_B e^{-c_B N}. \tag{11}
$$
No claim of equality of arbitrary weak solutions at finite $N$ is required.

## Reading off large scales

For $f=V$ or a component of $V\otimes V$, and $|j|\le N/16$, the physical coefficient of $f^\#$ differs from the $j$ coefficient of $\overline f$ by $O_B(e^{-cN})$ uniformly in time. For each $n\ne0$ shift the $z$ integration to $\operatorname{Im}z=\operatorname{sgn}(n)/2$. The integrand has the factor $\exp(-|n|N/2+|n|N/8+|j|/2)$ or smaller since $F$ is real on the real domain and $|q_3|\le1/4$ in the strip. The remaining angular coefficients are bounded there by Cauchy–Schwarz in the angle for products and (8). Truncation and $L^2$ convergence justify the product limit. Equation (11) then transfers these coefficient bounds to $u$ and $u\otimes u$ by energy. Summing polynomially many such errors retains exponential accuracy.
