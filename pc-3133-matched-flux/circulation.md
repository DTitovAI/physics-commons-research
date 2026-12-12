# A reverse bound for square circulations across the inverse range

Denis Titov (DTitovAI) · Independent diagnostic for PC‑3133

[Müller and Krstulovic, equation (8)](https://arxiv.org/pdf/2408.00631) give the one-sided restriction $\lambda_p\le p+\zeta_p^\perp$ for inverse-cascade exponents, and discuss distinct fitted longitudinal and transverse laws. Here we obtain a reverse estimate on nested squares. In combination with a same-distance comparison it implies equality of the relevant limiting exponents under explicit uniform scaling hypotheses. The proof is independent of the rare-branch construction.

## Finite estimates

Let $u$ be a translation-stationary incompressible planar field with finite $p$th moments, $1<p<\infty$. Work with smooth fields, or use spatial regularization and pass to the limit in translation norms. Periodic fields with uniform spatial origin are allowed. Average also over one uniform orientation of the whole measuring frame. Denote the $L^p$ norms of full, longitudinal and transverse increments over length $s$ by $D_p(s),L_p(s),T_p(s)$. A fixed orientation suffices in the isotropic case. Let $\Gamma_s$ be circulation around a square of **side** $s$ centered at the measuring point, and put $C_p(s)=\|\Gamma_s\|_p/s$. All norms include the ensemble and orientation. For $l=2^{-J}r$, $J\ge0$,
$$
 \begin{split}
 C_p(s)&\le 2T_p(s)\le 2D_p(s),\\
 D_p(r)&\le 4D_p(l)+c_p\sum_{j=0}^J C_p(2^{-j}r).            \tag{1}
 \end{split}
$$
Here $c_p$ is independent of the number of scales, viscosity, spectrum, forcing and box size. The first line follows by pairing opposite sides, applying Minkowski to the two integrals and using translation invariance.

Write $U_s$ for the velocity averaged over the centered square. Its divergence is zero and its curl is exactly $\Gamma_s/s^2$ by Stokes' formula. We use the elementary elliptic estimate
$$
 s\|\nabla U_s\|_p\le A_p C_p(s).
$$
For detail, in the plane each gradient component of a compactly supported vector field is a sum of second-order Riesz multipliers applied to its divergence and curl. This follows by solving $\Delta v=\nabla\operatorname{div}v+\nabla^\perp\operatorname{curl}v$. These multipliers are bounded for $1<p<\infty$ by the real estimates [collected in (1.13)–(1.14) here](https://arxiv.org/pdf/1111.7212), since the two diagonal symbols sum to a constant and their difference is one of those multipliers. To transfer to stationary fields multiply by a smooth cutoff $\chi(x/R)$, integrate the inequality over realizations, divide by $\|\chi(\cdot/R)\|_p$ and let $R\to\infty$. Derivatives falling on the cutoff cost $O(R^{-1})\|U_s\|_p$. This works for each orientation before averaging.

An $s$-square consists of four squares of side $s/2$ with centers displaced by $(\pm s/4,\pm s/4)$ in the measuring frame. Hence
$$
 \|U_s-U_{s/2}\|_p\le(s/\sqrt8)\|\nabla U_{s/2}\|_p
                       \le (A_p/\sqrt2) C_p(s/2).
$$
Also $\|u-U_l\|_p\le2D_p(l)$. Indeed every offset inside the small square is a sum of two vectors of length $l$, rotated together with the measuring frame. Each has a uniform direction and translations do not change the norm. Decompose the increment at distance $r$ into increments of $u-U_l$, successive square-average differences, and $U_r$. The first costs at most $4D_p(l)$ and the last at most $r\|\nabla U_r\|_p$. Summing proves (1), for example with $c_p=2A_p$.

## Consequence for longitudinal scaling

At the same distance, $D_p(s)\le(1+K_p)L_p(s)$ and $K_p^{-1}L_p(s)\le T_p(s)\le K_p L_p(s)$ with $K_p=2(\max(p,p/(p-1))-1)+2/\sqrt3$. Here are the details needed for independent use. Sample velocities at the vertices of a unit equilateral triangular mesh in the measuring frame, evaluating at physical step $s$, and interpolate affinely on each triangle. Truncate to a lattice parallelogram of $O(M^2)$ vertices by assigning zero outside. In triangle coordinates let $E$ be the symmetric gradient of the interpolation, $b$ its scalar half-curl, $d_1,d_2,d_3$ its three longitudinal edge derivatives at angles $0,\pi/3,2\pi/3$. Then
$$
 E_{12}=(d_2-d_3)/\sqrt3,\qquad
 (E_{22}-E_{11})/2=(d_2+d_3-2d_1)/3 .
$$
The half-curl is the first of these quantities acted on by the multiplier $(\xi_1^2-\xi_2^2)/|\xi|^2$, plus the second acted on by $2\xi_1\xi_2/|\xi|^2$, by differentiation. The combined coefficients of each $d_i$ in this pair have Euclidean length $2/3$. The Riesz bound above and rotation give operator norm at most $2(p^*-1)/3$ per edge, $p^*=\max(p,p/(p-1))$. Since $\partial_1 v_2=E_{12}+b$, integrate this bound in joint plane, orientation and ensemble norms. Each interior edge derivative is exactly a velocity increment at distance $s$, and the $O(M)$ boundary triangles have uniformly bounded moments. Divide by the interior area to the power $1/p$ and pass to the limit. This yields $T_p\le K_p L_p$. Rotating the velocity components alone by a quarter turn interchanges the projections and proves the reverse. This same-distance lemma is shared with the companion PC‑2429 work on three-dimensional sampling. The reverse circulation bound and its implications here are separate.

Assume now that on a sequence of widening intervals $[a_N,b_N]$, $b_N/a_N\to\infty$, there are powers
$$
 L_p(s)\asymp d_N s^h,\qquad C_p(s)\asymp c_N s^g,\qquad h>0,
$$
with positive prefactors and comparison constants independent of $N,s$. By the preceding comparison the first law also holds for $D_p,T_p$. Choose a **fixed** $J$ so large that $4D_p(2^{-J}r)\le D_p(r)/2$ whenever $2^J a_N\le r\le b_N$. Equation (1) gives
$$
 d_N r^h\lesssim c_N r^g\sum_{j=0}^J 2^{-jg}\lesssim d_N r^h .
$$
The second inequality uses the finite fixed sum and the first line of (1) at $r$. On an interval with unbounded ratio this forces $g=h$. Hence
$$
 \boxed{\quad \lambda_p=p+\zeta_p^\parallel=p+\zeta_p^\perp .\quad}
$$
Even without a power law for circulation, some square within the fixed dyadic block must have normalized circulation of order $D_p(r)$. A statement of this kind would be false for a single square probing a Fourier zero. The argument requires a positive increment slope, and so does not apply to the high-order plateau of family A in the construction. The equality is about common uniform asymptotic laws. It does not identify finite-window fitted slopes or assume that exponent limits must exist.
