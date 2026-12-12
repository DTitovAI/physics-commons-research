# A fixed-distance comparison of transverse and longitudinal moments

Denis Titov (DTitovAI) · PC‑2429 · 12 December 2026 · Developed with OpenAI Codex

## 1. Statement

Let $u$ be a translation-stationary random vector field on $\mathbb R^d$, $d\ge2$, with $\mathbb E|u(0)|^p<\infty$. Periodic data with a uniform spatial origin are included by lifting periodically. Write $\delta_e u=u(x+re)-u(x)$ for a **single** fixed $r>0$. Average over $x$ or the homogeneous ensemble and a uniform orthonormal pair $(e,t)$, independently of the field. Put
$$
 L_p(r)=\|\delta_e u\cdot e\|_p,\quad T_p(r)=\|\delta_e u\cdot t\|_p,\quad
 D_p(r)=\||\delta_e u|\|_p .
$$
For an isotropic ensemble the fixed-pair moments give the same values. In three dimensions $T_p$ measures one transverse component. Independent averaging over the circle transverse to $e$ converts it to the transverse magnitude by a factor depending only on $p$.

**Theorem.** For $1<p<\infty$ let $p^*=\max(p,p/(p-1))$ and
$$
 K_p=2(p^*-1)+2/\sqrt3 .
$$
Then
$$
 K_p^{-1}L_p(r)\le T_p(r)\le K_p L_p(r),\qquad
 L_p(r)\le D_p(r)\le [1+(d-1)K_p]L_p(r).                     \tag{1}
$$
The constants are independent of the frequency content, viscosity, box size and radius. Neither solenoidality nor dynamics are needed here. The radius is not averaged or enlarged. Homogeneity matters. For example an unrestricted affine rotation on Euclidean space would invalidate the upper bound. For a fixed direction without angular averaging or isotropy a shear can also violate a component comparison.

## 2. A planar bound with explicit constants

In coordinates $(e,t)$ write $f=(1/2,\sqrt3/2)$, $g=f-e$. For a real compactly supported planar map $v\in W^{1,p}(\mathbb R^2;\mathbb R^2)$ let $E$ be its symmetric gradient, $b=(\partial_1v_2-\partial_2v_1)/2$, $d_j=j^TEj$. Then
$$
 E_{12}=(d_f-d_g)/\sqrt3,\qquad
 (E_{22}-E_{11})/2=(d_f+d_g-2d_e)/3 .
$$
Use the Fourier multipliers $S,T$ of symbols $(\xi_1^2-\xi_2^2)/|\xi|^2$ and $2\xi_1\xi_2/|\xi|^2$. Direct differentiation gives
$$
 b= S E_{12}+ T (E_{22}-E_{11})/2 .
$$
Indeed applying the Laplacian gives
$\Delta b=(\partial_{11}-\partial_{22})E_{12}+\partial_{12}(E_{22}-E_{11})$.
For any real $c,d$, $cS+dT$ has real $L^p$ operator norm at most $(p^*-1)\sqrt{c^2+d^2}$. This is the real second-order Riesz-transform estimate in [Bañuelos and Osękowski, (1.13)–(1.14)](https://arxiv.org/pdf/1111.7212) followed by a rotation of the frequency plane. Only the upper bound is used. This does not use a conjecture about the complex Beurling transform.

Substituting the three edge strains in $b$, the multiplier coefficient vectors of $d_e,d_f,d_g$ are $(0,-2/3),(1/\sqrt3,1/3),(-1/\sqrt3,1/3)$. Each has length $2/3$. Since $\partial_1 v_2=E_{12}+b$,
$$
 \|\partial_1 v_2\|_p\le
 \frac{\|d_f\|_p+\|d_g\|_p}{\sqrt3}
 +\frac{2(p^*-1)}3\sum_{j=e,f,g}\|d_j\|_p.                   \tag{2}
$$
One can first work with smooth compactly supported maps and mollify the piecewise affine map below to obtain (2).

## 3. Transfer to exactly one radius

Use a planar equilateral mesh with vertices $(m,n)\mapsto me+nf$ for integers $m,n$. At each vertex take the two velocity components along $(e,t)$ at $x+r(me+nf)$ in physical space. Restrict to $|m|,|n|\le N$, set all other vertex values to zero, and interpolate affinely on the unit triangles formed using the diagonal in direction $g$. Apply (2) with planar Lebesgue measure, then take the joint $L^p$ norm over fields and frames by Minkowski.

On **each** triangle the directional derivative along any of the three unit edge directions is precisely the endpoint difference along its parallel edge, with consistent sign. All three have the same physical separation $r$. On each interior triangle the $p$th moment of $d_j$ is $L_p(r)^p$ by translation invariance and uniform rotation of the frame. The corresponding moment of $\partial_1 v_2$ is $T_p(r)^p$. The $8N^2$ interior triangles have equal area and the $O(N)$ cutoff triangles have moments bounded by $2^p\mathbb E|u(0)|^p$ for each edge measurement. Divide (2) in the joint norm by the $p$th root of the interior area and send $N$ to infinity at fixed $p,r$. This proves $T_p\le K_p L_p$. There is no assumption of independence or mixing between vertices. Even a periodically repeated lattice sample is allowed.

For the reverse estimate rotate **the sampled velocity components** in the plane by a quarter turn before interpolation. The input edge projections then measure the transverse component along the three sides. The output measures the longitudinal component along $e$, up to sign. Haar invariance of the frame gives the same constant. Complete the frame to an orthonormal basis and use the triangle inequality to obtain the bound on $D_p$. This proves (1).

## 4. What the result rules out

Set $S_L=L_p^p$ and $S_T=T_p^p$ for a fixed $p$. For any two radii $R>r$ with nonzero moments, the difference between the two endpoint log slopes is bounded by
$$
 \left|\frac{\log[S_T(R)/S_T(r)]-\log[S_L(R)/S_L(r)]}{\log(R/r)}\right|
 \le \frac{2p\log K_p}{\log(R/r)} .                           \tag{3}
$$
Thus any limiting slopes over a common widening interval coincide when either exists. The same holds for individual log exponents along $r/L\to0$ with common dimensionless normalization. Viscosity-dependent prefactors cancel in (3). The bound need not be small on a finite interval. There is no assertion about equality of local derivatives, signed odd moments, different fitting windows or anisotropic records without angular averaging.

In [PC‑2429](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2429) this identifies the entire longitudinal sequence with the transverse one **provided the specified asymptotic exponents exist**. Both must saturate at the same value or both fail to have a finite limit. A transverse value near 2 and a longitudinal value near 7.3 cannot both be true limits in this sense. Neither value is proved here. In a joint limit the same slope difference goes to zero when $p\log p=o(\log(R/r))$. The [order dependence](sharpness.md) explains why one should specify the order of the limits.

The proof borrows classical Korn and real Fourier multiplier ideas. The specific step is the transfer by a planar equilateral interpolation at exactly the observed radius, including the reverse estimate by rotating the data. Results for projected differences integrated over lengths, such as [Scott and Mengesha](https://arxiv.org/abs/1808.02133), motivate the question but are not used to infer (1).
