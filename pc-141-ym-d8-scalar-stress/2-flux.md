# 2. From finite changes of scale to an absolute flux

All limits in the physical radius are taken at fixed separated shapes first. Subsequent large or small sphere limits concern **individual formal coefficients**.

## Scale increments

We use the discrete step from [YM-D15, section 3](https://github.com/DTitovAI/physics-commons-research/blob/268b7ab46615cc05cd6df8f8c7a9cb7118e28f80/pc-141-ym-d15-stress-packets/3-steps.md). Here is a direct proof in the needed form. Suppose $V(r)=c u(r)^p+O(u^{p+1})$ with positive integer $p$, and $\Delta_h V=V(e^h r)-V(r)$ has an expansion in $u(r)$ through $p+2$ with remainder $O(u^{p+3})$ for each fixed $h$. Then
$$
 \Delta_h V=p b h c\,u^{p+2}+O(u^{p+3}).
$$
For $h>0$ the ratio $u(e^h r)/u(r)$ tends to one, so the difference is $o(u^p)$. Sum it at $r_k=r e^{-kh}$ for $k\ge1$ to recover $V(r)$. A leading power $j\le 2$ would diverge after taking a suitable real projection. For $j>2$, integral comparison gives
$$
 \sum_{k\ge1}u(r_k)^j\sim\frac{u(r)^{j-2}}{b h(j-2)}
$$
by the leading coupling law, uniformly applicable on this tail. Thus the $p+1$ coefficient vanishes and the $p+2$ coefficient equals $p b h c$, including when $c=0$. For negative $h$ reverse the step and use the ratio and the original expansion to obtain the same coefficient and remainder. This never differentiates the coupling or the error.

For $D_r$ a shift is exactly simultaneous dilatation of the shapes by $e^h$ and multiplication by $e^{8h}$. The expansion hypothesis follows from [section 1](1-inputs.md). With $p=4$, radius $\ell=|x-y|$ and constants $d_1,d_2$ from unit separation, we get
$$
 D_r(x,y)= a u^4\ell^{-8}
 \left[1+d_1u+(d_2+4b\log\ell)u^2+O_K(u^3)\right].
$$
The compact bounds follow from the original expansions once their coefficients are identified. Thus
$$
 \frac{G(x,y)}{G(0,e)}=\ell^{-8}(1+4b u^2\log\ell)+O_K(u^3),\qquad
 \frac{(x\cdot\partial_x+y\cdot\partial_y)D_r}{D_r}=-8+4b u^2+O_K(u^3).
$$
The second formula uses the uniform expansions with shape derivatives. Coefficients of these derivative expansions agree with derivatives of the value coefficients by integration along compact short segments and uniqueness, inductively. The first formula applies also to the actual connected measured scalar ratio by the fixed-label expansion. Neither fixes $d_2$.

The exact shift for $W_r$ is simultaneous dilatation multiplied by $e^{4h}$. Apply the lemma with $p=1$ after subtracting each constant term. Consequently $W_0,W_1,W_2$ are jointly homogeneous of degree $-4$ in $z,x,y$ (tensor indices suppressed). No anomalous dimension of an arbitrary frame vector is assumed.

## Outer sphere

Take $x=0$ by formal translation invariance. For each of these three coefficients,
$$
 R^4 W_k(Rn;0,y)=W_k(n;0,y/R),\qquad |n|=1.
$$
Apply the converted exterior estimate proved in [section 3](3-product.md) to the **two inputs** $S(0),S(y/R)$ with spectator $P_{ij}(n)$, output cutoff zero. The identity term is zero after summing the input and spectator orders, since the whole formal one-point of $P_{ij}$ vanishes. The error is $O(R^7(1+\log R)^M)$ per coefficient. Terms from replacing $S$ by $S_0$ lose an insertion and are bounded by separation from $n$. The inverse denominator has coefficients through order two bounded by $O(R^{-8}(1+\log R)^{M'})$ by the scalar ratio above. The estimates are uniform in $n$. Hence the outer flux of $n_i z_j W_{ij}$ tends to zero through order two, surface area included. No clustering estimate at physical infinity enters.

## Inner spheres and sign

Let $n$ denote the unit normal pointing away from the center of each ball. Define
$$
 A_r(\rho;x,y)=\int_{|z-x|=\rho} n_i (z-x)_j W_{ij,r}(z;x,y)\,d\Sigma_z ,
 \qquad 0<\rho<\ell .
$$
Summation over repeated indices is understood. At fixed $r$ the outward translation flux $\int n_i W_{ij,r}\,d\Sigma$ about $x$ is $\partial_{x_j}D_r/D_r$. Indeed the area transformation contributes $r^{-3}$ while the numerator has $r^{12}$ and the shape derivative of $D_r$ carries $r^9$. The minus in the window definition cancels the minus from a cutoff decreasing outwards.

Off the insertions $\partial_{z_i}(z_j W_{ij,r})=\sum_i W_{ii,r}$. Through degree two the right hand side vanishes coefficientwise by section 1. Thus each centered inner flux is independent of its radius to this order by the annulus theorem. Interchanging the two insertions and applying a translation and the orthogonal map $-I$ makes the centered fluxes equal. The integrand with $z_j$ rather than $(z-x)_j$ adds $x\cdot\partial_x D_r/D_r$ at $x$, and similarly at $y$. Apply the divergence theorem on a punctured large ball with two disjoint inner balls. The outer flux vanishes in the coefficient limit above, and both inner normals are reversed for the punctured domain. Hence, through degree two,
$$
 0=2 A_r+\frac{(x\cdot\partial_x+y\cdot\partial_y)D_r}{D_r}+O(u^3),
 \qquad A_r=4-2b u^2+O(u^3).
$$
Here the remainders refer to expansions at fixed finite inner shapes. No error at a moving outer radius was estimated or required. One may extend to every $\rho<\ell$ using the centered annulus. The factor of two counts the two punctures.
