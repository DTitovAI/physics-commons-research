# 3. A local bound uniform in spatial size and at weak coupling

In the [same Wilson normalization](2-trace.md) assume the three spatial sides are at least two, and put
$$
 M_0(b)=13000+4\max(0,\log(1/b)).
$$
We prove
$$
                      0<m=-\log(\lambda_1/\lambda_0)\le M_0(b). \tag{8}
$$
This intentionally loose upper bound prevents an uncontrolled prefactor in (2). The positivity on the left is only at finite regulator. The proof uses a plaquette with four distinct spatial links. Write $\theta\in[0,\pi]$ for the class angle of its holonomy and $f=\cos\theta$. Set $C_e$ for the one-link convolution by $k_b$. All form comparisons below are on the full space before restriction to gauge invariants.

## Small and moderate coefficients

Replace the four chosen temporal convolution factors by constant kernels one, keeping the spatial factors unchanged. Call the resulting transfer $S'$ with norm $\lambda'$ and normalized positive top vector $\psi$. It is gauge invariant by uniqueness. Since $S'$ dominates $S_f$ pointwise, $\lambda'\ge\lambda_0$.

On the four selected links use the kernel
$$
 e^{-4b}\exp\left(b\sum_{i=1}^4 x_i\cdot y_i\right)
$$
with quaternions represented by their four real coordinates. In the positive feature expansion keep the constant and the terms linear in each of the four scalar products. The latter give the tensor product feature $x_1\otimes\cdots\otimes x_4$. In this feature $f$ has coefficient vector of squared norm 64. On four basis quaternions the first three choices determine exactly one fourth giving real part of modulus one. Orientation reversals only change signs. Projecting onto this feature direction, taking the product with the unchanged positive kernels, and restoring the two half weights gives the form inequality
$$
 S_f\succeq e^{-4b}(S'+(b^4/64) f S' f).
$$
Both $S'$ and the second term are positive. Replacing $S'$ by $\lambda'|\psi\rangle\langle\psi|$ gives two vectors $\psi$ and $f\psi$ in the physical space. Their smaller Gram eigenvalue is at least $\operatorname{Var}_{\psi^2}(f)/2$ by determinant over trace. In the eigenfunction equation $\psi$ is $\sqrt W$ times a function independent of the four chosen links. Conditional on the other links the density of a chosen link under $\psi^2$ is thus bounded below by $e^{-8b}$ relative to Haar, since it is in four spatial plaquettes. Haar variance of $f$ in that link is $1/4$. Minimizing mean square distance to constants proves the variance lower bound $e^{-8b}/4$ even after averaging. By the two-dimensional min-max principle
$$
 \lambda_1/\lambda_0\ge e^{-12b}\min(1,b^4/64)/8 .
$$
This suffices up to $b=1024$.

## Large coefficients

Use $b\ge1024$, $\delta=b^{-1/2}$. Let $A,B$ be alternating bands of $\theta$. On the scaled interval $[0,\pi/\delta]$, use all intervals of radius one with centers $2+20j$, $j\ge0$, fully contained in the interval. The even centers (even $j$) are assigned to $A$, the odd ones to $B$. The separation is at least $18\delta$. From each point of the angular interval there is a center of each kind at distance at most $42\delta$ in the original units. This follows from the spacing 40 within each parity, including the endpoint truncation.

### Both bands have mass

Let $\Omega$ be the normalized positive top vector of $S_f$. Under $\Omega^2$ the conditional distribution of a selected link at fixed other links is a mixture of densities
$$
                   e^{-\kappa(1-y\cdot x)}/\alpha(\kappa),
              \qquad |y|=1,\qquad 0\le\kappa\le6b.
$$
Indeed square the eigenfunction equation, writing the two neighboring slices as integration variables. For the chosen link there are four spatial factors from $W$ and two temporal factors, all exponentials of linear forms in the quaternion with coefficient norm $b$. The remaining weights are positive. Normalizing each component only changes the mixing law. Conditional on the other links, using the plaquette holonomy in place of that link is an isometry of the sphere, preserving this form of the law.

For one component put $r=(1+\kappa)^{-1/2}$. For each point $x$ of the geodesic ball $B(y,r)$, move along an angular meridian to the nearest center of the requested parity. A ball of radius $\delta$ there belongs to the requested band and lies within $44\delta$ of $x$. Its Haar measure is at least $\delta^3/16$. By integrating over $x$ and reversing the order, the band's Haar mass inside $B(y,r+44\delta)$ is at least
$$
 \frac{r^3}{16}\frac{\delta^3}{16}\frac{1}{(44\delta)^3}.
$$
Here a ball of any radius $s$ has probability at most $s^3$, also when it covers the sphere. On this larger ball the component density is at least
$$
 \frac{\exp(-(1+44\sqrt6)^2/2)}{3r^3},
$$
by the bound on $\alpha$ in section 2 and $1-\cos t\le t^2/2$. Each band therefore has probability at least $e^{-6000}$ under every component and under $\Omega^2$.

### Cross terms compared with their own diagonals

Replace $b$ by $b/2$ only in the four selected temporal factors to obtain $S''$. The one-link Gaussian kernel on the unit sphere is the restriction of $e^{-b|x-y|^2/2}$ from $\mathbb R^4$. Its Fourier measure is the centered Gaussian with covariance $bI_4$. Changing this to $bI_4/2$ increases the density by a factor at most four. Thus in quadratic forms $0\preceq S''\preceq 4^4 S_f$ by the product feature representation and multiplication by $\sqrt W$ on both sides. This comparison concerns convolution kernels, with no change of the spatial weights.

Between the two bands, let $d_i$ be the chord distances between matched links. The angular difference between plaquettes is at most the sum of the four link geodesic distances, which is at most $(\pi/2)\sum_i d_i$. Hence $\sum_i d_i^2\ge(18\delta)^2/\pi^2$. Here a different comparison is pointwise on the cross region.
$$
               S_f(x,y)\le e^{-81/\pi^2} S''(x,y).
$$
For nonnegative vectors $u,v$ supported in the two bands, apply this inequality first, then Cauchy-Schwarz for the positive form $S''$, then its Gaussian comparison on the diagonal terms. This gives
$$
 |\langle u,S_f v\rangle|\le 4^4 e^{-81/\pi^2}
 \sqrt{\langle u,S_f u\rangle\langle v,S_f v\rangle}
 <\tfrac12\sqrt{\langle u,S_f u\rangle\langle v,S_f v\rangle}.
$$
Take $u,v$ to be the two normalized restrictions of $\Omega$. Both are gauge invariant and orthogonal. Their diagonal readings are at least $\lambda_0 e^{-6000}$ by projection onto $\Omega$. The cross estimate gives a lower Rayleigh bound of $\lambda_0 e^{-6000}/2$ on their entire span, proving (8). The use of the unrestricted kernel is valid because all test vectors are invariant. No pointwise angular separation is assumed for a kernel after independent gauge rotations of individual links.

[Ordered application and resolution](4-block.md)
