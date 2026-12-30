# Bounds for the finite-scale comparison

All references are to [the main proof](proof.md). Use Euclidean and Frobenius norms. This note records enough slack to use an explicit threshold in Theorem 2. Large constants have been rounded up. The proof in this note is independent of the prior Gaussian comparison.

## A disk estimate for piecewise affine maps

Equation (10) is an interior planar version of geometric rigidity. For background see [Friesecke, James and Müller, Theorem 3.1](https://sites.pitt.edu/~lewicka/3020/FJM_geometric_rigidity.pdf). The following proof provides the constant used here.

By rescaling both axes use the disks of radii 10 and 8. Identify the map with $f:\mathbb C\to\mathbb C$ on the larger disk. Set $A=f_z$, $B=f_{\bar z}$, using the usual half derivatives. The squared distance of its gradient from rotations is $2((|A|-1)^2+|B|^2)$. Let $D_*$ be its integral. The gradient is bounded by 2 in Frobenius norm. If $D_*\ge10^{-15}$ any rotation gives (10), since the left side is at most $16\pi\,8^2$.

Otherwise extend $B$ by zero to the plane. Multiply its Fourier transform by the symbol of $\partial_z$ divided by that of $\partial_{\bar z}$ off frequency zero. The resulting function $V$ satisfies $\|V\|_2=\|B\|_2$ by Plancherel and $\partial_{\bar z}V=\partial_z B$. Hence $G=A-V$ is holomorphic on the larger disk in its analytic representative. This last fact also follows by mollification on smaller disks and the mean value bound on compact subsets. We have
$$
 \||G|-1\|_{L^2(B_{10})}\le 2\sqrt{D_*}.
$$
The disk mean value estimate on radius one gives $|G|\le12$ on radius 9. Cauchy's formula on circles of radius $1/4$ gives $|G'|\le48$ up to radius $8.5$. If $|G|$ fell below $1/2$ on radius 8, a disk of radius $1/256$ would have $|G|<3/4$, contradicting the last bound. Thus there is a holomorphic logarithm $U$ there and $\|\Re U\|_2\le 4\sqrt{D_*}$. For its nonconstant power series terms, orthogonality on centered disks gives
$$
 \|\Im U-\Im U(0)\|_2=\|\Re U-\Re U(0)\|_2\le\|\Re U\|_2 .
$$
One may first use smaller radii and take limits. With $\alpha=\exp(i\Im U(0))$, $|G-\alpha|\le ||G|-1|+|\Im U-\Im U(0)|$. Therefore the squared gradient error to that rotation is at most $2((7\sqrt{D_*})^2+D_*)$. This proves (10).

## Size bounds for (5)

The following estimates apply with separation $.9$. We keep the spatial powers visible, since losing a power at a transition triangle would alter the conclusion.

* Disks of radius $aR$, $1\le a\le 200$, contain at most $(1+aR/.45)^2<10^6 R^2$ sites. A disk of radius $4R$ needs at most $10^3R^2$ sites, including for the reference lattice. At most six good faces meet a good site. A bad site affects at most $10^3$ good stars within distance 2. Consequently $10^5 B_0$ bounds both perimeter and exceptional vertex count, and $10^8 R^2 B_0$ bounds the near and transition triangle counts separately. Area per good triangle is between $.4$ and $.5$.
* The three changes of squared side lengths are bounded by $3d_T$ each. In axes along one reference side, the other two evaluations use $(1/2,\pm\sqrt3/2)$ up to sign. Solving gives $|H|\le30d_T$ for the metric error and $\operatorname{dist}(F_T,SO(2))\le30d_T$. Singular values in $[.99,1.01]$ imply $|\rho-\lambda|\le 100d_T$. Using $\det(I+H)=1+\operatorname{tr}H+\det H$ and the square-root expansion at 1 gives absolute error at most $10^4d_T^2$ per triangle in (6). Since $|I|\le 13R^2 M$ and $\int_{|z|\le2R}|z|\,dz\le 20R^3$, the total lower error in (7) is bounded by $10^{12}(R^2 M+R^3 M^+)A_0$.
* One can take the normalized disk bump proportional to $(1-|x|^2)_+^3$ before dilation. Its first two derivative norms in $L^1$ are below $10^3$ by differentiation and integration over the unit disk. For $R\ge2$ the Hessian of the radial kernel has norm at most $4M/R^2$ on the plane. The cutoff product has second derivative in either endpoint of norm below $10^5 M/R^2$. The linear interpolation error on a triangle of diameter at most 2 is bounded by twice that norm. For each triangle at most $10^5 R^2$ other triangles enter the quadrature, by the disk and degree bounds. The same counts on the unit mesh bound $|S-\lambda I|$ by $10^7 M$. Thus all near quadratures and exceptional vertex terms together cost at most $10^{26}R^2 M A_0$.
* In (9) use $|\psi'|/r$ only when $r\ge R/2$ or $r\ge1$ for the first discrete piece. Using $r\le3R$, the coefficient of the rotation error is at most $100M$. For a given reference triangle the discrete occupation integral for fixed displacement is at most one. The continuum counterpart at fixed displacement is bounded by its reference area times $\lambda^2<4$. There are at most $10^3R^2$ displacements in the discrete count, and the displacement disk has area below $30R^2$. Each square charges triangles within $20R$ of it, so multiplicity is below $10^4$. Including the factor $10^{20}$ of (10), reference areas above $.4$, and $30^2$ from the metric comparison gives a total below $10^{36}R^2 M A_0$.
* On the annulus $|A(z)|\le 2M$, $|\nabla A|\le 20M/R$. The cutoff in the chart has Lipschitz bound $2\cdot10^3/R$ and $f_z$ has Lipschitz bound $6\cdot10^3$ in the path parameter. At most $20R$ lattice vectors per integer slice occur, with $|m|,|n|,|m+n|\le 10R$. Sum the three harmonic series in (13), counting both signs. The oscillatory cost is at most $10^9 MR(1+\log R)$ per triangle. For first-order quadrature use centered fundamental cells of diameter at most 2 and at most $10^4R^2$ cells touching the support. Include the displacement of the cutoff within one triangle, the two first-order quadratures, and the constant tensor. A bound of $10^{12}MR(1+\log R)$ covers all matrix errors per triangle. Multiplication by $30(10^8R^2B_0)^{1/2}(\sum_T d_T^2)^{1/2}$ puts the transition cost below $10^{20}MR^2(1+\log R)A_0$.
* At $R=1$ the direct short-range count has at most $10^6 B_0$ near starts with $10^3$ possible partners per start. Missing starts on transition triangles are bounded by the same displacement and occupancy counts. This costs below $10^{18} M A_0$ in addition to the preceding rotation bound.

Adding the bounds leaves room in $10^{70}$. No numerical estimate of the earlier contact lemma is used in Theorem 2 of the main proof. The 12–6 examples in the separate supplement use an additional interval estimate.
