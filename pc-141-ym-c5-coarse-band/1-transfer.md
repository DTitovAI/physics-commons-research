# 1. Periodic limits and a Gaussian form of the one-step estimate

## Space, symmetries and limits

Work on even four-dimensional periodic hypercubes with Wilson density proportional to $\exp(b\sum_p\operatorname{ReTr}U_p)$, $b>0$, in defining $SU(3)$, one orientation per face, inverse for reversed links and Haar probability on positive links. The usual normalized coefficient is $\beta_W=3b$. Lattice spacing is one. First take **any direct local weak limit** as the side tends to infinity at fixed $b$. Denote it by $\mu$. All our assertions are uniform over these limits. We use $\|\cdot\|$ for Hilbert–Schmidt norm on matrices and $\|\cdot\|_2$ for the corresponding probability root mean square. Unspecified constants $C,c$ are positive and independent of the regulator, limit, lengths and coupling in the stated ranges. They may change between lines.

Here are the starting facts from [Yu, issue 4684, sections 2–3](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C5/proof.md). We recall their justification since the distinction between time-zero fields and physical states matters.

* Limits exist by compactness and inherit translations, lattice symmetries, gauge invariance and charge conjugation. They obey finite-set Gibbs resampling since integration of a continuous cylinder against the local conditional Wilson density is continuous in the boundary data. The cylinder identity extends by bounded approximation.
* Pick any coordinate as time. In temporal gauge an auxiliary site-reflection space admits all spatial matrix entries at time zero, with their ordinary $L^2$ norm. Denote by $T$ the positive self-adjoint contraction implementing one step. On the physical subspace use only gauge-invariant future cylinders and their completion, modulo the site null space. This subspace reduces $T$. The linear involution of charge conjugation acts by replacing every link by its entrywise conjugate, and commutes with $T$. Its even and odd physical subspaces are denoted by $\mathcal H_\pm$.
* In temporal gauge let $X,Y$ be the real and imaginary entries of the links in a fixed finite spatial set on neighboring slices. The measure on the two copies after multiplying by $\exp(-b X\cdot Y)$ is a positive semidefinite kernel measure. Thus the integral of any bounded product $\overline{h(X)}h(Y)$ against it is nonnegative. We call this the deleted form. Its normalization need not be one.
* For a single plaquette, $\mathbb E\|I-U_p\|^2\le C/b$ at $b\ge1$.

For the reflection statements fix all time links but a distant layer on the even torus by gauge change. This changes no Haar factors on the spatial links. The remaining time layer inserts spatial vertex averaging, an orthogonal projection, at the seam. The ordinary transfer has spatial half weights at both ends and crossing kernel $\prod_e\exp(b\,x_e\cdot y_e)$ in matrix-entry coordinates. The crossing kernel and the weights commute with the projection by simultaneous gauge invariance. Each crossing factor is positive semidefinite by the exponential series. At link reflection the distant cut uses the projected kernel and the near cut can omit any chosen factors. Putting these positive kernels on the two boundaries and integrating the reflected half-products proves the deleted-form assertion. At site reflection move the distant projection to the fixed slice, obtaining a squared norm with a projection. All inequalities pass to fixed cylinders in the limit. The temporal gauge in this description transports spatial links to time zero along vertical lines. For any finite time interval the far seam can be put outside it. Shifting the reference of the vertical transports produces a common spatial gauge transformation on the slices. Equivalently integrate over those residual gauges first, using invariance at the reference plane. This gives stationarity and reflection invariance of the auxiliary slice law.

For future functions the site inner product is $\mathbb E\overline{\theta f}\,g$ with $\theta$ the reflection about zero. Symmetry of the forward shift and Cauchy–Schwarz give $\|T^n f\|_0^2\le\|f\|_0\|T^{2n}f\|_0$ on cylinders. Iteration with the uniform cylinder bound gives the contraction including descent through the null space. The link form is positive by link reflection. This gives the claimed operator. Gauge-invariant original cylinders have unchanged values after the gauge change. Spatial translations act unitarily and commute with $T$.

For clarity, injectivity also passes by Yu's local proof. For a finite list of slice coordinates $r$ containing all entries of the chosen links, their slice multipliers $M$ are bounded on the site space by site positivity. The deleted link form $B$ on future vectors satisfies
$$
 \langle f,Tf\rangle=\sum_\nu b^{|\nu|}B(M_{r^\nu} f,M_{r^\nu} f)/\nu!.
$$
The constant term bounds $B$ by the site norm squared, and the factorial tails give norm convergence. A null vector of $T$ remains null after every slice polynomial multiplier by shifting indices in this positive sum. Hence it is orthogonal to $M_p T f$ for every slice polynomial $p$ and every future vector $f$. Those products span a dense subspace, by separating time-zero and later coordinates of polynomials in temporal gauge. Thus $\ker T=0$ and $H=-\log T$ exists on the physical space. This says nothing about the dimension of $\ker H$.

For the plaquette estimate use the partition function with shifted action $b\sum_p\|I-U_p\|^2/2$ and $V=L^4$. Setting a spanning tree to identity leaves $3V+1$ Haar links. Restrict them to chord balls of radius $1/\sqrt b$ to get $Z(b)\ge e^{-48V}h^{3V+1}$ where $h\asymp b^{-4}$ by dimension eight. At $b/2$ retain just the interior faces giving one per interior non-tree edge in the ordered coordinate tree. For an edge in direction $i$ take the last later positive coordinate $j$ and use the face one unit below it in $j$. Both $j$ edges are tree links. The opposite $i$ edge has smaller sum of later coordinates. Integrating in reverse order gives $Z(b/2)\le (C b^{-4})^{3V+1-4L^3}$, using the one-link Gaussian integral on the compact group. The $4L^3$ wrapping edges are omitted. Jensen bounds $b\,\mathbb E_b\sum_p\|I-U_p\|^2/4$ by $\log Z(b/2)-\log Z(b)$. Divide by $V$, send $L$ to infinity at fixed $b$ and use symmetry.

## A Gaussian comparison without differentiating the trial infinitely often

The following form is useful for a nonlinear scalar applied **before** smoothing. For a bounded real vector function $G$ of the chosen ambient coordinates set
$$
 f(x)=\mathbb E_\xi G(x+\xi/\sqrt b),\qquad \xi\sim N(0,I).
$$
Then
$$
 \mathbb E\|f(X)-f(Y)\|^2
 \le \mathbb E_X\operatorname{Var}_\xi G(X+\xi/\sqrt b)
 \le b^{-1}\mathbb E_{X,\xi}\|\nabla G(X+\xi/\sqrt b)\|_{\rm HS}^2. \tag{1}
$$
Variance means the sum of component variances. The last inequality uses Gaussian Poincaré for Lipschitz functions. One proof expands in orthonormal Hermite polynomials, where the integrated squared gradient weights each nonconstant squared coefficient by its total degree. Smooth approximation gives the Lipschitz version.

For the first inequality take scalar $G$ and standard Gaussian variable $z$. Define vectors in Gaussian $L^2$ by
$$
 e_x(z)=\exp(\sqrt b\,x\cdot z-b|x|^2/2),\qquad
 v_x(z)=e_x(z)\big[G(z/\sqrt b-x)-f(x)\big].
$$
Completing the square gives exactly
$$
 \langle v_x,v_y\rangle=e^{b x\cdot y}\left[
 \operatorname{Cov}_\xi(G(x+\xi/\sqrt b),G(y+\xi/\sqrt b))
 -(f(x)-f(y))^2\right].
$$
Under the shifted Gaussian in this product the two arguments of $G$ are interchanged. Integrate against the deleted form. The left side is nonnegative by positivity componentwise and integration over $z$. Boundedness at fixed finite support gives integrability. On the right the exponential restores the original probability. Bound covariance by the arithmetic mean of variances and use stationarity. Sum over components. Real and imaginary parts can be treated separately.

For trials on disjoint sets of links at time zero, apply (1) to their linear combination. The variance on its right adds **exactly** with squared coefficients, by independence of the auxiliary noises conditional on $X$. No independence of spatial gauge fields is required. The Gaussian identity is related to the polynomial commutator estimates of [Chen, Supplement E](https://raw.githubusercontent.com/bochencs/pc141-ym-c7-so3-perimeter-bound-slice-exponents/2b1bc91438e31e8df2881c4996d8448f3a98eb3e/PROOF.md) and [Yu, section 2.3](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684). The direct proof permits bounded Lipschitz input, including eigenvalues at ties.

## A bounded way to apply the noise to links

Use $p(A)=2A(I+A^*A)^{-1}$ on complex matrices. This map fixes unitaries, commutes with conjugation, adjoints and left and right unitary actions, and maps to operator-norm contractions. Its first two real derivatives are uniformly bounded. Indeed it is an off-diagonal block of $2D(I+D^2)^{-1}$ for the Hermitian dilation $D$ of $A$, hence comes from the sum of the two resolvents with poles at $\pm i$. Use the resolvent identity and their norm bounds.

Let $V_e=p(U_e+\xi_e/\sqrt b)$ with independent real standard Gaussians in all 18 coordinates of each positive edge. Reverse by adjoint. Conditional on the links,
$$
 \mathbb E_\xi V_e=\alpha_b U_e,\qquad |\alpha_b|\le1,\qquad 0\le1-\alpha_b\le C/b.
$$
Unitary equivariance and conjugation at the identity give a real scalar. Taylor's formula with bounded second derivative proves the last bound. For a path $P$ using each unoriented edge at most once, of length $l$,
$$
 \mathbb E_\xi\|V(P)-U(P)\|^2\le6(1-\alpha_b^l)\le C l/b. \tag{2}
$$
Use conditional independence, the contraction bound and unitarity of the original product. No multiplication of nonunitary links by their inverses is used.

[Path comparison and rectangular loops](2-rectangles.md)
