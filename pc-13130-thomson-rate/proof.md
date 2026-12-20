# A power-saving remainder for the Thomson energy

Denis Titov · Independent researcher · [PC-13130](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13130)

## 1. Statement and dependencies

For $N$ distinct points on the unit two-sphere, let $E_N$ be the minimum of $\sum_{i<j}|x_i-x_j|^{-1}$, with chordal distance. Write $\Lambda$ for the triangular lattice of covolume one and $Z$ for the continuation of $\sum_{p\in\Lambda\setminus\{0\}}|p|^{-s}$. The proposed quantitative answer is
$$
 \boxed{E_N=\frac{N^2}{2}+\frac{Z(1)}{4\sqrt\pi}N^{3/2}
                 +O\big(N^{11/10}(\log N)^{3/2}\big).} \tag{1}
$$
Thus the coefficient in the question is $-Z(1)/(4\sqrt\pi)$ and convergence has error $O(N^{-2/5}(\log N)^{3/2})$.

**Prior work.** The limit itself follows already from [Kitamura, Theorem 1.1](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/PDF/riesz-energy-spheres.pdf) and from [Goel, Theorem 1.2](https://hexagonmath.org/pdf/2612.02884v1). See [Brauchart, Hardin and Saff](https://arxiv.org/abs/1202.4037) for the general conjecture. The contribution proposed here is the error bound and its proof. We invoke the Gaussian case of [OpenAI, Universal optimality of the triangular lattice, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf). This gives the unit-density energy inequality for arbitrary periodic configurations in the plane. Their centered disk density is one, and the ordered Gaussian sum per site averaged over a period is the disk-exhaustion value: truncate at fixed distance, discard a boundary strip, then use uniform summability for each fixed periodic configuration.

The methods of [PC-9152, #4422](https://github.com/OpenRSI-Foundation/physics-commons/issues/4422) suggest Gaussian periodization and neutral lattice cells. The extra issues are random local counts, geometric distortion and interactions between different spherical patches. The area-coordinate estimate is shared with a study of PC-4435. No result about hypersingular energies is assumed.

## 2. Gaussian identities on the microscopic sphere

Set $L=\sqrt{N/(4\pi)}$ and work on $M=S_L^2$ with area $\lambda$ of total mass $N$. For a configuration $X$ on $M$ put
$$
 G_t(r)=e^{-r^2/t^2},\quad
 P(t)=N^{-1}\sum_{i\ne j} G_t(|x_i-x_j|),\quad
 J(t)=\int_M G_t(|x-y|)\,d\lambda(y)=F(t)(1-e^{-4L^2/t^2}),\quad F(t)=\pi t^2.
$$
The last identity uses chord polar element $2\pi r\,dr$. Also write
$\Theta(t)=\sum_{p\ne0,\ p\in\Lambda}G_t(|p|)$,
$H(t)=1+\Theta(t)-F(t)$ and $D(t)=P(t)-J(t)-\Theta(t)+F(t)$.
By Poisson summation $H(t)=F(t)\sum_{p\in\Lambda^*\setminus\{0\}}e^{-\pi^2 t^2 |p|^2}$, exponentially small in $t^2$ for $t\ge1$. The Gaussian on the ambient space is positive definite by its Fourier transform. Testing on $\sum\delta_{x_i}-\lambda$ gives $1+P-J\ge0$, hence
$$
 D(t)\ge-H(t). \tag{2}
$$

With $c=2/\sqrt\pi$ we have
$$
 c\int_0^\infty(\Theta-F)t^{-2}\,dt=Z(1).
$$
Indeed for $s>2$ integrate $\Theta$ with weight $(2/\Gamma(s/2))t^{-1-s}$. Subtract $F$ on $[1,\infty)$ and add $\pi/(s-2)$ inside the normalization. This continues the expression to $0<s<2$, where the added term equals the integral of $-F$ on $(0,1)$. The continuous potential on $M$ is $4\pi L=N/L$. Thus for a minimizing configuration
$$
 c\int_0^\infty D(t)t^{-2}\,dt=\frac{2E_N}{NL}-\frac NL-Z(1). \tag{3}
$$
All minima exist by compactness with infinite collision cost. Independent uniform sampling gives $2E_N\le N(N-1)$. Consequently $\int_0^\infty(P-J)t^{-2}dt\le0$, and for every $U\ge1$,
$$
 \int_0^U P(t)t^{-2}\,dt\le\pi U+1/U. \tag{4}
$$
Use $P-J\ge-1$ on the tail. This provides small-scale integrability uniformly over the minimizing configurations without any separation input.

## 3. Area coordinates and the geometric error

Use $b=L^{4/5}$ and $\varepsilon=b^2/L^2=b^{-1/2}$. About the north pole take
$$
 \Phi(u)=\left(u\sqrt{1-|u|^2/(4L^2)},\ L-|u|^2/(2L)\right).
$$
It preserves area exactly since $|u|$ is the chord to the pole. On disks of radius any fixed multiple of $b$ for large $L$ the horizontal part has derivative $I+O(\varepsilon)$ and second derivative $O(b/L^2)$. The vertical component has first and second derivatives $O(b/L)$ and $O(1/L)$. In particular chordal distortion is $1+O(\varepsilon)$. For $g(u)=D\Phi(u)^T D\Phi(u)$,
$$
 \det g=1,\quad \|g-I\|\lesssim\varepsilon,\quad
 |\operatorname{tr}(g-I)|\lesssim\varepsilon^2. \tag{5}
$$
The same trace bound holds for inverse metric eigenvalues.

For $x=\Phi(u)$, $y=\Phi(v)$ in this enlarged disk with chord $r=|x-y|$, let $\omega$ be the unit direction of the tangent projection of $y-x$ in an orthonormal frame at $x$. Then
$$
 |u-v|^2/r^2=\omega^T A(u)\omega+O(\varepsilon r/b),\quad
 A=(D\Phi\,D\Phi^*)^{-1}\ \text{on }T_xM . \tag{6}
$$
The tangent projection has length $r\sqrt{1-r^2/(4L^2)}$. Projected onto that plane the second derivative of $\Phi$ is $O(b/L^2)$ because the vertical direction makes angle $O(b/L)$ with the normal. Taylor expansion there and inversion give (6). On averaging over uniform $\omega$, the linear term from $A-I$ has size $O(\varepsilon^2)$ by (5).

## 4. Lower bound by local periodization

Use the image of a square of side $b$ centered at zero. Give $X$ a uniform rotation relative to this patch. The number $n$ of sites in it has mean $b^2$. Denote by $S(t)$ the internal ordered sum of Gaussians on their **flat** coordinates. For $T=C_0\sqrt{\log L}$ with a sufficiently large fixed $C_0$, we claim
$$
 \frac{\mathbb E S(t)}{b^2}\le P(t)+C(\varepsilon^2+\varepsilon t/b)P(2t),\qquad 0<t\le T. \tag{7}
$$
For a fixed ordered pair condition on the first rotated point in the patch, of probability $b^2/N$. At fixed first location the second direction is uniform. If $r>3b$ the pair cannot be internal. For $r\le3b$ extend the chart so every direction is included. Dropping the second-point membership indicator increases the expectation since the Gaussian is nonnegative. Using (6) in $e^{-z(1+h)}$ with $z=r^2/t^2$, $h=O(\varepsilon)$, the angular mean differs from $e^{-z}$ by at most
$$
 C e^{-z/2}\{z(\varepsilon^2+\varepsilon r/b)+z^2\varepsilon^2\}
 \le C e^{-z/4}(\varepsilon^2+\varepsilon t/b).
$$
The identity $\mathbb E[\omega^T(A-I)\omega]=\operatorname{tr}(A-I)/2$ is essential here. Summation gives (7).

Pad the flat square to period $b+a$, with
$$
 a=t\sqrt{12(\log L+\max(0,\log(1/t)))} .
$$
The ordered sum from all images, including images of identical labels, is at most $C n^2 L^{-12}\min(1,t^{12})$, since a translate indexed by $j\ne0$ has point distances at least $a\|j\|_\infty$. Apply the external periodic comparison with positions scaled by $\sqrt n/(b+a)$ to density one and Gaussian width scaled by the same factor. It gives
$$
 S(t)\ \ge\ n\Theta(t\sqrt n/(b+a))-C n^2 L^{-12}\min(1,t^{12}),
$$
including $n=0$ by convention. Each term $x e^{-\beta/x}$ for $\beta>0$ is convex for $x>0$ with second derivative $\beta^2 x^{-3}e^{-\beta/x}$, and extends convexly as zero at zero. Apply Jensen term by term and use $n^2\le N n$:
$$
 \mathbb E S(t)/b^2\ge \Theta(tb/(b+a))-C N L^{-12}\min(1,t^{12}). \tag{8}
$$
The elementary lattice count in disks gives $u\Theta'(u)\le C u^2$ for all $u>0$ by differentiating and using $z e^{-z}\le C e^{-z/2}$. Thus $\Theta(t)-\Theta(tb/(b+a))\le C t^2 a/b$.

Since $F\ge J$, (7)–(8) bound the integral of the negative part of $D$ up to $T$. The distortion costs $O((\varepsilon^2+\varepsilon T/b)T)$ by (4). The gap costs $O(b^{-1}\int_0^T a\,dt)=O(b^{-1}(\log L)^{3/2})$. Images cost $O(NL^{-12})$, including near zero. Beyond $T$ use (2) and exponential decay. Thus
$$
 \int_0^\infty \max(0,-D(t))t^{-2}\,dt\lesssim b^{-1}(\log L)^{3/2}. \tag{9}
$$

## 5. Flat neutral cells and the frozen metric

Let $Q$ be the centered hexagonal Voronoi cell of $\Lambda$, area one, and $\nu_p=\delta_p-{\bf1}_{p+Q}\,du$. For a positive symmetric matrix $g$ near $I$ write $k_g(w)=(w^Tg w)^{-1/2}$ and
$$
 h_g(p)=\iint_{u\ne v}k_g(u-v)\,d\nu_0(u)d\nu_p(v),\qquad S_g=\sum_{p\in\Lambda}h_g(p).
$$
In the $p=0$ term exclude the coincident point atom. The continuous singularities are locally integrable. For large $|p|$, constant and first moments vanish in each variable. Applying second-order Taylor remainders in both variables bounds $|h_g(p)|$ by $C(1+|p|)^{-5}$. This also holds for up to two derivatives in the matrix entries, since differentiated kernels are still homogeneous of degree $-1$ and smooth away from zero. For bounded $p$ use domination by $C/|u-v|$ off the atom. Thus $S_g$ is twice continuously differentiable.

To see $S_I=Z(1)$, replace the kernel by $G_t$ with the same diagonal convention. Summing the cell terms over $p$ gives $\Theta(t)-2F(t)+F(t)=\Theta(t)-F(t)$ by tiling in each background term. For large $|p|$ the Gaussian cell term is bounded by $C t^{-4}e^{-c_1|p|^2/t^2}$ by the same mixed Taylor remainders. Its integral with $t^{-2}dt$ is $O(|p|^{-5})$. The finitely many other terms are absolutely integrable after separating their point and area parts. Hence exchange of sum and integral is justified by absolute convergence after cell grouping, and §2 gives the identity.

The sum is invariant under conjugation of $g$ by a rotation of angle $\pi/3$ preserving both lattice and cell. Its derivative at $I$ is therefore a scalar multiple of trace, since an invariant symmetric two-by-two matrix is scalar. Consequently (5) implies uniformly
$$
 S_{g(u)}=Z(1)+O(\varepsilon^2). \tag{10}
$$

## 6. A spherical competitor

Take geodesic Voronoi tiles from a maximal geodesically $b$-separated set on $M$. Each lies in a ball of radius $b$ and contains a ball of radius $b/2$. It has boundedly many neighboring centers within $2b$ by packing, and faces lie on great circles. The combined area of strips of width $1\le r\le b$ about the boundaries is $O(Nr/b)$: each tile costs $O(br)$ within a bounded multiple of its ball and there are $O(N/b^2)$ tiles. The same estimate holds for the sum of areas in the individual charts.

In each tile chart place all whole translated hexagons $p+Q$ contained in the flat preimage of the tile. Map them and their centers by $\Phi$. The selected cells have area one and disjoint interiors. Each contains a fixed radius ball about its center by the local bi-Lipschitz property. Thus all centers including those across different tiles are uniformly separated, and every ball of radius $r\ge1$ contains $O(r^2)$ centers. The number of cells is $m=N-O(N/b)$ by the strip estimate. Use $\widetilde\nu_i$ for the signed point minus its area cell on the sphere and $\widetilde h_{ij}$ for the corresponding ordered Coulomb interaction, with coincident point atoms excluded.

### Comparison inside one tile

If the two centers have chart coordinates $u_i,u_j$, $p=u_j-u_i$, put $R=1+|p|$. We claim
$$
 |\widetilde h_{ij}-h_{g(u_i)}(p)|\ \lesssim\ (\varepsilon R/b)R^{-5}. \tag{11}
$$
For bounded $R$ the horizontal derivatives change by $O(bR/L^2)$ and vertical derivatives by $O(R/L)$ across both cells and their convex hull. Since vertical derivatives themselves are $O(b/L)$, the relative change of squared chord from the frozen quadratic form is $O(\varepsilon R/b)$ for all distinct arguments. Integrate the resulting bound by a constant times $1/|u-v|$ against the separate parts, with the atom excluded.

For large $R$ rescale arguments as $u_i+Rz,u_i+Rw$. On the two cells $|z-w|$ is bounded away from zero and $z,w$ are bounded. In the rescaled map $(\Phi(u_i+Rz)-\Phi(u_i))/R$ the difference from $D\Phi(u_i)z$ has horizontal $C^4$ norm $O(bR/L^2)$ and vertical $C^4$ norm $O(R/L)$. Indeed the explicit chart gives horizontal third and fourth derivatives bounded by $C/L^2$ and $C/L^3$ before rescaling, and the last coordinate is quadratic. The bounds follow also for derivatives 0 and 1 by Taylor's theorem. Squaring the difference vector of the two images and subtracting the frozen squared length now gives a $C^4$ error $O(\varepsilon R/b)$ since $R\lesssim b$ and the vertical linear part is $O(b/L)$. Composing with inverse square root preserves this estimate on these separated sets. Restoring dimensions bounds mixed derivatives of order two in each variable of the physical kernel difference by $C(\varepsilon R/b)R^{-5}$. Apply the two Taylor remainders to the flat signed cells, using exact chart area. This proves (11).

### Cross-tile and missing interactions

For any cells in different tiles, with center chord $r$,
$$
 |\widetilde h_{ij}|\lesssim(1+r)^{-5}. \tag{12}
$$
At large distances apply the two Taylor remainders in the **separate** flat charts. First derivatives of each map are bounded and second derivatives are $O(1/L)=O(1/r)$ since $r\le2L$. The chain rule thus gives the required fourth-order bound. At bounded distance use separation and integrability over bounded area cells by the chord polar formula.

Fix a root cell at geodesic distance $\ell$ from its tile boundary. Cross-tile centers are at chord distance at least a fixed multiple of $\ell$. Missing translates in the full planar sum for that root are at flat distance at least $c_2\ell-C$: a smaller displacement and the cell radius remain inside the tile by chart control. Packing and the fifth-power tails show that both errors per root are $O((1+\ell)^{-3})$. Summing in dyadic strips using the count bound $O(Nr/b)$ for roots within $r\ge1$ of a boundary costs $O(N/b)$. That count follows from the disjoint cells in a slightly thicker strip. The error from (11) costs $O(N\varepsilon/b)$ since the fourth-power sum converges in two dimensions. Combining these facts with (10) yields
$$
 \sum_{i,j\le m}\widetilde h_{ij}=N Z(1)+O(N/b).
$$

The remaining area $k=N-m$ is an integer. When $k>0$, place $k$ independent uniform points there. Their signed measure minus this remaining area has mean zero. Its expected cross term with the fixed cells vanishes. Its expected off-diagonal self interaction is $-k^{-1}$ times the double Coulomb integral on the remaining area, hence nonpositive. For $k=0$ there is no remainder. For the full configuration the signed interaction equals the ordered point sum minus $N^2/L$ since the area potential is constant. Taking an outcome at or below expectation proves
$$
 \frac{2E_N}{NL}-\frac NL\le Z(1)+O(b^{-1}).
$$
Together with (3) and (9), this proves (1) since $NL/b=O(N^{11/10})$.

The estimate concerns the minimum energy. It does not give a formula for a minimizing configuration or a count of its defects.

