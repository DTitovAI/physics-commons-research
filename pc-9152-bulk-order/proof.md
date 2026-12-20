# Bulk triangular order from a short Gaussian scale and planar packing

Denis Titov · Independent researcher · [PC-9152](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9152)

## 1. Statement and external dependency

Fix $0<s<2$. Let $D$ be a closed square of side $L=\sqrt N$ and let $\mu=\sum_{x\in X}\delta_x$ count $N$ points in $D$, with $\lambda=1_D\,dx$ and $q=\mu-\lambda$. Use
\[
 H(X)=\frac12\iint_{x\ne y}|x-y|^{-s}\,dq(x)dq(y),\qquad
 m_N=\min_{|X|=N}H(X)/N .
\]
The minimum exists by compactness and lower semicontinuity, with collisions assigned infinite cost. The background potential is continuous by local integrability. If the square is open use the same infimum by approximation from the interior. A convention doubling the whole energy changes no minimizers.

Write $\Lambda$ for a triangular lattice of covolume one, with spacing $a=\sqrt{2/\sqrt3}$. Let $\mathcal T$ be its orbit under all rotations and translations, as counting measures with the vague topology (testing against continuous functions of compact support). This orbit is compact by using the angle and one closed fundamental parallelogram before rotation.

**Claim.** For every fixed inner square of positive fixed side fraction strictly inside $D$, let $U$ be uniform there. For every open neighborhood $\mathcal O$ of $\mathcal T$, put
\[
 w=H(X)/N-m_N+L^{-1/2},\qquad M=\log(1/w).
\]
For sufficiently small $w$,
\[
 \Pr\{\mu(U+\cdot)\notin\mathcal O\}
 \ \le\ C_{s,\mathcal O,\mathrm{fraction}}\frac{\log M}{M}. \tag{1}
\]
Thus even sequences with vanishing excess energy per point concentrate on the triangular orbit. The estimate concerns a **fixed** neighborhood. It gives no quantitative dependence of its constant on the spatial resolution.

**External theorem used.** We use the Gaussian case of [OpenAI, Universal optimality of the triangular lattice, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf), also stated in [An atomic certificate for triangular-lattice universal optimality, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026/paper.pdf). Precisely, in a simple periodic configuration of density one the ordered distinct-pair sum per particle for $G_t(x)=\exp(-|x|^2/t^2)$ is at least
\[
 \Theta(t)=\sum_{p\in\Lambda\setminus\{0\}} G_t(p) \quad (t>0).
\]
There is no restriction on the period lattice. Indeed each fixed periodic configuration has centered disk density one. For each finite interaction cutoff the disk average equals the period sum in the limit, by discarding a boundary layer. The omitted Gaussian tail tends to zero uniformly over its finitely many site types. This invokes only the full-plane Gaussian comparison in Theorem 1.1. We neither require uniqueness there nor infer uniqueness from a minimum-energy value. The proof below depends on this cited theorem, whose proof and certificates have not been independently checked here.

## 2. Neutral comparison

Set $c_s=2/\Gamma(s/2)$ and $A_t=\iint G_t(x-y)dq(x)dq(y)\ge0$ by the nonnegative Fourier transform. Define
\[
 B(t)=\Theta(t)-\pi t^2,\qquad
 e_\Lambda=\frac{c_s}{2}\int_0^\infty B(t)t^{-1-s}dt,\qquad
 D_N(t)=A_t/N-1-B(t).
\]
Then
\[
 2(H/N-e_\Lambda)=c_s\int_0^\infty D_N(t)t^{-1-s}dt. \tag{2}
\]
This follows by integrating the positive kernel representation of $|x|^{-s}$ for each of the three types of interactions separately. The subtraction of one per particle removes exactly the diagonal of the point measure. At $t\le1$, $\Theta(t)\le C\exp(-a^2/t^2)$ by factoring out the first shell and bounding the remainder at one. For $t\ge1$, Poisson summation with Fourier exponent $-2\pi i x\cdot\xi$ gives
\[
 0\le 1+B(t)=\pi t^2\sum_{p\in\Lambda^*\setminus\{0\}}
 e^{-\pi^2t^2|p|^2}\le C e^{-ct^2}.
\]
These estimates ensure the convergence defining $e_\Lambda$.

For $P_N(t)=N^{-1}\sum_{x\ne y\in X}G_t(x-y)$ we have
\[
 D_N(t)\ge P_N(t)-\Theta(t)-Ct^3/L,\qquad D_N(t)\ge-1-B(t). \tag{3}
\]
Indeed the background convolution at a point is at most $\pi t^2$. The background self term divided by $N$ is at least $\pi t^2-Ct^3/L$, since $1-|D\cap(D-z)|/N\le(|z_1|+|z_2|)/L$ in square coordinates. The second estimate follows from positivity.

## 3. Recovery with an edge remainder

Take the centered hexagonal Voronoi cell $Q$ of $\Lambda$, of area one. Use every translate $p+Q$ contained in $D$ and place one charge at each corresponding $p$. Let $I$ index these cells, with $m=|I|$. Cells intersecting the boundary lie in a strip of bounded width, so $k=N-m=O(L)$ and the leftover region $F$ has area $k$. Ignore null overlaps. If $k>0$ place the other $k$ points independently and uniformly in $F$. Their discrepancy against $1_F\,dx$ has mean zero, so the expected cross term vanishes. Their own expected twice-energy is
\[
 -k^{-1}\int_{F\times F}|x-y|^{-s}dx\,dy\le0
\]
by expanding the $k(k-1)$ ordered pairs. If $k=0$ this step is empty.

For $\nu=\delta_0-1_Q\,dx$ let $h_t(p)$ be the Gaussian interaction of $\nu$ and its translate by $p$, subtracting $1$ for $p=0$. Define $h(p)=c_s\int_0^\infty h_t(p)t^{-1-s}dt$. Each fixed term is absolutely integrable in scale by local integrability of the Riesz kernel after the diagonal removal. For sufficiently large $|p|$, the mass and dipole of each measure vanish. Apply the order-two Taylor remainder to the first variable, then to the second variable of that remainder. The resulting absolute bound involves the sup of fourth derivatives over displacements within twice the cell radius of $p$, times a bounded product of second moments. Thus
\[
 |h_t(p)|\le C t^{-4}e^{-c|p|^2/t^2},\qquad
 \int_0^\infty |h_t(p)|t^{-1-s}dt\le C_s |p|^{-4-s}.
\]
In particular the integrals are summable with an extra weight $1+|p|$. Unfolding the tiling in the point-background and background-background terms gives $\sum_p h_t(p)=\Theta(t)-2\pi t^2+\pi t^2=B(t)$. Hence $\sum_p h(p)=2e_\Lambda$.

For any displacement $p$, at most $CL(1+|p|)$ members of $I$ have their $p$-translate missing from $I$. For $|p|\le L$ count their disjoint cells in a boundary strip of width $|p|+O(1)$, and otherwise use $m\le L^2$. The twice-energy of the full cells therefore differs from $2m e_\Lambda$ by $O_s(L)$. Taking an outcome at or below the total expectation proves
\[
 m_N\le e_\Lambda+C_s/L. \tag{4}
\]

## 4. Controlling cancellation across scales

Take $g=L^{1/4},\,T=L^{1/8},\,\rho=L/(L+g)$. Periodize the points with square period $L+g$, then scale all positions by $\rho$. This gives a simple periodic set of density one even when some points are on opposite walls. Apply the external comparison with width $\rho t$. Within one copy this gives exactly $P_N(t)$, and images include those of the same labels. Each displacement to an image of index $j\in\mathbb Z^2\setminus\{0\}$ before scaling has length at least $g\|j\|_\infty$. For $0<t\le T$ summing the shells of at most $8n$ images at index norm $n$ gives
\[
 P_N(t)\ge\Theta(\rho t)-CN e^{-g^2/t^2}.
\]
Moreover $0\le u\Theta'(u)\le C u^2$ by termwise differentiation, using $z e^{-z}\le C e^{-z/2}$ and the bound $\Theta(\sqrt2 u)\le C u^2$ from the two scale estimates above. Thus $\Theta(t)-\Theta(\rho t)\le C(g/L)t^2$. From (3), with $f^-=\max(-f,0)$,
\[
 D_N^-(t)\le C\left(t^3/L+L^{-3/4}t^2+N e^{-g^2/t^2}\right)\quad(t\le T).
\]
On $t>T$ use the exponentially small bound for $1+B$. The weighted integrals of the first two terms are $O_s(T^{3-s}/L+L^{-3/4}T^{2-s})=O_s(L^{-1/2})$. For the image term substitute $v=g/t$, whose lower endpoint is $L^{1/8}$. Consequently
\[
 \int D_N^- t^{-1-s}dt\le C_s L^{-1/2},\qquad
 \int D_N^+ t^{-1-s}dt\le C_s w . \tag{5}
\]
The second assertion follows from (2) and (4). In particular $m_N\ge e_\Lambda-C_s L^{-1/2}$. This bound on the **negative** part prevents excess at short scales from disappearing through cancellation.

## 5. Deleting the short pairs

With $w$ small, use $y=t^{-2}$ in (5), so the weight is $\frac12 y^{s/2-1}dy$. On the interval $[M/a^2,(M+1)/a^2]$ one can choose $y$ such that $D_N^+\le C_s w M^{1-s/2}$. Since $\Theta(t)\le Cw$ there and $1/L\le w^2$, (3) gives $P_N(t)\le C_s w M$. Take
\[
 r=a\sqrt{1-3\log(M)/M}.
\]
Every ordered pair at distance at most $r$ contributes at least
$\exp(-(M+1)(1-3\log M/M))\ge e^{-1}wM^3$.
There are at most $C_s N/M^2$ such ordered pairs. Delete all their endpoints. The remaining set $Y$ is $r$-separated and $|X\setminus Y|\le C_sN/M^2$. This is a counting estimate. A uniform bound on the closest pair in the original configuration is unnecessary.

## 6. Local packing and equality

For an $r$-separated set let $R=r/\sqrt3$. Clip the Voronoi cell at each $x\in Y$ to the closed disk of radius $R$ centered there, obtaining $C_x$. These cells have disjoint interiors and their union is the union of the disks. A site at distance $d<2R$ removes a circular cap of half-angle $\theta=\arccos(d/(2R))\le\pi/6$, and area $R^2(\theta-\sin\theta\cos\theta)$.

On the circle the open arcs removed by different sites are disjoint. Otherwise three $r$-separated sites would lie in a disk of radius $R$, with two strictly inside. Their sum of three squared pair distances would be at least $3r^2$ and strictly less than $9R^2=3r^2$, by the identity with three times the sum of squared distances from their centroid. The caps themselves are in the respective angular sectors. In particular $\sum\theta\le\pi$. The ratio $(\theta-\sin\theta\cos\theta)/\theta$ is strictly increasing on $(0,\pi/6]$ because $\sin z/z$ is strictly decreasing there for $z=2\theta$. Hence
\[
 |C_x|\ge \pi R^2-6R^2(\pi/6-\sqrt3/4)
       =(\sqrt3/2)r^2=r^2/a^2. \tag{6}
\]
Equality requires exactly six caps of half-angle $\pi/6$, i.e. six neighbors at distance $r$ with successive rays $60^\circ$ apart. Conversely those six neighbors give equality.

Let $D^R$ be the square enlarged by $R$ on each side. With $\delta_x^{\rm area}=|C_x|-r^2/a^2\ge0$ the area budget is
\[
 \left|D^R\setminus\bigcup_{x\in Y} C_x\right|+\sum_{x\in Y}\delta_x^{\rm area}
 =|D^R|-|Y|r^2/a^2\le C_s N\frac{\log M}{M}. \tag{7}
\]
Here $|D^R|-N=O(L)$ and $M\le(\log L)/2$. Counting area left uncovered is essential for windows centered at a uniform location.

## 7. Passing from cells to observations

For a radius $J$ and location $u$ let $Z_J(u)$ be the sum of the following nonnegative quantities.

* The number of deleted points in $B_J(u)$.
* The area of $B_J(u)$ outside the union of the clipped cells.
* The sum of $\delta_x^{\rm area}$ over $x\in Y\cap B_J(u)$.

For each neighborhood $\mathcal O$ in (1) there exist a fixed $J$ and $\epsilon>0$ such that $|r-a|<\epsilon$ and $Z_J(u)<\epsilon$ imply $\mu(u+\cdot)\in\mathcal O$. Otherwise choose violating configurations with $J\to\infty,\epsilon\to0$ and translate the observers to zero. The separated survivors have uniformly bounded counts on each compact set, so a subsequence converges vaguely to a simple $a$-separated set. This follows also by taking subsequences of point positions on expanding disks with boundary avoiding the limit. Deleted points disappear from every bounded disk. The limit has at least one site, since otherwise the unit disk would eventually be uncovered.

Every limit site is approached by survivor sites whose area excess tends to zero. Clipped-cell areas converge there. Only neighbors within $2R$ can matter, so one may use a slightly larger fixed local disk with finitely many converging points. Off the limiting bisectors and clipping circle the cell indicators converge almost everywhere and are bounded on a common compact set. Thus (6) is an equality at every limit site. Each site has six neighbors forming the regular star. A shared edge fixes the star at the next site, forcing by iteration all sites of a rigid copy of $\Lambda$. There is room for no other site since its covering radius is $a/\sqrt3<a$. This contradicts the closed complement of $\mathcal O$.

For fixed $J$, $B_J(U)\subset D^R$ for large $L$. Integrating $Z_J(U)$, each term in its total mass is seen by a set of observer positions of area at most $\pi J^2$. The inner square has area proportional to $N$. Equations (5)–(7) and the deletion count give $\mathbb E Z_J(U)\le C_{s,J,\mathrm{fraction}}\log M/M$. Markov's inequality proves (1).

For clarity, the translated laws are tight along the limit. The separated parts have uniform local count bounds and the probability of even one deleted point in any fixed bounded window tends to zero. Any subsequential limit is supported on $\mathcal T$ and is translation invariant since shifting the observation square by a fixed vector changes a vanishing area fraction. In particular a fixed bounded window whose boundary has area zero has no point on that boundary almost surely in the limit, by translation invariance and local finiteness. Usual restrictions to such windows therefore have the claimed patch interpretation. Different macroscopic regions may have different orientations. The proof yields neither exact finite crystallization nor a statement about every observation center.

## 8. Scope and comparisons

* The cited OpenAI theorem and its jellium consequences provide the key comparison and earlier minimum values. Obtaining local order from nearly minimal energy is the issue here. We use a padded periodic copy to make the integrated negative part small, then choose a shrinking Gaussian scale and exploit equality in local packing.
* Compare [Petrache and Serfaty](https://arxiv.org/abs/1908.09714) on passing from universal optimality to renormalized minima, and [Muratov and Simon](https://arxiv.org/abs/2612.00414) on the planar Coulomb case and compatible periodic cells. This argument uses a neutral square with physical boundaries and a random bulk center for each fixed $0<s<2$.
* The neutral Gaussian split also appears in [the author's PC-4057 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419). That work addresses a different range and thermodynamic question. The split is rederived above. For related neutral-cell estimates see [Lee and Rose](https://arxiv.org/abs/2612.24325). No priority claim is made for the kernel representation or local disk packing.
* The intended new assertion is (1) under the stated Gaussian input. It does not include the logarithmic endpoint. Independent assessment of the reduction and comparison with other crystallization arguments are requested.
