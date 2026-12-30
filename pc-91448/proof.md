# The joint dilute limit for a voltage-limited electron pulse

Denis Titov · PC-91448 · assisted by OpenAI Codex

## Result and inputs

With the normalization of [proposal 14112](https://github.com/OpenRSI-Foundation/physics-commons/issues/14112), for every joint sequence of integer $q\to\infty$ and $\rho\downarrow0$,
$$
 H_q(\rho/q)=2\rho^2+\left(4\sqrt3-\frac{64}{3\pi}\right)\rho^3+o(\rho^3).
$$
The [note by X. Zhang and Z. Cui](https://github.com/DelicateNorman/confined-electron-pulses/blob/b1f1c59791683439c04188be0720748848ad33f7/proof.pdf), here called ZC, gives the matching joint upper construction in §14, both iterated limits and the precise conjecture. I use that upper bound. I also use the boundary projection and scalar expansion of ZC §§2, 3, 12, 13, specifying their use below. The new part is the joint lower bound. In particular, a finite-charge pulse has modulus one and cannot simply be inserted into the relaxed constraint of ZC §10.

Write $e=\rho/q$. Take arbitrary competitors $U(x)=\exp(i\phi(x))$, with $\phi$ increasing from 0 to $2\pi q$ on $[-1,1]$, constant elsewhere and $0\le\phi'\le1/e$. It suffices to consider
$$
 H=H(U)\le 2\rho^2+O(\rho^3).
$$
Here $H=(4\pi^2)^{-1}\int_{\omega<0}|\omega|\,|\widehat{U-1}(\omega)|^2\,d\omega$, with $\widehat F(\omega)=\int e^{-i\omega x}F(x)\,dx$. The reduction follows from the joint upper estimate by testing competitors within $o(\rho^3)$ of the infimum.

All small errors below refer to the given joint sequence. Extend $U$ harmonically to the upper half-plane. The idea is to count its inverse images of a small disk with multiplicity. A low inverse image has to look locally like a simple Blaschke factor. The cap on its boundary speed then sees the other low inverse images as well. Sources too high for that description pay a fixed extra cost.

## 1. Retaining the interior source

Set $X=1-U=r+is$, $m=\int r$ on the boundary, and
$$
 K(x)=\frac{2}{\sqrt{1-x^2}(1+\sqrt{1-x^2})},\quad
 M=\int_{-1}^1 Kr,\quad c=M/\pi,\quad
 H=\frac{M^2}{8\pi^2}+\delta .
$$
In particular $K\ge1+3x^2/4$. Let $P_-$ project onto negative frequencies with the Fourier convention of the question. Write $g=x/(1+\sqrt{1-x^2})$ inside and $g=1/x$ outside the interval. Put $w=0$ inside and $w=\sqrt{1-1/x^2}$ outside. The projection identity of ZC (26) gives
$$
 A=P_-X=A_0+D,\qquad A_0=-\tfrac c2(w-1+ig),\qquad
 \int_{\mathbb H}|\nabla D|^2=2\pi\delta .
$$
Here $A,A_0,D$ extend anti-holomorphically. Indeed $-2\Im A$ has energy $2H$ in units of $2\pi$, equals the Hilbert transform of $r$ outside, and pairs with $g$ to give $M/(4\pi)$ in those units. The energy of $g$ is $1/4$. Orthogonal projection gives the decomposition. In formulas below $X_{\bar z}=A_{\bar z}$.

In particular $m\le M\le4\pi\rho+O(\rho^2)$. Write $\mathcal H$ for the Hilbert transform with kernel $1/(\pi x)$. Then $s=\mathcal H r+2\Im A$. On $[2,3]$, $\Im A=-\mathcal H r/2=O(\rho)$ by support and positivity of $r$. The homogeneous half-derivative seminorm of $\Im A$ is $O(\rho)$ by its energy. Integrating squared differences with one point in $[2,3]$ gives $\|\Im A\|_{L^2(-1,1)}=O(\rho)$. On $[-1,1]$, $|s|\le2$ and $s=\mathcal H r+2\Im A$. The [weak $(1,1)$ inequality for the Hilbert transform](https://sites.math.washington.edu/~hart/m582/Lecture7.pdf) bounds the integral over this interval of $\min(2,|\mathcal H r|)$ by $O(\rho\log(1/\rho))$ via integration of the distribution function. Thus $\|X|_{\partial}\|_1=O(\rho\log(1/\rho))$. By splitting the boundary Fourier integral at frequency one and using the negative energy above one, $\|A\|_2=O(\rho\log(1/\rho))$ as well.

Fix a smooth radial probability density $\sigma$ supported in $|u|\le\eta$ for a sufficiently small fixed $\eta>0$. Let $\Phi$ be the convolution of $-\log|u|$ with $\sigma$. Define the positive measure
$$
 d\Lambda=\sigma(U)(|U_z|^2+|U_{\bar z}|^2)\,dx\,dy.
$$
The signed variant with a minus between the squares has total mass $q$ by the degree formula. Indeed the compactified boundary runs $q$ times around the unit circle, and the support tested stays away from that boundary. Equivalently one may first apply degree on a large half disk cut off just above the real axis. For each competitor, uniform continuity at the compactified boundary keeps the preimage of the small target disk in the interior. Thus $\Lambda(\mathbb H)=q+O_\eta(H)$ by the negative energy bound. The exact chain rule reads
$$
 \Delta\Phi(U)=-2\pi\,d\Lambda/(dx\,dy)+
 B,\qquad B=8\Re\{\Phi_{uu}(U)X_z X_{\bar z}\}.
$$
Since $\Phi(U)=0$ on the boundary, integration against $y$ after subtracting $\Re X$ gives $m=2\pi\int y\,d\Lambda-\int yB$. First $\int yB=o(\rho)$, by Cauchy-Schwarz and $\int y|\nabla X|^2\lesssim\|X|_\partial\|_2^2=2m$ with the analogous estimate for $A$. Use here and below $\mathbb H$ for the upper half-plane.

This already implies $m\sim M\sim4\pi\rho$ and $\delta=o(\rho^2)$. Indeed, use the low disks of §2, whose construction uses only the cap and $H=O(\rho^2)$. On those disks (2) applied to $y$ gives total first moment at least $(2-o(1))ek$, since each low zero has height at least $(2-o(1))e$ by the compactness argument and $\sup_i d_i=O(\rho)$. Off the disks the measure has mass at least $q-k-O(H)$ at height at least $2e$. Hence $m\ge4\pi\rho-o(\rho)$ and the reverse follows from $M$.

Keeping the next term gives
$$
 m=2\pi\int y\,d\Lambda-32\rho^2+o(\rho^2)+o(\sqrt\rho)\sqrt\delta . \tag{1}
$$

For clarity, this uses the cross-term calculation in ZC (28)–(29), pp. 29–32, retaining the entire Laplacian term. Here are details of the errors. Plancherel gives $\int_{\mathbb H}y|\nabla X|^2=O(\rho)$ and at height $y$,
$$
 \|X\|_2^2+y^2\|\nabla X\|_2^2\lesssim\min(\rho,\|X|_{\partial}\|_1^2/y).
$$
Thus $\int_{y<\rho^{-2}} y^2|\nabla X|^2=o(\rho)$ and $\int_{y<1}|X|^2=o(\rho)$. Above $\rho^{-2}$ the weighted gradient energy is $o(\rho^2)$. The term with $D$ costs $o(\sqrt\rho)\sqrt\delta+o(\rho^2)$. For the $A_0$ term use $y|\nabla A_0|^2\lesssim\rho^2\min(1,y^{-3})$ from its square-root formula. Hence $\int y|X|^2|\nabla A_0|^2=o(\rho^3)$, so replacing $\Phi_{uu}(U)$ by $\Phi_{uu}(1)=1/2$ costs $o(\rho^2)$. Now $4X_z(A_0)_{\bar z}=\Delta(XA_0)$. Integration against $y$ gives $\int yB=\Re\int XA_0+o(\rho^2)+o(\sqrt\rho)\sqrt\delta$. These integrations by parts follow by height truncation as in ZC §13, using $\Phi(U)-r=O(|X|^2)$ near infinity and the slice estimates.

On the boundary $s=\mathcal H r-cg+2\Im D$, where $\mathcal H$ has kernel $1/(\pi x)$. Pair with $g\,{\bf1}_{(-1,1)}$. The error from $D$ is $O(\sqrt\delta)$ since the test is odd and in the homogeneous space of order $-1/2$. The negative Hilbert transform of this test takes the value $1-2/\pi$ at zero and grows at most logarithmically at the ends. Since $r/m$ concentrates at zero and $M-m=o(\rho)$, we get
$$
 \int_{-1}^1 sg=m(1-2/\pi)-c(2\pi-6)+o(\rho).
$$
It follows that $\Re\int XA_0=(c/2)(m+\int_{-1}^1 sg)=32\rho^2+o(\rho^2)$, as used in (1).

## 2. Low cores and everything else

There are fixed $b>0$, $\eta>0$ and a radius $0<d<1/4$, independent of the sequence, with the following properties for all sufficiently late members. List all zeros $z_i=a_i+iy_i$ of $U$ with $y_i\le (2+b)e$. Call their number $k$.

* $3e/2\le y_i\le (2+b)e$. The abscissas are separated by $10e$ or more and lie inside the pulse, at least $3e$ from either end.
* In the disks $B_i=B(z_i,de)$ the map is one-to-one, orientation preserving and maps onto a set containing $|u|\le2\eta$. Outside the disks, $\Lambda$ is supported at heights at least $(2+b/2)e$.
* For every real harmonic function $f$ on $2B_i$,
$$
 \left|\int_{B_i} f\,d\Lambda-f(z_i)\right|
 \le C \sup_{2B_i}|f|\, d_i,\qquad
 d_i=\|\nabla A\|_{L^2(2B_i)} . \tag{2}
$$
Moreover $\Lambda(B_i)=1+O(d_i^2)$.

Here is the compactness argument, including the rigidity at the lowest possible height. Translate horizontally and rescale by $e$. The boundary maps are 1-Lipschitz, with unit modulus. Local uniform convergence along a subsequence passes to the Poisson extensions up to the real line, by the uniform tail bound on the Poisson kernel. Convergence is smooth on interior compacts. The limit is holomorphic since the anti-holomorphic Dirichlet energy is scale invariant and tends to zero. A zero at $iY$ forces $Y>0$. Divide the limit by $(z-iY)/(z+iY)$. The quotient maps into the closed disk by Schwarz's lemma and has modulus one on the real axis. By local reflection there, its phase derivative is nonnegative, strictly positive at zero unless constant, by the boundary point lemma applied to the log modulus. Thus $1\ge 2/Y$, and equality forces exactly the simple factor times a unit constant.

Consequently when $b$ is sufficiently small every such centered map near a low zero is uniformly close, in interior $C^1$ and locally up to the boundary in values, to a rotated factor of height 2 in scaled coordinates. Otherwise take $b\to0$ in the compactness argument. This gives the height and endpoint assertions (the factor is nonconstant on every boundary interval). Two nearby low zeros would contradict injectivity near the limiting simple zero or uniqueness of that zero in the limit. Fix $d$ small so the derivative on the doubled scaled disk is within a small fraction of the invertible derivative at the center of the model. This gives uniform local inverse bounds. After fixing $b,d$, all sufficiently small values at height at most $(2+b/2)e$ are within $de/2$ of a listed zero. Indeed a violating sequence with value tending to zero would limit to a simple zero there, persisting by local degree at height below $(2+b)e$. This proves the assertions with one fixed small $\eta$.

To see (2), remove the anti-holomorphic part of $U$ on this disk, retaining its value at the center. In scaled $C^1$ on an intermediate disk this costs $O(d_i)$ by interior estimates on the derivative. The resulting holomorphic inverse and the original inverse differ by $O(d_i)$ in scaled position over the support of $\sigma$. Both take values in the inner disk after shrinking $\eta$. The signed Jacobian part integrates $f$ composed with the original inverse. For the holomorphic inverse, the radial mean value formula gives $f(z_i)$ exactly. The gradient bound for $f$ controls the change. The two copies of anti-holomorphic energy in the unsigned correction cost $O(d_i^2)$ for a bounded test. In particular $k\le q$ eventually, by total mass and integrality.

The local errors obey
$$
 \sum_i d_i\lesssim \sqrt{q\delta}+q\rho\sqrt e .
 \tag{3}
$$
Indeed the doubled disks are disjoint, and $|\nabla A_0|\lesssim\rho/\sqrt e$ there. Applying (2) with $f=y$ and charging the rest at its minimum height gives
$$
 \int y\,d\Lambda\ge \sum_i y_i+(2+b/2)e(q-k)
 -O\big(e(\sqrt{q\delta}+q\rho\sqrt e+H)\big). \tag{4}
$$

## 3. A summed boundary estimate

Fix $0<\kappa<1$ and take $h=\kappa\sqrt\rho$. Choose a smooth nonnegative probability density $P$ supported in $(-1,1)$, and put
$$
 W_i(x)=h^{-1}P((x-a_i)/(eh)).
$$
Its integral is $e$. For **any subset** $I$ of the low centers, write $W=\sum_{i\in I} W_i$ and extend harmonically. We claim
$$
 |I|\ \ge\ 2\pi\sum_{j=1}^k W(z_j)
       -o_\kappa(q\rho)-o_\kappa(q/\sqrt\rho)\sqrt\delta .
 \tag{5}
$$
The little-oh terms tend to zero relative to the indicated factors with $\kappa$ fixed, uniformly over subsets.

In fact $\int W\phi'\le |I|$. Green's identity gives
$$
 \int W\partial_y\Phi(U)|_{0}
 =2\pi\int W\,d\Lambda-\int W B .
$$
It applies by truncation, since $\Phi(U)$ has zero trace, $U-1$ is the Poisson extension of a compact Lipschitz function and its first derivatives converge in boundary $L^2$. On the boundary the difference between $\partial_y\Phi(U)$ and $\phi'$ is a real linear expression in $U_{\bar z}$ with coefficients given by $\bar U$ and constants, since $U_y=iU_x-2iU_{\bar z}$. For the $D$ component of the boundary error, duality bounds the integral by $C\sqrt\delta\|W\bar U\|_{\dot H^{1/2}}\lesssim\sqrt{q\delta}/h$. Indeed the $L^2$ norms of the test and its derivative are at most $C\sqrt{qe/h}$ and $C\sqrt{q/(eh^3)}$. For $A_0$ the cost is $O(q\rho\sqrt e)$ by distance from the ends.

In the bulk, $|W|\lesssim 1/h$ and $\int|\nabla U|^2=2\pi(q+2H)$ by the degree identity. The $D$ part costs $O(\sqrt{q\delta}/h)$. For the smooth part one needs
$$
 \int_{\mathbb H} W^2|\nabla A_0|^2=o_\kappa(q\rho^2).
$$
Separation and summation of the Poisson kernel give $W\lesssim1+(h+y/e)^{-1}$ (sum the nearest bump and then the integral tail). Above height $e$ the integral is $O(\rho^2)$. Below that height, the slice integral of $|\nabla A_0|^2$ is at most $C\rho^2(1+|\log y|)$ by the two square-root singularities. The additional factor after integrating in height is bounded by $Ce(1+|\log(eh)|)/h=o_\kappa(1)$. Thus the $A_0$ bulk error is $o_\kappa(q\rho)$ by Cauchy-Schwarz. Finally discard positive source mass outside the disks and use (2)–(3) with $W$ uniformly bounded on the doubled disks. The error from the two terms on the right of (3), divided by $q$, is bounded by $C(\sqrt{\delta/q}+\rho\sqrt e)$. The larger error $\sqrt{q\delta}/h$ above, divided by $(q/\sqrt{\rho})\sqrt\delta$, has coefficient $1/(\kappa\sqrt q)$. This proves (5), using $q\to\infty$ for the factor $\sqrt q$ improvement.

Write $Y_i=y_i/(2e)$. The self term satisfies
$$
 2\pi W_i(z_i)\ge Y_i^{-1}-C h^2\ge 2-Y_i-C h^2 .
$$
Take first $I=\{i:Y_i<1\}$. By positivity of all other terms,
$$
 \sum_i (1-Y_i)_+\le C q h^2+o_\kappa(q\rho)+o_\kappa(q/\sqrt\rho)\sqrt\delta .
$$
Equations (1), (4) and $H\ge 2\rho^2+(\rho/\pi)(M-4\pi\rho)+\delta$ now imply
$$
 \delta=O(\rho^3),\qquad
 M-m=O(\rho^2),\qquad
 q-k+\sum_i|Y_i-1|=O(q\rho). \tag{6}
$$
Indeed keep $\kappa$ fixed, retain the positive parts and the height surcharge in (4), and absorb $o_\kappa(\rho^{3/2})\sqrt\delta$ into half of $\delta$ plus $o_\kappa(\rho^3)$. The estimate for the negative parts then gives $\sum(1-Y_i)_+=o(q\rho)$ by sending $\kappa$ to zero. The constant on $qh^2$ is independent of $\kappa$.

There is a subset $S$ of $q-o(q)$ centers with $Y_i=1+o(1)$ uniformly, by (6). On this subset separations divided by $e$ tend uniformly to infinity by the simple-factor compactness argument above. Use (5) with all centers and keep just the ordered cross terms from $S$. For $i\ne j$ in $S$ the Poisson formula gives $2\pi W_i(z_j)=(4+o(1))e^2/(a_i-a_j)^2$ uniformly. Thus, first with fixed $\kappa$ and then letting it decrease to zero,
$$
 \sum_i(Y_i-1)\ \ge\
 (4-o(1))e^2\sum_{i\ne j\in S}\frac{1}{(a_i-a_j)^2}-o(q\rho).
$$
More explicitly the discarded self error divided by $q\rho$ has limsup bounded by $C\kappa^2$ for every $\kappa$, and the ordered sum times $e^2$ is $O(q\rho)$ by (6). Substitution gives
$$
 m\ge4\pi\rho-32\rho^2+
 (16\pi-o(1))e^3\sum_{i\ne j\in S}(a_i-a_j)^{-2}-o(\rho^2).
 \tag{7}
$$

## 4. Location cost on two scales

For fixed nonnegative smooth compactly supported $\psi$,
$$
 \int r(x)\psi(x/\sqrt\rho)\,dx
 =4\pi e\sum_{i\in S}\psi(a_i/\sqrt\rho)+o(\rho). \tag{8}
$$
Test the Laplacian of $\Phi(U)-r$ against $y\psi(x/\sqrt\rho)\chi(y/\sqrt\rho)$, where $\chi$ is smooth, compactly supported and one near zero. The transfer of the Laplacian onto the test costs
$$
 O\left(\rho^{-1}\int_{y<C\sqrt\rho} y|X|^2\right)
 =O(\|X|_{\partial}\|_1^2/\sqrt\rho).
$$
This is $o(\rho)$ by the boundary $L^1$ estimate in §1.

The bulk cross term is $o(\rho)$ by $\int y|\nabla X|^2=O(\rho)$ and $\int_{y<C\sqrt\rho} y|\nabla A|^2=O(\sqrt\rho\,H)$. For the source term, (1), (2), (6) show that the integral of $y$ outside the disks of $S$ is $o(\rho)$, since the disks already supply $2\rho+o(\rho)$. The test factor varies by $O(e/\sqrt\rho)$ across a disk. Applying (2) to $y$ proves (8).

Let $\nu_q=q^{-1}\sum_{i\in S}\delta_{a_i/\sqrt\rho}$. By (8) and the second moment bound for $r$, these measures are tight and converge along a subsequence to a probability $\nu$ (the normalized measures from $r$ have uniformly bounded rescaled second moments). On the central scale the term $3x^2/4$ in $K-1$ therefore contributes at least $3\pi\int t^2d\nu(t)$ to the liminf of $(M-m)/\rho^2$, first testing on bounded rescaled sets.

On any fixed symmetric compact subinterval pair away from zero and the endpoints, $r\ge s^2/2$ and the odd part of $s/\rho$ tends weakly to $4(1/x-g(x))$. This follows by testing $s=\mathcal H r-cg+2\Im D$ against smooth odd functions and using (6), which also bounds the local $L^2$ norms. The sets are disjoint from each fixed central test for all late members. Exhausting the exterior as in ZC (30) adds
$$
 8\int_{-1}^1(K-1)(1-x^2)x^{-2}\,dx=32/3 .
$$
Indeed the integrand before multiplication by 8 is $1-(1+\sqrt{1-x^2})^{-2}$. Thus
$$
 \liminf (M-m)/\rho^2\ge 32/3+3\pi\int t^2\,d\nu(t). \tag{9}
$$

## 5. Ordered neighbors and the constant

Write $t_i=a_i/\sqrt\rho$ for $i\in S$. In any interval of length $l$ containing $p$ such points in increasing order, the sum of all forward distances to the $j$th next point within the interval is at most $jl$. Convexity of the inverse square gives the lower bound $(p-j)^3/(jl)^2$ for the sum of the corresponding inverse squares when $p>j$. Count both orders, divide by $q^3$, pass to the limit on any finite disjoint list of intervals with boundary of zero $\nu$-mass, then sum over $j$. The result is at least $(\pi^2/3)\sum\nu(I)^3/|I|^2$. Hence
$$
 \liminf q^{-3}\sum_{i\ne j\in S}(t_i-t_j)^{-2}
 \ \ge\ \frac{\pi^2}{3}\int f^3,\qquad d\nu=f\,dt.
$$
In detail, bounded left side implies an $L^3$ bound on piecewise mean densities on arbitrarily fine translated grids (use finite exhaustion and avoid atoms on grid boundaries). Their weak $L^3$ limits represent $\nu$ by testing continuous compactly supported functions. This also proves the inequality by lower semicontinuity. Boundedness follows here from §3.

Combining (7), (9) and the tangent bound for $H$ gives
$$
 \liminf\frac{H-2\rho^2}{\rho^3}
 \ge -\frac{64}{3\pi}+
 \int_{\mathbb R}\left(\frac{16\pi^2}{3}f^3+3t^2 f\right)dt .
$$
One may start with a sequence realizing the lower limit and then extract the subsequence above. Among probability densities the minimum of the integral is $4\sqrt3$, attained at
$$
 f_*(t)=\frac{\sqrt3}{4\pi}\sqrt{(8/\sqrt3-t^2)_+}.
$$
This follows by the supporting line inequality for the cubic, since $16\pi^2 f_*^2+3t^2$ is constant on its support and no smaller elsewhere. Direct integration gives its normalization and the value. This is the same final variational problem as in ZC §13. Applying the estimate to sequences within $o(\rho^3)$ of the infimum and using their §14 upper construction proves the assertion.
