# Five traceless contact fluctuations of the three-dimensional SU(2) Wilson measure

**Denis Titov · Independent researcher**  
**PC-141 · YM-D5 · Partial result**

## 1. Scope and theorem

Take the pure Wilson specification on the infinite cubic lattice. Unit steps in formulas below have physical size $a=L^{-K}$, $L\ge13$ fixed and odd. Let $K\to\infty$ and allow $B=a\beta$ to **move arbitrarily** in a compact subinterval of $(0,\infty)$. Use at each step any Gibbs law invariant under a finite-index subgroup of translations. This includes infinite-volume limits of cubic periodic tori at that step. The local densities use product probability Haar and weight
$$
 \exp(-\beta\sum_p A_p),\qquad
 A_p=1-\tfrac12\operatorname{tr}U_{\partial p}=\tfrac12|1-U_{\partial p}|^2
$$
in unit quaternions, with squares counted once. No uniqueness, mass gap or continuum reconstruction is assumed.

Take the lattice form of [YM3 II, introduction, equation labelled sf-lat](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex). At a positive bond $b=(x,x+e_l)$ let $i,j$ be the remaining axes, $i<j$. Use the two squares starting with this bond and turning in directions $\pm e_i$, with holonomies $W_x(l,\pm i)$ based at $x$. Put
$$
 w(U)=(U-U^{-1})/(2\mathrm i),\quad
 u_{b,i}=-[w(W_x(l,i))-w(W_x(l,-i))]/2,\qquad
 q_b=\tfrac12\operatorname{tr}(u_{b,i}u_{b,j}).
$$
For a real symmetric smooth compact matrix test $H$ on physical space define
$$
 \mathcal T_a(H)=a^{-1}
  \left[\sum_{p\perp i} H_{ii}(ax_p)A_p
       -\sum_{b\parallel l} H_{ij}(ax_b)q_b\right],
 \qquad Z_a(H)=B a^{3/2}(\mathcal T_a(H)-\mathbb E\mathcal T_a(H)). \tag{1}
$$
Sum over all normal or bond directions, counting an off-diagonal pair **once**. The positions are face and bond centres in unit coordinates. Thus the weights in $Z_a$ multiply $a^{3/2}\beta$ times centred insertions.

Use probability Haar $dk$ on $[-\pi,\pi]^3$ with opposite sides identified. Set
$$
 s_i(k)=\frac{\sin^2(k_i/2)}{\sum_j\sin^2(k_j/2)},\qquad c_i(k)=\cos(k_i/2)
$$
with an arbitrary convention at zero. Define
$$
 d=\tfrac32\int(1-s_1)^2\,dk,\quad o=\tfrac32\int s_1s_2\,dk,\quad
 \alpha=d-o,\qquad
 \gamma=3\int c_1^2 c_2^2(s_3+2s_1s_2)\,dk. \tag{2}
$$

**Theorem.** For pointwise traceless $H$, the variables (1) converge for every finite set of tests in distribution with convergence of all first and second moments to a centred Gaussian family with covariance
$$
 \int_{\mathbb R^3}\left[\alpha\sum_i H_{ii}J_{ii}
                 +\gamma\sum_{i<j} H_{ij}J_{ij}\right]\,dx . \tag{3}
$$
The convergence holds for every sequence of labels and states just specified. In fact the centred, site-averaged, $\beta$-weighted traceless fields defined below have bounded spectral densities near zero lattice frequency for large $K$, converging there in essential supremum to the corresponding free quadratic densities.

We have $\alpha\ge1/2$ and $0<\gamma\le3/4$. The bare contact form is therefore anisotropic. Keeping diagonal coefficients fixed, the unique positive multiplier of off-diagonal tests making (3) a multiple of the Frobenius pairing is
$$
 z_{\rm contact}=\sqrt{2\alpha/\gamma}\ \ge\sqrt{4/3}. \tag{4}
$$
Section 8 certifies $1.6829<z_{\rm contact}<1.6954$. This is a contact normalization only. In particular it does not fix the physical improvement or matching coefficients.

**Joint corollary using [the scalar result, #9759, Theorem 2](https://github.com/DTitovAI/physics-commons-research/blob/059518aeb6564b4e4454f4eb9960b6b4bf549e21/pc-141-ym-d4-wall-energy/proof.md).** For almost every **fixed** $B=b>0$ one can simultaneously include all scalar tests $H=fI$ on the same states. Their covariance is $3\int fg$ and they are independent of the limiting traceless family. The first and second moment conclusion extends jointly. The fixed-label qualification belongs to this extension.

For a nonzero traceless test the original centred observable has fluctuations of order $1/(Ba^{3/2})$. No deterministic subtraction makes it tight, by convergence to a continuous nondegenerate law after scaling. Equation (3) vanishes for disjoint supports. It does not give a positive separated spin-two weight or the contact terms in the translation Ward identity.

## 2. Symmetries of the Gibbs laws

We give the reflection input explicitly. This section adapts the two-layer exchange, chain extension and folding arguments of [YM3 I, IV-29-30, IV-29-36, IV-29-40 and IV-54-9 through IV-54-17](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_I.tex), using real features for the insertion. Both YM3 texts are tentative. We need no inference from their continuum claims.

At fixed $\beta>0$, a periodic Gibbs state is translation invariant and reflection positive at planes $x_i=c,\ x_i\pm x_j=c$, $c$ integer. Here positivity means $\mathbb E[(\overline{F}\circ\theta)F]\ge0$ for continuous local $F$ using bonds in the closed positive half. It implies reflection symmetry by polarization with the constant and, for arbitrary observables, by the common periods below (translate support into the half and translate its reflection back).

**Common periods.** Regard one coordinate as time, let $u_t$ denote the horizontal layer and let $w_t$ denote the vertical links to the next layer, acting as a gauge on $u_{t+1}$. The vertical plaquettes between layers give the product kernel
$$
 k_S(u,v)=\prod_{e\in S}\exp[\beta(u_e\cdot v_e-1)]
       =\langle \phi_S(u),\phi_S(v)\rangle,\qquad v=w_t\cdot u_{t+1}.
$$
On each bond take the direct sum of real tensor powers of a unit quaternion with coefficients $e^{-\beta/2}(\beta^m/m!)^{1/2}$, then tensor over $S$. These continuous features have norm one and their finite coordinates span the polynomials. In particular this kernel is injective on finite signed measures, by the squared norm of the integrated feature and polynomial density.

For a finite horizontal set $S$ and a real skew finite matrix $D$ on feature coordinates (extended by zero), insert at a single interface
$$
 A_\epsilon=\langle\phi_S(u),\exp(\epsilon D)\phi_S(v)\rangle/k_S(u,v).
$$
It is positive for sufficiently small real $|\epsilon|$, with log equal to $\epsilon\langle\phi_S(u),D\phi_S(v)\rangle/k_S(u,v)+O(\epsilon^2)$ uniformly. On cubic tori pack copies at translates by a fixed common period multiple, large enough that horizontal sets at a given height are disjoint. The product expectation is at most one. Indeed on a whole horizontal slice let $Q$ be the Hilbert-Schmidt map from feature space to functions, $Qh(u)=\langle\phi(u),h\rangle$, $P$ the gauge average and $E$ multiplication by the horizontal Wilson factor. Integrating vertical links gives the kernel operator $E Q X_t Q^*P$ with $X_t$ the product of the orthogonal insertions, identity elsewhere. Cyclic integration gives the trace of the product of $X_t M$, $M=Q^*PEQ\ge0$ since $P,E$ commute. Trace Hölder bounds its absolute value by $\operatorname{Tr}M^N$, the unperturbed integral for $N$ layers.

We use the following comparison repeatedly. On a box of linear size $N$ (also tilted boxes below) the Gibbs marginal on positive bonds based inside is at most $\exp(C_\beta N^2)$ times the torus law on these coordinates. Condition on the exterior and compare exponents and normalizers, since only $O(N^2)$ bounded face terms differ at the seams. Thus the log of a torus exponential expectation is at least the Gibbs mean of the exponent minus $O_\beta(N^2)$ by Jensen. Periodized local sources can also cost $O(N^2)$ for seam copies at fixed spacing and strength. Applying this to the packed logarithms, dividing by the number of copies of order $N^3$ and taking both signs of $\epsilon$ gives zero expectation of the linear coefficient. Its numerators span the antisymmetric polynomials and the denominator is symmetric and bounded below. Hence the joint two-layer law of $(u_t,w_t\cdot u_{t+1})$ is exchangeable.

In temporal gauge based at $t$ all vertical links are set to one by taking successive vertical products as vertex gauges. The DLR equations (conditional Gibbs laws) for horizontal links become the chain equations with interactions $k_S$ between adjacent layers and the usual planar action. This follows by Haar substitution at fixed vertical links. The transformed horizontal variables outside the resampled set depend only on unsampled links, so the substitution also applies inside every cylinder expectation. Two solutions agreeing on two entire consecutive layers agree everywhere. Indeed, given equality on layers $m,\ldots,n$, $m<n$, write $v$ for the variables on finite $S$ at $n$, $y$ for the same set at $n+1$ and $c$ for the known block except $v$. The conditional kernel for $v$ is proportional to $k_S(v,y)\Phi(v,c)$, where $\Phi$ consists of the planar weight meeting $S$ and the lower interaction. Both $\Phi$ and the normalizer $N(y,c)$ are bounded away from zero. Integrating $\psi(v)\chi(c)/\Phi(v,c)$ determines the transform by $k_S$ of the $(y,c)$ marginal divided by $N$, tested against arbitrary continuous $\chi$. Injectivity recovers that marginal, and the kernel gives the joint law. Enlarge $S$, then extend in either direction. Applying this to the time reflection about $t+1/2$ gives equality by exchange. This descends to the original gauge-invariant observables because temporal gauge respects reflection on the gauge orbits. All local laws then agree by averaging the test over gauges at the vertices in its support. Indeed the DLR equation for all links incident to a vertex is invariant under that vertex gauge, including at fixed exterior links. Products of consecutive such reflections give periods $2e_i$ in all directions.

**Diagonal and site planes.** Fix a plane, translating its equation to height zero, with normal $n=e_i$ or $e_i\pm e_j$. For any real positive-half local observable $A$, choose a slab of integer height $h$ divisible by four containing its support. Repeat the source at translations by $hn/|n|^2$ and by large even transverse periods along the perpendicular coordinate axes or $e_i\mp e_j,e_l$. All are common periods. Use tori with $2m$ slabs and $m$ repeats of each transverse period. These have a fundamental box in the indicated coordinates, retaining the same-parity condition on the two tilted coordinates, with $O(m^2)$ seam sites.

Reflection through a slab wall and its opposite gives positivity on this torus. Condition on in-plane bonds. A diagonal crossing plaquette has opposite vertices on the mirror and two reflected paths between them, so its weight is the positive kernel $k$ of the two path products. The kernel expansion above, multiplied over crossings, gives a sum of squared integrals. Other terms occur in reflected pairs or are on the plane. At a site cut there are no crossing squares. This argument requires the adapted torus.

Add $t>0$ times the repeated source to the exponent. Its partition function is bounded above by the one with successive copies alternately reflected into adjacent slabs. To see this, use the original and reflected slab patterns as two letters. Cauchy–Schwarz at opposite walls bounds each word integral by the geometric mean of the two integrals obtained by copying one half by reflection. A maximizing word having a longest cyclic alternating run must alternate everywhere, since a cut at the end doubles that run up to full length. The two alternating words have the same integral by translation. The folded law is positive at the chosen mirror and all its source copies have the same mean by symmetry. Comparing the original source from below by the box inequality, and the folded one from above by the derivative at $t$ of its convex log integral, gives
$$
 \nu(A)\le \nu_{m,t}^{\rm folded}(A)+O_{\beta,t,A,h}(m^{-1}).
$$
Take a subsequential limit first in $m$, then as $t\downarrow0$. Local conditional kernels pass to the limits by continuity and the fixed finite source periods. This gives a periodic Gibbs law positive at the mirror with expectation of $A$ at least $\nu(A)$.

Periodic laws now form a compact convex set by the common periods. The mirror-positive subset is closed and convex. Any separating real continuous test can be approximated by a local one and moved into the positive half by a common even translation. The comparison just proved rules out strict separation. Thus all these laws are mirror positive. Reflection invariance at integer sites and at half-integer coordinate planes gives unit translations. The remaining reflections give all signed permutations.

## 3. Control of the affine displacement

Write $R=L^{\lfloor\sqrt K\rfloor}$. Powers of $R$ and $K$ are $\beta^{o(1)}$. We use the finite-cell and pressure arguments from the scalar analysis in [#9759, Sections 2–6](https://github.com/DTitovAI/physics-commons-research/blob/059518aeb6564b4e4454f4eb9960b6b4bf549e21/pc-141-ym-d4-wall-energy/proof.md). We detail the arguments and the changes for nonscalar weights. Put $C_x$ equal to half the action on the six faces of a unit cube. Uniformly for the laws of Section 1,
$$
 \mathbb E\beta C_x=3+O(R^{-1/3}),\qquad
 \sup_{K\ {\rm large}}\mathbb E\exp(\beta C_x/2)<\infty. \tag{5}
$$

Divide space into cubes of side $R$ and fix all bonds tangent to their face planes, the walls. The remaining interiors are conditionally independent by the Gibbs equations. For a cell fix a spanning tree on the boundary, then a vertical forest from the lower face to all strictly interior sites. Gauge fixing costs no integral factor by successive Haar substitutions. In the fixed-boundary problem there are
$$
 q=3R(R-1)^2-(R-1)^3=2R^3-3R^2+1
$$
variable edges after this operation. A free cube instead has $q^F=2R^3+3R^2$. Let $D$ denote the scalar linear curl of the variable coordinates on non-wall squares and $P_D$ its range projection, extended by zero on wall squares. Orient the curls by the positive normals. Its Gram matrix has spectrum in $[cR^{-C},CR^C]$, as does the free version. Indeed each remaining coordinate is a loop sum along its edge and the tree, expressible by polynomially many face sums by commuting steps of distinct axes inside the cube and cancelling backtracks. The group version bounds each distance from the identity by $CR^C$ times the square root of the total action, since conjugation preserves distance. On the boundary alone fill the simple tree cycles on the cubical sphere with at most $6R^2$ faces, multiplying conjugated plaquettes along a dual tree. Thus in exponential coordinates the boundary vector $z$ has norm at most $CR^C\sqrt{S_{\partial}}$, where $S_{\partial}$ is the face action.

Call a cell good if $S_{\partial}\le\beta^{-4/5}$. Write $S$ for its non-wall action. Under the conditional law at a good boundary the event $S>\beta^{-3/4}$ has probability smaller than any inverse power of $\beta$. Indeed a product of interior coordinate balls of radius $\beta^{-1}$ gives a lower bound $\exp[-CR^C(\beta^{1/5}+\log\beta)]$ on the normalizer. Consequently one can integrate on a coordinate ball of radius $CR^C\beta^{-3/8}$ with sufficiently enlarged polynomial factor. On this ball the action times $\beta$ equals
$$
 \tfrac{\beta}{2}\|Dx+D_{\partial}z\|^2+O(R^C\beta^{-1/8}),
$$
where $D_{\partial}$ uses the boundary columns on non-wall squares. This follows by expanding quaternion products to first order and squaring. The product Haar Jacobian relative to its value at zero is $1+O(R^C\beta^{-3/4})$. The approximating Gaussian in $x$ has mean of size at most $CR^C\beta^{-2/5}$ and covariance norm at most $CR^C/\beta$, by the Gram bounds. Its tail outside the ball is also superpolynomially small, even with polynomial weights. After normalization the densities on the ball therefore agree to relative error $O(\beta^{-c})$ for some $c>0$. Under this Gaussian the scaled linear curls are
$$
 M+G,\qquad M=\sqrt\beta(I-P_D)D_{\partial}z,\qquad
 G\sim N(0,P_D\otimes I_3). \tag{6}
$$
Use componentwise projections on three colours. Wall rows, when needed in a local polynomial, have deterministic scaled curl $\sqrt\beta\,D_{\rm face}z$ and zero fluctuation.

For clarity, (5) follows without differentiating an asymptotic twice. On even cubic tori of side $N$ divisible by $R$ and $N\ge 1/a$, the log partition function per site is
$$
 p_N(B)=C_K-3\log B+O(K/R)
$$
on enlarged compact label intervals. In fact the free and the nearly pinned (all wall bonds within $\beta^{-2}$ of the identity) cell log integrals equal
$$
 q'\log h+\tfrac32 q'\log(2\pi/\beta)-\tfrac32\log\det D'^*D' +O(\beta^{-c}),
$$
using the respective dimensions and Gram matrices, with $h$ the Haar density at zero. This follows by the preceding ball comparison, now with all squares in the free case, and negligible minimum for the pinned case. The two expressions differ by $O(R^2K)$ by interlacing, since the fixed-boundary Gram is a principal submatrix. Restricting the walls to the indicated balls for the lower bound costs $O(N^3K/R)$ in log weight including the wall faces. For the upper bound drop squares outside vertex-disjoint free cubes spaced by $R+1$, losing relative volume $O(1/R+R/N)$. Convex secants of width $R^{-1/3}$ give $|p_N'(B)+3/B|\le CR^{-1/3}$.

The cube chessboard inequality on these tori bounds the expectation of $\exp(\sum v_x C_x)$ by the product of the constant-weight expectations to power $1/N^3$ for each $x$. Indeed site cuts condition on plane bonds, leaving independent reflected halves. Divide a layer word expectation by the geometric product of its constant-letter expectations, each occurrence with exponent $1/N$. The ratio satisfies the reflection Cauchy–Schwarz bound. A maximizer with longest constant cyclic run is constant by doubling that run at a cut. Apply in the three directions in turn. To transfer the single-cube bound to $\nu$, pack $n\asymp N^3$ copies of $F=\exp(t\beta C_x)$ in distinct cubes. The box inequality of Section 2 and expansion of $\prod(1+u F_j)$ for $u>0$ give
$$
 \nu\log(1+uF)\le O_\beta(N^2/n)+
 \log(1+u\exp[p_N((1-t)B)-p_N(B)]).
$$
Let $N\to\infty$ at fixed mesh, then $u\downarrow0$, using boundedness at that mesh. Take $t=1/2$, or take both signs $t\to0$ with the uniform first-derivative bound. This proves (5). All fixed moments of $\beta A_p$ and $\beta q_b$ are bounded, the latter by the incident $\beta A_p$ since $\|w(U)\|^2\le 2A_p$ in the half-trace norm.

In particular the bad-cell probability is $o(1)$ by (5) and Markov. In a good cell the comparison (6) gives a lower bound
$$
 \mathbb E(\beta S\mid\text{walls})\ \ge\
 (1-O(\beta^{-c}))(3q+\|M\|^2)/2-O(\beta^{-c}).
$$
But the mean of $\beta S$ is at most $R^3\mathbb E\beta C_x$, by summing unit cubes. Consequently
$$
 \mathbb E[{\bf1}_{\rm good}\|M\|^2]=o(R^3). \tag{7}
$$
For wall rows we have even $O(R^2)$ in expectation on good cells for the corresponding sum of squared scaled linear curls, by the Taylor comparison and (5). Individual linearized rows on the good event have bounded averaged moments of every fixed order. More precisely, for each fixed $p$ and each non-wall row $r$, $\mathbb E[{\bf1}_{\rm good}|M_r|^{2p}]\le C_p$. Use conditional Jensen for the Gaussian, compare its $\|M_r+G_r\|^{2p}$ on the ball to $(2\beta A_r+O(\beta^{-c}))^p$ and then use (5). The wall version is deterministic given the walls. These observations will also justify the quadratic comparisons at one site.

The need for (7) is real. With a signed diagonal weight $W$ on rows the extra conditional variance from (6) for the half square is $\|P_D W M\|^2$. For $R=2$, signs $+1,-1,0$ on planes $12,13,23$ and a unit scaled edge perturbation of one colour from $(0,0,1)$ to $(1,0,1)$, the linearized extra variance is $61/288$. The pure quadratic variance is $7/4$. For the scalar weight the extra term vanishes identically. See [check.py](check.py).

## 4. A lower spectral measure and a small positive remainder

Use the following six centred site fields $V(x)$ in unit coordinates. For $V_i$ take the average of $\beta A_p$ over the four incident faces of normal $i$ at the vertex $x$. For $V_{ij}$ take the average of $-\beta q_b$ on the two incident bonds in direction $l$. Subtract the mean in each case. They transform exactly under signed permutations as the three diagonal and three off-diagonal entries. Indeed reflection of a petal axis exchanges the two turns, while reversing the common bond negates and conjugates both differences by the same link. In particular $V_i-V_j$ is odd under both diagonal mirrors interchanging $i,j$, and $V_{ij}$ is odd under each of the two site mirrors normal to $i,j$.

Let $P_\infty$ be the orthogonal projection onto divergence-free fields on dual edges, identifying those edges with oriented lattice faces. In the Fourier convention with phases at their centres it has multiplier
$$
 P(k)=I-\frac{r(k)r(k)^t}{|r(k)|^2},\qquad r_i(k)=\sin(k_i/2). \tag{8}
$$
Indeed the signed sum around a cube has these multipliers up to the common factor $2\mathrm i$. The centre phases are only used to express the multiplier. Site spectral densities below are periodic in ordinary site coordinates. Take three independent real Gaussian fields with this projection covariance. Define $V^0$ by the same site averaging and centering, replacing $\beta A_p$ by half the squared norm of the three colours on its dual edge. For $-\beta q_b$ use the dot product of the normal $i$ field averaged over its two faces meeting the bond, and the analogous average for normal $j$. The first average is in direction $j$, the second in direction $i$. The sign is positive since the oriented curls in the two petal differences have opposite Levi-Civita signs. This is the linearization in (6) followed by the quadratic observable. Denote the matrix spectral density of $V^0$ by $F$. It is continuous: Wick's identity expresses each covariance as a finite sum of products of translated $\ell^2$ kernels, hence an $\ell^1$ sequence.

For the stationary interacting field write $\mu$ for its positive matrix spectral measure, normalized by $\int d\mu=\operatorname{Cov}(V(0))$. We prove
$$
 \mu=F_K^-\,dk+\Lambda_K,\quad
 F_K^-\ge0,\quad \|F_K^--F\|_\infty=o(1),\quad
 \Lambda_K\ge0,\quad\operatorname{tr}\Lambda_K(\mathbb T^3)=o(1). \tag{9}
$$

Use $\mathcal H$ consisting of the walls and the interiors of bad cells. In the averaged conditional covariance take the expectation over $\mathcal H$ and also average uniformly over the $R^3$ grid offsets. This gives the first term in (9), stationary by translation invariance. The second term is the analogous covariance of the conditional means, hence positive. Each observable splits into a sum of cell terms and a fixed part: expand each bond product into four petal pairs. If the common bond lies in one wall, one of the two petal directions is tangent to that wall, and those petals are fixed. At an intersection of two walls all petals are fixed. Otherwise all non-wall squares of a pair are in the same cell. This also shows finite range of the conditional covariance. In a good cell we may use its own tree gauge since the dot products of two petals are invariant under simultaneous conjugation at their base. The face terms of a mixed pair are on that cell.

For a bounded vector of complex site weights, the contribution of one good cell to the conditional variance of the weighted sum differs from the purely quadratic Gaussian variance with projection $P_D$ by at most
$$
 C\big(\|M\|^2+\|M_{\rm face}\|^2\big)
 +O(\beta^{-c})\big(1+\|M\|^2+\|M_{\rm face}\|^2\big). \tag{10}
$$
Constants allow weights of norm at most one. To check this, subtract the same deterministic quadratic at the affine mean from both sums. On the ball the pointwise error in the scaled quadratic approximation is $O(R^C\beta^{-1/8})$ including products of the two petal differences, by the cubic Taylor remainder. Outside the ball use the superpolynomial tails with polynomial bounds or Gaussian moments. The quadratic matrices have bounded operator norm by bounded row incidence. Their Gaussian centred quadratic variances are $O(R^3)$, and the added linear variances are bounded by the first term in (10), with zero quadratic-linear covariance. The shifted second moments before centering are at most $C(R^6+\|M\|^2+\|M_{\rm face}\|^2)$. Relative density comparison, then Cauchy–Schwarz for the change of the mean squared, gives (10), absorbing fixed powers of $R$ in the power saving. The same argument works with real and imaginary parts. Bad cells omit at most $CR^3$ per cell of the pure variance.

Let $P_R$ be the direct sum of the cell projections, extended by zero on wall rows. It is a subprojection of $P_\infty$, because the zero extension of a curl of an interior bond variation still has zero divergence at every cube. Per unit site the sum over the three row types of the squared row norms of $P_\infty-P_R$, averaged over offsets, is
$$
 2-q/R^3=3/R-1/R^3. \tag{11}
$$
Indeed the projection difference squares to itself, the multiplier has rank two almost everywhere and each cell contributes rank $q$. In the Wick covariances for site quadratics, replacing $P_R$ by $P_\infty$ thus costs $O(R^{-1/2})$ in the sum over all lags of the absolute differences after averaging. Expand a product difference and apply Cauchy–Schwarz in the lag and offset, using row norms at most one and (11) also for each fixed row shift.

For the Fourier transform of the averaged conditional covariance one can equivalently insert plane wave weights $v e^{ik\cdot x}$, $\|v\|=1$, on the sites of each individual cell contribution, average its conditional variance and divide by $R^3$. This follows by summing the pair kernel over all translations of the observation site in one period, assigning terms by interior cell even when a site receives terms from several cells. Only finitely many offsets contribute to each cell. Equations (7), (10), (11) give the uniform convergence in (9), since the weights are bounded independently of $k$.

Finally the one-site second moments converge to those of $V^0$. For an offset-averaged site we may discard the bounded-width boundary layer and bad cells by (5) and Cauchy–Schwarz. Inside use the Gaussian comparison for each raw first or second moment as in (10), with bounded averaged moments by Section 3. Terms involving any $M$ vanish on average by (7), Hölder and the higher moment bounds there. Entries of the local projection converge on average by (11). This proves the last assertion in (9), including the effect of centering. Small total mass by itself would not control arbitrarily narrow spectral spikes.

## 5. Removing possible spectral concentration

This step is for the traceless sector. All lengths of frequency sets use probability Haar unless specified. For fixed real $v$ let $\lambda_v=v^t\Lambda_K v$. Each use below is for a fixed vector in a finite list.

### A one-direction bound

Take a stationary scalar array $Y$ odd for reflection through the zero-height plane. Suppose the law is reflection invariant with that sign and the negative of its reflected two-point form on heights at least $r$ is positive semidefinite. We mean the kernel **without** the odd sign, so for a transverse trigonometric polynomial filter the covariance $h(n)$ of the filtered process at height lag $n$ satisfies
$$
 [-h(2r+j+k)]_{j,k\ge0}\ge0 .
$$
This follows from ordinary reflection positivity for the underlying variables whenever each filtered insertion is supported on its own side. Transverse coefficients may be complex, with the first variable conjugated. Reflection and stationarity make $h$ even and real. One can take $r=3$ in all our applications. Thus there is no assumption of an odd observable supported exactly on the mirror.

There is a positive measure $\sigma$ on $[-1,1]$, mass at most $h(0)$, such that $-h(2r+j)=\int x^j\,d\sigma$. Indeed give polynomials the indicated Hankel form. For any fixed polynomial $p$ the norms of $X^j p$ are bounded by boundedness of the entries. They are log-convex by Cauchy–Schwarz. Thus multiplication by $X$ is a contraction, also on null vectors, and the spectral theorem applied to the constant gives the claim.

Poisson smooth the height spectrum with parameter $0<\rho<1$. In addition to terms of degree less than $m=2r$ with coefficients bounded by $2h(0)$ it has the term
$$
 -2\rho^m\int \operatorname{Re}\frac{e^{imt}}{1-\rho x e^{it}}\,d\sigma(x).
$$
On every $|t|\le t_0<\pi$ the smoothed nonnegative density is at most $C h(0)$, and its derivative with respect to $|t|$ is at least $-C h(0)$. To see both bounds, put $y=\rho x$. For $y\le1/2$ the denominator is bounded away from zero there. For $y>1/2$ use
$$
 \operatorname{Re}\frac{e^{imt}}{1-y e^{it}}
 =y^{-m}\left[\frac12+
 \frac{1-y^2}{2(1-2y\cos t+y^2)}-\sum_{j=0}^{m-1}y^j\cos(jt)\right].
$$
The Poisson term is nonnegative and decreasing in $|t|$. This proves the two assertions, including the uniformity as $\rho\uparrow1$.

Write the spectrum of $Y$ as $f_K\,dk+\lambda$, with both parts positive, and $f_K$ within $\epsilon_K\to0$ uniformly of a fixed continuous $f$. Let $\lambda_\perp$ be the marginal dropping $t$. For a Borel set $E$ of transverse frequencies and any interval $I$ in a fixed strictly interior height-frequency band one obtains
$$
 \lambda(I\times E)\le C |I|\left[
    \delta^{-1}\lambda_\perp(E)+
    (\delta+\omega_f(2\delta)+\epsilon_K)|E|\right], \tag{12}
$$
for any sufficiently small fixed $\delta>0$, with $C$ independent of $\delta,K$. Here $\omega_f$ is a uniform modulus. In fact compare the density at $t$ to its average at distances $\delta$ to $2\delta$ farther from zero on the same side, paying $O(\delta h(0))$. First do this for the Poisson smoothings with transverse weight $|p|^2$. Integrate over $I$ splitting at zero and pass to the weak limit. The local uniform upper bound precludes endpoint atoms, and the averaged interval kernels are continuous. Subtract the known density, whose variation costs the last two errors, and use $h(0)\le C\int |p|^2+\int |p|^2\,d\lambda_\perp$. Approximation of square roots by trigonometric polynomials and regularity give (12) for Borel transverse sets. Equivalently this is measure domination on an interior strip by $C\,dt$ times the transverse measure in brackets, since rectangles generate. Thus sections of a Borel set may vary with the transverse variable.

### Applying the bound on tilted lattices

For the coordinate mirror the array is just $v^tV$. For a diagonal in axes $i,j$, write
$$
 n=x_i+x_j,\quad m=x_i-x_j,\quad z=x_l.
$$
Use the array at corresponding sites when $n,m$ have the same parity and zero elsewhere, then mix equally with its shift by one in $m$. This gives stationarity, since every parity-preserving translation was already a symmetry. For oddness and positivity in $n$ the shift is transverse. For $m$ use the equivalent mixture with shift in $n$, equivalent by the same parity symmetry. Reflections in either zero plane on the original sites really do preserve the transverse coordinates. The height range of the local terms about their site is at most two.

In frequency coordinates $(t,u,w)$ the map to the original ones is
$$
 T(t,u,w)=(k_i,k_j,k_l)=(t+u,t-u,w)\pmod{2\pi}.
$$
The new spectral measure is one half the equal lift of the original to the two preimages of $T$. Indeed the covariance is zero at unequal parity lags and half the old covariance at the other lags, which are exactly the Fourier coefficients of this lift. Thus a density $f_K$ becomes $\tfrac12 f_K\circ T$, and the positive remainder lifts in the same way. This argument applies to a single odd diagonal as well as to two. Use (9) for the continuous comparison in (12).

### Three directions

Write $D_{ij}=V_i-V_j$ and $Q_{ij}=V_{ij}=Q_{ji}$, and use the same subscripts on $\lambda$ for the corresponding coefficient vectors. Fix distinct $i,j,l$. For either $U=D_{ij}$ or $Q_{ij}$ we first show
$$
 \lambda_U\{k_l\in E\}\le o(1)|E|\qquad(E\subset[-\pi/8,\pi/8]). \tag{13}
$$
Indeed $D_{ij}=D_{il}-D_{jl}$ and each summand is odd at a diagonal involving $l$. Also
$$
 Q_{ij}=\tfrac12[(Q_{ij}+Q_{lj})+(Q_{ij}-Q_{lj})].
$$
The two summands are odd respectively at $x_i+x_l=0$ and $x_i-x_l=0$. Positivity of the matrix remainder bounds the target by a constant times the sum of these scalar remainders.

For any one of these odd summands use the pertinent tilted lift. Above $k_l\in E$ and **any** value of the paired $k_i$ or $k_j$ in $[-\pi,\pi)$, one preimage has both tilted frequencies of absolute value at most $9\pi/16$. This part of the lift holds at least one quarter of the original mass there. For fixed transverse variables, the height-frequency section with $k_l\in E$ has length at most $|E|$ since the coefficient of height frequency is $\pm1$. Apply (12) inside $|t|\le 3\pi/4$ (or the corresponding $u$ strip). The entire residual mass tends to zero by (9). First fix $\delta$, let $K$ increase, then let $\delta$ decrease. This proves (13) uniformly over $E$.

For $Q_{ij}$ take the two active frequencies to be $k_i,k_j$. For $D_{ij}$ take $t,u$ in its lift. In both cases (12) applies separately to each active frequency with all transverse variables allowed, and (13) controls the last one. Apply (12) in the second active frequency with the first unrestricted and $w\in E$. The marginal on the right is bounded by (13). Taking limits in the same order gives $o(1)|I_2||E|$. Now use this bound for the marginal in (12) in the first active frequency to get
$$
 \lambda(I_1\times I_2\times E)\le o(1)|I_1||I_2||E|
$$
for both active intervals in $[-\pi/4,\pi/4]$ and $E$ as in (13). In each step the $o(1)$ is uniform over the sets, by taking the supremum of the normalized estimate before the two limits. Descending from the tilted chart near zero only costs a fixed Jacobian and multiplicity. The $D$ and $Q$ vectors span the traceless labels. Positive matrix domination (or Cauchy–Schwarz for the entries) now gives
$$
 0\le \Lambda_K|_{\rm traceless}\le o(1) I\,dk
 \quad\text{on }[-\pi/8,\pi/8]^3 . \tag{14}
$$
At the origin use the preimage $t=(k_i+k_j)/2$, $u=(k_i-k_j)/2$, with both frequencies in the active intervals. This last step uses different odd combinations to control the third frequency. Two odd directions for one field alone would allow a singular spectator marginal.

## 6. Law of the fluctuations

For a smooth compact test replace (1) by $a^{3/2}\sum_x H(ax)\cdot V(x)$ with the six independent label entries paired once. This costs $O_H(a^{1/2})$ in $L^2$: each coefficient is averaged at the endpoints of its bond or corners of its face, changing by $O(a^2)$, and (5) controls the $O(a^{-3})$ terms. For traceless tests the site weights are exactly traceless. Parseval and (14) show that the contribution of $\Lambda_K$ to the site-sum variance tends to zero. Outside the indicated fixed band the Fourier transform of the weights tends uniformly to zero by repeated finite differences, while the total measure is bounded. The variance of the sum thus tends by (9) to
$$
 \int_{\mathbb R^3} H(x)^t F(0)H(x)\,dx, \tag{15}
$$
where $H$ here denotes the column of six labels. Indeed the Fourier mass concentrates at zero and its integrated matrix converges by Riemann sums.

For a **fixed** grid offset subtract the conditional mean given $\mathcal H$. The conditional variance of this difference converges in $L^1$ to (15), even for arbitrary six-component weights sampled from a fixed smooth test. To see it, replace the weights in each cell contribution by the value in that cell, keeping the overall $a^{3/2}$ factor. The error has mean conditional variance $O((aR)^2)$ by (7), (10), the averaged bad-cell bound and conditional independence. Here the cell size includes a bounded extra layer of sites. For frozen weights the total affine and comparison errors in $L^1$ are $o(1)$ by (7), (10). The purely quadratic contribution per cell divided by $R^3$ is the zero-frequency direct-sum density in Section 4, converging to $F(0)$ by (11). Dropping bad cells costs $o(1)$ in mean. Riemann summation proves the assertion. In particular, subtracting this expected conditional variance from the full variance for traceless tests shows that the conditional mean of the centred site sum tends to zero in $L^2$.

Each fixed real linear combination of the conditionally centred sums is a sum of independent variables given $\mathcal H$. The expected sum of their conditional absolute third moments is $O(a^{3/2}R^6)$, by (5), conditional Jensen and the triangle bound for $O(R^3)$ terms per cell in $O((aR)^{-3})$ cells. This tends to zero. Taylor expansion of the characteristic functions gives the Gaussian limit, since the conditional variance converges in probability and the largest conditional variance vanishes in probability. Bounded characteristic functions pass to expectations. This proves joint convergence for the traceless tests. For the scalar extension the variance of the original scalar is supplied by [#9759, Theorem 2](https://github.com/DTitovAI/physics-commons-research/blob/059518aeb6564b4e4454f4eb9960b6b4bf549e21/pc-141-ym-d4-wall-energy/proof.md) at $r=1$, for almost every fixed label. Its value agrees with (15) as checked next, so the conditional mean also vanishes for this component. Apply the same argument to all linear combinations.

## 7. Computing the contact tensor

By cubic symmetry at zero frequency the diagonal block has one common diagonal $d$ and one common off-diagonal $o$. All covariances with a shear and a distinct label vanish by a coordinate sign change, and the three shear variances coincide. The outer site averages have unit multiplier at total frequency zero. Wick contraction of half squares gives $\frac32\int |P_{ij}|^2$ by Parseval, exactly (2). Projection gives $d+2o=1$, and $d\ge \frac32(2/3)^2=2/3$, so $\alpha=(3d-1)/2\ge1/2$. In particular the all-ones label has variance density three and is orthogonal to traceless labels.

For the bond in direction $l$, in centre phases the normal $i$ row is averaged with multiplier $c_j$ and the normal $j$ row with multiplier $c_i$. Their dot product has no factor $1/2$ in colour coordinates, because $\tfrac12\operatorname{tr}(\sigma_a\sigma_b)=\delta_{ab}$ for Pauli matrices. Wick contraction gives
$$
 3\int c_i^2 c_j^2(P_{ii}P_{jj}+|P_{ij}|^2)\,dk
 =3\int c_i^2 c_j^2(s_l+2s_i s_j)\,dk .
$$
The last parenthesis lies between zero and one, since $2s_i s_j\le s_i+s_j$. It is positive almost everywhere and $\int c_i^2c_j^2=1/4$. This proves (2)–(4), with the factor two in (4) coming from the two off-diagonal entries in the Frobenius pairing. The result is a statement about coincident fluctuations of the actual lattice insertions. It leaves the continuum Ward identity, the separated spectrum, YM-D5 and PC-141 open.

## 8. A reproducible enclosure for (4)

A tighter, computer-assisted bound is
$$
 1.6829 < z_{\rm contact} < 1.6954 . \tag{16}
$$
The analytic strict inequality $z_{\rm contact}>1$ above is independent of this calculation.

Write $X(t)=\sin^2(\pi t/2)$ for $t$ uniform on $[0,1]$. Write $x,y,v$ for independent copies, $A=x+y$ and $r(A)=\sqrt{A/(1+A)}$. For $A>0$, integration by the tangent substitution gives $\mathbb E_v(A+v)^{-1}=1/\sqrt{A(A+1)}$. Differentiation gives
$$
 V(A)=\mathbb E_v(A+v)^{-2}=\frac{r(A)(2A+1)}{2 A^2(1+A)} .
$$
Thus for $j=xyV(A)$, $g=(1-x)(1-y)(1-r(A)+2j)$ we have
$$
 \alpha=1-\tfrac92\mathbb E j,\qquad \gamma=3\mathbb E g .
$$
Divide each of the first two uniform coordinates into 1024 equal intervals. For each rectangle use lower and upper endpoints for $x,y$, and monotonicity of $V$ (decreasing) and $r$ (increasing). Bound $j$ below by the lower product times $V$ of the upper sum and above by the upper product times $V$ of the lower sum, capped at $1/4$ by $xy/(A+v)^2\le1/4$. For a zero lower sum use $1/4$ directly as the upper bound. All factors in $g$ are nonnegative. Average the lower and upper bounds separately with the exact rectangle areas.

In [check.py](check.py), the final calculation uses integer units $1/H$ for $H=2^{50}$. The knots follow from $X(t/2)=(1-\sqrt{1-X(t)})/2$ and $X(1-t)=1-X(t)$. Integer square roots round down, increasing by one unit gives an upper bound. For $A=S/H$ the floor of $H r(A)$ is the integer square root of $\lfloor H^2 S/(H+S)\rfloor$. Final comparisons are rational after squaring (16). The intermediate floating point grids in [checks.txt](checks.txt) are illustrations only.
