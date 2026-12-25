# Canonical Riesz jellium in a sharp container

Denis Titov · Independent researcher · [PC-4057](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4057)

## 1. Statement

Let $D_L=L\omega$, with $\omega$ a smooth bounded **domain** (open and connected) of volume one. Let $N=\rho |D_L|$ be an integer. The background is exactly $\rho 1_{D_L}$ up to the boundary. There is no smoothing of this background in the model. Write $q=\sum_i\delta_{x_i}-\rho 1_{D_L}dx$. Take one half the pair integral of $q$ with the individual point diagonals omitted. The kernel is $r^{-s}$ for $s>0$, $-\log r$ at zero and $-r^{-s}$ for $s<0$.

**Theorem.** For $-2<s<\max(0,d-2)$ the ground energy and the canonical free energy at every fixed $0<\beta<\infty$, each divided by volume, converge to finite constants independent of $\omega$. Formulas (3) and (4) below specify them. The argument includes the familiar $d=1,s=-1$ endpoint between our two constructions. For $d+s>0$ it also works for disconnected smooth open sets. Section 8 explains why a version allowing arbitrary disconnected sets throughout the range would be false.

The question is the confined, neutral one. It differs from minimizing over points allowed outside the container and from prescribing the exact one-point density of a random configuration. See [Lewin, Lieb and Seiringer, around (27)–(30)](https://arxiv.org/abs/1905.09138) and [Lewin, Theorems 23 and 24](https://arxiv.org/abs/2202.09240). The new step proposed here is a recovery construction for stationary laws including the cost in relative entropy of returning to exactly $N$ points. There is also an application to lattice values in Section 8.

We use unit density, $V=L^d=N$. Minima may equivalently be infima over the open container or minima on its closure. In the singular cases finite-energy competitors have no collisions. The background convolution is continuous by local integrability, so one can approximate boundary points from inside. In the continuous cases repeated points can also be approximated by distinct ones.

## 2. A split with the self terms included explicitly

Write $G_t(x)=e^{-|x|^2/t^2}$, $A_t(q)=\iint G_t(x-y)dq(x)dq(y)$, and set
$$
c_s=2/|\Gamma(s/2)|\quad(s\ne0),\qquad c_0=1.
$$
For $s<0$ put $J=(0,\infty)$, $K=0$, $b_s=0$. For $s\ge0$ put $J=[1,\infty)$,
$$
K(x)=c_s\int_0^1 G_t(x)t^{-1-s}\,dt,\qquad
b_s=\begin{cases}
-c_s/s & s>0,\\
\int_0^1 e^{-1/t^2}dt/t+\int_1^\infty(e^{-1/t^2}-1)dt/t &s=0 .
\end{cases}
$$
In particular $K\ge0$ and $\kappa=\int K<\infty$. For the signed discrepancy write
$$
\mathcal L(q)=c_s\int_J A_t(q)t^{-1-s}dt
=\int m(k)|\widehat q(k)|^2\,\frac{dk}{(2\pi)^d},
\quad m(k)=c_s\pi^{d/2}\int_J t^{d-s-1}e^{-t^2|k|^2/4}dt ,
$$
where the transform uses $e^{-ik\cdot x}$. Each Gaussian is positive definite. For $\mu=\sum_i\delta_{x_i}$, $\lambda=1_{D_L}dx$, the exact finite identity is
$$
2H=\mathcal L(\mu-\lambda)+\sum_{i\ne j}K(x_i-x_j)
-2\mu(K*\lambda)+\lambda(K*\lambda)+b_s N . \tag{1}
$$
Here $\mu(f)=\int f\,d\mu$. For positive powers integrate $G_t$ and drop the diagonal. For negative powers integrate $G_t-1$, using neutrality and the zero value of the integrated diagonal. Indeed the integral of $(1-G_t(x))t^{-1-s}$ equals $|\Gamma(s/2)||x|^{-s}/2$ for $-2<s<0$. For the logarithm integrate $(G_t(x)-G_t(e_1))/t$ against $dt$. The total off-diagonal signed mass is $-N$, which accounts for both terms in $b_0$. These identities follow first with truncated scales and then by integrability or monotone convergence. In particular $2H\ge \mathcal L+\sum_{i\ne j}K-(2\kappa+|b_s|)N$.

With $\alpha=d-s$, $m(k)\asymp |k|^{-\alpha}$ near zero. At infinity it decays exponentially for $s\ge0$ and equals a constant times $|k|^{-\alpha}$ for $s<0$. The strict inequality $\alpha<d+2$ will be used for cancellation of one mass.

## 3. The stationary problem

Let $P$ run over stationary random locally finite counting measures $\mu$ of intensity one on $\mathbb R^d$ with finite local second moments. Use multiplicities when counting ordered pairs of distinct indices. Write $X=\mu-dx$, let $Q$ be the unit cube, and write $S$ for the covariance spectral measure with convention
$$
\mathbb E|X(f)|^2=\int |\widehat f(k)|^2\,S(dk).
$$
For clarity, this identity is the Bochner–Schwartz theorem applied to the translation invariant covariance. The reduced covariance distribution is obtained by writing $\mathbb E[X(dx)X(dy)]$ in $(x,y-x)$ coordinates as Lebesgue measure in $x$ times the reduced signed measure. Local second moments bound its total variation on each translated unit cube uniformly by Cauchy–Schwarz. The distribution is tempered and positive definite by the squared-linear-statistic identity. Moreover $S$ has uniformly bounded masses on unit cubes by testing with modulations of one Schwartz function whose transform exceeds one in modulus on a unit cube.

Define
$$
A(P)=\int m(k)S(dk),\quad
B(P)=\mathbb E\sum_{x_i\in Q}\sum_{j\ne i} K(x_i-x_j),\qquad
e(P)=\tfrac12[A(P)+B(P)-\kappa+b_s]. \tag{2}
$$
If $g_t$ is the positive Gaussian with $\widehat g_t=\sqrt{\widehat G_t}$, then $A(P)$ is also the integral of $\mathbb E|(g_t*X)(0)|^2$ against $c_s t^{-1-s}dt$ on $J$. These formulas include possible nonergodic laws. Finite $A$ excludes an atom of $S$ at zero.

Denote the intensity-one Poisson law in a set $D$ by $\Pi_D$, relative entropy by $D_{\rm KL}$ and $H_D(P)=D_{\rm KL}(P_D\Vert\Pi_D)$. Let $h(P)=\sup_{r>0} H_{Q_r}(P)/r^d$ for cubes of side $r$. This is the limit along expanding cubes by tiling with fixed cubes and entropy superadditivity. For $h<\infty$, $\limsup H_{D_L}(P)/V\le h$: enclose $D_L$ in a cube of side $CL$, subtract the entropies of all disjoint fixed grid cubes contained in the complement and send $L$ and then the grid size to infinity. Smoothness makes the lost volume $o(V)$ at each fixed grid size.

We claim the two unit-density limits are respectively
$$
 e_*=\inf_P e(P),\qquad f_*(\beta)=\inf_P \{e(P)+\beta^{-1}(h(P)-1)\}. \tag{3}
$$
Indeed the finite free energy $-\beta^{-1}\log[(N!)^{-1}\int_{D_L^N}e^{-\beta H}\,dx_1\cdots dx_N]$ is the infimum of $\mathbb E H+\beta^{-1}(D_{\rm KL}(\mathcal Q\Vert\Pi_{D_L})-V)$ over laws $\mathcal Q$ supported on exactly $N$ points. This is the Gibbs variational formula including the Poisson factor $e^{-V}$.

Both infima are finite. For a test law translate the grid of unit cubes by a uniform phase and put an independent uniform particle in every cube. Conditional on the grid, the intensity is exactly one, ordered pair density at most one, and the entropy on a cube of side $r$ is at most the number of intersected cells by restriction (cost one per cell). The variance of $X(f)$ is bounded by $\min(\|f\|_2^2,C_d\|\nabla f\|_2^2)$ by summing cell variances and using the cube Poincaré inequality. For the even Gaussian $g_t$ we have $g_t*g_t=G_t$. Evaluation at zero and integration by parts give
$$
\|g_t\|_2^2=G_t(0)=1,\qquad
\|\nabla g_t\|_2^2=-\Delta G_t(0)=2d/t^2 .
$$
Thus $\mathbb E|X(g_t)|^2\le C'_d\min(1,t^{-2})$. On $[1,\infty)$ the contribution to $A$ is bounded by a constant times $\int_1^\infty t^{-3-s}\,dt=1/(s+2)$ for $s>-2$. The interval $(0,1)$ occurs in $J$ only for $s<0$, when $\int_0^1 t^{-1-s}\,dt=-1/s$. Hence $A$ is finite. The opposite bounds follow from positivity in (2).

For general density change variables to $y=\rho^{1/d}x$. The limits per original volume are
$$
 e_\rho=\rho^{1+s/d}e_*-\mathbf1_{s=0}\frac{\rho\log\rho}{2d},
\qquad
 f_\rho(\beta)=\rho^{1+s/d}f_*(\beta\rho^{s/d})
 +\frac{\rho\log\rho}{\beta}-\mathbf1_{s=0}\frac{\rho\log\rho}{2d} . \tag{4}
$$
The last term uses the off-diagonal mass $-N$, and the entropy correction uses the Jacobian $\rho^{-N}$.

## 4. The lower bound

Consider a subsequence with bounded expected energy per volume. For free energy take approximate minimizers with bounded objective per volume, which have this property by nonnegative relative entropy. Subsequences diverging to $+\infty$ need no estimate. Let $P_L$ be the law seen from an independent uniform point of $D_L$, extending the particle measure by zero. Its mean measure is at most Lebesgue measure, since the total count is $V$.

By (1), $\mathbb E\mathcal L(q)=O(V)$. For each fixed radius $r$,
$$
\mathbb E\int_{\mathbb R^d}\mu(B_r(x))^2 dx\le C_r V. \tag{5}
$$
In fact $g_t$ is bounded below on the ball for $1\le t\le 2$, while $\int |g_t*\mu|^2\le 2 A_t(q)+2\|g_t\|_1^2V$. Integrate on this scale interval. Consequently the expected number of particles within fixed distance of the boundary is $o(V)$: integrate unit-ball counts over the thickened boundary, then apply (5) and Cauchy–Schwarz. This also applies to measures supported on the closure.

The local laws are tight for vague convergence and after extraction have a stationary limit $P$ by the vanishing relative symmetric difference under a fixed translation of $D_L$. The local second moment bounds pass and give uniform integrability of first moments. There is no lost intensity, since a fixed test translated around each particle away from the boundary contributes its entire integral to the spatial average. In particular fixed cube boundaries are null almost surely.

For fixed $t$, the field $g_t*q$ at the observer converges in law to $(g_t*X)(0)$ by testing compactly supported truncations, then controlling Gaussian tails by the mean measure bound. Its squared norm averaged only over observers inside the container is at most $A_t(q)/V$. Lower semicontinuity and Fatou give the lower bound $A(P)$ for the long part. For the short pair term, count only first points in a translated unit cube about the observer. Each ordered pair has weight at most $1/V$ after averaging. Compact spatial cutoffs and bounded continuous truncations of $K$ give the lower bound $B(P)$ by monotone approximation. For these tests the factorial measure is the product measure minus the individual diagonal, continuous on compact continuous tests even at multiplicities. Finally $\mu(K*\lambda)\le V\kappa$ and $\lambda(K*\lambda)/V\to\kappa$ by integrability and fixed translations. This proves the lower energy inequality.

For entropy, integrate the relative entropy of the laws restricted to cubes $u+Q_r$ over $u\in D_L$ with $u+Q_r\subset D_L$. Divided by $r^d$, the integral is bounded by the whole relative entropy by averaging disjoint grid packings over their offset. Convexity controls the entropy of the mixture over these observers. Their fraction tends to one and the mixture tends to $P_{Q_r}$. Lower semicontinuity and then the supremum in $r$ give the required lower bound $h(P)$.

## 5. Recovering the continuous charge with exact neutrality

Fix a law with finite $e(P)$ and, when needed, finite $h(P)$. First fix a small $\varepsilon>0$. Choose smooth compactly supported functions $a,b$ in $\omega$ with $0\le a\le1$, $a=1$ on a closed interior core $C$ and $a=0$ on a nonempty open outer collar containing the support of $b\ge0$, $\int b=1$. The region outside the core has volume at most $C_\omega\varepsilon$ and lies within distance $C_\omega\varepsilon$ of the boundary. Use a smooth parallel core so its boundary is null. In one dimension use $\omega=(0,1)$, core $[2\varepsilon,1-2\varepsilon]$, $a$ monotone on either side and zero within $\varepsilon$ of the endpoints.

Write $a_L=a(\cdot/L)$, $b_L=L^{-d}b(\cdot/L)$,
$$
 C_L'=X(a_L),\qquad q_L=a_LX-C_L'b_L\,dx .
$$
The following two estimates are at fixed mask:
$$
 \mathbb E |C_L'|^2=o(L^{d+s}),\qquad
 \lim_{L\to\infty}\frac1V\mathbb E\mathcal L(q_L)=\|a\|_2^2 A(P). \tag{6}
$$
For the first, integrate $L^{d-s}|\widehat a(Lk)|^2$ against $S$. Near zero this is bounded by $C|k|^{-\alpha}$, at infinity by arbitrary inverse powers, and it vanishes pointwise off zero. For the second, by the spectral identity and Tonelli the weight integrated against $S(dk)$ is
$$
 W_L(k)=L^d\int m(\xi)
 \left|\widehat a(L(\xi-k))-\widehat a(-Lk)\widehat b(L\xi)\right|^2\frac{d\xi}{(2\pi)^d}.
$$
The spectral identity here uses symmetry of $S$ for real $X$. On $|\xi|\ge |k|/2$ the integral is bounded by $C m(k/2)$ by Plancherel and radial monotonicity. For fixed $k\ne0$ it tends to $m(k)\|a\|_2^2$ there by setting $z=L(\xi-k)$ in the first term and bounding the other term separately in squared norm. On $|\xi|< |k|/2$ the difference vanishes at zero and is bounded by
$$
 C_M (1+L|k|)^{-M} L|\xi|
$$
by the derivative bound along the segment. Since $m(\xi)\le C|\xi|^{-\alpha}$, this part is bounded by $C_M |k|^{-\alpha}(L|k|)^{d+2}(1+L|k|)^{-2M}$, tending to zero and admitting an integrable majorant for large $M$. For $m(k/2)$ use finite $A$ near the origin and the uniform unit-cube mass bound on $S$ at infinity. This proves (6). Cutting without the subtraction in $W_L$ would generally fail for $s\le0$.

Condition the input law on the event $G_L=\{|C_L'|\|b_L\|_\infty\le 1/4\}$, of probability $p_L\to1$. Nonnegative expectation bounds then cost a factor at most $1/p_L$. All input data used are in $D_L$, and
$$
 \nu=\lambda+q_L=a_L\mu+u\,dx,\qquad
 u=1_{D_L}-a_L-C_L'b_L
$$
is positive of total mass exactly $V$. Here $0\le u\le 2$ and it vanishes on the core $LC$. In the outer collar $u\ge3/4$. In this section positivity means nonnegativity as a measure. The entropy cost of this conditioning satisfies
$$
 D_{\rm KL}(P_{D_L}(\cdot\mid G_L)\Vert\Pi_{D_L})
 \le (H_{D_L}(P)+\log 2)/p_L \tag{7}
$$
by decomposing the entropy into the two restrictions. The conversion to unit particles below is made conditionally on this input. One may order the labels by cells and lexicographic position, break ties by multiplicity and use left-continuous quantiles. These choices give measurable kernels. Bounds denoted by $O(\varepsilon V)$ below have constants independent of sufficiently small $\varepsilon$, and limits in $L$ precede shrinking the collar.

## 6. Dyadic rounding for $d+s>0$

Regard every atom of $a_L\mu$ as an individual label with inclusion weight in $[0,1]$. Partition $u\,dx$ into its restrictions to unit grid cells, splitting any mass above one into pieces of mass at most one. A positive piece of mass $p_i$ is another label with initial inclusion weight $p_i$ and probability distribution $\sigma_i$ equal to the normalized piece. For a point label take $\sigma_i$ to be its delta mass. Thus $\nu=\sum_i p_i\sigma_i$. Zero labels may be dropped.

Group unit cells in a nested dyadic tree inside one bounding cube of side $O(L)$, rounded up to a power of two. Process each cell and then its parents from fine to coarse. While two fractional weights in a box remain, replace them by a random endpoint of their segment of constant sum in the unit square, with probabilities preserving both conditional means. At most one fractional label survives in the box. The last one must also be integral at the root. Draw one independent position from $\sigma_i$ for each retained label. The resulting measure $Y$ has $V$ points and conditional mean $\nu$ given the input. The two-coordinate mean-preserving step is related to [PC-5578, submission 2298](https://github.com/OpenRSI-Foundation/physics-commons/issues/2298). Here localization, the cost estimate and the way entropy is controlled differ.

For any subset of distinct labels the product of its current weights is a supermartingale, because inclusion of both modified weights subtracts the conditional variance of the increment and all other cases preserve the product in expectation. Thus joint inclusion probabilities are bounded by the products of the starting weights.

**Long scales.** A swap in a box of side $r\ge1$ changes the conditional mean measure by $\delta(\sigma_i-\sigma_j)$ with $|\delta|\le1$. The squared $\mathcal L$-norm is bounded by
$$
 C\int m(k)\min(1,r^2|k|^2)\,dk\le C w(r),
 \qquad
 w(r)=\begin{cases}1&s>0,\\1+\log r&s=0,\\ r^{-s}&s<0.\end{cases}
$$
This follows by splitting at $1/r$ and 1. Sampling a retained continuous label costs at most $Cw(1)$ by the same estimate. Orthogonality of successive martingale increments in the weighted Fourier norm adds these costs without cross terms, including with $q_L$. At side one the expected number of fractional labels and continuous draws is $O(\varepsilon V)+o(V)$ by the volume of the enlarged collar and the input intensity bound after conditioning. At each larger dyadic side $r$ there are at most $C V/r^d$ swaps, since each child passes up at most one weight. At fixed $r$ only boxes intersecting the collar contribute, giving $O_r(\varepsilon V)+o_r(V)$ swaps for fixed $\varepsilon$. Since $\sum_{j\ge0}2^{-jd} w(2^j)<\infty$, the normalized excess tends to zero as $L\to\infty$ followed by $\varepsilon\downarrow0$.

**Short scales.** By the product inequality and independence of the final positions, the expected short pair sum between old labels is at most $V B(P)/p_L$. Indeed the expectation with the first point in $D_L$ and the other anywhere is $V B(P)$ before conditioning by stationarity. Pairs with at least one new label contribute $O(\varepsilon V)$ by $u\le2$, its collar support, $\kappa<\infty$ and $\mathbb E[\mu\mid G_L]\le dx/p_L$. For the negative background term the unchanged core points suffice. Before conditioning, the expected core sum of $K*\lambda$ divided by $V$ tends to $\kappa |C|$ by the interior distance. The conditioning changes it by $o(1)$ after division, by $\kappa<\infty$, the $O(V^2)$ second moment of the total input count (tile by unit cubes), and $p_L\to1$. Equation (1) now yields the required upper energy bound in the two limits.

**Entropy.** Write $B=D_L\setminus LC$. Use a reference experiment with Poisson input, independent fair retention of each input particle of $B$, unchanged core, and an independent unit Poisson process of fresh locations in $B$. Given the actual conditioned input with $m_B$ particles in $B$, the density of the joint retention pattern and fresh configuration, relative to this reference kernel, is at most
$$
 2^{m_B} e^{|B|} 2^{n_{\rm fresh}} .
$$
Indeed for one specified pattern and $j$ specified fresh labels, the probability of exactly those choices is at most the probability of including the $j$ fresh labels. Multiply by their sampling densities and sum over injections of labels into the $j$ ordered positions. The resulting symmetric density relative to $dy_1\cdots dy_j/j!$ is at most $\prod_i u(y_i)$, since dropping the distinctness condition gives that product. The bound includes $j=0$. This avoids any bound on inverse fragment masses.

The chain rule, (7) and data processing bound output entropy relative to the reference output by the right side of (7) plus $O(\varepsilon V)$. The reference output is Poisson with intensity one on the core and $3/2$ on $B$. Changing back to intensity one costs at most $\log(3/2)\mathbb E Y(B)=O(\varepsilon V)$. Thus the normalized limsup is at most $h(P)$ after sending $\varepsilon$ to zero.

## 7. The exceptional line, $d=1$, $s=-a_0$, $1\le a_0<2$

Here $V=L=N$, $K=0$, $b_s=0$ and $m(k)=c|k|^{-1-a_0}$ for a positive constant $c$. A single unresolved unit crossing a distance of order $L$ need not have negligible cost. Instead we arrange that no such rounding is necessary.

**Input discrepancy.** There is a uniform bound
$$
 \sup_{I\text{ interval}}\mathbb E (\mu(I)-|I|)^2<\infty. \tag{8}
$$
Indeed $|\widehat{1_I}(k)|\le 2/|k|$. Near zero, $|k|^{-2}$ is controlled by $m(k)$, and at infinity use the uniform unit-interval mass bound on $S$. Apply this to mollified indicators and pass by Fatou. Fixed endpoints are almost surely not atoms.

**Phase alignment.** Start with $\nu$ from Section 5. Write $l=2\varepsilon L$, $r=L-l$. Choose two smooth probability densities $b_-,b_+$ in the empty-mask strips on the left and right, by scaling fixed profiles supported at distances between $\varepsilon L/3$ and $2\varepsilon L/3$ from the respective endpoints. Let $m_-=\nu([0,l))$. Choose $z$ from the grid $\{j/L^2:0\le j\le L^2\}$ so $m_--z$ is within $L^{-2}$ of an integer, and choose $|\delta|\le L^{-2}$ so $m_--z+\delta$ is that integer. Replace the target by
$$
 \nu_z=1_{[z,L+z]}\,dx + q_L+\delta(b_--b_+)\,dx.
$$
The part near either endpoint previously had constant density one there, so the left mass is exactly the chosen integer. The core is unchanged with integer mass. The right mass is therefore also integral. The continuous densities remain between zero and two for large $L$, with a lower bound $1/2$ in the outer strips. The additional neutral discrepancy has squared norm at most $C|\delta|^2 L^{a_0}$ by the dipole estimate of Section 6 (or direct scaling). After construction translate everything by $-z$. The output has the required fixed interval and the discrepancy energy is invariant under this translation. We used an input-dependent shift on a **finite grid** to control the entropy cost below.

**Sampling and smoothing.** On each side divide the positive measure into successive quantile pieces of mass one, splitting atoms when necessary. Take the consecutive closed spatial intervals between quantile cuts, allowing zero length and shared endpoints. Their interiors are disjoint and each interior has mass at most one. Keep the original core exactly. To draw a point from each piece independently, use the piece as a probability law, adding independent uniform noise on $[-1/4,1/4]$ only if an atomic part was sampled. Such atoms are far from the outer endpoints. Noise may cross the inner edge of a collar. This is permitted. In particular splitting an atom between pieces creates no singular diagonal at positive temperature.

Let $\sigma$ denote the sum of the atomic parts of the collar pieces and $j$ the noise density. This smoothing changes the conditional mean by $j*\sigma-\sigma$. Since
$$
 m(k)|\widehat j(k)-1|^2\le C/(1+k^2),
$$
its squared norm is at most $C\iint e^{-|x-y|}\,d\sigma(x)d\sigma(y)$ by Fourier inversion. Summing over unit intervals, using $2uv\le u^2+v^2$, bounds it by a constant times the sum of squared input counts in the two deterministic strips of length $2\varepsilon L+2$. Its conditional-on-$G_L$ expectation is $O(\varepsilon L+1)$. By the triangle inequality in mean-square Hilbert norm, these two changes of the mean alter the normalized square root of the energy by at most $O(\sqrt{\varepsilon})+o(1)$.

**Sampling variance.** A piece of spatial length $h$ contributes at most $C(1+h^{a_0})$ to independent variance in the Fourier norm, from the bound $\min(4,(h+1)^2k^2)$. The expected number of pieces is $O(\varepsilon L+1)$ from the intensity and the bound on the filler. We verify the same estimate for the sum of $h^{a_0}$. For $t\ge32$ consider a piece of length at least $t$. In its interior the integral of $1-a_L$ is at most two, since the continuous density dominates $(1-a_L)/2$ and the interior mass is at most one. On the half towards the core we have $a_L\ge1/2$ by monotonicity. Thus a deterministic grid interval of length $t/8$ is contained strictly in that half and has input count at most two. These witness intervals are different for different pieces. There are at most $C(\varepsilon L/t+1)$ possible grid intervals at that scale, even allowing for the random shift. By (8) the probability for each is at most $C/t^2$ before conditioning, hence at most $C/(p_L t^2)$ afterward. Summing $C t^{a_0}(\varepsilon L/t+1)t^{-2}$ over dyadic $t\ge32$ proves the bound. Here the constants in the grid estimate do not involve derivatives of the mask, and the possible grid intervals are counted in the union of two deterministic strips, allowing one unit of shift. The argument includes pieces next to a core edge, where the continuous filler can vanish. The mean and variance estimates with (6) give the energy upper bound.

**Entropy.** Retain the conditioned input on $[0,L]$ as an auxiliary variable. Use as reference the original Poisson input and an independent uniform grid choice for $z$. The first two costs are bounded by (7) and $\log(L^2+1)$. Before translating, the conditional law of the new points in the collars is a superposition of independent single draws with densities $f_i$, supported in the two collars enlarged by $1/4$ towards the core, denoted together by $B_z$. Relative to Poisson with intensity $f=\sum_i f_i$ it costs at most the number of draws by data processing: compare each draw with a Poisson process of intensity $f_i$, conditioned to have exactly one point, an event of probability $e^{-1}$. Changing the reference to unit Poisson on $B_z$ adds
$$
 \int_{B_z} (f\log f-f+1)\,dx \le |B_z|+\int_{B_z} f^2\,dx.
$$
The expectation of this is $O(\varepsilon L+1)$ since $f$ is bounded by two plus twice the input count within $1/4$, using local second moments. The reference experiment keeps the input core and adds independent unit Poisson on $B_z$. For fixed $z$ the translated reference output is Poisson of intensity one except for overlaps of total length at most $1/2$ where it is two. Keeping $z$ in the reference comparison, the change back to unit intensity costs at most $\log 2$ times the expected number there, $O(1)$ by the fixed-width input bounds near $l,r$ and the filler bound. Discard the grid mark by data processing. Thus the entropy excess per volume vanishes in the two limits.

At zero temperature the minimum is bounded by the mean trial energy. At positive temperature apply the finite variational formula to the output law. For each fixed input $P$ the estimates give limsups at most the corresponding objective in (3), by taking $L$ to infinity before sending the collar fraction to zero. This completes the upper bounds by taking the infima over $P$. No ergodicity, separation bound, decay of pair correlations or DLR hypothesis on the input was used.

## 8. Two consequences and a limitation

**Disconnected sets on the line.** Suppose a smooth bounded open set is allowed to consist of two intervals of length $1/2$ separated by a positive gap. Let $s=-a_0$ with $1<a_0<2$. Fix a smooth compactly supported $\psi$ equal to one on the first closed component and zero on the second. For odd $L=N$, $|q(\psi(\cdot/L))|\ge1/2$. By weighted Fourier Cauchy–Schwarz,
$$
 \tfrac14\le \mathcal L(q)\int |\widehat{\psi(\cdot/L)}(k)|^2/m(k)\,\frac{dk}{2\pi}
 = C_\psi L^{-a_0}\mathcal L(q).
$$
Consequently both energies per volume diverge along odd $N$ (for free energy use the entropy lower bound). Along even $N$ one independent uniform particle per unit interval of each component gives bounded energy per volume by cancellation of mean charges of distinct cells, and entropy at most $N$. This is an obstruction if “domain” is read without connectedness. It does not affect the connected statement of Section 1.

**Ground values in dimensions 1, 8 and 24.** Take the covolume-one lattice $\Lambda$ equal to $\mathbb Z$, $E_8$ or the Leech lattice respectively. Let $M_\Lambda$ be its stationary uniform translate. Under the Gaussian minorants of [Lee and Rose, Hypothesis 2.2 and Theorem 4.1](https://arxiv.org/abs/2612.24325), established there by reference to the sharp lattice certificates, we obtain
$$
 e_* = e(M_\Lambda).
$$
Here is the deduction, to specify exactly the external input. Put $c(t)=1$ for $s>0$, $1-e^{-1/t^2}$ for $s=0$, and $0$ for $s<0$. At each scale $t$ the integrand for $2H/V$ apart from the positive weight is $A_t(q)/V-c(t)$. The Gaussian bound just cited, with their parameter $1/t^2$ and double-counted energy, gives its liminf at least
$$
 \sum_{p\in\Lambda}G_t(p)-\int G_t-c(t).
$$
Indeed the defect divided by $V$ is at most the integral of an integrable nonnegative Gaussian-minus-minorant against the relative translation loss of the container, which tends to zero. For $t<1$ our finite integrand is bounded below by $-2\pi^{d/2}t^d$ by keeping the atom diagonals. For $t\ge1$ use $-c(t)$. Both are integrable with the stated weights. Fatou gives the integrated lower bound. By unfolding a translated lattice the displayed expression is exactly its stationary Gaussian integrand. Its integral is finite by Gaussian decay at short scales and Poisson summation at long scales. The recovery proof gives the matching upper bound in the sharp container. This application uses a fixed-scale bound from the cited work, not a claim of new Gaussian optimality. No classification of all minimizers or positive-temperature crystallization follows.
