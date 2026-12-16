# Three-dimensional Maxwell gaps from finite patches

## 1. Model and distance

Use vacuum speed and permeability one, a real scalar nondispersive dielectric $0<e_-\le\varepsilon\le e_+<\infty$ on $\mathbb R^3$, and
$W=\mathrm{diag}(\varepsilon I_3,I_3)$. Put

$$
 L(E,H)=(i\,\mathrm{curl}\,H,-i\,\mathrm{curl}\,E),\qquad M=W^{-1}L.
$$

Use the entire energy space with norm $\|U\|_W^2=\int U^* WU$ and domain $H(\mathrm{curl})^2$ on the whole space. The unweighted $L$ is self-adjoint by Fourier transformation. Taking the adjoint in the weighted pairing shows the same for $M$ on this domain, since $W$ and $W^{-1}$ are bounded. Nonzero frequencies automatically satisfy the two divergence constraints on spectral subspaces separated from zero, by writing the field as $M$ of another field. Zero belongs to the spectrum (gradients). The positive-frequency spectrum includes every direction, polarization and localized mode.

In the stationary ergodic case a thermodynamic gap means zero integrated density of states on the open interval, defined by the expectation of the trace of the spectral projection compressed to a unit cube. This equals absence of spectrum there almost surely. Indeed a zero mean makes each positive compression zero almost surely, hence by countably many translates the whole projection is zero. The converse is immediate. This argument works even with the extended trace. Merely observing zero ordinary pointwise density could overlook singular spectrum.

At a positive frequency $w$ define $d=\mathrm{dist}(w,\sigma(M))$. A radius-$R$ patch is the restriction of the **coefficient** to $B_R$ in translated coordinates. Use all such translated patches, with their $L^1$ closure, or the $L^1$ support of the patch law for a stationary ergodic ensemble. Call this set $\mathcal P_R$. For a patch $P$ let

$$
 b(P,w)=\inf_{U\ne0}
 \frac{\|LU-wW_P U\|_{W_P^{-1}}}{\|U\|_{W_P}},\qquad
 b_R=\inf_{P\in\mathcal P_R} b(P,w).
$$

The tests are pairs on all of space in the above domain supported in $\overline B_R$. Thus both zero extensions must have square-integrable curls. Smooth interior tests suffice by first shrinking toward the center and then smoothing. The quotient on each fixed test is continuous in $L^1$ for these uniformly bounded coefficients, by truncation of the integrable field and curl squares. Therefore taking the closure leaves the infimum unchanged. In the random case almost surely all translates lie in the support by countably many rational translates and continuity of translation. They are dense in it by applying ergodicity to the event of hitting each positive-probability basic open set somewhere. Such an event is measurable using rational translates. One may work simultaneously with integer radii and rational frequencies, extending in frequency by the 1-Lipschitz property of each infimum. A single realized sample suffices in the deterministic version.

## 2. Certified two-sided distance

For every $R>0$ (almost surely for any fixed $R$ in the random formulation),

$$
 \boxed{\quad \max\{0,b_R^2-C^2/R^2\}\le d^2\le b_R^2,\qquad
 C^2=\frac{2\pi^2}{3e_-}.\quad} \tag{1}
$$

The upper bound uses the spectral theorem. For the lower bound take a radial, real, $L^2$-normalized first Dirichlet eigenfunction $\chi$ of $B_R$, extended by zero. This bounded Lipschitz cutoff is proportional to $\sin(\pi r/R)/r$. For $U$ in the domain, integrate the squared residuals of $\chi(x-z)U$ over $z$. The mass integrates to $\|U\|_W^2$. Terms linear in the cutoff gradient vanish since $\int\chi\nabla\chi=0$. The matrix $\int\nabla\chi\otimes\nabla\chi$ is $\pi^2 I_3/(3R^2)$, so the exact added squared residual is

$$
 \frac{2\pi^2}{3R^2}\int(\varepsilon^{-1}|H|^2+|E|^2)
 \le (C^2/R^2)\|U\|_W^2 .
$$

Each localized residual squared dominates $b_R^2$ times its mass. Take the infimum over $U$ to get (1). Keeping the longitudinal directions in the localization step avoids a nonlocal projection error.

Thus there is a complete gap about $w$ **if and only if** $b_R>C/R$ at some finite radius. Also $0\le b_R-d\le C/R$. The maximum symmetric empty interval at $w$ has fractional width $2d/w$. For a bounded positive gap $(a,b)$ its usual relative width $2(b-a)/(a+b)$ is the maximum of $2d(w)/w$ in that gap, attained at the arithmetic midpoint. Formula (1) at increasing radii gives arbitrary accuracy uniformly on compact positive frequency ranges, with the additional frequency mesh error controlled by Lipschitz continuity. A single finite test gives a lower bound on the empty interval, without proving the positions of both edges. Neither the probabilities of allowed patches nor a statistical sample of common patches replaces the support.

## 3. A finite matrix certificate for the difficult direction

A finite trial basis by itself only bounds $b(P,w)$ **above**. Here is a convergent certificate in the other direction. It handles the infinitely many longitudinal modes and discontinuities without differentiating the dielectric.

Fix $0<r<w$. Place the ball strictly inside a cube of side $S>2R$, using the orthonormal Fourier functions of the cube. Write $k\in(2\pi/S)\mathbb Z^3$ for wave vectors, $L_k$ for the Hermitian symbol of $L$ (replace curl by $ik\times$). Expand fields supported on the ball by zero to the cube. Put $V=LU$. On the transverse pairs $L_k^2=|k|^2 I$, and $L_k$ annihilates longitudinal pairs. Hence for $k\ne0$,

$$
 |\langle U_k,V_k\rangle|\le |k|^{-1}|V_k|^2,\qquad V_k=L_k U_k .
$$

Let $D=\max(1,e_+)$, choose $K>2wD$ and set $\eta=2wD/K<1$. In the following relaxation $U,V$ are **independent** $L^2$ fields supported on the ball. Impose only $V_k=L_kU_k$ for $|k|\le K$. Test nonnegativity of

$$
 (1-\eta)\|V\|_{W^{-1}}^2+(w^2-r^2)\|U\|_W^2
   -2w\,\mathrm{Re}\sum_{|k|\le K} U_k^* V_k .
 \tag{2}
$$

Passing implies $b(P,w)\ge r$. For a true graph pair the omitted cross term costs at most $\eta\|V\|_{W^{-1}}^2$ by Parseval. The negative term in (2) contains no derivatives of numerical basis functions at interfaces.

**Matrix implementation.** Let $F_K$ collect the low Fourier moments from the ball with orthonormal normalization. Define $G_U=F_K W^{-1} F_K^*$ and $G_V=F_K W F_K^*$, with $F_K^*$ synthesizing the polynomial restricted to the ball. Both matrices are strictly positive since a trigonometric polynomial vanishing on a ball vanishes identically. For fixed moments $x,y$, the minimum costs are $x^*G_U^{-1}x$ and $y^*G_V^{-1}y$ by weighted orthogonal projection. In (2) put $y=\mathcal L x$ with $\mathcal L=\mathrm{diag}(L_k)$. The test becomes

$$
 \boxed{\ (1-\eta)\mathcal L^*G_V^{-1}\mathcal L+
 (w^2-r^2)G_U^{-1}-2w\mathcal L\succeq0.\ } \tag{3}
$$

Only the ordinary moments of $\varepsilon$, $\varepsilon^{-1}$ and the ball up to differences of the selected wave vectors are needed. For a binary medium these are obtained from local moments of the phase indicator and the two values. The cube supplies a basis. No periodic extension of the material, torus gap or periodic boundary law is presumed.

**Completeness with strict slack.** For one patch with $b(P,w)>r$, (3) is strictly positive for all sufficiently large $K$. This is uniform on any $L^1$ compact patch family with $b_R>r$. To see it, otherwise take $K\to\infty$, patches converging in $L^1$ (and along a subsequence almost everywhere), and moment minimizers with nonpositive (2), normalized by
$\|V\|_{W^{-1}}^2+(w^2-r^2)\|U\|_W^2=1$.
Uniform ellipticity gives weak $L^2$ subsequences supported on the ball. Each fixed Fourier constraint survives. The limit satisfies $V=LU$ distributionally on the cube, hence on the whole space because of the padding. For any $J>0$ the controlled shell $J<|k|\le K$ has absolute cross sum at most $\|V\|_2^2/J$ **before** the limit. Thus the cross term converges to the full one at the limit. It cannot vanish since $2w$ times its real part is at least $1-o(1)$. The positive terms are lower semicontinuous by multiplying by the convergent bounded square roots of the weights. The nonzero limit therefore has true squared residual at most $r^2$ times its mass, a contradiction.

For a compact patch family, a positive gap is consequently equivalent to some finite $R,K$ and $C/R<r<w$ passing (3) on the entire family. Indeed $b_R\le w$ by compact gradient tests and strict slack is possible by (1). The matrix depends continuously on finitely many moments. In the strict case finitely many moment neighborhoods certify it by compactness, for instance using rigorous enclosures and positive pivots. This is a finite certificate **given certified coverage of the allowed moment sets**. Generating such a cover can itself be hard. Compactness holds, for example, under uniform local perimeter bounds for binary patches by compact embedding of bounded variation in $L^1$. For arbitrary support, (1) remains exact, and (3) works with one $r>C/R$ and potentially different cutoffs for each patch. There is no general conclusion from checking a finite list of randomly sampled fragments.

For upper certificates one can use dense compact smooth test pairs, a dense set of patches and the quotient directly. The combination separates absence of an interval from the appearance of a rare localized state. At exact equality a strict finite certificate need not terminate.
