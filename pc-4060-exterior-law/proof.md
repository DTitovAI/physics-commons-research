# An exterior-only Gibbs law from tagged relocation in positive-power Riesz gases

Denis Titov · Independent researcher · [PC-4060](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4060)

## 1. Result and scope

Let $0<s<d$, $v(x)=|x|^{-s}$ and $0<\beta<\infty$. We address in particular the whole positive part $0<s\le d-1$ of the question. Work at unit intensity. Consider either of the following canonical gases, with volume exactly $N$.

* In $D=L\omega$, a dilate of a fixed bounded smooth unit-volume domain (a cube is also allowed), let the Hamiltonian be the unordered pair energy plus the neutralizing terms
  $-\sum_i b(x_i)+B/2$, where $b(x)=\int_D v(x-y)dy$, $B=\int_D b(x)dx$. Observe from a point chosen uniformly and independently in $D$.
* On a cubic torus of volume $N$ use the pair potential $v_L$ of mean zero with Fourier multiplier $\widehat v(k)=c_{d,s}|k|^{s-d}$ at nonzero frequencies, in the $e^{-ik\cdot x}$ convention. Equivalently use the integral of the periodized Gaussian with its constant mode removed, as in Section 2. Observe the periodically extended configuration from a uniform point.

**Theorem.** Local limits exist along subsequences. Every such limit $P$ satisfies the following Gibbs equations, conditional only on the exterior. Let $h$ be a real even smooth compactly supported function of integral one with all positive-order moments through $d+2$ zero. Signed functions are allowed. For instance combine distinct dilates of an even smooth bump of integral one using Vandermonde interpolation on the dilation scales to reproduce evaluation at scale zero on polynomials through that degree. Write $h_R(x)=R^{-d}h(x/R)$ and
$$
 K_R=v-h_R*v,\qquad R=2^j,\quad j\ge0.
$$
For any fixed bounded Borel set $\Delta$, write $\omega_e$ for the exterior point configuration, extended by zero in $\Delta$. Define
$$
 U(x;\omega_e)=\lim_{j\to\infty} \int K_{2^j}(x-y)\,(d\omega_e(y)-dy),
\qquad
 z(\omega_e)=\left(\lim_{T\to\infty}\frac1{|Q_T|}\int_{Q_T} e^{-\beta U(y;\omega_e)}dy\right)^{-1}, \tag{1}
$$
where $Q_T=[-T,T]^d$. Almost surely the first limit exists for Lebesgue-a.e. $x$ and in local $L^1(dx)$, and the second is positive and finite. Each integral can be taken first over growing bounded sets. In particular (1) prescribes the compensation, with a smooth large-scale subtraction rather than an assertion about convergence under a bare sharp truncation of $v$.

For $n=0,1,\ldots$ the conditional probability of $n$ points at unordered positions has density, relative to $dx_1\cdots dx_n/n!$ on $\Delta^n$,
$$
 \frac{z(\omega_e)^n}{Z_\Delta(\omega_e)}
 \exp\left[-\beta\left(\sum_{i<j}v(x_i-x_j)+\sum_i U(x_i;\omega_e)\right)\right]. \tag{2}
$$
The partition sum includes the unit empty term. In particular every count has positive conditional probability for $|\Delta|>0$. The assertions are for each fixed set and each fixed profile. The field is independent of the profile up to null sets. General intensity $\rho>0$ follows by changing length to $\rho^{1/d}x$ and inverse temperature to $\beta\rho^{s/d}$.

The periodic canonical equations in [Qian and Yu, 4396](https://github.com/OpenRSI-Foundation/physics-commons/issues/4396) fix the inside count. Their [4397](https://github.com/OpenRSI-Foundation/physics-commons/issues/4397) uses random relocation and a forgotten label for an insertion result. We keep a tag, compare **both orders** of relative entropy, and recover the absolute compensated potential and the missing count weights. The method owes the relocation idea to that work and the Campbell perspective to [Dereudre and Vasseur, Sections 1.5 and 2.5](https://arxiv.org/abs/2104.09408), whose grand canonical result concerns a circular gas in the range $d-1<s<d$. Our proof below needs neither of the two Commons submissions as a theorem.

## 2. Finite estimates and deterministic bulk density

Put $G_t(x)=\exp(-|x|^2/t^2)$, $c=2/\Gamma(s/2)$ and $v=c\int_0^\infty G_t\,dt/t^{1+s}$. For the torus, periodize $G_t$ and remove its mean $\pi^{d/2}t^d/N$ at each scale. The resulting integral is well defined off the lattice of singularities by Gaussian decay in the two representations. Denote the full Hamiltonian by $H$. If $\eta=\sum_i\delta_{x_i}-1_Ddx$ (on the whole torus subtract $dx$), the following nonnegative quantities have sum at most $2H+CN$:
$$
 \sum_{i\ne j} K_{\rm sh}(x_i-x_j),\qquad
 c\int_1^\infty \iint G_t(x-y)d\eta(x)d\eta(y)\,\frac{dt}{t^{1+s}},
\quad K_{\rm sh}=c\int_0^1G_t\frac{dt}{t^{1+s}}. \tag{3}
$$
Use positive periodizations in (3) on the torus. For walls this follows by bounding the short background by its $L^1$ kernel norm and the long diagonal by $cN/s$. For the torus the short removed constant costs $O(N)$ in total. The long diagonal per particle is bounded by integrating the Gaussian diagonal minus its mean, uniformly bounded for all $t$ since
$N^{-1}\pi^{d/2} t^d\sum_{k\in (2\pi/L)\mathbb Z^d\setminus\{0\}} e^{-t^2|k|^2/4}\le C_d$.
Also $\int |v_L|/N=O(L^{-s})$ by rescaling the unit torus, whose pair kernel is integrable by the same split.

Relative to independent uniform labeled points the entropy and the expectation of (3) are $O(N)$. Indeed the uniform trial has energy expectation zero on the torus and $-B/(2N)$ for walls. Apply Gibbs variation and the lower bound. The short pair bound gives uniformly bounded second moments of fixed local counts after spatial averaging: integrate the pair intersection volumes in the observer variable and use that $K_{\rm sh}$ has a positive lower bound at bounded separation. For walls the expected count in any fixed-width boundary strip is $o(N)$ by Cauchy–Schwarz applied to integrated unit-ball counts on a slightly enlarged strip. These estimates give tightness, and stationarity and intensity one of any local limit. For walls, for example, each particle away from the boundary contributes the full integral of a fixed compact test to the spatial integral. A fixed change of observer changes the normalized volume of integration by $o(1)$. Simplicity follows by truncating the divergent short pair energy near zero, with local pair expectation bounded by (3).

In fact
$$
 \mathbb E_P[\mu(dx)\mid\mathcal I]=dx \tag{4}
$$
for the translation invariant sigma field $\mathcal I$. Here and below $\mu$ denotes the random counting measure. To see this, write $g_t$ for the Gaussian with transform $\sqrt{\widehat G_t}$. Its integral is $\pi^{d/4}t^{d/2}$. From (3),
$$
 \int_1^\infty \mathbb E_P|g_t*(\mu-dx)(0)|^2\,\frac{dt}{t^{1+s}}<\infty .
$$
Indeed integrate the square over observers and use Gaussian convolution. For walls this uses only part of the all-space integral. Pass at each fixed $t$ by local convergence, tail truncation using the uniformly bounded mean intensity of the observed processes (at most one for walls), lower semicontinuity and Fatou. Conditional expectation of the measure on $\mathcal I$ is translation invariant, hence a random multiple of Lebesgue measure (first use a countable dense translation subgroup on continuous tests). By Jensen, a random density differing from one would give a divergent multiple of $\int_1^\infty t^{d-s-1}dt$. This proves (4).

## 3. The two entropies of one tag

Choose the first label $X$ in the symmetric Gibbs law, with remainder $Y$. Write $M$ for their joint law and $M_0$ for the same marginal on $Y$ with an independent uniform tag. Conditional on $Y$, the density relative to uniform is proportional to $e^{-\beta p_Y(x)}$, with
$$
 p_Y(x)=\sum_{y\in Y}v(x-y)-b(x)
$$
for walls, and just the sum with $v_L$ on the torus. The normalizer cancels in the sum of the two entropies:
$$
 D(M\Vert M_0)+D(M_0\Vert M)
 =\beta(\mathbb E_{M_0}H-\mathbb E_M H)\le C. \tag{5}
$$
The energy difference equals $-2\mathbb E H/N$ on the torus and
$-2\mathbb E H/N-N^{-2}\mathbb E\sum_i b(x_i)$ for walls. Indeed deleting the tag removes $2/N$ of the unordered pairs in expectation, and the new wall pairs add $(N-1)\mathbb E\sum_i b(x_i)/N^2$. The old and new tag background terms supply $\mathbb E\sum_i b(x_i)/N-B/N$. Integrability follows from $s<d$ and the finite Gibbs bounds. Thus (3) suffices.

There are two uses of (5). First let $\overline p_Y$ denote the spatial average. The reverse divergence equals
$\mathbb E\log\overline{\exp[-\beta(p_Y-\overline p_Y)]}$.
For a real mean-zero function $w$, $\overline{|w|}=2\overline{w_+}\le2\log(1+\overline{e^w})$ by Jensen. Consequently the full potential $\Psi=v*\eta$ for walls, or $\Psi=v_L*\eta$ on the torus, satisfies
$$
 \mathbb E\, \overline{|\Psi-\overline\Psi|}\le C . \tag{6}
$$
Adding back the tagged particle changes the left side by $O(L^{-s})$ since the spatial average of the absolute one-particle kernel is bounded by this uniformly in the location. The estimate concerns a potential sampled in space, not its singular value at a particle.

Second, for any fixed cube $A$ of positive volume form the reduced Campbell probability
$$
 C_A(f)=\frac1{|A|}\mathbb E_P\sum_{x\in\mu\cap A}
       f(x,\mu-\delta_x),
$$
where $f$ is any bounded measurable test. Write $U_A$ for uniform probability on $A$. We have
$$
 D(C_A\Vert U_A\otimes P)+D(U_A\otimes P\Vert C_A)\le C. \tag{7}
$$
For both finite laws choose $w$ independently uniform in $A$, view the remainder from $u=X-w$ and output $(w,Y-u)$ in the sense of translated configurations. For the torus lift the remainder periodically. Under $M_0$ the observer, given $w$, is uniform up to a bounded translation, independent of the remainder. Deleting a single tagged point is invisible in a fixed window of an independent uniform observer with error $O_A(1/N)$ for any fixed test window. Thus this output converges to $U_A\otimes P$. Under $M$, exchangeability and the change of variables $u=x_i-w$ give the spatially averaged reduced Campbell law: each particle is summed with factor $1/(N|A|)$. For walls, omitting observers outside $D$ changes this by $o(1)$ by the strip bound. For the torus the other copies of a removed mark leave every fixed compact window. Convergence on bounded continuous local tests follows by local convergence, the count second moments and null boundaries. This determines weak convergence (tightness also follows by truncating the local count bias). Applying data processing and lower semicontinuity yields (7). These comparisons never condition the infinite process on an exact outside configuration before passing to a limit.

Bounds (7) on an exhaustion agree on overlaps after multiplying by the cube volume. It follows that the reduced Campbell measure has a strictly positive finite density $\lambda(x,\xi)$ with respect to $dx\,P(d\xi)$, with both $\lambda$ and $|\log\lambda|$ locally integrable in the product law. The latter uses the reverse divergence for the negative part of the logarithm and $\log^+\lambda\le\lambda$. Use the stationary version $\lambda(x,\xi)=\lambda_0(\theta_x\xi)$ with $\theta_x$ viewing from $x$. Indeed in coordinates $(x,\theta_x\xi)$ both measures are products with Lebesgue measure by translation invariance.

## 4. Conditional ratios from spatial control

For our compactly supported $h$, Taylor expansion gives $K_R(x)=O_R(|x|^{-s-d-3})$ at infinity, since $v$ is smooth off zero and the required moments vanish. The singularity at zero is integrable. In the Taylor estimate, expand $v(x-y)$ through degree $d+2$ for $|x|$ greater than twice the support radius of $h_R$ and use the derivative bound of order $d+3$. Its Fourier transform equals $c_{d,s}|k|^{s-d}(1-\widehat h(Rk))$ away from zero and extends with value zero there. This follows from the Gaussian representation, or by Fourier transformation as tempered distributions. Thus $\int K_R=0$, and the torus periodization is exactly $v_L-h_R*v_L$ by Fourier coefficients. In particular there is no zero-mode correction left in a ratio.

Write $F_R(x;\xi)=K_R*(\xi-dx)(x)$ with background on all space. For the finite walls use the translated finite background and particles, and for the finite torus use the periodic lift. We explain two estimates that transfer (6) to the limit. Let $A$ be a fixed cube, choose $x_0$ in its interior, and restrict wall observers to points at distance greater than $c_h R+2\operatorname{diam}(A)+2|x_0|+2$ from the boundary, with $c_h$ larger than twice the support radius of $h$. At each fixed $R$ the discarded probability tends to zero. Denote these observers by $D_{\rm in}$, using the whole torus for periodic systems. Then
$$
 \mathbb E\int_{D_{\rm in}}\sup_{x\in A}
 |\nabla(h_R*\Psi)(u+x)|\,\frac{du}{N}\le C_A/R. \tag{8}
$$
Indeed subtract $\overline\Psi$ on the support of the test, and apply (6) with
$\int\sup_{x\in A}|\nabla h_R(y+x)|dy\le C_A/R$.
Periodization preserves the same upper bound. The convolution of a **single** particle with the low part has gradient bounded by $C R^{-s-1}$ for walls by scaling and local integrability. The bound holds also on sufficiently large tori by summing
$C L^{-d}\sum_{k\ne0}|k|^{1+s-d}|\widehat h(Rk)|$
on dyadic shells, using $s+1>0$.

For two successive scales the difference $K_{2R}-K_R$ is smooth with integrable rapidly enough decaying tails, also after differentiation. The difference of the smoothed potentials at $R,2R$ therefore passes in law on compact sets to the difference of the corresponding fields under $P$. One can first cut off the spatial integral, then use the expected intensity bound on the translated configurations and the integrable suprema of the tails over $A$. The translated wall background tends locally to Lebesgue measure. Applying (8) at both scales and lower semicontinuity gives
$$
 \mathbb E_P \sup_{x\in A}|\nabla (F_{2R}-F_R)(x;\mu)|\le C_A/R .
$$
The smooth differences are understood after cancellation of the common singularity. The estimate is summable on dyadic scales. As $x_0$ is almost surely not an atom, $F_R(\cdot;\mu)-F_R(x_0;\mu)$ thus converges almost surely in local $L^1$ to a field $W(\cdot,x_0;\mu)$, with uniform convergence of the smooth corrections on each compact set. The initial field is bounded below on compact sets almost surely, using nonnegativity of $v$ near each of finitely many singularities and summability in the tail. These facts hold under the remainder marginal of $C_A$ by (7).

We claim the conditional density of the tag under $C_A$, given its remainder $\xi$, is proportional to $\exp(-\beta W(x,x_0;\xi))$ on $A$. At finite volume retain the observer $u$ and remainder in the construction of (7). Given them the tag coordinate $w$ has density proportional to $\exp(-\beta p_Y(u+w))$ on the allowed part of $A$, by the unit-Jacobian substitution $X=u+w$. All of $A$ is allowed for interior observers. Replacing the potential by the finite compensated $K_R$ potential of the remainder changes its oscillation error on $A$ by at most
$$
 \operatorname{diam}(A)\left(\sup_{x\in A}|\nabla(h_R*\Psi)(u+x)|+C R^{-s-1}\right).
$$
The first error tends to zero in probability in the order $N\to\infty$, $R\to\infty$ even for this tagged observer. In fact any bad event for the full configuration and observer is weighted, relative to independent uniform observation in $D$, by the count in $u+A$ divided by $|A|$, up to the negligible wall loss. Use Cauchy–Schwarz, the local count second moment, Markov and (8). Fixed-width discarded wall regions are negligible under the same bias. An oscillation error $b$ changes normalized densities in total variation by at most $\min(1,e^{\beta b}-1)$.

For fixed $R$ the conditional kernel with $K_R$ passes against bounded continuous local functions of the remainder and bounded continuous tag tests. Here are details of the tail and singularity issues. A unit cube of the tagged remainder has bounded expected count uniformly in its displacement. Within $D$ this follows from the count bias and Cauchy–Schwarz for two translated cubes using the same integrated pair bound. For walls discard the negligible event $u\notin D$ before this estimate. Thus spatial tails of $K_R$ vanish uniformly in probability. Finite-volume backgrounds converge uniformly in the tested potential on $A$ by integrability and the vanishing relative boundary strip, and their limiting convolution is zero. In bounded regions, the limit configurations are simple and have no points on prescribed truncation boundaries, by (7). Products of the Boltzmann factors then converge for almost every tag position. They are bounded for each converging sequence with bounded local counts since $K_R$ is bounded below on compact sets. The normalizer is positive, so dominated convergence gives the desired continuity. Finally let $R$ increase using uniform convergence of the smooth corrections. This proves the claim by disintegration. Equivalently,
$$
 -\beta^{-1}\log\lambda(x,\xi)+\beta^{-1}\log\lambda(y,\xi)
 =\lim_{j\to\infty}[F_{2^j}(x;\xi)-F_{2^j}(y;\xi)] \tag{9}
$$
for $P$-almost every $\xi$ and almost all $x,y$. Use a countable exhaustion by cubes. We only need almost-everywhere ratios.

## 5. Removing the additive constant

Set $\ell(x,\xi)=-\beta^{-1}\log\lambda(x,\xi)$, an integrable stationary field by (7). For fixed dyadic $R$ apply $I-h_R*$ to the local limit modulo constants in (9). Exact commutation gives
$$
 (I-h_R*)F_T=F_R-h_T*F_R .
$$
This identity is on the full space. For finite $R,T$ it follows from integrability of the kernels and the identity $(I-h_R*)K_T=(I-h_T*)K_R$. All convolutions with the random measure are justified by its intensity. The left side converges locally in $L^1(dx)$ almost surely to $(I-h_R*)\ell$ as $T$ increases through powers of two. The last term on the right tends to zero since the stationary field $F_R$ is integrable and has invariant mean zero by (4), $\int K_R=0$ and the ergodic theorem. Hence
$$
 F_R=\ell-h_R*\ell,\qquad U=\ell-\mathbb E_P[\ell(0,\cdot)\mid\mathcal I]. \tag{10}
$$
For precision about the averaging used twice here, the multiparameter pointwise ergodic theorem for stationary integrable fields on boxes implies convergence of convolution with a fixed smooth dilated compact profile to its integral times the invariant mean. Approximate the profile uniformly on its support by step functions on boxes. Dilates of the boxes can be evaluated by differences of anchored rectangles, and the averages of absolute values on an enclosing box stay bounded. Shifting the argument in a fixed compact set incurs $o(1)$ uniformly by the derivative of the profile and the same absolute-value bound. These convergences hold also in mean by truncation. This proves the convergence assertions in (1) for the original law $P$. Versions in (10) give the same limit for each fixed admissible profile.

We need the invariant mean of $\lambda_0$. It is one, and this step requires attention to deleting a point. For a bounded local observable $f$ let $f^\infty$ be its cube-average limit along integer radii, using value zero on failure. This version is unchanged by translations and by any finite edits: the affected observer volume for a finite edit is bounded, and translations cost only a relative boundary layer. It equals $\mathbb E[f\mid\mathcal I]$ almost surely. By the reduced Campbell identity and (4),
$$
 \mathbb E[\lambda_0 f^\infty]
 =\frac1{|A|}\mathbb E\sum_{x\in\mu\cap A} f^\infty(\mu-\delta_x)
 =\frac1{|A|}\mathbb E[\mu(A) f^\infty(\mu)]
 =\mathbb E f^\infty .
$$
Bounded local functions suffice by approximating bounded invariant functions in $L^1$ with uniformly bounded local functions, taking conditional expectations and a subsequence, and using integrability of $\lambda_0$. Thus $\mathbb E[\lambda_0\mid\mathcal I]=1$.

By ergodic averaging of $\lambda$ and (10), with $\ell_\infty=\mathbb E[\ell(0,\cdot)\mid\mathcal I]$, the mean of $e^{-\beta U}$ in (1) is $e^{\beta\ell_\infty}$, strictly between zero and infinity. It follows that
$$
 \lambda(x,\xi)=z(\xi)e^{-\beta U(x;\xi)} \tag{11}
$$
with the explicit $z$ in (1) for typical full configurations. This does not require that the limit process be ergodic or that $z$ be a deterministic constant.

## 6. Deleting a box and reinserting finitely many points

If $P(E)=0$, the expected number of points in a bounded box whose removal gives a configuration in $E$ vanishes by the reduced Campbell identity. Iterating over all bounded boxes with integer corners and all finite numbers of deletions shows that deletion of all points of a fixed bounded Borel set gives a law absolutely continuous with respect to $P$. In detail, the event that some single deletion in a box lands in a null set is itself null. Apply this observation recursively to obtain the same for any fixed finite number, then take the countable union. Hence the conclusions about existence in (1) hold also for $\xi=\omega_e$.

Use (11) as the version of the Campbell density wherever defined, extended measurably on failure. For every configuration satisfying (1) with locally integrable Boltzmann factor and any finite addition $\zeta$ we have
$$
 U(x;\xi+\zeta)=U(x;\xi)+\sum_{w\in\zeta} v(x-w)
 \quad\text{a.e.},\qquad z(\xi+\zeta)=z(\xi). \tag{12}
$$
Indeed $h_R*v=O(R^{-s})$ uniformly by scaling and local integrability. For the second identity the multiplicative correction to $e^{-\beta U}$ lies in $[0,1]$ and tends uniformly to one outside growing balls. The contribution from any fixed ball vanishes after division by $|Q_T|$. Local integrability follows from (10) and local integrability of $\lambda$ and transfers by the deletion argument. This proof avoids trying to integrate an exponentially singular inverse factor after a deletion.

Iterate the reduced Campbell identity, which for nonnegative measurable tests means
$$
 \mathbb E\sum_{x\in\mu} f(x,\mu-\delta_x)
 =\mathbb E\int f(x,\mu)\lambda(x,\mu)\,dx .
$$
Restrict the ordered $n$-tuples of distinct indices to $\Delta$ and require that the final remainder have no points there. The right side has the empty-box event and the product of successive insertion factors. By (11)–(12) this product is precisely the numerator of (2). For example each new point contributes its interactions with the previous ones, so each unordered pair appears once. Disintegrating over the exterior, the conditional $n$-point law is the conditional void probability times that numerator with measure $dx_1\cdots dx_n/n!$. The sum is finite, bounded by $\exp(z\int_\Delta e^{-\beta U})$. Summing the identity over all $n$ forces the conditional void probability to be $1/Z_\Delta>0$. This proves (2), including the count distribution.

The decay at infinity in (12) and the finite-volume uniform-tag estimate use $s>0$. No inference for $s\le0$, fixed observation sites in arbitrary walls, uniqueness of Gibbs states or selection of a phase is made here.
