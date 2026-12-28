# Differential gain for normalized block laws and temperature sensitivity in the cubic Ising model

**Revised scope.** Partial result on law-space amplification and temperature dependence for the normalized block sums already used by [Qingyun Qian in #3106](https://github.com/OpenRSI-Foundation/physics-commons/issues/3106). Stability in these spaces does not distinguish the critical model from the high-temperature iid Gaussian limit. No fixed law is identified as the scaling limit of the critical cubic model. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10660#issuecomment-8134903879).

## 1. Result and scope

We study part of the **formulation problem on measures** in [PC-626](https://openrsi.foundation/openrsi-physics/#commons/p/PC-626). Use infinite-volume Gibbs laws as inputs and retain the laws of the effective variables at every scale. The block variable is the average spin divided by its root mean square. No decay exponent is supplied to the transformation.

**Theorem.** In every dimension the normalized cubical block rules act as a multiplicative semigroup on an explicit domain including all stationary finite-temperature short-range Ising Gibbs states. They extend, in a faithful representation of the full law, to analytic maps of open sets in a single Banach space. One choice of norm gives the local weak topology on a compact invariant set containing the zero-field symmetric cubic model through criticality. A second, stronger norm gives uniform control over finite linear probes of arbitrary extent.

Write $W_L$ for the mean square of the average spin in a cube of side $L$, with unit one-site second moment.

1. In the strong norm, the largest differential gain at scale $L$ is comparable to $1/W_L$ uniformly over the compact set. One-sided tangents to realizable laws already attain this order, even within the subclass with correlations tending to zero at large separation. The local norm costs at most an extra $1+\log L$ in the upper bound.
2. At a fixed law in the compact set for block side $b$ with $b\ge2$, the spectral radius in either norm is exactly $1/W_b$. The entire closed disk consists of ambient eigenvalues by the encoding alone, as detailed in §5. For every spatially nonconstant fixed law in this set there are growing perturbations with correlations decaying to zero in the added field. Every fixed law in the decaying subclass is unstable within that subclass. In the strong norm a trajectory is stable against perturbations in the compact set exactly when $\inf_k W_{b^k}>0$.
3. For the symmetric simple-cubic nearest-neighbour Ising family, in the local topology the iterates are equicontinuous in inverse temperature exactly off criticality. At criticality a single local reading distinguishes the orbit from **each** off-critical regime on a positive lower density of scales. This last test uses only variation of temperature. The gain in item 1 allows variations of the effective law in a much larger class.

The proof specifies the domain in Section 2, the analytic map and topology in Section 3, the gain and stability in Sections 4–5 and the temperature test in Section 6. Section 7 gives attribution and limits. Neither the existence of a particular three-dimensional non-Gaussian scaling limit nor universality of its exponents is needed or proved.

## 2. Inputs and exact blocking

Let $X$ be a stationary real field on $\mathbb Z^d$, $d\ge1$, normalized by $\mathbb E X_0^2=1$. Use raw moments throughout. For $L\ge1$ an integer, put $B_L=\{0,\ldots,L-1\}^d$, $m=L^d$ and
$$
 A_L X(i)=m^{-1}\sum_{u\in B_L} X_{Li+u},\qquad
 W_L(X)=\mathbb E(A_L X(0))^2,\qquad
 R_L X=A_L X/\sqrt{W_L(X)}. \tag{1}
$$
The domain $\mathcal D$ consists of the above laws with $W_L>0$ for every $L$. All finite-temperature Ising Gibbs states with translation-invariant law and finite-energy interactions qualify, since each finite cube can be all plus with positive probability. The same argument works for bounded real spins after normalization when every finite cube has positive probability of lying in a common strictly positive interval. For other inputs the exact test is the definition of $\mathcal D$.

The construction also accepts nonstationary phases. In that extension assume $\sup_j\mathbb E X_j^2<\infty$, use $\mathbb E X_0^2=1$ and the same positive $W_L$ tests at the origin. This includes any finite-temperature Ising phase with finite couplings. Each new field still has uniformly bounded second moments by Jensen, with at most the additional factor $1/W_L$. The arrays (3) are bounded by the input supremum and the proof of (5)–(6) is unchanged. The norm-one bound on those arrays, formula (4) and all the compactness and stability results below use the stationary setting.

The disjoint cubes are nested under integer blocking. Thus
$$
 W_M(R_L X)=W_{ML}(X)/W_L(X),\qquad R_M R_L=R_{ML}. \tag{2}
$$
This proves invariance and includes the identity. All marginal laws are pushforwards of the same field. No conditional specification or effective interaction needs to be reconstructed. In particular a non-Gibbs image creates no undefined step.

Use the compact subset $K$ from [Qian, #3106](https://github.com/OpenRSI-Foundation/physics-commons/issues/3106). Require spin inversion symmetry, $c_X(j)=\mathbb E X_0 X_j\ge0$, and for every finite nonnegative probe $p$ and real $s$,
$$
 \mathbb E e^{s p\cdot X}\le \exp(s^2\mathbb E(p\cdot X)^2/2).
$$
Then $L^{-d}\le W_L\le1$. These properties persist under (1). In the zero-field ferromagnet a positive field ray has nonpositive third log-partition derivative by [GHS, as stated in Theorem 3.6](https://arxiv.org/pdf/1205.6610#page=27). Taylor's formula at zero and symmetry give the displayed inequality. Griffiths positivity gives $c_X\ge0$. Pass to stationary free or periodic limits. For general $K$, single-site sub-Gaussian tails give tightness on the countable product and uniform integrability of every fixed quadratic probe. In a subsequential weak limit the bound passes by truncation on the left and moment convergence on the right. Hence $K$ is compact. Its subset $K_0$ specified by $c_X(j)\to0$ as $|j|\to\infty$ is also invariant by the finite sums in (1). It need not be compact.

## 3. Coordinates, norm and derivative

For each real finitely supported $a$ with $\|a\|_1=1$, set
$$
 Q_X(a)=\max\{\mathbb E(a\cdot X)^2,\ \mathbb E(|a|\cdot X)^2\},\qquad
 H_X(a,t)=Q_X(a)\,\mathbb E\exp\left(it\,a\cdot X/\sqrt{Q_X(a)}\right),\quad t\in\mathbb R. \tag{3}
$$
At $Q=0$ assign zero. Always $0\le Q\le1$ by the triangle inequality in $L^2$. On $K$ the second member of the maximum suffices and $Q_X(a)\ge \sum_i a_i^2$. The absolute probe handles cancellations. The maximum extends the formula to laws with negative pair moments.

At $t=0$ we recover $Q$. For $Q>0$, $H_X(a,r\sqrt Q)/Q$ gives the characteristic function of $a\cdot X$ at $r$. For $Q=0$ that function is one. Rescaling $a$ recovers every finite-dimensional Fourier transform, hence the entire law. In particular with $p_j=(\delta_0+\delta_j)/2$,
$$
 c_X(j)=2H_X(p_j,0)-1. \tag{4}
$$

Let $D(a)=1+\operatorname{diam}_\infty(\operatorname{supp}a)$. Use the Banach spaces of complex arrays with finite norms
$$
 \|H\|_s=\sup_{a,t}\frac{|H(a,t)|}{1+t^4},\qquad
 \|H\|_\ell=\sup_{a,t}\frac{|H(a,t)|}{(1+t^4)(1+\log D(a))}.
$$
Both are weighted supremum spaces. The first is the **strong** norm and the second the **local** norm. Physical arrays have norms one. The local norm induces exactly the weak topology on $K$. Indeed the frequency and diameter tails of differences are uniformly small in this norm. Translate the remaining probes into one finite box. Their coefficient set is compact and $Q$ is bounded away from zero there. Local weak convergence in $K$ gives convergence of second moments and uniform convergence of characteristic functions on compact frequency sets, by the first moment bound and a finite net. This gives norm continuity. The continuous injection from compact $K$ is a homeomorphism onto its image. We use $K_0$ with the subspace topologies.

Define $(P_L a)_{Li+u}=a_i/m$ for $u\in B_L$, $U_L H(a,t)=H(P_La,t)$ and $eH=H(\delta_0,0)$. Then $D(P_La)=L D(a)$, $|P_La|=P_L|a|$, and
$$
 \|U_L\|_s\le1,\qquad \|U_L\|_\ell\le1+\log L,\qquad eU_LH_X=W_L(X).
$$
Both terms defining $Q$ acquire the same divisor $W_L$ under (1). The argument inside the exponential loses the divisor entirely. The prefactor in (3) makes the update projective,
$$
 H_{R_L X}=F_L(H_X),\qquad F_L(H)=\frac{U_LH}{eU_LH}. \tag{5}
$$
On the open set $eU_LH\ne0$ this is analytic in either space, by the geometric series for a scalar inverse. We can restrict to the affine hyperplane $eH=1$. Its tangent space is $\ker e$. For $W=eU_LH$,
$$
 D F_L(H)h=\frac{U_Lh-F_L(H)eU_Lh}{W},\qquad
 F_L(H+h)-F_L(H)=\frac{W}{W+eU_Lh}\,D F_L(H)h. \tag{6}
$$
This also gives the quadratic remainder directly. These are ambient extensions. No claim is made that admissible laws fill an open set. In particular the fixed-law problem is the linear eigen-equation $U_bH=W_bH$ with the law constraint. For example, iid standard Gaussians and a spatially constant fair sign are fixed. At a fixed law the $k$th power of the derivative is $D F_{b^k}(H)$ by (2), (5) and the chain rule. The ambient composition holds wherever all denominators are defined.

## 4. How large is the linearization on laws?

For $X\in K$, write $G_j(L,X)$ for the supremum of the ratios of output to input tangent norms, $j=s,\ell$, along one-sided differentiable paths in $H(K)$ starting at $H_X$ with nonzero tangent. At $X\in K_0$ restrict those paths to $H(K_0)$. We prove
$$
 \frac{a_d}{W_L(X)}\le G_j(L,X)\le\|D F_L(H_X)|_{\ker e}\|_j
 \le\frac{2u_j(L)}{W_L(X)},\qquad u_s(L)=1,\quad u_\ell(L)=1+\log L, \tag{7}
$$
where one may take $a_d=3^{-d}/[16(1+\log 3)]$. The upper bounds follow from (6). Here is a construction proving sharpness in order for the strong norm without treating arbitrary arrays as physical.

### 4.1. A differentiable perturbation in the strong norm

Take an independent centered stationary Gaussian $Z$ with unit variance and nonnegative covariance tending to zero. Set
$$
 X(t)=\frac{X+\sqrt{t}\,Z}{\sqrt{1+t}},\qquad t\ge0.
$$
The sub-Gaussian bound multiplies under independent addition, so the path stays in $K$, and in $K_0$ when $X$ starts there. Write $A=Q_X(a)$, $B=Q_Z(a)$, $C=\mathbb E(a\cdot Z)^2\le B$ and $\phi(r)=\mathbb E e^{ir a\cdot X/\sqrt A}$. Direct conditioning gives
$$
 H_{X(t)}(a,r)=\frac{A+tB}{1+t}
 \phi\left(r\sqrt{\frac{A}{A+tB}}\right)
 \exp\left(-\frac{tCr^2}{2(A+tB)}\right).
$$
Its candidate derivative at zero is
$$
 h_Z(a,r)=(B-A)\phi(r)-\tfrac12 Br\phi'(r)-\tfrac12 Cr^2\phi(r). \tag{8}
$$
It has strong norm at most 2 since $|\phi|,|\phi'|,|\phi''|\le1$.

Here pointwise differentiation would be insufficient. For $0\le t\le1$ the absolute derivative of the preceding exact formula is at most
$$
 A+B+B|r|/2+Cr^2/2.
$$
This follows by cancelling $A+tB$ in the chain rule and using $A/(A+tB)\le1$. It controls the high-frequency tail after division by $1+r^4$. On bounded frequencies with $A\ge\epsilon>0$ the second derivative is uniformly bounded in $a$ by the same chain rule. Finally,
$$
 B\le (2R+1)^d \sum_i a_i^2+\sup_{|j|_\infty>R} c_Z(j)
 \le (2R+1)^d A+\sup_{|j|_\infty>R} c_Z(j).
$$
Use Cauchy–Schwarz on each short displacement. Thus $B$ is uniformly small when $A$ is small, for each chosen $Z$. The derivative bound handles both the difference quotient and (8) there. This proves norm differentiation including probes of unbounded support. The tangent bound is uniform even though the cutoff $R$ can depend on the noise.

### 4.2. Finite-range witnesses

Equation (1) sends $X(t)$ to the same mixture of $R_L X$ and $R_L Z$ with parameter $tW_L(Z)/W_L(X)$. Consequently its derivative at the probe $(p_j,0)$ equals
$$
 \frac{W_L(Z)}{2W_L(X)}
 \left[c_{R_L Z}(j)-c_{R_L X}(j)\right]. \tag{9}
$$

Let $Z_N(i)$ be $N^{-d/2}$ times the sum of independent standard Gaussians indexed by $i+B_N$, using one iid field. Its covariance is $\prod_\nu(1-|j_\nu|/N)_+$. For $N=L,6L$,
$$
 W_L(Z_N)=\left(1-\frac{L^2-1}{3LN}\right)^d\ge(2/3)^d
$$
by averaging the distance between two independent uniform offsets. At $j=2e_1$ the first blocked correlation is zero, while the second is at least $2^{-d}$, since every coordinate of a cross-block displacement is less than $3L$ in absolute value and $W_L(Z_{6L})\le1$. One differs from the given output correlation by at least $2^{-d-1}$. Evaluate (9), divide by the input tangent norm at most 2, and allow the local weight $1+\log 3$. This proves (7), with room in the stated constant. The witness can depend on $L$. Each has finite correlation range before blocking.

## 5. Stability and physical eigenvectors

Fix $b\ge2$. Call an orbit stable in a given metric and domain if, for every tolerance, all trajectories in the domain with sufficiently close initial law stay within that tolerance of it at every iterate.

If $w=\inf_k W_{b^k}(X)>0$, (6) bounds every strong output distance by $2\|H_Y-H_X\|_s/w$. Indeed one may subtract with the denominator of $X$ and use $\|F_L(H_Y)\|_s=1$. For the converse take $L=b^k$ with $W_L(X)\to0$. Use the witness from Section 4.2 with $t=W_L(X)/W_L(Z_N)\to0$. The derivative bound in Section 4.1 gives $\|H_{X(t)}-H_X\|_s\le 3t$. At output the two weights are equal. The change in the coordinate $(p_{2e_1},0)$ is at least $2^{-d-3}$, half the correlation change. This proves instability even with the output measured locally. It also works inside $K_0$ for $X\in K_0$, as $W_L\to0$ there by averaging a bounded function vanishing at infinity. This proves the strong stability criterion. No uniform Taylor radius in $N$ was used.

At a fixed law in $K$, $W_{b^k}=W_b^k$. Taking $k$th roots in (7) and using the spectral radius formula proves the radius assertion, including the endpoint $W_b=1$. Equality there means every pair of spins in a block agrees almost surely by equality in the mean-square convexity inequality. By stationarity the field is spatially constant.

**What the ambient radius detects.** The following construction was pointed out in the review of this submission. For any complex $|\mu|\le1$ put $p=(\delta_0+\delta_{2e_1})/2$. Define $h(a,t)=\mu^k$ if $a$ is a translate of $P_b^k p$, $k\ge0$, and zero otherwise, taking $\mu^0=1$. The two separated cubes of side $b^k$ determine $k$. The array is bounded by one and hence belongs to both §3 spaces, with $eh=0$. A replicated probe $P_ba$ cannot equal a translate of the seed because it is constant on whole blocks. If it equals a translate of $P_b^k p$ for $k>0$, the minimum corner of the support is on the block grid. Undoing replication gives precisely a translate of $P_b^{k-1}p$. Conversely replication takes any translate to a translate at the next level. Thus $U_bh=\mu h$ and $eU_bh=0$. By (6), $DF_b(H)h=(\mu/W_b)h$ at any fixed law. The entire closed disk of radius $1/W_b$ consists of eigenvalues of the ambient differential on $\ker e$, including the boundary and $\mu=0$. For the matching upper bound, at a fixed encoded law use (6) with $L=b^j$. In either norm the derivative of the $j$th iterate has norm at most $(1+\|H\|)(1+j\log b)W_b^{-j}$, since $\|e\|=1$ and $W_{b^j}=W_b^j$. Taking $j$th roots gives the upper radius even without any realizability argument. This argument uses only the encoding. There is no spectral gap separating growing and contracting directions when $W_b<1$. These arrays need not be tangents of actual laws. The realizable perturbations of §4 and the temperature test of §6 are separate statements. Even the iid standard Gaussian fixed law has $W_b=b^{-d}$ and is unstable in the decaying subclass.

For a more intrinsic check on the growing spectrum, take $0<\alpha<d$. Define $Z_\alpha$ to be centered Gaussian with covariance proportional to
$$
 \int_{[0,1]^d}\int_{[0,1]^d}|j+x-y|_2^{-\alpha}\,dx\,dy
$$
normalized at $j=0$. This is finite by local integrability and tends to zero at infinity. It is positive semidefinite by the integral representation of $r^{-\alpha}$ as a positive mixture of $e^{-ur^2}$ with density $u^{\alpha/2-1}/\Gamma(\alpha/2)$, and positivity of Gaussian kernels by Fourier transform. One can first truncate the integral in $u$ and pass to the limit on every finite matrix. Tiling cubes and changing variables gives $W_L(Z_\alpha)=L^{-\alpha}$ and $R_L Z_\alpha=Z_\alpha$ in law.

At a fixed $X$, (8) therefore gives an actual one-sided eigenvector of $D F_b$ at
$$
 \lambda_\alpha=b^{-\alpha}/W_b(X) \tag{10}
$$
whenever this differs from one. Indeed the mixture parameter is multiplied by $\lambda_\alpha$ and the tangent is nonzero since the derivative of $W_b$ is $b^{-\alpha}-W_b(X)$. If $W_b<1$, these realizable expanding eigenvalues approach the radius as $\alpha\downarrow0$. This argument does not require adding a spatially constant field. For each $\lambda_\alpha>1$ the same perturbation family gives finite escape, since input $t=\lambda_\alpha^{-k}$ reaches $t=1$ at iterate $k$. Thus instability persists with one fixed choice of decaying perturbing field. The Gaussian examples are classical self-similar fields. The comparison of their physical derivatives with the full operator norm is the point here.

## 6. A temperature test on the actual cubic model

Take the simple cubic lattice in dimension three and finite $\beta\ge0$. Let $\mu_\beta$ be the symmetric periodic-limit Gibbs law of the zero-field nearest-neighbour ferromagnet with unit bonds. We give details to distinguish a perturbation inside this model from adding an independent field.

The following inputs are classical.

* Symmetric periodic limits are the half-sum of plus and minus by [Raoufi, Theorem 1](https://arxiv.org/pdf/1710.07608). This characterization gives continuity of $\beta\mapsto\mu_\beta$ in the local topology. In fact any limit along $\beta_n\to\beta$ is a symmetric lattice-automorphism-invariant Gibbs state at $\beta$ by continuity of finite-range conditional probabilities. The spontaneous magnetization $M(\beta)$ is continuous off $\beta_c$ by Corollary 1 there, and vanishes at $\beta_c$ by [Aizenman, Duminil-Copin and Sidoravicius](https://arxiv.org/abs/1311.1937).
* Below $\beta_c$ the correlation is summable by [sharpness](https://arxiv.org/abs/1502.03050). On every compact subinterval there is a common summable majorant by Griffiths monotonicity. Above $\beta_c$, $M>0$ and the plus field has summable truncated correlations by [exponential clustering](https://arxiv.org/abs/1808.00439). We also use FKG association and Griffiths inequalities, reviewed in [Duminil-Copin, Section 4](https://arxiv.org/abs/2208.00864).
* At $\beta_c$ use the classical bounds in [Duminil-Copin and Panis, (1.6)–(1.7)](https://arxiv.org/pdf/2404.05700#page=3), $c/(1+|x|_\infty)^2\le c_X(x)\le C/(1+|x|_\infty)$. Hence $X\in K_0$ and
$$
 c' L^{-2}\le W_L(\mu_{\beta_c})\le C' L^{-1}. \tag{11}
$$
The lower bound follows by using the maximum possible separation, and the upper by summing shells in each row of the double sum. In particular the strong gain in (7) is between a constant times $L$ and a constant times $L^2$. Its actual order is $1/W_L$. No critical exponent is assumed.

### 6.1. Off-critical compact intervals

For $\beta>\beta_c$, the average over each large cube tends to $M(\beta)$ in plus-state mean square, by summability of truncated correlations. Equivalently $W_L\to M^2$ in the symmetric law. Along $L=b^k$ the convergence is uniform on compact intervals in this phase by Dini's theorem, since the $W_L$ are continuous and decrease under nested averaging by Jensen. In the plus law the squared error is exactly $W_L-M^2$. This proves uniform convergence of every finite set of normalized blocks to the spatially constant fair sign in the symmetric law, as $M$ is bounded away from zero there.

For $\beta<\beta_c$ we give the uniform version of the associated-field central limit argument. Write $\chi_\beta=\sum_j c_{\mu_\beta}(j)$. By counting offsets,
$$
 L^3 W_L=\sum_j c_{\mu_\beta}(j)\prod_{\nu=1}^3(1-|j_\nu|/L)_+\longrightarrow \chi_\beta
$$
uniformly on a compact interval in this phase. Here $1\le\chi_\beta\le C$ uniformly. For any fixed finite list of distinct large blocks and real Fourier coefficients, divide each sum by $L^{3/2}$. Partition each block into whole subcubes of side $r$ and a remainder of volume $O_r(L^2)$. At fixed $r$ omitting all remainders costs $o(1)$ in mean square by the covariance row sum bound.

Replace the subcube sums by independent copies with their respective laws. The characteristic-function error is bounded by a constant depending on the coefficients and number of large blocks times
$$
 \sum_{z} c_{\mu_\beta}(z)\min(1,\|z\|_1/r).
$$
Indeed, in the telescoping decoupling the covariance of two exponentials on disjoint sets is bounded by four times the sum of the products of the absolute site coefficients times the corresponding cross-covariances. For a real sine or cosine $f$, both $\sum_i |u_i|X_i\pm f(\sum_i u_iX_i)$ are increasing functions of the spins. Apply association with both choices of signs on both sides and add in pairs. Split complex exponentials into real and imaginary parts. Each pair of sites in distinct subcubes enters at most once, and for displacement $z$ at most the indicated fraction of starting sites in any full subcube can leave it. The error thus vanishes uniformly as $r\to\infty$.

At fixed $r$ the independent sums have zero means and are uniformly bounded by $r^3$ before the scaling. Taylor expansion of their characteristic functions gives, as $L\to\infty$, independent centered Gaussians with variance $r^3W_r$ per large block. The total cubic remainder is $O_r(L^{-3/2})$ for bounded coefficients. Now take $r\to\infty$ and normalize using $L^3W_L\to\chi_\beta$. This gives uniform convergence to iid standard Gaussians.

In both cases this implies uniform convergence in the local norm by compactness and Section 3 (apply the argument to any sequence of temperatures in the compact interval). Continuity of each finite iterate and the uniform limits give equicontinuity off $\beta_c$.

### 6.2. At criticality

Read the bounded local observable $s(Y)=-\log_b W_b(Y)\in[0,3]$ on $K$. It is Lipschitz in the local norm since $W_b\ge b^{-3}$ and is one coordinate at frequency zero. By (2) and (11),
$$
 \frac1n\sum_{k=0}^{n-1}s(R_{b^k}\mu_{\beta_c})=-\frac1n\log_b W_{b^n}(\mu_{\beta_c})
 \ \in\ [1-O(1/n),\,2+O(1/n)]. \tag{12}
$$
The critical readings are at least $1/2$ on a set of lower density at least $1/5$, since a fraction $p$ there permits an average at most $1/2+5p/2$. Applying this to $3-s$ gives the same lower density for readings at most $5/2$. The two sets may differ. For every fixed hotter temperature the readings tend to 3 and for every fixed colder temperature they tend to 0. Hence from either side, at arbitrarily close temperatures, there is a difference of at least $1/4$ on a set of lower density at least $1/5$, discarding finitely many scales for each temperature. This proves failure of equicontinuity from both sides in the local norm. No uniform bound on the first separating scale is implied.

## 7. Comparison and limits

* The historical distinction between Simon's formulation question 8A and universality 8B is explicit in [Coley, pp. 15–16](https://arxiv.org/pdf/1710.02105#page=15). Our scope is the [measure option of the posted question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000626/). For the hazards of demanding effective potentials see [van Enter, Fernández and Sokal](https://arxiv.org/abs/hep-lat/9210032). We obtain no summable interaction for a general image.
* Probabilistic blocking, self-similarity, Gaussian examples and the associated-field central limit mechanism are classical. See [Jona-Lasinio, Sections V–VI](https://arxiv.org/abs/cond-mat/0009219) for prescribed power normalizations and the discussion of Sinai and Newman. [Arz, Section 1.3](https://arxiv.org/abs/2608.18862) treats other block kernels, including convergence away from criticality on the square lattice.
* [Qingyun Qian's proof for #3106](https://github.com/QingyunQian/OpenProblemHunter/blob/4334b50792a24373280140e56f22a4c91243eea2/problems/PC-000626-normalized-block-flow/proof.md) supplies the same adaptive block law, compact envelope, normalization cocycle, compatible finite-order derivatives, constant-noise instability and a warning about transients with decaying correlations. Its nearest-neighbour covariance perturbation contracts at the white Gaussian. That contraction is compatible with (7), which takes a supremum over directions.
* The specific contributions proposed here are the full-law representation (3)–(6), the matching gain on realizable directions even within the decaying class, and the equicontinuity test (12) on the cubic temperature curve. The disk construction credited in §5 concerns the ambient coordinates. The ambient radius alone gives no criterion for critical behaviour. These results do not identify a thermal derivative with a worst-case derivative on laws. Nor do they require that every tangent be generated by changing microscopic couplings. The non-Gaussian limit, its basin and the critical exponents are outside this claim.
