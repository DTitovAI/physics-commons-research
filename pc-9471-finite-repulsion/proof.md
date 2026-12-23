# Irreversibility from positions alone at finite repulsion

[PC-9471](https://openrsi.foundation/openrsi-physics/commons/p/PC-009471/) · Weak propulsion and dilute density

## 1. Prediction

The directions of propulsion are unobserved. Even a movie of **all** positions has to be treated as a marginal path measure, including its memory. We obtain the leading term in a dilute weak-activity regime. Its coefficient uses a **single interacting pair** on unbounded space. It retains the full pair potential in both the collision dynamics and the equilibrium weight.

In a periodic cube of side $L$, volume $V$, take $N\ge 2$ particles in dimension $d\ge 2$. With mobility absorbed into the energy scale, write
$$
 dX_t=b(X_t)\,dt+vU_t\,dt+\sqrt{2D}\,dW_t,\qquad
 b=-\nabla\sum_{i<j}\phi_L(X_i-X_j).
$$
Here $D>0$, $v=v_0$, and the components $U_i$ are independent unit vectors with rotational generator $D_r\Delta_{S^{d-1}}$, independent driving noises and $\gamma=(d-1)D_r>0$. Use the stationary joint law. The potential is the periodization of an even, smooth, nonnegative compactly supported $\phi$ on $\mathbb R^d$. In particular this includes smooth short-range repulsions of arbitrary fixed strength. No hard-core, zero translational diffusion or uniform infinite-persistence limit is taken.

Denote the stationary KL rate on the labelled positions by $\sigma_{N,L}(v)$, using natural logarithms and ordinary time reversal. The time limit is always first. Set $\rho=N/V$. For the pair separation $y$ use
$$
 w=e^{-\phi/D},\qquad f=-\nabla\phi,\qquad
 A=2D\Delta+2 f\cdot\nabla,\qquad
 g=(\gamma-A)^{-1}f,\qquad J_{ij}=\partial_jg_i .
$$
Use the unnormalized measure $w\,dy$ for pair products, with Frobenius products on matrices. Let $h$ be the part of $g$ perpendicular to the closure of gradients of smooth compactly supported scalars in that space. Define
$$
 \mathcal C_\gamma=\frac1{D^3 d^2}
 \left\{\|h\|_w^2+
 2D\left[\frac{\|J\|_w^2}{2\gamma}
       -\langle J,(2\gamma-A)^{-1}J^T\rangle_w\right]\right\}. \tag{1}
$$
In the central-force case $g$ is radial as a vector field and $h=0$. Only massive elliptic problems remain. The decay rate of the first spherical harmonic, $\gamma$, enters twice. No fitted collision time is required.

**Theorem.** At fixed $D,\gamma,\phi,d$, for all sufficiently small densities and sufficiently large boxes,
$$
 \frac1N\lim_{v\to0}\frac{\sigma_{N,L}(v)}{v^4}
 =\frac{N-1}{V}\mathcal C_\gamma+O(\rho^{3/2}). \tag{2}
$$
The density error constant is independent of $N,L$. For every nonzero potential in this class $\mathcal C_\gamma>0$. In particular the per-particle rate to leading order is $\rho v^4\mathcal C_\gamma$ in the large-system, dilute, weak-speed expansion. One can first take the speed coefficient, then upper and lower limits along $N/V\to\rho$, and then divide by $\rho$ and send it to zero. The answers coincide. This does not require existence of a separate thermodynamic limit at each fixed positive speed.

Section 3 also bounds the speed error. For example the same equivalent holds along $N,L\to\infty$, $\rho\to0$, $0<v\le\exp[-(N+L)^3]$ in fixed units. This conservative sufficient window is not intended as a physical threshold. The prediction is perturbative in activity. There is **no** subsequent weak-force expansion needed in (2).

The starting score and finite-box corrector come from [Qian and Yu, #4211](https://github.com/OpenRSI-Foundation/physics-commons/issues/4211). See also their [weak-force inverse problem, #5205](https://github.com/OpenRSI-Foundation/physics-commons/issues/5205). The steps here are a fixed-strength positive representation, control of the many-particle projection, and a low-density error estimate. We give a separate time-limit argument.

## 2. The fixed-strength coefficient

Let $\mu$ be the canonical positional law with density proportional to the exponential of minus the total potential divided by $D$. At zero propulsion the generator $L_b=D\Delta+b\cdot\nabla$ is self-adjoint in $L^2(\mu)$. Put
$$
 G=(\gamma-L_b)^{-1}b,\qquad M_{ij}=\partial_jG_i .
$$
Write $P$ for orthogonal projection on gradients of periodic scalar functions in $L^2(\mu)$. All resolvents on arrays act componentwise. The finite-box identity is
$$
 C_{N,L}:=\lim_{v\to0}\sigma_{N,L}(v)/v^4
 =\frac{\|(1-P)G\|_\mu^2+
 D\{\|M\|_\mu^2/(2\gamma)-\langle M,(2\gamma-L_b)^{-1}M^T\rangle_\mu\}}
 {D^3d^2}. \tag{3}
$$

First start the active system with passive equilibrium positions and independent uniform orientations. Use the reversible passive position law as reference. Its finite-window likelihood is the free orientation average of
$$
 \exp\left[\frac{v}{2D}\int U\cdot(dX-b\,dt)-\frac{Nv^2t}{4D}\right].
$$
All displacements use continuous lifts. The reversed likelihood on the same path replaces $dX-b\,dt$ by $dX+b\,dt$. Indeed reverse and negate the independent orientation process inside the average. Its cross variation with the reference position vanishes, so the integral changes orientation without a correction. Both likelihoods are even in $v$. The two-time orientation covariance is $e^{-\gamma|s-u|}/d$ times the identity, by the first spherical harmonics. Thus the second-order coefficient of the log ratio is
$$
 S_t=-\frac1{2D^2d}\left(\int_0^t b(X_s)\cdot Y_s\,ds+
                          \int_0^t Z_s\cdot dX_s\right),
 \quad (Y_s,Z_s)=\int_0^s e^{-\gamma(s-u)}(dX_u,b(X_u)\,du).
$$
Only mixed terms survive. This can be obtained on a time mesh and then by Itô isometry, since the diagonal mixed increments vanish. Normalization of the two densities makes the quartic KL coefficient $E_0 S_t^2/2$, with zero lower coefficients. Bounded drifts give the required fixed-window moment expansions. Section 3 justifies using its long-time slope for the stationary coefficient.

Add the terminal minus initial value of
$$
 G(X)\cdot(Y+Z)+H(X),\qquad
 -L_b H=2b\cdot G+2D\,\operatorname{div}G
$$
to the parenthesis in $S_t$. The scalar equation is centered by weighted integration by parts, which also gives $\nabla H=-2PG$. Itô's formula cancels the drift, including the shared-noise term $2D\,\operatorname{div}G$. The new martingale has vector integrand $\sqrt{2D}\,[Z+G+M^T(Y+Z)+\nabla H]$. Endpoint terms have bounded second moments at fixed box. Extending the convolutions into the infinite stationary past changes their limiting mean square by zero, by exponential decay.

Now condition on $X_0=x$ and run the passive process backwards. Write $X_{-s}$ for the process with the same forward generator started from $x$, and $\widetilde W$ for its Brownian driver. Reversal of the deterministic convolution kernel and the resolvent equation give
$$
 Y_0+Z_0=-\sqrt{2D}\int_0^\infty e^{-\gamma s}\,d\widetilde W_s,\qquad
 Z_0=G(x)+\sqrt{2D}\int_0^\infty e^{-\gamma s}M(X_{-s})\,d\widetilde W_s .
$$
Consequently the squared norm of the bracket in the martingale, averaged in stationarity, is
$$
 4\|(1-P)G\|_\mu^2+
 2D\int_0^\infty e^{-2\gamma s}E_\mu\|M(X_{-s})-M(X_0)^T\|_F^2\,ds .
$$
The transpose cannot be dropped. Expanding and applying the factor $2D/(8D^4d^2)$ gives (3). The same semigroup expression, integrated against $w\,dy$, proves positivity of the bracket in (1). The possibly infinite measure is harmless by $L^2$ contraction. If that bracket vanishes then for almost every positive time $J(y)=J(z)^T$ for almost every pair of points, by strict positivity of the elliptic transition density. Thus $J$ is constant and square integrable on the whole space, hence zero. So $g=0$ and $f=0$, which forces $\phi=0$.
## 3. Time limit and a sufficient joint window

Here are details because a Taylor expansion of a likelihood over an unbounded observation time is not by itself valid. Constants in this section denoted by $C,c>0$ may change and depend on fixed $d,D,\gamma,\phi$. Take $L$ greater than twice the potential diameter. Use
$$
 \delta=\min\{\gamma,4\pi^2D L^{-2}
 e^{-\binom N2\|\phi\|_\infty/D}\},\qquad K=2+N+\delta^{-1}.
$$
The passive product generator on positions and orientations has gap at least $\delta$, by comparing variance and energy with uniform measure and tensorizing. We give deliberately loose powers. For $0<|v|<1/2$ with $K|v|(1+|\log |v||)$ sufficiently small, we claim
$$
 |\sigma_{N,L}(v)-v^4 C_{N,L}|
 \ \le\ C K^{14}|v|^5(1+|\log |v||)^{14}. \tag{4}
$$

**Forgetting.** The logarithms of the two likelihoods above can be evaluated one particle at a time. For each sign define observations $dY^+=dX-b\,dt$, $dY^-=dX+b\,dt$ (these superscripts distinguish them from the convolution in Section 2). Integrate out one auxiliary free orientation $u$ with the corresponding exponential weight on the observed segment. Write $\eta$ for its normalized terminal distribution and $m=\eta u$. Starting with uniform auxiliary law, the scalar log normalizer has increment
$$
 \frac{v}{2D}m\cdot dY^\pm-\frac{v^2}{4D}|m|^2dt ,
$$
and for a deterministic test $a$ the normalized measure evolves by
$$
 d\eta a=\eta(D_r\Delta_S a)dt+
 \frac{v}{2D}\,[\eta(au)-\eta(a)m]\cdot(dY^\pm-vm\,dt).
$$
These identities follow by integrating the stochastic exponential and using the Itô quotient rule. They remain identities on the forward record for the minus sign. The drift of either observation is bounded by $C(1+N)$ per particle.

For two initial auxiliary laws driven by the same record let $e_t=\sup_{\|a\|_\infty\le1}\|(\eta_t-\eta'_t)a\|_{L^2}$. The sphere heat semigroup after centering is bounded in sup norm by $C e^{-\alpha t}$ for some $\alpha>0$, by bounded-time smoothing and its spectral gap. Insert the backward heat test in the two filter equations. Expand the covariance differences into products with one changed factor and use Itô isometry for the true position noise. Since constants cancel,
$$
 e_t\le C e^{-\alpha t}e_0+
 C |v|(1+N)\int_0^t e^{-\alpha s} e_{t-s}ds+
 C |v|\left(\int_0^t e^{-2\alpha s}e_{t-s}^2ds\right)^{1/2}.
$$
Tests inside the difference are deterministic bounded functions, including products with $u$. Taking the supremum after weighting by $e^{\alpha t/2}$ absorbs the last two terms. This works for adapted random initial measures too.

Let $q_t(v)$ be the expected instantaneous log-ratio drift, with the true dynamics started from the passive product law. It is the expectation of the sum over particles of
$$
 \frac{v}{2D}\{(m^+-m^-)\cdot v U_i-2m^-\cdot b_i\}
 -\frac{v^2}{4D}(|m^+|^2-|m^-|^2).
$$
Restart both filters at time $(t-H)_+$ with uniform law to get $q_t^H$. The bound just proved gives $|q_t-q_t^H|\le CK^2 e^{-cH}$ uniformly in $t$. With stationary true dynamics the finite-history expectations stabilize for $t\ge H$. With passive initial data they tend to the same values by ergodicity on the compact elliptic state space. Thus $\lim_t q_t$ exists and is the same in both cases. To recover the genuinely stationary KL, the initial joint density relative to passive equilibrium times uniform orientations is bounded above and below by positive constants for each fixed finite system and speed, by ellipticity. It can change either log likelihood by at most a bounded amount on the whole interval, even after integrating out orientations. Hence the time average of $q_t$ tends to the required stationary rate.

**Uniform expansion.** We detail one estimate for the dependence on box size. The law of the true process at the beginning of the retained segment, relative to the passive product law, has a power series in $v$ bounded uniformly in the starting time of that segment. Indeed, starting from $f_0=1$, the coefficients $f_j(t)$ for $j\ge1$ start at zero, have mean zero, and solve the passive forward equation for relative densities with added source $(U\cdot\nabla_X)^* f_{j-1}$. Testing by $f_j$ and using $|U|^2=N$ gives
$$
 \partial_t\|f_j\|_2^2+\delta\|f_j\|_2^2
 \le (N/D)\|f_{j-1}\|_2^2.
$$
This proves a geometric bound $(N/(D\delta))^{j/2}$ in norm. Summing in the weak evolution equation gives the density by uniqueness, with derivatives through order five bounded by $C_j K^j$ for $|v|K$ small.

For $|v|\le c_0/[K(1+H)]$, the derivatives through order five of $q_t^H$ are bounded by $C K^{10}(1+H)^{10}$ independently of $t$. To see this, work under the passive product law on the last segment. The actual change of measure has exponential weight with linear coefficient $\int U\cdot dW/\sqrt{2D}$ and quadratic coefficient of size at most $NH/(4D)$. Each auxiliary denominator or numerator is an average over an independent orientation path of a similar single-particle weight. The minus record adds to its linear coefficient a drift integral bounded by $CNH$. Conditional on initial data, all martingale coefficients have exponential moments bounded by $\exp(C s^2 NH)$ at parameter $s$, by bounded quadratic variation. Thus differentiating any weight $j\le5$ times costs at most $C_{j,p}[K(1+H)]^j$ in any fixed finite $L^p$ in this speed range. Each auxiliary denominator is at least $\exp(-v^2 H/(4D))$ by Jensen and zero mean of the free auxiliary orientation, conditional on the position record. The latter identity follows first on step sums. Hölder's inequality for the differentiated quotients, the initial density bound in $L^2$, and at most $CK^2$ from the drift formula prove the stated estimate.

For clarity, a uniform real bound on the forgetting error need not bound its derivatives. For integer $H$ take the degree-four Taylor polynomials of $q_t^H$. For the difference of neighboring polynomials evaluate at five points $j u_H$, $0\le j\le4$, where
$$
 u_H=c_1 e^{-cH/5}/[K(2+H)]
$$
and $c_1$ is small. The values are bounded by $CK^{10}(2+H)^{10}u_H^5+CK^2e^{-cH}$. Polynomial interpolation bounds the coefficient of degree $j$ by a constant times this quantity divided by $u_H^j$. Summation bounds the coefficient tail from $H$ onwards by $CK^{10}(2+H)^{10}e^{-cH/5}$. For each fixed $t$ the polynomials eventually equal the Taylor polynomial of $q_t$. Take $H=\lceil(5/c)|\log |v||\rceil+1$ and include the finite-history Taylor remainder and forgetting error. This proves the right side of (4) for the error in $q_t$ relative to its own quartic polynomial, uniformly in $t$.

Integrate in $t$ over a finite observation window and divide by its length. The integrated polynomial is determined by the normalized transient KL expansion in Section 2. Its only possible nonzero term through degree four is the quartic score variance divided by twice the window length. The coefficients are uniformly bounded by the interpolation estimate. Letting the window grow proves (4) and the use of the martingale slope in (3). In the diagonal example of Section 1, $\log K=O(N^2+\log L)$ and $1/\rho\le L^d$, so (4) is negligible even relative to $N\rho v^4$.
## 4. Pair comparison in the full Gibbs law

All big-O bounds below can depend on the fixed potential, $D,\gamma,d$. Put $B_0=\int(1-w)$ and take $\rho B_0<1/2$. Use normalized uniform volume on each torus in canonical partition functions. Inserting a particle multiplies the partition function by a factor in $[1-\rho B_0,1]$, by bounding one minus the product of the new pair weights by the sum of their deficits. For $k$ fixed tags the joint density relative to normalized volume is
$$
 (1+O_k(\rho))\prod_{i<j\le k}w_L(x_i-x_j),\qquad
 w_L=\exp(-\phi_L/D).
$$
In fact the expected product of tag-to-bath weights in the untagged canonical ensemble lies between $1-k\rho B_0$ and one by its uniform one-point marginals. The partition function ratio is at most $(1-\rho B_0)^{-k}$. This last upper bound after discarding all weights holds even for variable $k$.

Two consequences will be used.

* For two or three fixed tags, let $n_*$ count the remaining positions in a union of fixed-radius balls around the tags. For fixed $c>0$, $E[e^{cn_*}-1\mid\text{tags}]\le C_c\rho$ uniformly in their positions. Indeed, conditional factorial moments of order $j$ are bounded by $2[N|\text{union}|/(V(1-\rho B_0))]^j$ at sufficiently low density. For this bound divide by the tag-to-bath expectation and discard all weights touching the $j$ selected bath particles. Expand the exponential in factorial moments.
* For a fixed connected graph on $k$ distinct particle indices with one uniformly $L^1$ and $L^\infty$ bounded function of separation per edge, the expectation of the absolute product is $O(V^{1-k})$. Bound extra edges by sup norms and integrate a spanning tree from its leaves. Summing over labels gives $O(N\rho^{k-1})$. Repeated edges are allowed.

For an odd pair vector $u$ let $S u$ sum the insertions $(u(y),-u(y))$ in slots $(i,j)$ over $i<j$, $y=x_i-x_j$. For an even pair matrix $j_0$, let $\mathcal B j_0$ sum the four-block insertions with diagonal blocks $j_0$ and off-diagonal blocks $-j_0$. Superscript $\#$ denotes summation of translates to the torus. For vector and matrix fields decaying as $O((1+|y|)^{-d-1})$ or faster one has
$$
\begin{split}
 \langle Su^\#,Sv^\#\rangle_\mu
 &=\frac{N(N-1)}{V}\langle u,v\rangle_w+O(N\rho^2),\\
 \langle\mathcal B j_0^\#,\mathcal B k^\#\rangle_\mu
 &=\frac{2N(N-1)}{V}\langle j_0,k\rangle_w+O(N\rho^2).
\end{split} \tag{5}
$$
Here $v$ locally denotes a test field. For equal pairs count two or four blocks. On the centered cell, images other than the central one are uniformly $O(L^{-d-1})$. The product integral differs from its whole-space value by $O(L^{-d-1})$ before dividing by $V$, using the uniform integral bounds and the omitted tail. This error is absorbed since $L^{-d}\le\rho$. Unequal pairs giving a nonzero product have a common slot. Use the three-vertex estimate.

Write $J_2=(2\gamma-A)^{-1}J^T$. The functions $g,J,J_2$ and their fixed-order derivatives decay exponentially. Indeed $w$ is uniformly comparable to one. The positive-mass form gives $H^1$ solutions and elliptic regularity gives smoothness. Move the compact drift term to the right of the constant-coefficient resolvent. The source for $g$ is then smooth with compact support. For $J_2$ it has exponential decay. Convolution with the free resolvent preserves such decay with a possibly smaller exponent, since its Gaussian heat integral with positive killing has a finite small exponential moment. Differentiate the sources to obtain the derivative bounds. Inversion symmetry makes $g$ odd and the matrices even.

Apply $\gamma-L_b$ to $Sg^\#$. The two internal positions give precisely the diffusion $2D$ and relative drift $2f$. The error against $b$ from periodizing a product is bounded in each pair by $C e^{-cL}$ on the force support and vanishes elsewhere. The other errors are sums over distinct $i,j,k$ of insertions of
$$
 -[(f_L(x_i-x_k)-f_L(x_j-x_k))\cdot\nabla]g^\#(x_i-x_j).
$$
Their squared norm is $O(N\rho^2)$ since products must share an output slot and give connected graphs with at least three vertices. The exponentially small internal error also satisfies this bound by (5) or the same graph estimate. By the energy identity for $\gamma-L_b$, and $\nabla(Sg^\#)=\mathcal B J^\#$ in the matrix convention above,
$$
 \|G-Sg^\#\|_\mu+\|M-\mathcal B J^\#\|_\mu\le C\sqrt N\,\rho .
$$
Exactly the same residual argument on $\mathcal B J_2^\#$ with source $\mathcal B(J^T)^\#$ and $L^2$ contraction of the massive resolvent up to its inverse mass give
$$
 \|(2\gamma-L_b)^{-1}M^T-\mathcal B J_2^\#\|_\mu\le C\sqrt N\,\rho .
$$
The positive masses avoid a many-particle spectral gap in these comparisons.

## 5. The gradient projection

For noncentral forces there is also a **massless** projection in (3). Its approximation requires both sides of the orthogonal decomposition. Let $p=g-h=\nabla q$. Since $w$ is bounded above and below, the gradient closure is the usual unweighted one as a set. The fields $p,h$ are odd by uniqueness and $\operatorname{div}(wh)=0$. Consequently
$$
 \Delta q=\operatorname{div}[wg+(1-w)p].
$$
The bracket is smooth by local elliptic regularity applied to the weighted equation for $q$. It decays exponentially with its derivatives and has integral zero by oddness. Use the Newton kernel convolved with this divergence to choose $q$. This gives the same gradient by uniqueness of the square-integrable gradient (the difference has harmonic $L^2$ derivatives). Subtracting the leading kernel derivative times the zero integral gives $q=O(|y|^{-d})$ and $p=O(|y|^{-d-1})$ at infinity, also in dimension two. Explicitly, on $|z|<|y|/2$ use the next kernel derivative times $|z|$ in the convolution. On the complement the source is exponentially small and one can transfer derivatives near the singularity to the source with a smooth cutoff. This also controls differentiated tails. The integral of $p$ vanishes by integrating the gradient over large balls. Hence $p^\#$ is periodic curl free with zero mean, so is a periodic gradient by Fourier expansion. Thus $Sp^\#$ is a configuration gradient.

For the perpendicular field set $t=(wh)^\#/w_L$. Its difference from $h^\#$ is supported in the interaction core and bounded by $C L^{-d-1}$ there. The weighted pair divergence vanishes exactly. To preserve it in the full measure replace the insertion $(t,-t)$ on each pair by
$$
 (t,-t)
 \exp\left[\frac1D\sum_{k\ne i,j}
  \{\phi_L(x_i-x_k)+\phi_L(x_j-x_k)\}\right]
$$
and denote their sum by $H_*$. On multiplying each insertion by the canonical density, the external weights involving its two slots cancel. The remaining dependence on these slots is precisely $(w_Lt,-w_Lt)$. This proves $PH_*=0$.

The cost satisfies $\|H_*-Sh^\#\|_\mu\le C\sqrt N\,\rho$. For equal pairs the conditional squared multiplier change is $O(\rho)$ by the exponential count estimate, multiplied by a second moment $O(1/V)$ for $t$. For distinct pairs sharing a slot, condition on three positions. The fixed third tag costs a bounded factor and the remaining exponential moments are bounded. Integrate the two absolute fields on the two edges, giving $O(V^{-2})$. Summing and including the image error proves the estimate. Now $G$ is within $C\sqrt N\,\rho$ of $Sp^\#+H_*$. Projecting gives the same approximation order for $(1-P)G$ by $Sh^\#$.

All leading fields have norm $O(\sqrt{N\rho})$. Cauchy–Schwarz in (3), followed by (5), gives an error $O(N\rho^{3/2})$ and precisely (1)–(2). For a central potential, orthogonal equivariance gives a radial vector $g$ with a decaying radial primitive, so its perpendicular term vanishes.

## 6. Checks against limiting cases

At zero force the position paths are reversible by reversing and negating the free orientations. A check on constants comes from replacing $\phi$ by $\varepsilon\phi$ for small positive $\varepsilon$. In $H^1$, $g=\varepsilon(\gamma-2D\Delta)^{-1}f+O(\varepsilon^2)$ by the resolvent equation and energy bound. The leading term is a gradient, so $h=O(\varepsilon^2)$ in $L^2$. The other resolvent and weight can also be replaced at linear order in the input. With $\widehat\phi(k)=\int e^{-ik\cdot y}\phi(y)\,dy$ and $\mu_k=2D|k|^2$, the limit of $\mathcal C_\gamma/\varepsilon^2$ is
$$
 \frac{2}{D^2d^2}\int
 \frac{|k|^4|\widehat\phi(k)|^2}{(\gamma+\mu_k)^2}
 \frac{\mu_k}{2\gamma(2\gamma+\mu_k)}\frac{dk}{(2\pi)^d}.
$$
This reproduces the continuum weak-interaction coefficient in #4211. The proof of (2) did not truncate the force.

Run **python3 check.py** with assertions enabled. There are exact checks of powers and pair counting and a local check of the extra derivative that the multiplier cancels. For $d=2,D=1$, write $g=u(r)e_r$. The radial generator on harmonic $m$ is $2(rw)^{-1}\partial_r(rw\partial_r)-2m^2/r^2$. Solve for $u$ with $m=1$. The two components of $J$ have amplitudes $(u'\pm u/r)/2$ on harmonics 0 and 2, each with matrix squared norm factor two. The script uses radial finite volumes with a zero far boundary. A linearized Gaussian is checked against the independent Fourier integral above, and the fixed potential $2\exp[-r^2/(1-r^2)]$ on $r<1$, zero otherwise, is tested at three persistence rates with grid and domain changes. These diagnostics do not establish the asymptotic theorem.
