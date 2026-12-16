# A pressure limit for covariant metastates and the overlap law in PC-4160

Denis Titov · Independent researcher

## Statement and scope

Use the positive-temperature short-range mixed Ising model of [PC-4160](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4160) in the setting of [Read, Secs. II, IV B, V C and VI C](https://arxiv.org/abs/2406.13071). Write $\nu$ for the translation-invariant product disorder law, $\kappa_J$ for the metastate and $\mathbb P(dJ,d\Gamma)=\nu(dJ)\kappa_J(d\Gamma)$. We use translation covariance and covariance under **every finite coupling change**, and extremality in this class. The couplings have summable first absolute moments per site and each finite nonempty spin cluster has a nondegenerate independent Gaussian component in its coupling. In particular finite shifts of the disorder law are equivalent to it. The temperature is fixed, with $0<\beta<\infty$.

Let $a_X>0$ sum to one on a countable list of finite nonempty shapes up to translation. A different finite sum is absorbed by rescaling the overlap. Draw $\Gamma$ once and then draw pure labels independently from $w_\Gamma$. Write $R_{ij}$ for the total cluster overlap of distinct draws, including coincidences of the labels. Let $\mu$ be the law of $R_{12}$ after averaging $\mathbb P$ and the draws.

**Claim.** For almost every disorder, sampling one state from the metastate and then the pure labels gives the limiting Ruelle probability cascade array specified by $\mu$. Almost every individual state has ultrametric overlaps almost surely. This covers Type II with infinitely many overlap values and Type III. The distribution of the array is asserted after the Gibbs-state draw. Its law conditional on an individual $\Gamma$ can be random as $\Gamma$ varies. Only off-diagonal entries are at issue. We make no assertion that either type is realized, nor a classification of joint samples across several Gibbs states.

A [second derivation](windows.md) uses two different windows and a resampling check on the invariant limit.

The new step proposed here is to obtain all Ghirlanda–Guerra identities by showing that a conditional pressure rate is invariant under finite coupling changes. We do not assume ergodicity of any Gaussian reweighting dynamics. Compare [Arguin, Theorem 1.7](https://arxiv.org/abs/0712.2338), which uses quasi-stationarity and ergodicity for competing particles, and Read's discussion of the distinction in V B 5.

## 1. A stationary observable under arbitrary finite tilts

For a configuration $\sigma$ write $\sigma_X=\prod_{i\in X}\sigma_i$. Use growing centered lattice cubes $B_N$ and the kernels
$$
 D_N(\sigma,\tau)=\sum_{X\text{ among first }N} b_{X,N}
 \frac{1}{|B_N|}\sum_{x\in B_N}\sigma_{x+X}\tau_{x+X},
 \qquad b_{X,N}=a_X/\sum_{Y\text{ among first }N}a_Y .
$$
They are finite Gram kernels with diagonal exactly one. Under $\mathbb P$ and iid replicas from $\Gamma$, they converge almost surely and in all finite $L^r$ to the required off-diagonal $R$. Here are details of the identification.

* Realize each replica by first sampling its pure label $\Psi_i$, then the spin sample in that state. The joint process is stationary by covariance and uniqueness of the extremal decomposition. For each fixed shape the cube averages of configuration products and of products of pure-state expectations both converge by the pointwise lattice ergodic theorem. No ergodicity of this joint process is needed.
* Given the labels, the conditional mean of the first average is the second. Its mean conditional variance tends to zero. Indeed the absolute covariance for sites of translation $x,y$ is bounded by the sum for the two labels of $|\Psi_i(\sigma_{x+X}\sigma_{y+X})-\Psi_i(\sigma_{x+X})\Psi_i(\sigma_{y+X})|$. After expectation these depend only on $y-x$ and vanish at infinity. For a pure Gibbs measure the exterior conditional expectation of a fixed bounded local observable converges in $L^1$ to its mean by tail triviality and the reverse martingale theorem. This bounds covariance uniformly with all bounded distant observables of norm at most one. Apply dominated convergence, then average the displacements. Thus the two almost sure limits agree. Summability handles truncation in the list of shapes.

Use $D=\lim D_N$ off the exceptional set, assigning zero on failure of convergence. This function is translation invariant, by the boundary-to-volume ratio, even as a choice of version. Set $A(\Gamma)$ equal to the **conditional probability law** of the whole off-diagonal array of these $D$'s for iid spins from $\Gamma$. It is a measurable function with values in the compact metrizable space $\mathcal A$ of probabilities on $[-1,1]^{\{i<j\}}$ with weak topology. Write $\pi$ for its distribution under $\mathbb P$. The law of $A$ under $\kappa_J$ alone equals $\pi$ for almost every $J$. Indeed each continuous test averaged over $\kappa_J$ is translation invariant in $J$. The product disorder is ergodic by independence of sufficiently separated translates of cylinder events. Use a countable determining family.

The local stability premise and the quenched overlap comparison follow the method of [Arguin and Damron, Theorems 3.2 and 4.1](https://arxiv.org/abs/1010.2677). Here the availability of every finite cluster permits the following version. For every deterministic finite-coordinate real function $h$, put $\Gamma^h=e^h\Gamma/\Gamma(e^h)$. Its finite Walsh expansion, apart from a constant, is $\beta\sum_X\Delta J_X\sigma_X$ in the convention with a negative sign in the Hamiltonian. By covariance the law of $\Gamma^h$ under $\kappa_J$ is $\kappa_{J+\Delta J}$. Equivalence of the shifted disorder laws therefore gives
$$
             A(\Gamma^h)\ \stackrel{\rm law}{=}\ A(\Gamma)
                 \quad\text{under }\mathbb P. \tag{1}
$$
The full joint law after shifting $J$ is only required to be equivalent. For an independent random finite $h$ use Fubini. There is no common exceptional-set requirement for uncountably many shifts. No lower bound uniform in the cluster size on the coupling variances is needed.

## 2. The conditional pressure and its recursion

Fix any integer $p\ge1$. For each $N$ independently of the state use a centered finite Gaussian polynomial $H_N$ with covariance $C_N=D_N^p$. For instance, dot independent standard normals into the $p$-fold tensor power of the feature vector for $D_N$. Repeated sites in a monomial cancel in pairs. Constants are allowed. For $t\ge0$ let
$$
 Z_N(t)=\Gamma(e^{\sqrt t H_N}),\qquad
 F_{N,t}(\Gamma)=\mathbb E_H\log Z_N(t),\qquad
 Q_N f(\Gamma)=\mathbb E_H f(A(\Gamma^{H_N})).
$$
The superscript on $\Gamma$ denotes a tilt, independently of $N$ in the definition of the array observable $A$. By (1) and Jensen,
$$
 \|Q_N f\|_{L^2(\mathbb P)}\le\|f\|_{L^2(\pi)},\qquad
 0\le F_{N,t}\le t/2.
$$
The pressure bounds follow from Jensen inside and outside the logarithm and $C_N(\sigma,\sigma)=1$.

**Limit lemma.** For each fixed $t$, $F_{N,t}\to F_t(A(\Gamma))$ in $L^2(\mathbb P)$. For $f\in L^2(\pi)$, $Q_N f\to (P f)(A(\Gamma))$ in the same space for a single linear contraction $P$ preserving the integral.

To see this, first replace $Z$ by the sample average of $M$ iid weights from $\Gamma$ given the field. Its mean square error averaged over fields is at most $e^{2t}/M$ uniformly in $\Gamma,N$. Both $Z$ and its sample mean have inverse second moments at most $e^{2t}$ by Jensen. Since $|\log x-\log y|\le |x-y|(x^{-1}+y^{-1})$, the averaged logs differ by at most $2e^{2t}/\sqrt M$. For fixed $M$ the conditional Gaussian average of the sample log depends continuously on the $M$-replica covariance matrix, including singular matrices, by the continuous square root and Gaussian domination. Off-diagonal entries converge to $D^p$, while every diagonal stays one. Bounded convergence after spin sampling gives a limit depending only on $A$. Taking $M\to\infty$ proves the pressure assertion.

For the transition, take $f(A)=\int \phi\,dA$ for a continuous cylinder test on $r$ replicas, $|\phi|\le1$. Estimate its tilted value at fixed field by a ratio using $M$ independent **tuples** of $r$ replicas. The denominator averages $W=\exp(\sum_{i=1}^r H_N(\sigma_i))$ and the numerator averages $W\phi$. Write their estimates as $\widehat B,\widehat U$ and conditional means as $B,U$. Since $|\widehat U|\le\widehat B$,
$$
 |\widehat U/\widehat B-U/B|
 \le (|\widehat U-U|+|\widehat B-B|)/B.
$$
Each mean square error averaged over the field is at most $e^{2r^2}/M$, and $\mathbb E_H B^{-2}\le e^{2r^2}$. This gives uniform error $2e^{2r^2}/\sqrt M$ after averaging. The bounded empirical ratio has the same fixed-$M$ Gaussian limit argument, now on $Mr$ replicas with the exact $\phi$ values retained. All bounded convergences here can be conditional on almost every $\Gamma$, then in $L^2(\mathbb P)$.

Products of the indicated tests equal single tests on disjoint blocks on the range of $A(\Gamma)$, also for every tilted state, by conditional independence. Their algebra separates laws on $\mathcal A$ and contains constants. Stone–Weierstrass and the contraction bound give the assertion for $L^2(\pi)$, with preservation of the integral by (1). This argument constructs only the required operator on laws. It avoids assuming a pointwise Gaussian field on uncountably many pure labels.

Concatenate a unit-variance tilt and an independent variance-$t$ tilt at **the same finite window**. The log normalizers add and the fields add in law, so
$$
 F_{N,t+1}(\Gamma)= F_{N,1}(\Gamma)+
       \mathbb E_H F_{N,t}(\Gamma^{H_N}).
$$
For the next limit one needs the pressure error at the *tilted* state. Here is the needed estimate. For any nonnegative $g$ of $M$ configurations independent of the field given $\Gamma$, one has
$$
 \mathbb E_H(\Gamma^{\sqrt s H_N})^{\otimes M}(g)
       \le e^{2sM^2}\Gamma^{\otimes M}(g). \tag{2}
$$
Indeed $Z_N(s)\ge e^{\sqrt s\,\Gamma H_N}$. The numerator exponent after this replacement involves a sum of $M$ feature vectors minus $M$ times their mean, with norm at most $2M$. Integrate the Gaussian.

Approximate $F_{N,t}$ as above by the averaged sample log for fixed $M$, and let $f_{M,t}(A)$ be the same sample functional with limiting off-diagonal covariances and diagonal one. Define it arbitrarily on invalid matrices. The difference of the two sample functionals in absolute value is bounded by the spin expectation of a bounded $M$-replica covariance error tending to zero in annealed mean. Apply (2) with $s=1$ to that error for the tilted state. The averaged log for either covariance lies in $[0,t/2]$ by Jensen, so this also controls convergence in mean square. Meanwhile $\|f_{M,t}-F_t\|_{L^2(\pi)}\le 2e^{2t}/\sqrt M$, which transfers to the tilted array by (1). The finite-$N$ sample error is already uniform in the state. First send $N$ to infinity at fixed $M,t$, then $M$ to infinity. In particular there is no use of a Radon–Nikodym bound on an increasing set of disorder coordinates.

We conclude in $L^2(\pi)$ that
$$
             F_{t+1}=F_1+P F_t,\qquad
             F_m/m=m^{-1}\sum_{j=0}^{m-1}P^jF_1
                 \quad(m=1,2,\ldots).                 \tag{3}
$$

## 3. Why the pressure rate is deterministic

By the mean ergodic theorem for a Hilbert-space contraction, (3) converges in $L^2(\pi)$ to some $V$. Indeed the fixed spaces of $P$ and $P^*$ coincide by the contraction bound and Cauchy–Schwarz. On the closure of the range of $I-P$ the averages go to zero by telescoping and contraction. This proves convergence even if the fixed space is large.

For a fixed finite $h$ we have at every $N,m$
$$
 |F_{N,m}(\Gamma^h)-F_{N,m}(\Gamma)|\le \sup h-\inf h .
$$
This is the bound on a log ratio from the two normalizations of $e^h$. The transformed pair $(J+\Delta J,\Gamma^h)$ has law equivalent to $\mathbb P$ for **fixed** $h$. Hence the fixed-$m$ pressure limit in probability transfers and the same inequality holds with $F_m(A(\cdot))$. Divide by $m$ and take the limit, using (1), to get $V(A(\Gamma^h))=V(A(\Gamma))$ almost surely. Translation invariance holds already for $A$.

For clarity, a threshold event of $V(A(\Gamma))$ therefore has constant conditional probability under $\kappa_J$ by translation ergodicity of $\nu$. If this probability were in $(0,1)$, conditioning $\kappa_J$ on that event or its complement would produce two translation- and coupling-covariant metastates with the same disorder marginal. For each shift this follows by the preceding invariance modulo null sets. In the conditional resampling formulation it follows by integrating finite shifts, using the positive finite-dimensional densities and Fubini, as in Read IV B. This contradicts indecomposability. Thus $V$ is constant. This is the only use of extremality.

Write $\mu_p=\int x^p\,d\mu(x)$. Its relation to the constant is
$$
                        V=\mathbb E F_1=(1-\mu_p)/2=:c.       \tag{4}
$$
In fact let $\langle\cdot\rangle_{N,s}$ denote iid sampling in $\Gamma^{\sqrt s H_N}$. Finite Gaussian integration by parts gives for $s>0$
$$
 \frac d{ds}\mathbb E F_{N,s}
       =\tfrac12(1-\mathbb E\langle C_N(\sigma_1,\sigma_2)\rangle_{N,s}).
$$
This derivative is bounded by one, and the pressure vanishes at zero. Replace $C_N$ by $D^p$ at fixed $s$ using (2) for two replicas, then (1). Integrating to one gives (4) by dominated convergence and (3). Here and below $\mathbb E$ includes disorder, Gibbs-state choice and any outside Gaussian randomness.

## 4. Full identities without a moving-temperature assumption

Let $m$ tend to infinity over positive integers, **after** the window limit. Put $Y=H_N(\sigma)/\sqrt m$. Under the variance-$m$ tilted sample we claim
$$
 \lim_{m\to\infty}\limsup_{N\to\infty}
 \mathbb E\langle |Y-2c|\rangle_{N,m}=0 .                 \tag{5}
$$
For fixed real $a>0$ the conditional Gaussian variance of $\log Z_N(a^2m)$ is at most $a^2m$ by the Gaussian Poincaré inequality, since its gradient is $a\sqrt m$ times an average of unit vectors. By (3)–(4), $\log Z_N(a^2m)/m$ converges to $a^2c$ in the iterated mean-square sense. To see this also at nonintegral variances, for $u\ge0$ the function $F_{N,u}$ is nondecreasing and 1-Lipschitz by the same integration by parts at fixed $\Gamma$. One can use $\lfloor a^2m\rfloor$ for its mean. The variance bound applies without rounding.

Take $0<\delta<1$. Write $L_a=\log Z_N(a^2m)/m$ for the *same* field. By exponential Jensen applied to both signs and $e^{|x|}\le e^x+e^{-x}$,
$$
 \langle |Y-2c|\rangle_{N,m}\le
 \frac{\log 2}{m\delta}+
 \frac1\delta\max_{\pm}\{L_{1\pm\delta}-L_1\mp2c\delta\}.
$$
The limiting bound in mean is $c\delta$. Sending $\delta$ to zero proves (5).

Take a bounded measurable test $f$ of the first $r\ge2$ replicas' **limiting** overlaps. Its spin function is independent of the Gaussian coefficients. Finite-dimensional integration by parts gives exactly
$$
 \mathbb E\langle fY_1\rangle_{N,m}
  =\mathbb E\left\langle f\left(1+\sum_{j=2}^r C_N(\sigma_1,\sigma_j)
              -r C_N(\sigma_1,\sigma_{r+1})\right)\right\rangle_{N,m}.
$$
At fixed $m$ use (2) for $r+1$ replicas to replace the off-diagonal terms by $D^p$ in the limit. Use (1) to remove the tilt on the resulting array functions and on $f$. Then (5) identifies the left side in the iterated limit as $(1-\mu_p)\mathbb E\langle f\rangle$, where brackets without subscripts now denote unperturbed replicas. Rearrangement yields
$$
 r\,\mathbb E\langle f R_{1,r+1}^p\rangle
  =\mu_p\,\mathbb E\langle f\rangle+
             \sum_{j=2}^r\mathbb E\langle fR_{1j}^p\rangle .       \tag{6}
$$
There is no requirement that the moment $\mu_p$ be positive. The constant test in the last argument is automatic, and every positive integer power was available. Polynomial approximation and uniqueness of finite signed measures on $[-1,1]$ give the full Ghirlanda–Guerra identities for bounded measurable functions in the last argument.

## 5. Identifying the law

The assumed Dovbysh–Sudakov representation supplies the random probability on the Hilbert ball with these off-diagonal inner products. Equivalently, the finite Gram limits give a weakly exchangeable positive semidefinite array with diagonal one and the diagonal correction can be ignored for these identities. 
We check the Hilbert diagonal explicitly, since a test of the full Gram matrix can include it. Put $q_*=\sup\operatorname{supp}\mu$. For any $x<q_*$ the conditional probability of $R_{1,r+1}>x$ given the off-diagonal array of the first $r$ replicas is at least $\mu((x,1])/r$ by (6). The product of the conditional avoidance bounds from $r=2$ onward is zero by the harmonic series. Hence almost surely $\sup_{j>1}R_{1j}=q_*$ by a countable choice of $x$ and the definition of the endpoint. Conditional on the directing measure and the first vector $v$, the other draws almost surely come arbitrarily close to $v$ since $v$ lies in the support in a separable Hilbert space. Thus $\|v\|^2\le q_*$ and $q_*\ge0$. This holds for every sampled vector simultaneously. Now $q_*=\sup_{j>1}R_{1j}\le\|v\|\sqrt{q_*}$, forcing equality of all squared norms to $q_*$, also when it is zero. The tests in (6) thus suffice even if the diagonal of the Hilbert Gram matrix is included. The unit configuration diagonal used earlier was essential for the Gaussian calculation.

Apply [Panchenko, Theorem 1](https://arxiv.org/abs/1112.1003) to (6). This gives ultrametricity. Fubini gives its almost sure version within a sampled state.

Here are details of the passage to cascades, including possible atoms. At a threshold $u$ partition replicas by $R_{ij}\ge u$, with each index related to itself. This is an equivalence by ultrametricity. For a block of size $s$ among $r$ replicas, (6) gives the conditional probability of joining it as $(s-m_u)/r$ with $m_u=\mu([-1,u))$. For $r=1$ use the definition of $\mu$. If $u<0$ and $m_u>0$, there is positive probability to start with arbitrarily many singleton blocks, since at each such step the probability to start another is $m_u$. Their Gram sum is at most $r+r(r-1)u$, negative for large $r$. Thus the law is nonnegative.

Round overlaps down on a mesh of $[0,1]$ including one. This preserves the identities and ultrametricity. The rounded array is positive semidefinite with unit diagonal by its decomposition into positive increments times block indicator matrices, with any unused diagonal filled separately. For successive nontrivial thresholds with parameters $0<m_1<\cdots<m_k<1$, set $m_0=0$ and take the root block to have size $r$. Inside a parent of size $s$ at level $j-1$ the next draw joins an existing child of size $b$ or forms a new child among $h$ current children with respective conditional probabilities
$$
             \frac{b-m_j}{s-m_{j-1}},\qquad
             \frac{h m_j-m_{j-1}}{s-m_{j-1}}.             \tag{7}
$$
These follow by division and subtraction of the block probabilities. Empty levels with identical partitions can be suppressed. The single-value case is deterministic. The nested choices specify all finite arrays.

For completeness, (7) is the finite Ruelle cascade rule. Give each node at step $j$ independent Poisson child multipliers of intensity $m_j x^{-1-m_j}\,dx$, multiply along branches and normalize leaf masses at the root. At a split put $b_0=m_j$ and $a=m_{j-1}$. Mark a point $x$ with the total mass $S$ and normalized shape of its independent descendant subtree, taking $S=1$ at the bottom. The change $y=xS$ leaves an intensity proportional to $y^{-1-b_0}\,dy$ and independent marks biased by $S^{b_0}$. The moment is finite because the next exponent is larger. Induct upwards, using that the sum $T$ of such Poisson points has Laplace transform $\exp(-C t^{b_0})$ and moments of orders below $b_0$ for positive orders. These facts follow by the Poisson Laplace functional and integrating $1-\mathbb E e^{-tT}$ against $t^{-1-a}dt$ for $0<a<b_0$.

Thus at the current node the child masses are normalized Poisson points biased by $T^a$, independently of their descendant shapes. For a specified partition of $s$ labels into $h$ blocks of sizes $s_i$, the probability is
$$
 \frac{ \prod_{\ell=1}^{h-1}(\ell b_0-a)}
      { \prod_{\ell=1}^{s-1}(\ell-a)}
        \prod_{i=1}^h\prod_{\ell=1}^{s_i-1}(\ell-b_0).
$$
Indeed integrate $T^{a-s}\sum_{\rm distinct}\prod_i y_i^{s_i}$ using the gamma integral for $T^{-(s-a)}$ and the Poisson factorial moment formula. For intensity $c_0y^{-1-b_0}dy$, the resulting expression before division by $\mathbb E T^a$ is
$$
 \frac{c_0^h\prod_i\Gamma(s_i-b_0)}{\Gamma(s-a)}
 \frac{\Gamma(h-a/b_0)}{b_0 C^{h-a/b_0}},\qquad
 C=c_0\Gamma(1-b_0)/b_0 .
$$
Divide by the same expression at $h=s=1$. Ratios for one more label give (7), recursively. Compare also [Panchenko, discussion after (2.33)](https://arxiv.org/abs/1112.4409).

Every finite array changes by at most the mesh in sup norm. Thus its law is the limit of the specified finite cascade laws even for continuous or singular overlap distributions. By Section 1 the same sampled law holds conditionally on almost every disorder. This proves the stated conclusion in the sense asked on the card.
