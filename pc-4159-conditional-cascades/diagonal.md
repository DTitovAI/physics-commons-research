# The common-label diagonal, an endpoint criterion and a stress test

Use [proof.md](proof.md) and the conditional row construction in [fibres.md](fibres.md). The point here is to distinguish the first and second moments on a possibly singular joining.

## The radius gives the first moment

For a typical disorder use the DS law $\lambda_J$ in its separable closed linear span. On support points use the row distance
$$
 d_J(v,w)^2=\int|(v-w)\cdot z|^2\,d\lambda_J(z).
$$
It is a metric there since orthogonality to almost all support vectors implies orthogonality to the span. This metric gives the same measurable structure as the original one by Borel injectivity between standard Borel spaces. It can be computed without Hilbert coordinates using independent extra Gibbs draws. In particular it is preserved under translations and each fixed common tilt, with the measure transported as in the row lemma.

For each positive rational $\epsilon$ the mass of the open row ball of radius $\epsilon$ around the sampled vector is thus constant almost surely by the extremality argument in Step 3 of the proof. Call it $p_\epsilon>0$, positive by separability. At fixed typical disorder the normalized ball kernel
$$
 T_\epsilon(v,dw)=p_\epsilon^{-1}{\bf1}_{d_J(v,w)<\epsilon}\lambda_J(dw)
$$
is stationary and reversible. Its operators converge strongly to the identity in $L^2(\lambda_J)$ as rational $\epsilon\downarrow0$. They are contractions by stationarity, and convergence is uniform on each bounded Lipschitz function of the row metric by its own Lipschitz estimate. Such functions are dense, for instance by approximating indicators of closed sets with functions of distance. This extends to separable Hilbert-valued functions by finite simple approximation.

Apply this to $v\mapsto v$. For independent Gibbs draws linked only by the ball weight, their total overlap is $v\cdot w$ because this experiment is absolutely continuous with respect to the product at every fixed $\epsilon$. The conditional mean given the first vector is $v\cdot T_\epsilon{\rm id}(v)$, tending to $\|v\|^2$ in $L^1$ at typical $J$, and after averaging by boundedness. The mean at every fixed radius is invariant under the joint transformations, so is a deterministic constant by extremality. Thus $\|v\|^2=a$ is deterministic, with no requirement to pick coherent Hilbert coordinates over all disorder samples.

For a shape $X$ let $m_X(J,v)=\int\Gamma(\sigma_X)\,\kappa_{J,v}(d\Gamma)$. The ball-weighted pair experiment and the exact common-label experiment are stationary under translations. Consequently the expected Gibbs overlap for shape $X$ is respectively
$$
 \mathbb E[m_X(J,v)\,T_\epsilon m_X(J,v)]\quad\hbox{and}\quad
 \mathbb E[m_X(J,v)^2].
$$
This follows by stationarity of each summand of the empirical average and bounded convergence. The two expressions agree in the limit by the strong convergence above at fixed $J$ and dominated convergence over $J$. Summing with the positive weights proves $\mathbb E B_{12}=a$. In particular $0\le a\le l$. This passage uses local **means**, before taking the diagonal. It does not pass a second moment of an infinite-window overlap through weak convergence.

## Exact scatter test

In the common-label experiment let $u_{\Gamma,N}$ be the direct sum of the shape feature means $z_\Gamma$ of [fibres.md](fibres.md) in the same cube, multiplied by $\sqrt{a_X}$. Write $W_{S,N}={\rm Cov}_{K_S}(u_{\Gamma,N})$ and $m_{S,N}=\int u_{\Gamma,N}dK_S$, with $S=(J,v)$. These are fluctuations **of the state means** across the conditional metastate. They differ from the mean of the within-state covariances in (F1). All traces are finite since the feature norms are at most one. For independent draws given $S$,
$$
 {\rm Var}(u_{\Gamma,N}\cdot u_{\Delta,N}\mid S)
 ={\rm tr}(W_{S,N}^2)+2m_{S,N}^{\top}W_{S,N}m_{S,N}.
$$
The left side tends in mean to ${\rm Var}(B_{12})$, since the conditional law of the limiting cross matrix is constant by Step 3 and the inner products converge boundedly. The right side is between ${\rm tr}(W^2)$ and ${\rm tr}(W^2)+2\sqrt{{\rm tr}(W^2)}$. Therefore
$$
 B_{12}\text{ is constant}\quad\Longleftrightarrow\quad
      \lim_{N\to\infty}\mathbb E\,{\rm tr}(W_{S,N}^2)=0.        \tag{D}
$$
Each diagonal shape block of $W$ is the shape covariance times $a_X>0$. Its squared Hilbert–Schmidt norm is bounded by that of $W$. Applying the same argument one shape at a time proves that (D) implies constancy for **every** shape. The converse follows by summation. In fact
$\operatorname{Var}(B_{12})\le l^2-a^2$ from the absolute floor bound, so $l=a$ suffices. At a positive-mass label the original DS product equality already holds on its square and gives the same conclusion without an endpoint assumption. In that case the common-label cross law is concentrated at $a$ and (D) holds. All constant cross coordinates are nonnegative by the Gram test on many blocks.

## Why the stronger implication needs an argument

[Read, discussion of (6.21), (7.6) and (7.9)–(7.10)](https://arxiv.org/abs/2406.13071) motivates a single conditional overlap value. I do not infer a product-almost-sure identity on the exact diffuse diagonal. The following stationary example tests that inference in isolation.

Take uniform $(x,y)$ on the two-torus and $T(x,y)=(x+\alpha,y+x)$ modulo one, with irrational $\alpha$. Put $x_i=x+i\alpha$, $y_i=y+ix+\binom i2\alpha$ along its orbit. Take independent spins in each labelled product state with means
$$
              m_i=(\cos(2\pi x_i)+\cos(2\pi y_i))/2 .
$$
The law on states is translation invariant. For independent labels the singleton overlap is $\cos(2\pi(x-x'))/8$ almost surely. At a common $x$ it is $(1+\cos(2\pi(y-y')))/8$. Indeed the cross terms and the sum of the two quadratic phases vanish by irrational polynomial averaging. For the difference of the two $y$ phases the quadratic terms cancel, leaving slope $x-x'$, which vanishes on the diagonal. For the averaging fact, the linear case is a geometric sum and the quadratic case follows by averaging a fixed number of shifts, applying Cauchy–Schwarz, then sending that number to infinity since every nonzero fixed shift difference has irrational linear frequency.

This example also works with **all** shapes. The cluster mean is a trigonometric polynomial in $(x_i,y_i)$ by the product construction. In a product of two Fourier modes with indices $(p,q),(p',q')$ the quadratic coefficient is $(q+q')\alpha/2$. If it vanishes, the linear frequency is $(p+p')\alpha+q(x-x')$. For independent labels only $q=q'=0$, $p'=-p$ survive almost surely. Thus the product kernel depends only on $x-x'$ and is a sum of nonnegative Fourier weights. The singleton term gives positive weight at frequency one, so the total row identifies $x$ exactly and forgets $y$. In the common-label experiment the singleton cross variance is $1/128$. No weak diagonal passage using just the ordinary product kernel and stationarity can justify zero variance.

This is **not** an Ising spin-glass counterexample. There is no common DLR specification or disorder-shift covariance in this example. It leaves open whether those hypotheses force (D) when $a<l$ and the DS law is diffuse.
