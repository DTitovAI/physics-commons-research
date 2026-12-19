# Sharp three-quadrature entropy on the full finite-entropy domain

Denis Titov · Physics Commons PC-14450

## 1. Result and prior work

For $Qf(x)=xf(x)$ and $P=-i\,d/dx$, put $R=-Q-P$. If all three measurement densities of a density operator have finite real differential entropies (Lebesgue integrals, natural logarithms), then
$$
 h(Q)+h(P)+h(R)\ \ge\ \frac32\log\frac{2\pi e}{\sqrt3}. \tag{1}
$$
The minimum is attained precisely by the displaced pure Gaussian with covariance
$$
 \Gamma=\frac1{\sqrt3}\begin{pmatrix}1&-1/2\\-1/2&1\end{pmatrix}.
$$
There is no moment, input entropy or regularity hypothesis.

The conjecture is in [Kechrimparis and Weigert, Section VI](https://arxiv.org/abs/1407.0083). The central antecedent is **[P. Lian, version 1, Theorems 1.1 and 4.5, Proposition 4.6 and Section 6.1](https://hexagonmath.org/abs/2612.01035)**. Lian proves the sharp bound and equality cases for finite mean oscillator energy using a stochastic entropy identity and a Bargmann argument. We use that insight. Our main step is a simultaneous entropy approximation which removes the energy assumption. The lower bound alone follows at once from Section 2 and Lian's finite-energy result. For uniqueness at infinite energy we retain a positive-time remainder and pass to a one-sided limit. A [direct Gaussian integral calculation](gaussian.md) supplies the needed finite-dimensional identity without a stochastic equation. No priority is claimed for the constant or the finite-energy inequality.

## 2. Simultaneous approximation without a tail condition

Let $H=(Q^2+P^2)/2=N+1/2$, $N$ the oscillator number operator. For $\epsilon>0$ filter the input by $T_\epsilon=e^{-\epsilon H}$ on both sides and normalize:
$$
 \rho_\epsilon=\frac{T_\epsilon\rho T_\epsilon}{Z_\epsilon},\qquad
 Z_\epsilon=\operatorname{Tr}(\rho T_\epsilon^2)\longrightarrow1 .
$$
This has finite energy because $H e^{-2\epsilon H}$ is bounded. For **every** linear quadrature with finite entropy, its measured entropy converges to the original one. The same sequence works for them all.

Indeed write $U_\theta=e^{-i\theta N}$, $X_\theta=U_\theta^*QU_\theta=Q\cos\theta+P\sin\theta$. The identities follow from the Hermite basis or the oscillator commutation relations. For a spectral decomposition with weights $a_i$ and unit vectors $f_i$, form the vector-valued amplitude $g(x)=(\sqrt{a_i}U_\theta f_i(x))_i$. Its squared norm is the measured density. The unnormalized filtered amplitude is $T_\epsilon g$ componentwise because of commutation. A fixed rescaling of an observable by $s\ne0$ adds $\log|s|$ to the entropy, so unit directions suffice.

The Mehler kernel of $T_\epsilon$ is
$$
 K_\epsilon(x,y)=(2\pi\sinh\epsilon)^{-1/2}
 \exp\left(-\frac{(x^2+y^2)\cosh\epsilon-2xy}{2\sinh\epsilon}\right).
$$
This formula can also be checked by the heat equation $\partial_\epsilon K=(\partial_x^2-x^2)K/2$ and the initial Gaussian approximate identity, first on Schwartz functions. It is positive and symmetric. Its row and column integrals are $(\cosh\epsilon)^{-1/2}\exp(-x^2\tanh\epsilon/2)$ in the corresponding variable, at most one.

Use the function of **amplitude**
$$
 \Phi(s)=s^2(2+|\log s|),\qquad s>0,\quad \Phi(0)=0 .
$$
It is increasing and convex. Below one its second derivative is $1-2\log s$, above one it is $7+2\log s$, and the derivative jumps upwards from 3 to 5. Finiteness of $\int\Phi(\|g\|)$ is exactly finiteness of both entropy tails for an $L^2$ amplitude. Jensen, filling any missing row mass with a zero vector, followed by column integration gives
$$
 \int\Phi(\|T_\epsilon g\|)\le\int\Phi(\|g\|).
$$
Strong $L^2$ convergence gives almost everywhere convergence along a subsequence of every sequence tending to zero. On such a subsequence Fatou gives the reverse inequality for the lower limit. Consequently the nonnegative control functions converge in $L^1$ by convergence of their integrals and the minimum identity for absolute differences. Since $|s^2\log s^2|\le2\Phi(s)$, their signed entropy integrands converge in $L^1$ too. For instance apply Fatou to the sum of the two dominating functions minus the absolute difference of integrands. This subsequence argument gives the full limit. Normalization replaces an unnormalized entropy $h$ by $h/Z_\epsilon+\log Z_\epsilon$.

In particular the entire argument up to the **inequality** in (1) can stop here when using Lian's theorem. This procedure also transfers any finite real weighted quadrature entropy lower bound from finite energy to the joint finite-entropy domain. Trace norm convergence by itself would not justify this step.

## 3. The symmetric frame and a remainder

Set $s=\sqrt{2/\sqrt3}$. The canonical pair $(Q/s,(2P+Q)/(s\sqrt3))$ obeys the standard commutation relation and is unitarily equivalent to $(Q,P)$ by a dilation and a quadratic phase. More explicitly for $D_a f(x)=\sqrt a f(ax)$ and $C_b f(x)=e^{ibx^2/2}f(x)$, conjugation by $D_s C_{1/2}$ in the order $U^*(Q,P)U$ gives this pair. Thus the three original observables are $s$ times the quadratures at
$$
 \Theta=\{0,2\pi/3,4\pi/3\}
$$
in these coordinates. The unitary change is valid for all inputs at the level of spectral measures. We now work in the transformed coordinates. Their three unit vectors have sum of outer products $3I/2$.

Use the unitary Bargmann map taking normalized Hermite functions to $w^n/\sqrt{n!}$ in entire functions with norm squared $\int |F(w)|^2d\mu(w)$, $d\mu(w)=\pi^{-1}e^{-|w|^2}d^2w$. This convention follows directly by integrating monomials. Write $F$ for the image of a normalized pure state $f$. For $t>0$ put $a_t=e^{-t/2}$, $v_t=1-e^{-t}$, and let $d\mu_v(z)=(\pi v)^{-1}e^{-|z|^2/v}d^2z$. In Bargmann coordinates define
$$
 g_{t,z}(w)=F(a_t w+z),\quad q_{t,z}=\|g_{t,z}\|^2,\quad u_{t,z}=g_{t,z}/\sqrt{q_{t,z}} .
$$
We identify a vector and its Bargmann image when taking moments. For any unit vector $u$ with all oscillator moments set
$$
 W(u)=\sum_{\theta\in\Theta}
 \frac{\operatorname{Cov}_u(X_\theta,X_{\theta+\pi/2})^2}
      {\operatorname{Var}_u X_\theta},
$$
with symmetrized covariances. Denominators are positive, since no position quadrature has a normalized eigenvector. We claim
$$
 \sum_{\theta\in\Theta} h_f(X_\theta)-\tfrac32\log(\pi e)
 \ \ge\ \int_0^\infty\int_{\mathbb C} q_{t,z} W(u_{t,z})\,d\mu_{v_t}(z)\,dt. \tag{2}
$$

For finite Hermite sums this follows by the [Gaussian computation](gaussian.md). Here are the two limit arguments in detail.

* Every unit vector with the three finite entropies admits normalized finite Hermite approximants converging in $L^2$ with all three entropies convergent. First use Section 2. For each fixed filtered vector truncate in the Hermite basis and normalize. This gives convergence in the form norm of $H$, also after rotation. For the corresponding wavefunctions $u$, the suprema of $\|u\|_\infty^2$ and $\int x^2|u|^2$ are bounded along this fixed truncation sequence, by $\|u\|_\infty^2\le 2\|u\|_2\|u'\|_2$ and form convergence. For $p=|u|^2$ the small-density entropy satisfies $-p\log p\le p\log(1+x^2)+1/[e(1+x^2)]$. The large-density part is bounded by a constant times $p$. Thus the tails vanish uniformly, and on compact intervals bounded densities and $L^1$ convergence of densities imply convergence of the integrals. Select a diagonal sequence, without any uniform form bound as the filter goes away.
* For each fixed $t>0,z$, composition maps $L^2$ continuously into all graph norms of $N$. Indeed $|F(w)|\le\|F\|e^{|w|^2/2}$ by the series, so the Gaussian integral bound holds even with $a_t$ replaced by any slightly larger number below one. Returning to $a_t$ multiplies the Hermite coefficients by a geometric factor. These bounds hold locally uniformly in $(t,z)$ and imply continuity and holomorphic dependence on $z$ by polynomial approximation. Also $q_{t,z}>0$ since the affine map is onto. The right integrand therefore converges pointwise, and Fatou gives (2).

This proof needs only the inequality in (2). It makes no assertion that the full dissipation identity continues without loss for infinite energy.

## 4. Equality and mixed inputs

If equality holds, the continuous nonnegative integrand in (2) vanishes for every $t>0,z$. For each conditional state the angle zero gives zero cross covariance. The angle $2\pi/3$ then forces equal position and momentum variances by rotating the covariance matrix. With $a=(Q+iP)/\sqrt2$ this says
$$
 \langle a^2\rangle_{u_{t,z}}-\langle a\rangle_{u_{t,z}}^2=0 .
$$
For clarity we spell out the positive-time rigidity argument adapted from Lian's Proposition 4.6. As $a=\partial_w$, $\partial_z g_{t,z}=a_t^{-1}a g_{t,z}$. With Wirtinger derivatives,
$$
 \partial_z^2\log q_{t,z}
  =a_t^{-2}\big(\langle a^2\rangle_{u_{t,z}}-\langle a\rangle_{u_{t,z}}^2\big)=0 .
$$
Thus the real function $\log q_{t,z}$ has zero mixed real derivative and equal second real derivatives. It is a real linear combination of $1,\Re z,\Im z,|z|^2$. As $t\to\infty$, $q_{t,z}\to|F(z)|^2$ locally uniformly by the evaluation bound and Gaussian domination for $a_t\le1/2$. On a closed disk with interior where $F$ has no zeros, the logs converge uniformly as well. The same finite-dimensional span is closed there, and harmonicity of $\log |F|^2$ eliminates the quadratic term. Dividing $F$ by a suitable exponential of a linear function gives constant modulus on the disk. The identity theorem now yields $F(z)=C e^{\lambda z}$ everywhere. These normalized vectors are exactly the coherent states (also immediate by solving $af=\lambda f$). Conversely their quadrature entropies are each $\log(\pi e)/2$.

For a mixed state, finite partial spectral mixtures after normalization have densities bounded by twice the full densities once the included weight exceeds one half. Their entropies converge by dominated convergence, using $\Phi(\sqrt2 s)\le C\Phi(s)$. Each positive-weight component separately has finite entropies by the same observation with its own constant. Concavity gives the lower bound for finite mixtures and then for the limit. At equality separate any one positive spectral term from the residual normalized state. Both have finite entropies, so both must minimize when their weights are nonzero. Every positive-weight eigenvector would therefore be coherent. No two coherent states are orthogonal, as is seen by summing their Bargmann series. Thus the rank is one.

Returning to the original coordinates adds $3\log s$ and transforms the covariance $I/2$ into $\Gamma$. This proves (1), its sharpness and its equality statement on the requested domain.
