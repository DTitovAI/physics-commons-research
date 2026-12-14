# Range of the short pulse, with an exact finite-dimensional version

We work in the real solenoidal subspace $H^s_\sigma(\mathbb R^3)$, $s\ge0$. Fix the direction of the missing component to be $e_3$, without loss by rotation.

**Theorem.** For every $v\in H^s_\sigma$, every $\delta>0$ and every $2<q\le\infty$, at **each** sufficiently small prescribed positive time $T$ there are smooth compactly supported initial velocities $a$ with
$$
 \nabla\cdot a=0,\quad a_3=0,\quad
 \|a\|_{\dot B^{-1}_{\infty,q}}<\delta,\qquad
 \|u_a(T)-v\|_{H^s}<\delta .                                   \tag{7}
$$
The unforced unit-viscosity strong solutions exist up to that time. Given any fixed continuous linear map $D:H^s_\sigma\to\mathbb R^d$, one may simultaneously require $D u_a(T)=D v$ exactly. The data may depend on $T$. This is a reachability statement with no uniform bound on the two horizontal components in the critical Sobolev space.

### 1. A dense cone

The finite sums of the $Q(h)$ of [Lemma 1](pulse.md) are dense in $H^s_\sigma$. They form a convex cone, since positive scalar coefficients can be absorbed by square roots. If the closure were proper, separation would give a nonzero real solenoidal $W\in H^{-s}$ with $\langle W,Q(h)\rangle\ge0$ for all such $h$. We can take it solenoidal by projection. The inequality extends to all smooth compactly supported horizontal solenoidal tests by smooth Fourier truncation of increasing radii and continuity of products of Schwartz functions. Since $W$ is solenoidal this says
$$
 \langle \mathrm{sym}\,\nabla_h W_h,h\otimes h\rangle\ge0 .
$$
Fix any horizontal unit vector $b$, a horizontal unit vector $k$ with $k^\perp=b$, and any real compactly supported smooth scalar $\theta$ on three-space. Take the horizontal rotated gradients of the two functions
$$
 M^{-1}\theta\cos(M k\cdot x_h),\qquad M^{-1}\theta\sin(M k\cdot x_h).
$$
The sum of their tensor squares is identically $\theta^2 b\otimes b + M^{-2}\nabla_h^\perp\theta\otimes\nabla_h^\perp\theta$. Hence $\partial_b(W\cdot b)$ pairs nonnegatively with every $\theta^2$. Convolve with a smooth approximate identity consisting of squares of real test functions. The mollified component along $b$ is nondecreasing on every such line. It vanishes at both ends: the mollified Fourier transform belongs to $L^1$ by weighted Cauchy–Schwarz. Therefore both horizontal components vanish (take the two coordinate directions). Finally $\partial_3 W_3=0$ and an $H^{-s}$ distribution with Fourier support on a plane vanishes. This contradicts separation. The argument also gives density using **only** smooth Fourier truncations of those rotated gradients.

### 2. Making the input small in a weak critical norm

Use a homogeneous dyadic annulus decomposition, with norm the $\ell^q$ norm of $2^{-k}\|\Delta_k a\|_\infty$. For a selected finite sum, replace each envelope by $J$ copies divided by $\sqrt J$. This leaves its target unchanged. Assign each copy a distinct $m_j$, taken from a geometric sequence of powers of two with a sufficiently large fixed ratio. For $N$ sufficiently large each modulated pair meets at most a fixed number of dyadic annuli, no two pairs meeting a common annulus. The convolution kernels of the dyadic cutoffs have bounded $L^1$ norms, and $2^k$ is comparable to $Nm_j$ there. Thus the weak norm of the entire input is at most
$$
 C J^{1/q-1/2}\left(\sum_i\|h_i\|_\infty^q\right)^{1/q}
$$
using the original list and the usual maximum for infinity. First enlarge $J$ so the bound is below $\delta/2$, and only then enlarge $N$. This procedure does not require any of the constants in Lemma 1 to be uniform in $J$. In particular it makes no assertion at $q=2$ or in $BMO^{-1}$.

### 3. Upgrading the terminal norm and prescribing time

It suffices to work at any fixed integer regularity $k>\max(5/2,s)$ for the approximating targets, which are smooth. For families of finite sums with bounded scalar coefficients, (1) is uniform. Data bounded in $X=L^2\cap\mathcal F L^1$ have a common positive local time and continuous dependence in $X$ by (2) with $N=1$ and the weight omitted. The time maps from $X$ are continuous to $H^k$ on compact positive subintervals of that time. One direct proof uses a gain $0<\alpha<1$ in the polynomial Fourier weight of both norms: the heat operator with one divergence then costs $C(t-s)^{-(1+\alpha)/2}$ for $t-s\le1$. This is integrable. Starting each gain after part of the available positive time, the weighted algebra bound and the same difference estimate give any fixed number of gains by induction. This also gives the claim for varying times bounded away from zero, by the semigroup property and continuity of smooth solutions.

Let $G$ be the chosen finite sum. For each fixed sufficiently small $T>0$, evolve the endpoint at $t_N<T/2$ another $T-t_N$. The result converges to $S_{\rm NS}(T)G$ in $H^k$ as $N\to\infty$. As $T\downarrow0$, this last target converges to $G$ uniformly over compact families of such smooth sums by local well-posedness. This order of choices avoids paying a high-derivative cost at the end of the fast layer.

Finally the Schwartz data constructed so far are horizontal curls of Schwartz scalar potentials, by the last sentence of §1 and commutation of the modulation with horizontal derivatives. Cut off the **potentials** in a large ball and then take the horizontal curls. At fixed $N$ this approximates the data in Schwartz topology, uniformly on compact coefficient sets, hence also in the indicated Besov norm (at low frequencies use $\|\Delta_j f\|_\infty\lesssim2^{3j}\|f\|_1$, at high frequencies use smoothness). Classical finite-time stability preserves existence to $T$ and arbitrary $H^k$ accuracy; the same cutoff radius suffices over a compact parameter set by continuity and a finite cover. This proves the approximation part of (7).

### 4. Exact finite observations

Restrict the codomain to the range of $D$. If the rank is zero there is nothing further to prove. Take a linear right inverse $J_0$ there. Choose a small closed simplex $\mathcal S$ around $0$ in this finite-dimensional range with $0$ interior, so that $\|J_0 y\|_{H^s}<\delta/4$ throughout. At its vertices $y_i$ approximate $v+J_0y_i$ by finite sums from §1. For $y\in\mathcal S$ take their convex combination with barycentric weights. This is a continuous family of finite sums with multipliers given by the square roots of these weights. Use distinct carriers for all terms across all vertices. The preceding constructions give a continuous family $a(y)$ such that
$$
 \|u_{a(y)}(T)-v-J_0 y\|_{H^s}<\delta/2,\qquad
 |D(u_{a(y)}(T)-v)-y|<\mathrm{dist}(0,\partial\mathcal S).
$$
Indeed the approximation errors can all be made arbitrarily small uniformly, first at the finitely many vertices, then by uniform short-time continuity of the compact target family and uniform convergence at each fixed $T$, finally by a common cutoff. The continuous map $y\mapsto y-D(u_{a(y)}(T)-v)$ sends $\mathcal S$ into itself. A Brouwer fixed point gives exact equality of the observations, and the triangle inequality gives the requested full norm accuracy. The theorem follows.

### 5. A constructive alternative to the separation step

For target smooth Fourier data supported away from $\xi_3=0$ and $\xi_h=0$, set $\widehat g=\widehat v-\xi\,\widehat v_3/\xi_3$. Then $g$ is horizontal and $Pg=v$. Such targets are dense. With $k=\xi_h$, define the horizontal symmetric stress
$$
 \widehat S=i\left(
 {\widehat g_h\otimes k+k\otimes\widehat g_h\over |k|^2}
 -{(\widehat g_h\cdot k) k\otimes k\over |k|^4}\right).
$$
It is the transform of a real Schwartz tensor, $-i\widehat S k=\widehat g_h$. Truncate $S$ smoothly in physical space with arbitrarily small $H^{s+1}$ error. Write its entries as $a,b,c$ in the order $11,12,22$. Add the horizontal isotropic stress $C\chi^2 I_2$ where $\chi=\chi_h(x_h)\chi_3(x_3/L)$ is a smooth nonnegative compact cutoff identically one on a neighborhood of the support. Its projected negative divergence is $C P(e_3\partial_3\chi^2)$ since the full gradient is killed. Its $H^s$ norm is $O(C L^{-1/2})$ for $L\ge1$ with horizontal cutoff fixed. In the four directions $e_1,e_2,(e_1\pm e_2)/\sqrt2$ take coefficients
$$
 C\chi^2/2+a,\qquad C\chi^2/2+c,\qquad C\chi^2/2\pm b.
$$
These reproduce the shifted stress. First take $C$ large to ensure positivity on the support of the original tensor, then $L$ large. The square roots are smooth since outside that support they are multiples of $\chi$. Apply the paired horizontal stream functions of §1 with these square roots, let $M$ be large, and truncate their Fourier transforms smoothly. This yields the same dense cone with an explicit sequence of choices. The large spatial extent of the lift is allowed by the problem.
