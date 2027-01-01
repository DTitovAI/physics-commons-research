# Fresh Gaussian regressors obstruct every bounded measurement block

## 1. Result and relation to preceding work

**Theorem.** Fix any positive integer $k$, any finite copy budget $N$, and $0<\varepsilon<1/10$. Put $m=k+1$. Even on centered, separable Gaussian states of these $m$ modes, the infimum success probability for learning to trace distance $\varepsilon$ is zero for every protocol in PC-91703 with this budget and block size at most $k$. The same conclusion holds with any number of additional fixed vacuum modes. No entanglement between the modes of the input state is needed.

Thus the answer to [PC-91703](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91703), [proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17961), is **no**. In particular a uniform finite bound requires block size at least $m$ for $m\ge2$. We do not determine the smallest sufficient block size.

[Rubin, Question 5.3 and Theorem 2.11](https://arxiv.org/abs/2611.13428v4) asks about bounded blocks and gives a positive result with blocks growing linearly in the mode count. The obstruction here concerns mixed states with no uniform energy bound. Gaussian-only measurement lower bounds, e.g. [Chen, Gong, Ye and Zhang](https://arxiv.org/abs/2607.12983), do not furnish this conclusion for arbitrary POVMs. The distinction applies also to [PC-91517, #15635](https://github.com/OpenRSI-Foundation/physics-commons/issues/15635), [#15636](https://github.com/OpenRSI-Foundation/physics-commons/issues/15636) and [our PC-91517 calculation](https://github.com/DTitovAI/physics-commons-research/blob/c4ff30369084de72e9487bf467addc301d94ca63/pc-91517/proof.md), all concerning Gaussian measurements with no fixed cap on batch size. Here the measurement type is unrestricted within a bounded block.

For displaced pure one-mode states [Rubin, pp. 27–28, discussion following Question 5.3](https://arxiv.org/pdf/2611.13428v4#page=28) reports an obstruction for single copies due to Z. He (his reference 121). This is a secondary attribution. We could not retrieve the underlying paper and use no result from it. A common displacement could be canceled by combining copies. Here the displacement is a regression on fresh labels available to the experimenter, so its vector of values has full rank within every allowed block.

We use $2\pi$ in phases, $p=-i\partial_q$, and $D=\tfrac12\|\cdot\|_1$. All dimensions and the number of rounds can be held fixed while a scale $L$ tends to infinity. Constants need not be uniform in these fixed quantities.

## 2. Physical inputs and an experiment with extra information

Draw $z\sim N(0,I_k)$ independently for each copy. In the first $k$ modes prepare vacuum wave packets translated in position by $L^2z$. In the last mode prepare
$$
 \psi_{a,b,z}(q)=\pi^{-1/4}e^{-q^2/2}
     \exp(2\pi i(aq^2+q\,z^Tb)),\qquad
 (a,b)\in[0,L]^{1+k}.
$$
Average the product state over the label to form $\rho^L_{a,b}$. These are physical Gaussian states. For fixed $a,b$, the conditional Wigner law is a translated Gaussian with covariance independent of the label (the quadratic phase is a momentum shear). Its mean is linear in the Gaussian label. In the last mode the Wigner variables are $q_0, p_0+4\pi a q_0+2\pi z^Tb$, with $q_0,p_0$ independent $N(0,1/2)$. Averaging adds a positive covariance and leaves mean zero. Each finite $L$ gives finite covariance.

For fixed $b$ the set of $a$'s on which any one output state succeeds has diameter at most 2 for all sufficiently large $L$. Indeed, to compare $a$ and $a'$, jointly read the first positions $Q$ and the last quadrature $p-4\pi a q$, and subtract $2\pi b^T Q/L^2$ from the latter. Under $a$ the result is centered normal of variance
$$
 v=\tfrac12+2\pi^2|b|^2/L^4\le1.
$$
Under $a'$ it has variance $v+8\pi^2(a'-a)^2$. For $|a'-a|\ge2$ the probabilities of $[-2,2]$ differ by more than $1/2$, by Chebyshev for the first and the maximum density for the second. This implies the asserted diameter by measurement contraction and the triangle inequality. The distinguishing measurement may depend on the two hypotheses.

Give the experimenter the classical labels in addition to the last-mode states. The first modes can be prepared given the labels. Pad each round to $k$ fresh copies and allow $N$ such rounds, ignoring unused systems. This simulates even variable block sizes. The matrix $X$ of the $k$ label rows is fresh each round. Its singular values belong to $[1/M,M]$ with probability tending to one as $M\to\infty$. We may condition all matrices on this event at cost at most $N$ times the one-round failure probability. Replace the last-mode vacuum amplitude by a fixed normalized smooth compactly supported approximation $g$, with trace distance cost at most $Nk$ times the one-mode approximation error. Indeed one may provide all independent labeled inputs in advance to the sequential channel for this comparison. The common phases preserve this error uniformly. Fix $M,g$ during the large-scale argument. These reductions need only hold for the enhanced experiment, while success is always scored against the original states.

In one round, conditioned on $X$, the wave function has amplitude $g^{\otimes k}(q)$ and phase $2\pi(a|q|^2+q^T X b)$. Map $q=d\xi+u$ so the amplitude becomes a normalized $G\in C_c^\infty((0,1)^k)$, absorbing the unitary Jacobian. On a parameter cube of side $R$ first remove the phase at its center. For deviations $(a_0,b_0)$ the new phase, apart from a scalar, is $2\pi(x\cdot\xi+t|\xi|^2)$, with
$$
 y=(x,t)=(dX b_0+2du a_0,\ d^2 a_0).
$$
This linear change and its inverse have bounded norms independently of cube location and $R$.

## 3. The weighted extension estimate

Write $n=k+1,\ p_*=2+4/k,\ s=p_*/2,\ \gamma=s-1$. For $f\in L^2([0,1]^k)$ write
$$
 E_\theta f(x,t)=\int_\theta f(\xi)e^{2\pi i(x\cdot\xi+t|\xi|^2)}\,d\xi,\qquad E=E_{[0,1]^k}.
$$
Take $R=2^{2^j}$, $j\ge1$, so $R=4$ is the base and larger scales have predecessors $\sqrt R$. With $\theta$ running over the cubes of side $R^{-1/2}$, lower corner $c_\theta$, put
$$
 A_\theta(x,t)=\big(R^{-1/2}(x+2c_\theta t),\,R^{-1}t\big),\qquad
 S_R(f;y)=\sum_\theta\int |E_\theta f(y+A_\theta^{-1}z)|^2 w(z)\,dz ,
$$
where $w(z)=c_n(1+|z|)^{-D_0}$ is a probability density, $D_0=2n+2$. Zero over zero is taken to be zero. For a nonzero $f$ the denominator is positive by Plancherel and positivity of $w$. Translation of $y$ by $h$ changes $S_R$, or any subsum, by at most a factor
$$
 (1+C_k|h|/\sqrt R)^{D_0}
$$
in either direction, by translating the weight.

For every real interval $I$ of length $R$ and every $\eta>0$,
$$
 \int_{\mathbb R^k\times I}|Ef|^{2s} S_R(f;y)^{-\gamma}\,dy
 \le C_{\eta,k} R^{1+\eta}\|f\|_2^2. \tag{1}
$$
We include the argument to specify the normalization needed for measurements. The analytic input is [Bourgain and Demeter, A study guide for the $\ell^2$ decoupling theorem, Theorem 1.1](https://arxiv.org/abs/1604.06032v5). Compare also the packet formulation of refined decoupling in [Guth, Iosevich, Ou and Wang, Theorem 4.2](https://arxiv.org/abs/1808.09346).

At $R=4$, $|Ef|^2\le C_k S_R$. In fact convolve $Ef$ with a Schwartz function whose Fourier transform equals one on the compact paraboloid, then apply weighted Cauchy–Schwarz, using the finitely many caps and the polynomial tails of $w$. Integration in $x$ by Plancherel proves the base case.

For larger $R$, set $r=\sqrt R$. Tile the strip by cubes $B$ of side $r$ and let $\tau$ run over frequency cubes of side $r^{-1/2}$. Write $S_\tau$ for the part of $S_R$ from $\theta\subset\tau$. On $B$ all these envelopes are comparable to their center values. With $W_B(y)=(1+|y-y_B|/r)^{-100n}$, the cited theorem at $\delta=1/r$ gives for arbitrarily small $\nu>0$
$$
 \int_B |Ef|^{2s} S_R^{-\gamma}
 \le C_\nu r^\nu S_R(y_B)^{-\gamma}
       \left(\sum_\tau \left(\int |E_\tau f|^{2s} W_B\right)^{1/s}\right)^s
 \le C_\nu r^\nu\sum_\tau S_\tau(y_B)^{-\gamma}
       \int |E_\tau f|^{2s} W_B.
$$
The last inequality is Hölder with weights $S_\tau(y_B)$. Caps of zero mass can be discarded. Replace each $S_\tau(y_B)^{-\gamma}$ under the integral by $S_\tau(y)^{-\gamma}$ times $C(1+|y-y_B|/r)^{D_0\gamma}$. The remaining weights summed over $B$ are bounded by $C(1+\operatorname{dist}(t,I)/R)^{-3}$, by summing over an $r$-lattice, since $100n-D_0\gamma>n+3$.

Write $h=r^{-1/2}$, $c=c_\tau$, $f_\tau(v)=f(c+hv)$ on the unit cube, and $y'=(h(x+2ct),h^2t)$. The extension rescales in modulus by $h^k$ and
$$
 S_\tau(y)=h^{2k}S_r(f_\tau;y').
$$
Indeed the finer corner is $c+h c'$, and applying the child map $A_{\theta'}$ at scale $r$ to $y'$ gives exactly $A_\theta y$. The integrand therefore rescales by $h^{2k}$, and the Jacobian of the inverse change is $h^{-k-2}$. A time interval of length $R$ becomes one of length $r$. Let $K(R)$ be the best constant in (1) with $R$ in place of $R^{1+\eta}$. On each translate $I+j'R$ the contribution of a fixed $\tau$ before the tail factor is at most
$$
 h^{k-2}K(r)r\|f_\tau\|_2^2=K(r)R\|1_\tau f\|_2^2 .
$$
Sum the integrable strip weights and then the disjoint frequency masses. Thus $K(R)\le C_\nu r^\nu K(r)$. The product of the predecessor scales is at most $R$, and the constants contribute at most a power of $\log R$. Choosing $\nu<\eta$ proves (1).

## 4. Any first measurement on a parameter cube

Identify the cube of side $R$ with its image under the bounded linear change in §2. Work at sufficiently large $R$. Project the family $v_y(\xi)=G(\xi)e^{2\pi i(x\cdot\xi+t|\xi|^2)}$ onto Fourier modes $e_\ell(\xi)=e^{2\pi i\ell\cdot\xi}$, $|\ell|_\infty\le C R$, with projection $P$. For sufficiently large fixed $C=C_{g,M,k}$,
$$
 \|(1-P)v_y\|_2=O_J(R^{-J})
$$
uniformly on the image, for any fixed $J>0$. For omitted $\ell$, a coordinate of maximal modulus gives a phase derivative bounded below in modulus by a constant times $|\ell|_\infty$, while second derivatives are $O(R)$. Repeated integration by parts with the compactly supported amplitude gives arbitrary powers of decay in $|\ell|_\infty$, which can be squared and summed. Using unnormalized projected vectors changes any subsequent success probability by $O_J(R^{-J})$, by the trace norm bound on the difference of the two rank-one operators. The dimension bound $O(R^k)$ will be essential.

Compress any first POVM to this finite subspace. With respect to its trace measure $\mu$, its density is a positive matrix and can be written $\sum_i |u_i(o)\rangle\langle u_i(o)|$ by taking columns of the positive square root. The integral of this sum is $P$. One may reveal the index $i$ as well as the outcome $o$. Denote their combination by $w'$ and use $d\lambda=d\mu$ times counting measure. The projected probabilities have density
$$
 P_y(w')=|Ef_{w'}(y)|^2,\qquad f_{w'}=G\overline{u_i(o)} .
$$
All choices here can be made separately at each fixed label matrix. The compressed outcome effects include arbitrary ancillas and classical randomization. The following two normalizations are different:
$$
 \int\|f_{w'}\|_2^2\,d\lambda=\operatorname{rank}P=O(R^k),\qquad
 \int S_R(f_{w'};y)\,d\lambda\le1\quad\text{for every }y .
$$
The first uses $\|G\|_2=1$ and the unit moduli of the Fourier basis. For the second, for each cap and each translated argument, integration gives the squared norm after projection of the cap-restricted wave, bounded by $\|1_\theta G\|_2^2$. Sum after integrating the probability weight.

Subdivide the original parameter cube into cubes $B'$ of side $\sqrt R$. For parameters $\theta_0=(a,b)$ in a child cube use the reference density
$$
 Q_{\theta_0}(w')=S_R(f_{w'}; y_{\text{center of }B'}).
$$
It is constant on each child and integrates to at most one. Its comparability to the envelope at the true parameter follows from the bounded linear change in §2. Apply (1) on $O_{g,M,k}(1)$ time strips covering the image and use the bounded inverse Jacobian. With $d\pi$ uniform probability on the parent cube,
$$
 \iint P_{y(\theta_0)}(w')^s Q_{\theta_0}(w')^{1-s}\,d\lambda\,d\pi
 \le C_{\eta,g,M,k} R^\eta . \tag{2}
$$
In detail, the unnormalized integral is bounded by $C R^{1+\eta}\int\|f_{w'}\|_2^2d\lambda$, and the parameter volume is $R^{k+1}$. The estimate is uniform in the POVM, including any ancillas, and in the past.

## 5. Adaptive composition

Keep $L$ fixed for the scoring rule, with $L$ large enough for §2. Let $V_j(R)$ be the supremum of average success with $j$ remaining rounds of the conditioned, amplitude-truncated experiment and a uniform parameter on any cube of side $R$ inside $[0,L]^{k+1}$. The protocol is allowed to know this cube. All bounds below are uniform in $L\ge R$. The diameter bound on every fixed-$b$ slice implies $V_0(R)\le2/R$, even for randomized outputs.

Fix the first label matrix. Given its measurement outcome and index, let $H(\theta_0,w')\in[0,1]$ be conditional success using fresh rounds, with the earlier history fixed as classical constants. With $s'=s/(s-1)$, Hölder and (2) give
$$
 \iint P_{y(\theta_0)} H\,d\lambda\,d\pi
 \le (C_\eta R^\eta)^{1/s}
      \left(\iint Q_{\theta_0} H^{s'}\,d\lambda\,d\pi\right)^{1/s'}
 \le (C_\eta R^\eta)^{1/s} V_{j-1}(\sqrt R)^{1/s'} .
$$
Indeed $H^{s'}\le H$. In each child cube and for each fixed outcome, the continuation is a legitimate protocol there. The reference density is constant in that cube and integrates to at most one. This is the point where the restriction to classical memory matters. No assertion of uniformity of the actual posterior is used.

Averaging over the fresh label matrix and restoring the projection error gives
$$
 V_j(R)\le C_J R^{-J}+ C_\eta^{1/s}R^{\eta/s} V_{j-1}(\sqrt R)^{1/s'}.
$$
Consequently $V_j(R)=O_j(R^{-c_j})$ on the stated sequence for each fixed $j$, for example $c_0=1,\ c_j=c_{j-1}/(4s')$, choosing $\eta$ sufficiently small at each step and $J=2$. The estimate has to be uniform over protocols, but no uniformity in the depth is required. The implicit constants may depend on $M,g,k$. Bounded initial scales use $V_j\le1$.

Take $R=L\to\infty$ on this sequence, $j=N$. The enhanced experiment with fixed cutoffs has vanishing average success. For the original experiment the limsup is bounded by the two cutoff costs in §2. These can be made arbitrarily small for fixed $k,N$, independently of $L$. This proves the theorem, even allowing a different protocol for every $L$. Extra vacuum modes are free ancillas. In particular, choosing $m=k+1$ and any one fixed allowed accuracy defeats any proposed finite uniform cubic budget. $\square$
