# When time blocking agrees with flow renormalization in the stochastic cat cascade

## 1. Common experiment

[PC-4617](https://openrsi.foundation/openrsi-physics/commons/p/PC-004617/) asks for a comparison in a common setting. We specify both transformations, including the time normalization, observation algebra and noise schedule. The answer in this setting is an exact criterion. Even arbitrarily weak independent Gaussian noise suffices in one order of limits. In the other order its rate of disappearance matters.

Use $G=\mathbb R^2/\mathbb Z^2$, Haar measure $m_G$, and
$$
 A=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad
 \lambda=(3+\sqrt5)/2 .
$$
The field $U_{n,m}$ is mode $n$ at time $m2^{-n}$. Start at fixed $a=(a_n)_{n\ge0}\in G^{\mathbb N_0}$. At cutoff $N$ put
$$
 U_{n,m+1}=A(U_{n,m}+U_{n+1,2m})\quad(n<N),\qquad
 U_{N,m+1}=A(U_{N,m}+Z_m)\pmod{\mathbb Z^2}.
 \tag{1}
$$
The kicks are independent real $N(0,\sigma^2 I_2)$ vectors, wrapped in (1). Use $\sigma=\sigma_N>0$ within each run. In particular we allow $\sigma_N\to0$. No averaging over the initial state is used.

**Flow RG.** Write $K_N^\sigma$ for the unit-time kernel with inactive outputs padded by zero. With $s$ deleting the first coordinate and $J_a(b)=(A(a_0+a_1),b_0,b_1,\ldots)$ the finer cascade runs twice, hence
$$
 K_{N+1}^\sigma(a)=(J_a)_*(K_N^\sigma)^2(sa)=:(\mathcal R K_N^\sigma)(a).
 \tag{2}
$$
The flow sequence is $\mathcal R^N K_0^{\sigma_N}$. The bare kernel is held fixed in each such iteration. For a varying schedule this is a sequence of RG runs. The known fixed kernel is
$$
 K_*(a)=\delta_{A(a_0+a_1)}\otimes m_G^{\otimes\{1,2,\ldots\}} .
 \tag{3}
$$
Its square is the input-independent product Haar kernel $Q$, since a fresh Haar mode one enters mode zero. Thus (2) fixes (3).

**Long-time RG.** At integer times retain the same modes $0,\ldots,r$ for fixed $r$. Denote this projection by $\pi_r$. On paths let $\mathcal D$ keep every second row, reindexing time by division by two. The torus fields have scaling dimension zero. We integrate out all unobserved variables, including the entire prehistory of the first retained positive time. In detail, for $L=2^p$ let $P_{N,L}^{a,r}$ be the law of
$$
 (\,\pi_r X_{hL}\,)_{h\ge1},\qquad X_k=(U_{n,k2^n})_{n\ge0}.
$$
For a test on the first $H$ rows its expectation is
$$
 \int f\big((\pi_r x_{hL})_{h=1}^H\big)\,
 \prod_{j=1}^{HL} K_N^{\sigma_N}(x_{j-1},dx_j),\quad x_0=a .
 \tag{4}
$$
This is a discrete path-probability RG. Equivalently on each finite time interval use the deterministic constraints (1) and one wrapped Gaussian density per cutoff tick, obtained by summing $(2\pi\sigma^2)^{-1}\exp(-|A^{-1}y-x+k|^2/(2\sigma^2))$ over $k\in\mathbb Z^2$ for the transition $x\mapsto y$. Integration gives (4) since $\det A=1$. The rescaled initial law at the first positive time is part of the output. This decimation is a semigroup and commutes with projection. It powers the **full** kernel. It never powers a guessed reduced Markov kernel.

There is an exact finite bridge. In the cutoff $N+p$ model, the path of modes $p,\ldots,p+r$ sampled at each positive integer time from $a$ has the law of modes $0,\ldots,r$ at spacing $2^p$ from $s^p a$ in the cutoff $N$ model **at the same noise amplitude**. Indeed the discarded modes cannot affect the others, and relabeling accelerates local clocks by $2^p$. Below, both predictions are compared on the same unshifted $0,\ldots,r$ and with the same initial data in (4).

## 2. Comparison theorem

Use weak convergence on finite path projections, equivalently weak convergence on these compact countable products. Write $Q_r^\infty$ for independent Haar at all retained modes and positive sample times.

1. At fixed $N\ge r$, $P_{N,2^p}^{a,r}\to Q_r^\infty$ as $p\to\infty$. Thus taking time first always gives this law after removing the cutoff.
2. At unit spacing the cutoff kernels converge to (3) on all finite projections if and only if $\sigma_N\lambda^N\to\infty$. In this regime all fixed finite integer-time histories converge to the chain of (3). Its decimation at any spacing $2^p\ge2$ gives $Q_r^\infty$ exactly. Comparing the raw one-step law with the time fixed point would miss the deterministic first coordinate.
3. For **any** sequence of integer dyadic lags $L_N\ge2$, bounded or unbounded, the exact joint criterion is
$$
 P_{N,L_N}^{a,r}\ \Longrightarrow\ Q_r^\infty
 \quad\Longleftrightarrow\quad
 \sigma_N\lambda^{\,N+2+(L_N-2)2^N}\longrightarrow\infty .
 \tag{5}
$$
All positive convergence statements here are uniform in $a$ for each fixed continuous cylinder test. Failure of the necessary conditions already prevents the claimed limit for every fixed input.
4. For the cutoff-first iterated prediction on coarsened paths (inner limits required for every sufficiently large fixed $p$), existence and agreement with the time-first law are equivalent to
$$
 \limsup_{N\to\infty} 2^{-N}\max(0,\log_\lambda(1/\sigma_N))<\infty .
 \tag{6}
$$
This concerns the eventual large-lag comparison. Selection of (3) at the original unit step is a stronger requirement. When a full fixed-time path limit exists, the large-lag comparison in (6) is exactly decimation of that limit.

## 3. Fixed-cutoff mixing

On the active modes the deterministic unit-time map is block upper triangular over the integers with diagonal $A^{2^n}$. It is a torus automorphism, so Haar product is invariant under the map and the independent additive output noise. In two time units the real noise covariance on all active modes is nonsingular. In fact for local time $m\ge2$ and $d=N-n$ the **last** reachable kick has index
$$
 j_{\rm last}=1+(m-2)2^d .
$$
Following the latest possible child, $m\mapsto2m-2$, $d$ times gives this index. Any earlier choice that still reaches noise strictly reduces the index. Its matrix coefficient is $A^{d+1}$. At time two, $m=2^{n+1}$, the last indices strictly increase with $n$. Keeping just these separate kicks gives a block triangular matrix with invertible diagonal. This includes the case $N=0$.

The two-step density is therefore a translate of a continuous strictly positive wrapped Gaussian on a compact torus. Its positive minimum $\eta_N$ gives a Haar component of weight $\eta_N$ independent of the input. Iterating the residual kernel bounds total variation from Haar by $(1-\eta_N)^{\lfloor L/2\rfloor}$. Replacing each transition in (4) after blocking costs at most $H$ times this error. There is no assertion of uniform minorization in $N$.

## 4. A lag-uniform bound on every path coefficient

Remove the deterministic trajectory and work in real lifts for character evaluation. At level $n$ and time $t=m2^{-n}$ with $m\ge2$ the random part is
$\sum_{j\ge0}P_{d,m,j}(A) Z_j$, with finite polynomials having nonnegative integer coefficients. Unrolling (1), a descent from $m_i$ chooses $0\le r_i<m_i$, contributes $A^{m_i-r_i}$ and goes to $m_{i+1}=2r_i$, starting at $m_0=m$. At depth $d$ choose $j<m_d$ and take $A^{m_d-j}$. The exponent of such a path is $m+\sum_i r_i-j$. Its maximum for $j=0$ is
$$
 E_{n,t}=d+2+(m-2)2^d=N-n+2+(t-2^{1-n})2^N.
$$
This longest path is the one in Mailybaev–Raibekas, equation (50). We need an upper estimate uniform even for a moving observation window. Put $\ell_i=m_i-1-r_i$. Each unit lost at step $i$ reduces the current $r_i$ by one and successive $r$'s by $2,4,\ldots,2^{d-1-i}$. Thus the exact deficit from $E_{n,t}$ equals
$$
 j+\sum_{i=0}^{d-1}(2^{d-i}-1)\ell_i .
$$
Dropping all feasibility constraints on the nonnegative deficits bounds the sum by geometric series. With $\|\cdot\|$ the Euclidean operator norm,
$$
 P_{d,m,0}(\lambda)\ge\lambda^{E_{n,t}},\qquad
 \|P_{d,m,j}(A)\|=P_{d,m,j}(\lambda)\le C\lambda^{E_{n,t}-j},
 \quad C=\prod_{h\ge1}(1-\lambda^{-(2^h-1)})^{-1}<\infty .
 \tag{7}
$$
The norm identity uses symmetry of $A$ and its eigenvalues $\lambda,\lambda^{-1}$. Product convergence follows from summability of the omitted powers. Neither the depth nor the lag enters $C$.

## 5. Same-mode limits

Consider a nonzero integer Fourier tuple $k_{n,h}\in\mathbb Z^2$ on the first $H$ samples of (4). For $t=hL_N$ the exponents in (7) strictly increase for sufficiently large $N$ in lexicographic order of $(h,n)$, with successive differences diverging uniformly in $L_N\ge2$. Indeed increasing $n$ by one at fixed $t$ gives $2^{N-n}-1$. Passing from $r$ to zero at the next time gives $r+(L_N-2+2^{1-r})2^N$. Let the last nonzero tuple entry be $k_*$ with exponent $E_*$. The unit expanding eigenvector $v$ has irrational slope $(\sqrt5-1)/2$, so $k_*\cdot v\ne0$. The coefficient of $v\cdot Z_0$ in the lifted character argument is
$$
 \sum_{n,h}(k_{n,h}\cdot v)P_{N-n,hL_N2^n,0}(\lambda).
$$
By (7) its magnitude is at least $\frac12|k_*\cdot v|\lambda^{E_*}$ eventually. The other terms together are $o(\lambda^{E_*})$ for this fixed tuple. Gaussian independence then bounds the character modulus by
$\exp(-2\pi^2\sigma_N^2 |k_*\cdot v|^2\lambda^{2E_*}/4)$.
The smallest exponent is $E_{0,L_N}$. Hence the right side of (5) implies joint Haar by trigonometric approximation. Conversely the variance in any one fixed unit character at that first coordinate is at most
$\sigma_N^2 C^2\lambda^{2E_{0,L_N}}/(1-\lambda^{-2})$ by (7). Along any bounded subsequence of the product in (5) the character modulus stays bounded away from zero. This proves (5).

For the unit-time **one-step** kernel, mode zero is deterministic when $N\ge1$. The positive modes begin at $n=1,t=1$ with exponent $N+1$, and the same increasing-gap proof and necessary first-character test apply. To iterate this convergence, replace the transitions backwards on continuous cylinder functions. The fixed kernel sends such functions to continuous cylinder functions. Uniform errors at a fixed number of steps thus vanish by contraction (or first approximate a joint test by products of one-row tests). This proves item 2 without pretending unit-time rows are independent.

If (6) holds, choose any fixed dyadic $L$ with $L-2$ larger than the limsup. Equation (5) applies at it and every larger fixed dyadic lag. If (6) fails, take a single subsequence along which the normalized logarithm tends to infinity. For every fixed $L\ge2$, fixed modes and finitely many samples, (7) gives variance tending to zero in real lifts. Any existing fixed-lag inner path limit must then be a point mass, by compactness of the deterministic centers. A sequence of point masses cannot tend weakly to product Haar (one character suffices). This proves item 4 even if some inner limits are undefined.

## 6. Boundary law and examples

An extra distinction can be seen at the boundary of (5). Subtract the deterministic solution modulo $G$ at the first mode-zero endpoint. If $\sigma_N\lambda^{E_{0,L_N}}\to u\in(0,\infty)$ and $L_N\ge4$ eventually, that endpoint tends to a wrapped real Gaussian supported before wrapping on the line of $v$, with covariance
$$
 u^2 C^2(1-\lambda^{-2})^{-1}vv^T .
$$
For $L_N=2$ eventually the covariance is instead $u^2(1+\lambda^{-2})vv^T$. To see the first claim, index deficits backwards by $h=d-i$. For any fixed finite-support sequence of deficits and fixed $j$, all choices are eventually feasible: before its final finitely many descents the zero-deficit time has grown without bound. Summing with the summable weights in (7) gives $\lambda^{-E}P_{d,m,j}(\lambda)\to C\lambda^{-j}$. The contracting eigenvalue contributes at most $\lambda^{-2(d+1)}$ times the expanding one since every path uses at least $d+1$ powers. Sum the covariances by the square-summable bound in (7). At lag two only zero deficits can reach noise and precisely $j=0,1$ occur. All remaining observed positions in either case become independent Haar, independent of this first endpoint, by the last-nonzero-character argument. This statement concerns finite projections.

* For $\sigma_N=\lambda^{-N/2}$ the unit-step fixed point is selected and the two predictions agree after time alignment.
* For $\sigma_N=\lambda^{-3\cdot2^N}$ unit-step selection fails but every fixed dyadic lag $L>5$ already selects the time fixed point.
* For $a=0$ and $\sigma_N=\lambda^{-4^N}$ every fixed-time inner path tends to zero by (7) and the deterministic first step of the nonterminal levels. Taking time first gives independent Haar. A joint lag $L_N=2^{N+1}$ restores Haar by (5).

## 7. Relation to earlier results and scope

[Eyink, Section 5](https://arxiv.org/abs/2512.24469) raises the comparison and reports earlier long-time work by [Lowen Peng (2025)](https://engineering.jhu.edu/ams/academics/graduate-studies/doctoral-program/dissertations/). The thesis text was unavailable for direct comparison. We make no priority claim for the long-time cat fixed point. [Eyink and Bandak, Section III](https://arxiv.org/abs/2007.01333) motivate integration over prehistories and a rescaled observation window. Our choice is discrete dyadic path decimation for dimensionless torus variables. [Mailybaev and Moriconi, equations (25)–(31)](https://arxiv.org/abs/2602.24221) give the flow operation and fixed point. [Mailybaev and Raibekas, Sections 5–6](https://arxiv.org/abs/2111.03666) give the path expansion, longest path and a lower bound for a random initial perturbation. [Our related fixed-amplitude calculation, Section 4](https://github.com/DTitovAI/physics-commons-research/blob/a8ef8ef37d85c17c24ed28e943c50d6b78f4e654/pc-5491-gaussian-cutoff-memory/proof.md) uses multiple kicks and a horizon-dependent path count.

The comparison here rests on the uniform upper product, the exact coupled-limit test and the boundary law with varying amplitude. It is for (1) and (4). It does not identify arbitrary path RG transformations with (2), assume the same blocking as in the thesis, or assert equivalence for the Navier–Stokes equations.
