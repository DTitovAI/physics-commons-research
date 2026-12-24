# 3. What the limiting periodic data determine

Apply this analysis separately to each sufficiently large fixed spatial torus, suppressing $k$. Index the original mesh by $N$, with $M\to\infty$. No subsequence is selected as the answer. We make the following assumptions on the [measured data](2-filter.md).

* The moments $s_l,w_l$ converge for every fixed $l$ along the whole mesh sequence. The separated estimate (1) has finite upper limit $C_*$.
* Use either **replicas** ($h=M$) with $\lim R_1>0$, or **one extra step per increment** ($h=1$) with $\sup_N E e^{\eta X}<\infty$ for some $\eta>0$. The latter follows for instance from an upper bound on $Z_{M-\lceil\eta M\rceil}/Z_M^{1-\lceil\eta M\rceil/M}$, $0<\eta<1$, because $x_i\le-\log p_i$. Finitely many initial meshes can be discarded.

These hypotheses can depend on the torus. In the first case the moment bound is automatic on $[0,1]$. No estimate at a shorter period is needed there. In the second case ordinary pointwise convergence of periodic readings does not imply convergence of the scaled differences.

## The limiting measure and its first atom

Write $\mu,\beta$ now for the limiting measures and let $q(z)=1-z$ for replicas and $q(z)=e^{-z}$ for one-step increments. Both measures are uniquely determined. In fact (1) gives for every test function
$$
 |\beta_N(F)|\le \sqrt{C_N}\,\|F\|_{L^2(\mu_N)} .
$$
The measures are tight in variation with uniformly integrable polynomial tails. In the unbounded case the absolute marked measures have a uniform exponential moment at $\eta/2$ by the same inequality. Thus subsequential weak limits have all the specified moments. Polynomials determine these measures by compactness or analyticity of the Laplace transform in a strip and uniqueness of the Fourier transform. Hence the whole sequences converge, and $\beta=f\mu$ with $\|f\|_2^2\le C_*$. One can use continuous compactly supported functions in the last inequality and extend by density. Here $f$ denotes the density, without conjugation.

There is an isolated leftmost atom $x_*$ of $\mu$, with mass
$$
 a_*=d p_*,\qquad p_*=q(x_*)>0,\qquad d\in\{1,2,\ldots\}. \tag{4}
$$
To see this, order the probabilities decreasingly, pad by zeros, and take a subsequence on which every fixed rank converges. In the replica case $p_0\ge\sum p_i^2=R_1$. In the step case tightness puts positive mass below some finite $K$, giving $p_0\ge(1-K/M)^M$ on a tail. Every positive rank limit $p$ supplies an atom contribution of mass $p$ at $1-p$ or $-\log p$, respectively. Conversely, on any compact interval strictly below the right endpoint ($1$ or infinity), only a bounded number of ranks can occur, since each probability there is bounded below. Thus this identifies the spectrum there including multiplicities. In the replica case diffuse weight in the ranks can put a further atom at $1$. It cannot change the first atom. Uniqueness of $\mu$ fixes the first probability, its multiplicity and its separation from the next distinct value, on all subsequences.

For replicas one may equivalently compute $p_*=\lim_{j\to\infty}R_j^{1/j}$ and $a_*=\lim_{j\to\infty}R_j/p_*^j$ from the mesh limits of these numbers, by the maximum of $1-x$ on the support and dominated convergence. The analogous ratio $U_j/R_j$ tends to $\beta(\{x_*\})/a_*$.

## Convergence of the certificates

Apply the canonical procedure to the **limiting** moments. Write $z_n$ for the smallest eigenvalue, $q_n=q(z_n)$, $V_n=\mu(P_n^2)$, $W_n=\beta(P_n)$. Then
$$
 z_n\downarrow x_*,\qquad V_n\to a_*,\qquad
 W_n/V_n\to f_*:=\beta(\{x_*\})/a_*,\qquad
 1/q_n-1/V_n\to\frac{d-1}{d p_*}. \tag{5}
$$
For finite support, stop at the number of distinct nodes minus one. For infinite support, the polynomials are dense in $L^2((1+x)\mu)$: an orthogonal vector gives a signed measure with an exponential moment at some smaller exponent and zero moments, hence zero by the preceding uniqueness argument. Approximate the first atom indicator in this norm to get the Rayleigh limit. For a gap $\Delta>0$ from the first atom to all other support,
$$
 \int_{x\ne x_*} P_n^2\,d\mu\le V_n (z_n-x_*)/\Delta .
$$
The left side tends to zero. Since $\mu(P_n)=\mu(P_n^2)=V_n\le1$ and $P_n(x_*)\ge1$, one gets $P_n(x_*)\to1$ by subtracting the two expressions. This proves (5) by $L^2$ convergence, including the signed reading. A single atom gives the conclusion immediately.

The last coefficient in (5) is also the infimum of the **unadjusted** squared-radius coefficients in (3) on this limiting profile. Any admissible witness has $z\ge x_*$ and hence $q(z)\le p_*$, while $V\ge a_*$. No global assertion of optimal finite-degree error is needed.

For each fixed degree used in this argument the limiting Gram matrix is positive definite, including the last necessary degree for finite support. Thus the finite-mesh eigenvalues, cardinal polynomial, and all expressions in (3) converge at that degree. This follows by conjugating the matrix pair by the inverse positive square root of the Gram matrix and using the simple eigenvalues. For the step option $q_{1/M}$ converges locally uniformly. This argument never requires a continuous inverse of a singular limiting Gram matrix.

## Simple top and the ordered test

If $d=1$, the right side of (3) goes to zero in the order mesh first and then degree. At fixed degree the centers have limits. Taking a mesh upper limit of the distance to $f_*$ and then using (5) gives the genuine inner limit
$$
                 \lim_{N\to\infty} \delta_{k,N}= f_{*,k}. \tag{6}
$$
In particular no exchange of degree with volume and no uniformity in $k$ are needed. For a given word, if the hypotheses including $d_k=1$ hold at each sufficiently large fixed $k$, the E8 error vanishes in the stated order **if and only if**
$$
                         \lim_{k\to\infty} f_{*,k}=0 . \tag{7}
$$
This is a signed test using only periodic data. For example, it suffices that for each $k$ one can exhibit a limiting degree with both $|W_n|/V_n$ and $C_{*,k}(1/q_n-1/V_n)$ tending to zero with $k$. Under the hypotheses this also follows from (7) by selecting sufficiently large degrees at each $k$. No individual lower bound uniform in $k$ on $p_{*,k}$ or on the separation of the first two levels is required. The actual period $M$ and actual word are unchanged on the left of (6).

If the original periodic readings have inner limits and a prescribed outer limit, the ground readings then have inner limits and the same outer limit. Apply this to each element, translated word, reflected product and any lower moment required by the common centering. Polarization works on each finite list. Exact relations among the limiting periodic readings, including any supplied transformation and reflection identities, are inherited. Extending from a dense set to additional tests requires the corresponding continuity or domination. These arguments do not establish that any stipulated continuum family exists.

## Multiplicity and the precise loss of information

When $d>1$, one can use all the measured first moments to sharpen the limiting bound:
$$
 \limsup_N|\delta_{k,N}-f_*|^2
 \le (C_*-\|f\|_2^2)\,\frac{d-1}{d p_*}. \tag{8}
$$
In fact, along any subsequence attaining the upper limit, extract limits $t_0,\ldots,t_{d-1}$ of the first $d$ marks, bounded by (1) and (4). A continuous cutoff around the isolated atom gives $\sum t_i=d f_*$. Outside this group the limiting marked measure has squared density norm at most the remaining cost $C_*-p_*\sum |t_i|^2$, by the same test-function inequality after deleting those ranks. Subtract the squared mean on the group to obtain $p_*\sum |t_i-f_*|^2\le C_*-\|f\|_2^2$. The other $d-1$ deviations sum to $-(t_0-f_*)$, giving (8). The density norm is determined by the moments, for example by projection onto the increasing polynomial spaces. For $d=1$ the same proof gives zero directly.

The factor is sharp for the specified data. Let $d$ levels have probabilities proportional to $e^{-j/M}$, $0\le j<d$, so that the top is simple at every finite mesh. Use a zero-width diagonal insertion with entries $t,-t/(d-1),\ldots,-t/(d-1)$ and center it by its actual mean. All limiting marked moments vanish, $p_*=1/d$ and $C_*=|t|^2/(d-1)$. The left side is $|t|^2$, attaining (8). Alternating the sign on successive meshes destroys the inner limit while preserving the limiting input data. For $d=2$ even every fixed product of this diagonal probe and its translates has a periodic limit, since odd powers have vanishing average. This is an information limit for these limiting measurements. Exact regulator data at growing degrees may still distinguish the states.

[Uniform rate and checks](4-rate.md)
