# A static replacement for the long-wave resolvent

We prove the step $\langle (p^2)_w,u\rangle=T^2 z_N+o(1)$ of [Section 4](proof.md). The argument is at equilibrium. It does not replace a local observable under finite nonequilibrium tilts. All test blocks in the limit are finite before their sizes are sent to infinity.

## 1. The limit functional

Pass to a subsequence along which $M$, $z_N$ and $\langle(p^2)_w,u\rangle$ converge. For a local observable $F$ define
$$
 \ell(F)=\lim_N\langle F_w,u\rangle
$$
along a further diagonal subsequence. This is legitimate on a countable dense collection of block tests, extended by linearity and
$|\ell(F)|\le\sqrt\chi\,\|F\|_*$ from [the static estimates](limits.md). Specifically, take countable smooth dense families in each finite-block equilibrium $L^2$, and include $e_0,p_0^2$. Any fixed smooth test with polynomial bounds has the same limiting functional by approximation, since its weighted norm difference has a limit bounded by the fixed-block $L^2$ estimate. This avoids taking any limit for an unbounded arbitrary measurable test on finite rings.

The functional kills constants and is shift invariant, since one shift of the weight changes its normalized norm by $O(|k|)$, with the same covariance summability. Also $\|Qu\|\to0$ by $\langle u,Su\rangle\le\lambda B_N^0$ and the gap on $Q$. For smooth local tests as above,
$$
 \ell(QF)=0,\qquad \ell(AF)=0.
$$
For the second equation, take the scalar product of the resolvent equation with $F_w$. The terms multiplied by $\lambda$ go to zero. The remaining symmetric term goes to zero by Cauchy–Schwarz since $\|S^{1/2}F_w\|$ is uniformly bounded for a fixed test. Momentum reversal sectors of a normalized sum of translates involve at most the number of momenta in one test. Here $A$ on a local function is defined by the same finite formula in the infinite chain. Thus $\ell(PAF)=0$.

## 2. A kinetic variable decouples

Apply (1) of the main proof with $g_{i,1}$ multiplied inside by a smooth bounded local position function $G$. This gives
$$
 \ell((p_i^2-p_{i+1}^2)G)=0.
$$
Hence for every fixed $i$
$$
 \ell((p_i^2-T)G)=\mathbb E G\,\ell(p_0^2-T).                \tag{9}
$$
Indeed, replace $i$ by any $j=1,\ldots,l$ and average. With $G$ centered, the squared susceptibility seminorm of $l^{-1}\sum_{j=1}^l(p_j^2-T)G$ is
$$
 \frac{2T^2}{l^2}\sum_{j,k=1}^l {\rm Cov}_\infty(G,\tau_{j-k}G)=O_G(l^{-1}).
$$
This uses the independent centered Gaussian-square factors and summable position covariances. A constant $G$ is handled by shift invariance. The proof works with bounded derivatives as used below.

## 3. Representing the potential part of the energy

Write $c=\ell(p_0^2-T)$ and $D_i v=U_i v-T\partial_{q_i}v$ for a smooth compactly supported position test on a finite interval containing $i$ and its neighbors. From $PA(p_i v)=p_i^2\partial_{q_i}v-U_i v$ and (9),
$$
 \ell(D_i v)=c\,\mathbb E\partial_{q_i}v
            =\frac{c}{T^2}(D_i v,e_0)_*.                    \tag{10}
$$
For the last identity, Gibbs integration by parts in the sum of the translated energy covariances gives $T\mathbb E[v U_i]=T^2\mathbb E\partial_{q_i}v$. Only derivatives of terms involving $q_i$ contribute.

Here are details that allow passage from such divergences to $F=e_0-p_0^2/2-\mathbb E(e_0-p_0^2/2)$. In the position block $[-l,l]$, $l\ge3$, the $L^2$ closure of the span of $D_i v$ for $-l<i<l$ and $v\in C_c^\infty$ of the whole block is the orthogonal complement of functions of the two end positions. In fact the block density is positive, smooth, and has interior log derivative $-U_i/T$ by the transfer kernel. Orthogonality means that the distributional derivative of the annihilating function in each interior coordinate vanishes. Conversely any end function is orthogonal. By the fixed-block estimate, (10) extends to $F-\mathbb E[F\mid q_{-l},q_l]$ in the limiting seminorm.

The conditional term vanishes in that seminorm as $l\to\infty$. Its $L^1$ norm is bounded by the Hilbert–Schmidt norm of $K_0^{l-1} B_F K_0^{l-1}$, where $B_F$ inserts $F$ in the two central edges of the normalized transfer kernel. Indeed in the joint density after conditioning, the denominator cancels against the endpoint density. It remains to integrate the absolute kernel against $\psi(x)\psi(y)$. This bound decreases exponentially since the top-to-top matrix element is zero. The fourth moment of the conditional expectation is bounded by Jensen, so the $L^2$ norm decreases exponentially as well. The fixed-block factor $O(\sqrt{2l+1})$ does not affect convergence.

Finally $(p_0^2,e_0)_*=T^2$ by Gaussian independence. Combining this with (10) for the potential part shows
$\ell(e_0)=c\chi/T^2$. The left side is the limit of $M$. This identifies every subsequence and proves the stated replacement.
