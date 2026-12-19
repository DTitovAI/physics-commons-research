# Quantitative local equilibration with only first absolute moments

Use the notation of the [proof](proof.md) and let $I(t)=\int_t^\infty\mathbb E b_0(s,J)^2\,ds$. All estimates concern the actual infinite-volume evolution. They require no information about relative entropy convergence along approximations of the dynamics.

## 1. A bound on the tail integral

For a cube $B$ of $n$ sites define
$$
 S=\sum_{i\in B}\sum_{X\ni i}|J_X|,\quad
 U=\sum_{i\in B} S_i(B),\quad L=n\log2+2\beta S .
$$
Then for any $H>0$ and $t>0$,
$$
 4I(t)\ \le\ \frac{4\beta\mathbb E U}{n}
   +\frac{\mathbb E[L\,1_{\{S>H\}}]}{n}
   +(1+n\log2+2\beta H)e^{2\beta H}
                       \sqrt{\frac{\beta M}{2t}}.                 \tag{3}
$$
The order for a desired tolerance is to increase the cube, fix it and increase $H$, and finally increase time. Heavy tails of the disorder can make the resulting scale very large.

To prove this, let $P_B$ be full conditional Gibbs resampling of $B$. One deterministic sweep through $B$, with the exterior fixed, puts at least $2^{-n}e^{-2\beta S}$ on each pattern, by multiplying the lower conditional probability at each site. The sweep preserves the Gibbs conditional. By the uniform minorization its TV contraction factor on that fibre is at most $1-e^{-2\beta S}$. Comparing the input and its Gibbs replacement to their swept versions and telescoping the sweep against the input gives
$$
       \|\mu_s-\mu_s P_B\|_{\rm TV}\le e^{2\beta S}\sum_{i\in B} b_i(s,J).
$$
In the telescoping identity for a product of kernels, use the differences $(P_i-I)$ followed only by the subsequent kernels, so the single-site distances refer to the same law. The comparison on fibres integrates exactly since the exterior law is shared.

Every conditional Gibbs probability is at least $e^{-L}$. For any law on the block its entropy relative to such a reference is at most $L$ and also at most $1+L$ times its TV distance, meaning $(1+L)\,\mathrm{TV}$. For the second bound keep the positive part of $x\log x$ and bound its slope up to $e^L$. Therefore the disorder-averaged conditional entropy of the block given its entire exterior, relative to the corresponding Gibbs law, is at most
$$
 \mathbb E[L\,1_{\{S>H\}}]+
       (1+n\log2+2\beta H)e^{2\beta H} n\sqrt{\mathbb E b_0(s,J)^2}.
$$

Tile arbitrarily large cubes by translates of $B$. In the large-cube entropy, replacing the free law by the product of block free laws costs at most twice beta times the sum of absolute weights crossing between tiles, bounded by $2\beta\sum_B U_B$. For a product reference, the entropy chain rule and convexity bound this entropy above by the sum of full-exterior conditional entropies relative to each block free law. Switching each reference to its true exterior Gibbs law costs at most $2\beta U_B$, including terms going outside the large cube. Dividing by volume and averaging gives the right side of (3) with $\sqrt{\mathbb E b_0(s,J)^2}$ at the end. Apply (2) at each $0\le s\le t$, use $I(t)\le I(s)$, then average in $s$ and use Cauchy–Schwarz and $I(0)\le\beta M/2$. This proves (3).

## 2. Future-uniform finite tests

For finite $W$ containing $i$, take a larger box $V$ containing $W$, and truncate the refresh at $i$ to the interactions inside $V$. For fixed $J$ put $a_j(t)=(\int_t^\infty b_j(s,J)^2 ds)^{1/2}$. Then
$$
 \sup_{s\ge t} d_{i,W}(s,J)
 \le 2\min(1,\beta S_i(V))+a_i(t)+2\sum_{j\in V}a_j(t).            \tag{4}
$$
In fact, for an event in $W$ the difference of its indicator and its truncated refresh has norm at most one and support in $V$. The forward equation bounds the absolute derivative of its expectation by $2\sum_{j\in V} b_j$. Compare the expectation at $s$ with its average over $[s,s+1]$ and use Cauchy–Schwarz. Replacing the truncated refresh by the true one at both stages gives the first term. The full difference in the average is bounded by $a_i(t)$. This proves (4) simultaneously for every such event. In particular
$$
 \mathbb E\sup_{s\ge t} d_{i,W}(s,J)
 \le 2\beta\mathbb E S_i(V)+(1+2|V|)\sqrt{I(t)}.
$$
Thus (3) provides a deterministic choice of growing windows. For instance for the centered radius-$k$ observation box choose a larger box making the first term at most $2^{-2k}$, then choose increasing times $t_k\ge k$ making the second at most $2^{-2k}$. Markov's inequality and Borel–Cantelli give almost sure convergence to zero of the future supremum along these windows. Use the $k$th box at times in $[t_k,t_{k+1})$. This compares one refresh on an expanding set of observed spins. It does not assert uniform convergence over all exterior configurations.

For any fixed interval length $u>0$, the same local forward equation gives
$$
 \sup_{0\le v\le u}\|(\mu_{t+v}-\mu_t)_W\|_{\rm TV}
       \le \sqrt{u}\sum_{j\in W} a_j(t).
$$
This local time continuity at large times does not compare arbitrarily widely separated times without a further rate estimate.
