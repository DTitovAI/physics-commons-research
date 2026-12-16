# A quantitative version at every temperature

Use the notation of [proof.md](proof.md). Constants below may depend on $d,\beta,\sigma$, never on a time, torus size or exterior spin pattern.

## Block comparison in TV

Fix a side-$L$ cube with $n=L^d$ sites, in the lattice or in a torus of side at least $3L$. Order its vertices lexicographically. Let $U$ be the maximum, over the cuts just before a vertex, of the sum of $|K_e|$ over internal edges crossing that cut. Write $V$ for the maximum, over block vertices, of the sum of $|K_e|$ incident to one vertex, including exterior edges. Set
$$
 C_L=2\exp(4U+2V),\qquad M_L=n\log 2+2\sum_{e\ {\rm touching\ the\ cube}}|K_e|.
$$
For arbitrary exterior spins let $\pi_B$ denote the corresponding Gibbs law in the cube. For any probability $\lambda$ inside,
$$
 \|\lambda-\pi_B\|_{\rm TV}
 \le C_L\sum_{x\in B}\|\lambda-\lambda P_x\|_{\rm TV},\qquad
 {\rm Ent}(\lambda\mid\pi_B)
 \le (1+M_L)\|\lambda-\pi_B\|_{\rm TV}.                \tag{W1}
$$
Indeed set $f=\lambda/\pi_B$. By Jensen the TV norm is bounded by half the sum of $\pi_B(a)\pi_B(b)|f(a)-f(b)|$ over ordered pairs. Join $a$ to $b$ by replacing coordinates in order and use the triangle inequality. For a directed flip at vertex $i$ from configuration $z=(b_{<i},a_{\ge i})$, the complementary configuration $w=(a_{<i},b_{\ge i})$ recovers the pair given $z,i$. All energy terms cancel in the product comparison except crossing bonds. Hence the pair weight is at most $e^{4U}\pi_B(z)\pi_B(w)$. Sum over $w$ and use $P_i(z,z^i)\ge \tfrac12 e^{-2V}$. For a heat bath
$$
 \|\lambda-\lambda P_i\|_{\rm TV}
   =\tfrac12\sum_z\pi_B(z)P_i(z,z^i)|f(z)-f(z^i)| .
$$
This proves the first estimate. For the second use $\pi_B(z)\ge e^{-M_L}$, drop the nonpositive terms for $f\le1$, and bound $f\log f$ on $[1,e^{M_L}]$ by $(1+M_L)(f-1)$. The positive mass difference is TV.

Conditioning the actual spin law on the exterior and integrating gives (W1) with $b_B$ and $D_x$ in the first inequality. The second bounds the average conditional entropy by $(1+M_L)b_B$. No conditioning on the spins changes the deterministic bounds $C_L,M_L$ for given bonds.

Each cut has at most $dL^{d-1}$ crossing edges, since each line parallel to a coordinate axis intersects a prefix in an initial segment. For every fixed $p\ge1$,
$$
 \|C_L\|_{L^p(J)}\le C_p L^d e^{C_p L^{d-1}},\qquad
 \|1+M_L\|_{L^p(J)}\le C_p L^d .                        \tag{W2}
$$
For the first bound, dominate each exponential of a maximum by a sum over $n$ candidates, use independence within each cut or star and the Gaussian absolute exponential moment, then use Hölder between the two maxima. Each maximum exponential has norm at most $n^{1/(2p)}$ times the bound for one candidate in $L^{2p}$. The stated power is deliberately loose. In $d=1$ the exponential factor is bounded independently of $L$.

## A surface error paid once

Tile a torus of side a multiple of $3L$ by these cubes. Write $E_\partial$ for the sum of $|K_e|$ over edges between cubes, each counted once. For its current law $\lambda$,
$$
 {\rm Ent}(\lambda\mid\pi)
 \le \sum_B \mathbb E_{\lambda}
 {\rm Ent}(\lambda(\cdot\mid s_{B^c})\mid\pi_B^{s_{B^c}})+ 6E_\partial.  \tag{W3}
$$
Here the first conditional argument refers to the spins in $B$. To check constants, first replace $\pi$ by the product of the internal free-boundary laws. This costs at most $2E_\partial$ in log density. The entropy relative to the product is bounded above by the sum of the full-exterior conditional entropies relative to those free laws by the chain rule and convexity. Replacing the free laws by the conditional laws costs at most **another** $4E_\partial$ by this route. This gives (W3).

On taking means and dividing by volume the boundary term costs $6d\mathbb E|K_e|/L$. By (W1), stationarity and Cauchy–Schwarz the remaining cost is at most $\|(1+M_L)C_L\|_2\sqrt{A_m(t)}$. By (1) and monotonicity of $H_m$, averaging over $[0,t]$ gives
$$
 H_m(t)\le C/L+C L^{2d}e^{C L^{d-1}}t^{-1/2}.          \tag{W4}
$$
In (2) take $m$ along multiples of $3L$, at fixed $L,t$. For large $t$ choose $L$ a sufficiently small constant times $(\log t)^{1/(d-1)}$ for $d\ge2$, or $t^{1/6}$ for $d=1$, rounding down. Thus
$$
 \int_t^\infty A(s)\,ds\le
 \begin{cases}
 C(\log t)^{-1/(d-1)},&d\ge2,\\
 Ct^{-1/6},&d=1.
 \end{cases}                                             \tag{W5}
$$

## All future times

For any side $R$, use (W1), Cauchy–Schwarz, (W2) and (4):
$$
 \mathbb E\sup_{s\ge t} b_{B_R}(s)
 \le C R^{2d}e^{C R^{d-1}}
 \left(\int_{t-1}^\infty A(s)\,ds\right)^{1/2}.          \tag{W6}
$$
To pass between time scales, if $B\subset B'$ then $P_{B'}P_B=P_{B'}$ by consistency. Thus $b_B\le2 b_{B'}$ by contraction and the triangle inequality.

For $d\ge2$ take $t_j=\exp(\exp j)$ and $R_j=\lfloor c(j+1)^{1/(d-1)}\rfloor$ with $c$ so small that $C c^{d-1}<1/(4(d-1))$ in (W6). The right side at $(t_j,R_j)$ is summable in $j$. In dimension one take $t_j=2^j$, $R_j=\lfloor 2^{(j+1)/48}\rfloor$. Now the large-$j$ bound is a constant times $2^{-j/24}$. In either case the corresponding nonnegative suprema tend to zero almost surely. For $t_j\le t<t_{j+1}$ the target cube lies in $B_{R_j}$, proving Theorem 2.

There is a larger scale for times sampled uniformly from $[t,2t]$. Indeed (W1) and (1)–(2) give the same right side as (W6) with the square root replaced by $C/\sqrt t$ for the time-averaged expected defect. In $d\ge2$ sides up to $c'(\log t)^{1/(d-1)}$ with $c'$ small are then allowed. This statement has a weaker time quantifier.
