# Disjoint bands and logarithmic decay

We use the notation and all basic whole-space hypotheses of [the pressure and flux proof](proof.md). Put $a(x)=|u(x)\times\omega(x)|/|\omega(x)|$ where $\omega\ne0$ and zero elsewhere. This measures the velocity perpendicular to the vorticity. One may further decrease $a$ to $b/|\omega|$ using the positive projection defined there.

## Independent radial and transverse costs

Let $R_j=2^j$ and suppose that for large $j$
$$
 A_{R_j}\le C R_j^{4/3}F_j,\qquad
 \sup_{|x|>R_j}a(x)\le C R_j^{-2/3}G_j,\qquad
 F_j,G_j>0.                                                         \tag{10}
$$
Essential suprema suffice. Assume $R_j^{4/3}F_j=o(R_j^2)$ and $R_{j+1}^{4/3}F_{j+1}\ge 2 R_j^{4/3}F_j$. Then
$$
 \sum_j \frac1{F_j G_j^2}=\infty\quad\Longrightarrow\quad u=0.          \tag{11}
$$
In fact (10) may be required on any infinite increasing subsequence of indices with the factor-two separation between consecutive selected costs and divergence along that subsequence.

Suppose $D>0$. For a selected $j$ use
$$
 \tau_j=\frac{D}{4C_0 C R_j^{4/3} F_j}
$$
with the upper bound in (10) replacing $A_{R_j}$ in the choice of level. Inequality (6) still costs at most $D/4$ and the last term of (8) is still $o(D)$. Thus (9) holds on $S_{\tau_j}$. Since $b\le a|\omega|$, this forces
$$
 \int_{|x|>R_j,\ \tau_j<h<2\tau_j}|\omega|^2
 \ge \frac{D^2}{64 C_0 C^3 F_jG_j^2}.                              \tag{12}
$$
The bands in $h$ are disjoint. Summation contradicts finite enstrophy. The exterior balls themselves are nested, so dropping the level localization before this summation would need a different argument.

## Consequences

1. If $|u(x)|\le C|x|^{-2/3}L(|x|)$, with $L\ge1$ eventually nondecreasing and $L(2r)/L(r)\to1$, take $F_j=G_j=L(2^j)$. The supremum over the exterior is controlled by a geometric series or by the eventual ratio bound $L(2r)/L(r)\le2^{1/3}$. The same ratio condition gives $L(r)=o(r^{2/3})$. The criterion is
$$
 \int^\infty \frac{dr}{r L(r)^3}=\infty .
$$
The integral test follows by comparison on dyadic intervals. This proves Theorem 2, including further fixed iterated logarithms by successive substitutions. At $L(r)=(\log r)^\beta$ it covers all $0\le\beta\le1/3$ and arbitrary finite prefactors. A stronger decay is covered by comparison.

2. Suppose the radial component belongs to weak $L^{9/2}$ with no restriction on the size of its norm. The layer-cake formula gives $\int_{R<|x|<2R}|u_r|\le C R^{7/3}$, so $F_j=1$ works. In this case the perpendicular component alone may be as large as $C r^{-2/3}(\log r\log\log r)^{1/2}$ for large $r$. The analogous statement with any fixed number of iterated logarithms follows as above. This is not an unconditional weak $L^{9/2}$ velocity theorem.

3. More generally, take annular mean radial speed $O(R^{-\alpha})$, $0<\alpha\le1$, and perpendicular speed $O(r^{-\gamma})$, $\gamma>0$. The criterion gives zero whenever $\alpha+2\gamma\ge2$. Indeed $F_j=R_j^{2/3-\alpha}$ and $G_j=R_j^{2/3-\gamma}$ work. Large velocity parallel to vorticity costs nothing in the second bound.

## A version requiring only shell averages

There is another consequence of (1) without any pointwise transverse control. Assume $F_j$ as in (10), with $F_j\ge1$ and $R_j^{4/3} F_j$ growing by at least a factor of two. Set
$$
 Z_j=\int_{R_j<|x|<2R_j}|\omega|^2,\qquad
 \overline a_j^2=
 \frac{\int_{R_j<|x|<2R_j}|u\times\omega|^2}{Z_j}
$$
with ratio zero if $Z_j=0$. Suppose $\overline a_j\le C R_j^{-2/3}G_j$. If $R_j^{4/3}/G_j^2$ grows by a factor at least $1+\delta$ for some $\delta>0$, then divergence in (11) again gives triviality. Indeed (1) gives, on a nonzero solution,
$$
 \frac{cD^2}{F_jG_j^2}\le C^3 \sum_{k\ge j}
 \frac{R_j^{4/3}G_k^2}{R_k^{4/3}G_j^2}Z_k .
$$
The weights are bounded by $(1+\delta)^{j-k}$. The sum over all large $j$ is finite by Tonelli. Thus, for example, the same borderline iterated-logarithm criterion holds for the radial mean and the enstrophy-weighted transverse root mean square, even if large pointwise spikes occur. The stronger band inequality (12) is not used for this version.
