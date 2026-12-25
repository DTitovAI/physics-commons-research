# The order-N term of planar logarithmic transport with an arbitrary prescribed density

## 1. The statement and the normalization

Let $\rho$ be a probability density on $\mathbb R^2$ with
$$
 \int\rho\log_+\rho<\infty,\qquad
 \int \log(2+|x|)\rho(x)\,dx<\infty . \tag{1}
$$
Use natural logarithms, $\log_+r=\max(0,\log r)$, $0\log0=0$. Write $I(\rho)=\iint-\log|x-y|\,\rho(x)\rho(y)\,dx\,dy$. Let $F_N(\rho)$ be the infimum of the expected **ordered** sum $\sum_{i\ne j}-\log|x_i-x_j|$ over joint laws with every marginal $\rho\,dx$. Put
$$
 c_N(\rho)=\frac{F_N(\rho)-N^2 I(\rho)+(N/2)\log N}{N},
 \qquad c_k=c_k({\bf1}_{[0,1]^2}).
$$

**Theorem.** Under (1),
$$
 \lim_{N\to\infty} c_N(\rho)=C_{\log,2}-\tfrac12\int \rho\log\rho,\qquad
 C_{\log,2}=\lim_{k\to\infty} c_k. \tag{2}
$$
This includes the $L^{1+\epsilon}$ hypothesis of [PC-9153](https://openrsi.foundation/openrsi-physics/commons/p/PC-009153/) because $\log_+r\le r^\epsilon/\epsilon$. It gives the planar formula in [Cotar and Petrache, Remark 1.7, (1.10)](https://arxiv.org/pdf/1707.07664#page=5). We use two external results, the planar Gaussian case of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf) and the uniform-to-periodic equality of [Lauritsen, Theorem 2.1](https://arxiv.org/pdf/2103.07975#page=3). The latter concerns the uniform constant. Here the tasks are localization at a rough marginal and construction of a joint law with that marginal exactly. Gaussian splitting and padding build on my [#4419](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) and [#4422](https://github.com/OpenRSI-Foundation/physics-commons/issues/4422) for different Riesz problems. We include the needed estimates.

The negative part of the entropy is finite: with $h=(2+|x|)^{-3}$, on $\rho<1$ use $\rho\log(1/\rho)\le\rho\log(1/h)+h/e$. The negative part of the interaction is controlled by the log moment. The positive part of the potential is bounded uniformly, since for $a\ge0$ and $0<r<1$
$$
 a\log(1/r)\le a\log_+a+1/r . \tag{3}
$$
This follows from convex duality for $a\log a$ and the last term is locally integrable in dimension two. Thus $I$ is finite. Independent sampling is admissible with finite cost. The infimum is attained by tightness of couplings with fixed marginals and lower semicontinuity after adding the one-body terms $\log(2+|x_i|)+\log(2+|x_j|)$ to each pair. Their integral is fixed.

It is equivalent to prescribe the expected counting measure $N\rho\,dx$ and an almost sure count $N$, then uniformly permute the sites. At scale $y=\sqrt N x$, the expected measure becomes $\rho(y/\sqrt N)\,dy$. The expected pair cost minus its background integral, divided by $N$, at this scale equals the objective for $c_N(\rho)$. Each logarithm is shifted by $-\tfrac12\log N$, with $N(N-1)$ terms in the pair sum versus $N^2$ in the background. This explains the sign of the correction.

## 2. A Gaussian inequality for arbitrary point counts

Let $\Lambda$ be the triangular lattice of covolume one. For $t>0$ put
$$
 \theta(t)=\sum_{v\in\Lambda}e^{-t|v|^2},\qquad
 f_t(d)=d\,\theta(t/d)\quad(d>0),\qquad f_t(0)=0 .
$$
This is continuous and convex in $d\ge0$ since $d e^{-b/d}$ is convex for $b\ge0$, and the series is locally uniformly convergent at finite positive densities with a continuous extension at zero.

For any $k$ points $u_i$ in a planar square of side $L\ge1$ write $H=\sum_{i,j}e^{-t|u_i-u_j|^2}$, including the diagonal. Put $B=L+\sqrt L$. Then
$$
 (1+\eta_t(L))H\ \ge\ B^2 f_t(k/B^2),\qquad
 0\le\eta_t(L)\le C_t L^2e^{-tL}\quad(L\ge1). \tag{P}
$$
To see this, repeat the square at periods $B$ in both directions. The all-image sum per period, including the diagonal, is at least $k\theta(tB^2/k)$ by the planar Gaussian inequality of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf). Indeed rescale the periodic configuration to unit density. For each fixed pattern the Gaussian energy per site in expanding disks equals its period average, by first truncating the distance, removing a boundary strip of vanishing area fraction, and then using the uniformly summable tails over translates of that period. For coincident points approximate by distinct points in the square and use continuity of the sums. The case $k=0$ is immediate.

For image indices with maximum norm $j\ge1$, all pair distances are at least $jB-L\ge j\sqrt L$, and there are $8j$ such indices. Their total contribution is at most $C_t k^2 e^{-tL}$. Partition into at most $4L^2$ unit or smaller squares. Counting ordered pairs within the same small square gives $H\ge e^{-2t} k^2/(4L^2)$. This absorbs the image error as in (P), uniformly even for unbounded occupancies.

## 3. Localization of the variance at fixed inverse scale

Consider any sequence of admissible finite-cost laws. Define in the original coordinates
$$
 D_N(t)=\frac1N\mathbb E\sum_{i\ne j}e^{-Nt|x_i-x_j|^2}
    -N\iint e^{-Nt|x-y|^2}\rho(x)\rho(y)\,dx\,dy .
$$
The objective including the scaling correction equals
$$
 \frac12\int_0^\infty (D_N(t)+e^{-t})\frac{dt}{t}. \tag{4}
$$
Indeed $-\log r=\tfrac12\int_0^\infty(e^{-tr^2}-e^{-t})dt/t$ for $r>0$. Each difference has a constant sign for fixed $r$, so absolute integrability after averaging follows from the integrability of $|\log r|$ in each finite-cost term. The self-term correction in (4) is positive.

Put $h_t(u)=\sqrt{4t/\pi}\exp(-2t|u|^2)$. Then $\int h_t(u)h_t(u-v)\,du=e^{-t|v|^2}$ and $\int h_t=\sqrt{\pi/t}$. With
$$
 Z_N(z)=\sum_i h_t(\sqrt N(z-x_i)),\qquad
 v_N(z)=\operatorname{Var} Z_N(z)
$$
one has $1+D_N(t)=\int_{\mathbb R^2}v_N(z)\,dz$. We claim for each fixed $t>0$ that
$$
 \liminf_N(1+D_N(t))\ \ge\
 \int_{\mathbb R^2}\left[f_t(\rho(z))-\frac\pi t\rho(z)^2\right]dz. \tag{5}
$$
The bracket is a single function, defined as zero at density zero. It lies between zero and $\rho$ by Poisson summation and the Gaussian inequality
$\theta(s)-\pi/s\le1$ for the triangular lattice. Only nonnegativity is needed here. For completeness, the upper bound also follows by applying (P) to independent uniform points in a square with $k/L^2\to d$: the expected diagonal is $k$ and the remaining expected sum is at most $k(k-1)\pi/(tL^2)$. Sending $L\to\infty$ gives $f_t(d)\le d+\pi d^2/t$. For the lower bound use $\theta(s)=(\pi/s)\sum_{q\in\Lambda^*}e^{-\pi^2|q|^2/s}$, with integer dual pairings.

Write $Q_L$ for the centered square of side $L$. Fix a Lebesgue point $z$ of $\rho$ with value $d<\infty$. Average $v_N$ over $z+Q_L/\sqrt N$, obtaining
$$
 V_{N,L}(z)=L^{-2}\int_{Q_L} v_N(z+u/\sqrt N)\,du .
$$
The integral of $V_{N,L}$ over $z$ equals $1+D_N(t)$. Uniformly in $u\in Q_L$, the mean of $Z_N(z+u/\sqrt N)$ tends to $d\sqrt{\pi/t}$ for fixed $L,t$. Indeed the absolute error is bounded by
$$
 C_{L,t}\int_{\mathbb R^2}e^{-t|w|^2}|\rho(z+w/\sqrt N)-d|\,dw=o(1)
$$
by the radial approximate identity theorem at Lebesgue points. This follows also by splitting into dyadic annuli, bounding averages up to a small physical radius by the Lebesgue-point error, and using the Gaussian tail times the total mass beyond it.

For the second moment retain just points with $w_i=\sqrt N(x_i-z)$ in $Q_l$, $l=L-2r$, where $r>0$ is fixed and $l\ge1$. Every summand is nonnegative. The product $h_t(u-w_i)h_t(u-w_j)$ is a Gaussian centered at their midpoint, of integral $e^{-t|w_i-w_j|^2}$. At least the fraction $1-e^{-4tr^2}$ of that integral lies in $Q_L$, since the disk of radius $r$ about the midpoint lies there. The mean count in the smaller square tends to $d l^2$ by differentiation. Apply (P) to each realization on side $l$, with $B=l+\sqrt l$, and use convexity in the count. This gives
$$
 \liminf_N V_{N,L}(z)\ge
 \frac{(1-e^{-4tr^2}) B^2}{L^2(1+\eta_t(l))}
     f_t(d l^2/B^2)-\frac\pi t d^2 .
$$
Take the positive part of the right side before integration, since $V_{N,L}\ge0$. Apply Fatou first in $N$, then in $L\to\infty$, then in $r\to\infty$ (integer sequences suffice). The left integral is independent of $L,r$ before the limits. This proves (5) without integrating either separate squared-density term.

## 4. Integrable bounds and the entropy correction

At $0<t\le1$ use $D_N(t)+e^{-t}\ge -1+e^{-t}$. At $t\ge1$ define $d_N(z)=\mathbb E\sum_i h_t(\sqrt N(z-x_i))^2$ and $u_N(z)=\sqrt{t/\pi}\,\mathbb E Z_N(z)$. Both are convolutions of $\rho$ with nonnegative kernels of integral one, by the two-dimensional scaling and the formulas for $h_t$. Since $v_N\ge0$ and $v_N\ge d_N-\pi u_N^2/t$,
$$
 D_N(t)\ge-\int\min(d_N,\pi u_N^2/t).
$$
On $u_N\le t^{1/4}$ the last integral over those points is at most $\pi t^{-3/4}$. The complementary set has area at most $t^{-1/4}$. Bound the part of $d_N$ from $\rho\le t^{1/8}$ by $t^{1/8}$ there, and integrate its remaining part over the whole plane. Thus
$$
 D_N(t)\ge-\pi t^{-3/4}-t^{-1/8}-\int_{\rho>t^{1/8}}\rho .
$$
The last term in absolute value integrates against $dt/t$ on $[1,\infty)$ to $8\int\rho\log_+\rho$. This proves an integrable lower envelope independent of $N$.

Define
$$
 A(s)=\theta(s)-1-\pi/s,\qquad
 C_*=\tfrac12\int_0^\infty (A(s)+e^{-s})\,ds/s . \tag{6}
$$
Poisson summation near zero and Gaussian decay of $\theta-1$ at infinity give absolute convergence. Now (5), Fatou in (4) for minimizing laws and $\int\rho=1$ imply
$$
 \liminf_N c_N(\rho)\ge
 \frac12\int_0^\infty\int_{\rho>0}\rho(z)[A(t/\rho(z))+e^{-t}]\,dz\,dt/t
 = C_*-\frac12\int\rho\log\rho. \tag{7}
$$
For the equality insert and subtract $e^{-t/\rho(z)}$. The absolute integral of the exponential difference in $dt/t$ is $|\log\rho(z)|$, and its signed integral with $e^{-t}$ first is $-\log\rho(z)$. This justifies the exchange of integrals even for unbounded densities on noncompact support.

## 5. Identifying the uniform constant on square tori

For the uniform probability on the unit square the scaling in §1 and symmetrization give $c_N$ equal to twice the uniform electron gas energy per particle at density one in the square of side $\sqrt N$, in [Lauritsen's conventions, §§1–2](https://arxiv.org/pdf/2103.07975#page=3). The factor two changes unordered to ordered sums and doubles the background subtraction. By Theorem 2.1 there, $c_N$ has limit $2e_{\rm per}$, twice the limiting minimum periodic energy per particle on square tori. In particular the finite $c_k$ are bounded. We show $2e_{\rm per}\le C_*$; (7) already gives the reverse inequality.

For a lattice $D$ of covolume $V$, its mean-zero periodic Green function for $-\Delta$ with source $2\pi(\delta_0-1/V)$ on the torus is
$$
 G_D(x)=\tfrac12\int_0^\infty
 \left[\sum_{p\in D} e^{-t|x-p|^2}-\frac\pi{Vt}\right]\,dt/t
 \quad (x\notin D).
$$
Poisson summation gives exponential convergence at zero, and the large-$t$ integral converges off $D$. Termwise Fourier coefficient evaluation is valid in $L^1$ since for $t\ge1$ the integral over a period of the absolute bracket is at most $2\pi/t$. The coefficient at nonzero dual frequency $q$ is $1/(2\pi V|q|^2)$ and the mean vanishes. Subtract the singularity using the integral in §3 to obtain
$$
 R_D=\lim_{x\to0}(G_D(x)+\log|x|)
   =\tfrac12\int_0^\infty
       [\theta_D(t)-1-\pi/(Vt)+e^{-t}]\,dt/t,
$$
where $\theta_D$ is the corresponding full theta sum. After subtraction dominated convergence holds at infinity by separating the origin from other lattice points, and near zero by Poisson summation and the cancellation of the two exponentials. Thus $R_\Lambda=C_*$. The formula is continuous as a basis varies locally among invertible bases of fixed determinant, by the same bounds with uniform lower singular values for the direct and dual bases.

Use $a=\sqrt{2/\sqrt3}$ and the triangular basis $(a,0),(a/2,\sqrt3 a/2)$. It has rectangular periods $(ma,0),(0,k\sqrt3 a)$ with $m,k$ positive integers. Take $m/k\to\sqrt3$, $k\to\infty$. Apply a diagonal determinant-one map taking this rectangle to a square of side $\ell=\sqrt{2mk}$, converging to the identity. The resulting lattice $D$ has covolume one and contains $S=\ell\mathbb Z^2$ with index $N=2mk$. Use the representatives of $D/S$ as a periodic trial. Then
$$
 \sum_{p\in D/S}G_S(x-p)=G_D(x)
$$
by grouping Gaussian sums, including the background. At $x=0$ after removing the singularity the left side gives $R_S+\sum_{p\ne0\text{ in }D/S}G_S(p)$. This is exactly twice the trial periodic energy per particle: each point sees the same differences, and the self term in Lauritsen's expression is $R_S/2=(\log\ell+R_{\mathbb Z^2})/2$. Thus $2e_{\rm per}\le\lim R_D=C_*$. This identifies $C_{\log,2}=C_*$ on the required square sequence.

## 6. Exact marginal blocks and continuity from above

For a finite measure $\mu$ of integer mass $k$ in scaled coordinates define a block by a random $k$-tuple of expected counting measure $\mu$. Its indirect cost is the expected ordered pair sum of $-\log|y-y'|$ minus the background integral for $\mu$. The costs add for independent blocks since all cross terms cancel exactly. For an independent sample from $\mu/k$ the cost is
$$
 k\iint\log |y-y'|\,d(\mu/k)(y)\,d(\mu/k)(y') .
$$
It is at most $k\log D$ on a set of diameter $D$. We use only submeasures of the scaled intensity, so the integrals are finite for each nonempty block by (1), (3) and scaling. Zero mass has zero cost.

For fixed integer $k\ge1$ write $d_k(g)$ for the infimum of the block cost on the unit square with $\mu=k g\,du$, $\int g=1$. If $g_i\to1$ in $L^1$ and the functions $g_i\log_+g_i$ are uniformly integrable, then
$$
 \limsup_i d_k(g_i)\le d_k(1)=k(c_k-\tfrac12\log k). \tag{8}
$$
To prove this, take an optimal uniform law with identical marginals and transform every coordinate independently conditionally on the original sample. At position $u$ keep it with probability $\min(1,g_i(u))$. Otherwise replace it by an independent sample from $h_i/b_i$, $h_i=(g_i-1)_+$, $b_i=\int h_i=\int(1-g_i)_+$, using no replacements if $b_i=0$. Each coordinate has precisely density $g_i$.

The singular potential of $h_i$ tends uniformly to zero. Outside a disk of radius $\eta<1$ its positive part is at most $b_i\log(1/\eta)$. Inside, (3) bounds it by $\int_{B_\eta}g_i\log_+g_i+2\pi\eta$, uniformly small as $\eta$ decreases. For each ordered pair the contribution with one specified coordinate replaced is bounded above, on the positive part, by this uniform potential bound: conditional on the replacement event its fresh sample is independent of the other final position, and the event's probability is $b_i$. Sum over the two possible replacements. On the event both original coordinates are kept, the loss of a negative contribution can increase cost by at most $2b_i\log\sqrt2$. Also the background integrals converge, since $|g_i-1|\le h_i+(1-g_i)_+$ and the second summand is bounded by one with mass $b_i$, so its absolute log potential tends to zero by the same split. This proves (8). Scaling a unit-square block to side $L$ adds $k\log L$ to its cost.

## 7. The main blocks

Fix $L\ge2$, independent of $N$, and partition physical space in $x$ into half-open squares of side $L/\sqrt N$. Each is a square of side $L$ in the scaled coordinates. In each square $Q$ let
$$
 m_Q=N\int_Q\rho,\qquad k_Q=\lfloor m_Q\rfloor .
$$
In a nonempty cell use the fraction $k_Q/m_Q$ of its entire intensity for a main block and retain the rest for §8. This leaves less than one unit of mass per square. Only finitely many main blocks are nonempty, and their optimal laws may be chosen independently. Let $g_Q$ be the conditional probability density on the unit square obtained by translating and rescaling $Q$. The contribution of the main blocks divided by $N$ is
$$
 \int \rho(x) H_{N,L}(x)\,dx,\qquad
 H_{N,L}(x)=\frac{d_{k_Q}(g_Q)+k_Q\log L}{m_Q}\quad (x\in Q),
$$
with value zero for $k_Q=0$. By independent sampling $H_{N,L}\le\log(\sqrt2 L)$.

At almost every $x$ with $d=\rho(x)>0$, for fixed $L$, $m_Q\to m=L^2d$. In the unit cell $g_Q\to1$ in $L^1$ and $g_Q\log_+g_Q$ are uniformly integrable along the sequence. Indeed use Lebesgue differentiation of both $\rho$ and $\rho\log_+\rho$ on the shrinking cells containing $x$; after rescaling to the unit square the two unnormalized functions converge in $L^1$ to constants. The cells need not be centered since a containing ball has comparable area. The normalizing averages tend to $d>0$, giving the assertion.

Any limiting integer count belongs to $\mathcal K(m)=\{k\ge0:k\text{ integer},\ m-1\le k\le m\}$. This includes both possibilities at integer $m$. Equation (8) and reverse Fatou for the probability measure $\rho\,dx$ imply
$$
 \limsup_{N\to\infty}\int\rho H_{N,L}
 \le\int\rho(x)\max_{k\in\mathcal K(L^2d)}
 \frac{k}{L^2d}\left(c_k-\tfrac12\log(k/L^2)\right)\,dx,\quad d=\rho(x)>0, \tag{9}
$$
where the expression for $k=0$ is zero and integration ignores the zero-density set. For positive $k$ in this range $1/2\le k/m\le1$. Therefore the integrand after removing the factor $\rho$ is bounded in absolute value by $C+\tfrac12|\log d|$. At fixed $d>0$ the maximum tends as $L\to\infty$ to $C_*-\tfrac12\log d$. Dominated convergence applies.

## 8. The remaining mass on an unbounded plane

At level $j=0$ denote the total remaining mass by $R_0$, and let $r_j=R_j/N$. At levels $j=1,\ldots,J=\lceil\log_2 N\rceil$ group four adjacent cells of the preceding level into one, coherently in a dyadic grid. From each combined remainder take its integer part as a proportional submeasure and use independent samples within that block. The leftover in each cell again has mass below one. Only finitely many nonzero integers occur. The cost of the generated blocks divided by $N$ is bounded above by
$$
 \sum_{j=1}^J(r_{j-1}-r_j)\log(\sqrt2\,2^j L)
 \le r_0\log(\sqrt2 L)+(\log2)\sum_{j=0}^{J-1}r_j. \tag{10}
$$
At level zero, for a fixed $L$,
$$
 \limsup_N r_0\le b_L=\int_{\rho>0}\rho\,\min(1,1/(L^2\rho)).
$$
This follows by writing the leftover fraction inside each cell as at most $\min(1,1/m_Q)$ and using differentiation. One has $b_L\log L\to0$. On $\rho\ge1/L$ the fraction is at most $1/L$, and on $0<\rho<1/L$ use $\rho\log L\le\rho|\log\rho|$.

For $T_j=\int_{|x|>2^{j/2}}\rho$, counting cells meeting the physical disk of radius $2^{j/2}$ and using the mass bound one per cell gives
$$
 r_j\le C/N+C2^{-j}/L^2+T_j. \tag{11}
$$
Indeed their number is at most $C(1+2^{j/2}\sqrt N/(2^jL))^2$. All other remainders are bounded by the original mass outside the disk. The log moment gives $\sum_j T_j<\infty$. Also $r_j\le r_0$. For the sum in (10), keep the first $K$ terms bounded by $K r_0$ and use (11) thereafter. Taking $N\to\infty$, then $L\to\infty$, then $K\to\infty$, shows that the upper bound in (10) vanishes in these limits.

The last $R_J$ is an integer. Make a single independent block from the entire remaining measure, if positive. Its normalized cost is at most
$$
 \tfrac12 r_J\log N+2\int\log(2+|x|)\,d\lambda_J(x),
$$
where $\lambda_J$ is the remainder in physical coordinates divided by $N$, with $\lambda_J\le\rho\,dx$ and mass $r_J$. This uses $|\sqrt N(x-y)|\le\sqrt N(2+|x|)(2+|y|)$. By (11) and $JT_J\to0$ for the summable nonincreasing tail, $r_J\log N\to0$. The last integral tends to zero by truncation of the integrable log moment. This step does not assume that distant fractional masses eventually lie in the same dyadic cell.

All blocks together have exactly $N$ points and the prescribed expected counting measure. After a random permutation and undoing the scaling they form an admissible plan. Equations (9)–(11) prove the upper bound in (2), and (7) gives the lower bound. No smoothness, bounded support, positive density floor or square integrability has been assumed.
