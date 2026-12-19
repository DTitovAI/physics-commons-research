# Two profiles, a spatial penalty and a third uniform-sampling branch

All logs are natural. Use precisely the odd torus, finite $K>K_c$, $m=m_*(K)$ and majority-conditioned laws $P_b$ of [PC-90422](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90422). The symmetric uniform-sampling formula has already been proposed by [Qian and Yu in issue 3959](https://github.com/OpenRSI-Foundation/physics-commons/issues/3959). This proof uses their contour estimates. My claims concern the following extensions.

## 1. Statement

Fix $0<\theta<1$. Give the unit torus a bounded nonnegative intensity $w$ constant on a fixed finite regular square grid. In each cell $Q$ choose $\lfloor L\int_Q w\rfloor$ distinct sites uniformly, independently across cells. This includes uniform fixed-size sampling by using one cell. More generally the counts divided by $L$ can converge in probability to those integrals, with conditional sampling as above. Optionally pass each observed spin independently through the same fixed stochastic channel $W$ to a finite alphabet, including the identity channel. Delete identically impossible symbols. Put
$$
 p_b(y)=\sum_{s=\pm1}(1+bms)W(y|s)/2,\quad
 c(b,b')=-\log\sum_y p_b(y)^\theta p_{b'}(y)^{1-\theta}.
$$
For each realized set $E$, use $P_b^E$ for the observed law including this channel. Then
$$
 -L^{-1}\log\sum_y P_+^E(y)^\theta P_-^E(y)^{1-\theta}
 \ \longrightarrow\
 \inf_{f,g}\left[\theta P(f)+(1-\theta)P(g)+
                  \int w(x)c(f(x),g(x))\,dx\right]             \tag{1}
$$
in probability over the sampling. Here $P$ denotes the anisotropic perimeter of [geometry.md](geometry.md), in the norm of dual inverse correlations. The infimum uses polygonal signs $f,g$ with $|\{f=+\}|\ge1/2$ and $|\{g=-\}|\ge1/2$. The two budgets refer to the whole torus, even where $w=0$.

For $w=a$ constant, put $A=ac(+,-)$ and $\lambda=\min(\theta,1-\theta)$. The limit is
$$
 \boxed{\min\{A,\ 2\tau\lambda+A/2,\ 2\tau\}}.                   \tag{2}
$$
The middle regime is strictly optimal for $4\tau\lambda<A<4\tau(1-\lambda)$. It uses a stripe in just one of the two profiles. At $\theta=1/2$ the interval collapses. With the identity channel we then recover the original $\kappa_K$ and the Qian–Yu formula. A binary flip probability $q$ simply replaces $m$ by $(1-2q)m$ in the sampling cost, leaving the surface cost unchanged.

## 2. Approximation conventions

A polygon with majority area below $1/2$ by at most $\eta$, or tied, can be given strict majority at perimeter cost $O_K(\sqrt\eta)$ and area change $O(\eta)$ for positive small $\eta$. Set a translated square of area $6\eta$ entirely to the required sign. When needed its average gain over translations is at least $3\eta$ by the opposite area fraction. The added perimeter is at most the square perimeter, since old boundary segments inside it disappear. Resolve contacts locally, with arbitrarily small extra length and area. After strict margins are obtained, disjoint simple polygonal boundaries and rational vertices suffice by small perturbation, using periodic lifts at the seams. These operations change the integral by arbitrarily little since $w,c$ are bounded. Hence strict rational profiles suffice in the infimum and small majority errors in the lower bound for the rate are harmless.

On any further fixed regular refinement, the sampling counts $N_Q$ satisfy $N_Q/L=\int_Qw+o_{\mathbb P}(1)$ simultaneously by hypergeometric variance, and sampling is again independent uniform within cells conditional on those counts. Work with typical counts so their sum is $O(L)$ and the probability of inclusion of a given site is at most $C_w/L$ for large $L$, increasing $C_w$ by a constant. Rounding a cell changes its site fraction by $o(1)$. All grids are fixed before taking the large-volume limit.

## 3. Bounding the overlap from above

Take the classes of geometry (1) for both signs, with exceptional cost $C$ so large that $C\min(\theta,1-\theta)$ exceeds a constant-profile bound. Split the two data laws into subprobabilities. By subadditivity of powers below one, the overlap is bounded above by the sum of pair overlaps. Hölder bounds every term involving an exceptional part by an exponentially negligible quantity.

For one pair of classes let $U,V$ be their data sublaws and $z_Q,z'_Q$ their cell signs. Define $G(y)$ as the sum, over sampled sites, of $\log(p_{z'_Q}(y_i)/p_{z_Q}(y_i))$. These ratios are bounded and strictly positive before taking logs, since $m<1$ and impossible symbols were removed. Hölder gives
$$
 \sum_y U(y)^\theta V(y)^{1-\theta}
 \le\left(\sum_y U(y)e^{(1-\theta)G(y)}\right)^\theta
     \left(\sum_y V(y)e^{-\theta G(y)}\right)^{1-\theta}.
$$
For a fixed spin configuration of the first class the first weighted factor before the outer power is a product of positive one-site functions averaged over channel outputs. Its expectation over conditional sampling in a cell is at most the cell mean of that function raised to $N_Q$, by Maclaurin's inequality for elementary symmetric means. The log of this mean is uniformly Lipschitz in the cell spin average (positive affine function before the log). At the target mean $m z_Q$ it equals $-c(z_Q,z'_Q)$. The second factor gives the same target at $m z'_Q$.

Integrate over the configurations retaining each class mass. The weighted error in the exponent divided by $L$ is $O(\eta)+o(1)$ by geometry (1), the count estimate and bounded $w$. Markov's inequality permits an extra $e^{L\eta}$ simultaneously for all finitely many classes and pairs with probability tending to one. The resulting cost is at least the expression in (1) for the two witnesses up to $O(\sqrt\eta)+o(1)$, replacing grid colors by witnesses and correcting any small majority error as in Section 2. This proves the lower bound on the rate.

## 4. Bounding the overlap from below

Fix strict rational profiles and use geometry (2) for each on a common fine grid, with $\eta$ small relative to their margins. The resulting events have majority margins proportional to $L^2$. We detail the extension of [Qian and Yu, Section 7](https://github.com/QingyunQian/OpenProblemHunter/blob/28f81cad45a580fa7a6b5806729fe838ad0b577a/problems/PC-090422-ising-visibility/README.md) to the area-weighted error of general profiles.

Write $F$ for one supplied event, and $h_i$ for the Ising conditional center mean given the exterior of a fixed radius $R$ box about $i$. Then $|h_i|\le m_R$, where $m_R\downarrow m$. Within each cell $\bar h_Q$ and $\bar s_Q$ differ by at most $\eta$ except with probability $e^{-\Omega(L^2)}$ by the separated-box coloring in geometry Section 2 applied to centered variables. Intersect with these good events, obtaining $F'$ of the same exponential cost. On it,
$$
 L^{-2}\sum_i |h_i-mz_{Q(i)}|
 \le 2(m_R-m)+2\eta+o(1).
$$
Indeed $|h-mz|\le 2(m_R-m)+m-zh$.

Under typical counts the expected number of pairs of sampled sites within distance $2R+2$ is $O_{R,w}(1)$ by sampling without replacement. Use the full boxes for isolated sites and just the sites themselves for the exceptional $o_{\mathbb P}(L)$ observations. Project $F'$ to the exterior of this union. Every completion of such an exterior still has the required majority, since only $O_R(L)$ spins can change. For the law conditioned on $F'$, average also over sampling independently. The expected summed error $|h_i-mz_{Q(i)}|$ on isolated centers is bounded by $C_w L[2(m_R-m)+2\eta+o(1)]$. For any $\zeta>0$ choose $R$ sufficiently large and $\eta$ sufficiently small. Two applications of Markov's inequality imply that, with sampling probability at least $1-\zeta-o(1)$, exteriors of unconditional mass at least $\Pr(F')/2$ admit a completion in $F'$ and have total isolated error at most $\zeta L$. Indeed the isolated means are determined by the exterior itself.

Use ordinary Gibbs conditionals on these exteriors. The isolated boxes are mutually separated and separated from the exceptional sites. On each such center both spin probabilities have logs Lipschitz in the conditional mean, uniformly by finite energy. For exceptional sites every prescribed joint spin pattern has probability at least $(1+e^{8K})^{-j}$ for $j$ sites by the conditional chain rule. Consequently the full spin law on the sample dominates the product of the target spin laws pointwise times
$\exp[-L(P(f)+\eta+O_K(\zeta)+o_{\mathbb P}(1))]$, absorbing constant factors. A stochastic channel preserves pointwise domination. Use the same reasoning for $g$ and intersect the two good sampling events. The overlap of the two product laws is exactly $\exp(-\sum_Q N_Q c(z_Q,z'_Q))$. Send the tolerances to zero at fixed target margins and then take the infimum. This proves (1).

## 5. Evaluating and distinguishing the regimes

A polygonal color with smaller area $u$ has $P\ge 4\tau u$. Indeed, nontrivial winding forces at least two units of total sup length by mod-two cancellation. Otherwise the smaller area is bounded by the sum of areas of the lifted disks. A closed curve of sup length $l$ has widths in $x+y,x-y$ summing to at most $l$, by total variation, so bounds area at most $l^2/8$. Thus the total sup length is at least $\sqrt{8u}\ge4u$ in that case. Use $\xi\ge\tau\|\cdot\|_\infty$.

Let $u=|\{f=-\}|$ and $v=|\{g=+\}|$. The forward disagreement area is at least $1-u-v$ and the reverse cost is nonnegative. For uniform $w$ this gives the affine lower bound $4\tau[\theta u+(1-\theta)v]+A(1-u-v)$ on the square $[0,1/2]^2$. Its four corners are attained by two constants, a half stripe on one side, or the same half stripe on both sides, allowing ties by Section 2. This yields (2), even for channels for which the forward and reverse costs differ.

In contrast, concentrate the same total sampling intensity on a grid square of side $s<1/2$. Matching the two colors on that square by placing a single minority island in the less weighted profile gives cost at most $4s\tau\lambda$. For $A\ge4\tau$ this is strictly smaller than the uniform value $2\tau$. Thus the distribution of sampled locations matters on the exponential scale.

## 6. Almost sure convergence for prescribed sample counts

There is also a strengthening in the original setting. When the original grid counts are deterministic as above, convergence in (1) holds almost surely under **any** coupling across sizes, including for the original visibility. To check concentration one needs a finite-energy statement after majority conditioning.

Fix at most $O(L)$ other spin values and one still unobserved site $i$. In either majority law, each possible spin at $i$ has conditional probability at least a constant $c_K>0$ independent of the pattern for all sufficiently large $L$. To see this, send configurations having the undesired value at $i$ to the desired value by a single flip whenever allowed. If the flip would destroy the specified majority then $|M|=1$ and $i$ carries its sign. Also flip a uniformly chosen unobserved site of the opposite sign, of which there are at least $L^2/3$. Each move changes log weight by at most $16K$ in absolute value. At a target there is at most one single-flip preimage and at most $L^2$ two-flip preimages, each of the latter sending at most $3/L^2$ of its weight. Hence the ratio of total undesired to desired weight is at most $4e^{16K}$. The estimate survives averaging over previous noisy observations. Every retained output symbol therefore has uniformly positive conditional probability.

Adding a sampled site multiplies the overlap by a weighted average of conditional single-site overlaps, between a fixed positive constant and one by this bound and Hölder. Thus replacing one site changes the raw log overlap by at most a constant. Expose the prescribed ordered draws within cells. Two choices of the next site admit a coupling of the remaining samples by transposing these choices, so the final subsets differ by at most one replacement. The exposure martingale with $O(L)$ bounded differences gives tails at most $2\exp(-c t^2 L)$ for deviations by $t>0$ of the normalized log overlap around its expectation. This normalized variable is uniformly bounded by the same addition estimate. Convergence in probability therefore gives convergence of expectations, and summability gives the claim. For random grid counts with only convergence in probability, (1) remains the stated conclusion.
