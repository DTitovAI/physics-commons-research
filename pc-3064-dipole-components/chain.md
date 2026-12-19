# Chain obstruction and the critical sector

Set $b=k-2$ **in this file**. Use particle positions $0\le x_1\le\cdots\le x_N<L$ with multiplicities. Holes obey the same move rule, so one can switch to them whenever useful. Reflection $i\mapsto L-1-i$ also preserves component sizes.

## 1. An exact invariant

For every integer $c$ define
$$
 M_c=\min_{0\le j\le N}\left\{\sum_{a=1}^j x_a-bj(j-1)/2-cj\right\}.
$$
These minima are invariant for all allowed moves. To compare two fillings of a window of width $k$, temporarily ignore the capacity **for the comparison only**. While there are two particles strictly inside the window, move one left by one and one right by one, taking the left particle to the left and the right particle to the right, allowing equal starting sites. The sum of squares strictly increases. At termination all particles except possibly one are on the endpoints. The local charge and first moment uniquely fix this terminal multiset by division with remainder by $k-1$ after shifting to the left endpoint.

Each spreading step decreases by one exactly the prefix sums between the first index at the left chosen position and the last index at the right chosen position, including the former index and excluding the latter. For all such $j$ the old gap $x_{j+1}-x_j$ is at most $k-3=b-1$. A minimizing interior index needs gap at least $b$, by comparing to the two adjacent indices. By integrality no decreased prefix can go below the old minimum, and no minimizer was touched. Both initial multisets therefore have identical minima. Shorter windows embed in one of width $k$ for $L\ge k$.

There is also an exact dual form
$$
 M_c=\min_{0\le l\le N} F_l,\qquad
 F_l=\frac b2 l(l+1)-\sum_{i=0}^{L-1}(c+bl-i)_+ n_i .
$$
Indeed $bj(j-1)/2=\max_{0\le l\le N}(blj-bl(l+1)/2)$ on integers. For fixed $l$ the optimal prefix includes all negative terms of $x_a-c-bl$.

## 2. Critical filling

Suppose $N/L\to 1/b$ in the interior of the capacity interval, with $N\le L/b+O(1)$ and $X/(NL)\to 1/2$. We prove $D_{\max}/D\to0$. It suffices on every subsequence to find a further subsequence and deterministic integers $c_L$ for which the largest atom of $M_{c_L}$ tends to zero. In fact a whole component has just one value. Convergence in distribution after deterministic centering and positive rescaling to an atomless limit implies the atom bound, by tightness and closed small intervals.

Use the tilted product means of [probability.md](probability.md), conditioning on both exact totals. Write $e=(1/b-N/L)_+$. Reflect if necessary so that the slope parameter $\theta_1$ in the tilt is nonnegative. With $a=(\log Z)''(\theta_0)\theta_1\ge0$, Taylor expansion and the exact mean constraint give, uniformly,
$$
 \mu_i=1/b-e+a(i/L-1/2)+O(a^2+1/L),\qquad a,e\to0.
$$
Set $t=bl/L$, $r=e+a$. The grid tends to $[0,1]$. Let $f_l$ denote $F_l$ with means in place of counts. For $0\le c=o(L)$,
$$
 \frac{f_l}{L^2}
 =-\frac{c}{bL}t+\frac e2t^2+
 a(t^2/4-t^3/6)+O\left(L^{-1}+(c/L)^2+r c/L+a^2\right).
$$
To check the expansion, the constant $1/b$ cancels $t^2/(2b)$ from the quadratic. Integrating the linear correction against $-(t-s)_+$ yields the two displayed polynomials. The Riemann errors are $O(1/L)$, and clipping the shifted hinge beyond the right endpoint costs $O((c/L+1/L)^2)$ since $t\le1+O(1/L)$. The fluctuations $(F_l-f_l)/L^{3/2}$ converge as a process on the grid to
$$
 Z_*(t)=-\sigma\int_0^1(t-s)_+\,dW(s)
$$
with the two Gaussian constraints in [probability.md](probability.md).

**Bounded $r\sqrt L$.** Pass to limits $e\sqrt L\to E$, $a\sqrt L\to A$, and set $c=0$. The scaled minimum has limiting law
$$
 \min_{0\le t\le1}\{Z_*(t)+E t^2/2+A(t^2/4-t^3/6)\}.
$$
The value is almost surely negative and attained inside. The noise vanishes at both ends, and the drift is nonnegative there. Before projection, for each integer $C>0$, the integrated noise dips below $-Ct^2$ arbitrarily near zero almost surely. At a deterministic sequence $t\downarrow0$ the probabilities tend to $1/2$ by variance $\sigma^2 t^3/3$, so the event of infinitely many such dips has positive probability and belongs to the Brownian germ, hence has probability one. The projection subtracts a random $O(t^2)$ function, which the simultaneous statement for all $C$ absorbs.

For atomlessness take $h(t)=t^2(1-t)^2$. The white noise direction $h''$ is orthogonal to both constraints by integration by parts and integrates twice to $h$. Condition on the orthogonal complement of that direction. The remaining independent Gaussian adds a scalar multiple of $h$, with nonzero variance. Two ordered values of the scalar cannot have the same minimum if the larger has an interior minimizer, by evaluation at that minimizer. Almost surely the remaining scalar puts zero mass on any prescribed minimum.

**Unbounded $r\sqrt L$.** Pass to $r\sqrt L\to\infty$ and $e/r\to E$, $a/r\to A$ with $E+A=1$. Choose $c=\lfloor b Lr/16\rfloor$. Uniformly on the grid, $f_l/(L^2 r)$ tends to
$$
 g(t)=-t/16+E t^2/2+A(t^2/4-t^3/6).
$$
It has a unique global minimum $t_*$ in $(0,1)$. Its derivative is a concave quadratic or an increasing line starting negative, and $g(1)\ge1/48>g(0)$, so only the first negative-to-positive crossing can minimize. The noise is uniformly negligible at this scale. Both deterministic and random minimizers converge in probability to $t_*$. Sandwich $(M_c-\min_l f_l)/L^{3/2}$ between the scaled noise at the random minimizer and that at a deterministic minimizer. By tightness both have the same limiting Gaussian $Z_*(t_*)$, of positive variance since a hinge at an interior point is not affine. Centering here uses the exact deterministic minimum, so a potentially large second order tilt error is harmless.

These alternatives cover all subsequences and prove the assertion, including the case where the two critical fillings meet by choosing the less numerous species.

## 3. Strictly low filling

Here is a separate entropy argument, to give the exponential conclusion without a typicality assumption on the dipole offset beyond centering. Suppose $N/L\to\nu\in(0,1/b)$. Let $P$ be the iid product law with single-site weight proportional to $e^{\lambda j}$ of mean $\nu$ as in [probability.md](probability.md). If along a subsequence $\log D_{\max}=LH(\nu)-o(L)$, then the uniform law $Q$ on a largest component has relative entropy $D_{\rm KL}(Q\|P)=L\log Z(\lambda)-\lambda N-\log D_{\max}=o(L)$.

Use disjoint blocks of fixed length $2w+1$ with centers $z$. In each, erase the choice between two special fillings, two single particles at $z\pm(b+1)$ or at $z\pm(b+2)$ with all else empty. Other words stay visible. Conditional on the erased record under $P$ these choices are independent fair bits. Call an erased center protected if for **every** completion, on each side the $m$-th particle from $z$ has distance at least $bm$ for every existing $m$. Protection depends only on the record. At such a center let $j$ count particles to its left, fixed by the record. With $c=z-bj$, all summands $x_i-b(i-1)-c$ through index $j$ are nonpositive and all later ones nonnegative. Thus the minimum equals the value at $j$. Completed blocks to the left contribute identical moments in both choices. The one left particle in this block changes that minimum by one. Since $Q$ fixes all $M_c$, every protected bit is determined under $Q$ given the record. The relative entropy chain rule gives a lower bound of $\log 2$ times the expected number of protected centers under $Q$.

To bound that expectation require the stronger distances $bm+1$ in the actual word. This suffices since any completion moves ordered particles by at most one. On each side the test says $b$ times the count within distances $1,\ldots,t$ is at most $t-1$ for all available $t\ge1$. Under the infinite iid law the probability of a special word satisfying both infinite tests is some $p>0$ for $w$ sufficiently large. Within the block the tests hold. Beyond it the walk with increments $b n-1$ has negative drift and hence finite supremum almost surely, and the initial slack $w-1-b$ can be made arbitrarily large.

For fixed $R>w$, centers at least $R$ from the ends pass the special-word and truncated tests with probability at least $p$ under $P$. Their number of successes is at least a fixed positive fraction of $L$ except with exponentially small probability, by coloring centers into finitely many independent subgrids and applying bounded-variable concentration. The same high probability conclusion holds under $Q$ since for any event $E'$, $Q(E')\log(1/P(E'))\le D_{\rm KL}(Q\|P)+\log 2$.

For any fixed $\eta>0$ sufficiently few late failures occur once $R$ is large. If $\eta L$ centers have failures at $t>R$, each gives an interval of length $t$ adjacent to that center with count at least $t/b$. Greedily keeping longest disjoint intervals gives total length at least $\eta L/5$, since each discarded interval and its center lie within the corresponding retained interval enlarged by its length plus one at each end. The iid probability for each disjoint collection is bounded by $\exp(-c\sum t)$ by the strict mean gap. There are at most $\exp(o_R(1)L+o(L))$ collections by encoding at most $2L/R$ ordered endpoints (allow repeated endpoints for touching intervals). A union bound followed by the entropy inequality proves the claim. Choose $\eta$ smaller than half the earlier positive fraction, which was independent of $R$. Hence the expected number of protected bits is linear in $L$, a contradiction. This proves a strict entropy gap and exponential strong fragmentation.
