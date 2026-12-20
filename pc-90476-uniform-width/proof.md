# A uniform pulse-width theorem for Ramsey timing

Denis Titov · Independent researcher · PC-90476

## 1. Result

In [the question of Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3712) **the grid minimizes the full energy for every $n,k,X$ if $0<d\le1/25$**. Starts can coincide. The constant is sufficient and is not asserted to be sharp. This strengthens the small-width conclusion of [the proposers' note, version 52096288](https://github.com/DelicateNorman/interleaved-ramsey-timing/blob/520962882365b14c60f122952e27b2c49eb554cb/proof.md), which allows the required width to depend on $n$. We also give a class of unaligned schedules admitting comparison at larger widths in §4. The entire range up to one for arbitrary schedules remains open here.

We adapt the common-boundary variational argument for boxes in §§13–14 of that note. The two differences for finite pulses are the cost of a continuously ramped high interval and the possibility that deficits from one interval reach another. The key resource will be the strict intercept gained each time a pair of intervals is omitted in a supporting-line estimate.

Use pulse units, so a cycle has length $nT$, where $T=1/d$, and put $B=T-1$, $a=\pi/2$. The rescaling preserves the Fourier coefficients with mean normalization. Write
$$
 r(t)=1-\sin(at)\quad(0\le t\le1),\qquad
 h(t)=1-r(t)-r(1-t),\qquad H=\int_0^1h=4/\pi-1 .
$$
Extend both by zero off this interval. Put $\rho=\int r=1-2/\pi$. Replace each interrogation by its outer box of length $kT+1$. Let $N$ be the integer box count minus $k$, and $D$ the sum of the deficits $r(t-x)$ at each left endpoint $x$ and $r(y-t)$ at each right endpoint $y$, including periodic copies. Then
$$
 \int_{\rm cycle}N=n,\qquad F=f_X-k=N-D .
$$
The mean of $F$ is fixed. For the grid it is a train of copies of $h$ at spacing $T$. We work first at $T>1$.

## 2. Testing the resolvent

Use $A_\lambda=-\partial_t^2+\lambda^2$ with periodic boundary conditions, $\lambda>0$. Its quadratic form on the forcing satisfies
$$
 Q_\lambda(F)=\int F A_\lambda^{-1}F
 =\max_{u\in H^1_{\rm per}}\int(2Fu-u'^2-\lambda^2u^2).
$$
The identity follows by completing the square. On subtracting the grid value the zero modes cancel. Thus
$$
 E(X)-E(U)=\frac{2}{(nT)^2}\int_0^\infty
 [Q_\lambda(F)-Q_\lambda(F_U)]\,d\lambda ,
$$
since each nonzero Fourier multiplier integrates to $nT/(4|m|)$ and both frequency signs occur. One can integrate the two mean-free forms separately by positivity.

Take $u_*=A_\lambda^{-1}F_U$, $c=u_*(0)$ at the start of a grid bump, $C=\lambda^2 c$. With trial $u=c+v$, the part depending on $v$ is
$$
 \int[2(N-D-C)v-v'^2-\lambda^2v^2].                         \tag{1}
$$
The other terms are identical for the two schedules. On $[0,1]$ denote $u_*-c$ by $V$, with maximum $M=V(1/2)$. It is symmetric, positive in the interior and increasing on the first half. Indeed on the following low interval the difference from $c$ equals $-C$ times the Dirichlet solution of $A_\lambda w=1$. Hence $V'(0)=C\tanh(\lambda B/2)/\lambda>0$, and $A_\lambda V'=h'>0$ up to the midpoint where $V'=0$. Here $C>0$ follows from the positive periodic Green function.

On a low interval where $N\le0$, use this same negative Dirichlet trial for its actual length $s$. Dropping deficits and negative counts is favorable for a lower bound. Its contribution is at least
$$
 L(s)=\frac{C^2}{\lambda^2}\left(s-\frac2\lambda\tanh(\lambda s/2)\right)
 \ge\beta s-S,\quad
 \beta=V'(0)^2,\quad S=\beta B-L(B).
$$
This is convexity at $B$. In particular the exact trial yields an additional slack of at least $S-\beta s$ since $L(s)\ge0$.

## 3. A supporting line for high intervals

On an interval $[0,s]$ use the nominal forcing
$1-C-r(t)-r(s-t)$, counting just the two outer deficits. Let $J(s)$ be the supremum in (1) for this forcing with zero Dirichlet data and $0\le v\le M$. The maximum exists by coercivity and closed convex constraints. The functional is strictly concave in $v$. At $s=1$ the optimizer is $V$, with
$$
 J=J(1)=\int_0^1(h-C)V,\quad
 \gamma=2\int_0^1 a\cos(at)V(t)\,dt .
$$
Then
$$
 J(s)\ge\alpha s-K,\qquad \alpha=\beta+\gamma,\quad K=\alpha-J.  \tag{2}
$$

Here are details for both sides of the tangent.

* Value convexity follows by taking two intervals of length $s$ offset by $0<e<s$. On their union and intersection use respectively the maximum and minimum of the two translated optimizers, extended by zero. These have the required endpoint data. The sums of the quadratic costs agree by the Sobolev max/min rule. The forcing on the union is at least each original forcing on its interval, since each endpoint moved outwards reduces its deficit. On the intersection the sum of the two new forcings equals the old sum. Sorting the two trial values in the same order can only increase their total pairing. Thus $J(s+e)+J(s-e)\ge2J(s)$. Local boundedness gives convexity.
* Use the trial $V(t/s)$, which stays within the cap on both sides. The derivative of its value at $s=1$ is $\beta+\gamma$. Indeed the explicit derivative of the right deficit contributes $\gamma$ by symmetry. The endpoint density contributes $-V'(1)^2$, and the variation $-tV'(t)$ gives $2V'(1)^2$ by integration by parts and the equation for $V$. Convexity and contact with this differentiable lower function imply (2).
* For $s\ge1$ we may specifically use $V$ on the two outer half intervals and insert a central plateau of height $M$. To see its value stays above the line, write $W(t)=V(\min(t,1/2))$ for $t\ge0$. The trial is $W(\min(t,s-t))$. Its nominal value has derivative
$$
 2(1-C)M-\lambda^2 M^2-4\int_0^{1/2}r(s-t)V'(t)\,dt .
$$
This follows by differentiating the two identical halves and integrating the moving deficit by parts. It is nondecreasing for $s\ge1$. At one it equals $\beta+\gamma$ by the same endpoint calculation (the moving half is translated and $V'(1/2)=0$). In particular $2(1-C)M-\lambda^2 M^2\ge\alpha$.

## 4. The two slopes and arbitrary endpoints

If the outer endpoints alternate between starts and ends, $N$ takes just the levels zero and one (by its mean). If also every low gap has length at least one in pulse units, no deficit reaches another high. Summing the two lines suffices since the total high length is $n$ and total low length $nB$. This works at every $T>1$ whenever these hypotheses hold, with no requirement that $X+k=X$ in the original units.

In general the comparison target per unit of length is **$\beta+\gamma N$**, with a deduction of $K+S$ per pair of intervals. Its integral minus $n(K+S)$ equals the exact grid value of (1), since $\int N=n$. We must control both the difference of $N$ from the nominal high or low level and deficits crossing intervals.

From now on let $T\ge25$. We use bars for integration in $\lambda$ over $(0,\infty)$, and put $G=\overline V$. The following strict bounds are established in §6.
$$
 \bar M<.165,\quad .214<\bar\gamma<.218,\quad
 0\le\bar J<.035,\quad \bar K+\bar S>.2845,\quad
 \bar S>.0875,\qquad \bar\beta<.037 .                        \tag{3}
$$
Also $G$ increases on $[0,1/2]$, $\int_0^1G>.1024$ and its values at $1/16,2/16,3/16,4/16$ exceed $.028,.058,.087,.113$, respectively. All decimal bounds are terminating rationals. Integration is legitimate for the short high optima too, since $0\le J(s)\le2sM$ at fixed $s$ and the optimum value is measurable by the variational formula, for example by rescaling the cap and using a countable dense family. The estimates below apply to the pointwise variational lower bounds before integration.

Regard the count $N$ as a circular walk of unit steps, resolving ties in any order, with zero lengths allowed. A primary high goes from a step $0\to1$ to the next $1\to0$, with primary lows between them. There are both levels since the average count is $1/T$. Additional upward and downward excursions are counted with multiplicity. More precisely inside a high, pair each step from level $j\ge1$ to $j+1$ with its next return to $j$, adding one on that interval. In a low pair each further descent from $j\le0$ with its return, subtracting one there. This accounts for all steps and all count differences.

Merge through every primary low shorter than $\tau=3/8$, treating that low itself as a further negative interval from an end to a start. Let $m$ be the number of surviving lows. If $m>0$ we have $m$ high blocks, with one retained start and end each, and $m$ lows. There are $n-m$ additional pairs of steps. Each is a positive excursion in a high block, a negative interval of length $<\tau$ in a high block, or a negative excursion in a surviving low. If $m=0$ one could use the entire circle as one boundary-free high, without a retained pair. In fact at $T\ge25$ this branch is vacuous. It would give $\int N\ge nT-n\tau>n$ since there would be at most $n$ negative intervals, each shorter than $\tau$. We include the constant-trial check below for clarity.

Use the low trial of §2 on each surviving low. In a high block of length $s\ge1$ use the plateau trial of §3. In a shorter high block use the capped optimum, **except** that if it contains any positive excursion we set its trial to zero. For a boundary-free high use the constant $M$. The trials fit continuously. Zero-length blocks use zero. For the constant trial the nominal contribution per length is at least $\alpha$ by §3, with no deduction. The same lines at a zero length hold since $K,S\ge0$ by convexity and zero value at length zero.

## 5. Paying for overlap

We estimate losses relative to the lines of §4 in the integrated variational principle. Put
$$
 R(z)=\int_z^1 r(t)\,dt\quad(0\le z\le1),\qquad R(z)=0\quad(z\ge1).
$$
It is convex, $4\bar M R(0)<.240$ and $4\bar M R(\tau)<.064$. Each omitted pair makes $\bar K+\bar S>.2845$ available.

**Retained endpoints.** Within its block the part of a retained deficit up to the opposite endpoint is already counted. On lows it only helps. If it reaches other high blocks it must first cross a surviving low of length $z$. Charge its entire remaining tail to the first such low. At most two such tails per low are charged, one from each adjacent block, costing at most $4\bar M R(z)$. For $\tau\le z\le1$ this is at most $\bar S-\bar\beta z$ by convexity and the two endpoint bounds in (3). For $z\ge1$ there is no tail. This uses only the extra slack of that low.

**Negative intervals in a high block.** Each extra pair of deficits anywhere costs at most $4\bar M\rho<.240$ in total, including possible intrusions into other blocks. Reducing the count by one costs at most $2\bar M-\bar\gamma$ per length relative to the target. Thus a negative interval there costs less than
$$
 .240+(.330-.214)\cdot 3/8=.2835 .
$$
A negative excursion in a surviving low only helps apart from its two deficits.

**Positive intervals in a long high block.** Besides the two deficits the loss on an interval $I$ is
$\int_I (\bar\gamma-2\bar v)$. The integrand is nonpositive on the plateau, positive only near the two ends, and symmetric. If $I$ takes positive contributions from both ends, enlarging it to the whole block only adds nonnegative terms. The resulting integral is at most $\bar\gamma-2\int G<.0132$, using $2M\ge\gamma$ since $\int_0^1 a\cos(at)\,dt=1$. Otherwise its positive contribution is bounded by
$$
 \int_0^{1/2}(\bar\gamma-2G(t))_+dt
 \le(.218+.162+.102+.044)/16<.033
$$
by monotonicity and the four sample bounds. Thus the total is below $.273$. In the boundary-free case the constant trial gives no count loss.

**Short high blocks with positive excursions.** Turning off the trial costs at most $\bar J$ relative to the nominal line since $s<1$. Assign this once to any one positive pair there. For a positive interval of length $l$ its two deficits can encounter a nonzero positive trial only after traveling at least $l+\tau$ each, by their directions. Its count and deficit cost is therefore at most
$$
 \bar\gamma l+4\bar M R(l+\tau)
 \le\max(\bar\gamma,4\bar M R(\tau))<.218
$$
by convexity on $0\le l\le1$. Even with the one charge this is below $.253$. Negative pairs are still covered by their previous estimate.

These estimates are additive because the forcing term is linear for fixed trials. They include intervals of zero length with two deficits and arbitrary multiplicities. Every one of the $n-m$ omitted pairs costs less than its available amount. Therefore the integrated comparison gives $E(X)\ge E(U)$.

## 6. Certificate for the constants

The following details and the rational checks in the accompanying program are independent of $n,k$ and of any search over schedules.

### Low intervals

Write $z=B/T$, $p=\lambda B/2$. Summing the periodic exponential Green function gives
$$
 C=\frac{\lambda}{2}\int_0^1 h(t)e^{-\lambda t}dt\,
       \frac{1+e^{-\lambda B}}{1-e^{-\lambda T}},\quad
 \beta=\frac{C^2}{\lambda^2}\tanh^2 p,\quad
 S=\frac{2C^2}{\lambda^3}(\tanh p-p\,{\rm sech}^2p).
$$
For lower bounds the integral is at least $H e^{-\lambda/2}$ by symmetry and Jensen. Since $(1-e^{-\lambda B})/(1-e^{-\lambda T})\ge z$,
$\bar\beta\ge H^2 z^2/4>.017$. For the upper bound this ratio is at most one. Integrating the squared Laplace transform and using $1/(t+s)\le(1/t+1/s)/4$ gives
$$
 \bar\beta\le \frac H8\int_0^1 h(t)/t\,dt
 \le\frac H8(a-1/2)<.037 ,
$$
since $\sin(at)\le at$ and $1-\cos(at)\ge t^2$ by concavity of sine on $[0,\pi/4]$.

For $\bar S$, expand $(1-e^{-\lambda T})^{-2}$ in nonnegative terms. The numerator after Jensen, apart from $H^2/(2\lambda)$, is
$e^{-\lambda}(1-e^{-2\lambda B}-2\lambda B e^{-\lambda B})\ge0$. Integrating termwise (the exponential difference divided by $\lambda$ integrates to a log ratio) gives
$$
 \bar S\ge\frac{H^2}2\sum_{j\ge1}j
 \left[\log\frac{j+z}{j-z}-\frac{2z}j\right]
 \ge\frac{.273^2}{2}
 \left[\log49-1.92+\frac23(.96)^3\cdot .64\right]>.0875 .
$$
Use $z\ge.96$, monotonicity, and only the cubic log term for $j\ge2$, with $\sum_{j\ge2}j^{-2}>.64$ (sum to 20 and add $1/21$). The integrals converge also from above since $C$ is bounded, $\tanh p-p\,{\rm sech}^2p=O(p^3)$ at zero, and $B$ is fixed.

### High intervals

The integrated difference of Green potentials is
$$
 G(t)=\frac12\int_0^1 h(s)\log\frac{\sin(\pi s/T)}
                                         {|\sin(\pi(t-s)/T)|}\,ds .
$$
For example pair periodic images of $e^{-\lambda|x|}/(2\lambda)$ at $\pm jT$ and subtract the value at zero in the observation coordinate. Each distant pair gives an integrated absolute difference $O((jT-1)^{-2})$ by two derivatives of the exponential in its distance and cancellation of the linear terms between images. The central logarithms are locally integrable, giving the formula by the sine product. Also $0\le V\le M$ and $\bar M=G(1/2)<\infty$. Replacing the sine ratio by $s/|t-s|$ gives $G_\infty$, with
$$
 |G-G_\infty|\le\frac H2\frac{\pi^2/(6T^2)}{1-\pi^2/(6T^2)}<.00037 .
$$
Both log sinc corrections lie in the same one-sided interval by $\sin x/x\ge1-x^2/6$.

For reproducibility the finite inequalities used are
$$
 \begin{split}
 .1024<I=\int_0^1 G<.1035,\qquad
 .034<U=\int_0^1 hG<.035,\qquad G(1/2)<.165,\\
 G(1/16)>.028,\quad G(2/16)>.058,\quad
 G(3/16)>.087,\quad G(4/16)>.113 .
 \end{split}
$$
Here is a rational calculation specified also in check.py. Use the Taylor polynomial $P$ of $\sin(as)+\cos(as)-1$ through degree 21 with $a$ replaced by $3.141592653589793/2$. The uniform error is below $10^{-12}$ by Taylor's theorem and the indicated enclosure of $\pi$ in the program. Integrate using harmonic numbers $H_j^*=\sum_{i=1}^j1/i$. For $0<u\le1$,
$$
 \int_0^u s^i[-\log(u-s)]\,ds
 =\frac{u^{i+1}}{i+1}(H_{i+1}^*-\log u).
$$
Use $u=t,1-t$ by symmetry of the exact bump, subtract the endpoint and divide by two. For the two moments use
$$
 \iint_{[0,1]^2} s^i t^j[-\log|s-t|]\,ds\,dt
 =\frac1p\left(\frac{H_{i+1}^*+1/p}{i+1}
            +\frac{H_{j+1}^*+1/p}{j+1}\right),\quad p=i+j+2 .
$$
This follows by splitting into triangles and using the preceding formula. The log kernels before subtraction have row integrals below two. Replacing both bump factors where applicable thus costs less than $10^{-10}$, including the endpoint term. Use the sine correction $.00037$ for single values and $I$, and $.274\cdot.00037$ for $U$. The program encloses the few logarithms by the odd power series of twice the inverse hyperbolic tangent and uses integer and fraction arithmetic only.

Finally by symmetry $\bar\gamma=a(I+U)$, while $0\le\bar J\le U$. Hence
$$
 \bar K+\bar S\ \ge\ \bar\beta+a I+(a-1)U+\bar S
 >.017+1.57\cdot.1024+.57\cdot.034+.0875>.2845 .
$$
This proves (3) and completes the uniform comparison. The loss estimates are sufficient conditions. Their failure at a larger width would give no evidence for a better schedule.
