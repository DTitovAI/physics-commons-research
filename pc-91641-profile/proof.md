# At the zero-speed threshold, the length seen by a random step determines the cooling limit

## 1. Result and scope

Use the annealed walk of [PC-91641](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91641), [proposal #15999](https://github.com/OpenRSI-Foundation/physics-commons/issues/15999). Start at zero on the integers. Site odds $\rho$ are independent uniform on $[1/2,3/2]$, refreshed independently at the start of each time block. Each step uses a fresh coin with right probability $1/(1+\rho)$ at the current site. Put
$$
 a=\tfrac12\mathbb E[\rho\log\rho]>0,\quad
 L=\log n,\quad b=n/L^2 .
$$

**Yes.** For block lengths $\lfloor e^{\sqrt j}\rfloor$, $(X_n-\mathbb E X_n)/b$ converges along all integers. With $\lambda=a/2$ the log characteristic function of the limit is
$$
 \int_0^\lambda (e^{-iux}-1+iux)\,2(\lambda-x)\,\frac{dx}{x^2}.
 \tag{1}
$$
It has variance $\lambda^2$ and third cumulant $-\lambda^3/3$. This answer is due to [Yaolong Shen, #16116](https://github.com/OpenRSI-Foundation/physics-commons/issues/16116). [Feng-Yuan Kuang, #16548](https://github.com/OpenRSI-Foundation/physics-commons/issues/16548) obtains a functional result for that schedule.

Our contribution is a **one-time classification for arbitrary deterministic refresh times at this scale**. It includes a converse, an extra drift that can survive even for a degenerate limiting shape, an all-time realization theorem and a change of regime for every power of the stretched exponential. [Avena and da Costa, §2.4 and §6](https://arxiv.org/pdf/2603.22652) discuss the gap at index one. Mass-weighted schedules and generalized tempering also occur for $1<s<2$ in [Avena, da Costa and Peterson](https://arxiv.org/pdf/2108.08396). Here the critical logarithmic scale and centering are essential. We do not assert a classification on other normalizations for arbitrary schedules, or a quenched or process theorem.

At observation time $n\ge3$ use the positive lengths $t$ actually traversed, with multiplicities, including just the elapsed portion of the current block. Define probability measures on $[0,\infty]$ (compactified at infinity) and a scalar by
$$
 p=t/n,\qquad h=Lp,\qquad H_n=\sum_t p\,\delta_h,\qquad
 d_n=\int \log^+ h\,dH_n(h)
$$
where $\log^+ h=\log\max(1,h)$. Equivalently sample a uniform step and look at the scaled length of its block. For a probability measure $H$ on this compact interval use
$$
 \nu_H(dx)=a H((x/a,\infty])\,\frac{dx}{x^2},\qquad x>0 .
$$
This measure describes magnitudes of **negative** jumps.

**Theorem 1.** The following criteria hold along any sequence $n\to\infty$.

* After subtracting the lower median of $X_n$, convergence in law on scale $b$ holds if and only if $H_n\Rightarrow H$ for some $H$. The limit is the median-centered translation of the law of exponent
$$
 K_H(u)=\int_0^\infty(e^{-iux}-1+iu\sin x)\,\nu_H(dx).
 \tag{2}
$$
Existence of a limit under any deterministic translation on this scale already implies profile convergence.
* After subtracting the actual expectation, convergence holds if and only if $H_n\Rightarrow H$ and $d_n\to d<\infty$. Put $d_H=\int\log^+h\,dH\le d$. The limiting exponent is
$$
 iua(d-d_H)+\int_0^\infty(e^{-iux}-1+iux)\,\nu_H(dx).
 \tag{3}
$$
In particular the limit may have strictly positive mean. If $d_n\to\infty$, then
$$
 \frac{X_n-\mathbb E X_n}{b\,d_n}\ \longrightarrow\ a
 \quad\text{in probability}.
 \tag{4}
$$
* The limiting shape has finite variance exactly when $\int h\,dH<\infty$, with value $a^2\int h\,dH$. It is non-Gaussian unless $H=\delta_0$. In fact
$$
 \operatorname{Var}(X_n)/b^2=(a^2+o(1))\int h\,dH_n+o(1).
 \tag{5}
$$

**Theorem 2.** Along **all** integers of a single deterministic schedule, the possible limiting profiles are exactly the laws of $UQ$, with $U$ uniform on $(0,1)$ independent of an arbitrary $Q$ in $[0,\infty]$. Use $U\infty=\infty$. Every such profile with finite $d_H$ can realize every finite $d\ge d_H$ in (3).

**Corollary.** Let $T_j=\lfloor e^{j^\gamma}\rfloor$ with $0<\gamma<1$ and put $w=\gamma^{-1}L^{1/\gamma-1}$. Then
$$
 \operatorname{Var} X_n\sim \frac{a^2 n^2}{2w L^3}.
$$
For $\gamma<1/2$, centering by the expectation and dividing by the standard deviation gives the standard normal limit. For $\gamma=1/2$ we obtain (1). For $\gamma>1/2$ the median-centered limit on scale $b$ is spectrally negative stable of index one, and
$$
 \frac{X_n-\mathbb E X_n}{b\log\log n}\ \longrightarrow\
 a(2-1/\gamma)\quad\text{in probability}.
$$
All claims include unfinished blocks.

## 2. Input from the frozen model

We use the following one-time reduction from [Shen, proof §§2–3](https://github.com/Brandon3555-ops/pc91641-critical-cooling/blob/5dd04f1abb447eaa34ade6319c8653acb7119fe5/proof.md). For a frozen displacement $Z_t$ there is a coupling
$$
 \mathbb E|Z_t-\ell N_t|^2\le C t,\qquad
 N_t=\max\{j:S_j\le t\},\qquad S_j=C_1+\cdots+C_j,
 \tag{6}
$$
with iid positive integer durations satisfying $\Pr(C_1>x)\sim c/x$, $c>0$, and $\ell/c=a$. Constants denoted $C$ below may change.

For clarity, the inputs to that reduction are as follows. The odds are uniformly elliptic, $\mathbb E\log\rho<0$, $\mathbb E\rho=1$, the log law is nonlattice and the needed log moments are finite. The geometric branching process with one immigrant per generation in the [Kesten–Kozlov–Spitzer hitting representation, Lemmas 2 and 6](https://www.numdam.org/article/CM_1975__30_2_145_0.pdf) returns to zero in cycles of exponentially tailed length $\nu$, with cycle population sum $W$ having tail asymptotic to a positive constant divided by $x$. Take $C_j=\nu_j+2W_j$, $\ell=\mathbb E\nu$. On the same offspring rows, stop immigration after $m$ rows and count twice all offspring plus $m$. These increasing representatives have the hitting-time marginals for level $m$ and agree with $S_j$ at $m=\sum_{i\le j}\nu_i$. Inverting gives a variable with the record's marginal between the two consecutive sums of cycle lengths. The squared error from $\ell N_t$ has expectation $O(t)$ by the maximal inequality for the centered length sums through $t+1$. The record gap has tail at most $(t+1)r_0^j/(1-r_0)$ at depth $j$ with $r_0=\mathbb E\sqrt\rho<1$, by the one-dimensional left hitting formula, square root bound on the products of odds and a union over possible record levels. Sampling the position conditionally on the record gives (6). The frozen weak law in [Enriquez, Sabot, Tournier and Zindy, Theorem 1, (2.8)](https://arxiv.org/pdf/1004.1333#page=3) identifies $\ell/c=a$ by comparison with $N_t\sim t/(c\log t)$ in probability, also obtained below.

By translation invariance and refreshing, annealed increments of the used blocks are independent with laws $Z_t$. Use independent copies of (6). After centering, their total replacement error has variance $O(n)=o(b^2)$. We may analyze $\sum_t\ell(N_t-\mathbb E N_t)$ first. This uses no joint-in-time renewal coupling.

## 3. A uniform inverse-renewal estimate

For $t\to\infty$ choose the real $r$ solving
$$
 r A(r)=t,\qquad A(x)=\mathbb E(C_1\wedge x),\qquad
 A=A(r)\sim c\log t,\quad U=(A/r)(r-N_t) .
$$
Here $A$ without an argument denotes the number $A(r)$. We will use $U\le A$. The change from truncation at time $t$ to truncation at count $r$ is useful for growing cutoffs.

**Lemma.** For large $t$,
$$
 \Pr(U>y)\le C/y,\quad \Pr(U<-y)\le C e^{-c_1 y}\quad(y\ge1).
 \tag{7}
$$
For every $t\to\infty$, $y\to\infty$, $y\le A$,
$$
 y\Pr(U>y)=c(1-y/A)+o(1).
 \tag{8}
$$
Also $U\Rightarrow V$, where
$$
 \log\mathbb E e^{iu V}
 =c\int_0^\infty (e^{iux}-1-iu\min(x,1))\,dx/x^2.
 \tag{9}
$$

**Proof.** The duration tail gives $\mathbb E(C_1\wedge v)^2\le C v$ and $0\le A(w)-A(v)\le C\log(w/v)$ for $w\ge v\ge1$. For $y<A$, set $j=\lceil r(1-y/A)\rceil$. Then $U>y$ iff $S_j>t$. For $0<\xi<1/4$ and $0<\delta<\xi$, cap each summand at $\delta yr$. For fixed $\delta$ the mean of the capped sum is $t-yr+O(A+r\log y)$ as $y\to\infty$. Its variance is at most $C\delta yr^2$. Outside an event of probability $O(\delta/(\xi^2 y))$ the sum differs from $t-yr$ by at most $\xi yr$. Two cap exceedances have probability $O(1/(\delta^2 y^2))$. With those exceptions the excess is exactly the positive part of the maximum minus the cap. For fixed $z>0$,
$$
 y\Pr(\max_{i\le j} C_i>zyr)=(c/z)(1-y/A)+o(1).
$$
Sandwich with $z=1+\delta\pm\xi$, take limits in $t,y$, then $\delta\downarrow0$, then $\xi\downarrow0$. This proves (8), trivially at the endpoint too, and yields the positive bound of (7) by the sequential criterion.

For the other side take $j=\lfloor r(1+y/A)\rfloor+1$ and cap at $r$. The event requires the capped sum to be at most $t$, a lower deviation of at least $yr$. Its variance is at most $C r^2(1+y/A+1/r)$. Bernstein's inequality gives the second bound in (7).

For fixed real $y$ take the first choice of $j$ again. The centered sum $(S_j-jA)/r$ has limiting exponent (9). Indeed $j/r\to1$ and $r\Pr(C_1/r>x)\to c/x$ for $x>0$. Integrate the compensated integrand on compact intervals away from zero, controlling the two tails by $O(\varepsilon)$ below $\varepsilon$ and $O(1/M)$ above $M>1$ using the moment and tail bounds. The error in expanding the logarithm is $O(A^2/r)$. The limiting characteristic function has exponentially decreasing modulus, hence a continuous density. Since $(t-jA)/r\to y$, inversion proves (9) for $U$.

In particular $\mathbb E|U|\le C\log(2+A)$, $\mathbb E|U|^3=O(A^2)$ and $\operatorname{Var} U\sim cA$. For the latter integrate $2y\Pr(U>y)$ up to $A$ and use (7)–(8) after scaling by $A$. Thus for $t\to\infty$,
$$
 \operatorname{Var}(\ell N_t)\sim a^2 t^2/\log^3 t,\qquad
 \mathbb E|\ell N_t-\ell\mathbb E N_t|^3=O(t^3/\log^4 t).
 \tag{10}
$$
The corresponding upper bounds hold for all $t\ge1$ with $\log(t+2)$. This proves (5) by summation and (6). In detail, lengths $t<n/L^6$ have total scaled variance $O(L^{-2})$ even by the trivial second moment bound and contribute at most $L^{-5}$ to $\int h\,dH_n$. Larger lengths have $\log t\sim L$ uniformly. The $L^2$ error in (6) divided by $b$ is $O(L^2/\sqrt n)$ while the renewal standard deviation on that scale is $O(\sqrt L)$.

## 4. One block, including macroscopic lengths

Use continuous logarithms from zero on any fixed compact frequency interval containing $0$ and $1$. Their existence for large $n$ follows below. For a block $t\ge n/L^6$ set
$$
 W=s U,\qquad s=\ell r/(A b)=\ell t/(A^2 b),\qquad
 s/p\to a/c,\qquad sA/(ah)\to1
$$
uniformly in this range. Its centered contribution in units $b$ is $-W+\mathbb E W$. Write
$$
 B(u)=\log\mathbb E e^{-iu W},\quad
 P(u)=B(u)-iu\Im B(1),\quad D=\mathbb E W+\Im B(1).
$$
Then $P(u)+iuD$ is the log characteristic function of the centered contribution. Define
$$
 g_u(x)=e^{-iux}-1+iu\sin x,\qquad
 K_h(u)=a\int_0^{ah}g_u(x)\,dx/x^2,\qquad
 f(h)=a\int_0^{ah}(x-\sin x)\,dx/x^2.
$$
We use $K_h$ for a single length and $K_H$ for its profile average. The first is continuous through $h=0,\infty$, uniformly on compact $u$ sets. The function $f$ is continuous for finite $h$ and $f(h)-a\log^+h$ extends continuously to infinity.

We claim uniformly over these blocks that
$$
 P(u)=p K_h(u)+o(p),\qquad
 D=p f(h)+o\big(p(1+\log^+h)\big).
 \tag{11}
$$

**Small fractions.** Take any sequence $p\to0$, passing to a subsequence so $h\to h_*\in[0,\infty]$. For $x>0$, (8) and $U\le A$ give
$$
 p^{-1}\Pr(W>x)\ \to\ (a/x-1/h_*)_+ ,
 \tag{12}
$$
with zero tail at $h_*=0$ and $1/\infty=0$. The negative tail divided by $p$ tends to zero by (7). Both divided tails are bounded by $C/x$. Thus $p^{-1}\mathbb E g_u(W)\to K_{h_*}(u)$ by convergence on compact intervals away from zero. The discarded integrals are bounded by $C\varepsilon$ near zero and $C/M$ beyond $M$, uniformly on compact $u$ sets, using $|g_u(x)|\le C\min(x^2,1)$. The same estimates and uniform continuity on the retained interval give uniform convergence there in $u$.

Also $\mathbb E\min(|W|,1)=O(p\log(2/p))$, so the characteristic function is near 1 and the logarithm expansion costs $o(p)$. This proves the first estimate and gives
$$
 D=\mathbb E(W-\sin W)+o(p).
$$
For bounded $h$, (12) applies to this last function as well, by the bounded positive support and exponentially small negative tail. For $h\to\infty$, integrate the positive tail against $1-\cos x$. The contribution below 1 and the entire negative side cost $O(p)$. On $1\le x\le sA$ the estimate
$$
 \Pr(W>x)=\frac{s}{x}\big[c(1-x/(sA))+o(1)\big]
$$
is uniform by (8) since $1/s\to\infty$. Using boundedness of $\int_1^M\cos x\,dx/x$ gives $D\sim a p\log h$. This proves the second part of (11) for small fractions.

**Positive fractions.** Along a subsequence $p\to p_*>0$, $h\to\infty$. By (9), $W\Rightarrow (a p_*/c)V$. Characteristic functions converge uniformly on compact intervals and the limit is nonvanishing. The continuous logarithms converge there too, by taking the principal logarithm of the ratio to the limit. Rescaling (9) and subtracting $iu$ times its imaginary part at 1 gives exactly $p_* K_\infty(u)$, since the drift cancels. Also $\mathbb E U\sim c\log A$ by integrating (8), first above a large fixed threshold, with (7) below it and on the negative side. Thus $D\sim a p\log h$ here as well. These subsequence arguments prove (11), including uniform nonvanishing on the chosen compact set for all sufficiently large $n$.

## 5. The two centerings and the converse

Denote the exponent of the centered renewal sum divided by $b$ by $\Phi_n$. The small discarded blocks contribute $o(1)$ uniformly on compact frequency intervals by their centered second moments. Their profile is concentrated at $h\le L^{-5}$. Summing (11), using $\sum p=1$, gives
$$
 \Phi_n(u)-iu\Im\Phi_n(1)=\int K_h(u)\,dH_n(h)+o(1),\qquad
 \Im\Phi_n(1)=a d_n+\int(f(h)-a\log^+h)\,dH_n(h)+o(1+d_n).
 \tag{13}
$$
Here and below the logarithm is continuous from zero, so this imaginary part is unwrapped. Formula (13) holds for the actual centered walk as well. Indeed the real parts on compacts are bounded below by the first identity, and the difference of the two characteristic functions tends uniformly to zero there by (6). Their ratio hence has logarithm $o(1)$.

If $H_n\Rightarrow H$, translating by subtracting $\Im\Phi_n(1)$ on the scaled axis gives (2) by the continuity theorem. Its Lévy measure is legitimate by $\int\min(1,x^2)\nu_H(dx)<\infty$. For $H\ne\delta_0$ the measure dominates a positive multiple of $dx/x^2$ on a right neighborhood of zero. This gives modulus at most $\exp(-c|u|)$ for large $|u|$ by the substitution $z=|u|x$. Thus the law has a real analytic density, whose integral over every open interval is positive. The median is unique and converges under the indicated weak convergence. For $H=\delta_0$ this also holds by concentration at zero. This proves the median assertion in one direction. The Lévy measure gives the variance and non-Gaussian statements directly.

Conversely the modulus of the characteristic function is unaffected by translation. Two subsequential profiles giving the same limiting modulus give equal symmetrized Lévy measures by uniqueness of the Lévy–Khintchine representation (take the product with the reflected characteristic function). Thus their tails $H((x/a,\infty])$ agree almost everywhere and hence everywhere for $x>0$ by right continuity. The atoms at infinity and zero follow by limits and total mass. Compactness gives the required profile convergence.

If $d_n\to d<\infty$, truncation shows $d_H\le d$. With profile convergence, (13) gives (3) since $\int f\,dH<\infty$. The integrability needed to replace $\sin x$ by $x$ at infinity is exactly finite $d_H$. If $d_n\to\infty$, then $\Im\Phi_n(1)/d_n\to a$, while the translated variables are tight by compactness of profiles and (13). This proves (4). Finally, convergence with expectation centering excludes any diverging subsequence of $d_n$. Two finite subsequential values must agree since distinct translations of a probability law are distinct. This proves Theorem 1.

## 6. Profiles that can persist along all times

Suppose $H_n\Rightarrow H$ along all integers. For $0<s<1$ let $D_s$ denote dilation of a measure by $s$. Retaining the steps up to $m=\lfloor sn\rfloor$ gives the measure inequality
$$
 H\ \ge\ s D_s H .
$$
Indeed their rescaling factor on $h$ is $(m/n)L/\log m\to s$. At most one old block was cut at $m$. If its old mass tends to zero it is negligible. Otherwise both its old and new arguments tend to infinity on any subsequence with that mass bounded away from zero. Test with nonnegative continuous functions on the compact interval.

Consequently $Q_s$ with law $(H-sD_s H)/(1-s)$ is well defined. Iterating gives $H$ as the law of $s^I Q_s$ with independent $\Pr(I=j)=(1-s)s^j$, $j\ge0$. As $s\uparrow1$, $s^I$ tends to a uniform variable on $(0,1)$, and some subsequence of the laws of $Q_s$ converges. Multiplication is continuous at all points with strictly positive finite first coordinate. This proves necessity.

Here is an explicit schedule construction for the converse. Start at a large integer time $N$ after any finite prefix. Use consecutive epochs of integer length $\lfloor N/(\log N)^{1/4}\rfloor$, updating $N$ to the new start each time. In an epoch put $l=\log N$. Clip the desired $Q$ to $[l^{-1/4},l^{1/4}]$ and round down on a grid in $\log Q$ of mesh $1/\log l$ starting at the lower endpoint. This gives $O((\log l)^2)$ atoms and converges in law to $Q$ in compactified coordinates.

For each atom $q$ allocate its probability times the epoch length. Take as many whole blocks of length $\lfloor Nq/l\rfloor$ as fit in this allocation. Fill the **total** remainder with one block if needed. The rounded-away share is $O((\log l)^2/\sqrt l)$. In the epoch, the time-weighted distribution of $t l/N$ tends to the law of $Q$. The extra block can affect a log-plus moment by at most $O((\log l)^3/\sqrt l)=o(1)$ since $t\le N$. Rounding down lengths has uniformly vanishing effect on log size. In particular if $d_H<\infty$, then $\mathbb E\log^+Q<\infty$ by $\log^+ Q\le\log^+(UQ)-\log U$, and the epoch log-plus moments converge to this expectation by dominated convergence.

At time $n$, each full epoch starting at $N\ge\varepsilon n$ contributes those local lengths dilated by $(N/n)L/l$. On $[\varepsilon n,n]$ the factor $L/l\to1$ uniformly and the maximum relative epoch size tends to zero. Thus sampling a step and testing any continuous function of $h$ gives the integral over $\varepsilon\le u\le1$ of its expectation at $uQ$, up to $o(1)$, by Riemann sums. Uniformity in dilation on this range follows from compactness and uniform continuity. The unfinished epoch has vanishing relative length. The earlier fraction costs at most $O(\varepsilon)$ in bounded tests. This proves $H_n\Rightarrow\mathcal L(UQ)$.

For finite $d_H$, choose $D=d-d_H\ge0$. Before allocating each sufficiently late epoch replace a share $4D/\log l$ of its atomic distribution by an atom at $l^{1/4}$. The weak limit is unchanged. At each dilation in $[\varepsilon,1]$ the local log-plus expectation gains $D+o(1)$ uniformly. For the original part the uniform convergence follows by integrability and the 1-Lipschitz dependence of the log-plus on log dilation. Earlier full epochs cost $O(\varepsilon)$ in this test too, since $(N/n)L/l\le1$ for $e\le N\le n$ and local log-plus expectations are bounded. Any cut epoch costs $O(L^{-1/4}\log L)$ even if its block is cut, as $h\le L$. The finite prefix is harmless. Integration in $u$ gives $d_n\to d_H+D$, proving Theorem 2.

## 7. Stretched exponentials

Let $m$ be the number of complete blocks, $s=m^\gamma$, $w_s=\gamma^{-1}s^{1/\gamma-1}$. For each fixed $q>0$,
$$
 \sum_{j\le m} T_j^q\sim w_s e^{qs}/q,\qquad
 n\sim w_s e^s,\quad L\sim s,\quad w\sim w_s .
 \tag{14}
$$
Indeed compare the increasing sum without floors to the integral and substitute $v=x^\gamma$. The endpoint summand is smaller by a factor of order $1/w_s$, and relative floor errors tend to zero away from any fixed prefix. The last incomplete block has length at most $T_{m+1}\sim e^s$ and is negligible in (14). The same estimates with a factor $\log^{-r}(t+2)$ in a power sum hold with extra factor $L^{-r}$ for fixed $r\ge0$. Terms with $j^\gamma<s-\sqrt s$ are exponentially negligible in $\sqrt s$, and an incomplete term is bounded by eventual increase of $t^q/\log^r(t+2)$. By (10), (6), (14) this gives the stated variance, since $w$ is a fixed power of $L$ times a constant. When $w/L\to\infty$ the independent centered renewal terms have Lyapunov ratio of order at most
$$
 \frac{n^3/(w^2 L^4)}{(n^2/(wL^3))^{3/2}}=O(\sqrt{L/w})\to0.
$$
The centered coupling error is negligible even on this smaller scale, proving the Gaussian assertion.

Under step sampling among complete blocks, $s-j^\gamma$ converges to a mean-one exponential variable, by (14) at $s$ and $s-v$ for fixed $v>0$. The scaled length $h$ divided by $L/w$ thus tends to $U$, uniform on $(0,1)$, with the incomplete block still negligible. All these ratios are bounded by $1+o(1)$. At $\gamma=1/2$, $H$ is uniform on $[0,1/2]$, $d_n\to0$, and (3) is (1). For $\gamma>1/2$ the profiles tend to $\delta_\infty$, giving the index-one Lévy density $a/x^2$ in (2). Moreover $d_n\sim\log(L/w)$ by the upper bound and the mass on ratios at least any fixed small positive number. Formula (4) concludes the proof.
