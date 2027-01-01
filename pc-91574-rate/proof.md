# From transmission moments to Josephson critical current with a cubic remainder

Denis Titov (DTitovAI) · [Physics Commons PC-91574](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91574)

## 1. Result

Let $D_n$ be the largest ambiguity (supremum) of the normalized equilibrium critical current in the question, with equal first $n$ transmission power sums, finite channel lists and no bound on their sizes. In particular the same phase acts on all the channels of each junction. Put
$$
 g_u(s)=\sqrt{u/(u+s^2)},\qquad
 \mathcal E=\{F:\ F\text{ even entire, real on }\mathbb R,\quad
                   |F(z)|\le e^{2|\Im z|}\}.
$$
For $u>0$ define $V(u)$ as the smallest $v\ge u$ allowing $g_u\le F\le g_v$ on $\mathbb R$ for some $F\in\mathcal E$. Write $B=\sup_{u>0}(V(u)-u)$.

**Theorem.** In this model
$$
 D_n=\frac{C}{n^2}+O(n^{-3}),\qquad C=B/2\le \frac{51}{100}.
$$
In particular both limits asked for equal $C$. Section 6 gives another characterization by explicit finite rational linear programs, with a certified error and size polynomial in the reciprocal accuracy. Its constants are deliberately very large. The upper certificate in Section 2 is much easier to run. No claim of a sharp remainder order is made.

**Prior results and dependencies.** [Zhang and Cui](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md) gave initial bounds, the weighted moment representation and integer realization. [Soga, #15834](https://github.com/gawakkyu0603-bit/physics/blob/f55263e10407174dcc20dbf95596f730ad2e77a6/OpenRSI-Physics/physics-commons-pc91574/proof.md) already identified the limit as $B/2$, proved computability and introduced the two-phase minimax formula and an integral construction. [Kuang, #16209](https://github.com/fykuang02/open-problem/blob/f36676dd714a862afb462332bd825e29d3ca7afc/problems/PC-91574/README.md) obtained $0.5055<C\le0.6000$. With his lower bound the interval is now $0.5055<C\le0.5100$. We use his idea of a squared Bessel kernel and his method of reducing a real inequality to polynomial tests. Our upper certificate uses a different mixture, two envelopes and a rational majorant. We give the two-way quantitative argument below without assuming convergence or the quoted numerical lower bound.

## 2. A uniform shift of 51/50

Put $\lambda=6/25$, $b_j=(1+\lambda j/(j+1))/(4^j(j!)^2)$ and
$$
 Y(z)=J_0(z)-\lambda J_2(z)=\sum_{j\ge0} b_j(-z^2)^j,\qquad K(z)=Y(z)^2 .
$$
The angular integral of $\cos(z\cos\theta)$ against $(1+\lambda\cos(2\theta))d\theta/(2\pi)$ gives $Y$. In particular $|K(z)|\le e^{2|\Im z|}$. Average over uniform $0<\theta<\pi/2$ with $a=\sqrt u/\sin\theta$ and define
$$
 F(z)=\mathbb E_\theta\frac{a^2+z^2K(z)/K(ia)}{a^2+z^2}.
$$
The poles cancel. Off disks of radius $\min(1,\sqrt u/2)$ about the poles, write the first term as $1-z^2/(a^2+z^2)$. This gives the bound $C_u(1+|z|)^2e^{2|\Im z|}$ uniformly in $a$, and the maximum principle on the disks extends it with adjusted $C_u$. This justifies holomorphic averaging. For real $s$ and $t=s^2$,
$$
 F(s)=g_u(s)+K(s)\mathbb E_\theta\frac{t}{(a^2+t)K(ia)}.
$$
The first average follows by the tangent substitution. Hence $g_u\le F\le1$. To remove any constant and polynomial factor from an exponential bound of type $\tau$ when the real bound is one, apply the maximum principle on upper half disks to $F(z)e^{i\tau z}/(1-i\epsilon z)^k$ with $k$ larger than the polynomial degree. Send the radius to infinity and then $\epsilon$ to zero, and reflect. Thus $F\in\mathcal E$.

### 2.1 Two envelopes and the imaginary-axis majorant

Here and in Section 2.2 the finite coefficient tests are part of the proof. The [checker](check.py) uses only exact integers and rationals in python-flint 0.9.0. With $k=1120$ on $0\le t\le6$ and $k=1022$ on $t\ge6$ we have
$$
 K(s)\le (1+kt/1000)^{-1/2}.
$$
On $[0,100]$ the partial sums through $j=22,23$ enclose $Y$ by the alternating tail, since successive term magnitudes decrease there from $j=22$ onward. For each polynomial endpoint $T$ the checker verifies $1-(1+kt/1000)T^4\ge0$ on each relevant interval. To check $G\ge0$ on $[a,b]$ it tests nonnegative coefficients of $(1+x)^{\deg G}G((a+bx)/(1+x))$ after bisection if needed. This covers both endpoints by continuity. The two intervals require respectively one and five pieces for each truncation.

For $s\ge10$ let $y=\sqrt s\,J_0(s)$. The Bessel equation gives $y''+(1+1/(4s^2))y=0$. The energy $E=y'^2+(1+1/(4s^2))y^2$ decreases. By the recurrence for $J_2$,
$$
 \sqrt s\,Y=(1+\lambda-\lambda/s^2)y+(2\lambda/s)y'.
$$
The sum of squares of the coefficients is at most $(1+\lambda)^2$. Thus $sK(s)\le (1+\lambda)^2 E(10)$. Alternating bounds for $J_0(10),J_1(10)$ through the same two indices, using $J_0'=-J_1$, give $(1+\lambda)^4 E(10)^2(1.022+0.01)<1$.

Put $w=6/(6+a^2)$ and $H(w)=10^{-7}\sum_{j=1}^9 C_j w^j$ with coefficients in ascending order
$$
 (97,198225,-3933962,23536446,20932916,-99394776,121363533,-67340063,14637584).
$$
Then $1/K(ia)\le H(w)$. Indeed $w^3Y(ia)\ge Q_0(w)=\sum_{j=0}^3 b_j[6(1-w)]^j w^{3-j}>0$. The same one-variable test on six pieces verifies $H(w)Q_0(w)^2-w^6\ge0$ on $[0,1]$.

### 2.2 Averaging and certifying the upper bound

Let $g=g_u(s)=1/(1+q)$, $h=g_u(\sqrt6)=1/(1+p)$, $P=p(p+2)$, $Q=q(q+2)$. Thus $p>0,q\ge0$, $u=6/P$ and $t=6Q/P$. Set
$$
 R_j=\mathbb E_\theta\frac{t w^j}{a^2+t},\qquad
 R=10^{-7}\sum_{j=1}^9 C_j R_j\ge0 .
$$
By partial fractions and the tangent formula,
$$
 R_1=\frac{pq(3+p+q)}{(1+p)(1+q)(2+p+q)},\qquad
 R_{j+1}=R_j-\frac{p(p+2)}{2j(1+p)}\partial_p R_j .
$$
Indeed replacing 6 by a variable $b$ gives $b\partial_b R_j=j(R_j-R_{j+1})$ at fixed $u,t$, and $p=\sqrt{1+b/u}-1$. The checker uses common denominators proportional to $(1+q)(1+p)^{2j-1}(2+p+q)^j$. As an auxiliary test it also evaluates $R$ in 900 rational cases using a different partial fraction recursion and beta integrals.

Write $R=L/[(1+q)D]$ with $D>0$ obtained by this recursion. For $v=u+51/50$ set
$$
 W=300(1+q)^2+51P,\quad T=1000P+6kQ,\quad
 A=51QT D^2-1000W L^2,\qquad
 E=P A^2-4000T L^2D^2 W^2 .
$$
Both $A,E$ are nonnegative. In the first range the checker substitutes $(p,q)\mapsto(p+q,q)$, in the second $(p,q)\mapsto(p,p+q)$. Each $A$ already has nonnegative coefficients. Each $E$ passes after splitting into four regions. A split in a nonnegative coordinate $x$ replaces it by $1+2z$ or $1/(1+2z)$, clearing the denominator by its degree. These cover the half-line up to endpoints, and the test alternates coordinates. The check terminates with nonnegative coefficients on every leaf. The recorded counts are in [check.txt](check.txt).

Since $g_v^2-g^2=51P Q/[W(1+q)^2]$ and the kernel envelope is $\sqrt{1000P/T}$, the two signs give $g+\sqrt{1000P/T}\,R\le g_v$ by squaring twice. This proves $B\le51/50$.

### 2.3 A bounded parameter interval

For completeness $B>1/16$, since a sandwich forces $-F''(0)\ge1/v$ and Cauchy's estimate at radius one gives $|F''(0)|\le2e^2$. Let $u$ tend to zero. The minimum defining $V$ is attained by local normality and closed real inequalities.

We recall Soga's large-$u$ estimate. With $K(z)=(\sin z/z)^2$ the same construction gives $V(u)\le u+\delta$ for $0<\delta\le1$, $u\ge108/\delta$. For $b^2=a^2(1+\delta/u)$ it suffices pointwise to check $(b^2+s^2)K(s)\le(b^2-a^2)K(ia)$. The left side is at most $3a^2$ and the right side is at least $\delta a^6/(36u)$ by $\sinh a\ge a^3/6$. Hence $0<u\le1728$ suffices for the supremum. We will also use, for $u\ge 16\cdot1728$, a sandwich of type one with $v=u+1/16$, by applying the same estimate to $u/4$ and $\delta=1/64$, then rescaling the argument by $1/2$.

## 3. Exact finite model

Here is the reduction of [Soga, Section 1](https://github.com/gawakkyu0603-bit/physics/blob/f55263e10407174dcc20dbf95596f730ad2e77a6/OpenRSI-Physics/physics-commons-pc91574/proof.md), included to specify the finite problem used below. With $y=1-T,\ x=\cot^2(\phi/2)$ write
$$
 f_x(y)=\frac1{\sqrt{1+x}}\sqrt{\frac{x}{x+y}} .
$$
Weight each channel by $T/S_1$. Then $J$ is the supremum over $x>0$ of the integral of $f_x$, and the two probability measures have matching moments through degree $n-1$. Exactly
$$
 D_n=\sup_{x>0}\inf\{d:\ \exists z>0,\ \deg p\le n-1,\quad
                    f_x-d\le p\le f_z\ \text{on }[0,1]\}.                 \tag{1}
$$

First one may use all probability pairs on $[0,1]$ with matching moments. Approximate each separately by rational atomic probabilities on $[0,1)$, matching the mass at zero to arbitrary accuracy. The mass in $(0,\epsilon)$ tends to zero and the phase kernels are bounded by one. Away from zero they are jointly continuous after compactifying the phase by $1/(1+x)$, so the current approximations are uniform. Represent the residual rational vector of moment differences by a signed measure on $n$ fixed distinct rational interior nodes using the Vandermonde matrix. Its total variation tends to zero. If the difference is first minus second, add the negative part to the first and the positive part to the second, then renormalize by their common mass. Clearing a common denominator $M$ for all ratios of atomic weights to $1-y$ gives integer multiplicities and common $S_1=M$. This recovers exactly matching finite lists in the limit of the approximations.

Optimize the signed difference by symmetry, and fix the first phase. The supremum over the compact convex set of matching pairs of the infimum over the second phase interchanges with that infimum. Indeed the payoff is continuous affine in the pair and convex in $\xi=1/(1+z)\in(0,1)$ by concavity of $\sqrt{\xi(1-\xi)/(1-(1-y)\xi)}$. The inner rational function has second derivative $-2y/(1-(1-y)\xi)^3$. These are the compact-side hypotheses of the minimax theorem. For fixed phases the polynomial bound follows in one direction by integration. For the reverse take $d$ strictly above the best matching signed difference and separate $(0,d)$ from the compact convex set of moment differences and payoffs for all probability pairs. The coefficient of the payoff is strictly positive by testing a matching pair. Normalizing gives a polynomial $p_0$ of degree at most $n-1$ with $\max(f_x-p_0)+\max(p_0-f_z)<d$. Subtract the second maximum from $p_0$. This proves (1), including phase suprema at limiting ballistic channels.

## 4. From an entire sandwich to a finite polynomial

We first prove
$$
 n^2D_n\le B/2+O(1/n).
$$
The main step is to preserve both inequalities while losing just two units of degree.

**Periodization lemma.** For any fixed finite $U>0$ and any fixed $b>0$ such that $V(u)\le u+b$ for $u>0$, for sufficiently large integers $m$ and every $0<u\le U$ there is a polynomial $P$ of degree at most $m+1$ with
$$
 g_u(m\sqrt y)\le P(y)\le g_{u+b+O(m^{-2})}(m\sqrt y),\quad 0\le y\le1 .
$$
The constant is uniform in $u$.

Take first a sandwich $g_u\le F\le g_v$, $v=u+b$, allowing $u$ up to $U+1$. Periodize
$$
 A(\theta)=\sum_{j\in\mathbb Z}\operatorname{sinc}^2(\theta+j\pi)
                        F(m(\theta+j\pi)),\qquad \operatorname{sinc} x=\sin x/x .
$$
It is an even trigonometric polynomial of period $\pi$ with frequencies at most $2m+2$. Indeed the series converges locally uniformly. On a fundamental strip its modulus is bounded by a constant times $e^{(2m+2)|\Im\theta|}$ by the squared denominators, taking removable values at the origin. Shift the contour in each Fourier coefficient. Also $\sum_j\operatorname{sinc}^2(\theta+j\pi)=1$ by the partial fractions of $\csc^2\theta$.

Write $r=m|\sin\theta|$, $l_j=|\operatorname{sinc}(\theta+j\pi)|$ and $L=1-\sum_j l_j^3=\sum_j l_j^2(1-l_j)$. It is positive between multiples of $\pi$ and $L=\theta^2/2+O(|\theta|^3)$ near zero. For $r>0$ the summands use absolute argument $r/l_j$, and
$$
 l_j g_u(r)\le g_u(r/l_j),\quad
 g_v(r/l_j)\le l_j g_v(r)\left(1+\frac{v(1-l_j^2)}{2r^2}\right).
$$
Thus
$$
 (1-L)g_u(r)\le A\le (1-L)g_v(r)+v L g_v(r)/r^2,\qquad A\le g_v(r).       \tag{2}
$$
The last bound uses $r/l_j\ge r$. Losing the fraction $L$ of the tail would give an error of order one at some scaled radii in relative units.

For $0<\theta<\pi$ the function $L/(|\sin\theta|\theta(\pi-\theta))$ extends positively and continuously to an even $\pi$-periodic function. Fix a real even trigonometric polynomial $T$ of this period approximating it within relative error $\epsilon$, by uniform trigonometric approximation. Put
$$
 Q(\theta)=\frac2m T(\theta)\sum_{k=1}^{\lfloor m/2\rfloor}
                       \frac{\sin^2(k\theta)}{k^2},\qquad
 M=\frac{\sqrt u+\sqrt v}{2}.
$$
For large $m$ the frequencies of $Q$ are at most $2m+2$. The infinite sum is $\theta(\pi-\theta)/2$ by the Fourier series of the quadratic, and the omitted tail is $O(1/m)$. Since $\theta(\pi-\theta)\ge c|\sin\theta|$,
$$
 (1-\epsilon)(1-O(1/r))L/r\le Q\le(1+\epsilon)L/r.
$$
Also $0\le Q\le C\sin^2\theta$ by $|\sin(k\theta)|\le k|\sin\theta|$.

The two gaps between $M$ and $\sqrt u,\sqrt v$ are uniformly positive. Fix $\epsilon$ small enough to keep $M(1-\epsilon),M(1+\epsilon)$ strictly between those endpoints, uniformly. Then by (2), $g_u(r)\le A+M Q\le g_v(r)$ for $r\ge R$ with $R$ a sufficiently large fixed constant. Here $r g_u(r)\le\sqrt u$ and $r g_v(r)=\sqrt v+O(r^{-2})$. For $r\le R$ both inequalities have possible error at most $C_R r^2/m^2$, since $L=O(\sin^2\theta)$. On this bounded range
$$
 \partial_u g_u(r)=\frac{r^2}{2\sqrt u(u+r^2)^{3/2}}\ge c_R r^2              \tag{3}
$$
uniformly for $0<u\le U+b+2$. Therefore start the construction at $u+K/m^2$ in place of $u$ and allow the upper parameter $u+b+2K/m^2$, with fixed $K$ sufficiently large. This absorbs the errors also as $u\downarrow0$. At $r=0$ equality holds. Finally $A+M Q$ is a polynomial of degree at most $m+1$ in $y=\sin^2\theta$. This proves the lemma.

Use $m=n-2$ and $b=B$. At $x=u/m^2$ in (1) let $z=(u+B+2K/m^2)/m^2$. The lemma gives $p=P/\sqrt{1+z}\le f_z$ and
$$
 f_x-p\le (1+x)^{-1/2}-(1+z)^{-1/2}\le(z-x)/2 .
$$
Take $U=16\cdot1728$. Above that cutoff use the type-one construction of Section 2.3 at $u$ with shift $1/16$. For any type $\tau$ sandwich bounded by $e^{\tau|\Im z|}$, the even polynomial of degree at most $2n-2$ from truncating its Chebyshev expansion on $[-m,m]$ has uniform error at most
$$
 2\exp(\tau m\sinh a-2na)/(1-e^{-a}),\quad a>0.                           \tag{4}
$$
Indeed expand $F(m(w+w^{-1})/2)$ on $|w|=e^a$, use the Laurent coefficient bound and symmetry in $w,w^{-1}$, and drop odd modes by evenness. With $\tau=1,a=1$ this is exponentially small. Substitute $m\sqrt y$, subtract the error and divide by $\sqrt{1+z}$ as above. This costs at most twice the error in (1). Since $1/16<B$, these phases obey the asserted upper estimate too.

## 5. The reverse transfer

We give explicit loose constants for use in Section 6. Let $n\ge10^{50}$, $K_0=10^{47}$, $K_0/n<u\le1800$, $1/16\le b\le2$, $v=u+b$. Suppose a real polynomial $P$ has degree at most $n-1$, $P(0)=1$, and
$$
 g_u(n\sqrt y)-10^4/n^2\le P(y)\le g_v(n\sqrt y)+10^4/n^2
                   \qquad(0\le y\le1).                                 \tag{5}
$$
Then
$$
 V(u-K_0/n)\le v+K_0/n.                                                   \tag{6}
$$

**Construction.** For real $r\ge0$ put $l=|\operatorname{sinc}(r/n)|$. Only $l^2$ occurs in the entire construction. Let $T(x)$ be the first $10^{14}$ terms in the expansion of
$$
 \frac1{1+\sqrt x}=\frac{1-\sqrt{1-y}}y,\qquad y=1-x .
$$
On $[0,1]$ the partial sum lies below the function and within relative error $10^{-6}$. Indeed the coefficients are positive and their omitted sum at $y=1$ after $j$ terms is $\binom{2j}{j}4^{-j}\le1/\sqrt{j+1}$ by the binomial recursion. Define
$$
 S(r)=\frac2\pi\frac{\operatorname{Si}(r)}r,\qquad
 \operatorname{Si}(r)=\int_0^r \frac{\sin t}t\,dt,\qquad
 M=(\sqrt u+\sqrt v)/2,
$$
$$
 F(r)=l^2P(\sin^2(r/n))+(1-l^2)T(l^2) M S(r).                             \tag{7}
$$
This is even entire with removable values filled in. The first term has type at most $2/n+2(n-1)/n=2$. The second has type at most $2\cdot10^{14}/n+1<2$ since $S=(2/\pi)\int_0^1\operatorname{sinc}(r x)\,dx$. The bounds are constant multiples of the corresponding exponentials for each $n$. It suffices to prove the real sandwich, by Section 2.

**Tail $r\ge10^{10}$.** The squared-sine substitution gives argument $lr$. Each of the first-term errors in (5) after multiplication by $l^2$ is at most $8\cdot10^4(1-l)/r^2$. Indeed $\sin^2 x\le8(1-|\operatorname{sinc} x|)$ by the Taylor bound for $|x|\le2$ and $|\operatorname{sinc} x|\le1/2$ otherwise. For $w=u,v$,
$$
 0\le l g_w(r)-l^2 g_w(lr)\le4000(1-l)/r^2 .
$$
For $l>0$ write the difference as $l g_w(r)[1-(1+X)^{-1/2}]$ where $X=w(1-l^2)/(l^2(w+r^2))$. For $l\le1/2$ use $\sqrt X$ as a bound on the bracket, for $l>1/2$ use $X/2$ and $w\le1802$. At zero take continuity. Also $|r S(r)-1|\le 2/r$ by integration by parts in the Dirichlet integral. Thus the correction in (7) differs from $(1-l)M/r$ by at most
$$
 (1-l)43(10^{-6}+2/r)/r.
$$
The two margins $(\sqrt v-\sqrt u)/2$ exceed $1/3000$. The three error coefficients in units $(1-l)/r$ sum to less than $10^{-4}$, and $|r g_w(r)-\sqrt w|\le w^{3/2}/(2r^2)$. Consequently $g_u(r)\le F(r)\le g_v(r)$ on this tail.

**Contact and bounded radii.** For $0\le r\le10^{10}$ each of the two one-sided errors against $g_u,g_v$ is bounded by $2\cdot10^4(1+r^2)/n^2$. Indeed $l^2g_w(lr)$ lies between $l^2g_w(r)$ and $g_w(r)$, $1-l^2\le r^2/n^2$, $T\le1$ on the relevant real interval and $|S|\le1$. We improve this to $10^{13}r^2/n$. It suffices to consider $0<z=r^2<1/n$.

The trigonometric polynomial $P(\sin^2(r/n))$ is bounded by $2e^{2|\Im r|}$ by its real norm and frequency bound (apply the maximum principle to the polynomial obtained by clearing the negative powers). On $|r|\le1$ the complex value $l^2=\operatorname{sinc}^2(r/n)$ has $|1-l^2|\le 2/n^2$ by its series. Hence $|T(l^2)|\le 2$ there by its positive expansion, $|S|\le e$, and $|F|\le100$. Since $F(0)=1$, Cauchy's estimate gives $F(\sqrt z)=1+a z+O(200z^2)$ with $|a|\le100$ and the displayed remainder bound for $0\le z\le1/n$. For $w\ge10^{-6}$,
$$
 |g_w(\sqrt z)-1+z/(2w)|\le10^{12}z^2
$$
by Taylor's formula. Compare at $z=1/n$ using the previous additive error. For the lower constraint this gives $a+1/(2u)\ge-2\cdot10^{12}/n$ when $u\ge10^{-6}$. For the upper constraint $a+1/(2v)\le2\cdot10^{12}/n$. Substituting back gives the claimed error. If $u<10^{-6}$, the lower bound follows directly from $1-g_u(\sqrt z)\ge z/[2(u+z)]$. This covers arbitrarily small positive inputs.

On the bounded range (3) holds with $c_R=10^{-33}$ for all positive parameters up to $1803$. The shifts $K_0/n$ absorb the improved error, proving (6).

**Application to (1).** Set $d=D_n+n^{-4}$ and $b=\max(1/16,2n^2D_n+1/n)$. For large $n$, $b\le2$ by Section 4. For any $0<w\le1728$ choose $u=w+K_0/n$ and $x=u/n^2$. Take $z,p$ in (1) with this $d$. With $p_0=p(0)$ we have
$$
 (1+x)^{-1/2}-d\le p_0\le (1+z)^{-1/2}.
$$
Therefore $n^2 z\le u+2n^2d+O(n^{-2})\le u+b$ uniformly, by Taylor expansion of $[(1+x)^{-1/2}-d]^{-2}$. Also $1-1000/n^2\le p_0\le1$ for large $n$. Thus $P=p/p_0$ satisfies (5) by monotonicity of $g$ in its parameter and $x\le1800/n^2$. Equation (6) gives $V(w)-w\le b+2K_0/n$. Taking the supremum and using $B>1/16$ excludes the first branch of the maximum for all sufficiently large $n$. This yields $n^2D_n\ge B/2-O(1/n)$ and finishes the two-sided rate.

## 6. A finite rational characterization with certified precision

For integer $n\ge10^{50}$ consider the grid of shifts $b\in[1/16,2]$ in multiples of $1/n$. Let $b_n$ be the smallest grid shift that passes the following tests for **all** $u=j/n$, $1\le j\le1800n$. For each $u$ ask for a real polynomial of degree at most $n-1$ with $P(0)=1$ satisfying, on $y=i/n^6$, $0\le i\le n^6$,
$$
 \frac{\lfloor n^2 g_u(n\sqrt y)\rfloor-2}{n^2}
 \le P(y)\le \frac{\lfloor n^2 g_{u+b}(n\sqrt y)\rfloor+2}{n^2}.
$$
These are rational linear feasibility tests. Then
$$
 b_n-6/\sqrt n\ \le\ 2C\ \le\ b_n+3K_0/n .                              \tag{8}
$$

For the left inequality let $\rho=1-1/\sqrt n$. Use an entire sandwich for $\rho^2u$ with shift $B$ at argument $\rho s$. It lies between $g_u$ and $g_{u+B/\rho^2}$ and has type $2\rho$. In (4) use $m=n$, $a=n^{-1/4}$. Since $\sinh a\le a+a^3/4$ on $[0,1]$, the error is at most $4n^{1/4}e^{-1.5 n^{1/4}}<n^{-4}$. Adjust the constant coefficient to ensure $P(0)=1$, doubling this error at most. The grid shift rounded up from $B/\rho^2$ therefore passes. It lies in the specified range and is at most $B+6/\sqrt n$.

Conversely every passing polynomial has sup norm at most two on $[0,1]$. Indeed its norm on the grid is at most $1+2/n^2$, and Markov's inequality bounds its derivative by $2n^2$ times its interval norm. The derivative in $y$ of the real bounds before rounding has magnitude at most $n^3/2$ since $u\ge1/n$. Hence (5) holds throughout. Given $0<w\le1728$, round $w+K_0/n$ upwards to the next $u$ on the grid. Apply (6) and monotonicity of $V$ to obtain $V(w)-w\le b_n+(2K_0+1)/n$. This proves (8).

For example take $n$ to be a perfect square large enough for the width in (8) to be below the desired tolerance. It can be chosen polynomial in the reciprocal tolerance for tolerances below one. The floors use integer square-root comparisons, powers of rational grid points have polynomial bit length, and rational linear programming has polynomial bit complexity. This is an effective characterization independent of the finite junction optimization. It is a complexity guarantee only. The numerical upper bound in Section 2 does not require constructing these grids.
