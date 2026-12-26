# Exact block choice and critical visibility in PC-3106

## 1. Answer

Use noise fraction $\eta=1-v$. The exact integer choice maximizing the tolerated noise is

| number of settings $N$ | optimal bits per block |
|---:|---:|
| $1\le N\le757691$ | no violation at any visibility |
| $757692\le N\le1712380$ | 18 |
| $N\ge1712381$ | 19 |

The optimum in either nonempty regime is unique. For the indicated $k$ set
$$
p=2^{-k},\quad q=1-p,\quad W=1-q^N,\quad d=p q^{N-1},\quad
a=(1-\eta)/17,\quad b=\eta/4,\quad c=b(W-d),\quad t_i=apq^{i-1}+bd.
$$
With binary entropy $H$ in bits (including its continuous endpoint values) put
$$
J(c,t)=H(c+t)-\tfrac12 H(c)-\tfrac12 H(c+2t),\qquad
F_{k,N}(\eta)=k\sum_{i=1}^N J(c,t_i).
\tag{1}
$$
The answer is $v_*(N)=1-\eta_k(N)$ where $\eta_k(N)$ is the unique root $F_{k,N}(\eta)=1$ in $(0,1)$. Violation holds strictly above $v_*$ and fails at equality. This finite scalar equation with no remaining optimization specifies every answer exactly. To compute a root to any tolerance, enumerate rational pairs closer than that tolerance, dovetailing increasing-precision enclosures until opposite strict signs are found. Continuity and the strict signs below guarantee termination without deciding equality.

For $k=19$, let $\eta_\infty$ solve
$$
F_\infty(\eta)=19\sum_{j\ge0}J(b,apq^j)=1.
\tag{2}
$$
Then $v_*(N)\to1-\eta_\infty$ with
$4.942158\cdot10^{-9}<\eta_\infty<4.942160\cdot10^{-9}$.
The approach is eventually from below. At $N=757692$ the tolerated noise is only between $1.05\cdot10^{-15}$ and $1.06\cdot10^{-15}$.

These statements concern exactly the fair-bit, first-all-ones protocol. Das Bhowmik and Banik [1, Table I, Theorem 1 and Corollary 1] gave the box and a sufficient noiseless certificate at 757693 settings for 18 bits. Their lower bound discards information from a negative guess. The sufficient noise guarantee for a different test in [2, Supplement S2.7, (S39)] does not optimize (1). Below, finite strict inequalities are proved by the accompanying integer interval certificate. The remaining arguments are analytic.

## 2. The channel and the strict threshold

Condition on the requested bit in block $i$ being 0 or 1. The probability of any all-ones block is respectively $W-d$ or $W+d$, since the other blocks fail together with probability $q^{N-1}$. The probability that block $i$ is first is respectively 0 or $2pq^{i-1}$. When no such block exists Alice sends 1, so even white noise cannot produce a positive guess there. Otherwise the conditional success event for guessing 1 has probability $b$ plus $a$ if the indices match. Thus the two probabilities of guessing 1 are $c$ and $c+2t_i$. This gives (1) for all $k,N$.

By the log-sum inequality mutual information is convex in the channel at fixed input distribution. Hence $F$ is convex in $\eta$. At $\eta=1$ every requested guess can be coupled to the *same* flag, the indicator of a nonempty choice times an independent Bernoulli$(1/4)$. Independence of the data bits implies that the sum of their individual informations with this flag is at most the information of the whole string with it, at most $H(1/4)<1$. Thus a violation requires $F(0)>1$. In that case continuity and convexity give exactly one root, with strict positive and negative signs for $F-1$ on its left and right respectively. This reasoning does not assume that noise makes every individual term decrease.

## 3. The noiseless screen

Expanding $(1-x)\ln(1-x)$ yields
$$
J(0,t)=t+\frac1{\ln 2}\sum_{r\ge2}\frac{(2^{r-1}-1)t^r}{r(r-1)}.
$$
Here $0\le t\le1/34$. Bounding the terms from degree three by a geometric series gives a remainder at most $2t^3$ (use $4/[6\ln 2(1-2t)]<2$). In particular $J(0,t)\le t+t^2$. The clean score increases with $N$ and satisfies
$$
 F_{k,N}(0)\le\frac{k}{17}(1+p/17)\min(1,Np).
\tag{3}
$$
This excludes $k\le16$ always and $k\ge22$ through $N=2750000$, using decreasing $kp$ there. For the other cases set
$$
B=k\left[\frac{W}{17}+
 \frac{(p/17)^2(1-q^{2N})}{2\ln 2(1-q^2)}\right].
$$
Then $B\le F(0)\le B+2k(p/17)^3/(1-q^3)$. Substitution (routine `certify_base`) gives

| $k$ | $N$ | sign of $F(0)-1$ |
|---:|---:|:---:|
|17|1980000|−|
|18|757691|−|
|18|757692|+|
|19|1170000|−|
|20|1980000|−|
|21|2750000|−|

At 757692 the score for 18 lies in $(1.00000004752,1.00000004754)$. This proves the exact first size and leaves only 18 through 1170000. The first two noisy comparisons in `verify` give the very small noise bracket in Section 1.

## 4. Bounds across ranges of sizes

All the noisy comparisons here and in Section 5 have $c>0$, $t\ge0$, $c+2t<1/10$. In this range
$$
0\le J_t=\log_2\frac{(c+2t)(1-c-t)}{(c+t)(1-c-2t)}<2,\qquad
L=-J_c=\tfrac12\log_2\frac{1+t^2/[c(c+2t)]}{1+t^2/[(1-c)(1-c-2t)]}\ge0 .
$$
The latter decreases with $c$ and increases with $t$, as seen by differentiating (the two denominators in the sign test for $L_t$ are $(c+t)(c+2t)$ and $(1-c-t)(1-c-2t)$). Also $J\le t^2/c$ by the second difference and $-H''(x)=1/[(\ln 2)x(1-x)]$.

For $l\le N\le u$ bound the sum below by taking $l$ terms but $c,d$ at $u$, and above by taking $u$ terms but $c,d$ at $l$. Indeed $c=b(1-q^{N-1})$ increases, $d$ decreases, and every summand is nonnegative. For $u=\infty$ the lower bound uses $c=b,d=0$. For the upper use $c$ at $l$, sum to infinity with $d=0$, and add $2kb$ since $Nd\le W\le1$ and $J_t<2$. These are `bounds` in the certificate.

The table reports strict comparisons at **one common noise per row**, in units of $10^{-9}$. The indicated lower bounds exceed 1, and upper bounds are below 1. Together with (3) and Section 3 these settle all sizes except the interval treated in Section 5.

| $[l,u]$ | noise | lower succeeds for | upper fails to reach 1 for |
|---|---:|---|---|
|1170000–1500000|3.1|18|19|
|1500000–1650000|3.62|18|19|
|1650000–1800000|3.2|18,19| |
|1650000–1800000|4.2| |18,19|
|1800000–1980000|3.84|19|18|
|1980000–2750000|4.1|19|17,18,20|
|2750000–infinity|4.8|19|17,18,20|

For the last row consider also any $k\ge21$ that could violate at zero noise. By the first inequality used in (3), $W>17/[k(1+p/17)]$, hence $W-d>16/k$ (use $d\le p$ and $(k+1)p<1$). For $21\le k\le26$ the infinite upper bound just described with $c=16b/k$ and the same additive $2kb$ is below 1 in each case (largest upper bound below 0.986). For $k\ge27$, $t_i\le (a+b)pq^{i-1}\le pq^{i-1}/16$. Hence
$$
 F\le\frac{k^2p}{256\cdot16b(2-p)}<0.56
$$
by summing the squares. The bound decreases after 27. This controls even choices of $k$ diverging with $N$.

## 5. Why there is just one switch

For $1650000\le N<1800000$, compare $(N,\eta)$ with $(N+1,\eta+h)$, where $h=10^{-15}$ and $3.2\cdot10^{-9}\le\eta\le4.2\cdot10^{-9}$. For each old term, writing $\tau_i=pq^{i-1}$,
$$
\Delta c=h(1-q^N)/4+bpq^{N-1},\qquad
\Delta t_i=-h\tau_i/17+hpq^N/4-bp^2q^{N-1}.
$$
Change $c$ first and then the $t_i$. The entire effect of the latter changes in absolute value, including the factor $k$, is less than $0.01\cdot10^{-9}$ since it is bounded by
$$
38\left[h/17+1800000\left(h/2^{20}+1.05\cdot10^{-9}/2^{36}\right)\right].
$$

* For 18 bits, $q^{N-1}<0.00186$, so $0.79\cdot10^{-9}<c,c+\Delta c<1.06\cdot10^{-9}$ and $\Delta c>0.24\cdot10^{-15}$. For at least the first $2^{19}$ terms $t_i>30\cdot10^{-9}$. There $L\ge L(1.06\cdot10^{-9},30\cdot10^{-9})>1.8$ throughout the $c$ change. Thus the loss exceeds $18\cdot2^{19}\cdot1.8\cdot0.24\cdot10^{-15}>4\cdot10^{-9}$. The new term has $t<0.421\cdot10^{-9}$ and adds at most $18J(0.79\cdot10^{-9},0.421\cdot10^{-9})<2\cdot10^{-9}$. The score falls.
* For 19 bits, $0.0322<q^N\le q^{N-1}<0.0431$, giving $0.76\cdot10^{-9}<c,c+\Delta c<1.06\cdot10^{-9}$ and $\Delta c<0.337\cdot10^{-15}$. The old $t_i$ are below $113\cdot10^{-9}$ so $L\le L(0.76\cdot10^{-9},113\cdot10^{-9})<3.2$. The loss is below $19\cdot1800000\cdot3.2\cdot0.337\cdot10^{-15}<37\cdot10^{-9}$. The new term has $t>3.60\cdot10^{-9}$ and adds at least $19J(1.06\cdot10^{-9},3.60\cdot10^{-9})>43\cdot10^{-9}$. The score rises.

See `crossing` for the endpoint substitutions. Section 4 puts both roots in the comparison window. Applying the respective inequalities at each root gives
$$
\eta_{18}(N+1)<\eta_{18}(N)+h,\qquad
\eta_{19}(N+1)>\eta_{19}(N)+h.
$$
Thus the difference in favor of 19 increases strictly. Two final comparisons using (1) suffice:

| $N$ | $\eta$ | sign at 18 | sign at 19 |
|---:|---:|:---:|:---:|
|1712380|$3.75281244\cdot10^{-9}$|+|−|
|1712381|$3.752814\cdot10^{-9}$|−|+|

This proves the whole table in Section 1. No interpolation between integer sample sizes is needed.

## 6. Limit and direction of convergence

Fix $k=19$. In (2) the summands decrease strictly for $0<\eta<1$ since $b$ increases and $a$ decreases. The signs of the derivatives in Section 4 still hold because $b+2ap<1/2$. The series is continuous even at the endpoints by domination by $J(0,pq^j/17)$, which is summable. It starts above 1 and ends at zero. The last two comparisons of the certificate give the bracket in Section 1.

For $\eta$ in a fixed small closed neighborhood of that bracket let $u_j=apq^j$ and $z=q^N$. Uniformly there, Taylor expansion gives
$$
F_{19,N}(\eta)=F_\infty(\eta)+C(\eta)z+O(Nz^2),\qquad
C(\eta)=\frac{19 b}{q}\sum_{j\ge0}[-J_c(b,u_j)+pJ_t(b,u_j)]>0.
$$
Indeed the changes in the two arguments for retained indices are $-bz/q$ and $bpz/q$. Second derivatives are bounded on this compact interior range. The missing tails of $J$ and its first derivatives are respectively $O(z^2)$ and $O(z)$ since $J(c,0)$ and both first derivatives there vanish. Smoothness and the geometric decay likewise justify two derivatives of $F_\infty$ and one of $C$ termwise (expand in the second argument at zero). In particular $F_\infty'(\eta_\infty)<0$. Uniform convergence first traps the root in the neighborhood and gives displacement $O(z)$ by the mean value theorem. Substitution yields
$$
v_*(N)=1-\eta_\infty+
\frac{C(\eta_\infty)}{F_\infty'(\eta_\infty)}q^N+O(Nq^{2N}).
$$
The leading correction is strictly negative. Since $q<1$ is fixed, even the consecutive differences are eventually positive.

## 7. Reproducing the finite inequalities

Run `python3 -I -B check.py` with assertions enabled. All decision comparisons use integer interval endpoints. Decimal inputs are rational. The file checks the inequalities in Sections 3–6 and separately enumerates small input strings as a channel sanity check. The proof of the acceleration is included here because some of the score differences are below $10^{-9}$.

* Operations enclose their results on the grid $2^{-240}\mathbb Z$ by rounding outwards. For the natural logarithm, remove a power of two to leave $1\le x\le2$. Sum $2\sum_{i=0}^{63}y^{2i+1}/(2i+1)$ for $y=(x-1)/(x+1)$. The positive remainder is bounded by $3/3^{129}$ since $y\le1/3$. This also encloses $\ln 2$. Use monotonicity for interval endpoints.
* Write the entropy via $x\ln x+(1-x)\ln(1-x)$. Each nonconstant part is a sum of $x_j\ln x_j$ for $x_j=u+v q^j$ over a block of length $r\le2^{k-1}$ starting at $j=0$ (the preceding power goes into $v$). Put $m=(1+q^{r-1})/2$, $z=u+vm$, $y_j=(v/z)(q^j-m)$. The program checks $z>0$ and $2|v/z|(1-q^{r-1})<1$, so $|y_j|<1/4$, including negative $v$. Use
$$
x_j\ln x_j=z\left[\ln z+(1+\ln z)y_j+
 \sum_{s=2}^{44}\frac{(-1)^s y_j^s}{s(s-1)}+R_j\right],
\qquad |R_j|\le2\cdot4^{-45}.
$$
  This follows by the geometric bound on the omitted series of $(1+y)\ln(1+y)$. Sum powers by the binomial formula using $\sum_{j<r} q^{ij}=(1-q^{ir})/(1-q^i)$ for $i>0$ and $r$ for $i=0$. All cancellation is covered by interval arithmetic.
* Infinite sums with zero bias are cut at $n=30\cdot2^k$. The bound $J(c,t)\le t^2/c$ gives a tail at most $k(ap)^2q^{2n}/[c(1-q^2)]$. The implementation conservatively uses twice this quantity.

## References

1. Das Bhowmik and Banik, [Almost-Quantum Correlations Violate Information Causality](https://arxiv.org/abs/2610.41444).
2. Chaturvedi and Pawłowski, [Information Causality Defeats Every Finite NPA Level](https://arxiv.org/abs/2611.21371).
