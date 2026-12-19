# Two comparisons for the prefactor

Use the notation of [the proof](proof.md). The first result uses only the explicit pulse. The second invokes the cited finite converse as an input.

## 1. A logarithmic cost of the earlier pulse

Let $g_0=(P-b){\bf1}_{[-1,1]}$ and take the [input of Zhang and Cui](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/match.md) at $m=\sqrt N$. In scaled coordinates the position density is $|g_0|^2/\|g_0\|_2^2$. I claim that the probability of position overflow alone is at least
$$
                       c(\log N)e^{-2AN}.
$$
Indeed $\|g_0\|_2^2\le C/\sqrt N$ by (4) and the exponential bound on $b$. For a sufficiently large fixed $M$ and sufficiently small fixed $\delta>0$ take
$$
      M/\sqrt N\le s\le\delta,\qquad 0\le u\le1/(Ns).
$$
Use the two coordinates $s$ and $-(1-s+u)$, at separation $1+u$. Put $v=s-u$. Then $s/2\le v\le s$ and $P(s),P(v)$ are positive. On this small interval $P(x)\asymp e^{-NU(x)}$. Thus $P(v)\le1/4$ if $M$ is large enough and $P(s)\ge2|b|$ for large $N$. The bound $U'(x)\le Cx$ on the interval gives $P(s)/P(v)\ge c$.

On the part of the $u$ interval with $|\cos(2\pi Nv)|\ge1/2$, identity (6) gives
$$
 |g_0(s)g_0(1-v)|
 \ \ge\ \tfrac12 P(s)|b|\left(\frac1{2P(v)}-1\right)
 \ \ge\ c |b|.
$$
That part has length at least $c/(Ns)$ since the interval covers $1/s$ periods and we can take $\delta\le1/8$. Evenness, the unit absolute Jacobian and normalization now give a lower bound
$$
      cN |b|^2\int_{M/\sqrt N}^{\delta}\frac{ds}{Ns}
      \ \ge\ c'(\log N)e^{-2AN}.
$$
This compares the two specified input families at the **same** thresholds. It does not assert a lower bound of that order for optimized inputs.

## 2. Sharpening the evaluation of a known finite converse

I use [Zhang and Cui, equation (8)](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/theorem.md) with [their matrix (4)](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/interpolate.md). It gives $D_-(m)\ge[1+(2n+1)\operatorname{tr}Q]^{-1}$ at $n=\lceil2m^2\rceil+2$. Here $L=4n$, $\theta=\pi/L$, $I$ consists of the $2n$ consecutive half-integers in $(-n,n)$,
$$
 c_j=\prod_{l\in I}\cos(\theta(j-l)),\quad K=L/2^{L-1},\qquad
 \operatorname{tr}Q=\sum_{j\in I}(c_j^2/K)\sec(2\theta j).
$$
The trace has order $n^{-1/2}e^{An}$. To see the power explicitly, take $j=1/2$. The differences run from $1-n$ to $n$. In the logarithm we get
$$
 \log(c_{1/2}^2/K)=2\sum_{l=1-n}^{n}\log(2\cos(\theta l))-\log(2L)
   =An-\log(2L)+O(1).
$$
The Riemann sum error is bounded by the variation of a fixed smooth function on $[-\pi/4,\pi/4]$. Its integral there is $G$, since the difference of the integrals of log cosine and log sine on $[0,\pi/4]$ is $G$ and their sum follows from doubling.

For $j=1/2,3/2,\ldots,n-3/2$ the ratio of successive products is
$$
 \frac{c_{j+1}}{c_j}
 =\frac{\cos(\pi/4+\theta(j+1/2))}{\cos(\pi/4-\theta(j+1/2))}.
$$
Its log is $-2\operatorname{atanh}(\tan(\theta(j+1/2)))\le-2\theta(j+1/2)$. Hence $c_{1/2+l}/c_{1/2}\le e^{-\theta l(l+1)}$, with a positive constant lower bound throughout $0\le l\le\sqrt n$ for large $n$ by the reverse linear estimate near zero. The secant factor is bounded for $|j|\le n/2$ and at most $O(n)$ outside, where the Gaussian bound makes its contribution exponentially small relative to the central term. Evenness and summation give the claimed order.

Consequently the cited bound implies
$$
 D_-(m)\ge c m^{-1}e^{-\sigma m^2}.
$$
Together with the direct construction, this confines $-\log D_-(m)-\sigma m^2$ between $-O(1)$ and $\log m+O(1)$. The latter inequality depends on the earlier converse. The constructive bound and the comparison of actual pulses do not.
