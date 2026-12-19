# Lower estimate from interpolation on the polar nodes

Use [the fixed-ring notation](proof.md). We prove $\liminf M_L/L^2>0.7176$. The method uses the angular equations in their dual polynomial form. A ring forced to have negligible moments below a cutoff must pay at least the cutoff in sources, by the rank of its angular moment matrix.

## 1. Polynomial data

Write $\theta_i=\arccos z_i$ and $y_i=\sin^2\theta_i$. Order the noncentral levels now by increasing $\theta$, from pole to equator. For $m\ge f$, $h=q_m$, the moment equations become
$$
 \sum_i b_i z_i^{\epsilon_m}\sin^m(\theta_i)c_{i,m} R(y_i)=0\quad(\deg R<h),
 \qquad \epsilon_m=2L-m-2(h-1)\in\{0,-1\}.
$$
Indeed $r_i^2=y_i/(1-y_i)$ and the cleared polynomials $y^j(1-y)^{h-1-j}$ form a basis. In particular the last odd degree has exponent $-1$ and is retained. With $D_i=\prod_{j\ne i}(y_i-y_j)$ there is a polynomial of degree at most $k-1$, $k=n-h$, such that
$$
 P(y_i)=D_i b_i z_i^{\epsilon_m}\sin^m(\theta_i)c_{i,m}.
$$
Lagrange interpolation gives the vanishing sums for every such polynomial by extracting the leading coefficient in degree $n-1$. The dimensions are both $k$.

Here are the node facts we use. The empirical measures $L^{-1}\sum_i\delta_{\theta_i}$ converge to $d\theta/\pi$ on $[0,\pi/2]$. Distances between consecutive nodes and from either endpoint are bounded below by $c/L$, and $b_i$ are bounded below by a reciprocal polynomial in $L$. For the weights use the Legendre formulas in the [proposers' Sections 7 and 14](https://github.com/DelicateNorman/planar-acoustic-aperture/blob/432466de17ca0b3786eceee0d918da5500eff75c/proof.md) with the polynomial Markov bound. For spacing, the functions $\sqrt{\sin\theta}P_{L+1}(\cos\theta)$ and $\sqrt{\sin\theta}\sin\theta P'_{L+1}(\cos\theta)$ solve normal-form equations with coefficient
$(L+3/2)^2+(1/4-j^2)/\sin^2\theta$, respectively $j=0,1$, by the Legendre equation. For ordinary zeros the first is at least $c/L$ from zero by $P_{L+1}(1)=1$, the bound by one and Markov's inequality. For derivative zeros use interlacing. Between first and last zeros the coefficient is bounded above by $CL^2$ so Sturm comparison gives the spacing, also across the equator by reflection. Neither rule has a zero at the equator for the parity at hand. On compact interior intervals comparison gives density $1/\pi$ on dividing by $L$, and the total count gives the asserted convergence.

Consequently $L^{-1}\log|D_i|$ tends uniformly to the same constant. In fact
$$
 \frac1\pi\int_0^{\pi/2}\log|\sin^2 v-\sin^2 t|\,dt=-\log 2 .
$$
Use the product of $\sin(v+t)$ and $\sin(v-t)$ and periodicity of the absolute sine. For this and for truncated products below, one can truncate each logarithmic singularity at distance $\delta$ first. The discarded average in absolute value, excluding a coincident node, is bounded by $C\delta(1+|\log\delta|)+O(\log L/L)$ by summing over distances at least $cj/L$ in increasing order, also for reflected endpoints. The remaining continuous kernels converge along every converging sequence of evaluation angles by weak convergence. The same argument works on the first $k$ nodes if $k/L\to a/\pi$, giving an integral from zero to $a$. Omitting any one additional noncoincident term changes the average by $O(\log L/L)$.

## 2. Exterior suppression

Pass along sequences with $m/L\to s=1+2a/\pi$, $0\le a\le1$. Then $k/L\to a/\pi$. Interpolate $P$ on the first $k$ nodes. For $\theta_i\to\theta>a$, using $|c_{j,m}|\le1$ there gives
$$
 \limsup L^{-1}\log|c_{i,m}|\le \max_{0<v\le a}G_a(v)-G_a(\theta),\qquad
 G_a(v)=s\log\sin v-\frac1\pi\int_0^a\log|\sin^2v-\sin^2 t|\,dt . \tag{1}
$$
Indeed the Lagrange factor at node $j$ is the product of $(y_i-y_l)/(y_j-y_l)$ over $l\le k,\ l\ne j$. The full derivative products $D_j/D_i$ cost only $\exp(o(L))$, as do $b_j/b_i$, the powers of $z$ outside the sine factor and the number of terms. Take a subsequence of maximizing indices. If the maximizing angle tends to zero, its sine power has logarithm divided by $L$ tending to minus infinity, and the other normalized terms stay bounded. This also covers $a=0$ with the right side interpreted as minus infinity.

For $a>0$,
$$
 \pi G'_a(v)=(\pi+2a)\cot v-\log\frac{\sin(v+a)}{|\sin(v-a)|}.
$$
On $a<v<\pi/2$ the derivative changes sign at most once, from negative to positive if it changes. In fact the logarithm divided by $\cot v$ is $2\tan a\cdot\operatorname{atanh}(z)/z$, $z=\tan a\cot v$, decreasing with $v$. Therefore it suffices to find a width $h$ with $G_a(a+h)>\max_{0<v\le a}G_a(v)$. All angles beyond $a+h$ then work too.

## 3. An elementary enclosure

On each band $u=(i-1)/50\le a\le v=i/50$ for $i=1,\ldots,50$, take $h=d_i/1000$, using this table in order:
~~~
 2  2  2  2  2  2  2   2   2   2
 2  2  2  2  2  2  2   2   2   2
 2  2  3  3  3  4  5   6   7   8
10 12 14 16 19 23 27  32  37  44
51 60 70 82 96 112 132 155 185 224
~~~
Put $K=\pi+2v$. The following lower bound on the gap multiplied by $\pi$ is positive on every band:
$$
 K\log\frac{\sin(v+h)}{\sin v}
 +h(\log h-1-h^2/15+C)
 -\exp(-K\cot v+v^2/15).
 \tag{2}
$$
Here $C=0$ for $2u<\pi/2$, otherwise $C=t^2/2+th/2+h^2/6$ with $t=2u-\pi/2$.

To prove (2), use $\log\sin x\ge\log x-x^2/5$ for $0<x\le1$ from $\sin x\ge x(1-x^2/6)$. For $0<w<a$ integrate the derivative from $a-w$ to $a$, dropping $-\log\sin(a+v')\ge0$ in the integrand. This yields at least
$$
 \pi(G_a(a)-G_a(a-w))\ge w(K\cot v+\log w-1-v^2/15)
 \ge -\exp(-K\cot v+v^2/15).
$$
We used monotonicity of $(\pi+2a)\cot a$. For the integral from $a$ to $a+h$ retain the exact cotangent integral. Its minimum over the band is at the upper endpoint since $(\pi+2a)\cot(a+x)$ decreases in $a$ for $0\le x\le h$. Integrating $\log\sin x$ gives the second term without $C$. The remaining $-\log\sin(2a+x)$ is nonnegative, and when $t\ge0$ it is at least $(t+x)^2/2$ by the second derivative bound for $-\log\cos$. This proves (2). [The rational verification](check.py) bounds every value from below by more than $0.001$. It uses alternating sine, cosine and arctangent enclosures, a positive log series with geometric remainder after range reduction, and a reciprocal exponential partial sum. The $\pi$ enclosure uses Machin's identity. No tests on a floating-point grid are needed.

## 4. Counting and the high-angle supplement

Let $h(a)$ be the table width (take the larger at a shared endpoint). The boundary $a+h(a)$ increases. For $\theta>a+h(a)$ all moments up to frequencies $(1+2a/\pi)L$ are exponentially small on compact subintervals with strict margin, apart from the low moments which vanish exactly. Indeed if uniform exponential smallness failed, a subsequence of offending modes would have a limiting parameter $a'\le a$ and (1),(2) at $a'$ give a contradiction. At band endpoints either adjacent test applies. At $a'=0$ use the zero-angle case. Strict diagonal dominance of the Toeplitz matrix then forces at least one more atom than the cutoff frequency. The baseline $f/L\to1$ holds on every ring.

We also use the proposers' interior bound $\liminf N_i/L\ge\sqrt3\sin\theta$ along every sequence $\theta_i\to\theta\in(0,\pi/2)$, where $N_i$ is the ring population. Here is the argument from their Sections 14–16 for context. Isolate the latitude on the doubled spherical quadrature with its cardinal Legendre-node polynomial times a smooth colatitude cutoff near $\theta$. The polynomial in $\cos\theta'$ has trigonometric degree at most $L+1$ and polynomial sup norm by their (8). Multiply by $e^{im\phi}$ for $1\le m\le(\sqrt3-\epsilon)L\sin\theta$. On a sufficiently small fixed support, each resulting frequency $|j|\le L+1$ obeys $j^2+m^2/\sin^2\theta'\le(4-\eta)L^2$ for some $\eta>0$. Harmonic degrees $l>2L$ have arbitrarily small power-law tails uniformly. Indeed for the phase $e^{ij\theta'+im\phi}$ divide the cutoff by $l(l+1)-j^2-m^2/\sin^2\theta'$ and apply $\Delta+l(l+1)$ to its product with the phase. Against the degree-$l$ harmonic this pairs to zero. The remaining differentiated amplitudes lose at least a factor $O(1/l)$ in each fixed smooth norm per iteration because the reciprocal and all its fixed derivatives are $O(l^{-2})$. Iterating and using the polynomial bound on the harmonic sup norm gives the claimed tail even after summing the latitude modes. The low-degree part integrates exactly to zero, so the isolated moment times its latitude weight is superpolynomially small. The weight has a reciprocal polynomial lower bound. Again use diagonal dominance.

Now count by horizontal layers of normalized frequency. The baseline contributes $1/2$. For $1<s<1+2/\pi$, the polar interpolation contributes the angles above $a+h(a)$, where $a=\pi(s-1)/2$. For $1+2/\pi<s<\sqrt3$ the spectral bound supplies the angles above $\arcsin(s/\sqrt3)$. These layers are disjoint in frequency. The count follows rigorously by first using strictly interior compact angle intervals at each frequency, their limiting density $1/\pi$, and Fatou's lemma applied to $L^{-1}\#\{i:N_i/L>s\}$ (use a slightly higher cutoff at strict angles). Thus
$$
 \liminf M_L/L^2\ge
 \frac12+\frac{2}{\pi^2}\left(\frac{\pi}{2}-\frac12-\frac{1484}{50000}\right)
 +\frac{\sqrt3}{\pi}\int_{x_0}^1\arccos x\,dx,\qquad
 x_0=\frac{1+2/\pi}{\sqrt3}.
$$
Using $\arccos x\ge\sqrt{2(1-x)}$ already gives a bound strictly above $0.7176$, verified in [the output](checks.txt). The center never affects the limiting count.
