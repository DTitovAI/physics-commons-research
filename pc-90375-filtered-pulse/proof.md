# A constant prefactor for the constructive two-copy homodyne bound

Denis Titov · Independent researcher · PC-90375

## 1. Result and relation to the earlier answer

Use $\widehat f(p)=\int f(x)e^{-2\pi i px}\,dx$. For a pure unit input used twice independently let $T(f,m)$ be the sum of the probabilities of absolute difference at least $m$ in position and momentum, with the two densities $|f|^2,|\widehat f|^2$ measured on fresh copies. Write $D_-(m)=\inf_f T(f,m)$ and $\sigma=16G/\pi$ for Catalan's constant $G=\sum_{j\ge0}(-1)^j/(2j+1)^2$.

Zhang and Cui have already proposed the sharp exponent and logarithmic remainders in their [independent-input manuscript](https://github.com/DelicateNorman/two-copy-square-concentration/tree/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint), including [their construction](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/match.md). I address the size of the loss in the constructive direction. I prove with absolute constants, for all sufficiently large real $m$,
$$
       D_-(m)\le C e^{-\sigma m^2}.
       \tag{1}
$$
The example has identical real even inputs. In particular $-\log D_-(m)\ge \sigma m^2-O(1)$. For comparison, at $m=\sqrt N$ the position tail alone of their specified endpoint-subtracted pulse with degree $N$ is at least $c\log N\,e^{-\sigma N}$ for all sufficiently large $N$ [as shown here](comparison.md). Thus the choice of input matters for the improvement. A separate corollary there estimates the trace in their finite converse, giving $D_-(m)\ge c m^{-1}e^{-\sigma m^2}$ using that converse. I leave the optimal prefactor open.

## 2. Hard cutoff and a filter in each quadrature

Use the [cosine product of Zhang and Cui](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/product.md). Set $h=1/(2N)$, $a=h/2$, $C_0(x)=\cos(\pi x/2)$, $t_j=(j+1/2)h$, and
$$
 P(x)=\prod_{j=-N}^{N-1}\frac{C_0(x+t_j)}{C_0(t_j)},\qquad b=P(1).
$$
Define the new pulse by
$$
 w(x)=P(x){\bf1}_{[-1,1]}(x),\qquad
 g(x)= C_0(x)\,\frac{w(x-a)+w(x+a)}2 . \tag{2}
$$
In particular no constant is subtracted on the interval. For $F(t)=\widehat w(Nt)$ and $H(t)=\widehat g(Nt)$,
$$
 H(t)=\tfrac12\{C_0(t-a) F(t-a)+C_0(t+a) F(t+a)\}. \tag{3}
$$
Indeed averaging the translations multiplies the scaled transform by $C_0(t)$ and the final multiplication shifts it. This makes the same endpoint damping available in both quadratures. Discontinuities are allowed by the $L^2$ problem.

We will use $N=\lfloor m^2\rfloor-4$, $d=\sqrt N$, and $f(x)=g(x/d)/(\sqrt d\,\|g\|_2)$. Reserving a fixed number of steps pays for the shifts and a loss near the transition at $1/2$. It costs only a constant factor in (1). All constants below are absolute and the estimates concern sufficiently large $N$.

## 3. Uniform product estimates

Put $A=\sigma/2$, $L(x)=\log|C_0(x)|$ and
$$
 U(x)=2\int_{-1/2}^{1/2}(L(v)-L(v+x))\,dv,\qquad 0\le x\le1 .
$$
The [profile identities](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/cost.md) follow by differentiating the moving interval,
$$
 U'(x)=2\log\frac{C_0(x-1/2)}{|C_0(x+1/2)|}
       =2\operatorname{atanh}(\sin\pi x),\qquad
 U(x)+U(1-x)=U(1)=A .
$$
The log singularity is integrable. At $x=1$ the integral reduces to $(8/\pi)\int_0^{\pi/4}\log\cot t\,dt=8G/\pi$ by substituting $\tan t$ and integrating the alternating series. In particular $U$ is increasing, comparable to $x^2$ near zero, and $U'(x)\ge c\min(x,1-x)$. The latter inequality is used almost everywhere.

We need a uniform **constant** in
$$
 |P(x)|\le C e^{-NU(x)}\quad (0\le x\le1),\qquad
 |b|\asymp e^{-NA}. \tag{4}
$$
Here and below $\asymp$ means two-sided comparison by positive absolute constants. To see (4), for a mesh of width $h$ compare the sum of sampled logs at cell midpoints with $h^{-1}$ times the integral over the cells. A smooth part with bounded second derivative costs $O(h^2)$ per cell. At a simple log zero $z$ separate $\log|v-z|$ from the smooth part. At distance at least $2h$ its cost is bounded by $C h^2/|v-z|^2$ per midpoint by Taylor's formula. This sums to $O(1)$. In the remaining bounded number of cells rescale by $h$. The sample minus cell average of the log is bounded above uniformly, and bounded below as well when the sample distance is at least $h/2$. Exact zeros present no difficulty for the upper bound. The intervals used here meet at most a bounded number of such zeros. Apply this to the numerator and the smooth denominator of $P$, using the two-sided estimate at $x=1$ where the closest samples are at distance $h/2$. On $0\le x\le1/4$ the estimate for $P$ is two-sided and $P>0$ since the logs are smooth.

Thus $\|w\|_1=O(N^{-1/2})$, $\|w\|_2^2\asymp N^{-1/2}$ and
$$
                     \|g\|_2^2\asymp N^{-1/2}. \tag{5}
$$
For the last lower bound take $|x|\le 1/(10\sqrt N)$, where both shifted terms are uniformly positive. The upper bound uses translation invariance.

## 4. Uniform control in momentum

Two exact identities are
$$
 C_0(x-1/2)P(x+a)=C_0(x+1/2)P(x-a),\qquad
 P(x)P(1-x)=b\cos(2\pi Nx). \tag{6}
$$
The first follows by cancellation of shifted products. For the second, the two factors have between them the $4N$ distinct half-mesh zeros modulo two of the cosine on the right. Multiplication by $e^{2\pi i Nx}$ gives polynomials of degree at most $4N$ in $e^{i\pi x}$ and evaluation at zero fixes the constant.

We refine the [Fourier recurrence](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/recurrence.md). Inserting $w$ into the first identity in (6) leaves a residual supported on intervals of total length $O(h)$ at the two ends. Its supremum is $O(e^{-NA})$ by (4), since $U(1-h)=A-O(h^2)$. Fourier transformation at frequency $N(u+a)$ gives
$$
 |C_0(u+h-1/2) F(u+h)-C_0(u+1/2)F(u)|\le C h e^{-NA}. \tag{7}
$$
The factor $h$ is needed. It results from the hard cutoff with no endpoint subtraction.

For $0\le t\le1$, write $t=u_0+Jh$, $0\le u_0<h$. On each step from $u$ to $u+h$ the denominator in (7) is at least $1/\sqrt2$. Over consecutive steps the absolute multiplier telescopes to a ratio of two bounded positive endpoint factors $C_0(u-1/2)$ times the product of
$$
 r(u)=\frac{|C_0(u+1/2)|}{C_0(u-1/2)}
       = e^{-U'(u)/2}.
$$
For a segment of $\ell$ steps the product is bounded by $C\exp(-c h\ell^2)$. Indeed only $O(1)+2s/h$ grid points in $[0,1]$ have $\min(u,1-u)<s$. Taking $s=\ell h/8$ proves the estimate for large $\ell$ and a constant covers the others. Every zero numerator simply kills that part. The total transported residual is consequently $O(h^{1/2}e^{-NA})$ by summing in $\ell$.

For the homogeneous product apply the midpoint argument of Section 3 to $\log r$ on the cells centered at $u_0,\ldots,u_0+(J-1)h$. It has one simple log singularity and a smooth remainder. The lower integration endpoint $u_0-h/2$ differs from zero by at most $h/2$ where $\log r$ is smooth. The upper endpoint is $t-h/2$. Thus for $J\ge1$
$$
 \prod_{j=0}^{J-1}r(u_0+jh)\le C e^{-N U(t-h/2)}.
$$
The bound for $J=0$ takes the exponent zero. With $|F(u_0)|\le\|w\|_1$ we obtain the particularly convenient shifted estimate
$$
         |F(t)|\le C N^{-1/2}\exp[-NU((t-a)_+)]\quad(0\le t\le1). \tag{8}
$$

For $t\ge1$ we also need the integrated estimate
$$
                \int_1^\infty |F(t)|^2dt\le C N^{-3/2}e^{-2NA}. \tag{9}
$$
Use [vertical contour integration](https://github.com/DelicateNorman/two-copy-square-concentration/blob/0e925b2d7ad78ce6dead4f500749d42d960bd113/midpoint/vertical.md) on $P$ itself from $[-1,1]$ downwards. The bottom vanishes as the depth grows since $P$ has harmonics at most $N$ in $e^{i\pi x}$. By evenness, period two and (6),
$$
 |P(\pm1-iy)|=|b|\frac{\cosh(2\pi Ny)}{P(iy)},\qquad
 P(iy)\ge\cosh^{2N}(\pi y/2)
$$
where opposite shifts pair and $|C_0(s+iy)|^2=C_0(s)^2+\sinh^2(\pi y/2)$. Consequently
$$
 |F(t)|\le C e^{-NA}\int_0^\infty
 e^{-2\pi N(t-1)y}\operatorname{sech}^{2N}(\pi y/2)\,dy
 \le \frac{C e^{-NA}}{\sqrt N(1+\sqrt N(t-1))}.
$$
For the last step integrate the hyperbolic factor alone using $\log\cosh(\pi y/2)\ge c\min(y^2,y)$, or the exponential alone for $t>1$, and take the better estimate. Squaring and integrating gives (9).

## 5. Constant loss after integration

In coordinates divided by $d$ the two probability densities are $|g(x)|^2/\|g\|_2^2$ and $N|H(x)|^2/\|g\|_2^2$. Let $B=1+a$. Each gives mass $O(e^{-2NA})$ to $|x|>B$ by (2), (3), (5) and (9). On $0\le x\le B$ both densities satisfy
$$
       \rho(x)\le C\sqrt N\, (B+2a-x)^2 e^{-2N U((x-2a)_+)}. \tag{10}
$$
Indeed $|C_0(x)|$ and $|C_0(x\pm a)|$ are at most $C(B+2a-x)$ over $[0,B]$. The margin $2a$ in the prefactor matters near the ends. For position use (4) and the hard cutoff. In momentum (8) applies on the inner frequency range and the pointwise estimate proving (9) covers arguments above one. In both representations the absolute shifted argument is at least $x-a$.

Here $m/d\ge 1+4a$ since $m^2\ge N+4$. For a pair inside $[-B,B]$ giving overflow, its absolute coordinates $x,y$ obey $x+y\ge1+4a$ and both exceed $2a$. Put $s=x-2a$, $t=y-2a$. Then $s,t\in[0,1]$ and $s+t\ge1$. By evenness and (10) it suffices to bound
$$
 N\int_{1/2}^1 (1-t+a)^2
       \int_{1-t}^{t} e^{-2N[U(s)+U(t)-A]}\,ds\,dt. \tag{11}
$$
Here we took $s\le t$ and bounded the other polynomial factor by a constant. For $1-t\le s\le t$,
$$
 U(s)+U(t)-A=U(s)-U(1-t)\ge c(1-t)(s-(1-t)).
$$
It follows that (11) is bounded by
$C N\int_0^{1/2}(v+a)^2\min(1,(Nv)^{-1})\,dv=O(1)$.
Including the exterior mass proves $T(f,m)\le C e^{-2AN}$. Since $0\le m^2-N<5$, this gives (1).
