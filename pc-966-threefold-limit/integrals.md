# Enclosing the two scalar integrals

The notation is from [the threefold estimate](threefold.md). Run **python3 tangent.py**. Only python-flint is required. The program tests (17) with a margin $1/1000$. It constructs a finite covering in exact rational arithmetic and evaluates elementary functions and sums with Arb balls at 100 bits. There are no floating-point decisions concerning the parameters.

## Infinite ratio and the coordinate axes

For $0\le d\le\pi/2$ we have $B_0(d)\ge\log 2$ by the pointwise integrand. The endpoint at zero is interpreted by continuity. Since $I\le\pi/2$, the right side of (15) is at most $-r\log 2+3\pi/2$. Thus the numerator in (16) vanishes for $r\ge7$. For smaller ratios, a useful stronger lower bound is
$$
 B_0(d)\ge 2\log 2\left(1-\frac{2d^2}{3\pi^2}\right).
$$
Indeed $\log\cos\sqrt u$ is concave for $0\le u\le(\pi/4)^2$ since $\tan y/y$ increases for $0<y\le\pi/4$. Apply the chord and integrate.

For fixed $w$ the function $\phi(z,r,w)$ increases weakly in both $z$ and $r$. For $w,r>0$ write the ratio inside the arctangent as
$$
 \frac{2r}{w}\frac{\tan(zr)}{zr}
 \frac{zw/2}{\tanh(zw/2)} .
$$
Both varying factors increase. Their values at zero are one. Extend the angle by $\pi/2$ when $zr\ge\pi/2$. At $w=0$ use $\pi/2$ for $r>0$ and zero for $r=0$. These extensions suffice for one-sided bounds even at the origin. The function decreases weakly in $w$.

## One rectangle

For $x\le z\le y$, $b\le r\le B$, put $d_-=xb$, $d_+=\min(yB,\pi/2)$. Discard the rectangle if $xb>\pi/2$. Use $N=256$ and $w_i=i/N$. For $w_i\le t\le w_{i+1}$ put $j=N-1-i$. A uniform upper bound for (15) is
$$
 F_i=-2b\log 2\left(1-\frac{2d_+^2}{3\pi^2}\right)
 +\frac2N\sum_{k=0}^i\phi(y,B/2,w_k)+\phi(y,B,w_j)
 -\frac1N\sum_{k=1}^j\phi(x,b,w_k).
$$
For a positive integral use left endpoints out to the longest permitted interval. For a subtracted integral use right endpoints up to the shortest permitted interval. The variable acc in the program contains $N$ times the sum of all terms except the single angle, maintained by prefix updates. A bound for $\mathcal U$ follows by summing
$e^{-axw_i}\max(F_i,0)$ and dividing by
$2\pi\sum_i w_i e^{-ayw_{i+1}}$. The common step cancels.

For (14) use $d_-/\pi+(1-d_-/\pi)e^{-a(M-x)}$ as the lower bound for its nonintegral part. The excess $I(v,d)-d$ is nonnegative. In the subtracted part extend integration to $y$. On each cell $[l,h]$ use $e^{ah}(I(l,d_+)-d_-)$. For the positive part restrict to $[0,M-y]$ and use $e^{-ah}\max(0,I(h,d_-)-d_+)$. Both intervals use $N$ equal cells when nonempty.

Start at $[0,22/5]\times[0,7]$. Check if the upper bound plus $1/1000$ lies below $1/3$ or below the lower bound for (14). Otherwise bisect the first side if $y-x>6(B-b)$ and the second side in all other cases. Both children include their shared edge. An unresolved cell at depth 27 fails the run. The run had depth 21, with 1,703 leaves settled by the speed, 826 by (14) and 23 outside the physical range. These are counts of parameter regions, not sample counts.

## Separate calculation

**python3 cross_tangent.py** uses Arb at 128 bits with 192 integration cells, a different splitting rule and the following modifications.

* The weaker estimate $B_0(d)\ge 2\log 2-d^2/9$ follows from $\tan y\le(4/3)y$ on $[0,\pi/4]$ by integration twice, using $\tan(\pi/4)/(\pi/4)=4/\pi<4/3$.
* Use $\pi/2-\arctan(\tanh(v/2)\cot\beta)$ for the angular primitive. In (15) the positive integral is bounded by trapezoids and the negative one by midpoint sums before subtraction. This follows from convexity in $v$ since $I_v=-\sin(2\beta)/(2(\cosh v-\cos(2\beta)))$. Convexity persists in the scaled limit $z=0$ by taking limits, and the saturated case is constant.
* Use exact exponential masses on each cell at $x$. For the denominator use $\int_0^1 t e^{-ayt}dt=[1-(1+ay)e^{-ay}]/(ay)^2$ with value $1/2$ at zero.
* For $v>0$ use $I(v,d)-d=\arctan(\sin(2d)/(e^v-\cos(2d)))$. The maximum sine is bounded by the appropriate endpoint or one across the peak. Its minimum is at an endpoint. The cosine decreases throughout. Use the resulting upper and lower bounds at the left and right ends respectively. For the very first upper cell use $\pi/2$.
* Bisect the first side if its length is at least four times the second. The run gave 1,003 speed leaves, 317 derivative leaves and 12 exterior leaves at the same margin. It would fail at depth 28.

Both implementations check the same analytical implication. Neither is an independent scientific review.
