# An exponent where triangular zero packing loses, and the large-power lattice optimum

Denis Titov · PC-11577

## 1. Answer and scope

Write $\rho_\beta$ for the liminf in the question. Denote the optimized discrepancy of the triangular trial by $D_\triangle(\beta)$. The proposed general equality is false. In particular,
$$
 \rho_{128}<0.898<0.930<D_\triangle(128).                         \tag{1}
$$
The proof of (1) uses only integer checks after the analytic reduction. Independently of any computation, strict failure holds for **every sufficiently large real** $\beta$.

Here is a sharper lattice statement. Write $1-Q_\tau(\beta)$ for the optimized cell discrepancy of the weighted entire function with one simple zero per cell of shape $\tau$ and periodic weighted modulus. We take one primitive lattice period to be horizontal. Then
$$
 Q_\triangle(\beta)\sim \frac8\beta,\qquad
 \sup_\tau Q_\tau(\beta)\sim\sqrt{\frac{4\pi}{\beta\log\beta}}
 \quad(\beta\to\infty).                                         \tag{2}
$$
Thus the relative improvement in the portion of the constant function captured by the trial grows without bound. The right side of (2) concerns the family with one zero per cell. We obtain a lower bound for $1-\rho_\beta$ from this family. We do not identify the unrestricted optimum or the set of all exponents at which triangular optimality holds.

The target is the universal assertion in [Hedenmalm, §7.1, Conjecture 7.1.2](https://arxiv.org/abs/1602.03358), with the amplitude optimized as in the question. The cases of exponents one and two are untouched. See also [Wennman](https://arxiv.org/abs/1605.08674) on discrepancy densities and [Di Fratta and Slastikov, §8](https://arxiv.org/abs/2611.17543) on the quartic comparison. None of their inequalities is needed here.

## 2. Periodic competitors and polynomials

Write $\tau=a+ih$, $h>0$. Use $z=x+iy$, ordinary area and cell average $\langle\cdot\rangle$. Set
$$
 \theta(z)=\sum_{j\in\mathbb Z} e^{\pi i\tau j^2+2\pi ijz},
 \qquad F(z)= e^{-\pi y^2/h}|\theta(z)|,\quad
 M_p=\langle F^p\rangle,\qquad Q_\tau(\beta)=M_\beta^2/M_{2\beta}.
$$
Indeed the minimum of $\langle (b F^\beta-1)^2\rangle$ is $1-Q_\tau$ at $b=M_\beta/M_{2\beta}$. The series is locally normally convergent. Translation by $1$ leaves it invariant and translation by $\tau$ multiplies it by $e^{-\pi i\tau-2\pi iz}$. Thus $F$ is periodic and its means may be taken over the rectangle $0\le x\le1$, $|y|\le h/2$. Cancellation in pairs gives a zero at $(1+\tau)/2$. Integrating $\theta'/\theta$ along a translated fundamental parallelogram avoiding zeros gives $2\pi i$ by the two translation rules. This proves simplicity and excludes other zeros modulo the lattice.

Put $s^2=\pi\beta/(2h)$. In physical coordinates $w=sz$ we have
$$
 e^{-|w|^2}\left|b^{1/\beta}e^{\pi z^2/(2h)}\theta(z)\right|^\beta
 =bF(z)^\beta.
$$
The expression inside the modulus is entire in $w$. For each fixed disk its Taylor polynomials converge uniformly, including in the cost by continuity. The polynomial infimum is at most the cost of this trial on each disk. Disk averages tend to cell averages by bounding the boundary cells in a strip of fixed width. It follows that
$$
 \rho_\beta\le 1-Q_\tau(\beta).                                   \tag{3}
$$
In this step $\beta,\tau$ are fixed before taking the disk limit, and polynomial degree is free.

In the $z$ coordinates the Laplacian of $\log F$ is $2\pi$ times the point mass at the zero on the torus, minus $2\pi/h$. Two such profiles agree up to translation and a scalar, since after aligning zeros the difference of their logarithms is harmonic on a compact torus. This identifies $1-Q_{1/2+i\sqrt3/2}$ with the sigma-function trial of the question, whose periodic weighted modulus has the same divisor and curvature after scaling and taking the $\beta$-th root. It also shows that choice of a lattice basis is immaterial after rotation and area normalization. We can take $|a|\le1/2$, $a^2+h^2\ge1$ by taking a shortest primitive vector first and reducing the second along it. In particular $h\ge\sqrt3/2$.

## 3. An integer certificate at a fixed exponent

Here $a=1/2$ in both cells. Set $q=e^{-\pi h}$. The coefficient at frequency $r$ of $\theta^m$ is $i^r C_{m,r}$, where $C_{m,r}$ is the coefficient of $X^r$ in
$$
 \left(\sum_{j\in\mathbb Z}(-1)^{j(j-1)/2}q^{j^2}X^j\right)^m.
$$
Parseval in $x$, followed by completion of the square, gives
$$
 M_{2m}=\frac{S_m}{\sqrt{2mh}},\qquad
 S_m=\sum_{-m/2\le r<m/2} \big(C_{m,r}e^{\pi h r^2/m}\big)^2.       \tag{4}
$$
In detail, the $y$-integral at frequency $r$ contains $e^{-2\pi m(y+hr/m)^2/h}$. The absolute value of the renormalized coefficient is unchanged under $r\mapsto r+m$ by increasing every index in the convolution by one. In each residue class the shifted intervals tile the real axis. This proves (4), including the cell factor. In particular $Q_\tau(128)^2=S_{64}^4/(64h S_{128}^2)$.

[check.py](check.py) proves the following strict bounds with integers and rational numbers.
 
| $h$ | lower bound on $Q_\tau(128)$ | upper bound |
|---|---:|---:|
| $\sqrt3/2$ | $68/1000$ | $70/1000$ |
| $3/2$ | $102/1000$ | $103/1000$ |

Together with (3) these give (1). The code is part of the certificate. Here are the error details so the finite calculation can be implemented independently.

* With $P=10^{170}$, use Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and 160 alternating terms rounded down at scale $P$. The next positive term is less than one unit. Enclose the height by integer square root or use its exact value. For $x=\pi h/m$ or $\pi h$ enclose $e^x$ by positive Taylor terms through 220 with directed rounding. For $0<x<5$ the tail is bounded by $2\cdot5^{221}/221!<1/P$. Reciprocation gives intervals of width at most $2/D$ at scale $D=10^{150}$ for $e^{-x}$. All further products of positive endpoints are outward rounded.
* Use $|j|\le9$ in the base series and the lower endpoint for the magnitude. Each magnitude error is at most $500/D$ by the checked power table. Since $q<1/12$, the omitted absolute sum is at most $4/12^{100}$. Both base sequences have absolute sum below $5/4$. Each coefficient of a convolution is rounded down with error at most $1/D$. By induction in the supremum norm the error for any coefficient after $m$ multiplications is at most
$$
 m(5/4)^{m-1}\left(10001/D+4/12^{100}\right).
$$
Indeed convolution multiplies the previous error by at most $5/4$ and the error of the base sequence in absolute sum multiplies an exact coefficient bound $(5/4)^{m-1}$.
* Subtract and add that error before dividing magnitudes by the enclosure of $(e^{-\pi h/m})^{r^2}$. Bound each squared term outwards and compare the positive rational enclosures of $Q^2$ to squared endpoints. The minimum denominators are checked positive.

### 3.1. A second certificate by sampling the height

[crosscheck.py](crosscheck.py) checks the same intervals directly from the weighted series on horizontal lines. It does not implement the renormalization or division in (4). Set $v=y/h$ and translate $x$ by $-1/4$. The complex series whose modulus is being raised to a power is now
$$
 G_v(x)=\sum_{j\in\mathbb Z} b_j e^{-\pi h(j+v)^2} e^{2\pi i jx},
 \qquad b_j=1\ (j=0,1\bmod4),\quad b_j=-1\ (j=2,3\bmod4).
$$
Let $A_m(v)=\int_0^1|G_v(x)|^{2m}\,dx$. This is even and one-periodic by the original symmetries. Its equally weighted mean at $v=r/32$ for $0\le r<32$ differs from $M_{2m}$ by at most $M_{2m}/1000$. To see this, the $x$-integral is a sum of squared Fourier coefficients of $G_v^m$. For total frequency $k$ each summand is a nonnegative constant times $\exp(-2\pi m h(v+k/m)^2)$ by completing the square. The constants are unchanged under $k\mapsto k+m$ by shifting the indices, since the sign change depends only on the total frequency and $m$. Thus the resulting functions within each residue class are translated periodizations of a Gaussian. By the Gaussian Fourier transform the relative error for each of these means is bounded by
$$
 2\sum_{\ell\ge1}\exp[-\pi\,32^2\ell^2/(2mh)]
 \le 2/(e^8-1)<1/1000 .
$$
This argument only uses the common width, with no need for individual Gaussian amplitudes.

The program takes $|j|\le5$ and $|v|\le1/2$. With $\pi h>2.7$ and $e^{2.7}>14$, the missing absolute sum is below $4/14^{30}<1/D'$ for $D'=10^{32}$. Each retained magnitude is enclosed to within $2/D'$ using alternating rational bounds for Machin's identity and
$$
 (1-y/N)^N\le e^{-u}\le(1+x/N)^{-N},\qquad 0\le x\le u\le y<N,\quad N=2^{146},
$$
by directed integer squaring at scale $10^{86}$. The exact and approximate base series have absolute sums below $6/5$ by the checked bound. At multiplication number $l$ rounding costs at most $(10l+1)/D'$ in absolute sum, so the final error in the series for $G_v^m$ is at most
$$
 e_m=m(6/5)^{m-1}(23+10m+1)/D'
$$
in supremum norm by induction. Parseval evaluates the approximate square integral with absolute error at most $e_m(2(6/5)^m+e_m)$. The code adds this error before undoing the relative sampling error, and compares the resulting ratio directly with the displayed endpoints.

## 4. Triangular peaks and a compact family estimate

The torus Green-function theorem of Lin and Wang, in the form of [Bergweiler and Eremenko, theorem in §1](https://arxiv.org/abs/1507.01704), gives at most five critical points off the zero. Indeed $-\log F/(2\pi)$, after translation and subtraction of its mean, solves exactly their Green equation.

For the triangular lattice put the zero at the origin. The three nonzero half periods are critical by inversion. The two nonzero fixed points of rotation by $120^\circ$ on the torus are also critical. The map rotation minus identity has lattice index three and these two points have order three. At each of them the Hessian of $\log F$ is $-(\pi/h)I$ by rotation and the Laplacian, so both are strict maxima locally. All stated symmetries follow from uniqueness of the normalized Green function.

The three half periods are permuted by rotation through $60^\circ$. If one were a global maximum they would all be isolated strict maxima, so every critical point off the pole would be a strict local maximum. This is impossible. For the ascending gradient flow of $\log F$ each orbit stays in a compact superlevel away from the pole. Its omega limit is connected and consists of critical points by strict increase away from them, hence is a single critical point. Each isolated strict maximum has an open basin, by taking a small superlevel component in an isolating disk and using continuous dependence. Disjoint nonempty open basins cannot partition the punctured torus. Thus the two order-three points are precisely the global maxima, with equal value by inversion. Gaussian integration at the two peaks gives
$$
 M_p/(\max F)^p\sim 4/p
$$
since each contributes $h^{-1}\int_{\mathbb R^2}\exp(-p\pi |u|^2/(2h))\,du=2/p$. This follows by Taylor expansion, rescaling by $\sqrt p$ and Gaussian domination in fixed small disks. The complement is exponentially small. The first assertion of (2) follows.

For later use, on every compact family of reduced moduli there are $c,C>0$ such that
$$
 Q_\tau(\beta)\le C(\log\beta/\beta)^{1/2+c}\quad(\beta\ge 3).       \tag{5}
$$
We include details for degenerate maxima. Write $g=\log F-\max\log F$. Around a maximum of any limiting modulus one second directional derivative is strictly negative by the trace. In coordinates along that direction and its perpendicular write the variables as $u,v$. For all nearby moduli, solve $\partial_u g=0$ locally for $u=b(v)$ by the analytic implicit function theorem. Then $g(u,v)\le g(b(v),v)-c_0(u-b(v))^2$. The analytic profile $g(b(v),v)$ at the limiting modulus has some nonzero derivative of finite order $k\ge2$, since a constant profile would give infinitely many critical points. This derivative stays bounded away from zero on a smaller parameter neighborhood and interval. The additive normalization of $g$ does not enter derivatives.

A real function with $k$-th derivative bounded away from zero has a set of length $O(t^{1/k})$ where its values lie in any interval of length $t$. Indeed from a set of length $l$ choose $k+1$ points with spacings at least $l/(2k+2)$ by successively deleting neighborhoods. The divided difference is bounded by $C_k t/l^k$ and equals a $k$-th derivative divided by $k!$. Thus $\{g\ge-t\}$ in the chart has area $O(t^{1/2+1/k})$. Compactness gives finitely many charts, covering all near-maxima for sufficiently small $t$ by continuity of the normalized modulus on the family. Also $\langle e^{2\beta g}\rangle\ge c_1/\beta$ by a uniform second derivative bound near a maximum. Split the numerator mean at $t=3\log\beta/\beta$. Cauchy–Schwarz on the superlevel, and $e^{\beta g}\le\beta^{-3}$ elsewhere, yield (5).

## 5. Escape of the lattice shape

Let $h\to\infty$ and $\beta\to\infty$ jointly. Write $t=y/\sqrt h$, $u=2\pi x$, $A=\pi a$, $q=e^{-\pi h}$ and
$$
 f(x,t)=\log F(x+i\sqrt h\,t),\qquad m(x)=\max_{|t|\le\sqrt h/2} f(x,t).
$$
The maximum is near zero in $t$. Indeed
$$
 F(x+i\sqrt h\,t)\le\sum_{j\in\mathbb Z}e^{-\pi(t+j\sqrt h)^2}
 \le C e^{-\pi t^2}\quad (|t|\le\sqrt h/2,\ h\ge1).
$$
For the second inequality use $j^2-|j|$ in the exponent of the relative terms. On bounded $t$-intervals $F$ converges with every fixed number of derivatives to $e^{-\pi t^2}$, uniformly in $a,x$, by the series. Hence the maximum is unique in a fixed small neighborhood, with $f_{tt}=-2\pi+o(1)$ there. Uniformly for $p=\beta,2\beta$,
$$
 M_p=(1+o(1))(hp)^{-1/2}\int_0^1 e^{p m(x)}\,dx .
$$
Indeed bound the integrand in that neighborhood above and below by Gaussians centered at the maximizing $t$. The rest of any fixed compact interval is exponentially smaller, and outside a sufficiently large fixed interval the bound $e^{-\pi t^2/2}$ on $F$ has integrable powers with exponentially small tails. Thus arbitrarily fast growth of $h$ is allowed. With ordinary one-dimensional mean $E$,
$$
 Q_\tau=(1+o(1))\sqrt{2/(h\beta)}\,
          \frac{(E e^{\beta m})^2}{E e^{2\beta m}}.                  \tag{6}
$$
The last quotient is at most one.

We need the size of the residual variation along the maximizing curve. With errors in the $C^4$ norm in $x$ and absolute constants,
$$
 m(x)=2q\cos A\cos u+4\pi h q^2\sin^2 A\sin^2 u
          +O(q^2+h^2 q^3).                                         \tag{7}
$$
To verify this put $v=y$ and $L(x,v)=\log|\theta(x+iv)|$. On $|v|\le1$ the expansion
$$
 L(x,v)=2q\,\Re(e^{i A}\cos(u+2\pi i v))+O(q^2)
$$
holds with all mixed derivatives through order eight by the absolutely converging series and the logarithm near one. The maximizing $v$ solves $v=h L_v(x,v)/(2\pi)$. This contraction maps $[-1,1]$ into itself for large $h$ and yields the previously located unique maximum. Differentiating the equation up to four times gives $\|v\|_{C^4}=O(hq)$ since the coefficient of the highest derivative on the right is $O(hq)$. Now
$$
 L_v(x,0)=4\pi q\sin A\sin u+O(q^2),\qquad
 v=\frac h{2\pi}L_v(x,0)+O(h^2 q^2).
$$
Substitute in $L(x,v)-\pi v^2/h$ using the Taylor remainder $O(q\|v\|_{C^4}^2)$ in $C^4$. The gain over $L(x,0)$ is $h L_v(x,0)^2/(4\pi)+O(h^2 q^3)$, proving (7).

Choose $a=1/2$ and $h=(\log\beta+3\log\log\beta)/(2\pi)$. Then $\beta\|m\|_\infty=o(1)$ and (6) gives the lower asymptotic in (2). In particular this family alone and the triangular peak estimate disprove the conjecture without using the numerical certificate.

For the matching upper bound fix $0<\epsilon<1$. At $h\ge(1-\epsilon)\log\beta/(2\pi)$ use (6) and Cauchy–Schwarz. At smaller heights tending to infinity put
$$
 H=2q\cos A+4\pi h q^2\sin^2 A,\qquad B=\beta H.
$$
Here $\cos A\ge0$ and $H\ge c h q^2$ by splitting at $\cos A=1/2$. Thus $B\ge c h\beta^\epsilon$ and $B=O(\beta)$. By (7) the function $m/H$ is within $o(1)$ in $C^4$ of
$$
 \lambda\cos u+(1-\lambda)\sin^2 u,\qquad 0\le\lambda\le1 .
$$
At every point one of derivatives 1 through 4 of this family is bounded away from zero uniformly. Indeed their simultaneous vanishing forces the two nonconstant Fourier harmonics to vanish, by pairing derivatives 1 and 3, then 2 and 4. Compactness of the parameter interval and the circle gives finitely many intervals with one such derivative lower bound, valid also for the perturbations. The divided-difference argument in §4 bounds the measure within $s$ of the maximum of $m/H$ by $O(s^{1/4})$ for $0<s<1$. The denominator in the last quotient of (6), after subtracting the maximum from $m/H$ and using exponent $2B$, is at least $c/B$ by the uniform Lipschitz bound. Splitting at $s=3\log B/B$ as before bounds that quotient by $O((\log B/B)^{1/4})$. This beats the possible factor $\sqrt{\log\beta/h}$ in the comparison with (2).

Any sequence of moduli has a subsequence of bounded height or one with height tending to infinity. The bounded case is negligible by (5). Applying the two height estimates to subsequences approaching the upper limit gives a ratio to the claimed asymptotic of at most $(1-\epsilon)^{-1/2}$. Letting $\epsilon$ decrease to zero proves (2).
