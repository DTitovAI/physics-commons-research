# The gap extremum has no flat intervals

Notation is from [the main proof](proof.md). Measures are real. Weak limits of profiles are taken weak-star on bounded intervals against $L^1$ functions. All profiles used below have modulus at most one.

## 1. Finiteness, atoms and localization

The far integral in (1) is bounded by two. For large $r$ use $\rho=r/2$ and the filtered representation of the score. Subtract the harmonic singularity only to radius $1/\rho$ instead of one, bringing out $-2\log\rho$. The remaining near integral is nonpositive and the absolute tail at that scale is bounded by a constant by rescaling. Thus $H(r)\le C-2\log r$ for $r\ge2$.

For a finite lower bound take spacing $p=1/(4r)$ and even nonnegative summable $a_j$ of sum one, rapidly decreasing, whose Fourier series is supported in $[-1/8,1/8]$ modulo one. For example normalize the squared moduli of Fourier coefficients of a real even smooth bump supported in $(-1/16,1/16)$, by the autocorrelation identity. The measure with weights $(-1)^j a_j$ at $pj$ has the required gap. At $x=pj$ prescribe
$$
 y(x-u)=(-1)^j\operatorname{sgn}(u)(1-|u|/r_j),\qquad
 0<|u|\le r_j,\qquad r_j=c(1+|j|)^{-2}.
$$
Use zero elsewhere and sufficiently small $c$ so these intervals are disjoint and $r_j<1$. The cost is $O(\sum r_j)$ since $I(1-v)\le\log(1/v)$ for $0<v\le1$. This bound follows by using the uniform law on $[1-2v,1]$ and Jensen's inequality for the exponential moment. Choose $c$ to make the cost below one. The loss at a center is $O(1+|\log r_j|)$, integrable against the weights. This uses the alternating-array idea of ZC Section 6 at arbitrary scale.

If $G_y(x,\sigma)>-\infty$, the one-sided averages of $y$ on the left and right of $x$ tend to $\sigma$ and $-\sigma$. In fact the mean defect on either interval of length $s$ is bounded by the corresponding defect integral weighted by inverse distance up to $s$. These points are countable. Group points with a given sign and with both mean defects below $1/2$ at every length below $1/j$. Two such points at positive distance less than $1/j$ assign opposite values with mean defect below $1/2$ to the same interval, which is impossible. Thus every witness of finite score is atomic and has only one sign per site. The same reasoning excludes both signs at a point of any limiting positive measure on location and sign having finite average score.

Two useful facts about limits follow.

* Entropy cost at most one is preserved by local weak-star limits. Indeed $\int I(y)$ equals the supremum of $\int(vy-\Lambda(v))$ over continuous compactly supported real $v$. On a finite interval take finite maxima over rational parameters including zero, approximate the maximizing bounded simple choice in $L^1$ by continuous tests, then increase the interval and the number of parameters. Use $|\Lambda'|\le1$.
* The average score is upper semicontinuous for tight weak convergence of probability measures on location and sign and simultaneous local weak-star convergence of profiles with cost at most one. Discard the nonpositive near defects at distances below $\zeta$, and truncate the far part at $R>1$ with uniform error $O(R^{-1/2})$. The surviving kernels have translates continuous in $L^1$, giving uniform convergence on compact sets of centers by a finite net. Use tightness for bounded truncated scores, then take $R\to\infty$ and $\zeta\downarrow0$. The argument works with $k_\rho$ as well.

Localization will use a nonnegative Schwartz function $\psi$ of integral one having Fourier support in an arbitrarily small interval $[-s,s]$. Square a real bandlimited Schwartz function and normalize. For a gap-$r$ witness multiply the measure by $\psi(x-u)$, divide by its new variation $m(u)$ when positive, then translate the measure and the profile by the same displacement to center the window at zero. This retains a gap of at least $r-s$, by Fourier convolution. Averaging with density $m(u)$ preserves the original score by Fubini, and the expected first absolute moment of the new measure is $\int |z|\psi(z)\,dz$. In particular a strict score inequality can be retained with an arbitrarily small loss of gap and a finite first moment.

## 2. A common maximizing profile forces proportionality

For a finite-score pair write the score as $J_\mu(y)$. Almost everywhere
$$
 \int |x-z|^{-1}\,d|\mu|(x)<\infty,\qquad
 C_\mu(z)=\int (x-z)^{-1}\,d\mu(x)
$$
is therefore well defined there. Indeed the finite integrated near loss dominates the integral of $(1-|y(z)|)$ times the near absolute potential. The factor is strictly positive almost everywhere and the far part is bounded. Variations on bounded sets where the absolute potential is bounded change $J_\mu$ by exactly $\int C_\mu\,\Delta y$.

First, if the cost is exactly one, one can decrease it strictly with arbitrarily small score loss. Take a bounded set of positive measure with bounded absolute potential and $0<c\le |y|\le 1-c$ for some $c>0$, and shrink $y$ there by a small factor. Such a set exists by positive cost, and $I$ is strictly increasing in $|y|$ on $(0,1)$.

Next suppose $y$ maximizes $J_\mu$ at budget one. The optimal value for this fixed measure as a function of the allowed budget is concave and nondecreasing, by linearity on finite-score profiles and convexity of $I$. It is finite in a neighborhood of one by the preceding cost reduction (or slack) and the far integral bound at bounded budgets. A supporting line at one has finite slope $p\ge0$. If the maximizer has slack choose slope zero, since then the value is constant to the left locally. It follows that $y$ maximizes $J_\mu(y)-p\int I(y)$ among profiles of finite cost. Take variations of either sign on bounded sets with bounded absolute potential and $|y|\le1-c$. On $(-1,1)$ the rate is smooth since $\Lambda''>0$ and $\Lambda'$ ranges from $-1$ to $1$. By exhaustion,
$$
 C_\mu(z)=p I'(y(z))\quad\text{almost everywhere}. \tag{5}
$$

Here is the injectivity detail for these boundary values. If a real finite signed measure $\nu$ has finite absolute potential almost everywhere and $C_\nu=0$ there, its analytic Cauchy transform in the upper half-plane has nontangential limit zero almost everywhere by dominated convergence. The transforms of the positive and negative parts have nonnegative imaginary part. Their Cayley transforms $(F-i)/(F+i)$ are bounded analytic functions with equal boundary values almost everywhere. Their difference is zero, as is seen by mapping to the disk and using bounded convergence on circles for each Taylor coefficient. Thus the original analytic transform is zero, and its imaginary part, the Poisson integral times $\pi$, determines $\nu=0$ by the approximate identity property. This applies also to differences of our measures with real coefficients. In particular $p>0$ in (5) for unit variation. Two such measures maximized by the same profile must be positive scalar multiples of one another.

## 3. Strict decrease

Suppose $0<r_1<r_2$ have equal values $H_0$. At an intermediate $r_0$ the value is the same by inclusion. Take a maximizing sequence at $r_2$ and localize as in Section 1 with $s<r_2-r_0$. The localized scores are bounded above by $H_0$, so their expected nonnegative deficits tend to zero. Simultaneously their expected first moments are bounded. Choose translations with deficits tending to zero and first moments bounded, by Markov's inequality. After translation take a subsequence with tight weak limit on location and sign and local weak-star limit of the profiles. The signed gap passes by weak convergence. Upper semicontinuity gives a finite score at least $H_0$, so opposite signs cannot cancel and variation remains one. We have a maximizing pair at $r_0$ and also at $r_1$.

Its measure has at least two distinct atoms, since it has mass zero. Choose a real sinusoid $h$ of frequency strictly between zero and $r_0-r_1$ with different values on two such atoms. Multiply by $1+h/2$ and $1-h/2$ and normalize each measure separately. Both witnesses have gap at least $r_1$. Their scores against the very same profile average to $H_0$ with weights equal to half the respective pre-normalization variations. Neither can exceed $H_0$, so each is maximized by that profile. They are not proportional, contrary to Section 2. This proves strict decrease. No existence assertion at an arbitrary single prescribed gap is needed.


## 4. Explicit checks on the law

As simple bounds on the variational endpoint,
$$
 b_*\le 2\gamma_E+2+2\tau\log 2 <3.51,\qquad D(-14)\ge1/16 .
$$
The upper estimate follows by the far bound of Section 1. For the second take atoms at $4j$ of sign $(-1)^j$ and absolute weights
$a_j=\tfrac14\operatorname{sinc}^2(\pi j/4)$ with the unnormalized sine convention. These are the Fourier coefficients of the period-one triangular function $(1-4|s|)_+$ on $[-1/2,1/2]$, so they sum to one and modulation gives a gap of $1/16$. Take $r_j=(1+|j|)^{-2}/5$ in the profile of Section 1. Its cost is at most $(2/5)(\pi^2/3-1)<1$. At each atom the near integral down to $r_j$ from zero is $-2$, and the rest to radius one is $2\log r_j$ since no other patch intersects that interval. The far integral is at least $-2$. Also
$$
 \sum_j a_j\log(1+|j|)\le(8/\pi^2)\sum_{j\ge1} j^{-2}\log(1+j)
 \le (8/\pi^2)\,3\log2,
$$
by the first term and the integral from one to infinity of the decreasing summand. Therefore $H(1/16)\ge2\gamma_E-4-2\log5-(96/\pi^2)\log2>-14$, as required. These coarse bounds illustrate both regimes. Equation (4) of [the proof](proof.md) gives the endpoint itself.
