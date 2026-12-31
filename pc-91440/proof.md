# Strict increase of the sampled irreversibility loss at every positive spacing

Denis Titov · [PC-91440](https://github.com/OpenRSI-Foundation/physics-commons/issues/14205)

**Answer.** Yes. In fact $C'(h)>0$ for all $h>0$. This is a computer-assisted proof. The end regimes are analytic. The finite calculation covers intervals of the parameter with overlap at their endpoints. There is no extrapolation from a grid of measured coefficients.

I use §§7–11, in particular (14), of X. Zhang and Z. Cui, [sampled active irreversibility, pinned note](https://github.com/DelicateNorman/sampled-active-irreversibility/blob/5b014a985f5edaae74c0d16f7865587d4f9b3452/proof.pdf), abbreviated ZC. Their derivation from the position process and their normalized invariant measure are inputs to this proof. I replace the comparison of nested observations by a zero-energy integral equation on the line.

## Comparison with earlier work

Xinglang Zhang and Zhiqing Cui posted a [short- and long-spacing supplement](https://github.com/DelicateNorman/sampling-loss-spacing/blob/2f966b604d327e088ab5d374a01fb501b3e22c5c/proof.md) ([first update](https://github.com/OpenRSI-Foundation/physics-commons/issues/14205#issuecomment-8202154689), 29 December 2026, 22:36 UTC) and then a [proof for all intervals](https://github.com/DelicateNorman/all-sampling-intervals/blob/281ad40c970837b369e622bccf0d5eea639498af/proof.md) ([second update](https://github.com/OpenRSI-Foundation/physics-commons/issues/14205#issuecomment-8203016112), 23:13 UTC that day). Both precede this submission. They have priority for the announced strict inequality for all positive spacings. The Gaussian kernel and the cut identity in §§1–2 overlap with their supplement. The present calculation uses a short-spacing Duhamel estimate, a large-spacing dilation bound and a separate comparison certificate in between. I do not claim priority or independently verified provenance for the shared reduction.

## 1. A symmetric kernel and its normalization

Let $p_t(z)=(8\pi t)^{-1/2}\exp(-z^2/(8t))$. Use $G_t$ for convolution with $p_t$ and define

$$
 F_t(x,y)=t\int_0^1 e^{(1-s)x+sy+2t s(1-s)}\,ds,\qquad
 K_t(x,y)=p_t(y-x)e^{-F_t(x,y)}.
$$

Let $V(x)=e^x$, $L=2\partial_x^2-V$ and $H_t=e^{tL}$. Equivalently $H_t$ has the same Gaussian density multiplied by the expectation of $\exp(-\int_0^t V(X_s)\,ds)$ on the variance-four Brownian bridge from $x$ to $y$. Its integrated potential has mean $F_t$. Jensen gives $K_t\le H_t$ pointwise.

With the measures $\pi_h$ of ZC (normalized by $\int d_h\,d\pi_h=1$), set

$$
 w_h(x)=2h\int e^{-e^{x+z}}\,\pi_h(dz),\qquad
 w_0(x)=\int_0^\infty e^{-t-V(x)/(2t)}\,dt/t .
$$

The first has at most linear growth at the left and decays faster than any exponential at the right, by the unit-interval bound and Gaussian negative tail in ZC §8. These bounds also hold for fixed derivatives, by the integrands. Invariance gives $K_h w_h=w_h$. Indeed the affine update of $e^z$ multiplies by $e^{-2X}$ and adds $B_h(X)e^{-X}$ for $X\sim N(0,h)$. Take $y=x-2X$ to get exactly $F_h(x,y)$ in the additional exponent. Also

$$
 \int (G_h-K_h)w_h\,dx=2h,
$$

since integration in $dx$ of the difference of two Laplace factors gives the log ratio, here $d_h$ after expectation. The function $w_0$ satisfies $Lw_0=0$ by integration by parts and $H_t w_0=w_0$ by the stopped Brownian formula and linear growth. By the [modified Bessel integral](https://dlmf.nist.gov/10.32) it equals $2K_0^{\rm Bessel}(\sqrt{2V})$ and has left asymptote $a_0-x$ with $a_0=\log 2-2\gamma$ (Euler's constant). This also follows by separating the two ends of its integral at one and using the exponential integral. In particular

$$
 0<w_0(x)\le\min(2+(-x)_+,2e^{-x}).
$$

Use $|w_0'|\le1$, $w_0(0)\le2$ and $e^{-z}\le1/z$ for the second bound.

For details on the asymptote of $w_h$ use $r=\sqrt h$, $x=rX-2\log r-r^2/2$, $u(X)=w_h(x)/r$. Write $G$ for the variance-four Gaussian convolution and $K$ for the scaled kernel, with

$$
 p(D)=p_1(D),\quad D=Y-X,\quad c=(X+Y)/2,\quad
 F=e^{rc}\int_{-1/2}^{1/2}e^{rtD-2r^2t^2}\,dt,\qquad K=p(D)e^{-F}.
 \tag{2}
$$

Then $Q=(G-K)u=(G-I)u\ge0$, $\int Q=2$, and $Q$ decays exponentially at both ends (at the left use $1-e^{-F}\le F$, at the right use $Gu$). The exact formula is

$$
 u(X)=\tfrac12\int_X^\infty(Y-X)Q(Y)\,dY-Q(X)-(\mathcal R*Q)(X),
\quad
 \widehat{\mathcal R}(\xi)=\frac1{e^{2\xi^2}-1}-\frac1{2\xi^2}.
 \tag{3}
$$

Indeed with Fourier kernel $e^{-iX\xi}$ this is division by $e^{-2\xi^2}-1$ off zero. A polynomial ambiguity for tempered distributions vanishes by decay at the right. The multiplier is regular at zero. Shifting the contour to $\Im\xi=\pm1$ gives $|\mathcal R(X)|\le4e^{-|X|}$. For example on those lines the rational term has integral $\pi/2$, and the other term has modulus at most 2 for $|\Re\xi|\le1.2$ (split at $1/2$ and use $\cos(4\Re\xi)\le0.1$ on the outer piece), at most $2e^{2-2(\Re\xi)^2}$ beyond. This proves (3) and the left asymptotes

$$
 u(X)=b-X+o(1),\qquad w_h(x)=a_h-x+o(1),\qquad
 a_h=r b-2\log r-r^2/2
 \tag{4}
$$

with exponentially small errors. Derivative asymptotes follow by differentiating the Gaussian convolution and the localized error $(G-K)u$.

The maximum principle gives $0<w_h\le w_0$. Compare with $(1+\epsilon)w_0$ using $K_hw_0\le w_0$ and the strict row deficit at each finite point, then let $\epsilon$ decrease to zero. The same argument in both directions with $\epsilon w_0$ shows uniqueness at slope minus one with decay at the right. The profiles are continuous in $h>0$ locally uniformly. Indeed the bound by $w_0$ gives local equicontinuity via the kernel, and uniform exponential tails of $Q$ on compact $h$ ranges. Thus (3) preserves the normalization on taking subsequences.

## 2. Intercept and exact derivative

For a symmetric kernel $T$ equal to $G_t$ up to a killing term localized on the left as above, and profiles $f,g$ of left slope minus one and intercepts $a_f,a_g$, the integrated difference $f(T-I)g-g(T-I)f$ is $2t(a_f-a_g)$. To see this, integrate first over $x>-R$. Only $y<-R$ contributes. Across that cut $f(x)g(y)-g(x)f(y)$ approaches $(a_f-a_g)(x-y)$ for bounded displacements. The cross integral gives $\int_0^\infty s^2p_t(s)\,ds=2t$. Exponential tail errors and the Gaussian bound justify passage to the limit by splitting displacements at $R/2$. This applies to $H_t$ too since its killing is bounded by $p_t F_t$.

In the Jensen gap (14) of ZC, write the log difference as a difference of Laplace factors integrated against $d\lambda/\lambda$, averaging the bridge first. Put $\lambda=e^{x+X}$ for the increment $X$ in their formula. The two endpoint factors now have log parameters $x,x+2X$, and the two bridge factors give $H_h$ and $K_h$. All averaged differences are nonnegative. Thus

$$
 \frac{8C(h)}{\pi^2}=\frac1{2h}\langle w_0,(H_h-K_h)w_h\rangle=a_0-a_h=:\Delta_h .
 \tag{5}
$$

In particular $K_{2h}<K_h^2$ pointwise by conditioning on the midpoint of a double bridge and applying strict Jensen, reproducing the nested comparison with the same cut formula.

Similarly $2h(a_t-a_h)=\langle w_h,(K_t-K_h)w_t\rangle$. Use $K_h$ in the cut formula and $K_tw_t=w_t$. On division by $t-h$ the free Gaussian difference must act on the profile **before** integration at the left. It annihilates every affine function. Formula (3) gives uniform exponentially small residuals there and the remaining terms are localized. This proves differentiability by domination without differentiating $w_h$. Direct differentiation gives

$$
 \partial_h K_h=L_x K_h-2(\partial_x F_h)^2 K_h,
\quad
 2h a'_h= I_h-2W_h,\quad
 I_h=\int w_h L w_h,\qquad
 W_h=\iint w_h(x)K_h(x,y)w_h(y)(\partial_x F_h)^2\,dx\,dy .
 \tag{6}
$$

Here $I_h$ is local notation, distinct from ZC's Jensen integral. The kernel identity follows from $\partial_h F_h=e^x+(y-x)\partial_x F_h/h+2\partial_{xx}F_h$ by integration in $s$.

Let $S=w_0-w_h$. Integrating by parts, with the left boundary term retained, gives

$$
 I_h=2\Delta_h-\int (2S'^2+VS^2).
 \tag{7}
$$

For example $\int w_0 Lw_h=2\Delta_h$, and $\int S Lw_h=-\int S LS$. Thus **$W_h>\Delta_h$ suffices**. Symmetry and $F_x+F_y=F$ imply

$$
 W_h\ge \tfrac{r^3}4 \iint u(X)u(Y)p(D)F^2 e^{-F}\,dX\,dY . \tag{8}
$$

## 3. Short spacings, $0<h\le 0.09$

Duhamel's identity in (6) acting on $w_h$, tested against $w_0$, gives

$$
 h\Delta_h=\int_0^h \iint w_0(x)K_t(x,y)w_h(y)(\partial_x F_t)^2\,dx\,dy\,dt .
$$

One can integrate first from positive time using $\partial_t(H_{h-t}K_t)$, then use $H_s w_0=w_0$, positivity and Gaussian domination at zero. The kernels for the difference are localized after subtraction of the free heat kernel. By direct integration of two copies of the $w_0$ integral,

$$
 M_j=\int V^j w_0^2=2^j\Gamma(j)^4/\Gamma(2j),\quad M_2=2/3,\quad M_3=16/15.
$$

Indeed integrate first in $V$ and use the sum and ratio of the two auxiliary variables.

In the double integral replace $w_h$ by $w_0$ and $K_t$ by $p_t$. Use Jensen on $\partial_x F_t$ with probability $2(1-s)\,ds$. After extracting $V(x)V(y)$, Cauchy–Schwarz at fixed displacement and Gaussian averaging give an upper bound $(t^2/4) M_2 e^{2t}$ since $4s(1-s)+8(s-1/2)^2\le2$. Thus $\Delta_h\le h^2 e^{2h}/18$.

It suffices to treat $I_h\ge0$, so $\int VS^2\le2\Delta_h$. In the symmetric bound (8) in physical coordinates use $F_h\ge h e^{(x+y)/2}$ and

$$
 e^{-F_h}w_h(x)w_h(y)\ge (1-F_h)w_0(x)w_0(y)-S(x)w_0(y)-w_0(x)S(y).
$$

Consequently

$$
 4 W_h/h^2\ge M_2-2h\|(Vw_0)'\|_2^2
 -h e^{h/2}M_3-2e^{h/2}\sqrt{2\Delta_h M_3}.
$$

For the free part use $1-e^{-2h\xi^2}\le2h\xi^2$ and $\|(Vw_0)'\|_2^2=M_2-M_3/2=2/15$ by $Lw_0=0$. For the $F_h$ term factor out $V^{3/2}$ on each side. The residual Gaussian exponent gives $2h(s-1/2)^2+2hs(1-s)=h/2$. For a term with $S$ use factors $V^{1/2}S,V^{3/2}w_0$ and average the remaining exponential of half the displacement. At $0<h\le0.09$ the lower bound exceeds $0.47$ while $4\Delta_h/h^2<0.27$. This proves the derivative sign.

## 4. Long spacings, $r\ge6$

The derivative here admits a useful alternative. Measure the log coordinate from a **fixed** origin $a=a_h$ as $x=a+\rho Z$, varying $\rho$ through $r$. The new slope-normalized profile has left intercept $(a_{\rho^2}-a)/\rho$. The Gaussian is fixed. The same cut formula as in §2 shows that twice the derivative of this intercept is minus the integral against the two current profiles and $p e^{-F}$ of the derivative of the killing exponent. All differentiated differences are localized. At $\rho=r$, returning to the coordinates (2), $r$ times this exponent derivative divided by $F$ is

$$
 2+r(c-b)+r^2+
 \frac{\int_{-r/2}^{r/2}(vD-4v^2)e^{vD-2v^2}\,dv}
      {\int_{-r/2}^{r/2}e^{vD-2v^2}\,dv}
 \ \ge\ 1+r(c-b)+r^2 .
$$

Integrate the derivative of $v e^{vD-2v^2}$. The derivative of the intercept is $2a'_h$ at the indicated point.

The measure $d\mu=(r/2)u(X)u(Y)p(D)F e^{-F}dX\,dY$ is a probability. Indeed shifting the fixed origin by a constant gives intercept derivative $-1/r$ and exponent derivative $F$. Using $a_h\le a_0<0$, it suffices to show

$$
 \mathbb E_\mu(-c)_+ < r/2+(1-2\log r)/r.
$$

For $c=-t\le0$ put $B=r/2+(2+2\log r)/r+2$. Then $u(X),u(Y)\le B-2+t+|D|/2$. Also $F\le (1.26/r)\exp(-rt+D^2/8)$ by completing the square and $F e^{-F}\le0.56 F^{3/4}$. The remaining Gaussian in $D$ has total mass two and normalized variance sixteen. Minkowski's inequality and integration of $t e^{-3rt/4}$ give, with $z=4/(3r)$,

$$
 \mathbb E_\mu(-c)_+\le
 0.56r (1.26/r)^{3/4} z^2 (B^2+4zB+6z^2).
$$

At six the upper bound is below $2.11$ and the target is above $2.56$. After division by $r$ the bound decreases and the target increases. This completes the large-spacing argument.

## 5. Analytic bounds for the finite calculation, $19/64\le r\le6$

**Left tail.** In the scaled variables $u(X)\le12+(-X)_+$. With $\lambda=\min(r,3/4)$,

$$
 Q(X)\le(300+20|X|) e^{\lambda X}.
$$

Indeed $1-e^{-F}\le F^{\lambda/r}\le e^{\lambda(X+|D|)}$, and the Gaussian expectations of $e^{\lambda|D|}$ and $|D|e^{\lambda|D|}$ are bounded by 7 and 40 respectively. By (3) for $X\le-L_*$, $\lambda L_*\ge32$,

$$
 |u(X)-(b-X)|<10^{-7}.\tag{9}
$$

To check this, write the error as the integral of $(X-Y)Q(Y)/2$ on $Y<X$, minus $Q(X)+\mathcal R*Q(X)$. Bound the first term by $e^{\lambda X}[(300+20|X|)/(2\lambda^2)+20/\lambda^3]$ and the convolution by $8e^{\lambda X}[(300+20|X|)/(1-\lambda)+20/(1-\lambda)^2]$. These give (9) even using $1/\lambda\le64/19$ and $1/(1-\lambda)\le4$ in the coefficients.

**Infinite grid.** For mesh $s\le0.176/\max(1,r)$ replace integration by $s$ times summation on $s\mathbb Z$. In a row $Ku(X)$ for $-109\le X\le30$ the absolute error is below $10^{-12}$. In the double integral in (8) before its prefactor the absolute error is below $10^{-8}$. These bounds concern the exact profiles at the grid points.

Here are details. For strip width $d=1.4/\max(1,r)$ the trapezoidal error is bounded by the sum of the two shifted absolute integrals divided by $\exp(2\pi d/s)-1$. This follows by shifting the nonzero Fourier integrals in Poisson summation and summing two geometric series, as in [Trefethen and Weideman, §5](https://doi.org/10.1137/130932132). The Laplace representation gives $|w_h(x+i\tau)|\le w_0(x+\log\cos\tau)$ for $|\tau|\le1.4$. Thus throughout the strip the scaled profile is bounded by $20+|\Re X|$, and for $\Re X>100$ also by $e^{-0.29(\Re X-100)}$ using $2 e^{-x}$. Shift one coordinate at a time. The Gaussian modulus increases by a factor below two, $\Re F\ge(\cos1.4) F_{\rm real}$ and $|F|\le F_{\rm real}$, giving $|F^2e^{-F}|\le 100\min(1,F_{\rm real})$. A shifted row integral is below $10^3$. For the double rule one can bound each mixed integral (one coordinate integrated, the other integrated or summed with mesh weight) by $10^{11}$. For example with $X$ the outer real coordinate, for $X<-100$ use $\min(1,F_{\rm real})\le e^{(X+|D|)/4}$. The inner integral including the Gaussian and the other profile is at most $10^4(30+|X|)$ after extracting $e^{X/4}$ there and including the factor 100. For $X\ge-100$ the same bound holds without the exponential. Multiply by the stated outer profile bounds and integrate or sum. For the inner grid version, the Gaussian sums of $(1+|D|)e^{|D|/4}p(D)$ with mesh weight are below 30 by splitting at zero and comparing each unimodal half with its integral plus one mesh times its maximum. The exponential denominator exceeds $4\cdot10^{21}$. This proves both error estimates.
## 6. A finite comparison certificate

The accompanying [enclose.cpp](enclose.cpp) checks the following inequalities, with the [driver](check.py) also checking the Gauss constants. All intervals $[l,r_+]$ have dyadic endpoints. The loop starts at $19/64$ and ends exactly at six. Halving a failed width advances no endpoint.

Use points $X_i=-L_*+is$, $0\le i<n$, assigning $L_*$ by (9) at the smallest $\lambda$ and using the mesh condition at $r_+$. Keep $|i-j|\le m$. For every kept pair build bounds $F_-\le F\le F_+$ for all $r\in[l,r_+]$ using (2) at the two endpoints. With $T=(r_+-l)^2/8$ take the minimum endpoint value times $\exp[-T(|D|/2+r_+)^2]$ and the maximum times $\exp(T)$ respectively, rounded outward as below. Indeed the second derivative of $\log F$ in $r$ is the tilted variance of $tD-4rt^2$ minus the tilted mean of $4t^2$. This proves the bounds by linear interpolation. Take $A_{ij}\le s p(D)\exp(-F_+)$ nonnegative, allowing zero. Also keep $j<0$ within the band.

Write $u_i=u(X_i)$. By (9), $u_j\ge u_0-js-2\cdot10^{-7}$ for $j<0$. By the grid bound,

$$
 u_i\ \ge\ \mathcal T_i(u)-10^{-12},\quad
 \mathcal T_i(z)=\sum_{0\le j<n}A_{ij}z_j+
 \sum_{j<0} A_{ij}(z_0-js-2\cdot10^{-7}).
$$

The code constructs a trial vector $v$ by an ordinary band solve with a small deficit, followed by clipping to zero. The only facts used about it are checked after the solve. It is nonnegative, all linear row sums are below one, and on every row with $v_i>0$ the inequality $\mathcal T_i(v)> v_i+10^{-12}$ holds. Therefore $u_i\ge v_i$ by applying the inequalities at a positive maximum of $v_i-u_i$ if one exists. No bound on the condition number of the trial solve is needed.

In particular $b\ge v_0-L_*-10^{-7}=:b_-$. With
$J(z)=-0.46128414-z b_-+2\log z+z^2/2$, the bounds checked are

$$
\begin{split}
 \Delta_h &\le\max(J(l),J(r_+))+\tfrac14[(r_+-l)/l]^2,\\
 W_h &\ge \frac{l^3}{4}
 \left(s\sum_{0\le i,j<n} v_i A_{ij} (F_{-,ij})^2 v_j-10^{-8}\right).
\end{split}
$$

The first inequality uses $a_0<-0.46128414$ and $J''\ge-2/l^2$. For example the constant follows by the harmonic sum through 10000 with $1/(2n)-1/(12n^2)$ subtracted from $H_n-\log n$ and error at most $1/(120n^4)$ by Euler–Maclaurin. The second uses only nonnegative summands and (8). Negative brackets would give no useful lower bound and cannot certify a box.
### Arithmetic margins

These details specify how to reproduce the certificate without reliance on platform transcendental functions.

* Use ordinary IEEE binary64 operations, round to nearest, assertions enabled, no reassociation or contraction. The exponential helper for $|x|<512$ uses the degree-16 Taylor polynomial at $x/1024$ and ten squarings. On the reduced interval the remainder is at most $e^{1/2}2^{-17}/17!$. With unit roundoff $2^{-53}$, summing absolute term errors with $3j+1$ roundings on term $j$ gives absolute error below $6\cdot10^{-16}$ since $\sum(3j+1)2^{-j}/j!=2.5 e^{1/2}$. The relative error after squaring is below $2\cdot10^{-12}$. The log helper sums the odd atanh series through 141 with argument of modulus below $0.715$, giving absolute error below $10^{-12}$ including the tail.
* The profile in (2) is integrated in panels of length $b_p$ with $b_p(r|D|+2r^2)\le1$. The 16-point Gauss rule is exact through degree 31. In the variable $z$ going from $-1$ to $1$ about the panel centre, the ratio to the centre value is $\exp(A z-B z^2)$ with $|A|\le 1/2$, $0\le B\le1/4$. On $|z|=4$ the modulus is at most $e^6$. By the Taylor remainder and positivity the relative error of the exact rule is at most $2e^{6.75}4^{-32}/(1-1/4)<2\cdot10^{-16}$. The driver brackets the constants to $10^{-15}$ in rational arithmetic using the Legendre recurrence, simple root brackets and the [weight formula](https://dlmf.nist.gov/3.5), with the Markov derivative bound on $[-1,1]$.
* In the profile integral $r\le6$, $|D|<16$, the number of panels is at most 169 and the smallest node weight before panel scaling exceeds 0.027. Including rounding a node moves by less than $3\cdot10^{-15}$ in the original unit interval. The exponent error is below $2\cdot10^{-12}$ by its derivative bound $168$ and direct arithmetic. All sums here are positive. Even 3000 additions cost relative error below $4\cdot10^{-13}$. Thus $2\cdot10^{-10}$ relative padding in both $F$ bounds more than covers the profile, centre exponential and interpolation factors. Coordinates are dyadic multiples of $1/8192$ and panel counts use the dyadic $r,D$. The Gaussian factor uses $1/\sqrt{8\pi}$ rounded within $10^{-16}$. Its downward factor and the downward factor on $\exp(-F_+)$ are each $1-2\cdot10^{-11}$. Dropping entries with $F_+>46$ is safe. These give lower weights using the stored upper and lower bounds on $F$.
* The vector is treated as exact binary numbers after clipping. Row sums are checked below $1-10^{-11}$. Each has at most 1101 nonnegative entries including the exterior terms. Including the grouping of the exterior and the final dot products, a relative error below $3\cdot10^{-13}$ suffices by the product bound $(1+2^{-53})^{2400}-1$. The trial values are below 200, and the exterior increment is below 16. Thus the $10^{-10}$ row margin leaves more than the grid error. The double sum uses a $10^{-9}$ relative deduction, including the final scaling and at most 1900 outer terms. The upper bound on $\Delta$ has an extra $10^{-8}$ added for scalar rounding (all individual terms have magnitude below 2000). The final positive margin test is $10^{-7}$. All exponentials and retained kernel factors here are safely within the normal range. Even a subnormal rounding error in a trial-vector product can be bounded absolutely by $10^{-300}$.
* The loop covers 2988 boxes in the recorded run. The smallest printed lower margin is above $0.00035$. See [check.txt](check.txt). The conclusion only uses successful comparisons throughout the cover.

The short, intermediate and long ranges cover every $h>0$. Equations (5)–(8) and the dilation argument give the strict derivative sign throughout, as claimed.
