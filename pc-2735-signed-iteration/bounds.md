# Enclosing signed rows and their products

This appendix specifies the computer part of [the proof](proof.md) at $a_0=2/3$. Inputs are [center.txt](center.txt) and [signed.cpp](signed.cpp). The log and polygon budgets are [matrix.txt](matrix.txt) and [gaps.txt](gaps.txt). Abbreviate $s=h(y)$, $D_0=D(s,y)$, $D_\pm=D(z-s,d\pm y)$ and
$$
 B=L-QP,\quad C=B+z-Q,\qquad
 U=E_s(z+L),\quad G=E_s w(y) C .
$$
$B$ is only an intermediate expression. All finite source rows in **compare** include the offset $z-Q(z)$, enclosed at the endpoints by monotonicity. In the infinite tail we bound its whole effect separately.

## 1. From rectangles to pointwise and integrated bounds

The grid consists of subintervals of the table edges. In **grid** the successive geometric endpoints for the first edge are exact binary fractions used as subdivisions of the unit parameter. Other edges are divided by integers. The selected counts affect sharpness, not validity. **strip** uses the chord bound of [polygon.md](polygon.md) and the entire tolerance at each angle. The observation and source heights may vary independently in these rectangles. The bulk uses the same cells for observation and integration. The small-angle observations in **near_test** are subdivided separately.

For every observation $d\ge d_*$ take the first integration slice of length $\varepsilon=10^{-9}d_1$ (the exact stored binary constant times $d_1$). There $y/d<0.000002$, $2\log(y/(10d))\le L\le0$. Indeed $D_0\ge2y^2/\pi^2$, $D_0\le4y^2$, and both displaced denominators lie between $0.19 d^2$ and $4d^2$ by the angle and height bounds. In particular $w(y)/w(d)\le80y/d$, $Q\le1.13d$ and $P\le4/y$. Integrating the log gives a mean absolute bound $2(1+\log(10\pi/\varepsilon))<80$. Hence $\int |U|\le500\varepsilon$ and $\int |G|\le1500\varepsilon w(d)$. The rest of the integration starts at exactly this cutoff.

All other cells enclose $D$ by sums of twice squared hyperbolic sines and twice squared sines at half arguments. The Poisson factor can be bounded by taking endpoint values in $s$ and, for a possible interior maximum, $1/\sin y$, since $P_s=(1-\cosh s\cos y)/D_0^2$. Direct interval logarithms are used where both lower denominators are positive. For separated cells the additional cancellations below are used. The code records the enclosure of $U$ and $G$ multiplied by the **whole** source-cell length $\Delta y$.

### Moving poles

When a lower denominator reaches zero, first use the floor
$$
 L_*=\log\inf D_0-\tfrac12\log\sup D_--\tfrac12\log\sup D_+ .
$$
For the mean excess $L-L_*$ charge $\log(\sup D_0/\inf D_0)$ and, for each positive lower denominator, half its log ratio. For a possibly vanishing denominator of upper bound $M$ charge $1+\tfrac12\log(20M/(\Delta y)^2)$. Indeed $D_\pm\ge 2\widehat{d\pm y}^{\,2}/\pi^2$ using distance to the nearest period. The largest mean of minus the log distance on an interval of this length occurs on centring it at the pole. This gives the stated bound since $2\pi^2<20$.

For positive multipliers, first evaluate the expression with the floor and then add an interval from zero up to the maximum multiplier times the mean excess. The lower bound is pointwise, and the upper bound applies to the integral average. This distinction also applies at the reflected pole near $\pi$. No point sampling of a logarithmic singularity is used.

## 2. The signed finite-rank operator

For each fixed observation cell the sum of the intervals for $(\Delta y)U$ encloses $W_0$. For $d_*\le d<d_b$ the code sums upper bounds on $\int |G|$ directly. If a singular cell gives endpoints $[l,u]$ for the scaled quantity as above, its absolute integral is at most $|l|+u-l$, by subtracting the pointwise lower bound. The assertions in **near_test** certify $W_0/d<100$ and
$$
 (wW_0-\int |G|)/d^2>0.525\quad(i=0),\qquad
 (wW_0-\int |G|)/d^2>0.15\quad(1\le i<16)
$$
on the indicated parent edges.

For each bulk observation cell $I_i$ divide the bounds for $(\Delta y)G$ by the positive enclosure of $w(d)W_0$. Let $[l,u]$ be the result on a bulk source cell $I_j$. On a regular cell choose any stored midpoint $K_{ij}$ and charge the outward maximum distance to either endpoint. On a singular cell choose $K_{ij}=l$ and charge $u-l$. In the latter case the difference of the normalized density and $l/|I_j|$ is nonnegative, so its integral is bounded by that charge. These are bounds on the integrated **absolute difference** from the step density. They remain valid after multiplying by any measurable test function of modulus at most one, regardless of oscillations inside the cell. All source cells below $d_b$ are charged in full, using the absolute-integral rule just described. Thus the computed error $e_i$ bounds the row difference in operator norm. This proves the central-parameter version of the first estimate in (5).

The assertions give $e_i<0.4$, $W_0/d>0.5$, $wW_0/d^2>0.003$ on the bulk. The integer output on each parent edge $j\ge16$ gives a budget $p_j=k_j10^{-9}$ strictly below $0.008$ times the common lower bound for $wW_0/d^2$ on that edge. For the other edges $p_0=0.485$ and $p_1=\cdots=p_{15}=0.1$. The [polygon computation](polygon.md) independently checks the resulting budgets for the central residual.

## 3. Powers and rounding

Treat the stored binary entries of $K$ as exact real coefficients. **times** forms ordinary signed products. **powers** computes the row sums with interval addition and the row actions of the entrywise moduli on $b=e+0.024$ with interval multiplication and addition. The test at exponent ten uses all powers zero to nine on $b$ and power ten on the constant one. The remaining allowance is $10^{-6}$, included before testing against $0.98$.

Here is an explicit check of that allowance. With $n\le2500$ and unit roundoff $u=2^{-53}$, a rounded product of two stored matrices $A,K$ differs from their exact product in maximum absolute row sum by at most
$$
 \frac{2nu}{1-2nu}\|A\|_\infty\|K\|_\infty+10^{-290}<10^{-11}.
$$
Expand each dot product as a sum with at most $2n$ multiplicative rounding factors per term. Under gradual underflow add an absolute error at most $2^{-1074}$ per operation, propagated through additions, well within the stated absolute allowance. The code checks the computed powers' row norms below 3 and $\|K\|_\infty<1.8$. Thus the error through exponent ten is bounded by $10^{-11}(2^9-1)$ at every power, by induction using $\|K\|_\infty<2$. Taking entrywise moduli changes no row error estimate. Since $\|b\|_\infty<1$, the combined error of the ten nontrivial terms is smaller than $10^{-6}$. This establishes (6).

## 4. Cancellation away from the diagonal

For $y>1.21d$ with the whole rectangle separated, intersect direct bounds on $B$ with two alternative expressions. Recover $L$ by intersecting with $B+QP$. The full $C$ still includes $z-Q$.

The real expansion **Bfar** uses
$$
 u=\frac{(\cosh z-1)\cosh s+(1-\cos d)\cos y-\sinh z\sinh s}{D_0},
 \quad v=u^2-(\sin d\sin y/D_0)^2,\quad t=2u+v .
$$
Then $D_-D_+/D_0^2=1+t$ and
$$
 B=-(u+QP)-v/2+(t-\log(1+t))/2 .
$$
For $0\le z<0.15$, $\sinh z-Q=z^2(1/3+5z/54+z^2/81+z^3[0,0.02])$ by the exponential series at $a=2/3$. For $|t|<0.04$ the last term is in $t^2(1/4+[-0.19,0.19]|t|)$ by the log series. Otherwise use monotonicity on either side of zero for $|t|\le0.8$. An unused bound is replaced by a trivial wide interval. In this separated range the angular distances are bounded below by a fixed multiple of $d$, $y> d_*$ and the explicit $10^{110}$ fallback is harmless.

For **midB**, take $p=\coth((s-i y)/2)=P+i\sin y/D_0$, $k=(p^2-1)/2$, $b_0=\cosh z-\cos d$ and
$$
 U=\cosh z-1+b_0 k-\sinh z\,p .
$$
By the product of the two shifted hyperbolic sines,
$L=-\log|1+U|$. Thus the $d,z$ derivatives of $B$ are the negative real parts of
$$
 \frac{k\sin d}{1+U},\qquad
 \frac{\sinh z(k+1)+p(e^{-az}(1+U)-\cosh z)}{1+U}.
$$
The $s,y$ derivatives are the real and imaginary parts of
$$
                (b_0p-\sinh z+Q(1+U))\,k/(1+U).
$$
This follows by $p_s=-k$. Enclose the derivatives on the entire rectangle and apply the mean value bound to a centre evaluation. Intersection with the real enclosure retains the true value. The code checks nonempty intersections.

## 5. Analytic reduction of the remaining continuum $0<d<d_*$

For this calculation only put $\rho=w(y)/w(d)$ and $J=E_s(z+L-\rho|B|)$. The quantity $J$ here is an integrand, distinct from the interpolant in the main proof. The loss for switching to $C$ will be taken after the integration.

Here $w(d)=w_0d$, $w_0>0.070$, and $b=z/d\in[0.964,1.109]$. Split $\int J\,dy/d$ into three contributions.

1. **$0<y<8d$.** Set $p=y/d$ and $k=s/y$, so $\rho=p$ and $k$ lies in the same slope interval. After removing the common factor $d^2/2$, the three denominators are enclosed by
$$
 (1\pm10^{-9})\big((pk)^2+p^2\big),\qquad
 (1\pm10^{-9})\big((b-pk)^2+(1\pm p)^2\big).
$$
Also $QP$ is enclosed by $2bpk$ divided by the first scaled denominator, times $1\pm10^{-7}$. These follow from the Taylor series since $d<1.1\,10^{-8}$. Drop the positive $z$ term. The first interval $p<1/1024$ costs less than $0.05$ in absolute lower allowance, using $2\log(p/4)\le L\le0$, $pQP\le4$. For the two slices touching one, $L>0$, $QP<2$. In the branch with coefficient $1-p$ the mean loss is at most $1/1024$ times the mean positive log, itself below 12 by $D_0<3,D_+>3,D_-\ge0.99(1-p)^2$ in scaled units, integrated over a slice. Charging $-4$ per unit length handles both branches. On the other slices lower-bound $L-p|L-QP|$ by using the upper endpoint $p_+$ in the coefficient of the absolute value and taking the minimum of $(1+p_+)L-p_+ QP$ and $(1-p_+)L+p_+ QP$. Use the upper endpoint of $L$ in the second expression when $p_+>1$. The computer lower bound for the integrated contribution is $-1.6$.

2. **$8d\le y\le d_1$.** The code checks $J/(d/y)>0.82$ throughout. Thus this part adds at least $0.82\log(d_1/(8d))$.
3. **$d_1\le y\le\pi$.** The code bounds $J/(d/y)$ on each outer integration cell for every $d/y\in[0,1/1024]$. Integration against $dy/y$ gives more than 12.

For the last two checks **tailfar** uses the following nonsingular version of the complex formula. Let $t=d/y$, $P_0=yP$, $S_0=y\sin y/D_0$,
$h=(\cosh z-1)/d^2$, $c=(1-\cos d)/d^2$, $q=\sinh z/d$. Define
$$
 u=((h-c)y^2+(h+c)(P_0^2-S_0^2))/2,\quad
 v=tu-qP_0,\quad j=t(h+c)P_0 S_0-q S_0.
$$
Then $U=t(v+i j)$, $Z=v^2+j^2$, $T=2v+tZ$, and
$$
 B/t^2=-u+\frac{\sinh z-Q}{d^2}\, yP_0-Z/2+T^2 f(tT),
 \quad f(x)=\frac{x-\log(1+x)}{2x^2}.
$$
For $|x|<0.6$, checked throughout, the log series gives
$f(x)=1/4-x/6+x^2/8-x^3/10+x^4[-0.21,0.21]$. The actual integration expression is
$$
 J/t=E_s\left(by+(Q/d)P_0+t(B/t^2)-\frac{w(y)}{yw_0}|B/t^2|\right).
$$
The enclosures of the small hyperbolic and trigonometric factors follow from $d\le1.1\,10^{-8}$. For the middle range use $P_0=2k/(1+k^2)$ and $S_0=2/(1+k^2)$ each with relative allowance $10^{-9}$, from $y<1.1\,10^{-5}$. Summing gives
$$
 \frac{w(d)W_0-\int E_s w(y)|B|\,dy}{d^2}\ge
 0.070(10.4+0.82\log(d_1/(8d))).
$$
The passage to the true variation $C$ costs at most
$$
 \frac{z-Q(z)}{d^2}\int E_s w(y)\,dy
 \le (1.109)^2\pi(0.02)/3<0.027 .
$$
Since $d_1/d_*=1024$, this yields the required lower bound $0.97+0.057\log(d_*/d)$ for $m_0$.

## 6. Arithmetic conventions

The C++17 code requires IEC 60559 binary64, round-to-nearest, no fast math and no contraction. For the interval operations the endpoints after an elementary arithmetic operation are widened by a relative $2^{-45}$ and an absolute $10^{-145}$, covering ordinary rounding and underflow. No hardware transcendental is needed. The decimal nodes are read digit by digit with enclosure. The matrix multiplication in Section 3 has its own allowance. The midpoint distances in the mean-value estimate are computed to the actual binary midpoint. Constants in the interval Taylor bounds above have slack for rounding.

For reproducibility, **tr** sums through degree 30 for normalized sine or hyperbolic sine at $|x|<3.3$. The tail is bounded by $2(3.3)^{32}/33!$. The absolute coefficient sum evaluated at 3.3 is below five. The order-25 exponential and normalized integral for $Q$ have tails bounded by $2\cdot2^{25}/25!$ on their stated arguments and absolute sums below eight. With unit roundoff $2^{-53}$, even a factor $160\cdot2^{-53}/(1-160\cdot2^{-53})$ on these absolute sums fits the respective $2\cdot10^{-12}$ and $3\cdot10^{-13}$ allowances including truncation. This counts the operations along any monomial in the nested formulas, including the rounding of the reduced argument. For **lg**, binary reduction gives a mantissa in $[0.75,1.5)$, hence an atanh argument of magnitude at most $0.2$. Sum through degree 25. The geometric tail is below $3\cdot10^{-19}$. On the asserted range the exponent has magnitude below 410, so rounding of the log-two term and the short series fits $2\cdot10^{-12}$. No last-digit comparisons of formatted output are used.
