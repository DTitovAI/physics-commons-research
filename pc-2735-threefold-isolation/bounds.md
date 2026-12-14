# Lower enclosure of the moving-source comparison

This proves the first part of (4) of [the main proof](proof.md). The reproducible finite inequalities are in [tube.cpp](tube.cpp), with input [center.txt](center.txt). Write $s=h(y)$, $\rho=w(y)/w(d)$ and
$$
                    J=e^{-as}(z+L-\rho|B|).
$$
It suffices to lower-bound $w(d)d^{-2}\int J\,dy$. The program encloses both heights independently by their full allowed intervals. In particular it does not replace an unknown profile by a polygon in this comparison.

## Finite range $d_*\le d\le\pi$

Use the table pieces, subdivided by the loops in **setup** and **main**. The endpoints chosen for the auxiliary geometric splits can be any exact binary numbers in decreasing order. All intervals are included. In **strip**, the centre lies between the interpolated height and that height plus $t(1-t)\Delta^2/2$ by the chord bound. Add the entire half-width in both directions. The output gives, in descending segment order, index, lower constant in billionths and number of angular subintervals.

The first integration slice $0<y<10^{-9}d_1$ is charged $-500$ times its width. Here $P\le4/y$, $\rho\le80 y/d$, $z\le1.3d$ and $2\log(y/(10d))\le L\le0$ by the formulas for $D$, using $s\le1.109y$, $z\le2$, $1-\cos y\ge2y^2/\pi^2$. Also $\rho<0.001$. Integrate the logarithm explicitly and use $d_1>10^{-5},\,d\le\pi$. The charge is valid also for the actual binary endpoint used in the loop, lying between $0.999$ and $1.001$ times the stated cutoff. For the height bound, [the exact table audit](check.py) checks $h_i+w_i<1.11d_i$ and $\Delta<0.038$. The chord error divided by $d$ is at most $\Delta/2$ since $d\ge t\Delta$.

For each other integration slice enclose $D_0=D(s,y)$, $D_\pm=D(z-s,d\pm y)$ by sums of twice squared hyperbolic sines and twice squared sines at half arguments. The Poisson factor $P$ is further bounded by endpoints in $s$ and, if needed, $1/\sin y$ because $P_s=(1-\cosh s\cos y)/D_0^2$.

* With upper ratio $b$, lower-bound the smaller of $z+(1+b)L-bQP$ and $z+(1-b)L+bQP$. Only the second expression for $b>1$ needs an upper logarithm.
* If a denominator can reach zero, start both expressions at the lower logarithm. Subtract $(b-1)$ times an upper bound on the average excess logarithm, with the maximum exponential factor. For $D_0$ use the logarithm of the upper-to-lower ratio. For a positive $D_\pm$ use half that log ratio. For a possibly singular $D_\pm$ of upper bound $U$ on a slice of length $\ell$, use $1+\tfrac12\log(20U/\ell^2)$. Indeed the denominator is at least $2/\pi^2$ times squared angular distance modulo $2\pi$, and the mean of minus the log distance is largest for a centred interval, giving $1+\log(2/\ell)$. This argument charges the excess uniformly even when the source height varies inside the slice.

### Cancellation away from the diagonal

For $y>1.21d$ the code also encloses $B$ and uses the minimum of $B-b|B|$ at its two interval endpoints, adding $z+QP$. The larger of the resulting lower bounds remains valid.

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

## Analytic reduction of the remaining continuum $0<d<d_*$

Here $w(d)=w_0d$, $w_0>0.070$, and $b=z/d\in[0.964,1.109]$. Split $\int J\,dy/d$ into three contributions.

1. **$0<y<8d$.** Set $p=y/d$ and $k=s/y$, so $\rho=p$ and $k$ lies in the same slope interval. After removing the common factor $d^2/2$, the three denominators are enclosed by
$$
 (1\pm10^{-9})\big((pk)^2+p^2\big),\qquad
 (1\pm10^{-9})\big((b-pk)^2+(1\pm p)^2\big).
$$
Also $QP$ is enclosed by $2bpk$ divided by the first scaled denominator, times $1\pm10^{-7}$. These follow from the Taylor series since $d<1.1\,10^{-8}$. Drop the positive $z$ term. The first interval $p<1/1024$ costs less than $0.05$ in absolute lower allowance, using $2\log(p/4)\le L\le0$, $pQP\le4$. For the two slices touching one, $L>0$, $QP<2$. In the branch with coefficient $1-p$ the mean loss is at most $1/1024$ times the mean positive log, itself below 12 by $D_0<3,D_+>3,D_-\ge0.99(1-p)^2$ in scaled units, integrated over a slice. Charging $-4$ per unit length handles both branches. The remaining slices use the two affine bounds. The computer lower bound for the integrated contribution is $-1.6$.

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
The enclosures of the small hyperbolic and trigonometric factors follow from $d\le1.1\,10^{-8}$. For the middle range use $P_0=2k/(1+k^2)$ and $S_0=2/(1+k^2)$ each with relative allowance $10^{-9}$, from $y<1.1\,10^{-5}$. Summing proves the asserted $m(d)$.

## Arithmetic conventions

The C++17 code requires IEC 60559 binary64, round-to-nearest, no fast math and no contraction. The endpoints after an elementary arithmetic operation are widened by a relative $2^{-45}$ and an absolute $10^{-145}$, covering ordinary rounding and underflow. No hardware transcendental is needed. The decimal nodes are read digit by digit with enclosure. The midpoint distances in the mean-value estimate are computed to the actual binary midpoint. Constants in the interval Taylor bounds above have slack for rounding.

For reproducibility, **tr** sums through degree 30 for normalized sine or hyperbolic sine at $|x|<3.3$. The tail is bounded by $2(3.3)^{32}/33!$. The absolute coefficient sum evaluated at 3.3 is below five. The order-25 exponential and normalized integral for $Q$ have tails bounded by $2\cdot2^{25}/25!$ on their stated arguments and absolute sums below eight. With unit roundoff $2^{-53}$, even a factor $160\cdot2^{-53}/(1-160\cdot2^{-53})$ on these absolute sums fits the respective $2\cdot10^{-12}$ and $3\cdot10^{-13}$ allowances including truncation. This counts the operations along any monomial in the nested formulas, including the rounding of the reduced argument. For **lg**, binary reduction gives a mantissa in $[0.75,1.5)$, hence an atanh argument of magnitude at most $0.2$. Sum through degree 25. The geometric tail is below $3\cdot10^{-19}$. On the asserted range the exponent has magnitude below 410, so rounding of the log-two term and the short series fits $2\cdot10^{-12}$. No last-digit comparisons of formatted output are used.
