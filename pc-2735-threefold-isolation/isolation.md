# From a shrinking band to isolation in area

Use the notation of [the main proof](proof.md). All constants below may be uniform for $a$ in a small compact interval about $2/3$ contained in $(0,1)$. Write $h_*$ for the solution at $a=2/3$.

## A tip expansion with no assumption on slopes

For any nonnegative bounded source $k$ and $r=(d^2+z^2)^{1/2}$ sufficiently small,
$$
 F(d,z;k)=(d^2-z^2)\int_{4r}^{1}
                \frac{k(y)}{y^2+k(y)^2}\,dy+O(r^2).                       \tag{5}
$$
The remainder is independent of the height bound. To verify it put $q(s,y)=\log D(s,y)$, so $q_s=P$. Outside the square $0\le y,s\le4r$, in $y,s\le1$, Taylor expansion of the averaged displacement gives
$$
 L=zP-\tfrac12(d^2q_{yy}+z^2 q_{ss})+
                  O(r^3/(y^2+s^2)^{3/2}).
$$
The integrated remainder is $O(r^2)$. The mixed term cancels by reflection. The integral of the $P$ term left after subtracting $Q P$ is $O(r^2)$, as is that of $z-Q$, using exponential weight. The part outside the unit square has bounded derivatives with exponential integrability. In the small square scale both variables by $r$. The $2\log r$ terms cancel, the remaining logarithms are uniformly integrable even when the translated pole moves, and $rP$ is integrable with the same scaling. The contribution from $y<4r,s>4r$ to the second derivative terms is also $O(r^2)$ by integrating $s^{-2}$ there.

On the remaining rectangle, replacing $E_s$ by one in the quadratic term costs $O(r^2)$ because $s/(s^2+y^2)$ is integrable. The difference between $q$ and $\log((s^2+y^2)/2)$ is smooth locally, by factoring $2|\sinh((s+iy)/2)|^2$. The latter logarithm is harmonic off zero, and its $ss$ derivative integrates in $s$ from zero to $k(y)$ to give $2k(y)/(y^2+k(y)^2)$. Extending that primitive from height one when necessary costs a bounded amount before multiplication by $r^2$. This proves (5).

In the band the integral diverges at least logarithmically as $r\to0$. Setting $z=h_*(d)$ gives $h_*(d)/d\to1$. In physical coordinates the two reflected one-sided tangents enclose angle $\pi/2$.

## Excluding spikes near the central ray

For arbitrary $k$ and $z\ge1.63$ we have
$$
 W(d,z;k)\ge\int_0^\pi e^{-a k(y)}
 \left[\log(2D(k(y),y))+k(y)-2\log(1+e^{k(y)-1.63})\right]dy.            \tag{6}
$$
Indeed $D(z-s,d\pm y)\le\cosh(z-s)+1$. For sources in (1) at $a=2/3$ this lower bound exceeds $0.04$. The check in [contour.py](contour.py), function **depth_test**, uses $2\log(y/2)-2$ up to $d_1$, since $s\le2$. On each other segment it substitutes the smallest possible $s,y$ in the first two terms and the largest $s$ in the last logarithm, taking the exponential endpoint according to the sign. The first lower bound is negative and safely remains a lower bound with the exponential weight.

Suppose monotone fixed profiles $k_n$ converge in physical area of symmetric difference to $h_*$ at this parameter. This is equivalent to $e^{-a k_n}\to e^{-a h_*}$ in $L^1(0,\pi)$ by polar integration. Thus $k_n\to h_*$ uniformly on compact subintervals of $(0,\pi)$ by monotonicity and continuity of the limit. At zero convergence is uniform as well by using a nearby positive argument. In (6) the weighted integrand has an integrable lower bound independent of $k_n$. Indeed the bracket equals $2\log|1-e^{-s+iy}|-2\log(e^{-s}+e^{-1.63})$, bounded below by $2\log y-C$ on the half-period, uniformly in $s\ge0$. Fatou's lemma makes (6) strictly positive for all sufficiently large $n$.

For any fixed $z_0>h_*(\pi)>1.63$, $R(\pi,z_0;h_*)<0$ by (6) and (3). By dominated convergence of the volume integrals, $R(\pi,z_0;k_n)<0$ eventually. Exponential decay, the locally integrable logarithmic poles and the integrable tip gradient justify domination on the whole half-strip. Equation (3) and positivity in (6) exclude a root at or above $z_0$. Hence $k_n(\pi)\to h_*(\pi)$, and convergence is uniform on the entire interval.

## Excluding tip perturbations invisible in the uniform norm

If $k_n$ lie outside (1), pick a violating point $d_n$. The limiting profile is strictly between the barriers at every $d>0$, by the strict signs in the proof. Therefore $d_n\to0$, and $z_n=k_n(d_n)\to0$. The integral in (5) for these points tends to infinity by Fatou's lemma, since for the limit its integrand is comparable to $1/y$ near zero. Consequently $z_n/d_n\to1$. This contradicts violation, since $H(d)/d$ tends to a number in $[1.036,1.037]$ and $w(d)/d>0.070$ on the first segment. The slope bound follows from $h_1/d_1$ in the table and $|H''|<1$. Thus no sequence of distinct solutions tends to $h_*$ in area. No continuity of the competing profiles was assumed.

## Perturbing the parameter

The inequalities in the main proof are strict enough for continuation without a computer estimate for a derivative of the fixed point. With observation and source in the band, $|\partial_a W|\le C d$ by the extra factor $s$ in the boundary integral and the near/far split used there. Also
$$
 \int_0^\pi |\partial_a(E_s B)|w(y)\,dy\le C d^2.
$$
On $y\le8d$ use the scaled logarithm bound and $P\le C/y$. On the rest use $|L-zP|\le C d^2/y^2$, $|z-Q|\le C d^2$, $|\partial_a Q|\le C d^2$ and $s,w(y)=O(y)$. Lastly $|\partial_a F(d,H(d);H)|\le C d^2$: in the volume integral the additional factor $s$ makes the quadratic Taylor estimate integrable uniformly, and the term with $\partial_a Q$ is bounded by simultaneous integrability of $E_s(1+P)$. These estimates apply away from zero by adjusting constants. Since $m$ has a positive lower bound, the contraction and strict endpoint signs persist. For example choose the parameter change small enough that the first margin in (4) retains $0.999$ of its value, the second right side changes from $0.98$ to $0.981$, and $e^{-aw}>0.984$. The same argument gives exactly one fixed profile in (1). It also gives local Lipschitz dependence in the weighted norm by comparing the zeros of two maps at one source using (3), then using the common contraction factor.
