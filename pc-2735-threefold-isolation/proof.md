# An isolated threefold rotating corner profile, unique in an explicit neighbourhood

**Denis Titov (Independent researcher)** · [PC-2735](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2735) · Computer-assisted partial result

## Statement

Use the class and the integral equation of the card. Measure angle from the pointed end, writing $h(d)=g(\pi-d)$ on $[0,\pi]$ and extending evenly and periodically. Put $a=2\mu$. The reference function $H$ and tolerance $w$ below are explicit.

**Theorem.** At $\mu=1/3$ there is exactly one fixed profile in the closed band
$$
                         |h(d)-H(d)|\le w(d).                            \tag{1}
$$
It is continuous, strictly increasing in this coordinate, with $h(d)/d\to1$ at zero and $1.6346<h(\pi)<1.6716$. Even among all fixed profiles in the question it is isolated in the metric of area of symmetric difference of the normalized patches. The band also contains exactly one fixed profile for every real $\mu$ in some open interval about $1/3$. No explicit length of the parameter interval is claimed.

This is a local uniqueness theorem with existence. It neither presupposes a fixed point in the band nor proves that every fixed point lies there. In particular it does not identify a limit of a global bifurcation branch without an additional inclusion argument.

[Huang, Tong and Zheng (HTZ)](https://arxiv.org/pdf/2608.13134), Sections 2 and 5 and Appendix C, give the logarithmic formulation, small-parameter existence and numerical evidence on a larger interval. Their monotonicity of $\Psi/z$ concerns one source. The present argument compares two moving sources and controls the change of their tip normalizations. My previous [PC-966, issue 662](https://github.com/OpenRSI-Foundation/physics-commons/issues/662) concerns subsequential branch limits, with a simultaneous estimate of the potential and its radial derivative. That work motivated the present comparison. No branch result is used.

### Specification of the band

Prepend $(0,0,0)$ to [the decimal table](center.txt). Each other row gives $(d_i/\pi,h_i,w_i)$ exactly. Interpolate $w$ linearly in $d$. In the physical plane connect
$$
                    X_i=\exp((-h_i+i\,d_i)/3)
$$
by straight segments, with the imaginary unit in the exponential. Reflect at the ends and rotate to obtain the whole polygon. On each segment $H(d)$ is minus three times the logarithm of the radial coordinate at angle $d/3$. The table and [polygon test](contour.py) give $|H'|<1.2$ on segment interiors. The line equation gives $H''=-(1+H'^2)/3$, so for $d=d_i+t\Delta$, $\Delta=d_{i+1}-d_i$, the excess over linear interpolation lies in $[0,t(1-t)\Delta^2/2]$. The linear interpolant of the heights lies in the band and is strictly increasing. We use $0.001d<w(d)<0.08d$ for $d>0$, $w<0.02$ and $0<H(d)-w(d)\le H(d)+w(d)<2$ there. These follow from the table checks and the chord error. Near zero, $0.964d\le h(d)\le1.109d$ throughout the first segment for profiles in the band.

## 1. Eliminate the normalization from the diagonal

Write $D(s,y)=\cosh s-\cos y$, $E_s=e^{-as}$, $Q(z)=(1-E_z)/a$ and
$$
 P(s,y)=\sinh s/D(s,y),\quad
 L=\log D(s,y)-\tfrac12\log D(z-s,d-y)-\tfrac12\log D(z-s,d+y),
 \qquad B=L-Q(z)P(s,y).
$$
The residual $F$ is $2\pi$ times the left side minus the right side of the card, evaluated at independent angle and height $(d,z)$. Folding the period gives
$$
 F(d,z;h)=\int_0^\pi\int_0^{h(y)} E_s[L+z-Q(z)(1+P)]\,ds\,dy.            \tag{2}
$$
Use $R=e^{az}F$. We claim
$$
 -e^{-az}R_z=W=\int_0^\pi E_{h(y)}(z+L)\,dy,\qquad
 e^{-az}D_hR[k]=\int_0^\pi E_{h(y)} B\,k(y)\,dy,                         \tag{3}
$$
where the boundary integrands have $s=h(y)$. Indeed $L_z=P-L_s$ and $\int_0^\pi L|_{s=0}\,dy=-\pi z$ by the angular mean of $\log D$. Integrate by parts in $s$, using $aQ=1-E_z$. This yields $F_z+aF=-W$. The second formula is vertical variation of the source with the observation point held fixed.

These formulas apply also to interpolation of bounded measurable graphs in (1). The gradient of a logarithm is locally integrable in two dimensions. Translation continuity in local $L^1$ gives continuity of the spatial gradient of the volume potential. In the boundary integral a moving logarithmic singularity is controlled by a constant plus the absolute logarithm of angular distance, locally uniformly integrable in the angular variable. Near $y=0$, $P\le C/y$ and $|k(y)|\le Cw(y)$ for source changes used here. Thus the separate differentiations along the segment and their combination are valid by dominated convergence at fixed angle and uniform integrability when the observation point moves. Integrating by parts can first omit the exceptional angular slices.

## 2. Two strict comparison estimates

Let $d_*=d_1/1024$. For $d\in[d_i,d_{i+1}]$ and $d\ge d_*$, set $m(d)=10^{-9}k_i$, where $k_i$ is column two of [the certified output](gaps.txt) indexed by the first column. Either adjacent bound can be used at a common endpoint. For $0<d<d_*$ put
$$
 m(d)=0.070\,[10.4+0.82\log(d_1/(8d))].
$$
At $a=2/3$ the following estimates hold:
$$
 w(d)W-\int_0^\pi E_{h(y)}|B|w(y)\,dy\ \ge\ m(d)d^2,\qquad
 |F(d,H(d);H)|<0.98\,m(d)d^2.                                           \tag{4}
$$
The first holds for **all** sources in (1) and independently $|z-H(d)|\le w(d)$. The second uses the polygon alone. See [the interval proof](bounds.md) and [the physical-plane proof](polygon.md). The finite lower constants exceed $0.00009$. The logarithm in the small-angle estimate is needed for a uniform contraction.

## 3. Existence and uniqueness inside the band

For any source $h$ in (1) and $d>0$, move from $(H(d),H)$ to $(H(d)\pm w(d),h)$ by straight interpolation of observation height and source. By (3)–(4), the outward signed derivative of $R$ is at most $-e^{a(H(d)-w(d))}m(d)d^2$. The centre error is strictly smaller in magnitude, since $e^{-aw}>0.98$. Hence $R$ has opposite signs at the two endpoints, positive at the lower one. Also $W>0$ everywhere between. Take the unique zero there as $Th(d)$ and put $Th(0)=0$.

On the band with distance $\sup_{d>0}|h-k|/w$, this is a strict contraction. Indeed
$$
 \frac{\int E_{h(y)}|B|w(y)\,dy}{W w(d)}\le 1-\eta
$$
for some common $\eta>0$. Away from zero use (4) and a uniform upper bound on $W$ from the integrable angular logarithm. For small $d$, $W\le C d(1+|\log d|)$. On $y\le 8d$ this follows by scaling $y$ by $d$ in the logarithmic ratios, using $h(y)=O(y)$ and the integrable singularities at zero and one in the scaled variable. Beyond $8d$ the first derivatives of the logarithm are $O(1/y)$ on the displacement segment, so $|L|\le C d/y$. Now use the small-angle part of (4). Interpolate linearly between two sources and their respective zero heights at fixed $d$. The difference of the residuals vanishes. Integrating (3) and dividing by the integral of $e^{az}W$ proves the contraction with factor $1-\eta$.

The continuous band with this weighted metric is complete. The zero map is continuous in the angular variable by strict monotonicity in $z$ and continuity, including at zero by the band. It preserves nondecreasing profiles. Indeed for a nondecreasing source each nonempty proper superlevel is an arc centred at $\pi$ in these coordinates. The angular convolution with $-\log D$ is strictly increasing towards that centre for a proper arc, by subtracting the kernel values at its endpoints. Such layers have positive measure for a continuous nonconstant source. The other terms are independent of $d$. Thus $F_d>0$ on $(0,\pi)$, and the implicit derivative of $Th$ is positive. Start from the linear interpolant. The unique limit is nondecreasing, and applying $T$ once more gives strict increase. Every measurable fixed profile inside the band is the continuous selected zero, so the uniqueness assertion includes the entire class in the question within (1).

The [local analysis](isolation.md) proves the angle, area isolation and persistence in $\mu$.
