# V. A sharp local criterion at large time

This is a separate conditional theorem. Suppose $Z=e^g>0$ on the open positive quadrant, with positive exponential spectra in each variable separately. Thus on an interior line it is an integral of exponentials of real affine functions with positive weights, finite throughout the line interval. No sign condition on slopes is needed here. In the E4 application $Z$ is a normalized continuum rectangle obtained after taking the cutoff and large-volume limits as in [Yu #4733, condition A and §§2–4](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-E4/proof.md). The force on finite rectangles is then $-g_{rt}$. Our theorem concerns the next limit.

Here are the regularity facts used below. A bounded family of such logarithms on an open box, bounded in absolute value on compact subboxes, is locally equicontinuous by separate convexity and the secant bounds on slopes. Locally uniform limits retain the separate spectra: on a fixed line tilt at an interior point and normalize to probabilities. Values on both sides bound two exponential moments, giving tightness and convergence of transforms on smaller intervals along a weakly convergent subsequence. Exhaust the line by intervals. The mixed derivatives exist continuously, are bounded on smaller boxes in terms of the log bound and margins, and converge locally uniformly under such convergence of the logs. For the last assertions we use the fourth-derivative estimate and interpolation in Yu §4, (10)–(16). Indeed tilted exponential moments bound the fourth cumulant on each shortened line. The mixed derivative differs from the derivative of a tensor cubic interpolant on a forward grid of step $\eta$ by at most $300M\eta^2$ for pure fourth bound $M$. This also bounds that derivative using any fixed admissible grid. The estimates are local and apply after separate affine changes of scale and addition of functions affine on each line.

## Tangent estimate

Assume $V(s)=-\lim_{u\to\infty}g(s,u)/u$ is finite on a neighborhood of $r>0$. It is concave there. Assume at $r$
$$
 0\le V(r)+V'(r)z-V(r+z)\le A|z|^{1+\alpha},\qquad
 |z|\le r_0,\quad 0<\alpha\le1
$$
on a closed subinterval of that neighborhood. Write $H(s,u)=g(s,u)+uV(s)$. This is nonincreasing and convex in $u$ since no secant slope of $g$ exceeds its limiting slope. Put
$$
 B=\sup_{|s-r|\le r_0}H(s,1),\qquad E=1+B-H(r,2t).
$$
Thus $1\le E=o(t)$ and $B$ is finite. We claim
$$
 |-g_{rt}(r,t)-V'(r)|\le C
 \left(\frac{E^{1+2\alpha}}{t^\alpha}\right)^{1/(1+\alpha)} . \tag{13}
$$

Let $\ell=(E/t)^{1/(1+\alpha)}$. For $3t/4\le u\le5t/4$, the convex function
$$
 A_u(z)=g(r+z,u)+u(V(r)+V'(r)z)
$$
has increments from zero to either of $\pm\ell$ bounded above by $E+(5/4)tA\ell^{1+\alpha}\le CE$. The secants to those points, using the opposite point for a lower bound, give
$$
 |A_u(z)-A_u(0)|\le CE|z|/\ell \quad(|z|\le\ell).
$$
At zero, $A_u(0)=H(r,u)$ has slope in $[-4E/t,0]$ by the secant from $t/2$. Set $h=\ell/E$, $w=t/E$. On $|X|,|Y|\le1/4$ the functions
$$
 P_t(X,Y)=A_{t+wY}(hX)-H(r,t)
$$
are uniformly bounded. Their exponentials have separate spectra. The mixed derivative at zero is $hw(g_{rt}(r,t)+V'(r))$. The local regularity bound proves (13) since $(hw)^{-1}=E^2/(t\ell)$.

For $p=\alpha/(1+2\alpha)$ this proves convergence for $H(r,t)=o(t^p)$ and the stated rate at every exponent $0<q<p$. If $V$ is exactly affine near $r$, take a fixed $\ell$ instead. The error is then $O(E^2/t)$ and $o(\sqrt t)$ suffices.

## A three-time test at the critical power

For $H(r,t)=O(t^p)$ it suffices to add
$$
 g(r,t+w)+g(r,t-w)-2g(r,t)\longrightarrow0,\qquad w=t^{1-p}. \tag{14}
$$
Use $\ell=t^{2p-1}$, $h=t^{p-1}$ and this $w$, so $hw=1$. The same secant proof with $E\le Ct^p$ bounds the resulting $P_t$ on every fixed compact set of the whole plane for large $t$. In particular
$$
 |P_t(X,Y)-P_t(0,Y)|\le C|X|
$$
whenever $|hX|\le\ell$, $|wY|\le t/4$, with **one constant**. Extract any locally uniform limit $P$ along a subsequence. The central vertical line has equality at the midpoint of $[-1,1]$ by (14). Equality in Cauchy–Schwarz for its positive exponential representation forces a single slope, so $P(0,Y)$ is affine on the whole real line. For each $X$, $P(X,Y)-P(0,Y)$ is convex in $Y$ and bounded above on the whole line by $C|X|$. Hence it is constant in $Y$. Convergence of mixed derivatives gives $(P_t)_{XY}(0,0)\to0$ along that subsequence. Compactness gives the same conclusion for the original family.

## Tests in terms of ordinary log values

For clarity, no differentiability hypothesis on a separately supplied potential is necessary if one checks both of the following value tests at large real $t$:
$$
 g(s,2t)-2g(s,t)=O(t^p)\ \text{locally uniformly near }r,\qquad
 g(r+\ell,t)+g(r-\ell,t)-2g(r,t)=O(t^p),\quad \ell=t^{2p-1}.
$$
Indeed $g(s,t)/t$ has a limit in the extended reals by convexity. Successive doubling changes this ratio by $O(t^{p-1})$, summable on dyadic scales. Thus $V$ is finite and $H(s,t)=O(t^p)$ locally uniformly. The second test gives
$$
 2V(r)-V(r+\ell)-V(r-\ell)=O(t^{p-1})=O(\ell^{1+\alpha}).
$$
All sufficiently small $\ell$ occur. The two one-sided secant slopes have vanishing difference, and concavity bounds either tangent error by the sum of the two nonnegative errors. Now use (14), or use the little-oh version of the doubling test at $r$ to omit (14).

If the pointwise conclusions hold at every distance, $Z$ is symmetric, and $-g(S,S)/S^2$ has positive limsup at infinity, the static force has a positive limiting value. This last implication is Yu §5.4. Indeed for $f=-g$ and $S>R>s$,
$$
 \frac{f(S,S)-f(s,S)}{S-s}\le\frac{f(R,S)-f(s,S)}{R-s}.
$$
Divide by $S$, let $S$ tend to infinity and then $R$ tend to infinity. The square limsup is bounded above by $\lim V(R)/R=\lim V'(R)$. These tests are additional inputs. They have not been proved for a confining Wilson trajectory here.

[VI. Sharp examples](6-sharpness.md)
