# Stationary and oscillatory zonal onset, including a Lorentzian detuning spread

Let $x>0$ be zonal damping divided by sideband damping, $y\ge0$ the absolute detuning in the same units, and $p\ge0$ the normalized pump intensity. Chen and Chen obtain the coherent, symmetric long-wavelength CTEM dispersion and evaluate its stationary threshold. The results below retain complex growth exponents, using their sign choice with positive destabilizing coupling. [Chen and Chen, Eqs. (11)–(14)](https://arxiv.org/abs/2112.10391)

## Coherent pump and exact worst-case drive

The coherent polynomial is $(s+x)((s+1)^2+y^2)-p(s+1)$. More generally replace the sideband decay 1 by $D>0$ while keeping the same original drive, time and frequency units:
$$
 (s+x)((s+D)^2+y^2)-p(s+D)=s^3+A s^2+B s+C .
$$
Here $A=x+2D$, $B=D^2+y^2+2Dx-p$ and $C=x(D^2+y^2)-Dp$. The two relevant neutral intensities are
$$
 p_S=x(D^2+y^2)/D,\qquad p_H=2D(x+D)+2Dy^2/(x+D).
$$
Indeed $C=D(p_S-p)$ and $AB-C=(x+D)(p_H-p)$. Below both thresholds $C>0$, $AB-C>0$, $A>0$, so $B>0$ and cubic Routh–Hurwitz gives strict stability. Above the smaller threshold at least one of $C$ or $AB-C$ is strictly negative. If all roots had nonpositive real part then both quantities would be nonnegative, as follows either by continuity from the stable cubic region or by factoring the real and conjugate roots. Thus the first threshold is exactly $\min(p_S,p_H)$, and every larger drive is unstable.

The instability is oscillatory first when $(x-D)y^2>D^2(x+D)$. At $p=p_H<p_S$ the polynomial is $(s+A)(s^2+B)$, with onset frequency $\sqrt{(x-D)y^2/(x+D)-D^2}$. At $p=p_S<p_H$ the neutral root is a simple zero. At equality of the two thresholds it is a double zero, with third root $-A$.

Set $D=1$. Both thresholds are nondecreasing with $y$. At the upper face $y=3$, the first threshold is $10x$ up to $x=5/4$. Above this it is $2(1+x)+18/(1+x)$, convex in $x$. This branch takes $25/2$ at both $x=5/4$ and $x=3$ and is smaller between them. Thus the exact uniform critical drive on $[1,3]^2$ is **$25/2$**, with a double-zero worst point and a distinct oscillatory worst point. Strict growth is guaranteed for $p>25/2$. The maximum of Chen and Chen’s published stationary-neutral criterion on this box is $3(1+3^2)=30$. Their formula addresses a stationary crossing. The coherent linear onset above also allows a conjugate imaginary pair to cross. [Reproduction files and SHA-256 digests](reproduction.md)

## Best finite certificate permitted by the format

The certificate must cover $y=3$; using that face's bound also covers the entire $y$ range. For any target $B$ and current lower damping cut $x$ the farthest upper cut is the larger of $B/10$ and $B/2-1-9/(1+x)$, clipped to 3 and rounded down to the permitted decimal mesh of step $10^{-12}$. Beyond the current cut both tests are sufficient on the whole cell. Both farthest-reach functions are nondecreasing in the lower cut. Induction proves that the greedy reach dominates every competing cover at every step; if neither candidate advances, further progress at this target is impossible. Allowing extra detuning cuts cannot improve a bound necessary on the top face.

Every possible top-face cell value has reduced denominator at most $4(10^{12})^2$. Hence distinct possible top-face maxima differ by at least its inverse square. Exact bisection and the greedy test produce 32 cells with maximum
$$2124444413872506098725713/169952101408700000000000
   =12.500253873081878\ldots .$$
At one inverse-square separation below this exact target the farthest possible last cut is $2.999999999999$, proving optimality for the format. A multidetuning certificate with a smaller maximum would have a strictly smaller top-face maximum, which this test excludes. [Exact optimizer](onset.py) · [Submitter’s benchmark output](check_output.txt)

## A frequency spread gives two disjoint unstable intervals in linewidth

Consider an explicitly specified extension with independently responding sideband channels coupled to one zonal amplitude. The normalized, fixed pump spectrum is an even probability measure $\mu$ on signed detuning, they all have common sideband damping 1, and their linear responses add. Equivalently, eliminate the driven linear sidebands to obtain the zonal equation with convolution kernel $e^{-t}\int\cos(yt)\,d\mu(y)$ and net coupling $p$. Its dispersion for $\operatorname{Re}s\ge0$ is
$$ s+x=p\int\frac{s+1}{(s+1)^2+y^2}\,d\mu(y). $$
This closure assumes a prescribed spectral intensity and omits couplings between distinct sideband channels. Statistical theories of zonal flows can include additional correlations. [Parker, Zonal Flow as Pattern Formation](https://arxiv.org/abs/1503.07498) · [Chen, Qiu and Zonca on further nonlinear coupling](https://arxiv.org/abs/2402.07399)

Take an equal mixture of two Lorentzians centered at $\pm y_0$ with half-width $\delta$. Its cosine transform for $t\ge0$ is $e^{-\delta t}\cos(y_0t)$ (Cauchy characteristic function, or one residue integral). The response kernel therefore equals $e^{-Dt}\cos(y_0t)$, where $D=1+\delta$. This gives the cubic above exactly for exponentially growing or neutral solutions. Hidden unforced channels have decay 1. This derives a finite-linewidth onset without replacing a fluctuating realization by a deterministic single detuning.

For $x=y_0=3$ and fixed $p=19$, the first threshold takes the respective values $25/2$, $39/2$, $18$ and $102/5$ at $D=1,3/2,3,5$. The resulting sequence is unstable, stable, unstable, stable. More precisely $p_H(D)$ increases strictly and crosses 19 at the unique positive root of $2D^3+12D^2+17D-57=0$, between 1 and $3/2$. The stationary threshold dips below 19 strictly between $(19-\sqrt{37})/6$ and $(19+\sqrt{37})/6$. These intervals are disjoint. The same drive can thus lose, regain and lose instability as the detuning linewidth grows. This is a fixed-spectrum linear onset result. Predicting an evolving broadband CTEM spectrum and saturated transport requires additional dynamics. [Symbolic checks](dispersion.py)
