# Bounded linear prediction from an entire short history

Use the setting and notation of Theorem B or C in [the proof](proof.md). The spatial hypothesis, a nonzero defect pairing, and in the viscous case $h\ge a\sqrt\nu$ are retained.

**Corollary.** Fix an observation length $H>0$ in units of the forecast lag and a gain bound $G<\infty$. Allow any finite signed Borel measure $\rho$ on $[-H,0]$ of total variation at most $G$, including discrete and continuous choices depending on $h$. For a fixed observation region $O$, predict the vector velocity one step ahead by
$$
 \widehat V(t+h)=\int_{-H}^0 V(t+hs)\,d\rho(s).
$$
One measure is used for the whole data set, with scalar coefficients common to all components. Uniformly in this class, the root mean square error on $O$ is at least $c\sqrt h$ for all small admissible $h$. If $G\ge1$ the choice $\rho=\delta_0$ attains this order. The lower bound remains valid if the predictor is refitted to the complete data before evaluating the error.

**Proof.** Assume along a sequence that the error is $o(\sqrt h)$. Extract a subsequence of the measures converging weakly against continuous functions on the compact interval, with limit $\rho_*$. This uses the uniform variation bound. In the notation of Section 4, replacing the samples by $Y$ after multiplying the error by the observation cutoff costs at most $C(1+HG)h$ in $L^2$ by Minkowski and the cutoff shift estimate. Time translations of $L^2$ functions are continuous in $L^2$, so the integrals can equivalently be taken there. The multipliers
$$
 P_h(z)=e^{iz}-\int_{-H}^0 e^{isz}\,d\rho_h(s)
$$
converge locally uniformly on the real line by the variation bound and equicontinuity. The limiting function is entire and not identically zero. Otherwise $\delta_1$ and $\rho_*$ would agree on all polynomials by differentiating at zero, hence on continuous functions on $[-H,1]$, which is impossible by support. Choose the fixed annulus avoiding zeros as in (11). Plancherel then contradicts the assumed error.

This is a statement about a restricted observation and prediction model. A predictor with path-dependent coefficients, auxiliary measurements or unbounded gain is not covered. In particular it says nothing about the optimal nonlinear forecast from full initial data.

## Why the uniform spatial hypothesis matters

On the unit torus take $\nu_n=(2\pi n)^{-2}$ and the smooth shear
$$
 u_n=(e^{-t}\sin(2\pi n y),0,0).
$$
Advection vanishes, pressure is constant and these are exact solutions of the unforced Navier–Stokes equations. Their dissipation densities $e^{-2t}\cos^2(2\pi n y)$ tend weakly to $e^{-2t}/2$. Each trajectory keeps its $y$ coordinate. Persistence has root mean square error $O(h)$, even at fixed multiples of $\sqrt{\nu_n}$. The half-period shift $1/(2n)$ shows that (3) grows at least like $n^{1/3}$. Thus without any uniform control of spatial scales even positive limiting dissipation does not imply the predicted lower bound.

## An endpoint conservation test with large Eulerian increments

For contrast, let $f(y)=\sum_{m\ge1} 2^{-m/3}\sin(2\pi 2^m y)$ and put
$$
 u=(f(y-t),1,0).
$$
The truncated sums are smooth exact Euler solutions of constant pressure and converge uniformly. Splitting increments at the reciprocal shift shows $f\in C^{1/3}$. At shifts $r_m=2^{-m-1}$, orthogonality gives $\|\delta_{r_m} f\|_2\ge\sqrt2\,2^{-m/3}$. Thus neither spatial nor fixed-position time increments have a vanishing critical tail in this example. All trajectory velocities are constant since $y-t$ is constant. Theorem A yields zero defect directly. This example is illustrative and does not establish independence from all previously known conservation criteria.
