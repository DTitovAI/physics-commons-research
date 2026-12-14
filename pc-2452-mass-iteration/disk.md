# Flat disks with an actual angular momentum cutoff

## Theorem D

Fix the mass $M>0$ and the energy cutoff $-a<0$ independently. In the plane use $U=-P$, $P=|\cdot|^{-1}*\Sigma$ with two-dimensional area, $E=|v|^2/2-P$, $L=x_1v_2-x_2v_1$. Take

$$\Phi(E,L)=(-a-E)_+^k(1-Q|L|)_+^\ell,
\qquad 0\le k<1,\quad 0\le\ell<\infty,\quad 0\le Q<\infty.$$

A zeroth power of a positive part means the indicator of strict positivity. An identically one angular factor also works. One can multiply by $2{\bf1}_{L>0}$ to obtain net rotation, using the angular mean on the axis for the spatial density. This leaves the spatial map unchanged a.e. by velocity reflection.

For $F(\Sigma)=\int_{\mathbb R^2}\Phi(E,L)\,dv$, the update
$T\Sigma=MF(\Sigma)/\int F(\Sigma)\,dx$ has a continuous, radially nonincreasing, compactly supported fixed point, with potential of class $C^{1,\beta}_{\rm loc}$ for some $\beta>0$. No positive floor on the angular factor is required. In particular the symmetric ansatz includes **Figure 1** of [Andréasson and Rein, §4, (4.1), Remark (b), §5](https://arxiv.org/abs/1406.7163), with $(M,a,k,\ell,Q)=(3/10,1/10,0,1,2)$. The result concerns existence. It does not identify a particular numerical iterate, its rotation curve or its stability.

## 1. A convex class between two cutoff tests

Set $R=7M/(5a)$. Work in the closed convex nonempty subset $X$ of $L^1(\mathbb R^2)$ consisting of nonnegative radial nonincreasing densities supported on the closed disk of radius $R$ with mass $M$. Closedness follows by radial identification with $L^1(2\pi r\,dr)$ and subsequential a.e. convergence. By layer cake, $\Sigma/M$ is a probability mixture of **unit-mass uniform disks** of radii $0<b\le R$. The mixing measure weights each nonempty superlevel disk by its area times the level differential divided by $M$. Convolution of two nonnegative radially decreasing functions is radially decreasing, by layer cake and monotone overlap of balls. This applies also to the kernel by monotone truncation.

Write $P_b$ for the potential of a unit-mass disk. For $b\le r$,
$$P_b(r)\le P_r(r)=4/(\pi r).$$
Indeed the circular mean at source radius $s<r$ is
$$r^{-1}\sum_{j\ge0}\left[4^{-j}{2j\choose j}\right]^2(s/r)^{2j},$$
by multiplying the two conjugate binomial series and integrating. Its disk average increases with $b$ up to $r$ by monotone convergence (or direct radial integration). At the edge, use polar coordinates based at the observation point. The integral of the kernel over the disk is $\int_{-\pi/2}^{\pi/2}2r\cos\theta\,d\theta=4r$. For $b\ge r>0$, $P_b(r)\le P_b(0)=2/b$. Thus
$$P(R)\le 4M/(\pi R)<a,\qquad P(r)\le 2M/r\quad (r>0).$$

In the opposite direction $\int |y|\Sigma(y)\,dy/M\le2R/3$. The triangle inequality and Jensen give, for $0<r\le R/42$,
$$P(r)\ge M/(r+2R/3)\ge30a/29.$$
In fact the last denominator is at most $(29/42)R=29M/(30a)$. These estimates use the planar kernel, without a spherical shell theorem.

## 2. Normalize without loss of mass

Using local radial and tangential velocity coordinates, the two factors in the velocity integral are nonincreasing in $r$ for each fixed velocity pair. $F$ vanishes outside $R$. Choose $b_0>0$ with $b_0^2/2\le a/58$ and $QRb_0\le1/2$. Then

$$\int F\,dx\ \ge\ \pi(R/42)^2\pi b_0^2(a/58)^k2^{-\ell}>0.$$

For $p=k+1<2$ the other bound is
$$F(r)\le(2\pi/p)(P(r)-a)_+^p\le(2\pi/p)(2M/r)^p.$$
This gives a common integrable envelope for the normalized range on the disk. In particular $T:X\to X$. The radial representatives of any output sequence are uniformly bounded and monotone on each annulus separated from zero. Helly selection on a countable exhaustion, followed by dominated convergence, gives relative compactness in $L^1$.

If inputs converge in $L^1$, potentials converge in $L^1(B_R)$ by Young's inequality with the kernel truncated to $2R$. On each subsequence extract a further subsequence with a.e. convergence. The velocity integral converges there by dominated convergence in a bounded velocity ball at each such radius. The energy threshold circle has zero area, including when it collapses to a point. The angular factor is unchanged at that radius. The spatial envelope now gives $L^1$ convergence of raw outputs and hence of normalized outputs. This proves continuity by the subsequence criterion. Schauder gives a fixed point.

## 3. Upgrade the fixed point

Initially $\Sigma\in L^s$ for $1<s<2/p$. Put $x=1/s$ and choose $0<\delta<(1-p/2)/p$. While $x\ge1/2$, the local kernel belongs to $L^{1/(1/2+\delta)}$. Young gives $P\in L^{1/(x-1/2+\delta)}$ on the disk. At the fixed point the new reciprocal integrability exponent for $\Sigma$ is $p(x-1/2+\delta)$, smaller by at least $1-p/2-p\delta>0$. Thus $s>2$ after finitely many steps. Hölder bounds $P$ uniformly, so $\Sigma$ is bounded.

The potential of a bounded compact disk density has modulus $O(h(1+|\log h|))$ locally by integrating within $2h$ of the singularity and using $O(h/r^2)$ on the complement. The energy dependence of the integral is Lipschitz on bounded potential intervals: by monotonicity its absolute difference is bounded by that for the angular factor one, namely the difference of $(2\pi/p)(P-a)_+^p$. For $\ell>0$ the angular dependence is Hölder with exponent $\min(\ell,1)$ on bounded sets. For the angular indicator and $Q>0$, the moving strip $|v_\varphi|<1/(Qr)$ covers all bounded velocities for small $r$ and has Lipschitz moving endpoints away from zero. Hence the fixed density has a Hölder representative including across its support boundary. The gradient of $P$ is a constant multiple of the planar Riesz transform of $\Sigma$, locally Hölder for any strictly smaller positive exponent by the classical singular integral Hölder estimate. Equivalently, subtract the value at the observation point in the near integral, using cancellation of the odd kernel.

The normalized distribution is a stationary weak solution. Smooth functions of $E,L$ solve the transport equation with this fixed $C^1$ potential by the two conservation identities. Approximate the cutoff factors locally by smooth functions with common local bounds. The threshold surfaces, including $L=0$ for the rotating option, are phase-volume null, so passage in the weak equation follows by dominated convergence. The spatial density and potential already satisfy the self-consistency equation. In the rotating option the exceptional value of the distribution on the spatial axis can be assigned the symmetric convention at $L=0$.
