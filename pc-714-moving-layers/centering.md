# 6. A different information scale for centered stress

For arbitrary laws in [the input class](frame.md) write
$$
 \mathcal R(X,t)=\mathbb E[u\otimes u]-(\mathbb E u)\otimes(\mathbb E u).
$$
This is the velocity fluctuation covariance, without the conventional optional density or sign factor. We measure integrated $L^1([0,T]\times\mathbb T^3)$ error, using the Frobenius norm. Fix $B>0$ and the guaranteed positive $T=T(B)$. Constants may depend on both. For every fixed sufficiently small target error $\epsilon>0$, as $N\to\infty$ the following orders are sufficient **together** and necessary **separately**:
$$
 \text{number of real linear readings } D\asymp_\epsilon \sqrt N,\qquad
 \text{highest joint polynomial degree } J\asymp_\epsilon N. \tag{19}
$$
Necessity of spatial readings is proved in [Section 7](hidden.md). Necessity of degree applies in the **moment** model, even with all initial spatial moments up to that degree. Arbitrary nonlinear summaries of a probability law are not polynomial moments. The hard examples are inhomogeneous. The lower bounds already apply to a spatially and temporally averaged component of the stress. No such moment lower bound for the coarse **uncentered** product is implied.

## Achievability

With $D$ readings compare the complete retained profile and the measured one as in [Section 4](observation.md). Integrating (2) in the slow Fourier algebra gives
$$
 \sup_t\|F-F'\|_\infty\le C_B(\|\delta M\|_Y+\|\delta q\|_Y)\le C_B D^{-2}.
$$
For a fixed phase the integrated $L^2_X$ error of evaluating the profile difference is $O_B(D^{-2})$ by the evaluation bound of [Section 3](physical.md). For the phase difference interpolate the two **real** phases by their convex combinations. Their slopes are still small. Differentiating the evaluation of the same profile along this interpolation costs at most
$$
 C N\sup_t\|F-F'\|_\infty\, \int_0^T\sum_{h,r} r |V'|_{h,r}\,dt .
$$
The integral is bounded by (8). Thus the combined integrated velocity error is $O_B(ND^{-2}+e^{-c_BN})$. All real velocities in this comparison are bounded uniformly in $L^\infty_tL^2_X$, so their products have the corresponding integrated $L^1$ error. These estimates pass through expectation, including the product of expectations.

Discard fast output harmonics $|n|>K$ in the **profile before evaluation**, with $K\ge1$. This adds $O_B(K^{-2})$ in integrated velocity norm by (8). In the complex scalar data disk $|z|\le2$ of Section 4, the resulting expression
$$
 \sum_{|n|\le K} V'_n(X,t;z)\exp(i nN[X_3-F'(X,t;z)])
$$
has sup norm bounded by $C_B(1+K)e^{C_B N K}$ by (2), (8). Complex phases are used only for this finite angular sum. A Taylor polynomial through degree $J$ therefore has uniform error at real data $z=1$ at most $C_B(1+K)e^{C_B NK}2^{-J}$. Compute the expectation of this polynomial and of its tensor square, requiring moments through $2J$. This is a finite rule since the data expansion has finite slow support at every degree. If the Taylor error is at most one, the stress error is bounded by
$$
 C_B\big(ND^{-2}+e^{-c_B N}+K^{-2}+(1+K)e^{C_B NK}2^{-J}\big). \tag{20}
$$
Here $J$ is the polynomial degree before squaring. For fixed precision, choose $K$ first, then $D$ a sufficiently large multiple of $\sqrt N$ and $J$ a sufficiently large multiple of $N$. No control of a sample size or of noisy measurements is asserted.

## A linear lower bound on moment degree

There is no need for a random uniform translation of the fluid. Each sample below has zero spatial average and a spatially varying shear. For $|c|\le b$ let
$$
 u=(0,a\,\operatorname{Re}(e^{iNz} f(x,t;c)),\,c e^{-\nu t}\sin x),\qquad f(x,0;c)=1.
$$
Choose fixed $a,b>0$ small enough for (1). This is an exact incompressible, unforced solution with constant pressure provided
$$
 f_t=\nu f_{xx}-\kappa f-i N c e^{-\nu t}\sin x\, f.
$$
Direct substitution proves the equation. All spatial moments of the initial velocity of degree at most $j$ are determined by scalar moments of $c$ through $j$. The spatial mean of $\mathcal R_{22}$ at time $t$ is
$$
 (a^2/2)\left(\mathbb E\|f\|_{L^2_x}^2-\|\mathbb E f\|_{L^2_x}^2\right). \tag{21}
$$

Put $\tau(t)=\int_0^t e^{-\nu s}ds$, $\psi=c\tau\sin x$ and
$$
 f_*=\exp(-iN\psi)A,\qquad
 A=\exp\left[-\kappa t-\kappa c^2\cos^2 x\int_0^t\tau(s)^2ds\right].
$$
Then $\sup_{t\le T}\|f-f_*\|_2\le C/N$. In the equation the order-one diffusion loss cancels with $-\kappa\psi_x^2 A$ in $A_t$. The remaining residual inside the phase is
$\nu(2iN\psi_x A_x+iN\psi_{xx}A-A_{xx})$,
uniformly $O(1/N)$. Apply $L^2$ contraction because the imaginary potential is skew. This estimate is only for this explicit shear family.

Here is a positive moment-matching construction. Write $\ell=j+1$, $F_\ell(\theta)=|\sum_{k=0}^{\ell-1}e^{ik\theta}|^2/\ell$ and $K=2F_{2\ell}-F_\ell$. With normalized angular measure $\mu$, $\int K=1$, $\int|K|\le3$, and $K$ has Fourier coefficients one on $|k|\le j$. Let $Z=\int K_+=1+\int K_-\le2$, where $K_-=\max(-K,0)$. Use the pushforwards under $c=b\sin\theta$ of
$$
 P=(\delta_0+K_-\mu)/Z,\qquad Q=K_+\mu/Z. \tag{22}
$$
They match through order $j$ since polynomials in $\sin\theta$ have that Fourier bandwidth. The first has an atom of mass $1/Z\ge1/2$ at $c=0$. Both continuous parts have small mass on any shrinking interval of length $2\eta$ satisfying $\ell\eta\to0$. More precisely the bound is $C_b(\ell\eta+\sqrt\eta)$. On $|\cos\theta|\ge1/2$ use $|K|\le5\ell$ and the bounded inverse derivative on each monotonicity interval. On the complement use $|K|\le C/\ell$ from the geometric sum away from zero and the square-root bound on preimage length.

Consider any sequence $j=o(N)$ and choose $\eta=1/\sqrt{N\ell}$. Uniformly for $T/2\le t\le T$ the continuous parts have $\|\int f_*\,dP_{\rm cont}\|_2,\|\int f_*\,dQ\|_2=o(1)$. Indeed square the norm and integrate first in $x$. Pairs with $|c-c'|\le\eta$ have vanishing mass. For the rest the integral of
$e^{-i N(c-c')\tau(t)\sin x} A(x,t;c) A(x,t;c')$
is $O_{b,T}((N\eta)^{-1/2})$. To see this, omit arcs with $|\cos x|\le [N|c-c'|\tau]^{-1/2}$, then integrate by parts on the remaining monotone pieces of $\cos x$. The amplitudes and their first derivatives are uniformly bounded and $\tau(t)\ge (T/2)e^{-4T}$. This proves the assertion uniformly in $\kappa$.

Consequently the mean-square term $\|\mathbb E f\|_2^2$ differs between the laws by $Z^{-2} e^{-2\kappa t}+o(1)$. The first term in (21) cannot cancel this difference: its range between any two laws is bounded by $8b^2T^3+O(1/N)$ from the formula for $A$. Decrease $b$ once, independently of $j,N$, so $8b^2T^3<e^{-8T}/16$. Thus the time integral over $[T/2,T]$ of the spatially averaged component (21) differs by a positive constant independent of the sequence for all large $N$. Taking half this gap proves the lower bound for small fixed error. If a successful budget had no positive lower bound on $j/N$, a subsequence would violate this argument. The same proof works with the integral normalized by the window length, rescaling the error goal.

For homogeneous laws the ensemble mean is spatially constant. The above mechanism specifically exploits the spatial phase of that mean. This distinction explains why a low spatial Fourier coefficient can demand high initial moment degree after centering.
