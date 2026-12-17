# Removing the leading singular term

This note continues [the proof](proof.md) at the critical tension. We give an explicit correction to the **limit** of the quadratic profile. It gains half a derivative in the range of Sobolev indices. No nonlinear asymptotic expansion is required.

With $\chi_0(\delta)$ smooth, compactly supported in the radial patch and equal to one near zero, let
$$
 S(\xi)=\chi_0(\delta)C(\theta)\Gamma(1/4)
       e^{i\,{\rm sgn}(\mu)\pi/8}|\mu|^{-1/4},\qquad \mu=\mu_{\beta_*}(R).
$$
Here and below angular coefficients use the cutoff of (3) and are extended by zero. Then
$$
 B_\infty-S\ \in\ H^s_\xi\qquad(0\le s<3/4).
 \tag{9}
$$
The endpoint $3/4$ is left open. The statement concerns the infinite-time profile. A sharp time cutoff can produce extra boundary effects.

## Proof

Equation (7) justifies decomposing the time integral into smooth dyadic blocks at $T=2^k$, $k\ge0$, plus a smooth-in-frequency initial term. Indeed each block and each incomplete block is a bounded-variation average of sharp blocks on a fixed number of neighboring scales, with uniform total variation. Use a smooth partition with block weights $\zeta(s/T)$ supported in $(1/2,2)$. The same decomposition for $S$ follows from integrating $\chi_0 C s^{-3/4}e^{is\mu}$ over $0<s<\infty$. For the latter the block $L^2$ norms are $O(T^{-1/4})$ by integration by parts in time away from $T|\mu|\le1$. Values on the circle are immaterial.

In (4) make the further change
$$
 z=u\left(\frac{c(\beta_*,R_*,u^2)}{c_*}\right)^{1/4}.
$$
It is odd with derivative one at zero. For $R=R_*+\delta$ the phase becomes exactly
$$
 \mu+c_*z^4-w^2+\delta z^2 d(\delta,z^2)
$$
with smooth $d$. Symmetrize the amplitude in $z$ and $w$ separately. Its difference from $\chi_0 A_*(\theta)$ times a smooth even patch cutoff equal to one near the origin is locally a sum of smooth multiples of $z^2,w^2,\delta$. This follows by evenness, Taylor's formula and the value at the origin. The cutoff may be removed in the constant-amplitude **model** with phase $\mu+c_*z^4-w^2$ at a cost $O_M(T^{-M})$ for any $M$, including one output derivative. Indeed on the complement at least one of the two phase derivatives in $z,w$ is bounded away from zero. One may use a product cutoff, splitting its complement into a longitudinal tail times the full transverse integral and a compact longitudinal part times a transverse tail. Repeated integrations by parts on each smooth tail give arbitrary powers, with integrable differentiated factors at infinity. The full model integral in $z,w$ is exactly the integrand defining $S$, by the quartic and Gaussian formulas.

Let $E_T$ be the difference of corresponding time blocks. We prove for $j=0,1$ and arbitrary $M$
$$
 |\nabla_\xi^j E_T|\le C_M T^{j-1/4}(1+T|\delta|)^{-M}.
 \tag{10}
$$
To compare the phases on the compact patch interpolate the last term by a parameter $\alpha\in[0,1]$. Differentiating the exponential in $\alpha$ gives a factor $is\delta z^2d$. Thus we must bound terms with the preceding amplitude differences, or with this factor and smooth amplitudes.

Here are the uniform integration details. Put $h_0=\max(|\delta|,T^{-1})$. Split in $(z,w)$ into a core $z^4+w^2\lesssim h_0$ and dyadic annuli $z^4+w^2\asymp h$ at scales $h\ge h_0$, with a smooth rescaled partition. Apply output derivatives **before** partitioning. Use $s=T y,\ z=h^{1/4}Z,\ w=h^{1/2}W$ with $h=h_0$ on the core. The volume factor is $T h^{3/4}$. The scaled phase multiplying $Th$ is
$$
 y\left(\mu/h+c_* Z^4-W^2+\alpha\delta h^{-1/2} Z^2d(\delta,h^{1/2}Z^2)\right).
$$
All derivatives in the integration variables are bounded on the rescaled supports. On annuli the $Z,W$ gradient is bounded below since one coordinate stays away from zero and $|\delta| h^{-1/2}\le\sqrt h$. Choose the original patch small. On the core with $Th>1$ one has $|\mu/h|\gtrsim1$. Near $Z=W=0$ use the $y$ derivative and elsewhere the spatial gradient. This gives a uniform bound below for the full gradient in $(y,Z,W)$. If $Th=1$ use absolute values on the core.

In rescaled smooth norms the amplitude differences cost $O(h^{1/2})$ and the interpolation factor costs $O((Th)h^{1/2})$. One output derivative costs at most another $O(T)$ relative to these bounds. Indeed differentiating $\delta$ may cost $h^{-1}\le T$ in the upper estimates, and differentiating the exponential introduces $T$ times a smooth bounded factor. All these estimates hold also for any fixed number of scaled integration derivatives on the resulting amplitudes. Integration by parts along the scaled gradient therefore bounds each piece by
$$
 C_m T^{1+j}h^{5/4}(1+Th)^{1-m}.
$$
Summing the geometric series with $m$ sufficiently large proves (10). For any remaining compact region outside the small central chart, the phase and its spatial derivatives have no simultaneous zero by Section 4, so integration in $(y,u,w)$ gives rapid decay there as well.

Squaring (10) and integrating in radius gives $\|E_T\|_{H^j}\lesssim T^{j-3/4}$. Interpolation and summation prove (9). In particular the singular term in (8) can be subtracted with a gain in weighted regularity, an assertion stronger than pointwise asymptotic equivalence alone.
