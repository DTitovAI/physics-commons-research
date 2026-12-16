# Width, fluctuations, contrast and hole sizes

Use the scalar stationary model of [criterion.md](criterion.md) with a deterministic positive-frequency spectral gap $(a,b)$, $0<a<b$. Let $\bar e=\mathbb E\varepsilon$, $A=\mathbb E(1/\varepsilon)$, and let $\mu$ be the covariance spectral measure of $\varepsilon$ in angular wave numbers, with total mass $\mathrm{Var}(\varepsilon)$. Write $g=ab$. For **every** $k>0$,

$$
 \boxed{\quad
 (b-a)^2\le A k^2+\frac{g^2}{k^2}\left[\bar e-
 \frac{1}{e_+}\int G(|q|/k)\,d\mu(q)\right]-2g ,
 \quad G(s)=\frac14\int_{-1}^{1}\frac{s^2(1-z^2)}{1+s^2+2sz}\,dz.
 \quad} \tag{4}
$$

The integrand at the isolated indeterminate endpoint is immaterial. There is no independent-scattering approximation and isotropy of the ensemble is unnecessary. The estimate is a restriction on possible width. It is not a gap existence test by itself.

## Proof

Work on the fixed divergence-free magnetic subspace of unweighted $L^2$. The positive magnetic operator $B$ has form $\|\varepsilon^{-1/2}\mathrm{curl}\,u\|^2$, with trivial kernel on this subspace by Fourier transformation. Its spectrum misses $(a^2,b^2)$. In fact the first-order operator is an off-diagonal self-adjoint block pair with magnetic square $B$ on this subspace. The magnetic and electric blocks of its square have identical nonzero spectra by polar decomposition of the closed curl block, and the first-order spectrum is symmetric by changing the sign of one field.

For $\lambda>0$ outside $(a^2,b^2)$,
$\lambda+g^2/\lambda-2g\ge (b-a)^2$
by factoring $(\lambda-a^2)(\lambda-b^2)$. For $u=\mathrm{curl}\,P$ with $P$ smooth compactly supported the spectral theorem therefore gives

$$
 (b-a)^2\|u\|^2\le \int \varepsilon^{-1}|\mathrm{curl}\,u|^2
 + g^2 \|B^{-1/2}u\|^2-2g\|u\|^2.
$$

Let $\Pi$ project onto longitudinal fields, with Fourier symbol $\xi\xi^*/|\xi|^2$ off zero. For every square-integrable gradient field $v$ (including the closed gradient subspace), duality against $\mathrm{curl}\,h$ and weighted Cauchy–Schwarz give
$\|B^{-1/2}u\|^2\le\int\varepsilon|P-v|^2$.
Indeed $\langle u,h\rangle=\langle P-v,\mathrm{curl}\,h\rangle$ on the form domain, which also proves the inverse-form domain assertion. Choosing $v=\Pi(\varepsilon P)/e_+$ and expanding yields

$$
 \|B^{-1/2}u\|^2\le \int \varepsilon|P|^2-e_+^{-1}\|\Pi(\varepsilon P)\|^2.
 \tag{5}
$$

Take $P=R^{-3/2}f(x/R)p\exp(ikn\cdot x)$ with smooth compactly supported real $f$ of unit norm, $|n|=|p|=1$ and $p\perp n$. Then $\|u\|^2\to k^2$ and $\|\mathrm{curl}\,u\|^2\to k^4$. In expectation the first term on the right of (5) is $\bar e$. The squared projection splits in expectation into a nonnegative mean term and a covariance term. By inserting the covariance Fourier representation and Plancherel the latter is

$$
 \int d\mu(q)\int |\widehat f(\zeta)|^2
  \left|\Pi_{kn+q+\zeta/R}p\right|^2\,d\zeta
$$

using unitary Fourier transform for $f$. This identity follows first in the quadratic Fourier density of the compactly supported modulated field by Fubini, then by multiplication by the bounded projection. Average $n$ uniformly over the sphere and $p$ uniformly in its perpendicular unit circle. Dominated convergence applies since for each $q$ the cancellation $kn+q=0$ has direction measure zero. The average over $p$ gives
$|q|^2(1-z^2)/(2|kn+q|^2)$ with $z=n\cdot q/|q|$ for $q\ne0$, and zero for $q=0$. Averaging $z$ gives $G$. Divide the result by $k^2$ to get (4).

## Consequences and scope

* Dropping the integral, use $k_0^2=g\sqrt{\bar e/A}$. Then $(b-a)^2/g\le 2(\sqrt{A\bar e}-1)$. For high-phase fraction $f$ and binary values $e_-,e_+$, $A\bar e=1+f(1-f)(e_+-e_-)^2/(e_-e_+)$. This separates contrast and filling and is invariant under swapping the fractions. The maximum at $f=1/2$ gives $b/a\le\sqrt{e_+/e_-}$. Any bound $X$ on $(b-a)^2/g$ translates to $2(b-a)/(b+a)\le 2\sqrt{X/(4+X)}$.
* For a nonconstant ergodic dielectric the subtracted term at $k_0$ improves this estimate strictly. The centered field has no invariant part, hence no atom at zero. Pairing $z,-z$ in (4) gives $G(s)\ge s^2/[3(1+s^2)]$. There is also a sharper estimate near $s=1$. Directly $G(1)=1/4$. For $0<t<1$, dividing the numerator by the linear denominator and integrating gives

$$
 G(1/t)-\tfrac14=
 \frac{1-t^2}{8t^2}\left[1-\frac{1-t^2}{2t}
 \log\frac{1+t}{1-t}\right]\ge0 .
$$

Indeed half the logarithm is $\int_0^t (1-x^2)^{-1}\,dx\le t/(1-t^2)$. Since $G(s)=s^2G(1/s)$, we obtain $G(s)\ge\min(s^2,1)/4$ with equality at one. For a stealthy **material field** with $\mu(\{|q|<K_*\})=0$, $K_*>0$, subtract at least
$$
 \frac{g^2}{k_0^2 e_+}\mathrm{Var}(\varepsilon)\max\left\{\frac{K_*^2}{3(k_0^2+K_*^2)},\frac{\min(K_*^2/k_0^2,1)}4\right\}
$$
from the bound on $(b-a)^2$. A cutoff for an underlying point set does not automatically give this material cutoff. Suppression only as $q\to0$ gives no such fixed exclusion radius. The inequality constrains the upper envelope. It does not order the actual widths of different networks.
* A constant-phase ball of radius $R$ and permittivity $e$ admits a plane wave at the gap midpoint, multiplied by the first ball cutoff. Using two perpendicular unit polarizations with magnetic amplitude $\sqrt e$, the squared residual divided by mass is $2\pi^2/(3e R^2)$ by radial integration. Thus any such ball has $R\le 2\pi\sqrt{2/(3e)}/(b-a)$. For an ensemble use patches in the support, including limits. The more general weighted near-hole test is in the [earlier work](https://github.com/DTitovAI/physics-commons-research/blob/046cc818d95a4998936a6764ec22501726fc6808/pc-380/README.md).
* All these scalar restrictions leave the many-point geometry undetermined. The full patch criterion retains the information discarded by taking means, second moments and hole sizes.

## A dimensionless example

For $e_-=1$, $e_+=9$ and equal fractions we have $A=5/9$, $\bar e=5$, $\mathrm{Var}(\varepsilon)=16$, $k_0^2=3g$. The filling-only bound gives $(b-a)^2/g\le4/3$, hence relative width at most 1. If moreover the material spectrum excludes $|q|<\sqrt{3ab}$ around the origin after centering, the displayed deduction is at least $4g/27$. This gives $(b-a)^2/g\le32/27$, hence relative width at most $\sqrt{32/35}$. This illustration assumes the stated cutoff relative to the putative gap edges. It does not assert realization of an extremal gap.
