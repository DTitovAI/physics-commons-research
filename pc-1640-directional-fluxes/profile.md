# Uniform comparison of the cumulative directional fluxes

Proof of the frequency step in [the coupled solution](coupled.md), §4. Use complex Fourier series with probability volume on the circle. All estimates are uniform over the starting phases and time. This argument controls discontinuous frequency cutoffs, rather than only smooth tests.

For $0\le r\le R=\ell^{2/9}$ abbreviate (16) there as
$$
 f_r(y)=a(r,y)e^{-i\ell r\sin(y+\gamma(r))},\qquad
 a=\sqrt{2}\,r\cos(y+\gamma(r))\exp[-r^3\cos^2(y+\gamma(r))/3]g,
$$
where $|g|=1$ and $\|\partial_y g\|_\infty$ is uniformly bounded. Write $c(y)=\cos(y+\gamma(r))$, suppressing its dependence on $r$. The phase $\gamma(r)$ may change with age. No derivative in age is used here. By Gaussian integration near the two zeros of the cosine,
$$
 \int_0^\infty(1+r)\|a\|_2^2\,dr\le C,\qquad
 \int_0^R\|\partial_y a\|_2^2\,dr\le C(1+R^{3/2}).
$$
In the first bound one may extend the same formula for $a$ past $R$. For $r\ge1$ the squared norms are bounded by $C r^{-5/2}$ and $Cr^{1/2}$ respectively. Indeed the factor $r^2c^2$ times a Gaussian weighs at most a constant times $r^{-1}$ times a weaker Gaussian, whose spatial integral costs $r^{-3/2}$. Differentiating the amplitude costs at most $Cr$ times a weakened Gaussian. These bounds also apply with fixed translations of $y$.

Compare the two measures on the real axis
$$
 \mu=\int_0^R\sum_n |(f_r)_n|^2\delta_{n/\ell}\,dr,\qquad
 \rho=\int_0^R\int |a(r,y)|^2\delta_{-rc(y)}\,\frac{dy}{2\pi}\,dr.
$$
Their masses are equal and at most one. We construct a joint measure of mean squared displacement at most $C/\ell$, without normalizing these masses.

Take a smooth window $w$ supported within distance $\sigma=(\ell(1+r))^{-1/2}$ of the origin, with $\|w\|_2=1$, $\|w'\|_2\le C/\sigma$ by rescaling. At fixed $r$ give $(z,n)$ the measure $|\widehat{w(\cdot-z) f_r}(n)|^2\,dz/(2\pi)$. The $n$ marginal is the convolution of $|(f_r)_n|^2$ with $|\widehat w(n)|^2$ by integrating the cross terms in $z$. Thus it couples to the unwindowed frequency distribution at squared cost at most $C\|a\|_2^2/(\ell\sigma)^2$ on the rescaled axis. Its $z$ marginal is the convolution of $|a|^2$ with the reflected $|w|^2$. It couples $-rc(z)$ to $-rc(y)$ at cost at most $r^2\sigma^2\|a\|_2^2$.

For the joint measure itself the integral of $(n/\ell+rc(z))^2$ is the integrated squared norm of
$$
 (-i\ell^{-1}\partial_y+rc(z))[w(y-z)f_r(y)] .
$$
Expanding the derivative gives an upper bound
$$
 C\left[( (\ell\sigma)^{-2}+r^2\sigma^2)\|a\|_2^2+
              \ell^{-2}\|\partial_y a\|_2^2\right].
$$
Here the phase derivative cancels leaving $r(c(z)-c(y))$. Join the three couplings by conditional probabilities at the shared marginals. The squared distance is bounded by three times the sum of the three squared distances. Integrating in $r$ gives $C(\ell^{-1}+\ell^{-2}R^{3/2})\le C'/\ell$. The same conclusion follows by an independent conditional draw of the original frequency given $n$ and original position given $z$.

The target measure $\rho$ is dominated by its extension to all $r$. After folding by absolute value the latter has density
$$
 h_*(x)=\int_0^{2\pi}\frac{2x^2}{|\cos y|}
               \exp[-2x^3/(3|\cos y|)]\,\frac{dy}{2\pi},\quad x>0 .
$$
This is bounded uniformly by a constant times the integral of $|\cos y|^{-1/3}$, using the bounded maximum of $u^{2/3}e^{-2u/3}$ for $u\ge0$. Hence a threshold crossing under the coupling costs at most $C\delta+C/(\ell\delta^2)$ in mass. Indeed a crossing either starts within distance $\delta$ of the threshold on the target side or moves by more than $\delta$. Taking $\delta=\ell^{-1/3}$ and adding the omitted mass $\|a_R^{\rm env}\|_2^2=O(R^{-3/2})$ of the full law gives the claimed order. Here $a_R^{\rm env}=\exp(-R^3\cos^2 y/3)$ is the envelope in (14) of the coupled note.

The parallel frequency divided by $d_\parallel\ell$ is exactly $|n|/\ell$. For the perpendicular frequency divided by $d_\perp\ell$ the additional shift is bounded by $1/(d_\perp\ell)$ at every mode. The same bounded-density argument absorbs it. Thresholds may therefore vary with viscosity, including at edges of individual frequency bins. This proves (9). In particular the proof also covers $\lambda=0$ and the impulse of the one-way example, by setting $g=1$ and omitting the opposite component.
