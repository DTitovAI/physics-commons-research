# A uniform small-mass bound for coherent relative entropy in a double cone

Denis Titov · PC-91745, part (b)

## 1. Result and conventions

For fixed smooth compactly supported real Cauchy data in the open ball in three spatial dimensions, we obtain

$$
 S_m(\phi,\pi)\le (1+C(mR)^2\log(e/(mR))) S_0(\phi,\pi),
 \qquad 0<mR\le1 .
$$

The constant is absolute. In particular the support may approach the boundary, and there is no angular or radial frequency cutoff. The statement asks for either part. This answers (b) only. Monotonicity between two positive masses is left open. No lower bound beyond positivity is used.

Rescale spacetime by $R$ and the scalar field by its canonical dimension, taking data to $R\phi(R\cdot),R^2\pi(R\cdot)$. The vacuum two-point functions transform by the same change with mass $mR$, giving isomorphic state pairs. Henceforth $R=1$, $0<m\le1$, $w(t)=(1-t^2)/2$ on $I=(-1,1)$, and the Fourier transform is unitary with negative sign in the exponent. Write $\langle y\rangle=1+|y|$. All implicit constants below are independent of angular index $l$, mass and packet unless explicitly qualified. Norms of inverse quadratic forms mean

$$
 Q^{-1}[d]=\sup_f(2\operatorname{Re}d(f)-Q[f]).
$$

The strategy is to use all the angular derivatives at the spatial center, smeared in time. A radial integral changes the mass in the classical signal. In the covariance the mass instead removes spectral weight. We estimate the resulting inverse forms before and after a split in the *resolvent parameter*. A shift of physical frequency on the tail is estimated **after integration** there. Estimating that shift by absolute size on the whole integral would lose a power of the mass.

## 2. Equivalence to central signals

Use real orthonormal spherical harmonics. For a regular solution write $u_l(t,r)$ for a harmonic coefficient, suppressing its multiplicity index. Use its central jet $d_l(t)=\lim_{r\to0}r^{-l}u_l(t,r)$ as a signal. The analogous linear observable is smeared with $f\in C_c^\infty(I)$. The vacuum spectral form, in one of the two complex conjugate Fourier conventions, is
$$
 c_l Q_{m,+}[f],\qquad Q_{m,\pm}[f]=
 \int_m^\infty (\omega^2-m^2)^{l+1/2}|\widehat f(\pm\omega)|^2\,d\omega.
$$
Indeed the solid harmonic derivative has multiplier proportional to $p^lY_l$ and the radial measure is proportional to $p^2dp/\sqrt{p^2+m^2}$. The constant $c_l>0$ includes the jet normalization, is independent of $m$, and cancels in each comparison. Different harmonics are orthogonal. Time smearing makes the jets legitimate one-particle vectors, approximated by spatial derivatives of shrinking mollifiers inside the double cone by dominated convergence.

Here is the reverse inclusion, and the change of signal needed below. On regular radial functions put
$$
 K h(r)=r^{-l-1}\int_0^r y^{l+2}h(y)\,dy,\quad
 \Delta_l=\partial_r^2+2r^{-1}\partial_r-l(l+1)r^{-2}.
$$
Then $[\Delta_l,K]=2I$ by differentiation. Equivalently on powers $r^{l+2n}$ the coefficients of $\Delta_l K$ and $K\Delta_l$ are $2n+2$ and $2n$. The representation $Kh=r^2\int_0^1 v^{l+2}h(rv)\,dv$ gives convergence of the exponential series in all finite smooth norms on compact radial intervals. Thus
$$
 (\Delta_l-m^2)e^{m^2K/2}=e^{m^2K/2}\Delta_l.
$$
Both exponentials preserve the leading jet. They act at each time, commute with time derivatives and use only smaller radii, so they act locally on the open diamond. A massless regular wave with central jet $d$ has coefficient
$$
 r^l\frac{\int_{-1}^1(1-v^2)^l d(t+rv)\,dv}{\int_{-1}^1(1-v^2)^l\,dv}.
$$
This follows for plane waves by the spherical Bessel integral (or by expanding the exponential and integrating each power). More generally the regular equation for $r^{-l}u_l$ is the radial wave equation in dimension $2l+3$. The same formula follows from the radial Fourier representation for smooth compact initial data, and by finite propagation on any smaller diamond for local data. Applying it to $e^{-m^2K/2}u_l$ and then applying $e^{m^2K/2}$ reconstructs the massive wave from the same jet using times between $t-r$ and $t+r$.

In particular this identity holds on each massive plane wave. Smearing a single harmonic in spacetime in the diamond gives a smooth central time test supported in a compact subinterval of $I$ by the formula, since the time derivatives can fall on the spacetime test. The identity of plane-wave coefficients gives equality of one-particle vectors. Finite angular projections converge by orthogonality. Strong continuity of Weyl operators now gives equality of the generated von Neumann algebras. The signal of massive data equals the massless signal of the data
$$
 (\widetilde\phi_l,\widetilde\pi_l)=
 (e^{-m^2K/2}\phi_l,e^{-m^2K/2}\pi_l).
$$
These transformed data need only be specified on the ball.

### The energy cost of changing the data

Use the massless ball formula of [Longo and Morsella](https://arxiv.org/abs/2012.00565), in the normalization of the question. Per harmonic, after removing the common factor $\pi_{\rm circ}$, its squared norm is
$$
 \int_0^1 \big[w(r)(r^2|\pi_l|^2+r^2|\phi_l'|^2+l(l+1)|\phi_l|^2)+r^2|\phi_l|^2\big]\,dr .
$$
$K$ acts boundedly on each data component with uniform bound. For momentum,
$|rKh|\le\int_0^r y|yh(y)|\,dy$, so Cauchy-Schwarz uses only $\int_0^1 w(r)\int_0^r y^2/w(y)\,dy\,dr<\infty$. For the field, the kernel mapping $yh(y)$ to $Kh(r)$ is $(y/r)^{l+1}$ for $y<r$. Its row and column integrals are bounded by $C/(l+1)$ (at $l=0$ use $y\log(1/y)$). Thus $(l+1)\|Kh\|_2\le C\|rh\|_2$ and $r(Kh)'=r^2h-(l+1)Kh$ finishes the estimate.

Consequently the transformed massless entropy is at most $e^{Cm^2}S_0$ in the sense needed for the signal. To see this without assuming any boundary formula for data touching the sphere, use the estimate separately in each harmonic. Cut off the transformed data near $r=1$ by a cutoff rising from 0 to 1 on $\epsilon^2<1-r<\epsilon$, linear in $\log(1-r)$ with smoothed ends. The added squared gradient cost is $O(1/|\log\epsilon|)$ for fixed smooth data. The signals agree on every fixed compact time subinterval eventually. The inverse-form formula below and Fatou give the asserted upper bound in the limit. We may therefore compare the two covariances on the **same** signal.

## 3. Entropy as an inverse-form integral

For the real signal on the test space of one harmonic, its entropy is
$$
 \frac{2\pi}{c_l}\int_0^\infty \frac{\rho}{1+\rho}
 Q_{m,L}^{-1}[d]\,dL,\qquad
 \rho=e^{-2\pi L},\qquad Q_{m,L}=Q_{m,+}+\rho Q_{m,-}.
 \tag{1}
$$
Complex tests are used in the inverse. Indeed for symmetric vacuum covariance $C$ and commutator $i\sigma$, the equal-covariance Gaussian displacement formula is
$\frac12\int_0^1(C+i\tau\sigma/2)^{-1}[d]\,d\tau$.
In finite dimension this follows by symplectic diagonalization. An oscillator with covariance $\nu I$ gives the factor $\frac12\int_0^1\nu/(\nu^2-\tau^2/4)\,d\tau=\frac12\log((\nu+1/2)/(\nu-1/2))$ multiplying the squared displacement, just the change in its thermal quadratic Hamiltonian. A pure mode is interpreted by a limit. Finite real test spaces may be taken symplectic by enlarging them in the local real space, whose symplectic form is nondegenerate by the compact Cauchy data representation. Equivalently a degenerate finite Gaussian restriction splits into classical Gaussian variables and canonical pairs after subtracting the linear regression on the center, giving the same formula with the classical term $\frac12 C_{\rm cl}^{-1}[d_{\rm cl}]$.

Take increasing spans of a countable test-dense family. Increasing-algebra convergence of relative entropy ([Bostelmann, Cadamuro and Del Vecchio, Lemma A.1](https://doi.org/10.1007/s00220-021-04249-x)) and monotone convergence of the variational inverses give the formula. It adds over harmonics by the block structure. As the test spaces increase, their union is dense for the forms at fixed $0\le\tau<1$ and for the displacement pairing by approximation with compact smooth tests. The two endpoint forms are $c_l Q_{m,\pm}$ in either order, with identical inverses on real signals under conjugation. Put $\rho=(1-\tau)/(1+\tau)$ to get (1).

## 4. Interval coordinates and the tail multiplier

Let $t=x(s)=\tanh(s/2)$, $b(s)=x'(s)=w(x(s))$. Write $f(x(s))=b(s)^l F(s)$ and
$$
 P_l(k)=\prod_{j=1}^l(k^2+j^2),\qquad
 q_+(k)=\frac{k}{1-e^{-2\pi k}},\qquad q_L(k)=q_+(k)+\rho q_+(-k).
$$
The empty product is one. At mass zero,
$$
 Q_{0,L}[f]=\int q_L(k)P_l(k)|\widehat F(k)|^2\,dk. \tag{2}
$$
For clarity, the positive-frequency kernel in time is $(-1)^{l+1}(2l+1)!/(2\pi(t-u+i0)^{2l+2})$. Since $x(s)-x(v)=2\sqrt{b(s)b(v)}\sinh((s-v)/2)$, pullback with both test factors and Jacobians gives the same kernel with $t-u$ replaced by $2\sinh((s-v+i0)/2)$. This boundary-value rule follows by shifting the two arguments into opposite half planes. For $l=0$ the transform follows by summing the double poles spaced by $2\pi i$ (for $k>0$ close downwards including the displaced pole at zero, for $k<0$ close upwards). Each further kernel is $(-\partial_s^2+l^2)$ applied to the preceding one by differentiation. This proves (2) including normalization.

Represent the signal in the variable $P_l^{1/2}\widehat F$ by $a(k)$ with the $L^2$ pairing. For smooth signals this is the transform of $b^{l+1}d(x(s))$ divided by $\sqrt{P_l}$. For fixed $L$ the form domain in these coordinates is the completion of compact smooth tests, since the weight in (2) is equivalent to a Sobolev weight. Use the normalized measure $d\lambda=\rho\,dL/(1+\rho)$. Then
$$
 H_T(k)=\int_T^\infty\frac{d\lambda}{q_L(k)}
 =\int_0^1\frac{dv}{1+\exp(2\pi(T+vk))}.
 \tag{3}
$$
Indeed integration in $\rho$ gives $\log((1+e^{-2\pi(T+k)})/(1+e^{-2\pi T}))/(-2\pi k)$, extended at zero. In particular $H_0(k)+H_0(-k)=1$. For real signals, (1) at $m=0$ is $\pi\|a\|_2^2/c_l$.

We will use the following estimates with $p=\sqrt{P_l}$ and $D=-i\partial_s$.
* $|\partial_k\log p(k)|\le\min(\pi/2,l/|k|)$ by the decreasing-sum integral bound. Hence $p(k)/p(h)\le e^{\pi|k-h|/2}$.
* $\|f^{(l)}\|_{L^2(I)}\le C\|p\widehat F\|_2$. In fact with $g=b^{1/2}F$ the exact squared norm is $\int\prod_{j=1}^l(k^2+(j-1/2)^2)|\widehat g(k)|^2\,dk$. To check it, integrate by parts and use $b^{l+1/2}\partial_t^{2l}(b^{l-1/2}g)=\prod_{j=1}^{2l}(\partial_s+l+1/2-j)g$. This identity follows by setting $y=e^s$, $x=(y-1)/(y+1)$ and using $\partial_t=(1+y)^2\partial_y/2$ and the identity
$( (1+y)^2\partial_y)^n [(1+y)^{1-n}h]=(1+y)^{1+n}\partial_y^n h$.
The latter follows by checking on powers of $1+y$ and hence on arbitrary jets of order $n$. The half-integer product is at most $P_l$. Multiplication by $b^{1/2}$ costs a bounded factor in the $p$ norm by the first estimate and its Fourier kernel $O(e^{-\pi|k-h|})$.
* The multiplier by $x(s)$ conjugated as $X=p(D)^{-1}x p(D)$ is bounded on $L^2$ uniformly. The ordinary Fourier convolution kernel of $x$ is a constant times $\operatorname{pv}1/\sinh(\pi(k-h))$ by transforming $x'=b$. Subtracting the unconjugated operator removes the pole by the first estimate and leaves an integrable majorant. We identify Fourier and physical representations by the unitary transform throughout.

For $T\ge1$ we claim
$$
 \|H_T X-X^*H_T\|\le C(l+1)/T. \tag{4}
$$
By (3), $0\le H_T\le1$, $\|H_T'\|_\infty\le C/T$ (split at $k=-T/2$, changing variables $T+vk$ on the left). For $k\ge-T/2$ we have $H_T\le e^{-\pi T}$. The kernel of the left side has, besides the convolution kernel of $x$, the factor
$H_T(k)p(h)/p(k)-H_T(h)p(k)/p(h)$.
For $|k-h|\ge T/4$ the integral is exponentially small by the ratio bound. Otherwise the difference of the $H_T$ values costs $C|k-h|/T$. For the remaining ratio difference use $|\partial\log p|\le4l/T$ if either frequency is below $-T/2$, and the exponential smallness of both $H_T$ values otherwise. The resulting bound is integrable in the difference with norm $C(l+1)/T$, proving (4). Differentiating the quadratic form along $e^{i\theta X}$ now gives
$$
 \langle e^{imX}a,H_T e^{imX}a\rangle
 \le \langle a,H_T a\rangle+C m(l+1)T^{-1}\|a\|^2 . \tag{5}
$$

### High values of L

Set $g(t)=e^{-imt}f(t)$, so $\widehat g(\omega)=\widehat f(\omega+m)$. The positive part of the massive form dominates $Q_{0,+}[g]$ because $\omega^2-m^2\ge(\omega-m)^2$ for $\omega\ge m$. In the negative part, in the frequency variable $y$ of $g$ on the negative branch, the massless density is $y^{2l+1}$, and the massive density dominates $(y-2m)_+^{2l+1}$. Thus
$$
 Q_{m,L}[f]\ge Q_{0,L}[g]-2(2l+1)m\rho\|g^{(l)}\|_2^2
 \ge (1-Cm(l+1)/(1+L)) Q_{0,L}[g]. \tag{6}
$$
Here $q_L(k)\gtrsim\rho(1+L)$ follows by considering $k\ge0$, $-L\le k<0$ and $k<-L$ in (2). Changing the test to $g$ multiplies its signal by $e^{-imx}$ in the dual pairing, hence replaces $a$ by $e^{-imX}a$ (the sign is immaterial in (5)). For $Cm(l+1)/T\le1/2$ the integrated inverse on $L\ge T$ is therefore at most
$$
 \langle a,H_Ta\rangle+C' m(l+1)T^{-1}\|a\|^2. \tag{7}
$$
For the change of measure in (1), $d\tau=4\pi\rho\,dL/(1+\rho)^2$ and the convex combination of endpoint forms equals $c_l Q_{m,L}/(1+\rho)$. As a normalization check, $l=0$ with unit-normalized constant harmonic gives $c_0=2$ by the plane-wave integral. A constant initial momentum coefficient one in the ball gives the massless jet $t$ and $\|a\|^2=\int_{-1}^1 b(s(t))t^2\,dt=2/15$. The entropy $\pi/15$ agrees with the energy formula on radial cutoffs in the limit.

This comparison retains the whole angular test space. Dropping moment conditions after differentiating a test would not by itself give (7).

## 5. Low values of L

Let $E_L=Q_{0,L}-Q_{m,L}\ge0$. If $E_L\le Q_{0,L}/2$, then
$$
 0\le Q_{m,L}^{-1}[d]-Q_{0,L}^{-1}[d]\le2E_L[f_L],
 \qquad \widehat F_L=a/(p q_L). \tag{8}
$$
Indeed the loss in the $Q_{0,L}$ Hilbert space is a positive contraction $B$ of norm at most $1/2$, and $(I-B)^{-1}-I\le2B$. $F_L$ corresponds to the massless maximizing test in the completion. The following estimates separate the norm needed for (8) from the integrated loss on this particular test.

### Angular modes l at least one

In physical frequency the pointwise loss of density is bounded by $(l+1)m^2\omega^{2l-1}$, by the tangent bound on $(1-z)^{l+1/2}$ for $0\le z\le1$ and directly below threshold. Apply (2) with index $l-1$ to the same $f$, so the new interval test is $b F$. This gives
$$
 E_L[f]\le (l+1)m^2\|A_L(\sqrt{q_L}p\widehat F)\|_2^2 ,
$$
where the integral kernel of $A_L$ is
$$
 A_L(k,h)=\frac{\widehat b(k-h)}{\sqrt{2\pi}}
 \sqrt{\frac{q_L(k)}{q_L(h)}}\,
 \frac{\sqrt{P_{l-1}(k)}}{\sqrt{P_l(h)}} .
$$
We prove the uniform estimates
$$
 \|A_L\|\lesssim (1+L/l)/l,\qquad
 \int_0^\infty \| A_L(a/\sqrt{q_L})\|^2\,d\lambda
 \lesssim l^{-2}\|a\|^2. \tag{9}
$$

Here are details of the kernel bounds. With $d_*=|k-h|$ and $z(y)=\min(L,(-y)_+)$,
$$
 q_L(y)\asymp \langle y\rangle e^{-2\pi z(y)},\qquad
 |\widehat b(k-h)|\lesssim(1+d_*)e^{-\pi d_*}.
$$
If $h\ge0$ or $k\le h$, there is no exponential gain in the $q$ ratio. The first estimate of Section 4, applied to $\sqrt{P_{l-1}}$, and $\sqrt{h^2+l^2}\ge l$ give the bound $C e^{-c d_*}/l$. This bound also works if $h=-u<0$ and $k>u$ because the net exponent before using the product is at most $-\pi k$ and the product ratio costs at most $e^{\pi(k-u)/2}$.

On the remaining region $h=-u<0$, $-u<k\le u$, the product decreases. More precisely
$$
 \sqrt{P_{l-1}(k)/P_{l-1}(u)}
 \ \lesssim\ \exp\left(-c\frac{l}{l+u}(u-|k|)\right).
$$
For $l\ge2,u\ge1$ take logarithms using $\log(1-z)\le-z$ in the first $\min(l-1,\lfloor u\rfloor)$ factors. Each contributes at most $-(u-|k|)/(4u)$. For $l=1$ or $u<1$ a fixed prefactor suffices. If $k>0$ there is an extra factor $e^{-\pi k}$ from the exponential in the kernel, so $u-|k|$ can be replaced by $d_*=u+k$ with a smaller $c$. For $k< -L$ there is no gain from $q_L$ and we use the first, exponentially decaying bound instead. For $k\ge-L$ the exponential also supplies $e^{-\pi(u-L)_+}$. Thus besides the integrable kernel $Ce^{-c d_*}/l$, the only majorant needed is
$$
 C\,{\bf1}_{h=-u<0}
 e^{-\pi(u-L)_+}
 \frac{1+d_*}{l+u}\exp\left(-c\frac{l\,d_*}{l+u}\right). \tag{10}
$$
For $u\le 2(L+1)$ absorb $1+d_*$ into half of the exponential to bound this by $(C/l)e^{-c' l d_* /(l+L)}$. For $u>2(L+1)$ in the indicated region $d_*\le2u$ and the first exponential gives the integrable bound. Young's inequality proves the norm estimate.

For the integrated estimate the first kernel costs $C/l$ in norm, using (3). In (10) the column norm with the first exponential removed is at most $C\sqrt{1+u}/l$ by integrating $(1+d_*)^2 e^{-2cld_* /(l+u)}/(l+u)^2$. But
$$
 e^{-\pi(u-L)_+}\frac{e^{-\pi L}}{\sqrt{q_L(-u)}}
 \lesssim \frac{e^{-\pi|L-u|}}{\sqrt{1+u}} .
$$
Minkowski in $k$ followed by Young in $L$ now gives the second assertion of (9). It has no growth in the upper limit of integration.

It follows that $E_L\le C m^2(1+L/l)^2 Q_{0,L}/l$, and $\int E_L[f_L]\,d\lambda\le C m^2\|a\|^2/l$.

### The zero angular mode

Write $M=\log(e/m)$. The loss density on the positive line is at most $\min(\omega,m^2/\omega)$, with integral at most $C m^2M$ on $(0,1)$. Above 1 the loss costs at most $m^2$ times the unperturbed form. For the low physical frequencies on the negative line use $\rho\sup|\widehat f|^2\lesssim\rho\|F\|_2^2\lesssim Q_{0,L}[f]$. We need the one-sided bound
$$
 \sup_{0\le\omega\le1}|\widehat f(\omega)|
 \lesssim Q_{0,L}[f]^{1/2}
 +\int_0^\infty(1+u)e^{-\pi u}|\widehat F(-u)|\,du. \tag{11}
$$
Indeed the kernel from $h$ to $\omega$ is proportional to
$\int_{\mathbb R}b(s)e^{ihs-i\omega x(s)}\,ds$.
For $h\ge0$ use the $L^2$ norm of $b$ and $q_L(h)\gtrsim1$. For $h=-u$ move the contour to $\operatorname{Im}s=-\pi+1/(1+u)$. There are no poles crossed, and $\operatorname{Im}x(s)\le0$ there. The modulus from $e^{-i\omega x(s)}$ is at most one. The integral of $|b|$ along that line is $O(1+u)$ by its double pole, while the other exponential gives at most $e\,e^{-\pi u}$. This proves (11).

Cauchy-Schwarz in (11) costs $C(1+L)$ times the form norm since $\int_0^\infty (1+u)^2 e^{-2\pi u}/q_L(-u)\,du\lesssim(1+L)^2$. For the optimizing test, multiply (11) by $e^{-\pi L}$. The second term is then bounded by $C\int_0^\infty e^{-\pi|u-L|}|a(-u)|\,du$ since $\widehat F_L=a/q_L$. As above, this has bounded $L^2(dL)$ norm, and (3) treats the first term. Therefore
$$
 E_L\le C m^2M(1+L)^2 Q_{0,L},\qquad
 \int_0^\infty E_L[f_L]\,d\lambda\lesssim m^2M\|a\|^2. \tag{12}
$$
All the form estimates extend from compact tests by (2).

## 6. Combining the regimes

For sufficiently small $m$ take
$$
 T=\frac{\delta(l+1)}{m\sqrt M}
$$
with a sufficiently small absolute $\delta>0$. By (9)–(12) the hypothesis of (8) holds throughout $0\le L\le T$ uniformly, and the integrated excess there is at most $C m^2 M\|a\|^2$. Also $T\ge1$ and (7) applies after reducing the absolute small-mass cutoff if necessary. The tail excess is at most $C m^2\sqrt M\,\|a\|^2$. Adding, the massless term is exactly the integral over the full range, equal to $\|a\|^2/2$ for a real signal.

For completeness we give a uniform bound up to $m=1$. Take $T=B(l+1)$ with a sufficiently large fixed $B$ in (7). Below $T$, (9) gives the hypothesis of (8) for all sufficiently large $l$ uniformly in $m\le1$. For the remaining finite set of $l$, $L$ is bounded and $\rho$ is bounded away from zero. In physical frequencies $|\omega|\ge2$ the retained weight is at least $(3/4)^{l+1/2}|\omega|^{2l+1}$ apart from the factor $\rho$. On time tests supported in $I$, the unweighted squared norm on $[-2,2]$ is bounded by a constant times the one outside. Indeed the time restriction of the band projection back to $I$ is compact with norm strictly less than one, since equality would give a nonzero compactly supported band-limited function. The weighted norm inside is thus controlled by the weighted norm outside. This gives $Q_{m,L}\gtrsim Q_{0,L}$ with a fixed constant in these finitely many cases. Integration gives the desired bounded factor, which can be absorbed into $1+C m^2M$ on the remaining compact mass interval.

Restoring $2\pi/c_l$, we have compared the massive entropy to the massless one on its transformed signal with factor $1+C m^2M$. Section 2 costs at most $e^{C'm^2}$, absorbed by increasing the absolute constant. Sum the nonnegative terms over all harmonics and undo the scaling. This proves the claimed estimate.

## Scope and provenance

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91745) and [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/20426) distinguish fixed Cauchy data from a fixed spacetime test and already discuss a formal logarithmic correction. We claim the uniform upper estimate, without using the proposer's unpublished bounds or claiming the exact leading coefficient. [Bostelmann, Cadamuro and Minz](https://arxiv.org/abs/2209.04681) study mass dependence of the double-cone modular operator. The computation here uses the CCR convergence fact and the massless energy theorem cited above. The attached checks illustrate algebraic identities. Uniformity and the continuum limit rely on the proof.

