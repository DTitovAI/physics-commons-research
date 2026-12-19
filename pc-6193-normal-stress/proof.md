# A criterion in momentum space for positive radial traction

Denis Titov · Independent researcher · [PC-6193](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6193)

## 1. Input and meaning

Use the spin-averaged, static, three-dimensional intrinsic stress, at rest with average momentum zero, in units with $\hbar=c=1$. Fix the microscopic energy-momentum tensor including all field and confining contributions and a prescription for contact terms. For a symmetric, conserved, rotationally covariant stress the convention here is
$$
 \widehat T_{ij}(q)=\frac{q_i q_j-\delta_{ij}|q|^2}{4M}\,D(-|q|^2),\qquad
 \widehat f(q)=\int e^{-iq\cdot x}f(x)\,d^3x.                     \tag{1}
$$
$M>0$ is the mass used to normalize the form factor. The scalar is defined by the actual static coefficient in (1). Any kinematic factor in another state normalization must be folded into that coefficient first. The trace measurement gives $D(-q^2)=-2M\,\mathrm{tr}\,\widehat T(q)/q^2$ for $q\ne0$ and continuity gives the value at zero. Equivalently these are first-order stress responses to sinusoidal spatial metric perturbations, with their overall normalization and sign fixed by (1). No positivity of a second variation of energy is assumed.

Assume real continuous, polynomially bounded $D(-s)$ for $s\ge0$. Fix $\tau>0$. Multiply (1) by $e^{-\tau |q|^2}$, corresponding to a spatial Gaussian of variance $2\tau$ per Cartesian coordinate on the **tensor**. Decompose
$$
 T^\tau_{ij}=(n_i n_j-\delta_{ij}/3)s_\tau+\delta_{ij} p_\tau,\qquad
 P_\tau=T^\tau_{rr}=p_\tau+2s_\tau/3,\quad n=x/|x|.
$$
Use the continuous value at zero. The condition concerns this normal traction only. A quantum bound state can be stable without obeying it.

## 2. Exact test

Put $K_\tau(s)=-e^{-\tau s}D(-s)$. The following are equivalent.

* $P_\tau(r)\ge0$ at every radius.
* For every finite set $v_1,\dots,v_N\in\mathbb R^5$ the matrix
$$
        [K_\tau(|v_i-v_j|^2)]_{i,j=1}^N \succeq 0 .             \tag{2}
$$

Require also $K_\tau(0)>0$ for positivity on a region of positive volume. Only scalar magnitudes of three-dimensional momentum transfers occur in (2). The five-dimensional vectors specify a pattern of sampling. In particular the test can disprove the continuum sign with finitely many values of the microscopic trace, without fitting a derivative or reconstructing a spatial profile.

**Proof.** Let $f_d$ be the inverse Fourier transform in $d$ dimensions of $D(-|q|^2)e^{-\tau|q|^2}$ with factor $(2\pi)^{-d}$. Equation (1) gives $T^\tau_{ij}=(\delta_{ij}\Delta-\partial_i\partial_j) f_3/(4M)$, hence $P_\tau=f_3'/(2Mr)$. In the three-dimensional radial integral the measure and angular average give $q^2dq/(2\pi^2)$ and $\sin z/z$, with $z=qr$. In five dimensions they give $q^4dq/(12\pi^3)$ and $\Omega_5(z)=3(\sin z-z\cos z)/z^3$ (integrate the first coordinate with density $3(1-u^2)/4$ on $[-1,1]$). Differentiating under the integral gives $f'_3/r=-2\pi f_5$. This is the familiar [radial Fourier recurrence](https://arxiv.org/abs/1112.5469). Consequently
$$
      P_\tau(|X|)=\frac{\pi}{M}\,\mathcal F_5^{-1}
             \left[K_\tau(|q|^2)\right]\!(X).                   \tag{3}
$$
By Bochner's theorem (2) makes the inverse a positive finite measure. Fourier inversion identifies its continuous density with $MP_\tau/\pi$. Conversely, if this density is nonnegative, integrate against $e^{-\epsilon |X|^2}$. On the Fourier side the integral tends to $K_\tau(0)$ by Gaussian approximation. Monotone convergence gives finite mass. Integrating a squared modulus of a finite sum of plane waves proves (2). Thus
$$
 -D(0)=\frac{8\pi M}{3}\int_0^\infty r^4 P_\tau(r)\,dr         \tag{4}
$$
under positivity, or for a signed integrable five-dimensional lift. This proves also the nontriviality clause. A vanishing diagonal in (2) forces an identically zero kernel.

At zero resolution the same proof works if $\int_0^\infty(1+q^4)|D(-q^2)|\,dq<\infty$. More generally define the unsmoothed lift by the tempered inverse in (3). The test at $\tau=0$ is equivalent to positivity of this measure, or to passing along any sequence $\tau\downarrow0$ by finite-matrix limits and Gaussian convolution. For a regular static profile one can use this directly. For instance if $P_0$ is bounded, compactly supported and piecewise continuous, with conserved stress and no additional contact terms, define $f_3(r)=-2M\int_r^\infty uP_0(u)\,du$. Its stress has the specified radial traction and tangential traction $P_0+rP'_0/2$ by conservation. Integrating the five-dimensional function $-M P_0/\pi$ over two coordinates gives exactly this $f_3$. Fourier restriction to three coordinates proves (3) without any smoothness at a surface. If the lift has singular parts, a statement about ordinary positive volume requires a density check. At positive resolution no such qualification is needed.

## 3. Quantitative uses

* A negative quadratic form for coefficients $c_i$ is decisive even with entrywise absolute errors $\epsilon_{ij}$ if the measured value plus $\sum_{ij}|c_i c_j|\epsilon_{ij}$ is negative. A two-point test gives $\tau\ge s^{-1}\log(|D(-s)|/[-D(0)])$ where the logarithm exists and $D(0)<0$. These finite tests are necessary. Passing a finite sample does not certify a general function.
* Once (2) holds it holds at every coarser resolution, by the positive five-dimensional heat kernel. Thus the set of passing resolutions can have a sharp lower endpoint or be empty. Direct scalar averaging of $P_0$ in three dimensions would implement a different operation.
* Here is a one-number test with a prior on the microscopic stress. Suppose the unsmoothed inverse of $K_0$ is a finite signed radial measure $\mu$ in five dimensions, nonpositive for $r<R$ and nonnegative for $r>R$. Shell mass at $R$ can have either sign. For $\tau>0$ the test is exactly
$$
       \int_0^\infty q^4 K_\tau(q^2)\,dq\ \ge0 .              \tag{5}
$$
Indeed, this tests the sign at the origin by (3). At radius $x$, remove the positive factor $(4\pi\tau)^{-5/2}e^{-x^2/(4\tau)}$ from the convolution. What remains is the integral of $e^{-r^2/(4\tau)}$ against $\mu$ with the extra weight $\Omega_5(ixr/(2\tau))$. This angular average of a hyperbolic cosine is increasing in $r$. Replacing it by its value at $R$ gives a lower bound. In particular positive total mass then guarantees eventual positivity by bounded convergence at the origin.
* For an explicit microscopic sufficient condition in momentum space, suppose $K_0(s)=\int e^{-as}\,d\nu(a)$, with finite signed weights on $a\ge0$ that change sign once from negative to positive as $a$ increases. It suffices and is necessary that $\int(a+\tau)^{-5/2}\,d\nu(a)\ge0$. The radial inverse is a mixture of these coefficients times $(4\pi)^{-5/2}e^{-r^2/[4(a+\tau)]}$. The exponential increases with $a$, giving the same one-crossing argument. The two one-crossing hypotheses are separate options.

## 4. Sharp failure tests

Take $K_0(s)=(1-bs)e^{-as}$ with $a,b>0$. At resolution $\tau$, its inverse in dimension $d$ is the positive heat kernel at $A=a+\tau$ times
$$
           1-\frac{db}{2A}+\frac{b|X|^2}{4A^2}.
$$
Thus three-dimensional positive definiteness already holds at $A=2b$, although the normal stress is then negative near zero. The actual threshold is $A=5b/2$. For $b=1,A=2$, take the Cartesian grid $\{0,0.73,1.46,2.19,2.92\}^5$ and all coefficients one. With $L_j=\sum_{a',b'=0}^4 [0.73^2(a'-b')^2]^j e^{-2(0.73)^2(a'-b')^2}$ the quadratic form is $L_0^5(1-5L_1/L_0)<0$ (ratio greater than 1.05). 

Even $D(-s)<0$ everywhere is insufficient. For $K_0=(1+bs)e^{-as}$ the polynomial factor has the opposite correction and is negative sufficiently far out at every finite resolution. These examples define smooth, conserved stress tensors through (1). No assertion of a microscopic quantum realization of these examples is made.

The [two microscopic tests](models.md) use the same test (2) with different total tensors.
