# A sharp test of the observer at infinity

This companion theorem concerns the **uncorrected fixed-observer** spectral measurement of [the index paper](proof.md), §§3–6, and so tests possible ways of choosing its observer. It does not assume the functional (O2).

## Theorem

On the large spheres of either asymptotic end in §6 write $R\sim r$, and let $M_0(r)$ be the original matrix in the aligned frame. Let $f_r$ be any sequence of smooth boosts of the measurement observer on these spheres with $\|f_r\|_\infty\le L<\infty$. No bound on derivatives of the boosts and no pointwise limiting boost are needed. Keep the asymptotic trial spinors as physical sections, with their components changed by the boost, and use the polar frame convention of §5. Write $\langle\cdot\rangle$ for round area average in the original angular identification, and $\xi$ for the unit position vector on the sphere. Define
$$
 D_f=\langle\cosh(f)I-\sinh(f)\,\xi\cdot\sigma\rangle .
$$
For either the signed or the residual-bounded prescription,
$$
 M_f(r)=D_f^{-1/2}M_0(r)D_f^{-1/2}+O_L(r^{-1}).                        \tag{O7}
$$
In particular
$$
 \det M_f(r)=\frac{\det M_0(r)}{\det D_f}+O_L(r^{-1}),\qquad
 \det D_f\ \ge\ 1+\frac23\langle f^2\rangle .                         \tag{O8}
$$
The coefficient $2/3$ cannot be increased. If $M_0(r)$ tends to a future timelike total four-momentum, then the following are equivalent:

1. The boosted measurement tends to the correct total mass.
2. $\langle f_r^2\rangle\to0$.
3. The boosted matrix tends to the correct total four-momentum in the stated axes.

For null or zero total momentum (2) still suffices, but equality of limiting masses then cannot force (2). For unbounded rapidities the uniform perturbation estimate is not asserted. Changing the external Lorentz coordinates of an already constructed four-vector is a separate operation.

## Proof by singular values and the Gram matrix

Let $T=RF$ in the indicated asymptotic observer and set $\varepsilon=1/r$. In the area-average Hilbert space the original pair of trials $U$ satisfies
$$
 U^\dagger U=I+O(\varepsilon),\qquad \|TU\|=O(\varepsilon),\qquad
 M_0=R\,U^\dagger T U+O(R\varepsilon^2).
$$
These estimates follow from §6. The two smallest singular values of $T$ are $O(\varepsilon)$ and the third is at least $1/2$ for sufficiently large $r$. With $G=\exp(-f\Gamma/2)$ one has the exact operator congruence $T_f=G^{-1}TG^{-1}$. This holds on $H^1$ for each smooth $f$ by cancellation of derivatives in the surface connection. In particular $\|G^{\pm1}\|\le e^{L/2}$ as operators on $L^2$.

The min–max formula for singular values from the quotient $\|Tu\|/\|u\|$ gives
$$
 e^{-L}s_j(T)\le s_j(T_f)\le e^L s_j(T).
$$
Indeed use $u\mapsto Gu$ as a bijection of the trial subspaces in $H^1$, and apply the two $L^2$ bounds separately to numerator and denominator. The bounds hold along the entire path of boosts $t f$, $0\le t\le1$. Thus the isolated pair stays indexed by the same slots throughout, by the common-gap continuation argument. It is always nearest zero and (5) is inactive. This part of the proof avoids all derivative bounds on $G$ uniform in $r$.

Write $P$ for the spectral projection onto that pair, $V=GU$ and $W=(I-P)V$. Since $T_f V=G^{-1}TU$, the gap gives $\|W\|=O_L(\varepsilon)$ and $\|T_f W\|=O_L(\varepsilon)$. Consequently
$$
 V^\dagger P T_f P V=U^\dagger T U+O_L(\varepsilon^2), \quad
 V^\dagger P V=U^\dagger G^2 U+O_L(\varepsilon^2)=D_f+O_L(\varepsilon).
$$
For the last equality replace the trials by the Cartesian constant pair, the measure by round average and $\Gamma$ by $\xi\cdot\sigma$ under the asymptotic identification. Each error is $O_L(\varepsilon)$ since $G^2=\cosh(f)I-\sinh(f)\Gamma$ is bounded. The spectrum of $D_f$ lies in $[e^{-L},e^L]$. The map taking the inverse square root on this interval is locally Lipschitz on positive matrices. Polar normalization on both sides of the form now gives (O7). The determinant formula follows since $M_0$ stays bounded.

## Sharp inequality and its equality test

Set $t=\langle\cosh f-1\rangle$ and $v=\langle\sinh(f)\xi\rangle$. Choose a unit vector $p$ along $v$, or any unit vector if $v=0$. Cauchy–Schwarz and $\langle(p\cdot\xi)^2\rangle=1/3$ give
$$
 |v|^2\le t\,\langle(\cosh f+1)(p\cdot\xi)^2\rangle\le t(t+2/3).
$$
Therefore
$$
 \det D_f=(1+t)^2-|v|^2\ge1+\tfrac43 t\ge1+\tfrac23\langle f^2\rangle .
$$
Equality in the final bound requires $f=0$ almost everywhere. For the small dipole $f=\delta \xi_3$, $t=\delta^2/6+O(\delta^4)$ and $v=(0,0,\delta/3)+O(\delta^3)$. Thus $\det D_f-1=2\delta^2/9+O(\delta^4)$ and $\langle f^2\rangle=\delta^2/3$. This proves sharpness, including for any fixed positive bound $L$.

A second derivation views $(\cosh(f),\sinh(f)\xi)$ as unit future vectors. The determinant is the two-point average of their Minkowski scalar products in the positive-time convention. The half-angle identity gives
$$
 \det D_f = \tfrac12\Big\langle\!\Big\langle
 (1-\xi\cdot\eta)\cosh(f(\xi)+f(\eta))+
 (1+\xi\cdot\eta)\cosh(f(\xi)-f(\eta))
 \Big\rangle\!\Big\rangle .
$$
Use $\cosh u\ge1+u^2/2$ in the two terms with nonnegative weights. The result is $1+\langle f^2\rangle-|\langle f\xi\rangle|^2$. The orthogonality of the three functions $\sqrt3\,\xi_i$ bounds the last square by $\langle f^2\rangle/3$. This also identifies the dipole as the least costly direction at quadratic order.

If the limiting mass is positive, equality of the two limiting masses forces $\det D_f\to1$ by (O8), hence (2). Conversely the uniform bound and (2) imply $D_f\to I$ by elementary bounds for the hyperbolic functions. Now (O7) gives (3), which implies (1). In particular, for any fixed nonzero constant rapidity $a$, $D_a=\cosh(a) I$ and the resulting matrix is scaled by $1/\cosh(a)$ in the limit. The same rescaling of energy and momentum would be impossible for an ordinary external Lorentz frame change with a timelike four-momentum.
