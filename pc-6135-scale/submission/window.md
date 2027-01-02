# An interval certificate for a local change of arbitrary sign

This is the quantitative lemma used in [the direct-space theorem](robust.md). The kernel comparison here is new. The interpolation machinery is reused from the [pinned certificate, #12139, Part II](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/certificate.md). The sources of the Gaussian method are given in [the main comparison](proof.md) and [the audit](audit.md).

## 1. Statement

Use triangular squared norms $n=|z|^2$ with multiplicities and unit spacing, $s$ for a continuous squared distance, and
$$
 Q_t=\tfrac16\sum_z' n e^{-t(n-1)},\qquad
 \psi_t(s)=\frac{e^{-t(s-1)}}{t Q_t},\qquad
 \sum_z' n\psi_t'(n)=-6 .
$$
Let $g$ be smooth for $s>0$, zero at and beyond $7/4$, with
$$
 |g|\le3/20,\qquad |g'|\le1/2,\qquad g''\ge-6.
$$
Write $a=g(1)$, $b=g'(1)$. Then
$$
 J(s)=8\psi_8(s)+(b-8)\psi_4(s)+g(s)
$$
has nonnegative excess for every finite set at unit triangular spacing. Here the pair energy uses $J(|x_i-x_j|^2)$. The value and force at contact are both allowed to change.

## 2. Four extreme lower bounds

Put $y=s-1$. Replace $g$ from below by
$$
 j_{a,b}(s)=
 \begin{cases}
 a+by-3y^2 &0<s\le19/16,\\
 a-y/2 &19/16<s\le11/8,\\
 -3/20 &11/8<s\le7/4,\\
 0 &s>7/4.
 \end{cases}
$$
These are respectively Taylor's lower estimate, the slope bound, the value bound and the support restriction. Both one-sided limits are tested at each break. This minorization leaves every lattice value unchanged, since the only positive norm in the support is 1. It preserves the derivative there too. We need the comparison for
$$
 W(s)=h e^{-8y}+k e^{-4y}+j_{a,b}(s),\qquad h=1/Q_8,\qquad k=(b-8)/(4Q_4).
$$
The desired inequality is affine in $(a,b)$ before comparison and the four corners $(\pm3/20,\pm1/2)$ suffice. The piecewise target need not be continuous between contacts. In particular, no Fourier transform of this target is taken.

## 3. Why the certificate suffices

Set $\rho=\sqrt3/2$. Use the radial Fourier transform $\mathcal T$ in the convention of [Part I, §3](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/proof.md), acting on functions of $\rho |x|^2$ by the planar transform with phase $-2\pi i x\cdot\xi$. The lattice $\Lambda/\sqrt\rho$ has covolume one and is isometric to its dual. The comparison constructs a real radial Schwartz profile $\Phi$ with
$$
 W(s)-\Phi(s)\ge0\quad(s>0),\qquad \mathcal T\Phi(s)\ge0\quad(s\ge0).
$$
At every positive lattice norm the jets of $\Phi$ are those of $W$ through order one, and the jets of $\mathcal T\Phi$ vanish. The pressure of $W$ is exactly zero, since $-48-6(b-8)+6b=0$. Applying Poisson summation to $\Phi(\lambda s)$ at $\lambda=1$ and differentiating gives
$$
 \Phi(0)+\sum_z' W(n)=\mathcal T\Phi(0),\qquad
 \sum_z'n W'(n)=-\mathcal T\Phi(0).
$$
Thus $\mathcal T\Phi(0)=0$. For arbitrary distinct points $x_i$, taking the Fourier sum on the points $x_i/\sqrt\rho$ gives $\sum_{i,j}\Phi(|x_i-x_j|^2)\ge0$. The diagonal contribution cancels the lattice reference. This proves the assertion for each $W$, hence for $J$. The discontinuities of $j$ never enter Poisson summation.

## 4. What is computed and what follows analytically

[window.py](window.py) imports the [exact pinned implementation](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/verify.py) after checking its SHA-256 digest. Here we specify the changes needed to apply Part II to these four targets. Its earlier positivity verdict alone would not imply this lemma.

1. Use the same interpolation nodes, double zeros, direct and transformed bases, pins at the origin, inverse bounds, infinite tail correction and interval tables as in Part II §§2–5. The prescribed real jets are $h+k+a,-8h-4k+b$ at 1 and $x+z,-8x-4z$ in weighted form at $n=3,\ldots,21$ on the listed nodes, with $x=h e^{\tau n-8(n-1)}$, $z=k e^{\tau n-4(n-1)}$. The Fourier target jets are zero. The helper computing $Q_t$ uses the old lattice sums with the same remainder, at $t=4,8$. The code checks the input, pin and coefficient bounds with [norm_ok](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/verify.py#L308-L320). In particular the weighted slow amplitudes have absolute values between .030 and .100 with the prescribed signs.
2. Only the two exponentials remain at omitted nodes. Since $0<h\le1$ and $|k|<3$, the weighted sum of absolute value and absolute derivative at $n\ge25$ is bounded by $24e^{4-2.3n}$ using the larger rate $\tau<1.7$. The sum over all those integers is below $10^{-15}$. For the tail starting at 72 with $\sigma=.34\pi<1.07$ use $24e^{4-2.9n}$, with sum below $10^{-30}$. On $s\ge23$ the second derivative of $e^{\sigma s}W$ has absolute value at most $112e^{4-2.9s}<10^{-12}$. The [scalar checks](bounds.py) verify these margins. With the same matrix and bases these are the target-dependent bounds in the infinite solve and the large-distance estimate of Part II §§3–4. In particular, the total norm of the exact additional tail coefficients is less than $4\cdot10^{-17}$ and the change of head coefficients less than $10^{-8}$.
3. For detail on the half-line estimate, write both weighted slacks as the positive multiple of the sine product $P$ in Part II §2 plus a remainder. The remainder has double zeros at all positive interpolation nodes. Its absolute second derivative is below .031 on $[23,\infty)$ and .001 on $[31,\infty)$ by the coefficient bounds and Part II §4. For a nearest node $m$, $P(s)/(s-m)^2$ exceeds .68 through 33.5 from 23 and exceeds .05 beyond 33.5. The segment to $m$ stays above 23 in the first range and above 31 in the second. The strict inequalities $.030\cdot .68>.031/2$ and $.030\cdot .05>.001/2$ give both signs. The product and inverse estimates are rerun.
4. On $[0,23]$ the new code computes the two weighted slacks using the same interval Taylor enclosures with the full error radii of Part II §5. It evaluates the exact weighted exponentials and the appropriate weighted polynomial for the real target on each cell. All breaks are grid endpoints on both grids. On the strips within $1/32$ of positive nodes it checks a strictly positive second derivative, using the exact double contacts. At the Fourier origin it may use the positive first derivative, with value zero by §3. Elsewhere it checks a positive value enclosure or the second-order Taylor enclosure using the value and slope at the midpoint and an interval second derivative. An unresolved box must be subdivided or the program raises an exception. Checks on endpoints use outward rounding. The signs apply on closed cells and the two adjacent formulas both work at the breakpoints.

[Fine run](window.txt) · [second run](window-coarse.txt). Each of four corners has 1,472 initial cells on each side for the fine grid and 736 on each side for the other grid. The checks use the same implementation, at 60 and 55 decimal places respectively. This is a computer-assisted argument with a pinned dependency, not independent formal verification.
