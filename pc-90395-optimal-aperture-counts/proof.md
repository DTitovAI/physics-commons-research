# Fewer positive monopoles at the minimum aperture, and a polar lower bound

Denis Titov · Independent researcher · [PC-90395](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90395)

## Result

For the exact order of optimizations in the problem, set $n=\lceil L/2\rceil$ and let $e=1$ for even $L$ and zero otherwise. I obtain
$$
 M_L\le e+n(2L+2)-n(n-1)\qquad (L\ge1),
$$
and
$$
 0.7176<\liminf M_L/L^2\le\limsup M_L/L^2\le 3/4.
$$
This is partial. The finite formula proposed from small orders is an upper bound at every order. Equality and convergence are not proved. The previously given interval is approximately $[0.64607,0.81250]$.

The new arguments are [simultaneous rank control via topology](completion.md) and [a discrete potential estimate on the forced polar rings](interpolation.md). The latter includes an elementary finite inequality checked using [rational arithmetic](check.py). Here is the reduction and the scope of the bounds.

## Why these are the right rings and moment constraints

I use [Xinglang Zhang and Zhiqing Cui's derivation, Sections 3–8](https://github.com/DelicateNorman/planar-acoustic-aperture/blob/432466de17ca0b3786eceee0d918da5500eff75c/proof.md). For clarity, the key steps are as follows. Set $D=2L+1$.

1. Finite scaled error requires all planar moments through $2L$ to match those of the density $(2L+1)(1+|p|^2)^{-L-3/2}/(2\pi)$. In fact this density sends the coefficient of order $j\le2L$ to a multiple of the spherical average of $v_3^{2L-j}(u\cdot v)^j$ by radial projection. Its degree in spherical harmonics is at most $\min(j,2L-j)$. Conversely the top-degree harmonic test at each $L<l\le2L$ forces the expected solid harmonics at $(p,1)$ to vanish. At order $m\ge0$ in azimuth the unknown differences in the moments of $(p_1+ip_2)^m|p|^{2j}$ have coefficient matrix $\binom{l-m}{2j}$ up to nonzero column factors by the harmonic recursion. Take consecutive $j$ through $\lfloor(2L-m)/2\rfloor$, skipping $j=0$ when $m=0$ by normalization. The last as many rows ending at $l=2L$ form a nonsingular Pascal minor, since the upper indices dominate the lower in increasing order (the nonintersecting-path determinant). Conjugation gives the remaining equations.
2. At order $D$ only the pure planar moments are undetermined. Their polynomial in $u$ is odd under planar reversal, orthogonal after projection to the fixed axisymmetric part. Its degree-$D$ harmonic vanishes only if the homogeneous polynomial is divisible by $|u|^2$, impossible for a nonzero polynomial independent of $u_3$. Thus optimality imposes the additional vanishing of all pure planar degree-$D$ moments. Feasibility follows from the rings below and regular $(D+1)$-gons.
3. Map to the upper hemisphere with $z=(1+|p|^2)^{-1/2}$, divide each weight by $(2L+1)z^{2L}$ and split it equally across antipodes. The through-$2L$ conditions are then equivalent to spherical cubature through $2L+1$, by homogenization in three variables and antipodal cancellation. Minimizing the aperture maximizes the least $t=z^2$ with the first $L$ moments of $dt/(2\sqrt t)$ on $[0,1]$. Use the $n$ Gauss nodes if $L$ is odd and the $n$ interior right-Radau nodes plus 1 otherwise. If $t_1<\cdots<t_n$ are the noncentral levels, $(t-t_1)(1-t)^e\prod_{i=2}^n(t-t_i)^2$ has degree $L$, integral zero and is nonnegative above $t_1$. Hence any equally good or better measure lives on its zeros, with masses fixed and positive by interpolation.
4. Thus $z_i=\sqrt{t_i}$ are the positive zeros of $P_{L+1}$ for odd $L$, or of $P'_{L+1}$ for even $L$, with $P$ the Legendre polynomial. Write $b_i$ for the combined weights at both signs in the probability Gauss or Lobatto rule. The physical ring masses are $W_i=(2L+1)b_i z_i^{2L}$ and the radii $r_i=\sqrt{1-t_i}/z_i$. The even case also requires a positive central source. For normalized angular moments $c_{i,m}$ of each ring (mean of $e^{im\varphi}$), the remaining conditions are
$$
 \sum_{i=1}^n W_i r_i^m (r_i^2)^j c_{i,m}=0,\qquad
 1\le m\le D,\quad 0\le j<q_m=1+\lfloor(D-m)/2\rfloor .
$$
These are exactly the polar monomials, including the extra odd degree. In particular for $m<f=D-2n+3$ the first $n$ rows of a Vandermonde system force $c_{i,m}=0$ on every ring.

This reduction uses positive weights, fixed positions independent of wavenumber and the low-frequency limit at fixed $L$. It imposes no lower bound on an individual strength.

## Consequence for spherical quadrature

The same upper construction gives a positive spherical rule with at most $2[e+n(2L+2)-n(n-1)]$ points and degree $2L+1$ by the doubling above. Thus the leading upper coefficient is at most $3/2$ in units of $L^2$, compared with the coefficient $13/8$ in [Cheng and Yu, Section 5](https://arxiv.org/abs/2609.40210v1). The completion argument replaces the iterative scalar budget in that comparison. This corollary is an existence bound. The lower estimate uses the forced levels and does not apply to arbitrary spherical rules. Neither asymptotic minimum has been identified here.
