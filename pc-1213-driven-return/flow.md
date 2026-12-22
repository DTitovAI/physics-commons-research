# Extension to continuous propagation with exponential influence

This extension concerns continuous evolution of lattice fields. The number of optical elements in a period need not be finite. Space remains discrete. Use a finite time $T$ and
$$
             i\partial_t z=H_\theta(t)z+N_\theta(t,z).
$$
Here $H_\theta(t)$ is bounded self-adjoint with uniformly finite range, $N(0)=DN(0)=0$, and the phase-equivariant $N$ has finite-range rows with uniformly bounded derivatives on bounded windows. Require $\Im\langle z,N(t,z)\rangle=0$. Use piecewise continuous time dependence on finitely many intervals, with one-sided limits in the uniform local smooth norms. For a setting loop require smooth periodic dependence on the setting with the analogous uniform bounds. No assumption of a monochromatic orbit is made. Norm conservation and the uniform local Lipschitz estimate give a reversible flow for the full time. For [the chiral theorem](proof.md) take the half-step to be such a flow and realize the specified second half by reversing that evolution with changed generator sign and chiral conjugation. For [the loop theorem](loop.md) take the whole cycle to be such a flow. A prescribed segment repeated in time gives the driven device. Static generators are a special case.

Keep the **same** Fredholm and exterior assumptions on the actual time maps. Define bulk cut linear evolutions by cutting the generators, then evolving. The conclusions of the two theorems hold with these conventions. The sharp finite-halo test (6) must be adjusted as follows.

## 1. Influence and compact changes

Write $s$ for the normalized amplitude argument. For any of the maps $B_s$ in the two theorems, uniformly in $s,\theta$, there is a nonnegative kernel $k(h)\le C e^{-\alpha |h|_\infty}$ such that
$$
 |B_s(x)_i-B_s(y)_i|\le\sum_j k(i-j)|x_j-y_j|,\quad \|x\|,\|y\|\le1 .   \tag{9}
$$
Indeed bound the vector-field difference at $i$ by a constant times the sum of input differences within its range. Iterate the integral inequality using the convolution exponential $\sum_{m\ge0}T^m k_0^{*m}/m!$ for this finite-range kernel $k_0$, adding a delta for the identity if needed. Its exponentially weighted $\ell^1$ norm is finite by submultiplicativity. Scaling inputs by $s$ cancels division by $s$. The time maps are smooth with the same uniform-at-zero estimates used previously, by the integral equation and differentiation on bounded balls.

On the line joining or cutting the linear generators changes the one-cycle product by a compact operator. The difference is the Duhamel integral with a finite-rank middle factor at each time, a norm limit of sums of compact operators. The same holds for half-step blocks and gives (4) using the compressions of the uncut linear maps. In the loop argument turn the linear core couplings off and on by continuous interpolation of self-adjoint generators, which preserves essential gaps. This proves the cut identity without invoking gate contractions. The difference of the real derivative of the nonlinear flow along any trajectory and the derivative along zero is compact too. Use the variational equations over the underlying real space, where the middle factor now has finite bandwidth with coefficients vanishing at infinity along the square-summable trajectory. Thus the Fredholm orientation in the loop proof applies.

If the whole-line nonlinear tests hold in the two bulks and the generators agree away from a finite core, (3) holds after enlarging the core. To check this, launch one tail supported at distance $p$ on its own side. Throughout the time interval its amplitude at the altered core and on the far side is $O(e^{-\alpha' p})$ times its input norm by (9) for the flow and the summable kernel tail (decrease $\alpha'$ as necessary). Cutting the generator across the core changes the output by that order by the integral inequality. For two input tails compare to their separate evolutions in two independent cut halves. The difference of the actual vector field and the split field on this pair is confined to the core and bounded by its exponentially small local norm. This comparison does not require additivity of the nonlinear flow. One may use the full-line solutions restricted to their designated halves as approximate solutions, setting the core to zero, to avoid any conservation assumption on a nonlinear cut. Their residuals are exponentially small there by the same local estimate. The two restricted output norms add in square up to the same error, proving the transfer of the lower bound.

## 2. Freezing the amplitude

Inequality (9) holds row by row for a tapered map $G$ with one $s_i$ per site. Its commutator difference at site $i$ for restriction to a cube with mask $p_i$ is bounded by $\sum_j k(i-j)|p_i-p_j||x_j|$. For $p_i=0$ compare to the zero input. For $p_i=1$ compare to the uncut input. At most $2l^{d-1}|i-j|_1$ of all translated masks distinguish two sites. By Cauchy–Schwarz with weights $k$ and summation, the loss in (6) is bounded by
$$
        \delta_l=\sqrt{2\|k\|_1\sum_h |h|_1 k(h)/l}.
$$
On an input supported on a single fixed cube, outputs beyond a halo of width $h$ cost at most $\sum_{|u|_\infty>h} k(u)$ times input norm. Thus one can choose $l$, then $h$, then a taper length large enough that the exterior gap remains at least half the original. In the fixed finite halo, uniform continuity in the normalized amplitude on the unit ball costs at most the modulus of continuity times the square root of the number of halo and cube sites, times input norm as before. This proves the freezing step. The rows with a changed amplitude are still finite in number since outside the taper we set $s_i=0$, so the dimension argument is unchanged. A finite test using simulated time evolution needs a certified truncation and integration error in addition to these bounds.

## 3. Exponential localization despite infinite propagation

For a tapered zero or an actual zero $x$, write $d_j$ for the integer distance to the core and $Q_p$ for the mask of $d_j>p$. From the lower bound and (9),
$$
  (\gamma/2)^2\sum_{d_j>p}|x_j|^2
  \le\|G(Q_p x)-Q_pG(x)\|^2
  \le C_1\sum_j e^{-a|d_j-p|}|x_j|^2 .
$$
Indeed a differing mask requires $|i-j|_\infty\ge |d_j-p|$, and one applies the same weighted Cauchy–Schwarz bound with a kernel tail. Multiply by $e^{\mu p}$ and sum $0\le p<L$, with $0<\mu<a/2$. Let $W_L=\sum_j e^{\mu\min(d_j,L)}|x_j|^2$. For unit inputs the left side becomes $(\gamma/2)^2(W_L-1)/(e^\mu-1)$ and the right side is at most $C_2 W_L$ with $C_2$ independent of $L,\mu$ by geometric summation. Choose $\mu$ sufficiently small and absorb. Monotone convergence gives the uniform exponential moment, hence norm precompactness. Passage from tapered to physical equations uses norm convergence and continuity at every row. This proves the asserted extension in continuous time.
