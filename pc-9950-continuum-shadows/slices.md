# Two checks on the size of the null space

## Extra observations at the input scale

Fix any finite list $\xi_1,\dots,\xi_J\in(0,1]$. In addition to all the data in [the theorem](proof.md), one may require
$$
 H_F(x,\xi_j)=0\quad\text{for every }x\text{ and every }j
$$
at the input scale. One may also preassign a finite cutoff below which all Mellin moments of $H_F$ vanish at every skewness.

Indeed the kernel class is closed under differentiation. If $C$ has representation (1) of the proof, for its $k$th derivative use the compact distribution
$$
 \phi\ \mapsto\ \langle\rho(s),\,s^k\partial_s^k(s^k\phi(s))\rangle.
$$
Testing it on $(1-sz)^{-1}$ gives $C^{(k)}(z)$, by Taylor expansion and analytic continuation. Use the construction for the finite rows $C_i^{(2J)}$ and input smoothness at least $2J+s_0$. Call the resulting density $F_0$ and choose the shift $K$ larger than the Mellin cutoff. Every low moment vanishes because $K$ integrations by parts against a polynomial of lower degree in $\alpha$ give zero. Now take
$$
 F=\prod_{j=1}^J(\partial_\alpha^2-\xi_j^2\partial_\beta^2)F_0.
$$
This preserves the required parities, support, vanishing forward integral and low moment conditions. On a test of $\beta+\xi_j\alpha$, the corresponding factor vanishes identically. On $C_i(\alpha+t\beta)$, the product acts as $\prod_j(1-\xi_j^2 t^2)$ times the $2J$th derivative of the kernel. Integration by parts in the analytic region and continuation thus give zero again. Finally a nonzero constant-coefficient differential operator cannot kill a nonzero compactly supported function, by the Fourier transform off the polynomial zero set. The infinite-dimensional conclusion persists. No assertion is made here about extra full slices at other scales.

The underlying idea of annihilating entire distributions of finitely many observables by adjoint differentiation was useful in [PC-5925, §1](https://github.com/DTitovAI/physics-commons-research/blob/94fadb01286e075b5d7f976471095a1205cb4d2c/pc-5925-wave-history/history.md). The linear projections here allow explicit factors. The continuum of CFF data still needs the separate cofactor construction.

## A direct non-discrete example at Born order

For $C(z)=(1-z)^{-1}-(1+z)^{-1}$ choose two disjoint even bumps $u_1,u_2$ as in the proof and a smooth odd $w$ supported well inside $(-b(1-a),b(1-a))$ away from zero. Take $u_j$ nonnegative and nonzero. The smoothed columns (3) have ordinary densities
$$
 B_j(\beta)=\int u_j(v)\big[w((1-v)\beta)-w(-(1+v)\beta)\big]\,dv
          =2\int u_j(v)w((1-v)\beta)\,dv.
$$
This follows by dilating $w$ by $\pm1/(1\mp v)$ and including the Jacobian. With $w$ nonnegative and nonzero on the positive half, each column has nonzero first moment. In this case $K=2$ already works:
$$
 F(\beta,\alpha)=\beta^2[B_2(\beta)u_1''(\alpha)-B_1(\beta)u_2''(\alpha)] .
$$
For a direct test, the positive crossover $H_F(\xi,\xi)$ is proportional to the difference of two integrals. Its first term divided by $2\xi^2$ is
$$
 \iint u_1''(\alpha)u_2(v)(1-\alpha)^2
                w\big(\xi(1-\alpha)(1-v)\big)\,d\alpha\,dv.
$$
After moving the two derivatives, the last factor including $(1-\alpha)^2$ becomes $2w(z)+4zw'(z)+z^2 w''(z)$ with $z=\xi(1-\alpha)(1-v)$. This expression is symmetric in $\alpha,v$, giving exact cancellation with the other term. The negative crossover follows by parity. This checks the imaginary part directly with smooth inputs. The general proof also controls the real part and the additional coefficient rows.
