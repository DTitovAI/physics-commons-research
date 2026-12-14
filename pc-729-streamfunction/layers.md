# A layer proof with clipped streamlines

This gives a second way to derive the sharp upper order in [the main proof](proof.md). It avoids both the logarithmic test function and the arctangent. The common underlying idea is to cut the current by streamfunction and integrate the vertical advection horizontally by parts. All constants here are absolute.

Use the notation of the main proof. For $h=2^{-k}$, $k\ge2$, write $D_h$ for the horizontal strip $h<y<2h$, and $D_h^*$ for $h/2<y<4h$. Put
$$
 e_h=\|\nabla u\|_{L^2(D_h^*)}+h^{-1}\|u\|_{L^2(D_h^*)},\qquad
 d_h=\|\nabla T\|_{L^2(D_h)} .
$$
Bounded overlap and the wall Hardy inequality applied to both components of $u$ give
$$
 \sum_h e_h^2\le C P^2,\qquad \sum_h d_h^2\le J.                       \tag{A}
$$

For every $A>0$,
$$
 K_h(A)=\int_{D_h\cap\{|\psi|\le 2A\}}|\nabla\psi|^2
 \le C A\sqrt h\,e_h .                                                \tag{B}
$$
Indeed take a cutoff $\eta$ between zero and one supported in $D_h^*$, one on $D_h$, with $|\eta'|\le C/h$. Let $G$ be the identity clipped to $[-2A,2A]$. Integrate $\eta\,\nabla G(\psi)\cdot\nabla\psi$ by parts. The bounds are $2A\int_{D_h^*}(|\Delta\psi|+C|\nabla\psi|/h)$, giving (B). On level sets where the clip is nonsmooth the gradient of $\psi$ is zero almost everywhere on the set.

Take a smooth cutoff $\chi_A=\chi(\psi/A)$ with $0\le\chi\le1$, equal to one on $[-1,1]$ and zero outside $(-2,2)$. The vertical current $\int_x \chi_A j_y$ starts at $J$ at the bottom. Its derivative in $y$ is
$$
 -\int_x A^{-1}\chi'(\psi/A)\nabla\psi\cdot\nabla T
$$
because $u\cdot\nabla\psi=0$. Its deviation from $J$ at any height in $D_h$ is thus bounded by
$$
 C A^{-1}\sum_{r\le h} K_r(A)^{1/2}d_r
 \le C A^{-1/2}\sum_{r\le h}r^{1/4} e_r^{1/2}d_r .                   \tag{C}
$$
The sum is over every finer dyadic strip down to zero, even when the final estimate uses only finitely many $h$.

Average the clipped current over $D_h$. The diffusion term costs at most $h^{-1/2}d_h$. For the other term write $\chi_A w=\partial_x H_A(\psi)$ with $H_A'=\chi(\cdot/A)$ and $H_A(0)=0$. Since $|H_A|\le2A$, moving the derivative to $T$ bounds that term by $2A h^{-1/2}d_h$. Choose $A=a\sqrt h$ in each such estimate. Combining with (C) gives
$$
 J\le (h^{-1/2}+2a)d_h
   +C a^{-1/2}\sum_{r\le h}(r/h)^{1/4} e_r^{1/2}d_r .
$$
Use the same $A$ down to the wall for each fixed $h$ before making this choice.

Sum over $k=2,\ldots,m+1$. The inner sum in the last term is a convolution with a summable geometric kernel. Its $\ell^1$ norm on these $m$ outputs is at most $C m^{1/4}$ times the $\ell^{4/3}$ norm of $e_r^{1/2}d_r$. By Hölder with exponents 4 and 2 and (A), the latter norm is bounded by $C P^{1/2}\sqrt J$. Consequently
$$
 m\sqrt J\le C\left(2^{m/2}+a\sqrt m+a^{-1/2}m^{1/4}P^{1/2}\right).
$$
For large $P$ take $m=\lfloor(2/3)\log_2 P\rfloor$ and $a=P^{1/3}m^{-1/6}$. The right side is at most $C P^{1/3}m^{1/3}$. Squaring after division by $m$ gives the claimed $P^{2/3}(\log P)^{-4/3}$ upper order.
