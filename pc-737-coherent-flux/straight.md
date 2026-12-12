# A second route to the mixed-norm conclusion at exponent 2/5

This check of [PC-737](proof.md) needs neither oriented positive flux nor transport of discs. It does not give the stronger exponent $1/3$. Here assume (1) of the main proof with exponent $\beta=2/5$ and the same quantifiers. Use the notation $M,Z,w,f$ from that proof at smooth times.

## Signed smoothing on a straight segment

Let $\varphi$ be a smooth nonnegative mollifier supported in the unit ball. For $0<\rho\le1$ put $L=\rho^{5/7}$ and $v=\varphi_\rho*w$. We claim

$$
 \|v\|_\infty\le C_* M\rho^{-19/14}. \tag{7}
$$

For each $x$, if $w$ vanishes throughout $B_{2L}(x)$ there is nothing to prove. Otherwise fix a unit vector $e$ along one nonzero value in this ball. The projection $w_\perp$ perpendicular to $e$ has size at most $K(4L)^{2/5} |w|$ throughout that ball by hypothesis. No orientation of the other vectors is required.

Write $h(s)=e\cdot v(x+se)$ for $0\le s\le L$. The derivative along $e$ equals the negative transverse divergence of $v_\perp$, by solenoidality. At each $s$, Cauchy–Schwarz costs $C\rho^{-3/2}$ for the mollifier and $C\rho^{-5/2}$ for its gradient, times the relevant local $L^2$ norm of $w$ or $w_\perp$. In the integration in $s$ any one spatial point is in the moving ball of radius $\rho$ for at most $2\rho$. Consequently

$$
 \|h\|_{L^2(0,L)}\le C\rho^{-1}M,\quad
 \|h'\|_{L^2(0,L)}\le C_* \rho^{-2}L^{2/5}M.
$$

Bound $|h(0)|$ by $L^{-1/2}\|h\|_2+L^{1/2}\|h'\|_2$ by averaging the fundamental theorem of calculus. Both powers of $\rho$ are $-19/14$. Also $|v_\perp(x)|\le C_* \rho^{-3/2} L^{2/5} M=C_* \rho^{-17/14}M$. For $\rho\ge1$ the usual $\rho^{-3/2}$ bound suffices for (7).

## Closing the estimate

In contrast to smoothing $|w|$, (7) estimates the smoothing of $w$ itself. To control the distribution of $|w|$ this suffices, since $\|w-v\|_2\le C\rho Z$. With $a=19/14$ the same Chebyshev argument using $\rho=(2C_* M/h)^{1/a}$ gives

$$
 |\{|w|>h\}|\le\min\{M^2 h^{-2}, C_*M^{2/a} Z^2 h^{-2-2/a}\}.
$$

For $2<p<2+2/a=66/19$ integrate at $h_0=M(Z/M)^a$. This yields
$\|w\|_p\le C_{*,p} M^{1-\theta} Z^\theta$ with $\theta=a(1-2/p)$. The exceptional case $MZ=0$ is trivial.

Use the angular cancellation (5), now with kernel $|z|^{\beta-3}$. The Hardy–Littlewood–Sobolev inequality maps this convolution from $L^2$ to $L^{30/11}$. Hölder on the remaining square uses $p=60/19$ since $2/p+11/30=1$. Thus

$$
 \theta=209/420<1/2,\qquad
 \int |w\cdot(w\cdot\nabla)u|\le C_* M^{3-2\theta} Z^{2\theta}.
$$

Young gives $Y'+Z^2\le C_* Y^{421/211}$ with $Y=M^2$, since $(3-2\theta)/(2-2\theta)=421/211$. Now $Y^{210/211}\le1+Y$ is integrable in time on each finite interval by energy. Gronwall and the weak–strong comparison in Section 4 of the main proof give the same mixed-norm result with the fixed exponent $2/5$. This route does not use the geometry of the zero set or any regularity of the unit direction field at zeros.
