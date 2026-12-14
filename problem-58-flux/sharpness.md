# A limitation of the exterior product test

This calculation concerns the strength of (1) in [the proof](proof.md) **after forgetting the head bands**. It uses smooth incompressible test fields. It gives no counterexample to stationary Navier–Stokes.

Fix $\beta>1/3$. There exist nonzero smooth solenoidal fields vanishing at infinity with finite Dirichlet integral and
$$
 |u(x)|\le C |x|^{-2/3}(\log |x|)^\beta
$$
for large $|x|$ that satisfy (1) for every sufficiently large $R$, with any prescribed positive constant $c$. Thus the product constraint alone, even combined with these kinematic hypotheses, cannot push the exponent beyond $1/3$.

Write $R_j=2^j$, $F_j=j^\beta$, $a_j=R_j^{-2/3}F_j$ and $k_j=R_j^{-5/6}F_j^{-5/2}$. Put disjoint patches at $x_j=(0,3R_j/2,0)$ with smooth cutoffs $\psi_j(x)=\psi((x-x_j)/R_j)$, where $\psi=1$ on the ball of radius $1/20$ and vanishes outside the ball of radius $1/10$. Sum, starting sufficiently far out,
$$
 u_j=\operatorname{curl}\left(0,0,\frac{a_j}{k_j}\psi_j(x)\cos(k_j x_1)\right).
$$
Since $k_j R_j\to\infty$, the cutoff terms are bounded by the same scales as the core terms, $O(a_j)$ for velocity and $O(a_j k_j)$ for its gradient. On the core
$$
 u_j=(0,a_j\sin(k_j x_1),0),\qquad
 \omega_j=(0,0,a_j k_j\cos(k_j x_1)).
$$
On any fixed rescaled box with interior there, the absolute sine and the squared sine times squared cosine have averages bounded below for all large $j$ by periodicity. Consequently
$$
 \int|\nabla u_j|^2\asymp a_j^2k_j^2R_j^3=F_j^{-3},\qquad
 \int|u_j\times\omega_j|^2\asymp a_j^4 k_j^2 R_j^3=R_j^{-4/3} F_j^{-1}.
$$
The first series converges. For every large $R$ choose a center with $d=|x_j|\in[R,2R]$. If $d\le3R/2$, take a small box inside its core slightly farther out along the second axis. If $d>3R/2$, take one slightly inward. For example move $R_j/40$ and take box half-width $R_j/200$ in each coordinate. In either case the box lies in $R<|x|<2R$ and $x_2/|x|>1/2$. Even the positive radial part has integral there at least a fixed multiple of $a_jR_j^3$, and the same box supplies the stated lower scale of the cross-product integral. Hence $A_R B_R$ is bounded below by a fixed positive constant. Multiplying the field by $\lambda\ge1$ multiplies this lower bound by $\lambda^5$ while $D^2$ scales as $\lambda^4$. This proves the assertion.

The step still available to an improved argument is to exploit the differential equations again, for example through the location of the thin bands in (9). The example does not prescribe a compatible pressure or satisfy the head equation.
